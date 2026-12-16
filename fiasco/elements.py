"""
Classes and functions for element-level operations
"""
import astropy.units as u
import numpy as np
import plasmapy

from functools import cached_property

import fiasco

from fiasco.util import parse_ion_name

__all__ = ['Element']


class Element(fiasco.IonCollection):
    """
    Collection of all ions for a particular element.

    The `Element` object provides a way to logically group together ions of the same
    element. This makes it easy to compute element-level derived quantities such
    as the ionization fraction as a function of temperature.

    Parameters
    ----------
    element_name : `str`, `int`
        Symbol, atomic number, or full name of the element
    temperature : `~astropy.units.Quantity`

    See Also
    --------
    fiasco.Ion : All the same keyword arguments can also be passed here.
    """

    @u.quantity_input
    def __init__(self, element_name, temperature: u.K, **kwargs):
        if isinstance(element_name, str):
            element_name = element_name.capitalize()
        Z = plasmapy.particles.atomic_number(element_name)
        ion_list = []
        if (pe_ratio := kwargs.pop('proton_electron_ratio', None)) is None:
            pe_ratio = fiasco.proton_electron_ratio(temperature, **kwargs)
        kwargs['proton_electron_ratio'] = pe_ratio
        for i in range(Z + 1):
            ion = fiasco.Ion((Z, i+1), temperature, **kwargs)
            ion_list.append(ion)

        super().__init__(*ion_list)

    @property
    def atomic_symbol(self):
        """The standard atomic symbol for the element, e.g. "H" for hydrogen."""
        return self[0].atomic_symbol

    @property
    def atomic_number(self):
        """The atomic number of the element, :math:`Z`."""
        return self[0].atomic_number

    @property
    def element_name(self):
        """The full name of the element, e.g. "hydrogen"."""
        return self[0].element_name

    @property
    @u.quantity_input
    def mass(self) -> u.g:
        """The atomic mass of the element."""
        return plasmapy.particles.Particle(self.element_name).mass

    @property
    def abundance(self):
        "Elemental abundance relative to H."
        return self[0].abundance

    @abundance.setter
    def abundance(self, abundance):
        for _ion in self:
            _ion.abundance = abundance

    def _rate_matrix(self, density=None, atmosphere=None, *, suppress_dielectronic_recombination=True):
        # NOTE: Each rate is in two elements of the matrix and with a density some take seconds,
        # so calculate each of them once.
        ionization_rate = u.Quantity([ion.ionization_rate(density=density, atmosphere=atmosphere) for ion in self])
        recombination_rate = u.Quantity([
            ion.recombination_rate(density=density, atmosphere=atmosphere,
                                   suppress_dielectronic_recombination=suppress_dielectronic_recombination)
            for ion in self
        ])
        rate_matrix = u.Quantity(np.zeros(self.temperature.shape+(self.atomic_number+1, self.atomic_number+1)),
                                 ionization_rate.unit)
        i = np.arange(self.atomic_number+1)
        rate_matrix[:, i, i] = -(ionization_rate + recombination_rate).T
        rate_matrix[:, i[1:], i[:-1]] = ionization_rate[:-1].T
        rate_matrix[:, i[:-1], i[1:]] = recombination_rate[1:].T
        return rate_matrix

    @cached_property
    def _equilibrium_ionization_low_density(self):
        # NOTE: Kept as it does not change, and it is often used once for each ion of the element.
        return self._equilibrium_ionization()

    @u.quantity_input(density=u.cm**(-3))
    def equilibrium_ionization(self, density=None, atmosphere=None, *, suppress_dielectronic_recombination=True):
        """
        The ionization fraction, in equilibrium, for all ions of the element.

        The population fractions for every ion of this element, assuming
        ionization equilibrium, calculated as a function of temperature.
        This returns a matrix with dimensions ``(n,Z+1)``, where ``n``
        corresponds to the temperature dimension and ``Z+1`` corresponds to
        the number of ionization stages of the element.

        .. note:: The result here is not simply the tabulated values included in
                  the CHIANTI database. Rather, these values are calculated as a
                  function of temperature on the fly using the ionization and
                  recombination rates associated with each ion in the element.

        Without a density, the low-density result is calculated once and cached.
        With a density, each call computes the populations of the ground and metastable
        levels for ions with an advanced model.

        .. note:: The IDL routine ``ch_calc_ioneq`` always suppresses dielectronic recombination
                  for advanced-model ions. Its ``/dr_suppression`` keyword extends suppression
                  to other ions. In fiasco the setting applies to both groups.

        Parameters
        ----------
        density : `~astropy.units.Quantity`, optional
            Electron density, either a scalar or one for each temperature.
        atmosphere : `~astropy.table.QTable`, optional
            Model atmosphere for the charge transfer with H and He, for example from
            `~fiasco.get_atmosphere_model`. It needs a density.
        suppress_dielectronic_recombination : `bool`, optional
            Apply density-dependent suppression wherever the dielectronic component is
            available separately. Set to `False` to disable suppression while retaining
            density-dependent level populations and any charge transfer.

        See Also
        --------
        fiasco.Ion.ionization_rate
        fiasco.Ion.recombination_rate
        """
        if density is None and atmosphere is None:
            return self._equilibrium_ionization_low_density
        return self._equilibrium_ionization(
            density=density, atmosphere=atmosphere,
            suppress_dielectronic_recombination=suppress_dielectronic_recombination,
        )

    def _equilibrium_ionization(self, **kwargs):
        # Solve system of equations using singular value decomposition
        _, _, V = np.linalg.svd(self._rate_matrix(**kwargs).value)
        # Select columns of V with smallest eigenvalues (returned in descending order)
        # NOTE: must take the absolute value as the SVD solution is only accurate up
        # to the sign. We require that the solutions must be positive.
        ionization_fraction = np.fabs(V[:, -1, :])
        ionization_fraction /= ionization_fraction.sum(axis=1)[:, np.newaxis]

        return u.Quantity(ionization_fraction)

    def __getitem__(self, value):
        if isinstance(value, (str, tuple)):  # NOQA: UP038
            _, value = parse_ion_name(value)
            value -= 1
        return super().__getitem__(value)

    def __repr__(self):
        ion_name_list = '\n'.join([i.ion_name for i in self._ion_list])
        return f"""Element
-------
{self.atomic_symbol} ({self.atomic_number}) -- {self.element_name}
Temperature range: [{self.temperature[0].to(u.MK):.3f}, {self.temperature[-1].to(u.MK):.3f}]

Available Ions
--------------
{ion_name_list}"""
