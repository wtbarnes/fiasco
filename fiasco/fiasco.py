"""
Package-level functions.
"""
import astropy.units as u
import numpy as np
import plasmapy.particles

from plasmapy.particles.exceptions import InvalidParticleError
from scipy.interpolate import interp1d

import fiasco

from fiasco.io import DataIndexer
from fiasco.util import parse_ion_name

__all__ = [
    'list_elements',
    'list_ions',
    'proton_electron_ratio',
    'get_atmosphere_model',
    'get_dem_model',
    'get_isoelectronic_sequence',
    'line_ratio',
]


def list_elements(hdf5_dbase_root=None, sort=True):
    """
    List all available elements in the CHIANTI database.

    Parameters
    ----------
    hdf5_dbase_root: path-like, optional
        If not specified, will default to that specified in ``fiasco.defaults``.
    sort: `bool`, optional
        If True, sort the list of elements by increasing atomic number.
    """
    if hdf5_dbase_root is None:
        hdf5_dbase_root = fiasco.defaults['hdf5_dbase_root']
    elements = []
    root = DataIndexer.create_indexer(hdf5_dbase_root, '/')
    for f in root.fields:
        try:
            elements.append(plasmapy.particles.atomic_symbol(f.capitalize()))
        except InvalidParticleError:
            continue
    if sort:
        elements = sorted(elements, key=lambda x: plasmapy.particles.atomic_number(x))
    return elements


def list_ions(hdf5_dbase_root=None, sort=True, base_rep=False):
    """
    List all available ions in the CHIANTI database

    Parameters
    ----------
    hdf5_dbase_root: path-like, optional
        If not specified, will default to that specified in ``fiasco.defaults``.
    sort: `bool`, optional
        If True, sort the list of elements by increasing atomic number.
    base_rep: `bool`, optional
        If True, return list of ions as tuples of ``(Z, z)``, where ``Z`` is the
        atomic number and ``z`` is the ionization stage. This format may be useful
        when constructing a large list of `~fiasco.Ion` objects.
    """
    if hdf5_dbase_root is None:
        hdf5_dbase_root = fiasco.defaults['hdf5_dbase_root']
    root = DataIndexer(hdf5_dbase_root, '/')
    # NOTE: get the list from the index if possible. This is ~30x faster
    try:
        ions = root['ion_index']
    except KeyError:
        ions = []
        for f in root.fields:
            try:
                el = plasmapy.particles.atomic_symbol(f.capitalize())
                for i in root[f].fields:
                    if f == i.split('_')[0]:
                        ions.append(f"{el} {i.split('_')[1]}")
            except InvalidParticleError:
                continue
    # Optional because adds significant overhead
    if sort:
        ions = sorted(ions, key=lambda x: (plasmapy.particles.atomic_number(x.split()[0]),
                                           int(x.split()[1])))
    # NOTE: when grabbing straight from the index and not sorting, the result will be
    # a numpy array. Cast to a list to make sure the return type is consistent for
    # all possible inputs
    ion_list = ions.tolist() if isinstance(ions, np.ndarray) else ions
    if base_rep:
        # NOTE: Explicitly not using parse_ion_name here as it can be slow.
        elements = list_elements(hdf5_dbase_root=hdf5_dbase_root, sort=False)
        el_map = {el: plasmapy.particles.atomic_number(el) for el in elements}
        ion_list = [(el_map[el], int(ion)) for el, ion in map(lambda x: x.split(), ion_list)]
    return ion_list


def get_atmosphere_model(model,
                         add_helium_parameters=True,
                         clip_monotonic_increasing=True,
                         hdf5_dbase_root=None,
                         **ion_kwargs):
    """
    Return table of parameters for a selected model atmosphere.

    .. note:: This is primarily for computing the charge transfer (CT)
              ionization and recombination rates for the advanced model
              ions. For more details, see Section 2.3 of
              :cite:t:`dufresne_chiantiatomic_2024`.

    Parameters
    ----------
    model: `str`
        Name of the model atmosphere.
    add_helium_parameters: `bool`, optional
        If True, add ionization fraction of He as a function of temperature and
        He abundance by computing the ionization fraction of He in equilibrium
        using `~fiasco.Element.equilibrium_ionization`. These parameters are
        required for the CT rate calculation.
    clip_monotonic_increasing: `bool`, optional
        If True, clip the table to include only rows where the temperature is increasing
        monotonically as a function of height. This is necessary when interpolating to
        different temperature grids as is done in :meth:`~fiasco.Ion.charge_transfer_ionization_rate`
        and :meth:`~fiasco.Ion.charge_transfer_recombination_rate`.
    hdf5_dbase_root: path-like, optional
        If not specified, will default to that specified in ``fiasco.defaults``.

    Returns
    -------
    : `~astropy.table.QTable`
        Table of parameters for a given atmosphere model.
    """
    tab = _get_model_as_table('model_atmospheres', model, hdf5_dbase_root=hdf5_dbase_root)
    # NOTE: renaming here rather than database as names in database must be a single string,
    # but we want the columns in the table to be more human-readable.
    tab.rename_columns(
        ['density_e', 'density_H', 'fraction_H_1'],
        ['electron density', 'H density', 'H I fraction']
    )
    # NOTE: Explicit reordering of columns to preserve more intuitive ordering that is not necessarily
    # preserved when pulling directly from the database.
    tab = tab[['height', 'temperature', 'pressure', 'electron density', 'H density', 'H I fraction']]
    # NOTE: Calculating it this way to be consistent with what is already in the table.
    tab['H II fraction'] = 1 - tab['H I fraction']
    if add_helium_parameters:
        # NOTE: Calculating the ionization fractions in equilibrium at the model atmosphere temperatures
        # is faster and more simple than re-interpolating the tabulated ionization fractions.
        helium = fiasco.Element('He', tab['temperature'], hdf5_dbase_root=hdf5_dbase_root, **ion_kwargs)
        ioneq = helium.equilibrium_ionization  # FIXME: This will need to be a function soon!
        for ion in helium:
            tab[f'{ion.ion_name_roman} fraction'] = ioneq[..., ion.charge_state]
        tab[f'{helium.atomic_symbol} abundance'] = helium.abundance*np.ones(tab['temperature'].shape)
    if clip_monotonic_increasing:
        # NOTE: From the temperature minimum, as in the IDL routine ch_interp_atmos
        tab = tab[np.argmin(tab['temperature']):]
        is_increasing = np.diff(np.maximum.accumulate(tab['temperature'])) > 0
        tab = tab[np.append(True, is_increasing)]
    return tab


def get_dem_model(model, hdf5_dbase_root=None):
    """
    Return CHIANTI differential emission measure (DEM) model.

    Parameters
    ----------
    model: `str`
        Name of the CHIANTI DEM model.
    hdf5_dbase_root: path-like, optional
        If not specified, will default to that specified in ``fiasco.defaults``.

    Returns
    -------
    : `~astropy.table.QTable`
        Table of DEM parameters for a given model.
    """
    return _get_model_as_table('dem', model, hdf5_dbase_root=hdf5_dbase_root)


def _get_model_as_table(top_level_path, model, hdf5_dbase_root=None):
    if hdf5_dbase_root is None:
        hdf5_dbase_root = fiasco.defaults['hdf5_dbase_root']
    ds = DataIndexer(hdf5_dbase_root, f'/{top_level_path}')
    if model not in ds.fields:
        raise KeyError(f'Model name {model} not found. Must be one of {', '.join(ds.fields)}')
    return ds[model].as_table()


def get_isoelectronic_sequence(element, hdf5_dbase_root=None):
    """
    List of ions in the isoelectronic sequence of ``element``.

    Ions in the same isoelectronic sequence, that is, ions that have the
    same number of bound electrons, :math:`Z - z`, often share common properties
    despite having different charge states and being from different elements.
    These so-called isoelectronic sequences are typically denoted by the element
    with an atomic number equal to the number of bound electrons, e.g. C II is in
    the boron isoelectronic sequence or equivalently may be said to be boron-like.
    Given the name of a sequence, as denoted by an element label, this function
    returns a list of all ions in that sequence.

    Parameters
    ----------
    element: `str`, `int`
        Name of sequence. Can be either the full name (e.g. "hydrogren"),
        the atomic symbol (e.g. "H") or the atomic number (e.g. 1)
    hdf5_dbase_root: path-like, optional
        If not specified, will default to that specified in ``fiasco.defaults``.
    """
    Z_iso = plasmapy.particles.atomic_number(element)
    all_ions = list_ions(hdf5_dbase_root=hdf5_dbase_root)

    def _is_in_sequence(ion):
        Z, z = parse_ion_name(ion)
        return Z_iso == (Z - z + 1)

    return [ion for ion in all_ions if _is_in_sequence(ion)]


@u.quantity_input
def proton_electron_ratio(temperature: u.K, **kwargs):
    """
    Calculate ratio between proton and electron densities as a function of temperature
    according to Eq. 7 of :cite:t:`young_chianti-atomic_2003`.

    Parameters
    ----------
    temperature : `~astropy.units.Quantity`

    See Also
    --------
    fiasco.Ion : Accepts same keyword arguments for setting database and dataset names
    """
    # Import here to avoid circular imports
    from fiasco import log

    # NOTE: Set this to avoid infinite recursion. The exact value is arbitrary because it
    # is not used in this calculation.
    kwargs['proton_electron_ratio'] = 0.0
    h_2 = fiasco.Ion('H +1', temperature, **kwargs)
    numerator = h_2.abundance * h_2._ion_fraction[h_2._instance_kwargs['ionization_fraction']]['ionization_fraction']
    denominator = u.Quantity(np.zeros(numerator.shape))
    abund_file = h_2._instance_kwargs['abundance']
    ionization_file = h_2._instance_kwargs['ionization_fraction']
    for ion_name in list_ions(hdf5_dbase_root=h_2.hdf5_dbase_root, sort=False, base_rep=True):
        # NOTE: Using IonBase to avoid the overhead of repeatedly constructing an Ion object.
        ion = fiasco.base.IonBase(ion_name,
                                  hdf5_dbase_root=h_2._instance_kwargs['hdf5_dbase_root'],
                                  safe_mode=False)
        try:
            abundance = ion._abund[abund_file]
        except KeyError:
            log.warning(
                f'Not including {ion.ion_name_roman}. Abundance not available from {abund_file}.')
            continue
        # NOTE: We use ._ion_fraction here rather than .ionization_fraction to avoid
        # doing an interpolation to the temperature array every single time and instead only
        # interpolate once at the end.
        # It is assumed that the ionization_fraction temperature array for each ion is the same.
        try:
            ion_fraction_ds = ion._ion_fraction[ionization_file]
        except KeyError:
            log.warning(
                f'Not including {ion.ion_name}. Ionization fraction not available from {ionization_file}.')
            continue
        else:
            ionization_fraction = ion_fraction_ds['ionization_fraction']
            t_ionization_fraction = ion_fraction_ds['temperature']
        denominator += ionization_fraction * abundance * ion.charge_state

    ratio = numerator / denominator
    f_interp = interp1d(t_ionization_fraction.to(temperature.unit).value,
                        ratio.value,
                        kind='linear',
                        bounds_error=False,
                        fill_value=(ratio[0], ratio[-1]))

    return u.Quantity(f_interp(temperature.value))


@u.quantity_input(density=u.cm**(-3))
def line_ratio(ion, numerator, denominator, density: u.cm**(-3), **kwargs):
    """
    Theoretical line ratio for one or more bound-bound transitions as a function of temperature and density.

    Parameters
    ----------
    ion : `~fiasco.Ion`
        Ion used to compute the contribution function.
    numerator, denominator : array-like of `~astropy.units.Quantity`, `str` or mix of both
        Bound-bound transition wavelengths or transition labels for the numerator
        and denominator. If multiple transitions are provided, their contribution
        functions are summed before taking the ratio. Transition labels must exactly match
        entries in ``ion.transitions.label[ion.transitions.is_bound_bound]``.
    density : `~astropy.units.Quantity`
        Electron number density.
    **kwargs
        Passed to :meth:`~fiasco.Ion.contribution_function`.

    Returns
    -------
    `~astropy.units.Quantity`
        The line ratio with shape ``(n_temperature, n_density)`` for independent
        density arrays or ``(n_temperature, 1)`` for ``couple_density_to_temperature=True``.
        Points where the denominator vanishes are returned as `~numpy.nan`.
    """
    numerator_idx = _transition_indices(ion, numerator)
    denominator_idx = _transition_indices(ion, denominator)
    contribution = ion.contribution_function(density, **kwargs)
    numerator_term = contribution[..., numerator_idx].sum(axis=-1)
    denominator_term = contribution[..., denominator_idx].sum(axis=-1)
    ratio = np.full(numerator_term.shape, np.nan)
    np.divide(
        numerator_term.value,
        denominator_term.value,
        out=ratio,
        where=denominator_term.value!=0.0,
    )
    return u.Quantity(ratio, numerator_term.unit / denominator_term.unit)


def _transition_indices(ion, transitions):
    # NOTE: This conditional avoids implicit type conversion of Quantity arrays to strings
    if not isinstance(transitions, list):
        transitions = np.atleast_1d(transitions)
    wavelengths = ion.transitions.wavelength[ion.transitions.is_bound_bound]
    labels = ion.transitions.label[ion.transitions.is_bound_bound]
    indices = []
    for transition in transitions:
        if isinstance(transition, u.Quantity):
            index = np.argmin(np.abs((wavelengths - transition).to('Angstrom')))
        elif isinstance(transition, str):
            index = np.flatnonzero(labels==transition)
            if index.size == 0:
                raise ValueError(f'No bound-bound transition found for label "{transition}".')
            index = index[0]
        indices.append(index)
    return np.array(indices, dtype=int)
