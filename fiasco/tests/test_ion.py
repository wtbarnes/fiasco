"""
Test ion functionality
"""
import astropy.units as u
import numpy as np
import pytest

from fractions import Fraction

import fiasco

from fiasco.util.exceptions import MissingDatasetException

temperature = np.logspace(5, 8, 100)*u.K


@pytest.fixture
def ion(hdf5_dbase_root):
    return fiasco.Ion('Fe 5', temperature, hdf5_dbase_root=hdf5_dbase_root)


@pytest.fixture
def another_ion(hdf5_dbase_root):
    return fiasco.Ion('Fe 6', temperature, hdf5_dbase_root=hdf5_dbase_root)


@pytest.fixture
def h1(hdf5_dbase_root):
    return fiasco.Ion('H 1', temperature, hdf5_dbase_root=hdf5_dbase_root)


@pytest.fixture
def fe2(hdf5_dbase_root):
    return fiasco.Ion('Fe 2', temperature, hdf5_dbase_root=hdf5_dbase_root)

@pytest.fixture
def fe10(hdf5_dbase_root):
    return fiasco.Ion('Fe 10', temperature, hdf5_dbase_root=hdf5_dbase_root)


@pytest.fixture
def c2(hdf5_dbase_root):
    return fiasco.Ion('C II', temperature, hdf5_dbase_root=hdf5_dbase_root)


@pytest.fixture
def c4(hdf5_dbase_root):
    return fiasco.Ion('C IV', temperature, hdf5_dbase_root=hdf5_dbase_root)


@pytest.fixture
def c5(hdf5_dbase_root):
    return fiasco.Ion('C V', temperature, hdf5_dbase_root=hdf5_dbase_root)


@pytest.fixture
def c6(hdf5_dbase_root):
    return fiasco.Ion('C VI', temperature, hdf5_dbase_root=hdf5_dbase_root)


@pytest.fixture
def n4(hdf5_dbase_root):
    # NOTE: This ion was added because there are more levels listed in elvlc than in wgfa.
    # It is used in test_n_levels.
    return fiasco.Ion('N 4', temperature, hdf5_dbase_root=hdf5_dbase_root)


@pytest.fixture
def fe17(hdf5_dbase_root):
    return fiasco.Ion('Fe XVII', temperature, hdf5_dbase_root=hdf5_dbase_root)


@pytest.fixture
def fe20(hdf5_dbase_root):
    # Fe XX has level-resolved ionization rates and, in v8, recombination rates.
    return fiasco.Ion('Fe XX', temperature, hdf5_dbase_root=hdf5_dbase_root)


@pytest.fixture
def atmosphere(hdf5_dbase_root):
    return fiasco.get_atmosphere_model('avrett_atmosphere', hdf5_dbase_root=hdf5_dbase_root)


def test_new_instance(ion):
    abundance = ion._instance_kwargs['abundance']
    new_ion = ion._new_instance()
    for k in new_ion._instance_kwargs:
        if k != 'proton_electron_ratio':
            assert new_ion._instance_kwargs[k] == ion._instance_kwargs[k]
    assert u.allclose(new_ion.proton_electron_ratio, ion.proton_electron_ratio, rtol=0)
    assert u.allclose(new_ion.temperature, ion.temperature, rtol=0)
    new_ion = ion._new_instance(temperature=ion.temperature[:1])
    assert u.allclose(new_ion.temperature, ion.temperature[:1])
    new_ion = ion._new_instance(abundance='sun_coronal_1992_feldman')
    assert new_ion._instance_kwargs['abundance'] == 'sun_coronal_1992_feldman'
    assert ion._instance_kwargs['abundance'] == abundance


@pytest.mark.parametrize(('index', 'length'),[
    (0,0), (np.s_[:5],5), ([1,5,10],3)
])
def test_level_indexing(ion, index, length):
    levels = ion[index]
    assert isinstance(levels, fiasco.Levels)
    assert len(levels) == length
    assert levels.__repr__() == fiasco.Levels(ion._elvlc, index=index).__repr__()


@pytest.mark.requires_dbase_version('>= 8')
def test_level(ion):
    level = ion[0]
    assert isinstance(level, fiasco.Levels)
    assert level.multiplicity == 5
    assert level.spin == 2
    assert level.weight == 1
    assert level.total_angular_momentum == 0
    assert level.orbital_angular_momentum_label == 'D'
    assert level.orbital_angular_momentum == 2
    assert level.is_observed
    assert len(level.label) == 1
    assert level.label[0] == '3d4 5D0'


@pytest.mark.parametrize(('ion_name', 'n_levels'), [
    # NOTE: The expected number of levels may change depending on the database version
    # When they do, use a marker per parameterization to mark which ones apply to which
    # version.
    # NOTE: These ions are chosen because they cover the different cases of how to choose
    # the number of atomic levels in a model based upon the available atomic data.
    ('Fe V', 34),
    ('N IV', 136),
    ('Ar XVIII', 24),
    ('Ti XXII', 0),
    ('C IV', 923),
])
def test_n_levels(ion_name, n_levels, hdf5_dbase_root):
    test_ion = fiasco.Ion(ion_name, temperature, hdf5_dbase_root=hdf5_dbase_root)
    test_ion.n_levels == n_levels


def test_level_energy_parsing(fe10):
    # Test falling back to theoretical energies if energies are not observed
    for i, level in enumerate(fe10):
        if level.is_observed:
            assert u.allclose(level.energy, fe10._elvlc['E_obs'][i].to('erg', equivalencies=u.spectral()))
        else:
            assert fe10._elvlc['E_obs'][i].to_value('cm-1') == -1
            assert u.allclose(level.energy, fe10._elvlc['E_th'][i].to('erg', equivalencies=u.spectral()))

def test_transition_label(ion):
    transition_index = np.arange(ion.n_transitions)
    upper_index = ion.transitions.upper_level[transition_index]
    lower_index = ion.transitions.lower_level[transition_index]
    upper_config_dbase = ion._elvlc['config'][upper_index-1]
    lower_config_dbase = ion._elvlc['config'][lower_index-1]
    upper_multiplicity_dbase = ion._elvlc['multiplicity'][upper_index-1]
    lower_multiplicity_dbase = ion._elvlc['multiplicity'][lower_index-1]
    upper_J_dbase = ion._elvlc['J'][upper_index-1]
    lower_J_dbase = ion._elvlc['J'][lower_index-1]
    upper_L_label_dbase = ion._elvlc['L_label'][upper_index - 1]
    lower_L_label_dbase = ion._elvlc['L_label'][lower_index - 1]

    zipped = zip(
        upper_config_dbase, upper_multiplicity_dbase, upper_L_label_dbase, upper_J_dbase,
        lower_config_dbase, lower_multiplicity_dbase, lower_L_label_dbase, lower_J_dbase,
    )

    assert np.all(
        ion.transitions.label ==
        np.array([f"{a} {b}{c}{str(Fraction(d.value))} -- {i} {j}{k}{str(Fraction(l.value))}" for a,b,c,d,i,j,k,l in zipped])
    )
    assert np.all(ion.transitions.upper_configuration == upper_config_dbase)
    assert np.all(ion.transitions.lower_configuration == lower_config_dbase)

def test_repr(ion):
    assert 'Fe 5' in ion.__repr__()


def test_repr_scalar_temp(hdf5_dbase_root):
    assert 'Fe 5' in fiasco.Ion('Fe 5', 1e6 * u.K, hdf5_dbase_root=hdf5_dbase_root).__repr__()


def test_ion_properties(ion):
    assert ion.atomic_number == 26
    assert ion.element_name == 'iron'
    assert ion.atomic_symbol == 'Fe'
    assert ion.ion_name == 'Fe 5'


def test_level_properties(ion):
    assert hasattr(ion[0], 'level')
    assert hasattr(ion[0], 'energy')
    assert hasattr(ion[0], 'configuration')


def test_scalar_temperature(hdf5_dbase_root):
    ion = fiasco.Ion('H 1', 1 * u.MK, hdf5_dbase_root=hdf5_dbase_root)
    ionization_fraction = ion.ionization_fraction
    assert ionization_fraction.shape == (1,)
    t_data = ion._ion_fraction[ion._dset_names['ionization_fraction']]['temperature']
    ionization_data = ion._ion_fraction[ion._dset_names['ionization_fraction']]['ionization_fraction']
    i_t = np.where(t_data == ion.temperature)
    assert u.allclose(ionization_fraction, ionization_data[i_t])


def test_no_elvlc_raises_index_error(hdf5_dbase_root):
    with pytest.raises(IndexError):
        fiasco.Ion('H 2', temperature, hdf5_dbase_root=hdf5_dbase_root)[0]


def test_ionization_fraction(ion):
    t_data = ion._ion_fraction[ion._dset_names['ionization_fraction']]['temperature']
    ionization_data = ion._ion_fraction[ion._dset_names['ionization_fraction']]['ionization_fraction']
    ion_at_nodes = ion._new_instance(temperature=t_data)
    assert u.allclose(ion_at_nodes.ionization_fraction, ionization_data, rtol=1e-6)


def test_ionization_fraction_positive(ion):
    assert np.all(ion.ionization_fraction >= 0)


def test_ionization_fraction_out_bounds_is_nan(ion):
    t_data = ion._ion_fraction[ion._dset_names['ionization_fraction']]['temperature']
    t_out_of_bounds = t_data[[0,-1]] + [-100, 1e6] * u.K
    ion_out_of_bounds = ion._new_instance(temperature=t_out_of_bounds)
    assert np.isnan(ion_out_of_bounds.ionization_fraction).all()


def test_formation_temperature(ion):
    assert ion.formation_temperature == ion.temperature[np.argmax(ion.ionization_fraction)]


def test_abundance(ion):
    assert ion.abundance.dtype == np.dtype('float64')
    # This value has not been tested for correctness
    assert u.allclose(ion.abundance, 0.0001258925411794166)


@pytest.mark.requires_dbase_version('>= 8')
def test_proton_collision(fe10):
    rate = fe10.proton_collision_excitation_rate
    assert u.allclose(rate[0, 0], 5.79655635e-13 * u.cm**3 / u.s)

    rate = fe10.proton_collision_deexcitation_rate
    assert u.allclose(rate[0, 0], 1.45273408e-12 * u.cm**3 / u.s)


def test_missing_abundance(hdf5_dbase_root):
    _ion = fiasco.Ion('Li 1',
                      temperature,
                      abundance='sun_coronal_1992_feldman',
                      hdf5_dbase_root=hdf5_dbase_root)
    with pytest.raises(MissingDatasetException):
        _ion.abundance

def test_ionization_potential(ion):
    assert ion.ionization_potential.dtype == np.dtype('float64')
    # This value has not been tested for correctness
    assert u.allclose(ion.ionization_potential, 1.2017997435751017e-10 * u.erg)


def test_missing_ionization_potential(hdf5_dbase_root):
    ion = fiasco.Ion('Fe 27', temperature, hdf5_dbase_root=hdf5_dbase_root)
    with pytest.raises(MissingDatasetException):
        _ = ion.ionization_potential


@pytest.mark.requires_dbase_version('>= 8')
def test_level_populations(ion):
    pop = ion.level_populations(1e8 * u.cm**-3)
    assert pop.shape == ion.temperature.shape + (1,) + ion._elvlc['level'].shape
    # This value has not been checked for correctness
    assert u.allclose(pop[0, 0, 0], 0.0111415407)
    # Check that the total populations are normalized to 1 for all temperatures
    assert u.allclose(pop.squeeze().sum(axis=1), 1, atol=None, rtol=1e-10)


@pytest.mark.requires_dbase_version('>= 8')
def test_level_populations_proton_data_toggle(ion):
    # Fe V has no psplups data so the toggle should have no effect
    lp_protons = ion.level_populations(1e9*u.cm**(-3), include_protons=True)
    lp_no_protons = ion.level_populations(1e9*u.cm**(-3), include_protons=False)
    assert u.allclose(lp_protons, lp_no_protons, atol=0, rtol=0)


@pytest.mark.requires_dbase_version('>= 8')
@pytest.mark.parametrize('ion_fixture_name', ['c5', 'c6'])
def test_radiative_decay_includes_two_photon_rate_once(request, ion_fixture_name):
    # In He-like ions, two-photon emission is the only decay from 1s2s 1S0 to the ground level.
    # In H-like ions, 2s 2S1/2 also decays to the ground level by an M1 transition, which is a
    # separate entry for the same pair of levels. Each entry should be counted exactly once.
    ion = request.getfixturevalue(ion_fixture_name)
    transitions = ion.transitions
    lower, = transitions.lower_level[transitions.is_twophoton]
    upper, = transitions.upper_level[transitions.is_twophoton]
    is_same_levels = np.logical_and(transitions.lower_level == lower, transitions.upper_level == upper)
    assert u.allclose(ion._rate_matrix_radiative_decay[lower-1, upper-1], transitions.A[is_same_levels].sum())


@pytest.mark.requires_dbase_version('>= 8')
def test_radiative_decay_uses_last_of_repeated_transitions(c5):
    # Some pairs of levels in He-like ions are listed more than once. As in the IDL code,
    # only the last entry, rather than the sum, is used when computing the level populations.
    level_pairs = np.stack([c5.transitions.lower_level, c5.transitions.upper_level], axis=1)
    unique_level_pairs, counts = np.unique(level_pairs, axis=0, return_counts=True)
    if not (counts > 1).any():
        pytest.skip('No repeated transitions in this version of the database.')
    lower, upper = unique_level_pairs[counts > 1][0]
    is_repeated = np.all(level_pairs == [lower, upper], axis=1)
    assert u.allclose(c5._rate_matrix_radiative_decay[lower-1, upper-1], c5.transitions.A[is_repeated][-1])


@pytest.mark.requires_dbase_version('>= 8')
def test_contribution_function(ion):
    cont_func = ion.contribution_function(1e7 * u.cm**-3)
    wvl_bb = ion.transitions.wavelength[ion.transitions.is_bound_bound]
    assert cont_func.shape == ion.temperature.shape + (1, ) + wvl_bb.shape
    # This value has not been tested for correctness
    assert u.allclose(cont_func[0, 0, 0], 2.44371120e-30 * u.cm**3 * u.erg / u.s)


@pytest.mark.requires_dbase_version('>= 8')
@pytest.mark.parametrize(('density', 'use_coupling'), [
    ([1e9,] * u.cm**(-3), False),
    ([1e8, 1e9, 1e10] * u.cm**(-3), False),
    (None, True)
])
def test_emissivity_shape(c6, density, use_coupling):
    # NOTE: Explicitly testing C VI here because it has a psplups file
    # and thus will compute the proton rates as well which have a specific
    # codepath for coupled density/temperature.
    # NOTE: Test that coupled temperature/density appropriately propagate through
    # and that resulting quantity has the right shape.
    # Using the emissivity quantity here because it is the highest level
    # product that needs to manipulate the density. This will implicitly test the
    # contribution function as well.
    if use_coupling:
        pressure = 1e15 * u.K * u.cm**(-3)
        density = pressure / c6.temperature
        density_shape = (1,)
    else:
        density_shape = density.shape
    emiss = c6.emissivity(density, couple_density_to_temperature=use_coupling)
    wavelength = c6.transitions.wavelength[c6.transitions.is_bound_bound]
    assert emiss.shape == c6.temperature.shape + density_shape + wavelength.shape


@pytest.mark.requires_dbase_version('>= 8')
def test_coupling_unequal_dimensions_exception(ion):
    with pytest.raises(ValueError, match='Temperature and density must be of equal length'):
        _ = ion.level_populations([1e7, 1e8]*u.cm**(-3), couple_density_to_temperature=True)


@pytest.mark.requires_dbase_version('>= 8')
def test_level_populations_correction(fe20, dbase_version):
    density = 1e9 * u.cm**(-3)
    pops_with_correction = fe20.level_populations(density).squeeze()
    pops_no_correction = fe20.level_populations(density, include_level_resolved_rate_correction=False).squeeze()
    assert u.allclose(pops_with_correction.sum(axis=1), 1, atol=None, rtol=1e-15)
    assert u.allclose(pops_no_correction.sum(axis=1), 1, atol=None, rtol=1e-15)

    # The ground level is never corrected. Ratios to it cancel the rescaling
    # applied to all levels when the corrected populations are normalized.
    changed = ~u.isclose(pops_with_correction / pops_with_correction[:, :1],
                         pops_no_correction / pops_no_correction[:, :1],
                         atol=0.0, rtol=1e-5)
    changed_levels = np.flatnonzero(changed.any(axis=0)) + 1
    ionization_levels = fe20._cilvl['upper_level']
    recombination_levels = fe20._reclvl['upper_level'] if dbase_version.major == 8 else []
    np.testing.assert_array_equal(changed_levels, np.union1d(ionization_levels, recombination_levels))


@pytest.mark.requires_dbase_version('>= 8')
def test_level_resolved_ionization_rate_extrapolation(fe20):
    # As in the IDL code, the ionization rate is extrapolated below the temperature range of
    # the data as a power law through the first two points and is zero above it.
    temperature_data = fe20._cilvl['temperature'][0]
    rate_data = fe20._cilvl['ionization_rate'][0]
    rate = fe20._level_resolved_rates_interpolation(
        fe20._cilvl['temperature'],
        fe20._cilvl['ionization_rate'],
        log_space=True,
        fill_below='extrapolate',
        fill_above=0.0,
    )
    index = np.log(rate_data[1]/rate_data[0]) / np.log(temperature_data[1]/temperature_data[0])
    is_below = fe20.temperature < temperature_data[0]
    assert u.allclose(rate[is_below, 0],
                      rate_data[0] * (fe20.temperature[is_below]/temperature_data[0])**index)
    assert (rate[fe20.temperature > temperature_data[-1], 0] == 0).all()


@pytest.mark.requires_dbase_version('>= 8')
def test_level_resolved_recombination_rate_extrapolation(c6):
    # As in the IDL code, the recombination rate is extrapolated above the temperature range
    # of the data as a power law through the last two points.
    temperature_data = c6._reclvl['temperature'][0]
    rate_data = c6._reclvl['recombination_rate'][0]
    rate = c6._level_resolved_rates_interpolation(
        c6._reclvl['temperature'],
        c6._reclvl['recombination_rate'],
        log_space=True,
        fill_below=0.0,
        fill_above='extrapolate',
    )
    index = np.log(rate_data[-1]/rate_data[-2]) / np.log(temperature_data[-1]/temperature_data[-2])
    is_above = c6.temperature > temperature_data[-1]
    assert u.allclose(rate[is_above, 0],
                      rate_data[-1] * (c6.temperature[is_above]/temperature_data[-1])**index)


@pytest.mark.requires_dbase_version('>= 8')
def test_level_populations_correction_fe17(fe17):
    # Fe XVII has both ionization and recombination corrections in every database since v8.
    density = 1e9 * u.cm**(-3)
    original = fe17.level_populations(density, include_level_resolved_rate_correction=False).squeeze()
    corrected = fe17.level_populations(density).squeeze()
    assert u.allclose(original.sum(axis=1), 1, rtol=1e-15)
    assert u.allclose(corrected.sum(axis=1), 1, rtol=1e-15)

    # Scale the uncorrected populations by the change in the ground level to undo normalization.
    scaled = original * (corrected[:, :1] / original[:, :1])
    levels = np.union1d(fe17._cilvl['upper_level'], fe17._reclvl['upper_level'])
    changed = ~u.isclose(corrected, scaled, atol=0., rtol=1e-10)
    np.testing.assert_array_equal(np.flatnonzero(changed.any(axis=0)) + 1, levels)


def test_level_resolved_rates_too_few_positive_samples(c6):
    table = np.zeros((2, c6.temperature.size)) * u.cm**3 / u.s
    table[1, 5] = 1e-12 * table.unit
    temperatures = np.broadcast_to(c6.temperature.value, table.shape) * u.K
    rates = c6._level_resolved_rates_interpolation(temperatures, table, log_space=True)
    assert u.allclose(rates, table.T, atol=None)


def test_level_resolved_rates_extrapolation_above_does_not_exceed_data(c6):
    # As in the IDL code, a rate that is still rising at the end of the data is not
    # extrapolated above its last value.
    temperature_data = c6.temperature.min() * np.array([[1, 2, 4]])
    rate_data = np.array([[1, 2, 4]]) * 1e-12 * u.cm**3 / u.s
    rate = c6._level_resolved_rates_interpolation(temperature_data,
                                                  rate_data,
                                                  log_space=True,
                                                  fill_above='extrapolate')
    is_above = c6.temperature > temperature_data[0, -1]
    assert is_above.any()
    assert u.allclose(rate[is_above, 0], rate_data[0, -1])


@pytest.mark.requires_dbase_version('>= 9')
def test_two_ion_model_couple_density_temperature(fe20):
    # This is a smoke test to ensure that the temperature-density coupling keyword argument
    # works with the two-ion model keyword.
    p0 = 1e15 * u.cm**(-3) * u.K
    density = p0 / fe20.temperature
    pops = fe20.level_populations(density, couple_density_to_temperature=True, use_two_ion_model=True)
    assert pops.shape[:2] == (fe20.temperature.shape + (1,))


@pytest.mark.requires_dbase_version('>= 8')
def test_emissivity(ion):
    emm = ion.emissivity(1e7 * u.cm**-3)
    wvl_bb = ion.transitions.wavelength[ion.transitions.is_bound_bound]
    assert emm.shape == ion.temperature.shape + (1, ) + wvl_bb.shape
    # This value has not been tested for correctness
    assert u.allclose(emm[0, 0, 0], 2.11898452e-16 * u.erg / u.cm**3 / u.s)


@pytest.mark.requires_dbase_version('>= 8')
@pytest.mark.parametrize('em', [
    1e29 * u.cm**-5,
    [1e29] * u.cm**-5,
    1e29 * np.ones(temperature.shape) * u.cm**-5,
])
def test_intensity(ion, em):
    wave_shape = ion.transitions.wavelength[ion.transitions.is_bound_bound].shape
    intens = ion.intensity(1e7 * u.cm**-3, em)
    assert intens.shape == ion.temperature.shape + (1, ) + wave_shape
    # Test density varying along independent axis
    density = [1e7, 1e9, 1e10] * u.cm**(-3)
    intens = ion.intensity(density, em)
    assert intens.shape == ion.temperature.shape + density.shape + wave_shape
    # Test density varying along same axis as temperature
    density = 1e15 * u.K * u.cm**(-3) / ion.temperature
    intens = ion.intensity(density, em, couple_density_to_temperature=True)
    assert intens.shape == ion.temperature.shape + (1, ) + wave_shape


@pytest.mark.parametrize(('rate_name','answer'), [
    # NOTE: The expected values have not been tested for correctness and
    # are only meant to indicate whether a value has changed or not.
    ('direct_ionization_rate', 9.362601290430508e-13*u.cm**3 / u.s),
    ('excitation_autoionization_rate', 1.15276786e-12 * u.cm**3 / u.s),
    ('dielectronic_recombination_rate', 1.60593802e-11 * u.cm**3 / u.s),
    ('radiative_recombination_rate', 1.6221634159408823e-12*u.cm**3 / u.s),
])
def test_rates(ion, rate_name, answer):
    rate = getattr(ion, rate_name)()
    assert rate.shape == ion.temperature.shape
    assert u.allclose(rate[0], answer, rtol=1e-6)


@pytest.mark.parametrize(('density', 'answer'), [
    # NOTE: The expected values have not been tested for correctness though
    # both the recombination rates and the suppression factor calculation
    # are already tested against the IDL result.
    (None, 1.60593802e-11 * u.cm**3 / u.s),
    (1e9*u.cm**(-3), 3.6077091e-12* u.cm**3 / u.s),
    (1e15*u.K*u.cm**(-3)/temperature, 2.4619068e-12 * u.cm**3 / u.s),
])
def test_suppressed_dielectronic_recombination_rate(ion, density, answer):
    dr_rate = ion.dielectronic_recombination_rate(density=density)
    assert u.allclose(dr_rate[0], answer)


def test_radiative_recombination_rate_single_temperature(hdf5_dbase_root):
    ion = fiasco.Ion('Fe 5', [1e6]*u.K, hdf5_dbase_root=hdf5_dbase_root)
    assert ion.radiative_recombination_rate().shape == ion.temperature.shape


def test_excitation_autoionization_rate_without_scaling(hdf5_dbase_root):
    # Cl III has an easplups file but no scaling factors in diparams.
    cl3 = fiasco.Ion('Cl III', temperature, hdf5_dbase_root=hdf5_dbase_root)
    ea = cl3.excitation_autoionization_rate()
    assert ea.shape == cl3.temperature.shape
    assert ea.unit == u.cm**3 / u.s
    assert np.all(ea == 0)
    direct = cl3.direct_ionization_rate()
    assert np.all(direct > 0)
    assert u.allclose(cl3.ionization_rate(), direct, rtol=0)
    with pytest.raises(MissingDatasetException, match='ealvl'):
        cl3.excitation_autoionization_rate(level_resolved=True)


def test_total_recombination_rate_priority(ion):
    # This tests that in cases where the total recombination data in the trparams
    # files is available that it is prioritized over the sum of the DR and RR rates.
    # This is the case for this ion because Fe V has total recombination rate data
    # available.
    recomb_rate = ion.recombination_rate()
    tot_recomb_rate = ion._total_recombination_rate
    assert np.all(recomb_rate == tot_recomb_rate)


def test_free_free(ion):
    emission = ion.free_free(200 * u.Angstrom)
    assert emission.shape == ion.temperature.shape + (1, )
    # This value has not been tested for correctness
    assert u.allclose(emission[0], 2.17152182e-28 * u.cm**3 * u.erg / u.Angstrom / u.s)


@pytest.mark.parametrize(('index','expected'),
                        [(0, 1.79093013e-22),
                        (75, 3.06577525e-21), ])
def test_free_free_radiative_loss(h1, fe20, index, expected):
    assert fe20.free_free_radiative_loss().shape == fe20.temperature.shape
    assert u.allclose(h1.free_free_radiative_loss(), 0.0 * u.erg * u.cm**3 / u.s)
    # This value has not been tested for correctness
    assert u.isclose(fe20.free_free_radiative_loss()[index], expected * u.erg * u.cm**3 / u.s)


@pytest.mark.requires_dbase_version('>= 9.0.1')
@pytest.mark.parametrize(('index','expected'),
                        [(0, 1.79093013e-22),
                        (75, 3.05628894e-21), ])
def test_free_free_radiative_loss_itoh(h1, fe20, index, expected):
    """
    For database versions >= 9.0.1, the Itoh Gaunt factors give a different
    result for the free-free radiative loss at temperature > 1 MK.
    See https://github.com/wtbarnes/fiasco/issues/248.
    """
    assert fe20.free_free_radiative_loss(use_itoh=True).shape == fe20.temperature.shape
    assert u.allclose(h1.free_free_radiative_loss(use_itoh=True), 0.0 * u.erg * u.cm**3 / u.s)
    # This value has not been tested for correctness
    assert u.isclose(fe20.free_free_radiative_loss(use_itoh=True)[index], expected * u.erg * u.cm**3 / u.s)


def test_free_bound(ion):
    emission = ion.free_bound(200 * u.Angstrom)
    assert emission.shape == ion.temperature.shape + (1, )
    # This value has not been tested for correctness
    assert u.allclose(emission[0, 0], 9.79e-26 * u.cm**3 * u.erg / u.Angstrom / u.s, rtol=1e-2)


def test_free_bound_edge_behavior(ion):
    # This tests that the free bound continuum is zero at wavelengths that are above all of the
    # ionization edges and non-zero when below at least one of the ionization edges
    E_fblvl = np.where(np.logical_and(ion._fblvl['E_obs']==0, ion._fblvl['level']>1),
                       ion._fblvl['E_th'],
                       ion._fblvl['E_obs'])
    E_ionize = ion.ionization_potential - E_fblvl.to('erg', equivalencies=u.spectral())
    w_above = (E_ionize.max()*1.01).to('Angstrom', equivalencies=u.spectral())
    emission = ion.free_bound(w_above)
    assert (emission.squeeze() > 0).all()
    w_below = (E_ionize.min()*0.99).to('Angstrom', equivalencies=u.spectral())
    emission = ion.free_bound(w_below)
    assert (emission.squeeze() == 0).all()


def test_free_bound_radiative_loss(ion, h1):
    assert ion.free_bound_radiative_loss().shape == ion.temperature.shape
    assert u.allclose(h1.free_bound_radiative_loss(), 0.0 * u.erg * u.cm**3 / u.s)
    # This value has not been tested for correctness
    assert u.isclose(ion.free_bound_radiative_loss()[20], 1.977311794139327e-23 * u.erg * u.cm**3 / u.s)


@pytest.mark.parametrize(('ion_fixture_name', 'include_protons', 'expected'), [
    ('c4', False, 0.0 * u.cm**3 * u.erg / u.Angstrom / u.s),
    # The two-photon test currently fails for dbase_version >= 9 because it is missing c_5.reclvl
    pytest.param(
        'c5', False, 4.11792832e-25 * u.cm**3 * u.erg / u.Angstrom / u.s,
        marks=pytest.mark.requires_dbase_version('>= 8', '<= 8.0.7')
    ),
    pytest.param(
        'c6', False, 8.23092940e-26 * u.cm**3 * u.erg / u.Angstrom / u.s,
        marks=pytest.mark.requires_dbase_version('>= 8')
    ),
])
def test_two_photon(request, ion_fixture_name, include_protons, expected):
    ion = request.getfixturevalue(ion_fixture_name)
    emission = ion.two_photon(200 * u.Angstrom, electron_density=1e10 * u.cm**(-3), include_protons=include_protons)
    assert emission.shape == ion.temperature.shape + (1, 1)
    assert u.allclose(emission[30, 0, 0], expected)


@pytest.mark.requires_dbase_version('>= 8')
@pytest.mark.parametrize(('density', 'couple_density_to_temperature', 'expected_shape'), [
    (1e9*u.cm**(-3), False, (1,)),
    ([1e9,]*u.cm**(-3), False, (1,)),
    ([1e8, 1e9, 1e10]*u.cm**(-3), False, (3,)),
    (1e9*u.cm**(-3)*np.ones((100,)), True, (1,)),
])
def test_two_photon_density_shape(c5, density, couple_density_to_temperature, expected_shape):
    wavelength = np.linspace(20, 100, 5) * u.AA
    emission = c5.two_photon(wavelength, density, couple_density_to_temperature=couple_density_to_temperature)
    assert emission.shape == c5.temperature.shape+expected_shape+wavelength.shape


@pytest.mark.requires_dbase_version('>= 8')
def test_two_photon_includes_protons_by_default(c6):
    # Proton collisions depopulate the upper level of the two-photon transition at high densities
    kwargs = {'wavelength': 200 * u.Angstrom, 'electron_density': 1e12 * u.cm**(-3)}
    emission = c6.two_photon(**kwargs)
    assert u.allclose(emission, c6.two_photon(include_protons=True, **kwargs))
    assert np.all(emission < c6.two_photon(include_protons=False, **kwargs))


def test_free_bound_no_recombining(h1):
    # This is test the case where there is no data available for the recombining
    # ion (H 2)
    emission = h1.free_bound(200 * u.Angstrom)
    assert emission.shape == h1.temperature.shape + (1, )
    # This value has not been tested for correctness
    assert u.allclose(emission[0, 0], 1.961e-28 * u.cm**3 * u.erg / u.Angstrom / u.s, rtol=1e-3)


def test_add_ions(ion, another_ion):
    collection = ion + another_ion
    assert isinstance(collection, fiasco.IonCollection)
    assert collection[0] == ion
    assert collection[1] == another_ion


def test_radd_ions(ion, another_ion):
    collection = another_ion + ion
    assert isinstance(collection, fiasco.IonCollection)
    assert collection[1] == ion
    assert collection[0] == another_ion


@pytest.mark.requires_dbase_version('>= 8')
def test_transitions(ion):
    trans = ion.transitions
    assert isinstance(trans, fiasco.Transitions)
    assert len(trans) == 361
    # These values have not been tested for correctness
    assert not trans.is_twophoton[0]
    assert not trans.is_autoionization[0]
    assert trans.is_bound_bound[0]
    assert trans.is_observed[0]
    assert u.allclose(trans.A[0], 0.000155 / u.s)
    assert u.allclose(trans.wavelength[0], 703729.75 * u.Angstrom)
    assert u.allclose(trans.upper_level[0], 2)
    assert u.allclose(trans.lower_level[0], 1)
    assert u.allclose(trans.delta_energy[0], 2.82273956e-14 * u.erg)


def test_create_ion_without_units_raises_units_error(hdf5_dbase_root):
    with pytest.raises(TypeError):
        fiasco.Ion('Fe 5', temperature.value, hdf5_dbase_root=hdf5_dbase_root)


def test_create_ion_with_wrong_units_raises_unit_conversion_error(hdf5_dbase_root):
    with pytest.raises(u.UnitsError):
        fiasco.Ion('Fe 5', temperature.value*u.s, hdf5_dbase_root=hdf5_dbase_root)


def test_indexing_no_levels(hdf5_dbase_root):
    ion = fiasco.Ion('Fe 1', temperature, hdf5_dbase_root=hdf5_dbase_root)
    print(ion)
    assert [l for l in ion] == []
    with pytest.raises(IndexError, match='No energy levels available for Fe 1'):
        ion[0]


def test_repr_no_levels(hdf5_dbase_root):
    """
    Ensures the repr can be printed without errors even when
    no energy level or transition information is available.
    """
    assert fiasco.Ion('Fe 1', temperature, hdf5_dbase_root=hdf5_dbase_root).__repr__


def test_next_ion(ion):
    next_ion = ion.next_ion()
    assert next_ion.ionization_stage == ion.ionization_stage + 1
    assert next_ion.atomic_number == ion.atomic_number


def test_previous_ion(ion):
    prev_ion = ion.previous_ion()
    assert prev_ion.ionization_stage == ion.ionization_stage - 1
    assert prev_ion.atomic_number == ion.atomic_number


def test_has_dataset(ion, c6):
    # Fe 5 has energy level data
    assert ion._has_dataset('elvlc')
    # Fe 5 has no proton data
    assert not ion._has_dataset('psplups')
    # C VI has no dielectronic data
    assert not c6._has_dataset('dielectronic_elvlc')


@pytest.mark.parametrize(('value', 'dset'),[
    (0.0001258925411794166, 'sun_coronal_1992_feldman_ext'),
    (2.818382931264455e-05, 'sun_photospheric_2007_grevesse'),
    (1e-3, None),
])
def test_abundance_setter(ion, value, dset):
    ion.abundance = value if dset is None else dset
    assert u.allclose(ion.abundance, value)
    assert ion._dset_names['abundance'] == dset
    assert ion._instance_kwargs['abundance'] == (value if dset is None else dset)


@pytest.mark.parametrize(('ioneq_input', 'ioneq_output'),[
    ('mazzotta_etal', [0.5888, 0.57232915, 0.53645684]),
    (np.zeros((100,)), [0, 0, 0]),
    (0.1, [0.1, 0.1, 0.1])
])
def test_ionization_fraction_setter(ion, ioneq_input, ioneq_output):
    ion.ionization_fraction = ioneq_input
    assert u.allclose(ion.ionization_fraction[:3], ioneq_output)
    if isinstance(ioneq_input, str):
        assert ion._dset_names['ionization_fraction'] == ioneq_input
        assert ion._instance_kwargs['ionization_fraction'] == ioneq_input
    else:
        assert ion._dset_names['ionization_fraction'] is None
        assert u.allclose(ion._instance_kwargs['ionization_fraction'], ioneq_input)


@pytest.mark.parametrize('value', [
    0.83,
    0.83 * np.ones(temperature.shape),
])
def test_proton_electron_ratio_setter(ion, value):
    ion.proton_electron_ratio = value
    assert ion.proton_electron_ratio.shape == ion.temperature.shape
    assert u.allclose(ion.proton_electron_ratio, value)
    new_ion = ion._new_instance(proton_electron_ratio=value)
    assert new_ion.proton_electron_ratio.shape == new_ion.temperature.shape
    assert u.allclose(new_ion.proton_electron_ratio, value)


def test_proton_electron_ratio_calculated_on_first_use(hdf5_dbase_root, monkeypatch):
    calls = []
    calculate_ratio = fiasco.ions.proton_electron_ratio

    def count_calls(*args, **kwargs):
        calls.append(args)
        return calculate_ratio(*args, **kwargs)

    monkeypatch.setattr(fiasco.ions, 'proton_electron_ratio', count_calls)
    ion = fiasco.Ion('Fe 5', temperature, hdf5_dbase_root=hdf5_dbase_root)
    # Neither building an ion nor building another one from it needs the ratio
    ion.next_ion()
    ion._new_instance(temperature=temperature[:1])
    assert len(calls) == 0
    ratio = ion.proton_electron_ratio
    assert len(calls) == 1
    assert u.allclose(ratio, fiasco.proton_electron_ratio(temperature, hdf5_dbase_root=hdf5_dbase_root), rtol=0)
    # Once calculated, it is kept and passed on to the ions built from this one
    assert u.allclose(ion.proton_electron_ratio, ratio, rtol=0)
    assert u.allclose(ion.next_ion().proton_electron_ratio, ratio, rtol=0)
    assert len(calls) == 1


def test_proton_electron_ratio_of_datasets_at_build(hdf5_dbase_root):
    # The ratio is that of the datasets the ion is built with, whenever it is calculated
    ion = fiasco.Ion('Fe 5', temperature, hdf5_dbase_root=hdf5_dbase_root)
    ion.abundance = 1e-3
    ion.ionization_fraction = 0.1 * np.ones(temperature.shape)
    assert u.allclose(ion.proton_electron_ratio,
                      fiasco.proton_electron_ratio(temperature, hdf5_dbase_root=hdf5_dbase_root),
                      rtol=0)


@pytest.mark.requires_dbase_version('>= 8')
def test_level_populations_missing_abundance(hdf5_dbase_root):
    # An error in calculating the ratio is not taken for an ion without proton data
    ion = fiasco.Ion('C 6', temperature[:1], abundance='not_an_abundance', hdf5_dbase_root=hdf5_dbase_root)
    with pytest.raises(MissingDatasetException, match='not_an_abundance'):
        ion.level_populations(1e9 * u.cm**-3)


@pytest.mark.requires_dbase_version('>= 8')
def test_level_populations_without_proton_data(hdf5_dbase_root, monkeypatch):
    # An ion without proton data does not need the ratio
    monkeypatch.setattr(fiasco.ions, 'proton_electron_ratio', None)
    ion = fiasco.Ion('Fe 16', temperature[:1], hdf5_dbase_root=hdf5_dbase_root)
    assert not ion._has_dataset('psplups')
    assert ion.level_populations(1e9 * u.cm**-3).shape == (1, 1, ion.n_levels)


@pytest.mark.requires_dbase_version('>= 8')
def test_emissivity_uses_proton_electron_ratio(ion):
    # Setting the ratio to 0 should zero the emissivity, which is only the case
    # if emissivity uses the (cached) property rather than recomputing the ratio.
    ion.proton_electron_ratio = 0.0
    emm = ion.emissivity(1e7 * u.cm**-3)
    assert u.allclose(emm, 0 * u.erg / u.cm**3 / u.s)


def test_ionization_fraction_setter_exception(ion):
    # This should fail because the input has len>1 but is not the same
    # shape as the temperature array
    with pytest.raises(ValueError):
        ion.ionization_fraction = [0.1,0.2]


@pytest.mark.parametrize(('ip_input', 'ip_output'), [
    ('chianti', 1.2017997435751017e-10*u.erg),
    (1*u.AA**(-1), 12398.419843320024*u.eV),
])
def test_ionization_potential_setter(ion, ip_input, ip_output):
    ion.ionization_potential = ip_input
    assert u.allclose(ion.ionization_potential, ip_output)
    if isinstance(ip_input, str):
        assert ion._dset_names['ionization_potential'] == ip_input
        assert ion._instance_kwargs['ionization_potential'] == ip_input
    else:
        assert ion._dset_names['ionization_potential'] is None
        assert u.allclose(
            ion._instance_kwargs['ionization_potential'],
            ip_input.to('eV', equivalencies=u.equivalencies.spectral()),
        )


def test_ion_mass(fe10, c5):
    assert fe10.mass.unit.physical_type == 'mass'
    assert u.isclose(fe10.mass, 9.27246057e-23*u.g)
    assert u.isclose(c5.mass, 1.9941091e-23*u.g)


@pytest.fixture
def oxygen(hdf5_dbase_root):
    return fiasco.Element('O', 10**4.5*u.K, hdf5_dbase_root=hdf5_dbase_root)


def test_dielectronic_recombination_suppression_different_sequences(oxygen):
    density = np.logspace(0, 15, 30) * u.cm**(-3)
    for ion in oxygen[1:-1]:
        suppression = ion._dielectronic_recombination_suppression(density,
                                                                  couple_density_to_temperature=False)
        assert suppression.shape == density.shape + oxygen.temperature.shape


@pytest.mark.parametrize(('density', 'coupling', 'shape'),[
    (1e10*u.cm**(-3), False, (1,)),
    (1e10*u.cm**(-3), True, ()),
    (10**np.linspace(6,16,20)*u.cm**(-3), False, (20,)),
    (np.logspace(7,15,50)*u.cm**(-3), True, ()),
])
def test_dielectronic_recombination_suppression_density_shapes(density, coupling, shape, hdf5_dbase_root):
    o_6 = fiasco.Ion('O VI', np.logspace(5,7,50)*u.K, hdf5_dbase_root=hdf5_dbase_root)
    suppression = o_6._dielectronic_recombination_suppression(density, couple_density_to_temperature=coupling)
    assert suppression.shape == shape + o_6.temperature.shape



@pytest.mark.requires_dbase_version('>= 11')
@pytest.mark.parametrize(('ion_name', 'n_levels'), [
    # Without recombination rates for each level, the levels below the first one with a strong decay
    ('C I', 6),
    # Otherwise the levels that have recombination rates
    ('C II', 5),
    ('C III', 4),
    ('C IV', 3),
    ('C V', 1),
])
def test_n_levels_metastable(ion_name, n_levels, hdf5_dbase_root):
    ion = fiasco.Ion(ion_name, temperature, hdf5_dbase_root=hdf5_dbase_root)
    assert ion._n_levels_metastable == n_levels


@pytest.mark.requires_dbase_version('>= 8')
@pytest.mark.parametrize('ion_temperature', [
    [5e3, 8e3] * u.K,  # below the tabulated ionization fractions
    [1e6] * u.K,  # far above where He I forms
])
def test_n_levels_metastable_any_temperature(ion_temperature, hdf5_dbase_root):
    # The levels are found at the temperature of the largest tabulated ionization fraction
    ion = fiasco.Ion('He I', ion_temperature, hdf5_dbase_root=hdf5_dbase_root)
    assert ion._n_levels_metastable == 1


def test_bc_ionization_rate(c4):
    rate = c4._bc_ionization_rate()
    assert rate.shape == temperature.shape
    assert u.allclose(rate, c4._bc_ionization_rate(ip=c4.ionization_potential))
    assert u.allclose(rate[[0, 50, 99]], [8.452572e-13, 2.585993e-09, 1.811368e-09]*u.cm**3/u.s)
    # A level that is closer to the continuum is ionized faster, and most of all at low temperatures
    rate_excited = c4._bc_ionization_rate(ip=c4.ionization_potential - c4.levels.energy[1])
    assert np.all(rate_excited > rate)
    assert np.all(np.diff(rate_excited/rate) < 0)


@pytest.mark.requires_dbase_version('>= 11')
@pytest.mark.parametrize(('rate_name', 'n_transitions'), [
    ('charge_transfer_ionization_rate', 5),
    ('charge_transfer_recombination_rate', 7),
])
def test_charge_transfer_rate(c2, atmosphere, rate_name, n_transitions):
    rate = getattr(c2, rate_name)(atmosphere)
    assert rate.shape == temperature.shape + (n_transitions,)
    # There is no charge transfer at the temperatures that the model atmosphere does not reach
    in_atmosphere = temperature <= atmosphere['temperature'].max()
    assert np.all(rate[in_atmosphere] > 0)
    assert np.all(rate[~in_atmosphere] == 0)
    # Nor is there any with an ion that the atmosphere does not have
    for name in ['H I', 'H II', 'He I', 'He II', 'He III']:
        atmosphere[f'{name} fraction'] = 0
    assert np.all(getattr(c2, rate_name)(atmosphere) == 0)


@pytest.mark.requires_dbase_version('>= 11')
@pytest.mark.parametrize('rate_name', ['ionization_rate', 'recombination_rate'])
def test_advanced_model_rate(c2, atmosphere, rate_name):
    rate = getattr(c2, rate_name)
    density = 1e15*u.K*u.cm**(-3)/temperature
    rate_density = rate(density=density)
    assert rate_density.shape == temperature.shape
    assert not u.allclose(rate_density, rate())
    # A scalar is the same density at every temperature
    assert u.allclose(rate(density=density[0])[0], rate_density[0])
    # Charge transfer adds to the rate at the temperatures that the model atmosphere reaches
    rate_atmosphere = rate(density=density, atmosphere=atmosphere)
    in_atmosphere = temperature <= atmosphere['temperature'].max()
    assert np.all(rate_atmosphere[in_atmosphere] > rate_density[in_atmosphere])
    assert u.allclose(rate_atmosphere[~in_atmosphere], rate_density[~in_atmosphere])
    with pytest.raises(ValueError, match='A density is needed'):
        rate(atmosphere=atmosphere)


@pytest.mark.requires_dbase_version('>= 11')
def test_advanced_recombination_without_suppression(c2, atmosphere):
    density = 1e15*u.K*u.cm**(-3)/c2.temperature
    rate = c2.recombination_rate(density, atmosphere, suppress_dielectronic_recombination=False)
    # Turning off suppression restores the missing dielectronic contribution, weighted
    # by the same metastable populations. Charge transfer should cancel in the difference.
    restored = (c2.dielectronic_recombination_rate(level_resolved=True)
                - c2.dielectronic_recombination_rate(density, level_resolved=True))
    expected = c2.recombination_rate(density, atmosphere) + (restored*c2._metastable_level_populations(density)).sum(axis=1)
    assert np.any(restored > 0)
    assert u.allclose(rate, expected, rtol=1e-10)


@pytest.mark.requires_dbase_version('>= 11')
def test_advanced_model_rate_low_density(c2):
    # At a low density every ion is in the ground level, which leaves the rate out of that level
    density = 1e-3*u.cm**(-3)
    assert u.allclose(c2.ionization_rate(density=density), c2._metastable_ionization_rate()[:, 0])
    assert u.allclose(c2.recombination_rate(density=density), c2._metastable_recombination_rate(density)[:, 0])


@pytest.mark.requires_dbase_version('>= 11')
def test_advanced_model_collision_strengths(c2):
    # Only the collision strengths between the levels of the advanced model are scaled
    upper_level = c2._advanced_model_ion._scups['upper_level']
    assert upper_level.max() <= c2._advanced_model_levels
    assert upper_level.size < c2._scups['upper_level'].size


def test_rate_density_without_advanced_model(c6):
    # Without an advanced model, the density only suppresses the dielectronic recombination
    density = 1e12*u.cm**(-3)
    assert u.allclose(c6.ionization_rate(density=density), c6.ionization_rate())
    assert np.all(c6.recombination_rate(density=density) <= c6.recombination_rate())
    assert np.any(c6.recombination_rate(density=density) < c6.recombination_rate())
    assert u.allclose(c6.recombination_rate(density, suppress_dielectronic_recombination=False),
                      c6.recombination_rate())


@pytest.mark.parametrize('ion', ['c2', 'c6'])
@pytest.mark.parametrize('rate_name', ['ionization_rate', 'recombination_rate', 'dielectronic_recombination_rate'])
def test_rate_density_errors(ion, rate_name, request):
    rate = getattr(request.getfixturevalue(ion), rate_name)
    with pytest.raises(ValueError, match='Temperature and density must be of equal length'):
        rate(density=[1e8, 1e9]*u.cm**(-3))
    for density in [0, -1, np.nan, np.inf]:
        with pytest.raises(ValueError, match='The density must be greater than zero and finite'):
            rate(density=density*u.cm**(-3))
