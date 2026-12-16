"""
IDL comparison tests for ionization equilibria
"""
import astropy.units as u
import numpy as np
import pytest

import fiasco

from fiasco.tests.idl.helpers import run_idl_script, version_check
from fiasco.util import parse_ion_name


@pytest.mark.parametrize('ion_name', [
    'H 1',
    'Fe 5',
    'Fe 16',
    'Fe 18',
    'Fe 27',
    'C 1',
    'C 2',
    'C 3',
    'Ca 2',
    'Fe 20',
])
def test_ionization_fraction_from_idl(ion_name, idl_env, dbase_version, chianti_idl_version, hdf5_dbase_root):
    Z, iz = parse_ion_name(ion_name)
    script = """
    ioneq_file = FILEPATH('{{ ionization_fraction }}.ioneq', ROOT_DIR=!xuvtop, SUBDIR='ioneq')
    read_ioneq, ioneq_file, temperature, ioneq, ioneq_ref
    ioneq = ioneq[*,{{Z-1}},{{iz-1}}]
    """
    formatters = {'temperature': lambda x: 10**x*u.K,
                  'ioneq': lambda x: x*u.dimensionless_unscaled}
    idl_result = run_idl_script(idl_env,
                                script,
                                {'ionization_fraction': 'chianti', 'Z': Z, 'iz': iz},
                                ['temperature', 'ioneq'],
                                f'ioneq_{Z}_{iz}',
                                dbase_version,
                                chianti_idl_version,
                                format_func=formatters)
    ion = fiasco.Ion(ion_name,
                     idl_result['temperature'],
                     hdf5_dbase_root=hdf5_dbase_root,
                     ionization_fraction=idl_result['ionization_fraction'])
    assert u.allclose(ion.ionization_fraction, idl_result['ioneq'], rtol=0.0, atol=1e-5)


@pytest.fixture
def temperature():
    return 10**np.arange(5,8,0.05) * u.K


@pytest.mark.parametrize('ion_name', [
    'Ne VII',
    'Al III',
    'Fe I',
    'Fe XI',
    'Fe XII',
    'Fe XVIII',
    'Fe XXIV',
])
@pytest.mark.parametrize(('idl_function', 'fiasco_function', 'rtol'), [
    ('ioniz_rate', 'ionization_rate', 0.05),
    ('recomb_rate', 'recombination_rate', 0.02),
])
def test_rate_from_idl(
    idl_function, fiasco_function, rtol, ion_name, temperature, idl_env, dbase_version, chianti_idl_version, hdf5_dbase_root
):
    script = """
    temperature = {{ temperature | to_unit('K') | force_double_precision }}
    rate = {{ rate_function }}('{{ ion_name }}', temperature)
    """
    ion = fiasco.Ion(ion_name, temperature, hdf5_dbase_root=hdf5_dbase_root)
    idl_result = run_idl_script(idl_env,
                                script,
                                {'temperature': temperature, 'ion_name': ion._ion_name, 'rate_function': idl_function},
                                ['rate'],
                                f'{fiasco_function}_{ion.atomic_number}_{ion.ionization_stage}',
                                dbase_version,
                                chianti_idl_version,
                                format_func={'rate': lambda x: x*u.Unit('cm3 s-1')})
    assert u.allclose(getattr(ion, fiasco_function)(), idl_result['rate'], rtol=rtol)


def test_cl_iii_ionization_from_idl(temperature, idl_env, dbase_version, chianti_idl_version, hdf5_dbase_root):
    script = """
    temperature = {{ temperature | to_unit('K') | force_double_precision }}
    total = ioniz_rate('{{ ion_name }}', temperature, di_rates=direct, ea_rates=ea)
    """
    ion = fiasco.Ion('Cl III', temperature, hdf5_dbase_root=hdf5_dbase_root)
    rates = ['direct', 'ea', 'total']
    result = run_idl_script(
        idl_env,
        script,
        {'temperature': temperature, 'ion_name': ion._ion_name},
        rates,
        f'ionization_components_{ion.atomic_number}_{ion.ionization_stage}',
        dbase_version,
        chianti_idl_version,
        format_func={name: lambda x: x*u.Unit('cm3 s-1') for name in rates},
    )
    assert u.allclose(ion.excitation_autoionization_rate(), result['ea'], rtol=0)
    assert u.allclose(ion.direct_ionization_rate(), result['direct'], rtol=0.05)
    assert u.allclose(ion.ionization_rate(), result['total'], rtol=0.05)


@pytest.mark.requires_dbase_version('>= 11')
@pytest.mark.parametrize('ion_name', ['C II',])
@pytest.mark.parametrize(('idl_function', 'fiasco_function'), [
    ('ch_diel_recomb', 'dielectronic_recombination_rate'),
    ('ch_rad_recomb', 'radiative_recombination_rate'),
])
def test_level_resolved_recombination_rate_from_idl(
    idl_function, fiasco_function, ion_name, temperature, idl_env, dbase_version, chianti_idl_version, hdf5_dbase_root
):
    script = """
    temperature = {{ temperature | to_unit('K') | force_double_precision }}
    rate = {{ rate_function }}('{{ ion_name }}', temperature, /level_resolved, /quiet)
    """
    ion = fiasco.Ion(ion_name, temperature, hdf5_dbase_root=hdf5_dbase_root)
    idl_result = run_idl_script(
        idl_env,
        script,
        {'temperature': temperature, 'ion_name': ion._ion_name, 'rate_function': idl_function},
        ['rate'],
        f'level_resolved_{fiasco_function}_{ion.atomic_number}_{ion.ionization_stage}',
        dbase_version,
        chianti_idl_version,
        format_func={'rate': lambda x: x*u.Unit('cm3 s-1')}
    )
    fiasco_result = getattr(ion, fiasco_function)(level_resolved=True).T
    assert u.allclose(fiasco_result, idl_result['rate'], rtol=1e-6)


@pytest.mark.requires_dbase_version('>= 11')
@pytest.mark.parametrize('ion_name', ['C II',])
@pytest.mark.parametrize(('filetype', 'fiasco_function', 'rtol'), [
    ('dilvl', 'direct_ionization_rate', 0.01),
    # NOTE: Error tolerance is set higher here because of differences in interpolation approach in IDL.
    # See https://github.com/wtbarnes/fiasco/pull/444#issuecomment-5182395833 for additional details.
    ('ealvl', 'excitation_autoionization_rate', 0.1),
])
def test_level_resolved_ionization_rate_from_idl(
    filetype, fiasco_function, rtol, ion_name, temperature, idl_env, dbase_version, chianti_idl_version, hdf5_dbase_root
):
    script = """
    temperature = {{ temperature | to_unit('K') | force_double_precision }}
    rate = ch_ioniz_rate_lr(!xuvtop+'/{{ file_name }}', temp_in=temperature)
    rate = rate.rates
    """
    ion = fiasco.Ion(ion_name, temperature, hdf5_dbase_root=hdf5_dbase_root)
    idl_result = run_idl_script(
        idl_env,
        script,
        {'temperature': temperature, 'file_name': f'{ion.atomic_symbol.lower()}/{ion._ion_name}/{ion._ion_name}.{filetype}'},
        ['rate'],
        f'level_resolved_{fiasco_function}_{ion.atomic_number}_{ion.ionization_stage}',
        dbase_version,
        chianti_idl_version,
        format_func={'rate': lambda x: x*u.Unit('cm3 s-1')}
    )
    fiasco_result = getattr(ion, fiasco_function)(level_resolved=True).T
    assert u.allclose(fiasco_result, idl_result['rate'], rtol=rtol)


# NOTE: The level-resolved ionization and charge transfer rates are tabulated in steps of up to 0.4 dex
# in temperature, over which they change by orders of magnitude. The IDL software fits a spline to the
# four points around each temperature and fiasco fits one spline to all of the points. The two
# ionization tolerances below cover the public calculation and a second comparison using the
# IDL spline to isolate differences in the other parts of the advanced model.
@pytest.mark.requires_dbase_version('>= 11')
@pytest.mark.parametrize(('ion_name', 'atmosphere_model', 'rtol_ionization', 'rtol_idl', 'rtol_recombination'), [
    ('C I', None, 1e-3, 1e-3, 1e-4),  # only has level-resolved direct ionization rates
    ('C I', 'avrett_atmosphere', 1e-3, 1e-3, 1e-4),
    # The interpolation of the C II excitation autoionization rates changes the total by up to 21%.
    ('C II', None, 0.21, 1e-3, 1e-4),
    ('C II', 'avrett_atmosphere', 0.21, 1e-3, 1e-4),
    # Si III has no level-resolved ionization rates. The rates out of its levels are scaled from its
    # rate without a density, which is 5% from that of the IDL software at 10^4 K.
    ('Si III', None, 0.06, 0.06, 1e-4),
    # Below 10^4.5 K, Si III is mostly ionized by charge transfer with He II. The fraction of He II is
    # calculated here and read from a file by the IDL software, and the two differ by up to 19%. The
    # model atmosphere is also interpolated in another way, which changes the recombination rate by 3%.
    ('Si III', 'avrett_atmosphere', 0.23, 0.2, 0.04),
])
def test_advanced_model_rates_from_idl(
    ion_name,
    atmosphere_model,
    rtol_ionization,
    rtol_idl,
    rtol_recombination,
    idl_env,
    idl_interpolation,
    dbase_version,
    chianti_idl_version,
    hdf5_dbase_root,
):
    script = """
    ; The level populations and the abundance of He are taken from these files
    !abund_file = FILEPATH('{{ abundance }}.abund', ROOT_DIR=!xuvtop, SUBDIR=['abundance', 'archive'])
    !ioneq_file = FILEPATH('chianti.ioneq', ROOT_DIR=!xuvtop, SUBDIR='ioneq')
    temperature = {{ temperature | to_unit('K') | force_double_precision }}
    density = {{ density | to_unit('cm-3') | force_double_precision }}
    {% if atmosphere_model %}
    atmosphere_file = FILEPATH('{{ atmosphere_model }}.dat', $
                               ROOT_DIR=!xuvtop, $
                               SUBDIR=['ancillary_data', 'advanced_models', 'model_atmospheres'])
    params = ch_adv_model_setup(temperature, /ct, atmosphere_file=atmosphere_file)
    rate = ch_adv_model_rates('{{ ion_name }}', temperature, density, n_levels={{ n_levels }}, $
                              model_atm=params.ct_model)
    {% else %}
    rate = ch_adv_model_rates('{{ ion_name }}', temperature, density, n_levels={{ n_levels }})
    {% endif %}
    ionization_rate = rate.final_ioniz
    recombination_rate = rate.final_recomb
    """
    temperature = 10**np.arange(4, 6, 0.1) * u.K
    density = 1e15*u.K*u.cm**(-3)/temperature
    abundance = 'sun_coronal_1992_feldman_ext'
    ion = fiasco.Ion(ion_name, temperature, abundance=abundance, hdf5_dbase_root=hdf5_dbase_root)
    atmosphere = None
    if atmosphere_model is not None:
        atmosphere = fiasco.get_atmosphere_model(atmosphere_model, abundance=abundance, hdf5_dbase_root=hdf5_dbase_root)
    input_args = {
        'temperature': temperature,
        'density': density,
        'ion_name': ion._ion_name,
        # The number of levels in the level populations, which ch_calc_ioneq passes in the same way
        'n_levels': ion._advanced_model_levels,
        'abundance': abundance,
        'atmosphere_model': atmosphere_model,
    }
    atm_name = 'no_atm' if atmosphere_model is None else atmosphere_model
    file_name = f'advanced_model_rates_{atm_name}_{ion.atomic_number}_{ion.ionization_stage}'
    idl_result = run_idl_script(
        idl_env,
        script,
        input_args,
        ['ionization_rate', 'recombination_rate'],
        file_name,
        dbase_version,
        chianti_idl_version,
        format_func={'ionization_rate': lambda x: x*u.Unit('cm3 s-1'),
                     'recombination_rate': lambda x: x*u.Unit('cm3 s-1')}
    )
    assert u.allclose(
        ion.ionization_rate(density=density, atmosphere=atmosphere),
        idl_result['ionization_rate'],
        rtol=rtol_idl if idl_interpolation else rtol_ionization,
    )
    assert u.allclose(
        ion.recombination_rate(density=density, atmosphere=atmosphere),
        idl_result['recombination_rate'],
        rtol=rtol_recombination,
    )


@pytest.mark.requires_dbase_version('>= 11')
@pytest.mark.parametrize('atmosphere_model', [None, 'avrett_atmosphere'])
def test_density_dependent_ionization_fraction_from_idl(
    atmosphere_model, idl_env, idl_interpolation, dbase_version, chianti_idl_version, hdf5_dbase_root, tmp_path, monkeypatch
):
    # CH_CALC_IONEQ always writes a file. Give each run its own working directory.
    monkeypatch.chdir(tmp_path)
    script = """
    !abund_file = FILEPATH('{{ abundance }}.abund', ROOT_DIR=!xuvtop, SUBDIR=['abundance', 'archive'])
    !ioneq_file = FILEPATH('chianti.ioneq', ROOT_DIR=!xuvtop, SUBDIR='ioneq')
    temperature = {{ temperature | to_unit('K') | force_double_precision }}
    density = {{ density | to_unit('cm-3') | force_double_precision }}
    ; An explicit filename and string element names bypass these two SSW functions.
    forward_function anytim, where_arr_numeric
    outname = 'fiasco_{{ atomic_symbol }}.ioneq'
    {% if atmosphere_model %}
    atmosphere_file = FILEPATH('{{ atmosphere_model }}.dat', $
                               ROOT_DIR=!xuvtop, $
                               SUBDIR=['ancillary_data', 'advanced_models', 'model_atmospheres'])
    ioneq = ch_calc_ioneq(temperature, density=density, elements=['{{ atomic_symbol }}'], /dr_suppression, $
                          /ct, atmosphere_file=atmosphere_file, outname=outname)
    {% else %}
    ioneq = ch_calc_ioneq(temperature, density=density, elements=['{{ atomic_symbol }}'], /dr_suppression, $
                          outname=outname)
    {% endif %}
    ioneq = REFORM(ioneq[*, {{ atomic_number }}-1, 0:{{ atomic_number }}])
    """
    temperature = 10**np.arange(4, 6, 0.1) * u.K
    density = 1e15*u.K*u.cm**(-3)/temperature
    abundance = 'sun_coronal_1992_feldman_ext'
    carbon = fiasco.Element('C', temperature, abundance=abundance, hdf5_dbase_root=hdf5_dbase_root)
    atmosphere = None
    if atmosphere_model is not None:
        atmosphere = fiasco.get_atmosphere_model(atmosphere_model, abundance=abundance, hdf5_dbase_root=hdf5_dbase_root)
    input_args = {
        'temperature': temperature,
        'density': density,
        'atomic_symbol': carbon.atomic_symbol.lower(),
        'atomic_number': carbon.atomic_number,
        'abundance': abundance,
        'atmosphere_model': atmosphere_model,
    }
    atm_name = 'no_atm' if atmosphere_model is None else atmosphere_model
    idl_result = run_idl_script(
        idl_env,
        script,
        input_args,
        ['ioneq'],
        f'advanced_model_ioneq_{atm_name}_{carbon.atomic_number}',
        dbase_version,
        chianti_idl_version,
    )
    # Small fractions can be close to zero, so compare the absolute error.
    assert u.allclose(
        carbon.equilibrium_ionization(density=density, atmosphere=atmosphere),
        idl_result['ioneq'].T,
        rtol=0,
        atol=5e-4 if idl_interpolation else 0.021,
    )


# NOTE: The list of ions here is motivated by the need to test the different cases for different
# isoelectronic sequences when calculating the suppression factor.
@pytest.mark.requires_dbase_version('>= 10')
@pytest.mark.parametrize('ion_name', [
    'Si IV',
    'S III',  # has its own low-temperature correction
    'S V',
    'Fe XII',
    'Fe XIII',
    'Fe XIV',
    'O II',
    'O III',
    'O IV',
    'O V',
    'O VI',
    'O VII',
    'O VIII',
])
def test_dielectronic_recombination_suppression_factor_from_idl(ion_name, idl_env, dbase_version, chianti_idl_version, hdf5_dbase_root):
    script = """
    temperature = {{ temperature | to_unit('K') | force_double_precision }}
    density = {{ density | to_unit('cm-3') | force_double_precision }}
    suppression = fltarr(n_elements(density))
    for i=0,n_elements(density)-1 do begin
        rate = ch_dr_suppress('{{ion_name}}', temperature, density=density[i], q0=q0, xa=xa, s=s)
        suppression[i] = s
    end
    """
    # Derived from the example suppression factor calculation shown in Fig. 2 of Nikolic et al. (2018)
    temperature = 10**4.5 * u.K
    ion = fiasco.Ion(ion_name, temperature, hdf5_dbase_root=hdf5_dbase_root)
    density = np.logspace(0,15,30)*u.cm**(-3)
    suppression = ion._dielectronic_recombination_suppression(density, couple_density_to_temperature=False)
    idl_result = run_idl_script(idl_env,
                                script,
                                {'temperature': temperature, 'density': density, 'ion_name': ion._ion_name},
                                ['suppression'],
                                f'dielectronic_recombination_suppression_factor_{ion.atomic_number}_{ion.ionization_stage}',
                                dbase_version,
                                chianti_idl_version)
    # CHIANTI IDL added the special cases from Table 5 in ch_dr_exp_eps.pro in 11.0.3.
    special_case = ion.isoelectronic_sequence in ('H', 'He', 'Ne') or ion_name == 'S III'
    if special_case and version_check(idl_result['chianti_idl_version'], '<', '11.0.3'):
        pytest.skip(f'CHIANTI IDL versions before 11.0.3 omit the low-temperature correction for {ion_name}.')
    assert u.allclose(idl_result['suppression'], suppression.squeeze(), rtol=1e-3)
