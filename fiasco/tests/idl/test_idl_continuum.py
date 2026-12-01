"""
IDL comparison tests for continuum calculations
"""
import astropy.units as u
import copy
import numpy as np
import pytest

import fiasco

from fiasco.tests.idl.helpers import run_idl_script, version_check
from fiasco.util.exceptions import MissingDatasetException


def build_ion_collection(root, temperature, **kwargs):
    all_ions = [fiasco.Ion(i, temperature, hdf5_dbase_root=root, **kwargs) for i in fiasco.list_ions(root)]
    return fiasco.IonCollection(*all_ions)


@pytest.fixture
def ion_input_args():
    return {
        'abundance': 'sun_coronal_1992_feldman_ext',
        'ionization_fraction': 'chianti',
        # NOTE: this isn't used anywhere in the continuum calculations
        # so just set it to a scalar value for efficiency.
        'proton_electron_ratio': 0.83,
    }


@pytest.fixture
def temperature():
    return np.logspace(5, 8, 61) * u.K


@pytest.fixture
def all_ions(ion_input_args, temperature, hdf5_dbase_root):
    # NOTE: the reason for separating the fixture and the function that generates
    # the collection is so that it is easier to generate a new collection for
    # different inputs
    return build_ion_collection(hdf5_dbase_root, temperature, **ion_input_args)


@pytest.fixture
def idl_input_args(ion_input_args, temperature, dbase_version):
    input_args = copy.deepcopy(ion_input_args)
    return {
        'wavelength': np.arange(25, 414, 1) * u.Angstrom,
        'temperature': temperature,
        'density': 1e9*u.cm**(-3),
        **input_args,
    }


def test_idl_compare_free_free(idl_env, all_ions, idl_input_args, dbase_version, chianti_idl_version):
    script = """
    ; set common block
    {% if chianti_idl_version | version_check('<', 9) %}
    common elements, abund, abund_ref, ioneq, ioneq_logt, ioneq_ref
    {% endif %}

    ; read abundance and ionization equilibrium
    {% if database_version | version_check('>=', '10.1') %}
    abundance_subdirs = ['abundance', 'archive']
    {% else %}
    abundance_subdirs = 'abundance'
    {% endif %}
    abund_file = FILEPATH('{{abundance}}.abund', ROOT_DIR=!xuvtop, SUBDIR=abundance_subdirs)
    ioneq_file = FILEPATH('{{ionization_fraction}}.ioneq', ROOT_DIR=!xuvtop, SUBDIR='ioneq')
    {% if chianti_idl_version | version_check('<', 9) %}
    read_abund, abund_file, abund, abund_ref
    read_ioneq, ioneq_file, ioneq_logt, ioneq, ioneq_ref
    {% endif %}

    ; set temperature and wavelength
    temperature = {{ temperature | to_unit('K') | force_double_precision }}
    wavelength = {{ wavelength | to_unit('Angstrom') | force_double_precision }}

    ; calculate free-free
    {% if chianti_idl_version | version_check('<', 9) %}
    freefree, temperature, wavelength, free_free, /no_setup
    {% else %}
    freefree, temperature, wavelength, free_free, abund_file=abund_file, ioneq_file=ioneq_file
    {% endif %}
    """
    idl_result = run_idl_script(idl_env,
                                script,
                                idl_input_args,
                                ['free_free'],
                                'freefree_all_ions',
                                dbase_version,
                                chianti_idl_version,
                                format_func={'free_free': lambda x: x*4*np.pi/1e40*u.Unit('erg cm3 s-1 Angstrom-1')})

    free_free_python = all_ions.free_free(idl_result['wavelength'])
    # Compare IDL and Python calculation
    assert u.allclose(free_free_python, idl_result['free_free'], atol=None, rtol=0.005)


@pytest.fixture
def free_bound_input_args(idl_input_args):
    # NOTE: Up to at least v11.0.5, CHIANTI IDL only includes a level of the recombined ion in the
    # free-bound continuum if the largest photon energy exceeds the energy of that level rather than
    # the energy needed to ionize the ion from that level, which drops the emission from the excited
    # levels of highly-charged ions (fixed in https://github.com/chianti-atomic/chianti-idl/pull/22).
    # The photon energy at 1 Å exceeds the energy of every level such that IDL includes all levels.
    # This point is not included in the comparison.
    return {**idl_input_args, 'wavelength': np.insert(idl_input_args['wavelength'], 0, 1*u.Angstrom)}


# NOTE: The IDL results for databases older than v10 cannot be regenerated with CHIANTI IDL v11,
# which gives NaN for the free-bound continuum with these databases, and those made with the
# matching versions of the IDL code are affected by the bug described in free_bound_input_args.
@pytest.mark.requires_dbase_version('>= 10')
def test_idl_compare_free_bound(idl_env, all_ions, free_bound_input_args, dbase_version, chianti_idl_version):
    script = """
    {% if chianti_idl_version | version_check('<', 9) %}
    ; set common block
    common elements, abund, abund_ref, ioneq, ioneq_logt, ioneq_ref
    {% endif %}

    ; read abundance and ionization equilibrium
    {% if database_version | version_check('>=', '10.1') %}
    abundance_subdirs = ['abundance', 'archive']
    {% else %}
    abundance_subdirs = 'abundance'
    {% endif %}
    abund_file = FILEPATH('{{abundance}}.abund', ROOT_DIR=!xuvtop, SUBDIR=abundance_subdirs)
    ioneq_file = FILEPATH('{{ionization_fraction}}.ioneq', ROOT_DIR=!xuvtop, SUBDIR='ioneq')
    {% if chianti_idl_version | version_check('<', 9) %}
    read_abund, abund_file, abund, abund_ref
    read_ioneq, ioneq_file, ioneq_logt, ioneq, ioneq_ref
    {% endif %}

    ; set temperature and wavelength
    temperature = {{ temperature | to_unit('K') | force_double_precision }}
    wavelength = {{ wavelength | to_unit('Angstrom') | force_double_precision }}

    ; calculate free-bound
    {% if chianti_idl_version | version_check('<', 9) %}
    freebound, temperature, wavelength, free_bound, /no_setup
    {% else %}
    freebound, temperature, wavelength, free_bound, abund_file=abund_file, ioneq_file=ioneq_file
    {% endif %}
    """
    idl_result = run_idl_script(idl_env,
                                script,
                                free_bound_input_args,
                                ['free_bound'],
                                'freebound_all_ions',
                                dbase_version,
                                chianti_idl_version,
                                format_func={'free_bound': lambda x: x*4*np.pi/1e40*u.Unit('erg cm3 s-1 Angstrom-1')})
    free_bound_python = all_ions.free_bound(idl_result['wavelength'])
    # Compare IDL and Python calculation
    assert u.allclose(free_bound_python[:, 1:], idl_result['free_bound'][:, 1:], atol=None, rtol=0.005)


@pytest.mark.requires_dbase_version('>= 10')
def test_idl_compare_free_bound_ion(idl_env, all_ions, free_bound_input_args, dbase_version, chianti_idl_version):
    script = """
    ; set temperature and wavelength
    temperature = {{ temperature | to_unit('K') | force_double_precision }}
    wavelength = {{ wavelength | to_unit('Angstrom') | force_double_precision }}
    ; calculate free-bound
    freebound_ion, temperature, wavelength, free_bound, {{ atomic_number }}, {{ ionization_stage }}
    """
    # NOTE: this should be something we parametrize over such that there is a test for each
    # ion rather than all being lumped into a single test that takes a really long time
    for ion in all_ions:
        try:
            free_bound_python = ion.free_bound(free_bound_input_args['wavelength'])
        except MissingDatasetException:
            continue
        args = {**free_bound_input_args, 'atomic_number':ion.atomic_number, 'ionization_stage':ion.ionization_stage}
        idl_result = run_idl_script(idl_env,
                                    script,
                                    args,
                                    ['free_bound'],
                                    f'freebound_{ion.atomic_number}_{ion.ionization_stage}',
                                    dbase_version,
                                    chianti_idl_version,
                                    format_func={'free_bound': lambda x: x*4*np.pi/1e40*u.Unit('erg cm3 s-1 Angstrom-1')},
                                    write_file=False)
        # NOTE: IDL splits the exponential factor into one for the photon energy and one for the energy of
        # each level, the latter of which underflows to zero at low temperatures for highly-charged ions.
        # These temperatures are excluded by only comparing where the recombining ion is formed.
        is_formed = ion.next_ion().ionization_fraction > 0
        # Compare IDL and Python calculation
        assert u.allclose(free_bound_python[is_formed, 1:],
                          idl_result['free_bound'][is_formed, 1:],
                          atol=None,
                          rtol=0.01)


def test_idl_compare_free_free_radiative_loss(idl_env, ion_input_args, idl_input_args, hdf5_dbase_root, dbase_version, chianti_idl_version):
    script = """
    {% if database_version | version_check('>=', '10.1') %}
    abundance_subdirs = ['abundance', 'archive']
    {% else %}
    abundance_subdirs = 'abundance'
    {% endif %}
    abund_file = FILEPATH('{{abundance}}.abund', ROOT_DIR=!xuvtop, SUBDIR=abundance_subdirs)
    ioneq_file = FILEPATH('{{ionization_fraction}}.ioneq', ROOT_DIR=!xuvtop, SUBDIR='ioneq')
    ff_rad_loss, temperature, free_free_radiative_loss, abund_file=abund_file, ioneq_file=ioneq_file
    """
    # Making a copy because we want to exclude temperature in this case to avoid overwriting the temperature output by ff_rad_loss
    _idl_input_args = copy.deepcopy(idl_input_args)
    del _idl_input_args['temperature']
    idl_result = run_idl_script(idl_env,
                                script,
                                _idl_input_args,
                                ['temperature', 'free_free_radiative_loss'],
                                'freefree_radiative_loss_all_ions',
                                dbase_version,
                                chianti_idl_version,
                                format_func={'free_free_radiative_loss': lambda x: x*u.Unit('erg cm3 s-1'),
                                             'temperature': lambda x: x*u.K})
    all_ions = build_ion_collection(hdf5_dbase_root, idl_result['temperature'], **ion_input_args)
    free_free_radiative_loss_python = all_ions.free_free_radiative_loss(use_itoh=False)
    # FIXME: This tolerance is version-dependent because of a few different bugs in the CHIANTI IDL prior to v11.0.1.
    # See https://github.com/wtbarnes/fiasco/issues/348 for more details.
    rtol = 0.05 if version_check(idl_result['chianti_idl_version'], '<', '11.0.1') else 0.001
    assert u.allclose(free_free_radiative_loss_python,
                      idl_result['free_free_radiative_loss'],
                      atol=None,
                      rtol=rtol)


def test_idl_compare_free_bound_radiative_loss(idl_env, ion_input_args, idl_input_args, hdf5_dbase_root, dbase_version, chianti_idl_version):
    script = """
    {% if database_version | version_check('>=', '10.1') %}
    abundance_subdirs = ['abundance', 'archive']
    {% else %}
    abundance_subdirs = 'abundance'
    {% endif %}
    abund_file = FILEPATH('{{abundance}}.abund', ROOT_DIR=!xuvtop, SUBDIR=abundance_subdirs)
    ioneq_file = FILEPATH('{{ionization_fraction}}.ioneq', ROOT_DIR=!xuvtop, SUBDIR='ioneq')
    fb_rad_loss, temperature, free_bound_radiative_loss, abund_file=abund_file, ioneq_file=ioneq_file
    """
    # Making a copy because we want to exclude temperature in this case to avoid overwriting the temperature output by fb_rad_loss
    _idl_input_args = copy.deepcopy(idl_input_args)
    del _idl_input_args['temperature']
    idl_result = run_idl_script(idl_env,
                                script,
                                _idl_input_args,
                                ['temperature', 'free_bound_radiative_loss'],
                                'freebound_radiative_loss_all_ions',
                                dbase_version,
                                chianti_idl_version,
                                format_func={'free_bound_radiative_loss': lambda x: x*u.Unit('erg cm3 s-1'),
                                             'temperature': lambda x: x*u.K})
    all_ions = build_ion_collection(hdf5_dbase_root, idl_result['temperature'], **ion_input_args)
    free_bound_radiative_loss_python = all_ions.free_bound_radiative_loss()
    assert u.allclose(free_bound_radiative_loss_python,
                      idl_result['free_bound_radiative_loss'],
                      atol=None,
                      rtol=0.01)


# NOTE: The IDL results for databases older than v10 were made with older versions of the IDL
# code and differ from fiasco by up to 70% (v8.0.7).
@pytest.mark.requires_dbase_version('>= 10')
def test_idl_compare_two_photon(idl_env, all_ions, idl_input_args, dbase_version, chianti_idl_version):
    script = """
    {% if chianti_idl_version | version_check('<', 9) %}
    ; set common block
    common elements, abund, abund_ref, ioneq, ioneq_logt, ioneq_ref
    {% endif %}

    ; read abundance and ionization equilibrium
    {% if database_version | version_check('>=', '10.1') %}
    abundance_subdirs = ['abundance', 'archive']
    {% else %}
    abundance_subdirs = 'abundance'
    {% endif %}
    abund_file = FILEPATH('{{abundance}}.abund', ROOT_DIR=!xuvtop, SUBDIR=abundance_subdirs)
    ioneq_file = FILEPATH('{{ionization_fraction}}.ioneq', ROOT_DIR=!xuvtop, SUBDIR='ioneq')
    {% if chianti_idl_version | version_check('<', 9) %}
    read_abund, abund_file, abund, abund_ref
    read_ioneq, ioneq_file, ioneq_logt, ioneq, ioneq_ref
    {% else %}
    ; Set ioneq_file this way to get around a bug that always causes the GUI picker to pop up
    ; even when the file is specified. Seems to only happen in v9 and later.
    defsysv,'!ioneq_file',ioneq_file
    {% endif %}

    ; set temperature and wavelength
    temperature = {{ temperature | to_unit('K') | force_double_precision }}
    density = {{ density | to_unit('cm-3') | force_double_precision }}
    wavelength = {{ wavelength | to_unit('Angstrom') | force_double_precision }}

    ; calculate two-photon
    {% if chianti_idl_version | version_check('<', 9) %}
    two_photon,temperature,wavelength,two_photon_continuum,edensity=density,/no_setup
    {% else %}
    two_photon,temperature,wavelength,two_photon_continuum,$
               edensity=density,abund_file=abund_file,ioneq_file=ioneq_file
    {% endif %}

    {% if chianti_idl_version | version_check('>=', 9) %}
    defsysv,'!ioneq_file',''
    {% endif %}
    """
    # NOTE: Extend wavelength range for the two-photon test
    new_input_args = copy.deepcopy(idl_input_args)
    new_input_args['temperature'] = 10**np.arange(4, 7.05, 0.05) * u.K
    # Rebuild collection with new temperature range tuned for 2-photon comparison
    all_ions = fiasco.IonCollection(*[ion._new_instance(temperature=new_input_args['temperature']) for ion in all_ions])
    new_input_args['wavelength'] = np.arange(1,2000,1) * u.Angstrom
    idl_result = run_idl_script(idl_env,
                                script,
                                new_input_args,
                                ['two_photon_continuum'],
                                'twophoton_all_ions',
                                dbase_version,
                                chianti_idl_version,
                                format_func={'two_photon_continuum': lambda x: x*4*np.pi/1e40*u.Unit('erg cm3 s-1 Angstrom-1')})
    two_photon_python = all_ions.two_photon(idl_result['wavelength'], idl_result['density']).squeeze()
    # NOTE: IDL does not apply the level-resolved ionization and recombination correction to
    # helium-like ions, which changes the total by up to 0.6% where Na X dominates. Where the emission
    # is negligible (below ~1e-89), IDL also differs because it reads the ionization fractions in
    # single precision and uses a slightly different value of hc/k in the Boltzmann factors.
    assert u.allclose(two_photon_python,
                      idl_result['two_photon_continuum'],
                      atol=1e-40*u.Unit('erg cm3 s-1 Angstrom-1'),
                      rtol=0.01)
