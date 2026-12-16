"""
IDL comparison tests for a few representative contribution functions.
"""
import astropy.units as u
import numpy as np
import pytest

import fiasco

from fiasco.tests.idl.helpers import run_idl_script
from fiasco.util import parse_ion_name


@pytest.mark.parametrize(('ion_name', 'wavelength'), [
    ('Ca XV', 200.972*u.Angstrom),
    ('Fe IX', 171.073*u.Angstrom),
    ('Fe IX', 188.496*u.Angstrom),
    ('Fe XI', 188.497*u.Angstrom),
    ('Fe XIV', 197.862*u.Angstrom),
    ('Fe XVI', 262.984*u.Angstrom),
])
def test_idl_compare_goft(idl_env, hdf5_dbase_root, dbase_version, chianti_idl_version, ion_name, wavelength):
    goft_script = """
    {% if database_version | version_check('>=', '10.1') %}
    abundance_subdirs = ['abundance', 'archive']
    {% else %}
    abundance_subdirs = 'abundance'
    {% endif %}
    abund_file = FILEPATH('{{abundance}}.abund', ROOT_DIR=!xuvtop, SUBDIR=abundance_subdirs)
    ioneq_file = FILEPATH('{{ionization_fraction}}.ioneq', ROOT_DIR=!xuvtop, SUBDIR='ioneq')

    defsysv, '!abund_file', abund_file
    defsysv, '!ioneq_file', ioneq_file
    read_abund, abund_file, abund, abund_ref
    zion2name, {{ Z }}, {{ iz }}, ion_name
    density = {{ density | to_unit('cm-3') | force_double_precision }}
    wavelength = {{ wavelength | to_unit('angstrom') | force_double_precision }}
    wave_min = {{ (wavelength - wave_window) | to_unit('angstrom') | force_double_precision }}
    wave_max = {{ (wavelength + wave_window) | to_unit('angstrom') | force_double_precision }}

    ; CH_SYNTHETIC references SSW's ANYTIM only when creating an advanced-model file.
    forward_function anytim
    ch_synthetic, wave_min, wave_max, output=transitions, err_msg=err_msg, $
                  sngl_ion=ion_name, density=density, ioneq_name=ioneq_file, advanced_model=0, /goft
    if err_msg ne '' then message, err_msg
    offset = min(abs(transitions.lines.wvl - wavelength), idx)
    line_wavelength = transitions.lines[idx].wvl
    temperature = transitions.ioneq_logt
    ; CH_SYNTHETIC returns G(T) per steradian and per unit elemental abundance.
    contribution_function = transitions.lines[idx].goft * abund[{{ Z }}-1] * 4d * !dpi
    """
    Z, iz = parse_ion_name(ion_name)
    input_args = {
        'Z': Z,
        'iz': iz,
        'wavelength': wavelength,
        'wave_window': 1 * u.angstrom,
        'density': 1e+10 * u.cm**(-3),
        'abundance': 'sun_coronal_1992_feldman_ext',
        'ionization_fraction': 'chianti',
    }
    formatters = {'temperature': lambda x: 10**x*u.K,
                  'line_wavelength': lambda x: x*u.angstrom,
                  'contribution_function': lambda x: x*u.Unit('erg cm3 s-1')}
    idl_result = run_idl_script(idl_env,
                                goft_script,
                                input_args,
                                ['temperature', 'line_wavelength', 'contribution_function'],
                                f'goft_{Z}_{iz}_{wavelength.to_value("AA"):.3f}',
                                dbase_version,
                                chianti_idl_version,
                                format_func=formatters)
    # Run equivalent fiasco code
    ion = fiasco.Ion(ion_name,
                     idl_result['temperature'],
                     hdf5_dbase_root=hdf5_dbase_root,
                     abundance=idl_result['abundance'],
                     ionization_fraction=idl_result['ionization_fraction'])
    transitions = ion.transitions.wavelength[ion.transitions.is_bound_bound]
    idx = np.argmin(np.abs(transitions - wavelength))
    # CH_SYNTHETIC rounds wavelengths to single precision.
    assert u.isclose(transitions[idx], idl_result['line_wavelength'], rtol=1e-7)

    # Both calculations omit the hydrogen-to-electron density ratio.
    goft_python = ion.contribution_function(idl_result['density'])[:, 0, idx]
    goft_idl = idl_result['contribution_function']
    # Relative errors in the faint tails are unreliable. Require a nonzero peak
    # before selecting temperatures with significant emission.
    assert goft_idl.max() > 0
    i_compare = goft_idl >= goft_idl.max()*1e-3
    assert u.allclose(goft_idl[i_compare], goft_python[i_compare], atol=None, rtol=0.01)
