"""
Test package level functions
"""
import astropy.table
import astropy.units as u
import numpy as np
import pytest

import fiasco


def test_list_elements(hdf5_dbase_root):
    elements = fiasco.list_elements(hdf5_dbase_root)
    assert elements[:5] == ['H', 'He', 'Li', 'Be', 'B']


def test_list_ions(hdf5_dbase_root):
    ions = fiasco.list_ions(hdf5_dbase_root)
    assert ions[:5] == ['H 1', 'H 2', 'He 1', 'He 2', 'He 3']


@pytest.mark.parametrize('model_name', [
    'flare',
    'active_region',
    'prominence',
    'quiet_sun',
    'coronal_hole',
])
def test_get_dem_model(model_name, hdf5_dbase_root):
    dem_table = fiasco.get_dem_model(model_name, hdf5_dbase_root=hdf5_dbase_root)
    assert isinstance(dem_table, astropy.table.QTable)
    colnames = ['dem', 'temperature_bin_center', 'em']
    for cname in colnames:
        assert cname in dem_table.colnames


@pytest.mark.requires_dbase_version('>= 11')
def test_get_atmosphere_model(hdf5_dbase_root):
    atmosphere = fiasco.get_atmosphere_model('avrett_atmosphere', hdf5_dbase_root=hdf5_dbase_root)
    assert isinstance(atmosphere, astropy.table.QTable)
    # The parameters are interpolated in temperature, so only the rows where it rises are kept
    assert len(atmosphere) == 112
    assert np.all(np.diff(atmosphere['temperature']) > 0)
    assert u.allclose(atmosphere['temperature'][[0, -1]], [4400, 1586000]*u.K)
    for name in ['electron density', 'H density']:
        assert atmosphere[name].unit.is_equivalent('cm-3')
    assert u.allclose(atmosphere['H I fraction'] + atmosphere['H II fraction'], 1)
    helium = atmosphere['He I fraction'] + atmosphere['He II fraction'] + atmosphere['He III fraction']
    assert u.allclose(helium, 1)
    # He is neutral at the lowest temperature and has lost both electrons at the highest
    assert u.allclose(atmosphere['He I fraction'][0], 1)
    assert u.allclose(atmosphere['He III fraction'][-1], 1, rtol=1e-4)


@pytest.mark.requires_dbase_version('>= 11')
def test_get_atmosphere_model_as_tabulated(hdf5_dbase_root):
    atmosphere = fiasco.get_atmosphere_model('avrett_atmosphere',
                                             add_helium_parameters=False,
                                             clip_monotonic_increasing=False,
                                             hdf5_dbase_root=hdf5_dbase_root)
    assert len(atmosphere) == 130
    assert not np.all(np.diff(atmosphere['temperature']) > 0)
    assert not any(name.startswith('He') for name in atmosphere.colnames)


def test_get_isoelectronic_sequence(hdf5_dbase_root):
    iso_seq = fiasco.get_isoelectronic_sequence('iron',
                                                hdf5_dbase_root=hdf5_dbase_root)
    assert iso_seq == ['Fe 1',
                       'Co 2',
                       'Ni 3',
                       'Cu 4',
                       'Zn 5',]


def test_proton_electron_ratio(hdf5_dbase_root):
    t = np.logspace(4, 9, 100) * u.K
    # NOTE: this number will not be accurate as we are using only a subset of
    # the database
    pe_ratio = fiasco.proton_electron_ratio(t, hdf5_dbase_root=hdf5_dbase_root)
    assert type(pe_ratio) is u.Quantity
    assert pe_ratio.shape == t.shape
    assert np.isfinite(pe_ratio).all()


@pytest.fixture
def fe_13(hdf5_dbase_root):
    return fiasco.Ion('Fe XIII', 10**np.arange(5.5, 6.5, 0.05)*u.K, hdf5_dbase_root=hdf5_dbase_root)


@pytest.mark.requires_dbase_version('>= 8')
@pytest.mark.parametrize(('numerator', 'denominator', 'expected_result'),[
    (203.795*u.AA, 202.044*u.AA, [0.03943299, 0.30409662, 0.95446010]),
    ('3s2 3p 3d 3D2 -- 3s2 3p2 3P2', '3s2 3p 3d 3P1 -- 3s2 3p2 3P0', [0.03943299, 0.30409662, 0.95446010]),
    ([203.795, 203.826]*u.AA, 202.044*u.AA, [0.12551319, 1.06102596, 3.60930426]),
    (['3s2 3p 3d 3D2 -- 3s2 3p2 3P2', '3s2 3p 3d 3D3 -- 3s2 3p2 3P2'], '3s2 3p 3d 3P1 -- 3s2 3p2 3P0', [0.12551319, 1.06102596, 3.60930426]),
    ([203.795*u.AA, '3s2 3p 3d 3D3 -- 3s2 3p2 3P2'], '3s2 3p 3d 3P1 -- 3s2 3p2 3P0', [0.12551319, 1.06102596, 3.60930426]),
])
def test_line_ratio_wavelengths(fe_13, numerator, denominator, expected_result):
    density = [1e8, 1e9, 1e10] * u.cm**(-3)
    ratio = fiasco.line_ratio(fe_13, numerator, denominator, density, use_two_ion_model=False)
    assert ratio.shape == fe_13.temperature.shape + density.shape
    result = ratio[np.argmax(fe_13.ionization_fraction), :]
    # NOTE: The relative tolerance is set a bit lower here to accommodate small differences across versions
    # These numbers were originally computed with v11, but may vary up to 0.05% from one version to the next
    assert u.allclose(result, expected_result, atol=None, rtol=5e-4)


@pytest.mark.requires_dbase_version('>= 8')
def test_line_ratio_temperature(fe_13):
    density = 1e15 * u.K * u.cm**(-3) / fe_13.temperature
    ratio = fiasco.line_ratio(fe_13,
                              [203.795, 203.826]*u.AA,
                              202.044*u.AA,
                              density,
                              couple_density_to_temperature=True,
                              use_two_ion_model=False)
    assert ratio.shape == fe_13.temperature.shape + (1,)
    assert u.allclose(ratio.squeeze()[[0, 10, 19]],
                      [3.05844694, 1.22388118, 0.36903571],
                      rtol=1e-3,
                      atol=None)
