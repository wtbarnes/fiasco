"""
Tests for util functions
"""
import os
import packaging.version
import pytest

from fiasco.util import get_chianti_catalog, parse_ion_name, read_chianti_version
from fiasco.util.setup_db import _get_chianti_dbase_url


@pytest.mark.parametrize('ion_name', [
    "fe 21",
    "Fe 21",
    "Iron 21",
    "iron XXI",
    "Fe xxi",
    "Fe 20+",
    "fe_21",
    "26 21",
    (26, 21),
    ("26", "21"),
    ("iron", "XXI"),
])
def test_parse_ion_name(ion_name):
    element, ion = parse_ion_name(ion_name)
    assert element == 26
    assert ion == 21


def test_get_chianti_catalog(ascii_dbase_root):
    catalog = get_chianti_catalog(ascii_dbase_root)
    keys = ['abundance_files',
            'ioneq_files',
            'ip_files',
            'continuum_files',
            'ion_files']
    for k in keys:
        assert k in catalog
        assert isinstance(catalog[k], list)
        assert len(catalog[k]) > 0


@pytest.mark.parametrize('parent_rel', [
    'Users/emily/.fiasco/chianti_dbase',
    'home/philip/system/pipeline/chianti_dbase',
    'deprecated/dem/ioneq/chianti_dbase',
])
def test_get_chianti_catalog_parent_path_with_skip_dirs(tmp_path, parent_rel):
    root = tmp_path / parent_rel
    files_to_create = [
        'VERSION',
        '.hidden_top',
        'fe/fe_12/fe_12.elvlc',
        'fe/fe_12/fe_12.wgfa',
        'fe/fe_12/.hidden_ion',
        'fe/fe_12/deprecated/fe_12_old.elvlc',
        'fe/fe_12/version_3/fe_12_v3.elvlc',
        'h/h_1/h_1.elvlc',
        'abundance/sun_photospheric_2009_asplund.abund',
        'abundance/version_3/old.abund',
        'ioneq/chianti.ioneq',
        'ioneq/deprecated/old.ioneq',
        'ip/chianti.ip',
        'continuum/gffgu.dat',
        'dem/flare.dem',
        'em/test.em',
        'ancillary_data/advanced_models/model.dat',
        'masterlist/masterlist.ions',
        'instrument_responses/aia.resp',
        'citations/citations.txt',
    ]
    for rel in files_to_create:
        file_path = root / rel
        file_path.parent.mkdir(parents=True, exist_ok=True)
        file_path.write_text('dummy\n')

    catalog = get_chianti_catalog(root)
    assert sorted(catalog['ion_files']) == ['fe_12.elvlc', 'fe_12.wgfa', 'h_1.elvlc']
    assert sorted(catalog['abundance_files']) == [
        'sun_photospheric_2009_asplund.abund',
        os.path.join('version_3', 'old.abund'),
    ]
    assert sorted(catalog['ioneq_files']) == [
        'chianti.ioneq',
        os.path.join('deprecated', 'old.ioneq'),
    ]
    assert catalog['ip_files'] == ['chianti.ip']
    assert catalog['continuum_files'] == ['gffgu.dat']
    assert catalog['dem_files'] == ['flare.dem']
    assert catalog['em_files'] == ['test.em']
    assert catalog['ancillary_data_advanced_models_files'] == ['model.dat']


def test_get_chianti_catalog_symlink_with_skip_dir_in_parent(ascii_dbase_root, tmp_path):
    symlink_root = tmp_path / 'Users' / 'emily' / '.fiasco' / 'chianti_dbase'
    symlink_root.parent.mkdir(parents=True)
    try:
        symlink_root.symlink_to(ascii_dbase_root, target_is_directory=True)
    except OSError as exc:
        pytest.skip(f'Symlinks are not supported in this environment: {exc}')

    expected = get_chianti_catalog(ascii_dbase_root)
    actual = get_chianti_catalog(symlink_root)
    assert actual.keys() == expected.keys()
    for key in expected:
        assert sorted(actual[key]) == sorted(expected[key])
    assert len(actual['ion_files']) > 0


def test_chianti_version(ascii_dbase_root):
    version = read_chianti_version(ascii_dbase_root)
    assert isinstance(version, packaging.version.Version)


@pytest.mark.parametrize(('version', 'url'), [
    ('8.0.7', 'https://zenodo.org/records/25104669/files/CHIANTI_v8.0.7_database.tar.gz'),
    ('10.1', 'https://zenodo.org/records/25105658/files/CHIANTI_10.1_database.tar.gz'),
])
def test_get_chianti_dbase_url(version, url):
    assert _get_chianti_dbase_url(version) == url
