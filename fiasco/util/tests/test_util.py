"""
Tests for util functions
"""
import packaging.version
import pytest

from fiasco.util import get_chianti_catalog, parse_ion_name, read_chianti_version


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


def test_chianti_version(ascii_dbase_root):
    version = read_chianti_version(ascii_dbase_root)
    assert isinstance(version, packaging.version.Version)


def test_get_chianti_catalog_ignores_parent_path_substrings(tmp_path):
    """Parent path components such as emily must not match skip_dirs like em."""
    root = tmp_path / "Users" / "emily" / "pipeline" / "chianti_dbase"
    ion_dir = root / "fe" / "fe_12"
    ion_dir.mkdir(parents=True)
    (ion_dir / "fe_12.elvlc").write_text("dummy")
    (root / "em").mkdir()
    (root / "em" / "em.txt").write_text("skip")
    (root / "ip").mkdir()
    (root / "ip" / "ip.txt").write_text("skip")

    catalog = get_chianti_catalog(root)

    assert "fe_12.elvlc" in catalog["ion_files"]
    assert any(f.endswith("em.txt") or f == "em.txt" for f in catalog["em_files"])
    assert any(f.endswith("ip.txt") or f == "ip.txt" for f in catalog["ip_files"])
