"""
Tests for the command line tools
"""
import importlib
import pytest
import sys

from click.testing import CliRunner

from fiasco.util import cli


@pytest.fixture
def check_database_arguments(monkeypatch):
    # NOTE: Building the database takes minutes, so only the arguments it is called with are recorded
    arguments = {}
    monkeypatch.setattr(cli,
                        'check_database',
                        lambda hdf5_dbase_root, **kwargs: arguments.update(hdf5_dbase_root=hdf5_dbase_root, **kwargs))
    return arguments


def test_build_database_from_existing_tree(tmp_path, check_database_arguments):
    ascii_dbase_root = tmp_path / 'chianti'
    ascii_dbase_root.mkdir()
    hdf5_dbase_root = tmp_path / 'chianti.h5'
    result = CliRunner().invoke(cli.build_and_download_database,
                                [str(hdf5_dbase_root), '--ascii-dbase', str(ascii_dbase_root)])
    assert result.exit_code == 0, result.output
    assert check_database_arguments['hdf5_dbase_root'] == hdf5_dbase_root
    assert check_database_arguments['ascii_dbase_root'] == ascii_dbase_root


@pytest.mark.parametrize('download_option', [
    ['--version', '9.0.1'],
    ['--url', 'http://download.chiantidatabase.org/CHIANTI_v9.0.1_database.tar.gz'],
])
def test_build_database_download_to_existing_tree(tmp_path, check_database_arguments, download_option):
    ascii_dbase_root = tmp_path / 'chianti'
    ascii_dbase_root.mkdir()
    result = CliRunner().invoke(cli.build_and_download_database,
                                [str(tmp_path / 'chianti.h5'), '--ascii-dbase', str(ascii_dbase_root), *download_option])
    assert result.exit_code != 0
    assert 'already exists' in result.output
    assert not check_database_arguments


def test_missing_click(monkeypatch):
    monkeypatch.setitem(sys.modules, 'click', None)
    with pytest.raises(ImportError, match=r'pip install "fiasco\[cli\]"'):
        importlib.reload(cli)
