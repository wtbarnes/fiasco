"""
Tests for the command line tools
"""
import astropy.units as u
import h5py
import importlib
import matplotlib.pyplot as plt
import numpy as np
import pytest
import sys
import tarfile

from click.testing import CliRunner
from unittest.mock import patch

import fiasco

from fiasco.util import cli, setup_db


@pytest.fixture
def database_calls(monkeypatch):
    arguments = {}

    def download(url, tree):
        arguments['ascii_dbase_url'] = url
        (tree / 'VERSION').write_text('9.0.1\n')

    def build(ascii_dbase_root, hdf5_dbase_root):
        hdf5_dbase_root.touch()
        arguments['ascii_dbase_root'] = ascii_dbase_root

    monkeypatch.setattr(cli, 'download_dbase', download)
    monkeypatch.setattr(cli, 'build_hdf5_dbase', build)
    return arguments


@pytest.fixture
def ascii_tree(tmp_path):
    # NOTE: The VERSION file is what makes a directory an ASCII database
    ascii_tree = tmp_path / 'chianti'
    ascii_tree.mkdir()
    (ascii_tree / 'VERSION').write_text('11.0.2\n')
    return ascii_tree


def test_build_database_from_existing_tree(tmp_path, ascii_tree, database_calls):
    hdf5_dbase_root = tmp_path / 'chianti.h5'
    result = CliRunner().invoke(cli.build_and_download_database,
                                [str(hdf5_dbase_root), '--ascii-dbase', str(ascii_tree)])
    assert result.exit_code == 0, result.output
    assert database_calls == {'ascii_dbase_root': ascii_tree}
    assert [path.name for path in tmp_path.glob('*.h5*')] == [hdf5_dbase_root.name]


def test_build_database_in_new_directory(tmp_path, ascii_tree, database_calls):
    hdf5_dbase_root = tmp_path / 'new' / 'directory' / 'chianti.h5'
    result = CliRunner().invoke(cli.build_and_download_database,
                                [str(hdf5_dbase_root), '--ascii-dbase', str(ascii_tree)])
    assert result.exit_code == 0, result.output
    assert hdf5_dbase_root.is_file()


def test_build_database_from_tree_of_earlier_build(tmp_path, database_calls):
    # Without --ascii-dbase, a tree next to the HDF5 database is used, so say which version it is
    (tmp_path / 'dbase').mkdir()
    (tmp_path / 'dbase' / 'VERSION').write_text('8.0.7\n')
    result = CliRunner().invoke(cli.build_and_download_database, [str(tmp_path / 'chianti.h5')])
    assert result.exit_code == 0, result.output
    assert f"CHIANTI 8.0.7 database at {tmp_path / 'dbase'}" in result.output.replace('\n', '')
    assert database_calls['ascii_dbase_root'] == tmp_path / 'dbase'


@pytest.mark.parametrize('download_option', [
    ['--version', '9.0.1'],
    ['--url', 'https://example.org/chianti.tar.gz'],
])
def test_build_database_download_to_existing_tree(tmp_path, ascii_tree, database_calls, download_option):
    result = CliRunner().invoke(cli.build_and_download_database,
                                [str(tmp_path / 'chianti.h5'), '--ascii-dbase', str(ascii_tree), *download_option])
    assert result.exit_code != 0
    assert 'already exists' in result.output
    assert not database_calls


@pytest.mark.parametrize(('download_option', 'url'), [
    ([], setup_db._get_chianti_dbase_url()),
    (['--version', '9.0.1'], setup_db._get_chianti_dbase_url('9.0.1')),
    (['--version', 'v9.0.1'], setup_db._get_chianti_dbase_url('9.0.1')),
    (['--version', '10.1.0'], setup_db._get_chianti_dbase_url('10.1')),
    (['--url', 'http://example.org/chianti.tar.gz'], 'http://example.org/chianti.tar.gz'),
])
def test_build_database_download(tmp_path, database_calls, download_option, url):
    result = CliRunner().invoke(cli.build_and_download_database, [str(tmp_path / 'chianti.h5'), *download_option])
    assert result.exit_code == 0, result.output
    assert database_calls['ascii_dbase_url'] == url
    # Without --ascii-dbase, the tree is downloaded to a directory next to the HDF5 database
    assert database_calls['ascii_dbase_root'] == tmp_path / 'dbase'
    assert (tmp_path / 'dbase' / 'VERSION').is_file()


@pytest.mark.parametrize('download_option', [[], ['--version', '9.0.1']])
def test_build_database_download_to_empty_directory(tmp_path, database_calls, download_option):
    ascii_dbase_root = tmp_path / 'chianti'
    ascii_dbase_root.mkdir()
    result = CliRunner().invoke(cli.build_and_download_database,
                                [str(tmp_path / 'chianti.h5'), '--ascii-dbase', str(ascii_dbase_root), *download_option])
    assert result.exit_code == 0, result.output
    assert database_calls['ascii_dbase_root'] == ascii_dbase_root


@pytest.mark.parametrize('download_option', [[], ['--version', '9.0.1']])
def test_build_database_not_a_tree(tmp_path, database_calls, download_option):
    # A directory above or below the top of the tree, for example, has files and no VERSION file
    ascii_dbase_root = tmp_path / 'chianti'
    (ascii_dbase_root / 'dbase').mkdir(parents=True)
    result = CliRunner().invoke(cli.build_and_download_database,
                                [str(tmp_path / 'chianti.h5'), '--ascii-dbase', str(ascii_dbase_root), *download_option])
    assert result.exit_code != 0
    assert 'no VERSION file' in result.output
    assert not database_calls


def test_build_database_not_a_version(tmp_path, database_calls):
    result = CliRunner().invoke(cli.build_and_download_database, [str(tmp_path / 'chianti.h5'), '--version', 'latest'])
    assert result.exit_code != 0
    assert 'latest is not a version number' in result.output
    assert not database_calls


def test_build_database_url_and_version(tmp_path, database_calls):
    result = CliRunner().invoke(cli.build_and_download_database,
                                [str(tmp_path / 'chianti.h5'),
                                 '--version', '9.0.1',
                                 '--url', 'http://example.org/chianti.tar.gz'])
    assert result.exit_code != 0
    assert 'not both' in result.output
    assert not database_calls


def test_build_database_unsupported_version(tmp_path, database_calls):
    result = CliRunner().invoke(cli.build_and_download_database, [str(tmp_path / 'chianti.h5'), '--version', '99'])
    assert result.exit_code == 2
    assert 'No download for CHIANTI 99' in result.output
    assert '--url' in result.output
    assert not database_calls


@pytest.mark.parametrize('value', ['', 'invalid'])
def test_build_database_invalid_version_file(tmp_path, ascii_tree, database_calls, value):
    (ascii_tree / 'VERSION').write_text(value)
    result = CliRunner().invoke(cli.build_and_download_database,
                                [str(tmp_path / 'chianti.h5'), '--ascii-dbase', str(ascii_tree)])
    assert result.exit_code == 1
    assert 'Invalid CHIANTI VERSION file' in result.output
    assert not database_calls


def test_build_database_output_is_ascii_directory(tmp_path, database_calls):
    result = CliRunner().invoke(cli.build_and_download_database, [str(tmp_path / 'dbase')])
    assert result.exit_code == 2
    assert 'OUTPUT' in result.output
    assert not database_calls


def test_build_database_invalid_url(tmp_path, monkeypatch):
    monkeypatch.setattr(setup_db, 'FIASCO_HOME', tmp_path / 'cache')
    output = tmp_path / 'chianti.h5'
    result = CliRunner().invoke(cli.build_and_download_database, [str(output), '--url', 'invalid path'])
    assert result.exit_code == 2
    assert '--url' in result.output
    assert not output.exists()


def test_build_database_download_interrupted(tmp_path, monkeypatch):
    def download(url, tree):
        (tree / 'VERSION').write_text('9.0.1\n')
        raise KeyboardInterrupt

    monkeypatch.setattr(cli, 'download_dbase', download)
    output = tmp_path / 'chianti.h5'
    result = CliRunner().invoke(cli.build_and_download_database, [str(output)])
    assert result.exit_code != 0
    assert not output.exists()
    assert not any((tmp_path / 'dbase').iterdir())


def test_build_database_from_archive(tmp_path, ascii_dbase_root, monkeypatch):
    # Exercise the download, extraction, HDF5 writer and ion index without network access.
    monkeypatch.setattr(setup_db, 'FIASCO_HOME', tmp_path / 'cache')
    archive = tmp_path / 'chianti.tar.gz'
    with tarfile.open(archive, 'w:gz') as tar:
        for path in ['VERSION', 'ioneq/chianti.ioneq']:
            tar.add(ascii_dbase_root / path, arcname=path)
    output = tmp_path / 'chianti.h5'
    monkeypatch.chdir(tmp_path)
    result = CliRunner().invoke(cli.build_and_download_database, [output.name, '--url', archive.as_uri()])
    assert result.exit_code == 0, result.output
    assert (tmp_path / 'dbase' / 'ioneq' / 'chianti.ioneq').is_file()
    with h5py.File(output, 'r') as database:
        assert b'He 2' in database['ion_index'][:]


def test_build_database_stopped(tmp_path, ascii_tree, monkeypatch):
    # What is left of a build that is stopped is not taken for a database the next time
    def build(ascii_dbase_root, hdf5_dbase_root):
        hdf5_dbase_root.touch()
        raise KeyboardInterrupt

    monkeypatch.setattr(cli, 'build_hdf5_dbase', build)
    result = CliRunner().invoke(cli.build_and_download_database,
                                [str(tmp_path / 'chianti.h5'), '--ascii-dbase', str(ascii_tree)])
    assert result.exit_code != 0
    assert list(tmp_path.iterdir()) == [ascii_tree]


def test_build_database_preserves_other_files(tmp_path, ascii_tree, monkeypatch):
    output = tmp_path / 'chianti.h5'
    other = tmp_path / 'chianti.h5.partial'
    other.write_text('unrelated file')

    def build(ascii_dbase_root, hdf5_dbase_root):
        output.write_text('another build')
        hdf5_dbase_root.touch()

    monkeypatch.setattr(cli, 'build_hdf5_dbase', build)
    result = CliRunner().invoke(cli.build_and_download_database, [str(output), '--ascii-dbase', str(ascii_tree)])
    assert result.exit_code == 1
    assert output.read_text() == 'another build'
    assert other.read_text() == 'unrelated file'


def test_build_database_exists(tmp_path, database_calls):
    hdf5_dbase_root = tmp_path / 'chianti.h5'
    hdf5_dbase_root.touch()
    result = CliRunner().invoke(cli.build_and_download_database, [str(hdf5_dbase_root)])
    assert result.exit_code == 0, result.output
    assert 'already exists' in result.output
    assert not database_calls


@pytest.fixture
def plot_helium(tmp_path, hdf5_dbase_root):
    def plot(*options):
        filename = tmp_path / 'helium.png'
        args = ['He', '--database', str(hdf5_dbase_root), '--filename', str(filename), *options]
        with patch.object(plt, 'close', wraps=plt.close) as close:
            result = CliRunner().invoke(cli.plot_ionization_equilibrium, args)
        assert result.exit_code == 0, result.output
        assert filename.is_file()
        return close.call_args.args[0].axes[0]
    return plot


@pytest.mark.parametrize(('options', 'stages', 'temperature_limits'), [
    ([], ['I', 'II', 'III'], (1e4, 1e9)),
    (['--rates'], ['I', 'II', 'III'], (1e4, 1e9)),
    (['--ion', 'He II', '--ion', 'He 3', '--temperature', '4', '6', '20'], ['II', 'III'], (1e4, 1e6)),
])
def test_plot_ionization_equilibrium(plot_helium, options, stages, temperature_limits):
    ax = plot_helium(*options)
    assert [text.get_text() for text in ax.texts] == stages
    assert len(ax.lines) == len(stages)
    assert np.allclose(ax.get_xlim(), temperature_limits)
    for label in ax.texts:
        assert all(ax.bbox.contains(x, y) for x, y in label.get_window_extent().get_points())


def test_plot_ionization_equilibrium_outside_table(plot_helium):
    # The fractions are tabulated from 10^4 K, and each ion is labeled where the rest is largest
    ax = plot_helium('--temperature', '3', '6', '31')
    assert [text.get_text() for text in ax.texts] == ['I', 'II', 'III']
    for text, line in zip(ax.texts, ax.lines):
        temperature, ionization_fraction = text.xy
        assert temperature >= 1e4
        assert ionization_fraction == np.nanmax(line.get_ydata())


@pytest.mark.parametrize('ion_name', ['Fe 2', 'He 0', 'He 4'])
def test_plot_ionization_equilibrium_ion_of_other_element(tmp_path, hdf5_dbase_root, ion_name):
    filename = tmp_path / 'helium.png'
    result = CliRunner().invoke(cli.plot_ionization_equilibrium,
                                ['He', '--database', str(hdf5_dbase_root), '--filename', str(filename), '--ion', ion_name])
    assert result.exit_code != 0
    assert f'{ion_name} is not an ion of helium' in result.output
    assert not filename.exists()


@pytest.mark.parametrize('temperature', [
    ['1e4', '1e9', '100'],  # in K, and not the logarithm
    ['4', '9', '0'],
    ['4', '9', '1'],
    ['4', '4', '100'],
    ['9', '4', '100'],
    ['nan', '9', '100'],
])
def test_plot_ionization_equilibrium_temperature_error(tmp_path, hdf5_dbase_root, temperature):
    filename = tmp_path / 'helium.png'
    result = CliRunner().invoke(cli.plot_ionization_equilibrium,
                                ['He', '--database', str(hdf5_dbase_root), '--filename', str(filename),
                                 '--temperature', *temperature])
    assert result.exit_code != 0
    assert "Invalid value for '--temperature'" in result.output
    assert not filename.exists()


@pytest.mark.parametrize(('args', 'error'), [
    (['Xx'], 'Unknown element'),
    (['U'], 'unavailable in this database'),
    (['He', '--ion', 'He'], 'Invalid ion'),
    (['He', '--ion', 'He bad'], 'Invalid ion'),
    (['He', '--ion', 'Xx II'], 'Invalid ion'),
    (['He', '--temperature', '2', '3', '100'], 'No ionization fractions'),
])
def test_plot_ionization_equilibrium_invalid_input(tmp_path, hdf5_dbase_root, args, error):
    filename = tmp_path / 'helium.png'
    result = CliRunner().invoke(cli.plot_ionization_equilibrium,
                                [*args, '--database', str(hdf5_dbase_root), '--filename', str(filename)])
    assert result.exit_code == 2
    assert error in result.output
    assert not filename.exists()


def test_plot_ionization_equilibrium_show(hdf5_dbase_root, monkeypatch):
    figures = []
    monkeypatch.setattr(plt, 'show', lambda: figures.append(plt.gcf()))
    result = CliRunner().invoke(cli.plot_ionization_equilibrium, ['helium', '--database', str(hdf5_dbase_root)])
    assert result.exit_code == 0, result.output
    assert len(figures) == 1
    assert len(figures[0].axes[0].lines) == 3
    plt.close(figures[0])


def test_plot_ionization_equilibrium_missing_database(tmp_path):
    # NOTE: Without the check, fiasco asks whether to build a database at this path
    result = CliRunner().invoke(cli.plot_ionization_equilibrium, ['He', '--database', str(tmp_path / 'chianti.h5')])
    assert result.exit_code != 0
    assert 'does not exist' in result.output
    assert 'Build it now?' not in result.output


def test_plot_ionization_equilibrium_rates(plot_helium, hdf5_dbase_root):
    helium = fiasco.Element('He', np.logspace(4, 9, 100)*u.K, hdf5_dbase_root=hdf5_dbase_root)
    tabulated = plot_helium('--ion', 'He II').lines[0].get_ydata()
    assert u.allclose(tabulated, helium[1].ionization_fraction)
    from_rates = plot_helium('--ion', 'He II', '--rates').lines[0].get_ydata()
    assert u.allclose(from_rates, helium.equilibrium_ionization()[:, 1])
    assert not u.allclose(from_rates, tabulated)


def test_missing_click(monkeypatch):
    monkeypatch.setitem(sys.modules, 'click', None)
    with pytest.raises(ImportError, match=r'pip install "fiasco\[cli\]"'):
        importlib.reload(cli)
