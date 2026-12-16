"""
CLI entrypoints for various tasks.
"""

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
import pathlib
import tarfile

from packaging.version import InvalidVersion, Version
from plasmapy.particles.exceptions import ParticleError
from tempfile import TemporaryDirectory

# NOTE: The scripts are installed with or without the "cli" extra, so say how to get click.
# matplotlib is always there, as plasmapy needs it.
try:
    import click
except ImportError as e:
    raise ImportError('The command line tools of fiasco need click. '
                      'Install it with: pip install "fiasco[cli]"') from e

import fiasco

from fiasco.util import (
    build_hdf5_dbase,
    download_dbase,
    parse_ion_name,
    read_chianti_version,
)
from fiasco.util.exceptions import (
    MissingDatabaseError,
    MissingDatasetException,
    MissingIonError,
)
from fiasco.util.setup_db import (
    _get_chianti_dbase_url,
    LATEST_VERSION,
    SUPPORTED_VERSIONS,
)


def _parse_version(ctx, param, value):
    if value is None:
        return None
    try:
        version = Version(value)
    except InvalidVersion:
        raise click.BadParameter(f'{value} is not a version number.')
    # Zenodo records are keyed by the published spelling, e.g. 10.1 for 10.1.0.
    for supported in SUPPORTED_VERSIONS:
        if version == Version(supported):
            return supported
    raise click.BadParameter(f'No download for CHIANTI {value}. Choose from {", ".join(SUPPORTED_VERSIONS)} '
                             'or supply an archive with --url.')


def _database_version(tree):
    try:
        return read_chianti_version(tree)
    except (InvalidVersion, IndexError) as e:
        raise click.ClickException('Invalid CHIANTI VERSION file.') from e


def _download_database(url, destination):
    destination.mkdir(parents=True, exist_ok=True)
    # Publish VERSION last so an interrupted extraction cannot look like a complete tree.
    with TemporaryDirectory(dir=destination) as tmp:
        tree = pathlib.Path(tmp)
        try:
            download_dbase(url, tree)
        except ValueError as e:
            raise click.BadParameter(str(e), param_hint='--url') from e
        if not (tree / 'VERSION').is_file():
            raise click.ClickException('The archive has no top-level VERSION file.')
        version = _database_version(tree)
        if any(path.name != tree.name for path in destination.iterdir()):
            raise click.ClickException(f'{destination} changed during the download.')
        for path in sorted(tree.iterdir(), key=lambda p: p.name == 'VERSION'):
            path.rename(destination / path.name)
    return version


@click.command()
@click.argument(
    'output',
    type=click.Path(path_type=pathlib.Path, dir_okay=False, file_okay=True),
)
@click.option(
    '--ascii-dbase',
    'ascii_dbase',
    type=click.Path(path_type=pathlib.Path, file_okay=False, dir_okay=True),
    default=None,
    help=('Path to the top of the ASCII CHIANTI database tree, which is what !xuvtop points to '
          'in IDL. If there is nothing at this path, or an empty directory, the database is '
          'downloaded to it. '
          'Default: a directory named dbase next to OUTPUT.'),
)
@click.option(
    '--url',
    type=str,
    default=None,
    help=('URL of the tar file of the ASCII CHIANTI database to download. '
          'Cannot be used with --version.'),
)
@click.option(
    '--version',
    type=str,
    default=None,
    callback=_parse_version,
    help=('Version of the CHIANTI database to download from Zenodo, for example 9.0.1. '
          f'Cannot be used with --url. Default: {LATEST_VERSION}.'),
)
def build_and_download_database(output, ascii_dbase, url, version):
    """
    Build the HDF5 CHIANTI database at OUTPUT from an ASCII database tree.

    The ASCII database is downloaded first if it is not there. To build from
    a tree that is already there, pass its path with --ascii-dbase and leave
    out --url and --version. Nothing is done if OUTPUT exists.
    """
    if url is not None and version is not None:
        raise click.UsageError('Specify either --url or --version, not both.')
    if output.exists():
        click.echo(f'HDF5 database already exists at {output}')
        return
    if ascii_dbase is None:
        ascii_dbase = output.parent / 'dbase'
    if ascii_dbase.resolve().is_relative_to(output.resolve()):
        raise click.UsageError('OUTPUT must be a file separate from the ASCII database directory.')
    try:
        if (ascii_dbase / 'VERSION').is_file():
            if url is not None or version is not None:
                raise click.UsageError(f'ASCII database already exists at {ascii_dbase}. '
                                       'Omit --url and --version to use it.')
            tree_version = _database_version(ascii_dbase)
        else:
            if ascii_dbase.is_dir() and any(ascii_dbase.iterdir()):
                raise click.UsageError(f'{ascii_dbase} is not empty and has no VERSION file. '
                                       'Pass the top of a database tree or an empty directory.')
            if url is None:
                url = _get_chianti_dbase_url(version)
            tree_version = _download_database(url, ascii_dbase)
        click.echo(f'Building from the CHIANTI {tree_version} database at {ascii_dbase}')
        output.parent.mkdir(parents=True, exist_ok=True)
        # A private directory keeps failed builds out of the way. A hard link publishes
        # the complete file without overwriting another build that finished first.
        with TemporaryDirectory(dir=output.parent) as tmp:
            partial = pathlib.Path(tmp) / output.name
            build_hdf5_dbase(ascii_dbase, partial)
            output.hardlink_to(partial)
    except (OSError, tarfile.TarError) as e:
        raise click.ClickException(str(e)) from e


def _parse_temperature(ctx, param, value):
    low, high, count = value
    if not low < high:
        raise click.BadParameter('MIN must be less than MAX.')
    return np.logspace(low, high, count) * u.K


def _select_ion(element, name):
    try:
        atomic_number, stage = parse_ion_name(name)
    except (ValueError, ParticleError) as e:
        raise click.BadParameter(f'Invalid ion {name!r}. Try "Fe XVI" or "Fe 16".', param_hint='--ion') from e
    # Element indexes by stage alone, so stage 0 would silently select the last ion.
    if atomic_number != element.atomic_number or not 1 <= stage <= element.atomic_number + 1:
        raise click.BadParameter(f'{name} is not an ion of {element.element_name}.', param_hint='--ion')
    return element[stage - 1]


@click.command()
@click.argument(
    'element',
    type=str,
)
@click.option(
    '--rates',
    'calculate_rates',
    is_flag=True,
    help=('Calculate the ionization fractions from the ionization and recombination rates. '
          'By default, the tabulated ionization fractions in the database are used.')
)
@click.option(
    '--temperature',
    # NOTE: The limits are there to refuse a temperature in K, which would overflow
    type=(click.FloatRange(0, 12), click.FloatRange(0, 12), click.IntRange(min=2)),
    callback=_parse_temperature,
    metavar='MIN MAX NUMBER',
    default=(4,9,100),
    show_default=True,
    help=('Minimum and maximum of the base 10 logarithm of the temperature in K, '
          'and the number of temperatures (at least two).')
)
@click.option(
    '--ion',
    'ion_names',
    multiple=True,
    type=str,
    help=('Name of an ion to plot, for example "Fe XVI" or "Fe 16". Can be given more than once. '
          'By default, all ions of the element are plotted.'),
)
@click.option(
    '--filename',
    type=click.Path(path_type=pathlib.Path, file_okay=True, dir_okay=False),
    default=None,
    help=('File to save the plot to. The format is set by the extension, for example .png or .pdf. '
          'By default, the plot is shown in a window.')
)
@click.option(
    '--database',
    type=click.Path(path_type=pathlib.Path, file_okay=True, dir_okay=False, exists=True),
    default=None,
    help=('Path to the HDF5 CHIANTI database. By default, the database in the fiasco '
          'configuration is used.')
)
def plot_ionization_equilibrium(element, calculate_rates, temperature, ion_names, filename, database):
    """
    Make a quick-look plot of the ionization fractions in equilibrium of ELEMENT.

    ELEMENT is the name or the symbol of an element, for example iron or Fe.
    The fraction of each of its ions is plotted against temperature, and
    labeled with the ionization stage.
    """
    try:
        el = fiasco.Element(element, temperature, hdf5_dbase_root=database)
    except ParticleError as e:
        raise click.BadParameter(f'Unknown element {element!r}.', param_hint='ELEMENT') from e
    except (KeyError, MissingIonError) as e:
        raise click.BadParameter(f'{element} is unavailable in this database.', param_hint='ELEMENT') from e
    except (OSError, MissingDatabaseError) as e:
        raise click.ClickException(str(e)) from e

    ions = [_select_ion(el, name) for name in ion_names] if ion_names else el
    try:
        if calculate_rates:
            fractions = el.equilibrium_ionization()
            curves = [fractions[:, ion.charge_state] for ion in ions]
        else:
            curves = [ion.ionization_fraction for ion in ions]
    except MissingDatasetException as e:
        raise click.ClickException(str(e)) from e
    # Tabulated fractions are NaN outside the temperature range of the table.
    if not np.any(np.isfinite(curves)):
        raise click.BadParameter('No ionization fractions at these temperatures.', param_hint='--temperature')

    fig, ax = plt.subplots(figsize=(10,4), layout='constrained')
    for ion, ionization_fraction in zip(ions, curves):
        if np.all(np.isnan(ionization_fraction)):
            continue
        ax.plot(el.temperature, ionization_fraction)
        imax = np.nanargmax(ionization_fraction)
        # Neutral and fully stripped ions often peak at the ends of the range.
        offset, alignment = 0, 'center'
        if imax == 0:
            offset, alignment = 3, 'left'
        elif imax == len(temperature) - 1:
            offset, alignment = -3, 'right'
        ax.annotate(ion.ionization_stage_roman,
                    (temperature[imax].to_value('K'), ionization_fraction[imax].to_value()),
                    xytext=(offset, 3), textcoords='offset points',
                    va='bottom', ha=alignment)
    ax.margins(y=0.1)
    ax.set_xscale('log')
    ax.set_xlabel('Temperature [K]')
    ax.set_ylabel('Ionization Fraction')
    ax.set_title(f'{el.element_name.capitalize()} Ionization Fractions in Equilibrium')
    ax.set_xlim(el.temperature[[0,-1]].to_value('K'))
    if filename is None:
        plt.show()
    else:
        try:
            fig.savefig(filename)
        except (OSError, ValueError) as e:
            raise click.BadParameter(str(e), param_hint='--filename') from e
        finally:
            plt.close(fig)
