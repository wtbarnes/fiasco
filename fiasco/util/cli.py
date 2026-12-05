"""
CLI entrypoints for various tasks.
"""

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
import pathlib

from packaging.version import InvalidVersion, Version

# NOTE: The scripts are installed with or without the "cli" extra, so say how to get click.
# matplotlib is always there, as plasmapy needs it.
try:
    import click
except ImportError as e:
    raise ImportError('The command line tools of fiasco need click. '
                      'Install it with: pip install "fiasco[cli]"') from e

import fiasco

from fiasco.util import check_database, parse_ion_name, read_chianti_version
from fiasco.util.setup_db import LATEST_VERSION, _get_chianti_dbase_url


def _parse_version(ctx, param, value):
    # NOTE: The URL is made from the version, and "v9.0.1" would be looked for as "vv9.0.1"
    try:
        return value if value is None else str(Version(value))
    except InvalidVersion:
        raise click.BadParameter(f'{value} is not a version number.')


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
    help=('Version of the CHIANTI database to download, for example 9.0.1. '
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
    hdf5_dbase_root = pathlib.Path(output)
    if hdf5_dbase_root.exists():
        click.echo(f'HDF5 database already exists at {hdf5_dbase_root}')
        return
    ascii_dbase_root = ascii_dbase
    if ascii_dbase_root is None:
        ascii_dbase_root = hdf5_dbase_root.parent / 'dbase'
    # NOTE: As in check_database, a tree is there if it has a VERSION file
    if (ascii_dbase_root / 'VERSION').is_file():
        # NOTE: This has to come before the default URL is set, as an existing tree is only
        # a problem when a download is asked for
        if url is not None or version is not None:
            raise click.UsageError(f'ASCII database already exists at {ascii_dbase_root}. '
                                   'Specify URL, version, or existing path.')
        # NOTE: Without --ascii-dbase this may be a tree that an earlier build left there
        click.echo(f'Building from the CHIANTI {read_chianti_version(ascii_dbase_root)} database '
                   f'at {ascii_dbase_root}')
    elif ascii_dbase_root.is_dir() and any(ascii_dbase_root.iterdir()):
        raise click.UsageError(f'There is no ASCII database at {ascii_dbase_root}, as it has no VERSION file, '
                               'and the database is not downloaded to it, as it is not empty. '
                               'Pass the top of a database tree or an empty directory.')
    if url is None:
        url = _get_chianti_dbase_url(version=version)
    kwargs = {
        'ask_before': False,
        'check_chianti_version': False,
        'show_progress': True,
        'ascii_dbase_url': url,
        'ascii_dbase_root': ascii_dbase_root,
    }
    # NOTE: A build takes minutes, and what is left of one that is stopped would be taken for
    # a database the next time. So it is built under another name and renamed when it is done.
    partial_dbase_root = hdf5_dbase_root.with_name(f'{hdf5_dbase_root.name}.partial')
    partial_dbase_root.unlink(missing_ok=True)
    hdf5_dbase_root.parent.mkdir(parents=True, exist_ok=True)
    try:
        check_database(partial_dbase_root, **kwargs)
        partial_dbase_root.replace(hdf5_dbase_root)
    finally:
        partial_dbase_root.unlink(missing_ok=True)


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
    type=(click.FloatRange(0, 12), click.FloatRange(0, 12), click.IntRange(min=1)),
    metavar='MIN MAX NUMBER',
    default=(4,9,100),
    show_default=True,
    help=('Minimum and maximum of the base 10 logarithm of the temperature in K, '
          'and the number of temperatures.')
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
    temperature = np.logspace(*temperature) * u.K
    el = fiasco.Element(element, temperature, hdf5_dbase_root=database)
    if not ion_names:
        ion_names = [ion.ion_name for ion in el]
    fig = plt.figure(figsize=(10,4), layout='constrained')
    ax = fig.add_subplot()
    for name in ion_names:
        # NOTE: An element finds an ion by its stage alone, and stage 0 would be its last ion
        atomic_number, ionization_stage = parse_ion_name(name)
        if atomic_number != el.atomic_number or not 1 <= ionization_stage <= el.atomic_number + 1:
            raise click.BadParameter(f'{name} is not an ion of {el.element_name}.', param_hint='--ion')
        ion = el[name]
        if calculate_rates:
            ionization_fraction = el.equilibrium_ionization[:, ion.charge_state]
        else:
            ionization_fraction = ion.ionization_fraction
        ax.plot(el.temperature, ionization_fraction)
        # NOTE: The tabulated fractions are NaN outside of the temperatures of the table
        if np.all(np.isnan(ionization_fraction)):
            continue
        imax = np.nanargmax(ionization_fraction)
        ax.text(el.temperature[imax].to_value('K'),
                ionization_fraction[imax].to_value(),
                ion.ionization_stage_roman,
                verticalalignment='bottom',
                horizontalalignment='center')
    ax.set_xscale('log')
    ax.set_xlabel('Temperature [K]')
    ax.set_ylabel('Ionization Fraction')
    ax.set_title(f'{el.element_name.capitalize()} Ionization Fractions in Equilibrium')
    ax.set_xlim(el.temperature[[0,-1]].to_value('K'))
    if filename is None:
        plt.show()
    else:
        fig.savefig(filename)
