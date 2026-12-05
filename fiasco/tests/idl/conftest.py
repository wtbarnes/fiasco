import pytest

import fiasco.ions

from .helpers import IDLSpline, get_chianti_idl_version, setup_idl_environment


@pytest.fixture(scope="session")
def idl_env(ascii_dbase_root, request):
    # NOTE: The reason that we return None here rather than calling pytest.skip
    # is that the IDL tests can still be run if there is a file containing the IDL
    # results available. Thus, we have to wait until later to decide if we want to
    # skip the test.
    idl_executable = request.config.getoption('--idl-executable', default=None)
    idl_codebase_root = request.config.getoption('--idl-codebase-root', default=None)
    if idl_executable is None or idl_codebase_root is None:
        return None
    return setup_idl_environment(ascii_dbase_root, idl_codebase_root, idl_executable)


@pytest.fixture
def idl_interpolation(monkeypatch):
    # NOTE: This is for the level-resolved ionization and charge transfer rates, so that what is
    # calculated from them is compared with the IDL software without the difference from how
    # they are interpolated.
    monkeypatch.setattr(fiasco.ions, 'CubicSpline', IDLSpline)


@pytest.fixture(scope="session")
def chianti_idl_version(request):
    idl_codebase_root = request.config.getoption('--idl-codebase-root', default=None)
    if idl_codebase_root is None:
        return None
    return get_chianti_idl_version(idl_codebase_root)
