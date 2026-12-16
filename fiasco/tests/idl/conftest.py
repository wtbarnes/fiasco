import pytest

import fiasco.ions

from .helpers import get_chianti_idl_version, IDLSpline, setup_idl_environment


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


@pytest.fixture(params=[False, True], ids=['fiasco-spline', 'idl-spline'])
def idl_interpolation(request, monkeypatch):
    # Exercise the public calculation and isolate the effect of IDL's four-point spline.
    if request.param:
        monkeypatch.setattr(fiasco.ions, 'CubicSpline', IDLSpline)
    return request.param


@pytest.fixture(scope="session")
def chianti_idl_version(request):
    idl_codebase_root = request.config.getoption('--idl-codebase-root', default=None)
    if idl_codebase_root is None:
        return None
    return get_chianti_idl_version(idl_codebase_root)
