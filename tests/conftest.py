import hashlib

import gurobipy as gb
import pytest

from smps.read import StochasticModel
from tests.benchmarks import BENCHMARKS, SUPPORTED, archive_path, stage_benchmark


def pytest_addoption(parser):
    parser.addoption('--require-benchmarks', action='store_true',
                     help='Fail rather than skip when the public benchmark cache is missing.')


@pytest.fixture(scope='session')
def benchmark_cache(request):
    missing = sorted({case.archive for case in BENCHMARKS if not archive_path(case.archive).is_file()})
    if missing:
        message = 'Missing benchmark archives: {}. Run python -m tests.fetch_benchmarks.'.format(', '.join(missing))
        if request.config.getoption('--require-benchmarks'):
            pytest.fail(message)
        pytest.skip(message)


@pytest.fixture(scope='session', params=SUPPORTED, ids=lambda case: case.name)
def benchmark(request, benchmark_cache, tmp_path_factory):
    case = request.param
    directory = tmp_path_factory.mktemp(case.name)
    basename = stage_benchmark(case, directory)
    hashes = {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in directory.iterdir()}
    sm = StochasticModel(str(basename))
    yield case, basename, sm
    sm.nominal_model.dispose()
    for name, expected in hashes.items():
        assert hashlib.sha256((directory / name).read_bytes()).hexdigest() == expected


@pytest.fixture(scope='session')
def solved_benchmark(benchmark):
    case, _, sm = benchmark
    with sm.generate_deterministic_equivalent() as model:
        model.Params.OutputFlag = 0
        model.Params.Threads = 1
        model.Params.Seed = 0
        model.Params.TimeLimit = 30
        model.Params.MIPGap = 1e-8
        model.Params.FeasibilityTol = 1e-9
        model.Params.IntFeasTol = 1e-9
        model.optimize()
        assert model.Status == gb.GRB.OPTIMAL, '{}: solver status {}, not optimal'.format(case.name, model.Status)
        yield model
