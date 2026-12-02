import pytest

from tests.benchmark_reference import independent_objective

pytestmark = pytest.mark.benchmark


def test_objective_matches_external_reference(benchmark, solved_benchmark, tmp_path):
    case, basename, _ = benchmark
    reference = case.objective if case.objective is not None else independent_objective(case, basename, tmp_path)
    assert solved_benchmark.ObjVal == pytest.approx(reference, rel=1e-7, abs=1e-6)


def test_solution_is_primal_feasible_and_integral(solved_benchmark):
    assert solved_benchmark.ConstrVio <= 1e-6
    assert solved_benchmark.BoundVio <= 1e-6
    if solved_benchmark.IsMIP:
        assert solved_benchmark.IntVio <= 1e-6
