import numpy as np
import pytest

from tests.benchmarks import read_core

pytestmark = pytest.mark.benchmark


def test_nominal_model_matches_independent_mps_reader(benchmark, tmp_path):
    _, basename, sm = benchmark
    with read_core(basename, tmp_path) as core:
        variables = {var.VarName: var for var in core.getVars()}
        rows = {row.ConstrName: row for row in core.getConstrs()}
        assert set(sm.var_names) == set(variables)
        assert set(sm.constr_names) == set(rows)
        reference = core.getA().tocsr()
        for stage, names in sm.stage_vars.items():
            for attribute, gurobi in (('c', 'Obj'), ('lb', 'LB'), ('ub', 'UB')):
                np.testing.assert_allclose(getattr(sm, attribute)[stage], [getattr(variables[name], gurobi) for name in names])
            np.testing.assert_array_equal(sm.vtype[stage], [variables[name].VType for name in names])
        for stage, names in sm.stage_constrs.items():
            np.testing.assert_allclose(sm.b[stage], [rows[name].RHS for name in names])
            np.testing.assert_array_equal(sm.b_sense[stage].ravel(), [rows[name].Sense for name in names])
        for (row_stage, col_stage), matrix in sm.A.items():
            expected = reference[[rows[name].index for name in sm.stage_constrs[row_stage]], :]
            expected = expected[:, [variables[name].index for name in sm.stage_vars[col_stage]]]
            difference = (matrix.tocsr() - expected).tocoo()
            np.testing.assert_allclose(difference.data, 0, atol=1e-6)


def test_scenario_probabilities_and_sparse_block_integrity(benchmark):
    case, _, sm = benchmark
    assert len(sm.periods) == case.stages
    assert len(sm.scenarios) == case.scenarios
    assert sum(scenario.probability for scenario in sm.scenarios.values()) == pytest.approx(1, abs=1e-8)
    for scenario in sm.scenarios.values():
        assert 0 < scenario.probability <= 1
        assert len(scenario.genealogy) == case.stages
        for (row_stage, col_stage), matrix in scenario.A.items():
            assert matrix.shape == (len(scenario.b[row_stage]), len(scenario.c[col_stage]))
            assert np.isfinite(matrix.tocoo().data).all()
        for stage in scenario.c:
            assert np.isfinite(scenario.c[stage]).all()
            assert np.isfinite(scenario.b[stage]).all()
            assert np.less_equal(scenario.lb[stage], scenario.ub[stage]).all()


def test_extensive_form_dimensions_and_integrality(benchmark, solved_benchmark):
    case, _, _ = benchmark
    assert solved_benchmark.NumConstrs == case.rows
    assert solved_benchmark.NumVars == case.columns
    assert solved_benchmark.NumIntVars == case.integers
