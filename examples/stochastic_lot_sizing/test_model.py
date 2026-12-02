"""Compare SMPS with a direct translation of the supplied OPL formulation."""

from pathlib import Path

import gurobipy as gb
import numpy as np
import pytest

from smps.read import StochasticModel


SCENARIOS = ('hh', 'hl', 'lh', 'll')
DEMAND = ((20, 20, 20, 20), (15, 15, 10, 10), (25, 20, 25, 20),
          (10, 10, 10, 10), (20, 20, 20, 20))
SETUP = (100, 90, 110, 80, 95)
UNIT = (4, 4.2, 3.8, 4.1, 3.9)
HOLDING = (0.5, 0.6, 0.4, 0.7, 0.5)
LINKS = ((0, 0, 1), (0, 0, 2), (0, 0, 3), (1, 0, 1), (1, 2, 3))


def reference_model() -> gb.Model:
    model = gb.Model('OPL_reference')
    production = model.addVars(5, 4, vtype=gb.GRB.INTEGER, name='production')
    inventory = model.addVars(5, 4, vtype=gb.GRB.INTEGER, name='inventory')
    setup = model.addVars(5, 4, vtype=gb.GRB.BINARY, name='setup')
    model.setObjective(gb.quicksum(
        0.25 * (SETUP[t] * setup[t, s] + UNIT[t] * production[t, s]
                + HOLDING[t] * inventory[t, s])
        for t in range(5) for s in range(4)
    ))
    for t in range(5):
        for s in range(4):
            previous = inventory[t - 1, s] if t else 0
            model.addConstr(inventory[t, s] == previous + production[t, s] - DEMAND[t][s])
            model.addConstr(production[t, s] <= sum(DEMAND[k][s] for k in range(t, 5)) * setup[t, s])
            model.addConstr(setup[t, s] <= production[t, s])
    for t, first, second in LINKS:
        for variables in (production, inventory, setup):
            model.addConstr(variables[t, first] == variables[t, second])
    return model


def optimize(model: gb.Model) -> None:
    model.Params.OutputFlag = 0
    model.Params.Threads = 1
    model.Params.MIPGap = 0
    model.Params.TimeLimit = 30
    model.optimize()
    assert model.Status == gb.GRB.OPTIMAL


def test_smps_matches_opl() -> None:
    stochastic = StochasticModel(str(Path(__file__).with_name('lot_sizing')))
    try:
        assert stochastic.periods == ['P1', 'P2', 'P3', 'P4', 'P5']
        assert set(stochastic.scenarios) == set(SCENARIOS)
        for s, name in enumerate(SCENARIOS):
            scenario = stochastic.scenarios[name]
            assert scenario.probability == pytest.approx(0.25)
            for t in range(5):
                stage = t + 1
                np.testing.assert_array_equal(scenario.b[stage], [DEMAND[t][s], 0, 0])
                np.testing.assert_allclose(scenario.c[stage], [UNIT[t], HOLDING[t], SETUP[t]])
                np.testing.assert_array_equal(scenario.vtype[stage], ['I', 'I', 'B'])
                group = [other for other in range(4)
                         if all(DEMAND[k][other] == DEMAND[k][s] for k in range(t + 1))]
                capacity = min(sum(DEMAND[k][other] for k in range(t, 5)) for other in group)
                np.testing.assert_array_equal(scenario.A[stage, stage].toarray(),
                                              [[1, -1, 0], [1, 0, -capacity], [-1, 0, 1]])

        with stochastic.generate_deterministic_equivalent() as model, reference_model() as reference:
            assert model.NumVars == 45
            assert model.NumConstrs == 45
            optimize(model)
            optimize(reference)
            assert model.ObjVal == pytest.approx(574.25, abs=1e-6)
            assert model.ObjVal == pytest.approx(reference.ObjVal, abs=1e-6)

            # Fix the OPL variables to the SMPS policy to check every original constraint.
            for s, name in enumerate(SCENARIOS):
                scenario = stochastic.scenarios[name]
                nodes = ['1'] + scenario.genealogy[1:]
                for t, node in enumerate(nodes):
                    for prefix, label in (('X', 'production'), ('I', 'inventory'), ('Y', 'setup')):
                        variable = model.getVarByName(f'{prefix}{t + 1}@{node}')
                        original = reference.getVarByName(f'{label}[{t},{s}]')
                        assert variable is not None and original is not None
                        original.LB = original.UB = round(variable.X)
            optimize(reference)
            assert model.ObjVal == pytest.approx(reference.ObjVal, abs=1e-6)
    finally:
        stochastic.nominal_model.dispose()
