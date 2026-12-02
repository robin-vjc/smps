"""Independent two-stage extensive form, built from Gurobi's core reader and HiGHS."""

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

from tests.benchmarks import read_core


def outcomes(case, basename):
    if case.archive == 'electric':
        return [(0.3, {'DEMAND1': 3}, {}), (0.4, {'DEMAND1': 5}, {}), (0.3, {'DEMAND1': 7}, {})]
    if case.archive == 'chem':
        return [(0.6, {'DM4T1': 150, 'DM7T1': 200}, {'QS04T1': -58, 'QS07T1': -80}),
                (0.4, {'DM4T1': 100, 'DM7T1': 150}, {'QS04T1': -51, 'QS07T1': -70})]
    if case.archive != 'sizes':
        raise ValueError('No independent two-stage reference specified for ' + case.name)
    result = []
    for line in basename.with_suffix('.sto').read_text().splitlines():
        words = line.split()
        if not words or words[0] in ('STOCH', 'SCENARIOS', 'ENDATA'):
            continue
        if words[0] == 'SC':
            assert words[2].strip("'") == 'ROOT'
            result.append((float(words[3]), {}, {}))
        else:
            assert words[0] == 'RHS1' and len(words) == 3
            result[-1][1][words[1]] = float(words[2])
    return result


def independent_objective(case, basename, directory):
    scenarios = outcomes(case, basename)
    assert len(scenarios) == case.scenarios
    with read_core(basename, directory) as core:
        assert core.ModelSense == 1
        boundary = [line.split()[0] for line in basename.with_suffix('.tim').read_text().splitlines()
                    if len(line.split()) == 3][-1]
        first = core.getVarByName(boundary).index
        variables = core.getVars()
        rows = core.getConstrs()
        nominal = core.getA().tocoo()
        costs = np.array([var.Obj for var in variables])
        lower = np.array([var.LB for var in variables])
        upper = np.array([var.UB for var in variables])
        integer = np.array([var.VType != 'C' for var in variables])
        rhs = np.array([row.RHS for row in rows])
        row_index = {row.ConstrName: index for index, row in enumerate(rows)}
        var_index = {var.VarName: index for index, var in enumerate(variables)}
        nsecond = len(variables) - first
        objective = list(costs[:first])
        row_lo, row_hi, matrix_rows, matrix_cols, matrix_values = [], [], [], [], []
        for index, (probability, rhs_changes, cost_changes) in enumerate(scenarios):
            current_rhs, current_cost = rhs.copy(), costs.copy()
            for name, value in rhs_changes.items():
                current_rhs[row_index[name]] = value
            for name, value in cost_changes.items():
                assert var_index[name] >= first
                current_cost[var_index[name]] = value
            objective.extend(probability * current_cost[first:])
            matrix_rows.extend(nominal.row + index * len(rows))
            matrix_cols.extend(np.where(nominal.col < first, nominal.col,
                                        first + index * nsecond + nominal.col - first))
            matrix_values.extend(nominal.data)
            row_lo.extend(value if row.Sense in ('>', '=') else -np.inf for row, value in zip(rows, current_rhs))
            row_hi.extend(value if row.Sense in ('<', '=') else np.inf for row, value in zip(rows, current_rhs))
        matrix = coo_matrix((matrix_values, (matrix_rows, matrix_cols)),
                            shape=(len(rows) * len(scenarios), len(objective))).tocsc()
        result = milp(np.array(objective),
                      integrality=np.r_[integer[:first], np.tile(integer[first:], len(scenarios))],
                      bounds=Bounds(np.r_[lower[:first], np.tile(lower[first:], len(scenarios))],
                                    np.r_[upper[:first], np.tile(upper[first:], len(scenarios))]),
                      constraints=LinearConstraint(matrix, row_lo, row_hi),
                      options={'time_limit': 30, 'mip_rel_gap': 1e-8})
        assert result.success, result.message
        return result.fun + core.ObjCon
