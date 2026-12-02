"""Read and solve the five-period stochastic lot-sizing SMPS instance."""

from pathlib import Path

import gurobipy as gb

from smps.read import StochasticModel


def main() -> None:
    stochastic = StochasticModel(str(Path(__file__).with_name('lot_sizing')))
    try:
        with stochastic.generate_deterministic_equivalent() as model:
            model.Params.Threads = 1
            model.Params.MIPGap = 0
            model.Params.TimeLimit = 30
            model.optimize()
            if model.Status != gb.GRB.OPTIMAL:
                raise RuntimeError(f'Expected an optimal solution; solver status {model.Status}.')
            print(f'Expected total cost: {model.ObjVal:.6f}')
            print('Nonzero decisions (X=production, I=inventory, Y=setup; @node):')
            for variable in model.getVars():
                if abs(variable.X) > 1e-6:
                    print(f'  {variable.VarName}: {variable.X:g}')
    finally:
        stochastic.nominal_model.dispose()


if __name__ == '__main__':
    main()
