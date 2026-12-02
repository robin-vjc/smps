# Stochastic lot sizing in SMPS

This is the five-period, four-scenario integer model from the supplied
`stochastic_lot_sizing.mod` and `stochastic_lot_sizing.dat`. The original files
are unchanged. No parser/library changes are required.

## Files and execution

- [lot_sizing.cor](lot_sizing.cor): nominal linear integer model (high/high path).
- [lot_sizing.tim](lot_sizing.tim): five decision periods.
- [lot_sizing.sto](lot_sizing.sto): demand branches and setup coefficient changes.
- [solve.py](solve.py): solve using this repository's FORTRAN reader and Gurobi.
- [test_model.py](test_model.py): independent scenario-indexed OPL translation,
  data checks, optimal-value comparison and original-constraint feasibility check.

With the repository's documented environment installed, run from the repository
root:

```bash
conda activate smps-fortran
python examples/stochastic_lot_sizing/solve.py
python -m pytest examples/stochastic_lot_sizing/test_model.py -q
```

The example requires GNU FORTRAN and a working Gurobi license, just like the
library. It neither downloads data nor writes solver artifacts.

## Formulation

At period `t`, `Xt` is nonnegative integer production, `It` is nonnegative
integer closing inventory and `Yt` is a binary setup decision. Rows encode:

- `BALt`: production + previous inventory - closing inventory = demand
  (initial inventory is zero).
- `CAPt`: production - remaining-demand bound * setup <= 0.
- `MINt`: setup - production <= 0.

The objective is expected setup + production + holding cost, including period-5
holding cost. The core stores **unweighted** costs; the library applies node
reach probabilities. There is no added terminal-inventory equality or capacity
restriction beyond the original setup/production bounds.

Demand is observed **before** the current period's decisions, matching `Linked`.
Period 1 is shared by all scenarios; period 2 has high/low demand nodes; period 3
separates all four histories. Periods 4 and 5 retain those histories even though
their demands are deterministic. All three decisions are shared at each common
node, replacing the explicit OPL nonanticipativity equalities. There are 15
decision nodes, 45 variables and 45 constraints in the deterministic equivalent.

| Scenario | Probability | Demands, periods 1-5 | Parent | First different period |
| --- | --- | --- | --- | --- |
| hh | 0.25 | 20, 15, 25, 10, 20 | ROOT | P1 |
| hl | 0.25 | 20, 15, 20, 10, 20 | hh | P3 |
| lh | 0.25 | 20, 10, 25, 10, 20 | hh | P2 |
| ll | 0.25 | 20, 10, 20, 10, 20 | lh | P3 |

SMPS `SC` probabilities here are unconditional leaf probabilities, not the 0.5
conditional branch probabilities. Child scenarios inherit unchanged parent
data.

### Future-dependent setup bounds

The OPL bound sums each scenario's remaining demand, which can differ even
before that future demand is observed. Simply putting the high/high bounds in
the core would **not** preserve the original feasible set.

Because production and setup are equal across linked scenarios, their combined
upper bounds are exactly equivalent to using the **minimum remaining demand
over scenarios sharing that decision node**. This makes each coefficient
adapted to the node without changing the model:

| Period | Information node | Remaining-demand bound |
| --- | --- | --- |
| 1 | all scenarios | 80 |
| 2 | high / low | 65 / 60 |
| 3 | hh / hl / lh / ll | 55 / 50 / 55 / 50 |
| 4 | each history | 30 |
| 5 | each history | 20 |

The stochastic file therefore changes both the balance RHS and, where needed,
the coefficient of `Yt` in `CAPt`. Integrality, the lower setup link, initial
inventory, probabilities and every cost match the supplied data.

## Verified solution

The SMPS model and independent OPL translation both solve to an expected total
cost of **574.25**. One optimal policy is below; vectors list periods 1-5.

| Scenario | Production | Closing inventory | Setup |
| --- | --- | --- | --- |
| hh | 60, 0, 0, 30, 0 | 40, 25, 0, 20, 0 | 1, 0, 0, 1, 0 |
| hl | 60, 0, 0, 25, 0 | 40, 25, 5, 20, 0 | 1, 0, 0, 1, 0 |
| lh | 60, 0, 0, 25, 0 | 40, 30, 5, 20, 0 | 1, 0, 0, 1, 0 |
| ll | 60, 0, 0, 0, 20 | 40, 30, 10, 0, 0 | 1, 0, 0, 0, 1 |

The test also fixes the original scenario-indexed formulation to the SMPS
solution and resolves it, checking feasibility against every original balance,
setup bound and nonanticipativity equality.
