# Stochastic Multistage Optimization - SMPS utilities for Python

Parse datasets stored in the SMPS file format. 

Model data uses sparse matrices to support large instances. Scenario data is
materialized as snapshots by the bundled FORTRAN reader's Python adapter.

## Installation

Install [Miniforge](https://conda-forge.org/download/) or another Conda
distribution first. The following creates an isolated environment with Python
3.13 and the conda-forge GNU FORTRAN compiler; it does not replace system
compilers. On macOS, Apple's `gcc` is Clang and does not include `gfortran`.

```bash
conda create --name smps-fortran --override-channels --channel conda-forge python=3.13 pip gfortran
conda activate smps-fortran
python --version
gfortran --version
```

Clone the repository, then install the library and its test dependencies from
[pyproject.toml](pyproject.toml):

```bash
git clone https://github.com/gwr3n/smps
cd smps
python -m pip install -e ".[test]"
```

If the repository and environment already exist, activate `smps-fortran` and run
the installation command from the repository root. Runtime dependencies,
including `gurobipy`, are read from [requirements.txt](requirements.txt).
Gurobi also needs a suitable license; academic users can obtain one through
[Gurobi's academic program](https://www.gurobi.com/academia/academic-program-and-licenses/).

Run the tests from the repository root with the environment active:

```bash
python -m pytest tests -q
```

This compiles the native adapter and tests FORTRAN parsing through the Python API,
including Gurobi solves. A working compiler and Gurobi license are required.
Public-archive tests require the separate [benchmark download](#public-benchmark-suite); without its cache they are explicitly skipped.
For normal use, reactivate the environment with `conda activate smps-fortran`;
use `conda deactivate` when finished.

## Introduction

[SMPS](./docs/SMPS.pdf) is a file format for distributing **Stochastic Multistage Optimization Models**. It is an extension of the [MPS file format](https://en.wikipedia.org/wiki/MPS_(format)), which is used to store optimization models.


The Python API always uses the bundled [FORTRAN reader](docs/SMPSREAD.F90)
through the [native adapter](#fortran-reader). Gurobi constructs and solves the
resulting deterministic equivalent. There is no alternative Python parser or
automatic parser fallback.

#### Datasets archives:

Public SMPS benchmarks are available from the following archives. See
[benchmark coverage](#public-benchmark-suite) for tested configurations and known limitations:
 * [SIPLIB](http://www2.isye.gatech.edu/~sahmed/siplib/)
 * [POST](http://users.iems.northwestern.edu/~jrbirge/html/dholmes/post.html)
 * [Andy Felt's collection](http://www4.uwsp.edu/math/afelt/slptestset/download.html).

## Example usage

* Parse the stochastic lot sizing example included in the repository:
~~~~
from smps.read import StochasticModel
sm = StochasticModel('./examples/stochastic_lot_sizing/lot_sizing')
~~~~

This loads `lot_sizing.cor`, `lot_sizing.tim` and `lot_sizing.sto` from
`examples/stochastic_lot_sizing/`.

* Plot scenario tree:

Install the optional plotting dependencies in the Conda environment:

```bash
conda install --channel conda-forge graphviz pygraphviz matplotlib
```

~~~~
import matplotlib.pyplot as plt

sm.plot_scenario_tree()
plt.show()
~~~~

* Generate deterministic equivalent as a single Gurobi model.

~~~~
det_eq = sm.generate_deterministic_equivalent()
det_eq.optimize()
~~~~

* Attributes in StochasticModel of particular interest


    - StochasticModel.A: 
    
    A dictionary of sparse matrices; each entry of A is a sub-block of the nominal model matrix A. 
    E.g., A[3,2] corresponds to the sub-block of A corresponding to the variables of the second
    period as they enter in the constraints of the third period of the problem.
        
    - b, c, lb, ub, vtype:  
    
    Also dictionaries, one entry in the dictionary per stage, and each entry a vector with the
    nominal problem data.
                        
    - StochasticModel.scenarios['SCENARIO_LABEL'].A:
    
    modified matrix A according to scenario 'SCENARIO_LABEL'. Same way b, c, lb, ub and vtype can be accessed. 
    These are materialized snapshots, not editable lazy modification dictionaries.
                                                
    - StochasticModel.generate_deterministic_equivalent():  
    
    Returns a Gurobi deterministic equivalent for supported finite discrete
    recourse models, including multistage problems.

## FORTRAN reader

The adapter compiles the bundled FORTRAN sources with `gfortran` on first use,
then runs the reader in a separate process. This isolates its global state and
native errors from Python. The resulting sparse node data is converted into a
Gurobi deterministic equivalent, sharing decisions at common scenario-tree
nodes. No MPS export or Gurobi-based parsing is used by the reader.

Follow [Installation](#installation) to create the Conda environment, install
Python and `gfortran`, and run the tests. No reader selection is necessary:

```python
from smps.read import StochasticModel

sm = StochasticModel('./data/invest')
model = sm.generate_deterministic_equivalent()
model.optimize()
```

The legacy Python parser and the `backend` constructor argument have been
removed. Existing calls that supplied a backend must omit that argument.
A missing compiler or a native-reader failure is reported directly; the library
does not fall back to another parser.

`gfortran` is located on `PATH` or beside the running Python executable; `FC`
can specify another GNU-compatible compiler command. Compiled files are cached
for the current Python process in a temporary directory, not in the repository.
Source files are also bundled in wheels, so first-use compilation works outside
a source checkout. Gurobi still requires a suitable license.

The initial adapter supports linear minimization and integer recourse with
explicit discrete scenarios, or finite `INDEP`/`BLOCKS` distributions. It handles
implicit/explicit time assignments, multistage shared decisions, ordinary row
senses and stochastic bounds. All three input files are required and are
read through temporary copies; tabs and the core `FREE` marker are normalized.
Scenario headers and period/variable names remain accessible through the usual
attributes. For implicit distributions, generated scenarios use `NODE<number>`
names. Native scenario arrays are eager snapshots, not editable lazy changes.

This is **not full FORTRAN/SMPS parity**: continuous distributions, quadratic
terms, chance/integrated chance constraints, piecewise quadratic penalties,
global constraints, SOS, `RANGES` and non-`REPLACE` scenario modifiers are not translated.
Native reader warnings and errors are raised with diagnostics. Fixed-field names with embedded spaces are not
supported by the adapter's free-format input path. See the
[feature comparison](SMPS_FEATURE_SUPPORT.md) for the distinction between the
standalone reader and the adapter. The bundled reader retains Gassmann's separate
license notice at the top of [its source](docs/SMPSREAD.F90).

Run the reader regression tests and focused data-integrity/error tests:

```bash
python -m pytest tests -q
```

## Public benchmark suite

The suite selects twelve configurations from SIPLIB, POSTS and Andy Felt's
collection. Download the six pinned archives explicitly, then run all tests
offline:

```bash
conda activate smps-fortran
python -m tests.fetch_benchmarks
python -m pytest tests -q --require-benchmarks
```

Downloads are stored in the ignored `.cache/smps-benchmarks` directory, not
redistributed with this project. [The selection manifest](tests/benchmarks.py)
records the official HTTPS archive URLs, SHA-256 checksums and exact member
names. `SMPS_BENCHMARK_DIR` can select another cache directory. Use
`python -m tests.fetch_benchmarks --list` to inspect the selection without
network access. Tests never download data automatically. Missing archives cause
explicit skips by default; `--require-benchmarks` makes missing data a failure.
Checksum mismatches always fail and are never silently overwritten.

### Successful model coverage

| Collection | Configurations | Coverage | Objective reference |
| --- | --- | --- | --- |
| [SIPLIB SIZES](https://www2.isye.gatech.edu/~sahmed/siplib/sizes/sizes.html) | SIZES5, with the time-marker correction described below | Five scenarios; mixed integer recourse; 450 variables, 186 constraints | Independent extensive-form construction solved with SciPy/HiGHS MILP |
| [POSTS](https://users.iems.northwestern.edu/~jrbirge/html/dholmes/post.html) | PLTEXP A2/6 and A3/6 | Two/three stages, 6/36 scenarios, shared intermediate decisions | Published objectives -9.479354 and -13.969368, to their reported precision |
| [Felt](https://www4.uwsp.edu/math/afelt/slptestset/download.html) | LandS, both INDEP and BLOCKS encodings | Equivalent three-scenario linear models; named RHS vector | Independent extensive form solved with SciPy/HiGHS |
| [Felt](https://www4.uwsp.edu/math/afelt/slptestset/download.html) | CHEM | Correlated blocks; stochastic objective and RHS; paired RHS fields | Independent extensive form solved with SciPy/HiGHS |

The tests compare nominal sparse matrices, costs, RHS, bounds, senses and types
against Gurobi's independent MPS reader; verify scenario probabilities, sparse
block dimensions, extensive-form dimensions and integrality; solve each accepted
model; and check primal, bound and integer feasibility. HiGHS references are
assembled directly from the original core and independent scenario data, not
from adapter output. Each Gurobi solve is single-threaded with a 30-second limit;
a time limit is a failure, not a successful solve. The benchmark suite needs a
license permitting models larger than Gurobi's size-limited license allows.

Reader regression tests are in [test_read.py](tests/test_read.py).
All model tests use the same bundled FORTRAN reader. Archive download
and extraction tests also cover checksum failures, cache reuse, original-byte
preservation and ignoring unselected ZIP paths.

### Explicit limitations, not hidden expected failures

| Selection | Current boundary checked by rejection tests |
| --- | --- |
| Original SIPLIB SIZES time file | Its column/row period markers are transposed. The accepted SIZES5 fixture explicitly swaps these fields in a temporary copy only; core/stochastic data and cached archives remain unchanged. The original file is separately tested for rejection. |
| SIZES3 after the same timing correction | Three probabilities of 0.333333 fail the adapter's strict root-probability check; probabilities are not silently normalized. |
| SIPLIB SSLP 5/25/50 | The stochastic-file problem name differs from the core/time name. |
| POSTS PLTEXP A2/16 and B3/6 thin tree | Current probability/tree checks reject these inputs. This does not establish that the source models are mathematically invalid. |
| POSTS SGPF5Y3 | Its stochastic file starts with NAME rather than STOCH. |
| Felt SGPF3Y3 bonds | Its stochastic file has no STOCH header. |

The `.sce` portfolio files are renamed to `.sto` in temporary fixtures without
changing their contents. Rejection tests assert specific diagnostics and verify
that input files remain unchanged. There are no `xfail` markers: accepted models
must match their references, while rejected models must fail explicitly. These
results are not a claim of full archive or SMPS support. Published column counts
can differ from decision-variable counts derived from the distributed core;
the PLTEXP objective values are the external solution references used here.

## Supported Model Types

See the [SMPS feature support comparison](SMPS_FEATURE_SUPPORT.md) for a
literature-based breakdown of implemented features, limitations and missing constructs.

The reader supports `SCENARIOS DISCRETE`, `INDEP DISCRETE` and `BLOCKS DISCRETE`
within the linear/integer recourse scope described above. Broader standalone
FORTRAN capabilities are not automatically exposed by the adapter.

Also, while standards are set in the SMPS documentation, certain models archives do not always follow them, which may cause parsing problems. Please report them as bugs in this case.