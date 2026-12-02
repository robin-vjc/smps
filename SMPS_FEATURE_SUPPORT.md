# SMPS feature support

## Scope and interpretation

The public [StochasticModel interface](smps/read.py) always uses the bundled
[FORTRAN reader](docs/SMPSREAD.F90) through the [Python adapter](smps/fortran.py)
and its [native driver](smps/fortran_adapter.f90). The original Python parser,
its lazy Scenario implementation and the backend-selection argument have been
removed. Use `StochasticModel(basename)` without a backend argument.

The tables distinguish features available through this interface from the
broader standalone FORTRAN implementation. Reading and storing a construct does
not establish that it can be translated into a Gurobi model or solved.

- **Implemented:** a corresponding path exists within the stated scope.
- **Partial:** only part of the feature or its validation is covered.
- **Not exposed:** the Python interface rejects or does not provide the feature.
- **Unverified:** standalone code exists, but adapter-level parity is not established.

These are not exhaustive SMPS conformance certifications. Runtime evidence is
summarized [below](#validation-evidence).

## Literature basis

- **[G05]** H. I. Gassmann, *The SMPS Format for Stochastic Linear Programs*
  (2005).
  References below use its named sections.
- **[GK07]** H. I. Gassmann and B. Kristjansson, *The SMPS Format Explained*
  (2007).

The publications describe more than the common scenario format and note that
their examples are selective. The comparison is against these publications,
not every historical or vendor-specific variation of SMPS/MPS.

## Core file and temporal structure

| Feature | Literature | Public interface | Evidence and limitations |
| --- | --- | --- | --- |
| Three input files with a shared basename | G05, introduction; GK07, Section 2 | Implemented | [Adapter input](smps/fortran.py) requires `.cor`, `.tim`, `.sto`. Other suffixes are not selected automatically. |
| Linear MPS core: coefficients, RHS, linear objective and row senses | G05, The core file; GK07, Section 2 | Implemented | Native `INCORE`/`INRHS` parse the core; the [adapter](smps/fortran.py) exports sparse blocks and builds Gurobi constraints. Gurobi does not parse the core in this path. |
| Deterministic variable bounds and continuous/integer/binary types | G05, The core file; GK07, Section 2 | Implemented | Bounds/types are exported from native storage and passed to Gurobi. Binary bounds without integer markers have a focused regression test. |
| Objective sense | GK07, Section 2 | Partial | Translation supports linear minimization. General maximization input is outside the adapter's supported scope. |
| MPS ranges | G05, The core file | Not exposed | The adapter rejects `RANGES`. A focused equality-range experiment exposed a sign discrepancy in the bundled reader; all range paths have not been repaired. |
| Quadratic objectives and cross-stage quadratic blocks | G05, The core file; GK07, Section 2 | Not exposed | Native `INQUAD` stores Q-data, but the [driver](smps/fortran_adapter.f90) rejects it rather than dropping it from a linear Gurobi model. |
| Network core and mixed LP/network sections | G05, The core file; GK07, Sections 7-8 | Unverified | Native `INCORE`/`GETNET` contain network paths. Full network-to-Python/Gurobi parity is not established by the tests. |
| Implicit time assignment | G05, The time file; GK07, Sections 2-3 | Implemented | Native `INTIME` uses period boundary markers in a time-ordered core. |
| Explicit time assignment (`PERIODS EXPLICIT`, `ROWS`, `COLUMNS`) | G05, The time file | Implemented | Native `INTIME`, `INROWS2`, `INCOLS2` handle explicit assignments; tested with a three-stage model. |
| Multistage model data | G05, The time file; GK07, Section 3 | Implemented | Sparse blocks and scenario paths are represented across periods, not just stages 1 and 2. |
| Special `'NETWRK'` and `'PENLTY'` markers | GK07, Sections 7-9 | Unverified | No explicit recognition of these literal markers was found in the older reader. Its network and penalty mechanisms do not establish acceptance of the later examples unchanged. |
| Optional/missing core or time files | G05, NODES section; GK07, Section 4 | Not exposed | Although standalone native paths support some missing-file combinations, the Python interface requires all three input files. |

## Stochastic descriptions and coefficient changes

| Feature | Literature | Public interface | Evidence and limitations |
| --- | --- | --- | --- |
| Explicit discrete scenarios and SC records | G05, SCENARIOS section; GK07, Section 3 | Implemented | Native `INSCEN` handles parents, branch periods and path probabilities. Both bare `SCENARIOS` and explicit `DISCRETE` dispatch paths exist. |
| Parent/core inheritance of unspecified values | G05, SCENARIOS section; GK07, Section 3 | Implemented | Native scenario construction shares/copies parent data; Python exposes materialized scenario snapshots. |
| Branch-period genealogy and shared histories | GK07, Section 3 | Implemented | The exported node tree retains shared decisions. The Gurobi equivalent creates variables per node, not independent copies of each full scenario. |
| Stochastic linear matrix coefficients | G05, SCENARIOS section; GK07, Section 3 | Implemented | Native `IDENTIFY`/`INSCEN` have coefficient-update paths; exported node blocks feed the Gurobi constraints. Broader stochastic-matrix conformance is not certified. |
| Stochastic linear objective coefficients | G05, The core file; GK07, Sections 2, 8 | Implemented | Native costs are exported and weighted by node reach probability; the public CHEM benchmark exercises stochastic costs. |
| Stochastic RHS and named RHS vectors | G05, SCENARIOS and INDEP sections; GK07, Sections 3, 5, 9 | Implemented | RHS tags are resolved by the native reader rather than hard-coded to `RHS`. Benchmarks include `RHS1` and `RIGHT`. |
| Stochastic lower/upper bounds | G05, SCENARIOS section; GK07, Section 2 | Implemented | Native bounds are exported per node; focused multistage tests exercise scenario and block bound changes. |
| Coefficient modification modes | G05, INDEP section | Partial | Scenario records support replacement only; other scenario modifiers raise an error. Native `INCONT` also recognizes `ADD`/`MULTIPLY` for implicit descriptions, but full modifier parity is not certified. |
| Independent discrete random variables (`INDEP DISCRETE`) | G05, INDEP section; GK07, Section 5 | Implemented | Native `INCONT`/`MAKEDE` expand finite distributions. Covered by focused multistage and public LandS tests. |
| Discrete correlated blocks (`BLOCKS DISCRETE`) | G05, BLOCKS section; GK07, Section 6 | Implemented | Native blocks are expanded into a finite tree. Public PLTEXP and CHEM tests cover correlated blocks and multistage expansion. |
| Parametric continuous distributions | G05, INDEP section, Table 2.1; GK07, Section 5 | Not exposed | The driver does not discretize continuous distributions; exact finite expansion accepts discrete/constant variables only. |
| Multivariate normal distributions and covariance/correlation data | G05, BLOCKS and DISTRIB sections; GK07, Section 10 | Not exposed | Native parsing/sampling code exists, but continuous distribution translation is outside the Python interface. |
| Auxiliary distributions (`DISTRIB`), factor aliases and affine transformations | G05, BLOCKS and DISTRIB sections; GK07, Section 10 | Unverified | Native `INCONT` supports aliases and `LINTRAN`/`LINTR`. Full translation of these combinations has not been validated. |
| User-defined distribution routines | G05, INDEP and BLOCKS sections | Not exposed | Native `CALLDIST` contains an extensible dispatch table and example routine; the Python API does not expose callback registration or arbitrary custom distributions. |
| Node-wise NODES/MK/CP input, stochastic dimensions and trap states | G05, NODES section; GK07, Section 4 | Unverified | Native routines exist, but full node-wise, optional-file and varying-dimension parity is not established by the current adapter tests. |
| Mixed implicit encodings | G05, The stoch file | Unverified | Native dispatch permits combinations of `INDEP`, `BLOCKS`, `DISTRIB`; individual finite INDEP/BLOCKS forms are tested, not every mixed combination. |

## Modelling extensions and deterministic equivalents

| Feature | Literature | Public interface | Evidence and limitations |
| --- | --- | --- | --- |
| Automatic simple linear recourse (`SIMPLE`) | G05, SIMPLE section; GK07, Section 9 | Unverified | Native `INSIMP`/`GENCOL` generate recourse columns; full penalty-format parity is not established. Manually supplied ordinary recourse columns use the supported linear path. |
| Quadratic penalties (`ROBUST`) | G05, The stoch file; GK07, Section 9 | Not exposed | Native penalty routines exist, but generated Q-data is rejected by the driver. |
| Piecewise linear-quadratic penalties (`PLINQUAD`) | G05, The stoch file; GK07, Section 9 | Not exposed | The driver rejects these data rather than discarding their nonlinear meaning. |
| Individual/joint chance constraints (`CHANCE`) | G05, CHANCE section; GK07, Section 10 | Not exposed | Native parsing/storage exists; the driver rejects chance metadata. Ordinary generated constraints hold in every enumerated node. |
| Probabilistic objectives | GK07, Sections 2, 10 | Not exposed | The adapter builds an expected linear-cost objective, not a probabilistic objective. |
| Integrated chance constraints (`ICC`) | G05, ICC section; GK07, Section 10 | Not exposed | Native ICC storage exists but is rejected by the driver; no general reformulation is provided. |
| Global/linking constraints across scenario nodes | G05, Linking constraints; GK07, Section 2 | Not exposed | Global-constraint mode is disabled in the driver. Standalone NODES input also explicitly rejects global constraints. |
| Special ordered sets | G05, The core file | Not exposed | Native SOS paths exist, but the driver and Gurobi translator reject SOS rather than treating them as ordinary continuous variables. |
| Two-stage linear/integer deterministic equivalent | G05, The stoch file; GK07, Sections 2-3 | Implemented | Shared first-stage variables and scenario-weighted recourse are constructed by the [Gurobi translator](smps/fortran.py). |
| Multistage deterministic equivalent and nonanticipativity | GK07, Section 3 | Implemented | Native finite-tree expansion and node-oriented Gurobi construction retain shared intermediate decisions. Validated with a reference three-stage model and PLTEXP A3/6. |
| Sampled event-tree generation | Associated utility for implicit distributions | Not exposed | Native `SAMPLE` routines are present, but the Python API does not offer sampling/discretization controls. |

## Input conformance, storage and failure handling

| Requirement | Status | Evidence and limitations |
| --- | --- | --- |
| Standard record layouts, two numeric fields and comments | Partial | Native lexical routines are used. The driver selects free-format input; fixed-field names with embedded spaces are not supported. CHEM exercises paired RHS fields. |
| Problem-name consistency | Implemented | Native core/time/stochastic name checks are enforced. A missing TIME name is allowed to inherit the core name; a conflicting name is rejected. |
| Probability validation | Partial | The adapter checks finite probabilities in [0, 1], root mass and conditional sums. Rounded public probabilities can fail the strict checks; no automatic normalization occurs. This is not certification of every event-tree invariant. |
| Unsupported sections and native failures | Partial | Nonzero native exits and logged warnings/fatal errors become Python exceptions with diagnostics. There is no alternative parser fallback; error recovery is not a complete SMPS validator. |
| Source file preservation | Implemented | Native input uses temporary copies; source files are not renamed or overwritten. Tabs and the core FREE marker are normalized only in those copies. |
| Sparse/lazy data | Partial | Matrices remain sparse, but nominal/scenario arrays are eager snapshots, not editable lazy modification dictionaries. |

## Standalone FORTRAN capabilities

There is one substantial reader, [SMPSREAD.F90](docs/SMPSREAD.F90), and a small
file-opening wrapper, [FILEWRAPPER.F](docs/FILEWRAPPER.F). The latter is not an
independent SMPS parser. The reader's original header credits H. I. Gassmann and
records a December 2002 version, predating the two publications. Its separate
copyright/license notice is retained in distributed source files.

| Native component | Capabilities beyond or underneath the Python interface | Important restriction |
| --- | --- | --- |
| `INTIME`, `INCORE`, `INRHS` | Explicit/implicit timing, ordinary MPS, bounds and range records | Equality-range sign behavior has a known discrepancy; the adapter rejects RANGES. |
| `INQUAD` | Sparse quadratic objectives, including cross-period blocks | Q parsing does not establish an exposed Python quadratic model. |
| `GETNET` and core section switching | Network and mixed LP/network cores, undirected/uncapacitated arcs, supply/demand | Node-wise construction cannot process ARCS cards. |
| `INTREE`, `MKNODE`, `CPNODE` | Node creation/copying, varying node dimensions and nonuniform tree depth | NODES and global constraints are incompatible; optional-file paths are not exposed by Python. |
| `INCONT`, `CALLDIST` and distribution routines | Discrete, uniform, normal, gamma, beta, lognormal and multivariate normal data/operations | Some conditional multivariate operations are unfinished; custom distributions need FORTRAN code and dispatch edits. |
| `DISTRIB`/alias/linear-transform handling | Auxiliary factors, vector/component aliases and affine transformations | Distribution combinations have restrictions; multivariate DISTRIB does not universally support every distribution type. |
| `INSIMP`, `INRBST`, `INPLQP`, `GENCOL` | Linear, quadratic and piecewise quadratic penalty generation | Reader support is not a penalty-format solver certification. |
| `INCHAN`, `INICC` | Chance and integrated-chance metadata storage | Not a general chance-constrained solver or automatic reformulation. |
| `MAKEDE`, `SNGLBRCH` | Finite multistage recourse-tree expansion | Discrete/constant variables only; unsupported chance constraints are diagnosed. |
| `SAMPLE`, `SAMPLE1` | Sampled-tree construction | Some paths, including one-period sampling, are unfinished. |

The [driver](smps/fortran_adapter.f90) initializes native configuration/storage
and runs in a separate process to isolate global allocatables and native errors.
[Packaging](pyproject.toml) includes source for installed use. Compatibility
fixes align the wrapper's six arguments and module import, guard empty SOS
tables, retain explicit-period counts, accept root-sibling scenarios and preserve
integer semantics of BV/UI bounds. No MPS exporter is provided by the reader;
the Python API instead returns a Gurobi model.

## Validation evidence

The [reader regression tests](tests/test_read.py) exercise the default constructor,
scenario metadata and RHS changes, inheritance of unchanged data, Gurobi solves,
three-stage shared decisions, explicit time assignments, INDEP/BLOCKS expansion,
stochastic bounds, binary types, source preservation and explicit errors. The
removed backend keyword is tested for rejection, not retained as an alias.

The [public benchmark suite](README.md#public-benchmark-suite) selects twelve
configurations from SIPLIB, POSTS and Felt. Six accepted configurations are
checked against published objectives or independent HiGHS extensive forms, with
matrix/type/bound comparisons against Gurobi's independent core reader. Separate
tests pin current rejection boundaries. Original archives are checksum-pinned
and cached outside version control. The explicit temporary SIZES time-marker
repair is a test-fixture transformation, not a production-reader feature.

The [coverage documentation](README.md#public-benchmark-suite) identifies every
selected case and limitation. These tests do not establish full archive support,
complete node/network/penalty parity, or general SMPS conformance.
