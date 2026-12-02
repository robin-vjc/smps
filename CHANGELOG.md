# Changelog

## Unreleased — changes since `85e2c63`

This entry summarizes the repository changes after commit `85e2c63` (the merge
of pull request #2). It includes changes currently present in the working tree.

### Added

- Added a native FORTRAN adapter (`smps/fortran_adapter.f90`) and Python bridge
  (`smps/fortran.py`). The bridge compiles the bundled SMPS reader on first use
  and runs it in a separate process, then translates sparse model data and
  scenario-tree nodes into Python data and Gurobi models.
- Added support through the public API for linear minimization models with
  integer recourse, discrete `SCENARIOS`, and finite discrete `INDEP` and
  `BLOCKS` descriptions. The adapter handles implicit and explicit timing,
  multistage trees with shared decisions, stochastic costs, RHS values and
  bounds, and named RHS vectors.
- Added explicit diagnostics for unsupported input and native reader errors.
  The adapter rejects constructs it cannot translate, including `RANGES`,
  continuous distributions, quadratic data, chance constraints, SOS, and
  unsupported scenario modifiers, instead of silently omitting them.
- Added `SMPS_FEATURE_SUPPORT.md`, comparing exposed adapter features with
  documented SMPS constructs and distinguishing Python-interface support from
  capabilities that exist only in the standalone FORTRAN reader.
- Added an opt-in public benchmark suite covering twelve selected configurations
  from SIPLIB, POSTS, and Andy Felt's collection. The suite includes
  SHA-256-pinned archive downloads, offline caching, structural checks,
  objective comparisons against published or independently computed
  references, solver feasibility checks, and explicit tests for known
  rejection boundaries.
- Added a five-period, four-scenario stochastic lot-sizing example with SMPS
  input files, a solve script, and an independent OPL-formulation comparison.
  The documented expected objective is 574.25.
- Added regression coverage for multistage and explicit-time input, scenario
  inheritance and metadata, stochastic bounds, binary-variable handling,
  unsupported constructs, reader errors, and preservation of source files.

### Changed

- `StochasticModel` now always reads `.cor`, `.tim`, and `.sto` files through
  the bundled FORTRAN reader. The public constructor takes the basename only;
  deterministic-equivalent generation now uses the adapter's node-oriented
  Gurobi model, preserving shared decisions across scenario histories.
- Scenario data is exposed as materialized snapshots, and model matrices
  remain sparse. The documented interface no longer describes scenario changes
  as lazy, editable modifications.
- Migrated packaging configuration from `setup.py` to `pyproject.toml`.
  Distribution builds include the FORTRAN reader, file wrapper, and adapter
  sources so the reader can compile when used outside a source checkout.
- Removed exact version pins from `requirements.txt`; dependency names remain
  listed there and are loaded dynamically by the project configuration.
- Reworked `README.md` with compiler and Gurobi setup instructions, the
  FORTRAN-reader workflow, supported-model scope, benchmark instructions, and
  documented limitations.
- Updated the bundled FORTRAN reader for safe empty-SOS handling, explicit
  period-count tracking, root-sibling scenarios, and preservation of integer
  semantics for integer and binary bounds.
- Corrected the file-wrapper source name to `docs/FILEWRAPPER.F` and added
  `.DS_Store` to `.gitignore`.
- Updated the MIT license attribution to Roberto Rossi (2026).

### Removed

- Removed the legacy Python SMPS parser and the `backend` constructor option;
  callers must no longer select a parser backend.
- Removed the obsolete `setup.py`, `TODO.md`, and incorrectly named
  `docs/FILEWR~1.F` file. The file wrapper is now distributed as
  `docs/FILEWRAPPER.F`.

### Validation and known boundaries

- The existing SIZES10 reader and deterministic-equivalent tests now exercise
  the FORTRAN-backed API.
- Public benchmark downloads are explicit; tests do not fetch archives
  automatically. Without a local benchmark cache, those tests are skipped
  unless `--require-benchmarks` is supplied.
- The benchmark results and feature comparison document specific supported
  examples and limitations; they do not claim complete SMPS conformance or
  parity with every capability of the standalone FORTRAN reader.
