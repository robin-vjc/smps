"""Isolated FORTRAN reader adapter for linear/integer SMPS recourse models."""

from __future__ import annotations

import atexit
from dataclasses import dataclass, field
from functools import lru_cache
import math
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace

import gurobipy as gb
import numpy as np
from scipy.sparse import dok_matrix


@lru_cache(maxsize=1)
def _executable():
    sources = Path(__file__).parent / 'native'
    if not sources.is_dir():
        sources = Path(__file__).resolve().parents[1] / 'docs'
    compiler = shlex.split(os.environ['FC']) if 'FC' in os.environ else []
    if not compiler:
        candidate = shutil.which('gfortran') or Path(sys.executable).parent / 'gfortran'
        if not Path(candidate).is_file():
            raise RuntimeError('The SMPS reader requires gfortran on PATH or a compiler specified by FC.')
        compiler = [str(candidate)]
    build = tempfile.TemporaryDirectory(prefix='smps-fortran-build-')
    atexit.register(build.cleanup)
    executable = Path(build.name) / 'smps-adapter'
    command = compiler + [
        '-std=legacy', '-ffree-line-length-none', '-fcheck=bounds', '-fbacktrace',
        str(sources / 'SMPSREAD.F90'), str(sources / 'FILEWRAPPER.F'),
        str(Path(__file__).with_name('fortran_adapter.f90')), '-o', str(executable),
    ]
    environment = os.environ.copy()
    compiler_path = shutil.which(compiler[0]) or compiler[0]
    environment['PATH'] = str(Path(compiler_path).absolute().parent) + os.pathsep + environment.get('PATH', '')
    result = subprocess.run(command, cwd=build.name, env=environment, capture_output=True, text=True, check=False)
    if result.returncode:
        raise RuntimeError('Unable to compile the FORTRAN adapter:\n' + result.stdout + result.stderr)
    return executable


@dataclass
class Node:
    number: int
    parent: int
    stage: int
    probability: float
    rows: list[tuple[str, float, float, float, int]]
    variables: list[tuple[str, float, float, float, int]]
    blocks: dict[int, list[tuple[int, int, float]]] = field(default_factory=dict)


@dataclass
class ModelData:
    name: str
    objective: str
    periods: list[str]
    nodes: dict[int, Node]


def _read_model(lines):
    name, objective = next(lines), next(lines)
    nperiods, nnodes = map(int, next(lines).split())
    periods = [next(lines) for _ in range(nperiods)]
    nodes = {}
    for _ in range(nnodes):
        number, parent, stage, nrows, nvars = map(int, next(lines).split())
        probability = float(next(lines))
        values = []
        for _ in range(nrows + nvars):
            label = next(lines).rstrip()
            value, lower, upper = map(float, next(lines).split())
            kind = int(next(lines))
            values.append((label, value, lower, upper, kind))
        node = Node(number, parent, stage, probability, values[:nrows], values[nrows:])
        nodes[number] = node
        for _ in range(int(next(lines))):
            ancestor, count = map(int, next(lines).split())
            entries = []
            for _ in range(count):
                row, column, value = next(lines).split()
                entries.append((int(row) - 1, int(column) - 1, float(value)))
            node.blocks[ancestor] = entries
    return ModelData(name, objective, periods, nodes)


def _prepare_inputs(basename, directory):
    """Normalize transport whitespace, not stochastic data or model coefficients."""
    for suffix in ('.cor', '.tim', '.sto'):
        source = Path(str(basename) + suffix)
        text = source.read_text(encoding='latin-1').expandtabs()
        if suffix == '.cor':
            records = text.splitlines()
            if any(line.startswith('RANGES') and line.split()[0] == 'RANGES' for line in records):
                raise NotImplementedError('The FORTRAN adapter does not yet support RANGES records.')
            for index, line in enumerate(records):
                fields = line.split()
                if fields and fields[0] == 'NAME':
                    if fields[-1] == 'FREE':
                        records[index] = line[:line.rfind('FREE')].rstrip()
                    break
            text = '\n'.join(records) + '\n'
        elif suffix == '.sto':
            for line in text.splitlines():
                fields = line.split()
                if fields and fields[0] == 'SCENARIOS':
                    for marker in ('*', '!'):
                        if marker in fields:
                            fields = fields[:fields.index(marker)]
                    if len(fields) > 1 and fields[1] != 'DISCRETE':
                        raise NotImplementedError('The FORTRAN adapter requires discrete scenarios.')
                    if len(fields) > 2 and fields[2] != 'REPLACE':
                        raise NotImplementedError('The FORTRAN adapter supports only REPLACE for SCENARIOS.')
        (directory / ('model' + suffix)).write_text(text, encoding='latin-1')


def read(basename):
    for suffix in ('.cor', '.tim', '.sto'):
        if not Path(str(basename) + suffix).is_file():
            raise FileNotFoundError(str(basename) + suffix)
    executable = _executable()
    with tempfile.TemporaryDirectory(prefix='smps-fortran-input-') as temporary:
        directory = Path(temporary)
        _prepare_inputs(basename, directory)
        result = subprocess.run(
            [str(executable), 'model', 'model.data', 'reader.log'],
            cwd=directory, capture_output=True, text=True, check=False,
        )
        log = (directory / 'reader.log').read_text(encoding='latin-1')
        if result.returncode or 'WARNING' in log or 'FATAL' in log:
            raise ValueError('FORTRAN SMPS reader failed:\n' + log + result.stdout + result.stderr)
        lines = iter((directory / 'model.data').read_text(encoding='latin-1').splitlines())
        if next(lines) != 'SMPS-ADAPTER-1':
            raise ValueError('Unrecognized FORTRAN adapter output.')
        nominal = _read_model(lines)
        tree = _read_model(lines)
        scenarios = {}
        for _ in range(int(next(lines))):
            name = next(lines).rstrip()
            scenarios[name] = int(next(lines))
        if next(lines) != 'END':
            raise ValueError('Incomplete FORTRAN adapter output.')
        return FortranModel(nominal, tree, scenarios, basename)


def _bound(value):
    return math.copysign(math.inf, value) if abs(value) >= 1e30 else value


def _path(data, leaf):
    result = []
    while leaf:
        result.append(leaf)
        leaf = data.nodes[leaf].parent
    return result[::-1]


def _weights(data):
    weights = {}
    totals = {}
    for number, node in data.nodes.items():
        if not math.isfinite(node.probability) or not 0 <= node.probability <= 1:
            raise ValueError('Invalid FORTRAN event-tree probability at node {}.'.format(number))
        if node.parent:
            totals[node.parent] = totals.get(node.parent, 0.0) + node.probability
        elif not math.isclose(node.probability, 1.0, abs_tol=1e-8):
            raise ValueError('The FORTRAN event-tree root must have probability one.')
        weights[number] = node.probability * (weights[node.parent] if node.parent else 1.0)
    for number, total in totals.items():
        if not math.isclose(total, 1.0, abs_tol=1e-8):
            raise ValueError('FORTRAN event-tree probabilities do not sum to one at node {}.'.format(number))
    return weights


def _gurobi_model(data, node_names=True):
    model = gb.Model(data.name)
    weights = _weights(data)
    variables = {}
    for number, node in data.nodes.items():
        for index, (name, cost, lower, upper, kind) in enumerate(node.variables):
            if kind not in (0, 1):
                raise NotImplementedError('The FORTRAN adapter does not translate SOS variables.')
            variables[number, index] = model.addVar(
                lb=_bound(lower), ub=_bound(upper), obj=weights[number] * cost,
                vtype=gb.GRB.BINARY if kind and lower == 0 and upper == 1 else
                gb.GRB.INTEGER if kind else gb.GRB.CONTINUOUS,
                name='{}@{}'.format(name, number) if node_names else name,
            )
    model.update()
    for number, node in data.nodes.items():
        expressions = [gb.LinExpr() for _ in node.rows]
        for ancestor, entries in node.blocks.items():
            for row, column, value in entries:
                expressions[row].addTerms(value, variables[ancestor, column])
        model.ObjCon -= weights[number] * node.rows[0][1]
        for index, (name, rhs, lower, upper, _) in enumerate(node.rows[1:], 1):
            lo, hi = _bound(rhs - upper), _bound(rhs - lower)
            label = '{}@{}'.format(name, number) if node_names else name
            if lo == hi:
                model.addConstr(expressions[index] == lo, name=label)
            else:
                if lo > -gb.GRB.INFINITY:
                    model.addConstr(expressions[index] >= lo, name=label)
                if hi < gb.GRB.INFINITY:
                    model.addConstr(expressions[index] <= hi, name=label)
    model.update()
    return model


def _stage_data(data, path):
    nodes = {data.nodes[number].stage: data.nodes[number] for number in path}
    result = {name: {} for name in ('A', 'b', 'b_sense', 'c', 'lb', 'ub', 'vtype')}
    for stage, node in nodes.items():
        result['b'][stage] = np.array([row[1] for row in node.rows[1:]])
        result['b_sense'][stage] = np.array([
            '=' if row[4] == 0 else '<' if row[4] == 1 else '>' if row[4] == -1 else 'N'
            for row in node.rows[1:]
        ], dtype=str).reshape(-1, 1)
        for name, index in (('c', 1), ('lb', 2), ('ub', 3)):
            result[name][stage] = np.array([
                var[index] if name == 'c' else _bound(var[index]) for var in node.variables
            ])
        result['vtype'][stage] = np.array([
            'B' if var[4] and var[2] == 0 and var[3] == 1 else 'I' if var[4] else 'C'
            for var in node.variables
        ])
        for other_stage, other in nodes.items():
            matrix = dok_matrix((len(node.rows) - 1, len(other.variables)), dtype=np.float64)
            for row, col, value in node.blocks.get(other.number, []):
                if row:
                    matrix[row - 1, col] = value
            result['A'][stage, other_stage] = matrix
    return result


class FortranModel:
    def __init__(self, nominal, tree, leaves, basename):
        self.nominal = nominal
        self.tree = tree
        parents = {node.parent for node in tree.nodes.values()}
        self.leaves = leaves or {
            'NODE{}'.format(number): number for number in tree.nodes if number not in parents
        }
        self.basename = basename

    def populate(self, target):
        target.model_name = self.tree.name
        target.objective_name = self.nominal.objective
        target.periods = self.tree.periods
        nominal_path = list(self.nominal.nodes)
        target.__dict__.update(_stage_data(self.nominal, nominal_path))
        target.stage_vars = {node.stage: [var[0] for var in node.variables] for node in self.nominal.nodes.values()}
        target.stage_constrs = {node.stage: [row[0] for row in node.rows[1:]] for node in self.nominal.nodes.values()}
        target.var_names = [name for names in target.stage_vars.values() for name in names]
        target.constr_names = [name for names in target.stage_constrs.values() for name in names]
        target.nominal_model = _gurobi_model(self.nominal, node_names=False)
        weights = _weights(self.tree)
        headers = {}
        with open(str(self.basename) + '.sto', encoding='latin-1') as source:
            for line in source:
                words = line.split()
                if words and words[0] == 'SC':
                    headers[words[1]] = (words[2].strip("'"), words[4])
        for name, leaf in self.leaves.items():
            path = _path(self.tree, leaf)
            parent, branch = headers.get(name, ('ROOT', self.tree.periods[min(1, len(self.tree.periods) - 1)]))
            scenario = SimpleNamespace(
                scenario_id=name, parent=parent, probability=weights[leaf], branch_period=branch,
                genealogy=['ROOT'] + [str(number) for number in path[1:]],
                **_stage_data(self.tree, path),
            )
            target.scenarios[name] = scenario

    def generate_deterministic_equivalent(self):
        return _gurobi_model(self.tree)
