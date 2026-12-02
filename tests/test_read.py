import os
from types import SimpleNamespace

import networkx as nx
import pytest
import numpy as np
from smps.read import StochasticModel

THIS_PATH = os.path.dirname(os.path.realpath(__file__))
TEST_PATH = os.path.join(THIS_PATH, 'test_datasets', '')


@pytest.fixture
def small_sm_instance():
    return StochasticModel(TEST_PATH + 'sizes10')


def test_stochastic_model(small_sm_instance):
    sm = small_sm_instance

    # basic checks of the stochastic model
    assert len(sm.scenarios) == 10
    assert len(sm.periods) == 2
    assert sm.periods[0] == 'STAGE-1'
    assert sm.periods[1] == 'STAGE-2'
    assert max(sm.b[1]) == 200
    assert min(sm.b[1]) == 0
    # checks of scenario
    assert sm.scenarios['SCEN01'].scenario_id == 'SCEN01'
    assert sm.scenarios['SCEN01'].probability == 0.1
    assert sm.scenarios['SCEN01'].branch_period == 'STAGE-2'
    assert sm.scenarios['SCEN01'].parent == 'ROOT'

    # print sm.var_names
    # print sm.constr_names
    # sm.plot_scenario_tree()  # try the plotting function


def test_plot_scenario_tree(monkeypatch):
    plt = pytest.importorskip('matplotlib.pyplot')
    sm = StochasticModel.__new__(StochasticModel)
    sm.scenarios = {
        'first': SimpleNamespace(genealogy=['ROOT', 'A', 'B']),
        'second': SimpleNamespace(genealogy=['ROOT', 'A', 'C']),
    }
    positions = {'ROOT': (0, 2), 'A_1': (0, 1), 'B_2': (-1, 0), 'C_2': (1, 0)}
    calls = []

    def layout(graph, prog):
        assert calls == [('figure', None)]
        assert prog == 'dot'
        assert set(graph.edges) == {('ROOT', 'A_1'), ('A_1', 'B_2'), ('A_1', 'C_2')}
        return positions

    monkeypatch.setattr(plt, 'gcf', lambda: calls.append(('figure', None)))
    monkeypatch.setattr(nx.nx_agraph, 'pygraphviz_layout', layout)
    monkeypatch.setattr(nx, 'draw', lambda graph, pos, **kwargs: calls.append(('draw', pos)))
    monkeypatch.setattr(nx, 'draw_networkx_labels', lambda graph, pos: calls.append(('labels', pos)))

    sm.plot_scenario_tree()

    assert calls == [('figure', None), ('draw', positions), ('labels', positions)]


def test_generate_det_eq(small_sm_instance):
    # Generate and solve the deterministic equivalent
    sm = small_sm_instance
    det_eq = sm.generate_deterministic_equivalent()
    # print('Solving...')
    det_eq.params.MIPGap = 0.01
    det_eq.optimize()
    assert det_eq.status == 2, 'sizes10 model should be solved to optimality without problems'


def test_scenario_changes_match_source(small_sm_instance):
    sm = small_sm_instance
    changes = {}
    current = None
    with open(TEST_PATH + 'sizes10.sto') as source:
        for line in source:
            words = line.split()
            if words and words[0] == 'SC':
                changes[words[1]] = {}
                current = changes[words[1]]
            elif words and words[0] == 'RHS':
                assert current is not None
                current[words[1]] = float(words[2])
    assert set(sm.scenarios) == set(changes)
    for name, scenario in sm.scenarios.items():
        for stage, rows in sm.stage_constrs.items():
            expected = sm.b[stage].copy()
            for index, row in enumerate(rows):
                if row in changes[name]:
                    expected[index] = changes[name][row]
            np.testing.assert_allclose(scenario.b[stage], expected)
            for attribute in ('c', 'lb', 'ub', 'vtype'):
                np.testing.assert_array_equal(getattr(scenario, attribute)[stage], getattr(sm, attribute)[stage])
        for block, expected in sm.A.items():
            np.testing.assert_array_equal(scenario.A[block].toarray(), expected.toarray())


@pytest.mark.parametrize('selector', ['python', 'fortran'])
def test_backend_selection_is_not_exposed(selector):
    with pytest.raises(TypeError, match='backend'):
        StochasticModel('unused', **{'backend': selector})


@pytest.mark.parametrize('encoding', ['SCENARIOS', 'BLOCKS', 'INDEP'])
def test_fortran_multistage_explicit_time_and_bounds(tmp_path, encoding):
    basename = tmp_path / 'three-stage'
    basename.with_suffix('.cor').write_text('''NAME          ADAPTER
ROWS
 N  COST
 G  R1
 G  R2
 G  R3
COLUMNS
    x         COST      1         R1        1
    x         R2        1
    y         COST      2         R2        1
    y         R3        1
    z         COST      3         R3        1
RHS
    RHS       R1        1         R2        4
    RHS       R3        7
BOUNDS
 UP BND       x         10
 UP BND       y         10
 UP BND       z         10
ENDATA
''')
    basename.with_suffix('.tim').write_text('''TIME          ADAPTER
PERIODS       EXPLICIT
    P1
    P2
    P3
ROWS
    COST      P1
    R1        P1
    R2        P2
    R3        P3
COLUMNS
    x         P1
    y         P2
    z         P3
ENDATA
''')
    basename.with_suffix('.sto').write_text('''STOCH         ADAPTER
SCENARIOS     DISCRETE
 SC A         'ROOT'    0.5       P1
    RHS       R3        7
 SC B         A         0.5       P3
    RHS       R3        9
 UP BND       z         1
ENDATA
''')
    if encoding == 'BLOCKS':
        basename.with_suffix('.sto').write_text('''STOCH         ADAPTER
BLOCKS        DISCRETE
 BL DEMAND    P3        0.5
    RHS       R3        7
 UP BND       z         10
 BL DEMAND    P3        0.5
    RHS       R3        9
 UP BND       z         1
ENDATA
''')
    elif encoding == 'INDEP':
        core = basename.with_suffix('.cor')
        core.write_text(core.read_text().replace('z         10', 'z         1'))
        basename.with_suffix('.sto').write_text('''STOCH         ADAPTER
INDEP         DISCRETE
    RHS       R3        7         P3        0.5
    RHS       R3        9         P3        0.5
ENDATA
''')
    sm = StochasticModel(str(basename))
    if encoding == 'SCENARIOS':
        assert sm.scenarios['B'].ub[3][0] == 1
    model = sm.generate_deterministic_equivalent()
    model.optimize()
    assert model.Status == 2
    assert model.NumVars == 4
    assert model.ObjVal == pytest.approx(18.5)


def test_fortran_reader_error_preserves_inputs(tmp_path):
    import shutil

    for suffix in ('.cor', '.tim', '.sto'):
        shutil.copyfile(TEST_PATH + 'sizes10' + suffix, tmp_path / ('model' + suffix))
    invalid = tmp_path / 'model.sto'
    invalid.write_text('STOCH WRONG_NAME\nENDATA\n')
    original = {path.name: path.read_bytes() for path in tmp_path.iterdir()}
    with pytest.raises(ValueError, match='FORTRAN SMPS reader failed'):
        StochasticModel(str(tmp_path / 'model'))
    assert {path.name: path.read_bytes() for path in tmp_path.iterdir()} == original


def test_fortran_binary_bound_without_integer_markers(tmp_path):
    (tmp_path / 'model.cor').write_text('''NAME          BINARY
ROWS
 N  COST
 L  LIMIT
COLUMNS
    x         COST      -1        LIMIT     1
RHS
    RHS       LIMIT     0.5
BOUNDS
 BV BND       x
ENDATA
''')
    (tmp_path / 'model.tim').write_text('''TIME          BINARY
PERIODS       IMPLICIT
    x         LIMIT     P1
ENDATA
''')
    (tmp_path / 'model.sto').write_text('''STOCH         BINARY
SCENARIOS     DISCRETE
 SC A         'ROOT'    1         P1
ENDATA
''')
    sm = StochasticModel(str(tmp_path / 'model'))
    model = sm.generate_deterministic_equivalent()
    model.optimize()
    assert model.Status == 2
    assert model.IsMIP
    assert model.ObjVal == 0


def test_fortran_rejects_unsupported_scenario_modifiers(tmp_path):
    import shutil

    for suffix in ('.cor', '.tim', '.sto'):
        shutil.copyfile(TEST_PATH + 'sizes10' + suffix, tmp_path / ('model' + suffix))
    stochastic = tmp_path / 'model.sto'
    stochastic.write_text(stochastic.read_text().replace('DISCRETE', 'DISCRETE ADD', 1))
    with pytest.raises(NotImplementedError, match='only REPLACE'):
        StochasticModel(str(tmp_path / 'model'))


def test_fortran_rejects_unvalidated_ranges(tmp_path):
    (tmp_path / 'model.cor').write_text('''NAME          RANGED
ROWS
 N  COST
 E  LIMIT
COLUMNS
    x         COST      1         LIMIT     1
RHS
    RHS       LIMIT     5
RANGES
    RNG       LIMIT     1
ENDATA
''')
    (tmp_path / 'model.tim').write_text('''TIME          RANGED
PERIODS       IMPLICIT
    x         LIMIT     P1
ENDATA
''')
    (tmp_path / 'model.sto').write_text('STOCH         RANGED\nENDATA\n')
    with pytest.raises(NotImplementedError, match='RANGES'):
        StochasticModel(str(tmp_path / 'model'))