import copy
from collections import OrderedDict

import networkx as nx

from smps.fortran import read as _read


MODEL_TYPE_SCENARIOS_DISCRETE = 1


class StochasticModel:
    """Read basename.cor/.tim/.sto with the bundled FORTRAN reader.

    A GNU-compatible FORTRAN compiler and Gurobi are required. Nominal and
    scenario data are sparse snapshots; the deterministic equivalent is
    generated as a Gurobi model with shared scenario-tree decisions.
    """

    def __init__(self, model_filename):
        self.model_filename = model_filename
        self.scenarios = OrderedDict()
        self.model_type = MODEL_TYPE_SCENARIOS_DISCRETE
        self.mode_of_modification = 'REPLACE'
        self._fortran_model = _read(model_filename)
        self._fortran_model.populate(self)

    def generate_deterministic_equivalent(self):
        return self._fortran_model.generate_deterministic_equivalent()

    def plot_scenario_tree(self):
        import matplotlib.pyplot as plt

        G = nx.DiGraph()
        G.add_node('ROOT')

        # build tree
        for scn in self.scenarios:
            genealogy = self.scenarios[scn].genealogy
            for i, node in enumerate(genealogy):
                if node != 'ROOT':
                    node_name = '{}_{}'.format(str(node), str(i))
                    if node_name not in G.nodes():
                        G.add_node(node_name)
                        if genealogy[i-1] == 'ROOT':
                            parent = 'ROOT'
                        else:
                            parent = '{}_{}'.format(genealogy[i-1],i-1)
                        G.add_edge(parent,node_name)

        #nx.draw_graphviz(G, with_labels=True, arrows=True, prog='dot', node_color='black')
        # node_position = nx.graphviz_layout(G, prog='dot')
        # Initialize the GUI before Graphviz to avoid macOS font initialization crashes.
        plt.gcf()
        node_position = nx.nx_agraph.pygraphviz_layout(G, prog='dot')
        label_position = copy.deepcopy(node_position)
        for p in label_position:
            # Now sure why networkx stores position as a tuple...
            label_position[p] = list(label_position[p])
            # label_position[p][1] += 15
            label_position[p] = tuple(label_position[p])
        # nx.draw_graphviz(G, position, with_labels=False, arrows=True, prog='dot', node_color='black')
        nx.draw(G, node_position, with_labels=False, arrows=True, node_color='red')
        nx.draw_networkx_labels(G, pos=label_position)
        # nx.write_dot(G,'tree_plot.dot')

    def scenario_tree_reduction(self):
        # TODO to be implemented
        pass

    def __getstate__(self):
        state = dict(self.__dict__)
        del state['nominal_model']
        return state
