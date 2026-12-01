import pytest

pytest.importorskip("pymoo")

from pymoo.algorithms.soo.nonconvex.pso import PSO  # noqa: E402

from tespy.components import SimpleHeatExchanger  # noqa: E402
from tespy.components import Sink  # noqa: E402
from tespy.components import Source  # noqa: E402
from tespy.connections import Connection  # noqa: E402
from tespy.models.template import ModelTemplate  # noqa: E402
from tespy.networks import Network  # noqa: E402


class Heater(ModelTemplate):

    def _create_network(self):
        self.nw = Network(iterinfo=False)
        heater = SimpleHeatExchanger("heater")
        a = Connection(Source("in"), "out1", heater, "in1", label="a")
        b = Connection(heater, "out1", Sink("out"), "in1", label="b")
        self.nw.add_conns(a, b)
        a.set_attr(fluid={"water": 1}, m=1, p=1e5, T=300)
        b.set_attr(T=320)
        heater.set_attr(dp=0)
        self.nw.solve("design")

    def _parameter_lookup(self):
        return {
            "T out": ["Connections", "b", "T"],
            "heat": ["Components", "heater", "Q"],
        }

    def solve_model(self, **kwargs):
        self.solve_model_design(**kwargs)


def _optimize(seed):
    log, _ = Heater().optimize(
        algorithm=PSO(pop_size=4), termination=("n_gen", 2),
        variables={"T out": {"min": 310, "max": 350}},
        objective=["heat"], seed=seed,
    )
    return log


def test_seed_makes_the_optimization_reproducible():
    assert _optimize(seed=1).equals(_optimize(seed=1))
