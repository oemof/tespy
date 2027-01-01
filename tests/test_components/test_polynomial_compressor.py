# -*- coding: utf-8

"""Module for testing components of type turbomachinery.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location
tests/test_components/test_turbomachinery.py

SPDX-License-Identifier: MIT
"""
import numpy as np
import pandas as pd
import pytest

from tespy.components import PolynomialCompressor
from tespy.components import PowerSource
from tespy.components import Sink
from tespy.components import Source
from tespy.components.displacementmachinery.polynomial_compressor import calc_EN12900
from tespy.components.displacementmachinery.polynomial_compressor import fit_EN12900
from tespy.components.displacementmachinery.polynomial_compressor import fit_EN12900_points
from tespy.components.displacementmachinery.polynomial_compressor import generate_eta_polys_from_data
from tespy.components.displacementmachinery.polynomial_compressor import generate_eta_polys_from_points
from tespy.components.displacementmachinery.polynomial_compressor import generate_eta_polys_from_power_and_cooling_polys
from tespy.components.displacementmachinery.polynomial_compressor import swept_volume_from_displacement
from tespy.tools.characteristics import EN12900Polynomial


def _reference_kwargs(reference_state):
    """Keyword arguments of the generating functions from a reference state."""
    if "swept_volume" in reference_state:
        swept_volume = reference_state["swept_volume"]
    else:
        swept_volume = swept_volume_from_displacement(
            reference_state["displacement"],
            reference_state["frequency_displacement"]
        )
    return {
        "T_sh": reference_state["T_sh"], "T_sc": reference_state["T_sc"],
        "frequency": reference_state["frequency_poly"],
        "swept_volume": swept_volume,
    }
from tespy.connections import Connection
from tespy.connections import PowerConnection
from tespy.networks import Network


@pytest.fixture
def power_data():
    power = pd.DataFrame(
        columns=[10,7.5,5,0,-5,-10], index=[30, 40, 50], dtype=float
    )

    power.loc[30] = [62.0,61.8,61.8,61.8,61.7,61.3]
    power.loc[40] = [78.0,78.0,78.0,78.0,77.7,76.8]
    power.loc[50] = [99.2,99.2,99.2,98.9,98.1,96.5]

    return power * 1000


@pytest.fixture
def cooling_data():
    cooling = pd.DataFrame(
        columns=[10,7.5,5,0,-5,-10], index=[30, 40, 50], dtype=float
    )

    cooling.loc[30] = [465600,424100,385500,316700,257900,208000]
    cooling.loc[40] = [418900,380400,344800,281400,227400,181600]
    cooling.loc[50] = [365900,331300,299200,242100,193700,152900]

    return cooling


@pytest.fixture
def reference_state():
    return {
        "T_sh": 20,
        "T_sc": 0,
        "frequency_poly": 50.0,
        "displacement": 214,
        "frequency_displacement": 20.0,
    }


@pytest.fixture
def reference_state_swept_volume():
    return {
        "T_sh": 20,
        "T_sc": 0,
        "frequency_poly": 50.0,
        "swept_volume": swept_volume_from_displacement(214, 20.0),
    }


@pytest.fixture
def reference_state_legacy():
    return {
        "T_sh": 20,
        "T_sc": 0,
        "rpm_poly": 50 * 60,
        "rpm_displacement": 20 * 60,
        "displacement": 214,
    }


@pytest.fixture
def power_poly(power_data):
    return fit_EN12900(power_data.columns, power_data.index, power_data.values)


@pytest.fixture
def cooling_poly(cooling_data):
    return fit_EN12900(cooling_data.columns, cooling_data.index, cooling_data.values)


def test_fit_en12900(power_data, power_poly):
    t_evap, t_cond = np.meshgrid(power_data.columns, power_data.index)
    np.testing.assert_allclose(
        power_data.values.flatten(),
        calc_EN12900(power_poly, t_evap.flatten(), t_cond.flatten()),
        rtol=1e-3
    )


def test_integration_eta_polys(power_data, cooling_data, power_poly, cooling_poly, reference_state):
    fluid = "R134a"
    eta_s_poly, eta_vol_poly = generate_eta_polys_from_data(power_data, cooling_data, fluid, **_reference_kwargs(reference_state))
    t_evap = power_data.columns
    t_cond = power_data.index
    eta_s_poly2, eta_vol_poly2 = generate_eta_polys_from_power_and_cooling_polys(power_poly, cooling_poly, t_evap, t_cond, fluid, **_reference_kwargs(reference_state))

    np.testing.assert_allclose(eta_s_poly, eta_s_poly2)
    np.testing.assert_allclose(eta_vol_poly, eta_vol_poly2)


def test_fit_en12900_with_nan(power_data, power_poly):
    # a fit on data with nan holes must reproduce the remaining points and
    # stay close to the full fit inside the data region
    power_nan = power_data.copy()
    power_nan.iloc[2, 4] = np.nan
    power_nan.iloc[2, 5] = np.nan
    poly_nan = fit_EN12900(power_nan.columns, power_nan.index, power_nan.values)

    t_evap, t_cond = np.meshgrid(power_data.columns, power_data.index)
    valid = ~np.isnan(power_nan.values.flatten())
    np.testing.assert_allclose(
        power_nan.values.flatten()[valid],
        calc_EN12900(poly_nan, t_evap.flatten(), t_cond.flatten())[valid],
        rtol=1e-3
    )


def test_generate_eta_polys_with_nan(power_data, cooling_data, reference_state):
    fluid = "R134a"
    power_nan = power_data.copy()
    cooling_nan = cooling_data.copy()
    power_nan.iloc[2, 5] = np.nan
    cooling_nan.iloc[2, 5] = np.nan
    eta_s_poly, eta_vol_poly = generate_eta_polys_from_data(
        power_nan, cooling_nan, fluid, **_reference_kwargs(reference_state)
    )
    eta_s_full, eta_vol_full = generate_eta_polys_from_data(
        power_data, cooling_data, fluid, **_reference_kwargs(reference_state)
    )
    # both fits must agree closely at a point backed by data in both cases
    np.testing.assert_allclose(
        calc_EN12900(eta_s_poly, 0, 40), calc_EN12900(eta_s_full, 0, 40),
        rtol=1e-2
    )
    np.testing.assert_allclose(
        calc_EN12900(eta_vol_poly, 0, 40), calc_EN12900(eta_vol_full, 0, 40),
        rtol=1e-2
    )


def test_fit_en12900_warning_on_poor_fit(power_data, caplog):
    import logging

    # an outlier the cubic polynomial cannot represent must trigger the
    # fit quality warning, and the warning must name the location with
    # correctly labeled temperatures (t_evap from columns, t_cond from index)
    poor = power_data.copy()
    poor.iloc[0, 0] *= 1.5
    with caplog.at_level(logging.WARNING):
        fit_EN12900(poor.columns, poor.index, poor.values)

    assert len(caplog.records) == 1
    message = caplog.records[0].message
    assert "maximum relative deviation" in message

    t_evap_reported = float(message.split("T_evap=")[1].split(" ")[0])
    t_cond_reported = float(message.split("T_cond=")[1].split(" ")[0])
    assert t_evap_reported in poor.columns
    assert t_cond_reported in poor.index


def test_fit_en12900_points(power_data, power_poly):
    # the points based fit on the flattened grid must match the grid fit
    t_evap, t_cond = np.meshgrid(power_data.columns, power_data.index)
    poly_points = fit_EN12900_points(
        t_evap.flatten(), t_cond.flatten(), power_data.values.flatten()
    )
    np.testing.assert_allclose(poly_points, power_poly)


def test_generate_eta_polys_from_points(power_data, power_poly, cooling_poly, reference_state):
    fluid = "R134a"
    t_evap, t_cond = np.meshgrid(power_data.columns, power_data.index)
    eta_s_points, eta_vol_points = generate_eta_polys_from_points(
        power_poly, cooling_poly, t_evap.flatten(), t_cond.flatten(),
        fluid, **_reference_kwargs(reference_state)
    )
    eta_s_grid, eta_vol_grid = generate_eta_polys_from_power_and_cooling_polys(
        power_poly, cooling_poly, power_data.columns, power_data.index,
        fluid, **_reference_kwargs(reference_state)
    )
    np.testing.assert_allclose(eta_s_points, eta_s_grid)
    np.testing.assert_allclose(eta_vol_points, eta_vol_grid)


class TestPolynomialCompressor:

    def setup_network(self, instance):
        self.nw = Network()
        self.nw.units.set_defaults(**{
            "pressure": "bar", "pressure_difference": "bar",
            "temperature": "degC", "volumetric_flow": "m3/s"
        })
        self.source = Source('source')
        self.sink = Sink('sink')
        self.c1 = Connection(self.source, 'out1', instance, 'in1')
        self.c2 = Connection(instance, 'out1', self.sink, 'in1')
        self.nw.add_conns(self.c1, self.c2)

    def test_eta_s(self):
        """Test component properties of compressors."""
        instance = PolynomialCompressor('compressor')
        self.setup_network(instance)

        # compress NH3, other fluids in network are for turbine, pump, ...
        fl = {'R134a': 1}
        self.c1.set_attr(fluid=fl, m=1, x=1, T=5)
        self.c2.set_attr(p=6)
        instance.set_attr(eta_s=0.8, dissipation_ratio=0.1)
        self.nw.solve('design')
        self.nw.assert_convergence()

        assert round(instance.eta_s.val, 2) == 0.8

    def test_eta_s_one_is_isentropic(self):
        instance = PolynomialCompressor('compressor')
        self.setup_network(instance)

        self.c1.set_attr(fluid={'R134a': 1}, m=1, x=1, T=5)
        self.c2.set_attr(p=6)
        instance.set_attr(eta_s=1, dissipation_ratio=0)
        self.nw.solve('design')
        self.nw.assert_convergence()

        assert instance.eta_s.val == pytest.approx(1)
        assert self.c1.calc_s() == pytest.approx(self.c2.calc_s(), abs=1e-4)

    def test_eta_vol(self, reference_state):
        """Test component properties of compressors."""
        instance = PolynomialCompressor('compressor')
        self.setup_network(instance)

        fl = {'R134a': 1}
        self.c1.set_attr(fluid=fl, x=1, T=5)
        self.c2.set_attr(p=6, T=150)
        swept_volume = swept_volume_from_displacement(reference_state["displacement"], reference_state["frequency_displacement"])
        instance.set_attr(
            eta_vol=0.8, frequency=25.0, swept_volume=swept_volume,
            dissipation_ratio=0
        )
        self.nw.solve('design')
        self.nw.assert_convergence()

        assert round(self.c1.v.val, 2) == round(
            swept_volume * instance.frequency.val_SI * instance.eta_vol.val, 2
        )

    def test_eta_vol_var_frequency(self, reference_state):
        """Test component properties of compressors."""
        instance = PolynomialCompressor('compressor')
        self.setup_network(instance)

        fl = {'R134a': 1}
        self.c1.set_attr(fluid=fl, x=1, m=1, T=5)
        self.c2.set_attr(p=6, T=150)
        swept_volume = swept_volume_from_displacement(reference_state["displacement"], reference_state["frequency_displacement"])
        instance.set_attr(
            eta_vol=0.8, frequency="var", swept_volume=swept_volume,
            dissipation_ratio=0
        )
        self.nw.solve('design')
        self.nw.assert_convergence()

        assert round(self.c1.v.val, 2) == round(
            swept_volume * instance.frequency.val_SI * instance.eta_vol.val, 2
        )

    def test_eta_vol_frequency_unit(self, reference_state):
        """Test that setting frequency in 1/min is correctly converted to Hz internally."""
        instance = PolynomialCompressor('compressor')
        self.setup_network(instance)
        self.nw.units.set_defaults(**{"frequency": "1/min"})

        fl = {'R134a': 1}
        self.c1.set_attr(fluid=fl, x=1, T=5)
        self.c2.set_attr(p=6, T=150)
        swept_volume = swept_volume_from_displacement(reference_state["displacement"], reference_state["frequency_displacement"])
        # 1500 1/min = 25 Hz, matches frequency=25.0 in test_eta_vol
        instance.set_attr(
            eta_vol=0.8, frequency=1500, swept_volume=swept_volume,
            dissipation_ratio=0
        )
        self.nw.solve('design')
        self.nw.assert_convergence()

        assert round(instance.frequency.val_SI, 6) == round(25.0, 6)
        assert round(self.c1.v.val, 2) == round(
            swept_volume * instance.frequency.val_SI * instance.eta_vol.val, 2
        )

    def test_eta_vol_var_frequency_unit(self, reference_state):
        """Test that frequency.val is reported in the network unit when frequency is variable."""
        instance = PolynomialCompressor('compressor')
        self.setup_network(instance)
        self.nw.units.set_defaults(**{"frequency": "1/min"})

        fl = {'R134a': 1}
        self.c1.set_attr(fluid=fl, x=1, m=1, T=5)
        self.c2.set_attr(p=6, T=150)
        instance.set_attr(
            eta_vol=0.8, frequency="var", dissipation_ratio=0,
            swept_volume=swept_volume_from_displacement(
                reference_state["displacement"],
                reference_state["frequency_displacement"]
            )
        )
        self.nw.solve('design')
        self.nw.assert_convergence()

        assert round(instance.frequency.val, 4) == round(instance.frequency.val_SI * 60, 4)

    def test_eta_vol_swept_volume(self, power_data, cooling_data, reference_state_swept_volume):
        """Test the swept volume specification with the efficiency polynomials."""
        instance = PolynomialCompressor('compressor')
        self.setup_network(instance)

        fl = {'R134a': 1}
        self.c1.set_attr(fluid=fl, td_dew=reference_state_swept_volume["T_sh"], T=20)
        self.c2.set_attr(T_dew=50)
        eta_s_poly, eta_vol_poly = generate_eta_polys_from_data(
            power_data, cooling_data, "R134a",
            **_reference_kwargs(reference_state_swept_volume)
        )
        instance.set_attr(
            eta_vol_poly=EN12900Polynomial(eta_vol_poly),
            frequency=reference_state_swept_volume["frequency_poly"],
            eta_s_poly=EN12900Polynomial(eta_s_poly), dissipation_ratio=0,
            swept_volume=reference_state_swept_volume["swept_volume"]
        )
        self.nw.solve('design')
        self.nw.assert_convergence()

        sv = reference_state_swept_volume["swept_volume"]
        assert round(self.c1.v.val, 2) == round(
            sv * instance.frequency.val_SI * instance.eta_vol.val, 2
        )
        assert (
            abs((instance.P.val - power_data.loc[50, 0.0]))
            / power_data.loc[50, 0.0] <= 1e-2
        )

    def test_eta_vol_legacy_rpm_keys(self, reference_state_legacy):
        """Backward-compat: old rpm_* reference_state keys still work with a FutureWarning."""
        instance = PolynomialCompressor('compressor')
        self.setup_network(instance)

        fl = {'R134a': 1}
        self.c1.set_attr(fluid=fl, x=1, T=5)
        self.c2.set_attr(p=6, T=150)
        with pytest.warns(FutureWarning):
            instance.set_attr(
                eta_vol=0.8, frequency=25,
                reference_state=reference_state_legacy, dissipation_ratio=0
            )
        self.nw.solve('design')
        self.nw.assert_convergence()

        swept_volume = swept_volume_from_displacement(
            reference_state_legacy["displacement"],
            reference_state_legacy["rpm_displacement"] / 60
        )
        assert round(self.c1.v.val, 2) == round(
            swept_volume * instance.frequency.val_SI * instance.eta_vol.val, 2
        )

    def test_eta_poly_legacy_rpm_keys(self, power_data, cooling_data, reference_state_legacy):
        """Backward-compat: old rpm_* reference_state keys with eta_vol_poly."""
        instance = PolynomialCompressor('compressor')
        self.setup_network(instance)

        fl = {'R134a': 1}
        self.c1.set_attr(fluid=fl, td_dew=reference_state_legacy["T_sh"], T=20)
        self.c2.set_attr(T_dew=50)
        with pytest.warns(FutureWarning):
            eta_s_poly, eta_vol_poly = generate_eta_polys_from_data(
                power_data, cooling_data, "R134a", reference_state_legacy
            )
        with pytest.warns(FutureWarning):
            instance.set_attr(
                eta_vol_poly=EN12900Polynomial(eta_vol_poly),
                frequency=reference_state_legacy["rpm_poly"] / 60,
                eta_s_poly=EN12900Polynomial(eta_s_poly), dissipation_ratio=0,
                reference_state=reference_state_legacy
            )
        self.nw.solve('design')
        self.nw.assert_convergence()

        swept_volume = swept_volume_from_displacement(
            reference_state_legacy["displacement"],
            reference_state_legacy["rpm_displacement"] / 60
        )
        assert round(self.c1.v.val, 2) == round(
            swept_volume * instance.frequency.val_SI * instance.eta_vol.val, 2
        )
        assert (
            abs((instance.P.val - power_data.loc[50, 0.0]))
            / power_data.loc[50, 0.0] <= 1e-2
        )

    def test_power(self):
        instance = PolynomialCompressor('compressor')
        self.setup_network(instance)

        # compress NH3, other fluids in network are for turbine, pump, ...
        fl = {'R134a': 1}
        self.c1.set_attr(fluid=fl, x=0, T=0)
        self.c2.set_attr(T_dew=50)
        instance.set_attr(P=1e6, dissipation_ratio=0.1, eta_s=0.8)
        self.nw.solve("design")
        self.nw.assert_convergence()

        assert (
            round(instance.P.val, 3)
            ==
            round(
                (self.c2.h.val_SI - self.c1.h.val_SI)
                / (1 - instance.dissipation_ratio.val) * self.c1.m.val_SI,
                3
            )
        )

    def test_with_powerconnection(self):
        instance = PolynomialCompressor('compressor')
        self.setup_network(instance)

        # compress NH3, other fluids in network are for turbine, pump, ...
        fl = {'R134a': 1}
        self.c1.set_attr(fluid=fl, x=0, T=0)
        self.c2.set_attr(T_dew=50)
        instance.set_attr(dissipation_ratio=0.1, eta_s=0.8)

        grid = PowerSource("grid")
        e = PowerConnection(grid, "power", instance, "power", label="e")
        e.set_attr(E=1e6)

        self.nw.add_conns(e)

        self.nw.solve("design")
        self.nw.assert_convergence()

        assert round(e.E.val, 3) == round(instance.P.val, 3)

    def test_eta_poly(self, power_data, cooling_data, reference_state):
        """Test component properties of compressors."""
        instance = PolynomialCompressor('compressor')
        self.setup_network(instance)

        fl = {'R134a': 1}
        self.c1.set_attr(fluid=fl, td_dew=reference_state["T_sh"], T=20)
        self.c2.set_attr(T_dew=50)
        eta_s_poly, eta_vol_poly = generate_eta_polys_from_data(
            power_data, cooling_data, "R134a", **_reference_kwargs(reference_state)
        )
        swept_volume = swept_volume_from_displacement(reference_state["displacement"], reference_state["frequency_displacement"])
        instance.set_attr(
            eta_vol_poly=EN12900Polynomial(eta_vol_poly),
            frequency=reference_state["frequency_poly"],
            eta_s_poly=EN12900Polynomial(eta_s_poly), dissipation_ratio=0,
            swept_volume=swept_volume
        )
        self.nw.solve('design')
        self.nw.assert_convergence()

        assert round(self.c1.v.val, 2) == round(
            swept_volume * instance.frequency.val_SI * instance.eta_vol.val, 2
        )

        assert (
            abs((instance.P.val - power_data.loc[50, 0.0]))
            / power_data.loc[50, 0.0] <= 1e-2
        )

    def test_specifications_round_trip(self, power_data, cooling_data, reference_state):
        """Restoring saved specifications recovers polynomials and reference state."""
        instance = PolynomialCompressor('compressor')
        self.setup_network(instance)

        fl = {'R134a': 1}
        self.c1.set_attr(fluid=fl, td_dew=reference_state["T_sh"], T=20)
        self.c2.set_attr(T_dew=50)
        eta_s_poly, eta_vol_poly = generate_eta_polys_from_data(
            power_data, cooling_data, "R134a", **_reference_kwargs(reference_state)
        )
        swept_volume = swept_volume_from_displacement(
            reference_state["displacement"],
            reference_state["frequency_displacement"]
        )
        instance.set_attr(
            eta_vol_poly=EN12900Polynomial(eta_vol_poly),
            frequency=reference_state["frequency_poly"],
            eta_s_poly=EN12900Polynomial(eta_s_poly), dissipation_ratio=0,
            swept_volume=swept_volume
        )
        self.nw.solve('design')
        self.nw.assert_convergence()
        results = (self.c1.m.val_SI, self.c1.v.val_SI, instance.P.val_SI)
        specs = self.nw.save_specifications()

        instance.set_attr(
            swept_volume=swept_volume * 0.9,
            eta_s_poly=EN12900Polynomial(eta_s_poly * 0.95), frequency=40.0
        )
        self.nw.solve('design')
        self.nw.assert_convergence()
        assert results != pytest.approx(
            (self.c1.m.val_SI, self.c1.v.val_SI, instance.P.val_SI)
        )

        self.nw.restore_specifications(specs)
        assert instance.swept_volume.val == pytest.approx(swept_volume)
        np.testing.assert_allclose(np.asarray(instance.eta_s_poly.val), eta_s_poly)
        self.nw.solve('design')
        self.nw.assert_convergence()
        assert results == pytest.approx(
            (self.c1.m.val_SI, self.c1.v.val_SI, instance.P.val_SI)
        )
