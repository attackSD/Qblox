"""Offline regression tests for pulse-shaping photon validation.

The measurement modules import laboratory-only packages.  These tests extract
the small pure resolver and plotting function from source and supply local
objects, so they cannot connect to Qblox hardware.
"""

import ast
from pathlib import Path
from types import SimpleNamespace
import unittest

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parent
MEASUREMENT_MASTER = ROOT / "Measurement_Master.py"
READOUT_OPTIMIZATION = ROOT / "Readout_optimization.py"
VISUALIZED_LIBRARY = ROOT / "Visualized_library.py"


def _source_tree(path):
    return ast.parse(path.read_text(encoding="utf-8"), filename=str(path))


def _find_function(tree, name):
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == name:
            return node
    raise AssertionError(f"Function {name!r} was not found.")


def _find_method(tree, class_name, method_name):
    visualizer = next(
        node for node in tree.body if isinstance(node, ast.ClassDef) and node.name == class_name
    )
    for node in visualizer.body:
        if isinstance(node, ast.FunctionDef) and node.name == method_name:
            return node
    raise AssertionError(f"Method {class_name}.{method_name!r} was not found.")


def _load_calibration_resolver():
    tree = _source_tree(MEASUREMENT_MASTER)
    resolver = _find_function(tree, "resolve_readout_pulse_shaping_photon_calibration")
    namespace = {}
    exec(
        compile(ast.Module(body=[resolver], type_ignores=[]), str(MEASUREMENT_MASTER), "exec"),
        namespace,
    )
    return namespace["resolve_readout_pulse_shaping_photon_calibration"]


def _load_photon_evolution_plot():
    tree = _source_tree(VISUALIZED_LIBRARY)
    plot_function = _find_function(tree, "Readout_photon_evolution_plot")
    namespace = {"np": np, "plt": plt}
    exec(
        compile(ast.Module(body=[plot_function], type_ignores=[]), str(VISUALIZED_LIBRARY), "exec"),
        namespace,
    )
    return namespace["Readout_photon_evolution_plot"]


def _load_photon_validation_visualizer(plot_calls):
    tree = _source_tree(MEASUREMENT_MASTER)
    method = _find_method(tree, "Visualize", "Readout_photon_validation")

    def plot_stub(simulation_result, photon_simulation_args, experimental_photon_data):
        figure = _FakeFigure()
        plot_calls.append((simulation_result, photon_simulation_args, experimental_photon_data, figure))
        return figure, object()

    namespace = {"Readout_photon_evolution_plot": plot_stub}
    exec(
        compile(ast.Module(body=[method], type_ignores=[]), str(MEASUREMENT_MASTER), "exec"),
        namespace,
    )
    return namespace["Readout_photon_validation"]


class _FakeFigure:
    def __init__(self):
        self.savefig_calls = []

    def savefig(self, *args, **kwargs):
        self.savefig_calls.append((args, kwargs))


def _load_single_resonator_simulator():
    tree = _source_tree(MEASUREMENT_MASTER)
    function_names = (
        "_require_positive",
        "_to_angular_rate",
        "_smooth_square_envelope",
        "readout_drive_envelope",
        "simulate_readout_photon_dynamics",
    )
    functions = [_find_function(tree, name) for name in function_names]
    namespace = {"np": np, "Any": object}
    exec(
        compile(ast.Module(body=functions, type_ignores=[]), str(MEASUREMENT_MASTER), "exec"),
        namespace,
    )
    return namespace["simulate_readout_photon_dynamics"]


def _configs():
    configured_calibration = {
        "kc": 3.0e6,
        "ki": 1.0e6,
        "X_eff": 2.5e6,
        "wiring_att": 60.0,
        "f_eff_bare": 6.0e9,
        "f01_bare": 5.0e9,
    }
    override_calibration = {
        "kc": 4.0e6,
        "ki": 1.5e6,
        "X_eff": 3.0e6,
        "wiring_att": 61.0,
        "f_eff_bare": 6.1e9,
        "f01_bare": 5.1e9,
    }
    exper_config = SimpleNamespace(
        Readout_data=SimpleNamespace(
            pulse_type={"q1": "Smooth_Square"},
            pulse_shape_info={"q1": {"beta": 5, "tau_edge": 8e-9}},
        )
    )
    anal_config = SimpleNamespace(
        Readout_data=SimpleNamespace(
            ac_Stark={"q1": {"Smooth_Square": configured_calibration, "Gaussian": override_calibration}}
        )
    )
    return exper_config, anal_config, configured_calibration, override_calibration


class TestReadoutPhotonValidationResolver(unittest.TestCase):
    def setUp(self):
        self.resolve_calibration = _load_calibration_resolver()
        self.exper_config, self.anal_config, self.configured_calibration, self.override_calibration = _configs()

    def test_explicit_calibration_source_is_independent_of_actual_waveform(self):
        raw_data = SimpleNamespace(
            meas_q="q1",
            add_kwargs={"Stark_pulse_type": "Gaussian", "Stark_pulse_shape_info": {"sigma": 12e-9}},
        )

        selection = self.resolve_calibration(
            raw_data,
            self.exper_config,
            self.anal_config,
            calibration_pulse_type="Smooth_Square",
        )

        self.assertEqual(selection["actual_pulse_type"], "Gaussian")
        self.assertEqual(selection["actual_pulse_shape_info"], {"sigma": 12e-9})
        self.assertEqual(selection["calibration_pulse_type"], "Smooth_Square")
        self.assertIs(selection["ac_info"], self.configured_calibration)

    def test_none_override_uses_configured_waveform_calibration(self):
        raw_data = SimpleNamespace(
            meas_q="q1",
            add_kwargs={"Stark_pulse_type": None, "Stark_pulse_shape_info": None},
        )

        selection = self.resolve_calibration(raw_data, self.exper_config, self.anal_config)

        self.assertEqual(selection["actual_pulse_type"], "Smooth_Square")
        self.assertEqual(selection["actual_pulse_shape_info"], {"beta": 5, "tau_edge": 8e-9})
        self.assertEqual(selection["calibration_pulse_type"], "Smooth_Square")
        self.assertIs(selection["ac_info"], self.configured_calibration)

    def test_no_explicit_calibration_source_uses_configured_type_not_actual_override(self):
        raw_data = SimpleNamespace(
            meas_q="q1",
            add_kwargs={"Stark_pulse_type": "Gaussian", "Stark_pulse_shape_info": {"sigma": 12e-9}},
        )

        selection = self.resolve_calibration(raw_data, self.exper_config, self.anal_config)

        self.assertEqual(selection["actual_pulse_type"], "Gaussian")
        self.assertEqual(selection["calibration_pulse_type"], "Smooth_Square")
        self.assertIs(selection["ac_info"], self.configured_calibration)

    def test_shape_override_is_retained_with_configured_pulse_type(self):
        raw_data = SimpleNamespace(
            meas_q="q1",
            add_kwargs={"Stark_pulse_type": None, "Stark_pulse_shape_info": {"beta": 3, "tau_edge": 6e-9}},
        )

        selection = self.resolve_calibration(raw_data, self.exper_config, self.anal_config)

        self.assertEqual(selection["actual_pulse_type"], "Smooth_Square")
        self.assertEqual(selection["actual_pulse_shape_info"], {"beta": 3, "tau_edge": 6e-9})

    def test_missing_explicit_calibration_source_fails_without_cross_waveform_fallback(self):
        raw_data = SimpleNamespace(
            meas_q="q1",
            add_kwargs={"Stark_pulse_type": "Gaussian", "Stark_pulse_shape_info": {}},
        )

        with self.assertRaisesRegex(KeyError, "q1.*Square.*requested AC-Stark calibration"):
            self.resolve_calibration(
                raw_data,
                self.exper_config,
                self.anal_config,
                calibration_pulse_type="Square",
            )

    def test_missing_required_calibration_field_identifies_requested_waveform(self):
        raw_data = SimpleNamespace(
            meas_q="q1",
            add_kwargs={"Stark_pulse_type": "Gaussian", "Stark_pulse_shape_info": {}},
        )
        del self.anal_config.Readout_data.ac_Stark["q1"]["Gaussian"]["wiring_att"]

        with self.assertRaisesRegex(KeyError, "q1.*Gaussian.*wiring_att.*matching AC-Stark calibration"):
            self.resolve_calibration(
                raw_data,
                self.exper_config,
                self.anal_config,
                calibration_pulse_type="Gaussian",
            )


class TestReadoutPhotonValidationComposition(unittest.TestCase):
    def test_validation_cell_uses_visualize_workflow_without_extra_guard(self):
        source = READOUT_OPTIMIZATION.read_text(encoding="utf-8")
        validation_source = source.split(
            "#%% Plot data: simulated photon evolution versus pulse-shaping experiment", 1
        )[1].split("#%% QND_fidelity", 1)[0]

        self.assertIn("resolve_readout_pulse_shaping_photon_calibration", validation_source)
        self.assertNotIn("Ac_info", validation_source)
        self.assertNotIn("plot_photon_simulation_validation", validation_source)
        self.assertNotIn("Save_photon_simulation_validation", validation_source)
        self.assertIn("Save_figure = True", validation_source)
        self.assertIn("calibration_pulse_type=photon_validation_calibration_pulse_type", validation_source)
        self.assertIn("pulse_type=photon_validation_calibration['actual_pulse_type']", validation_source)
        self.assertIn("pulse_shape_info=photon_validation_calibration['actual_pulse_shape_info']", validation_source)
        self.assertIn("Visualize().Readout_photon_validation(", validation_source)
        self.assertNotIn("savefig", validation_source)
        self.assertNotIn("plt.show()", validation_source)


class TestReadoutPhotonValidationVisualizer(unittest.TestCase):
    def test_visualizer_delegates_plot_and_uses_standard_optional_save(self):
        plot_calls = []
        visualize = _load_photon_validation_visualizer(plot_calls)
        simulation_result = {"trajectory": object()}
        photon_args = {"T0": 1e-6}
        experimental_data = {"time": np.asarray([0.0]), "n_g": np.asarray([0.0])}

        visualize(
            object(),
            simulation_result,
            photon_args,
            experimental_data,
            True,
            "graphs/",
            "run-id",
        )

        self.assertEqual(plot_calls[0][:3], (simulation_result, photon_args, experimental_data))
        self.assertEqual(len(plot_calls), 1)
        save_args, save_kwargs = plot_calls[0][3].savefig_calls[0]
        self.assertEqual(save_args[0], "graphs/Readout_photon_simulation_validation_run-id.png")
        self.assertEqual(save_kwargs["dpi"], 1000)

    def test_photon_evolution_helper_displays_with_current_backend(self):
        source = VISUALIZED_LIBRARY.read_text(encoding="utf-8")
        tree = _source_tree(VISUALIZED_LIBRARY)
        plot = _find_function(tree, "Readout_photon_evolution_plot")

        self.assertIn("plt.show()", ast.get_source_segment(source, plot))


class TestSingleResonatorPhotonSimulation(unittest.TestCase):
    def test_existing_single_resonator_simulation_returns_photon_trajectory(self):
        simulate = _load_single_resonator_simulator()

        result = simulate(
            amplitude=0.1,
            pulse_duration=20e-9,
            kappa=2 * np.pi * 4e6,
            delta_g=2 * np.pi * 2e6,
            delta_e=-2 * np.pi * 2e6,
            drive_scale=2 * np.pi * 25e6,
            n_th=0.1,
            T0=40e-9,
            time_step=1e-9,
            return_trajectory=True,
        )

        self.assertIn("trajectory", result)
        self.assertGreater(np.max(result["trajectory"]["n_g"]), 0.0)
        self.assertEqual(result["trajectory"]["n_g"].shape, result["trajectory"]["n_e"].shape)


class TestReadoutPhotonEvolutionOverlay(unittest.TestCase):
    def test_experimental_points_share_axis_with_simulation_curves(self):
        plot = _load_photon_evolution_plot()
        simulation_result = {
            "R_amp": 0.1,
            "R_pulse_time": 20e-9,
            "trajectory": {
                "time": np.asarray([0.0, 10e-9, 20e-9, 30e-9]),
                "n_g": np.asarray([0.0, 1.0, 2.0, 0.5]),
                "n_e": np.asarray([0.0, 0.8, 1.5, 0.4]),
            },
        }
        photon_args = {"T0": 30e-9, "n_th": 0.1, "n_max": 3.0}
        experimental_data = {"time": np.asarray([5e-9, 15e-9]), "n_g": np.asarray([0.2, 1.2])}

        original_show = plt.show
        plt.show = lambda: None
        try:
            figure, axis = plot(simulation_result, photon_args, experimental_data)
        finally:
            plt.show = original_show

        self.assertGreaterEqual(len(axis.lines), 5)
        self.assertEqual(len(axis.collections), 1)
        np.testing.assert_allclose(axis.collections[0].get_offsets()[:, 0], [5.0, 15.0])
        plt.close(figure)


if __name__ == "__main__":
    unittest.main()
