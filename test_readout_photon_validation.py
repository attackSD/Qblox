"""Offline regression tests for pulse-shaping photon validation.

The measurement modules import laboratory-only packages.  These tests extract
the small pure resolver and plotting function from source and supply local
objects, so they cannot connect to Qblox hardware.
"""

import ast
import contextlib
from datetime import datetime
import inspect
import io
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


def _load_ac_stark_fit_plot():
    tree = _source_tree(VISUALIZED_LIBRARY)
    fit_plot = _find_function(tree, "Ac_Stark_shift_fit_plot")
    namespace = {"np": np, "plt": plt, "plot_textbox": lambda *args, **kwargs: None}
    exec(
        compile(ast.Module(body=[fit_plot], type_ignores=[]), str(VISUALIZED_LIBRARY), "exec"),
        namespace,
    )
    return namespace["Ac_Stark_shift_fit_plot"]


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


def _load_waveform_comparison_data():
    tree = _source_tree(MEASUREMENT_MASTER)
    function_names = (
        "_require_positive",
        "readout_schedule_envelope",
        "readout_pulse_waveform_comparison_data",
    )
    functions = [_find_function(tree, name) for name in function_names]
    namespace = {"np": np, "Any": object}
    exec(
        compile(ast.Module(body=functions, type_ignores=[]), str(MEASUREMENT_MASTER), "exec"),
        namespace,
    )
    return namespace["readout_pulse_waveform_comparison_data"]


def _load_selected_pulse_step_four_validation():
    tree = _source_tree(MEASUREMENT_MASTER)
    function = _find_function(tree, "readout_photon_validation_from_selected_pulse")
    namespace = {"np": np, "Any": object}
    exec(
        compile(ast.Module(body=[function], type_ignores=[]), str(MEASUREMENT_MASTER), "exec"),
        namespace,
    )
    return namespace["readout_photon_validation_from_selected_pulse"]


def _load_waveform_comparison_visualizer(plot_calls):
    tree = _source_tree(MEASUREMENT_MASTER)
    method = _find_method(tree, "Visualize", "Readout_photon_validation_waveform")

    def plot_stub(waveform_comparison):
        figure = _FakeFigure()
        plot_calls.append((waveform_comparison, figure))
        return figure, object()

    namespace = {"Readout_pulse_waveform_comparison_plot": plot_stub}
    exec(
        compile(ast.Module(body=[method], type_ignores=[]), str(MEASUREMENT_MASTER), "exec"),
        namespace,
    )
    return namespace["Readout_photon_validation_waveform"]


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


def _load_ac_stark_photon_converter():
    tree = _source_tree(MEASUREMENT_MASTER)
    functions = [
        _find_function(tree, "_require_positive"),
        _find_function(tree, "Readout_photon_parameters_from_ac_stark"),
    ]
    namespace = {"np": np, "Any": object}
    exec(
        compile(ast.Module(body=functions, type_ignores=[]), str(MEASUREMENT_MASTER), "exec"),
        namespace,
    )
    return namespace["Readout_photon_parameters_from_ac_stark"]


def _load_pulse_filter_from_ac_stark(converter, pre_screen, pulse_filter):
    tree = _source_tree(MEASUREMENT_MASTER)
    require_positive = _find_function(tree, "_require_positive")
    function = _find_function(tree, "Readout_pulse_filter_from_ac_stark")
    namespace = {
        "np": np,
        "Any": object,
        "Readout_photon_parameters_from_ac_stark": converter,
        "Readout_pulse_shape_photon_pre_screen": pre_screen,
        "Readout_pulse_shape_photon_filter": pulse_filter,
    }
    exec(
        compile(ast.Module(body=[require_positive, function], type_ignores=[]), str(MEASUREMENT_MASTER), "exec"),
        namespace,
    )
    return namespace["Readout_pulse_filter_from_ac_stark"]


def _load_real_pulse_filter_from_ac_stark():
    """Load the complete analysis-only filter path without lab imports."""
    tree = _source_tree(MEASUREMENT_MASTER)
    function_names = (
        "_require_positive",
        "_to_angular_rate",
        "_smooth_square_envelope",
        "readout_drive_envelope",
        "simulate_readout_photon_dynamics",
        "_prepare_photon_simulation_args",
        "Readout_pulse_shape_photon_filter",
        "Readout_pulse_shape_photon_pre_screen",
        "Readout_photon_parameters_from_ac_stark",
        "Readout_pulse_filter_from_ac_stark",
    )
    functions = [_find_function(tree, name) for name in function_names]
    namespace = {"np": np, "Any": object}
    exec(
        compile(ast.Module(body=functions, type_ignores=[]), str(MEASUREMENT_MASTER), "exec"),
        namespace,
    )
    return namespace["Readout_pulse_filter_from_ac_stark"]


def _load_selected_pulse_step_three_adapter(readout_pulse_shaping):
    tree = _source_tree(READOUT_OPTIMIZATION)
    adapter = _find_function(tree, "Readout_pulse_shaping_from_selected_pulse_spec")
    namespace = {"np": np, "Readout_pulse_shaping": readout_pulse_shaping}
    exec(
        compile(ast.Module(body=[adapter], type_ignores=[]), str(READOUT_OPTIMIZATION), "exec"),
        namespace,
    )
    return namespace["Readout_pulse_shaping_from_selected_pulse_spec"]


def _load_readout_pulse_shaping(namespace):
    tree = _source_tree(READOUT_OPTIMIZATION)
    delay_grid_resolver = _find_function(tree, "resolve_readout_pulse_shaping_delay_grid")
    function = _find_function(tree, "Readout_pulse_shaping")
    exec(
        compile(
            ast.Module(body=[delay_grid_resolver, function], type_ignores=[]),
            str(READOUT_OPTIMIZATION),
            "exec",
        ),
        namespace,
    )
    return namespace["Readout_pulse_shaping"]


def _load_readout_pulse_shaping_delay_grid_resolver():
    tree = _source_tree(READOUT_OPTIMIZATION)
    resolver = _find_function(tree, "resolve_readout_pulse_shaping_delay_grid")
    namespace = {"np": np}
    exec(
        compile(ast.Module(body=[resolver], type_ignores=[]), str(READOUT_OPTIMIZATION), "exec"),
        namespace,
    )
    return namespace["resolve_readout_pulse_shaping_delay_grid"]


def _configs():
    configured_calibration = {
        "kc": 3.0e6,
        "ki": 1.0e6,
        "X_eff": 2.5e6,
        "wiring_att": 60.0,
        "sample_power_per_R_amp2": 2.0e-12,
        "f_eff_bare": 6.0e9,
        "f01_bare": 5.0e9,
    }
    override_calibration = {
        "kc": 4.0e6,
        "ki": 1.5e6,
        "X_eff": 3.0e6,
        "wiring_att": 61.0,
        "sample_power_per_R_amp2": 1.5e-12,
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
        del self.anal_config.Readout_data.ac_Stark["q1"]["Gaussian"][
            "sample_power_per_R_amp2"
        ]

        with self.assertRaisesRegex(
            KeyError, "q1.*Gaussian.*unambiguous photon-drive calibration.*matching AC-Stark calibration"
        ):
            self.resolve_calibration(
                raw_data,
                self.exper_config,
                self.anal_config,
                calibration_pulse_type="Gaussian",
            )


class TestReadoutPulseFilterFromAcStark(unittest.TestCase):
    def setUp(self):
        self.ac_info = {
            "kc": 1.43e6,
            "ki": 0.074e6,
            "X_eff": 1.3709e6,
            "f_eff_bare": 5.99625e9,
            "f01_bare": 5.0e9,
            "photon_number_per_R_amp2": 728.0,
        }
        self.exper_config = SimpleNamespace(
            Readout_data=SimpleNamespace(
                R_amp={"q1": 0.07},
                R_F={"q1": 5.99625e9},
                pulse_type={"q1": "Smooth_Square"},
            )
        )
        self.anal_config = SimpleNamespace(
            Readout_data=SimpleNamespace(ac_Stark={"q1": {"Smooth_Square": self.ac_info}})
        )
        self.converter_calls = []
        self.pre_screen_calls = []
        self.final_filter_calls = []

        def converter(ac_info, R_F):
            self.converter_calls.append((ac_info, R_F))
            return {
                "kappa": 11.0,
                "delta_ge": 12.0,
                "drive_scale": 13.0,
                "calibration_source": "photon_number_per_R_amp2",
                "frequency_unit": "rad/s",
            }

        def pre_screen(r_amp_list, t_op_list, simulation_args):
            self.pre_screen_calls.append((r_amp_list, t_op_list, simulation_args))
            return {
                "candidate_table": [
                    {
                        "R_amp": r_amp_list[0],
                        "R_pulse_time": 60e-9,
                        "T_op": t_op_list[0],
                        "ringdown": t_op_list[0] - 60e-9,
                        "n_peak": 3.0,
                        "n_g_T0": 0.3,
                        "n_e_T0": 0.4,
                        "status": "valid",
                        "can_use": True,
                        "reason": "threshold_met",
                    }
                ],
                "valid_candidates": [],
            }

        def final_filter(r_amp, pulse_time, simulation_args):
            self.final_filter_calls.append((r_amp, pulse_time, simulation_args))
            return {
                "n_peak": 3.0,
                "n_g_T0": 0.3,
                "n_e_T0": 0.4,
                "status": "valid",
                "can_use": True,
                "reason": "threshold_met",
                "trajectory": {
                    "time": np.asarray([0.0, 60e-9, 100e-9]),
                    "envelope": np.asarray([0.0, 0.07, 0.0]),
                    "n_g": np.asarray([0.0, 3.0, 0.3]),
                    "n_e": np.asarray([0.0, 2.0, 0.4]),
                },
            }

        self.filter = _load_pulse_filter_from_ac_stark(converter, pre_screen, final_filter)

    def _run_filter(self, r_amp=None):
        return self.filter(
            q="q1",
            T_op=100e-9,
            R_amp=r_amp,
            pulse_type="Gaussian",
            pulse_shape_info={"sigma": 10e-9},
            n_max=40,
            n_th=1,
            time_step=1e-9,
            duration_step=1e-9,
            exper_config=self.exper_config,
            anal_config=self.anal_config,
        )

    def test_uses_stored_ac_stark_calibration_to_construct_simulation_args(self):
        self._run_filter()

        self.assertEqual(self.converter_calls, [(self.ac_info, 5.99625e9)])
        simulation_args = self.pre_screen_calls[0][2]
        self.assertEqual(simulation_args["kappa"], 11.0)
        self.assertEqual(simulation_args["delta_ge"], 12.0)
        self.assertEqual(simulation_args["drive_scale"], 13.0)
        self.assertEqual(simulation_args["pulse_type"], "Gaussian")

    def test_none_amplitude_uses_current_experiment_configuration(self):
        result = self._run_filter(r_amp=None)

        self.assertEqual(self.pre_screen_calls[0][0], [0.07])
        self.assertEqual(result["selected_pulse_spec"]["R_amp_source"], "Exper_config")

    def test_explicit_amplitude_overrides_current_experiment_configuration(self):
        result = self._run_filter(r_amp=0.05)

        self.assertEqual(self.pre_screen_calls[0][0], [0.05])
        self.assertEqual(result["selected_pulse_spec"]["R_amp_source"], "explicit")

    def test_valid_candidate_returns_specification_and_final_trajectory(self):
        result = self._run_filter()
        spec = result["selected_pulse_spec"]

        for key in (
            "q", "R_amp", "R_amp_source", "T_op", "R_pulse_time", "ringdown",
            "pulse_type", "pulse_shape_info", "n_peak", "n_g_T0", "n_e_T0",
            "n_residual", "n_max", "n_th", "status", "can_use", "reason",
            "calibration_source", "calibration_pulse_type",
        ):
            self.assertIn(key, spec)
        self.assertTrue(spec["can_use"])
        self.assertEqual(spec["ringdown"], 40e-9)
        self.assertTrue(self.final_filter_calls[0][2]["store_trajectory"])
        self.assertEqual(set(result["selected_pulse_simulation"]["trajectory"]), {"time", "envelope", "n_g", "n_e"})

    def test_invalid_candidate_does_not_create_usable_selected_specification(self):
        def invalid_pre_screen(r_amp_list, t_op_list, simulation_args):
            return {
                "candidate_table": [
                    {
                        "R_amp": r_amp_list[0],
                        "R_pulse_time": None,
                        "T_op": t_op_list[0],
                        "ringdown": None,
                        "status": "invalid",
                        "can_use": False,
                        "reason": "no_readout_duration_meets_n_th_at_T_op",
                    }
                ],
                "valid_candidates": [],
            }

        self.filter = _load_pulse_filter_from_ac_stark(
            lambda ac_info, R_F: {
                "kappa": 11.0,
                "delta_ge": 12.0,
                "drive_scale": 13.0,
                "calibration_source": "photon_number_per_R_amp2",
                "frequency_unit": "rad/s",
            },
            invalid_pre_screen,
            lambda *args, **kwargs: self.fail("final trajectory must not run for an invalid candidate"),
        )

        result = self._run_filter()

        self.assertIsNone(result["selected_pulse_spec"])
        self.assertIsNone(result["selected_pulse_simulation"])
        self.assertEqual(result["candidate"]["reason"], "no_readout_duration_meets_n_th_at_T_op")

    def test_legacy_wiring_attenuation_alone_is_rejected(self):
        self.anal_config.Readout_data.ac_Stark["q1"]["Smooth_Square"] = {
            "kc": 1.43e6,
            "ki": 0.074e6,
            "X_eff": 1.3709e6,
            "f_eff_bare": 5.99625e9,
            "f01_bare": 5.0e9,
            "wiring_att": 60.0,
        }

        with self.assertRaisesRegex(KeyError, "legacy wiring_att alone"):
            self._run_filter()

    def test_direct_mode_retains_the_exact_user_pulse_without_duration_search(self):
        def threshold_failing_final_filter(r_amp, pulse_time, simulation_args):
            self.final_filter_calls.append((r_amp, pulse_time, simulation_args))
            return {
                "n_peak": 3.0,
                "n_g_T0": 0.3,
                "n_e_T0": 0.4,
                "status": "invalid",
                "can_use": False,
                "reason": "threshold_not_met",
                "trajectory": {
                    "time": np.asarray([0.0, 341e-9, 500e-9]),
                    "envelope": np.asarray([0.0, 0.05, 0.0]),
                    "n_g": np.asarray([0.0, 3.0, 0.3]),
                    "n_e": np.asarray([0.0, 2.0, 0.4]),
                },
            }

        self.filter = _load_pulse_filter_from_ac_stark(
            lambda ac_info, R_F: {
                "kappa": 11.0,
                "delta_ge": 12.0,
                "drive_scale": 13.0,
                "calibration_source": "photon_number_per_R_amp2",
                "frequency_unit": "rad/s",
            },
            lambda *args: self.fail("direct mode must not start a duration search"),
            threshold_failing_final_filter,
        )
        result = self.filter(
            q="q1",
            R_amp=0.05,
            R_pulse_time=341e-9,
            ringdown=159e-9,
            pulse_type="Gaussian",
            pulse_shape_info={"sigma": 10e-9},
            # These deliberately fail the filter thresholds.  Direct mode is
            # model validation, not parameter screening.
            n_max=1,
            n_th=0.1,
            time_step=1e-9,
            exper_config=self.exper_config,
            anal_config=self.anal_config,
            filter_enabled=False,
        )

        spec = result["selected_pulse_spec"]
        self.assertEqual(self.pre_screen_calls, [])
        self.assertEqual(self.final_filter_calls[0][0], 0.05)
        self.assertEqual(self.final_filter_calls[0][1], 341e-9)
        self.assertNotIn("duration_step", self.final_filter_calls[0][2])
        self.assertEqual(spec["R_amp"], 0.05)
        self.assertEqual(spec["R_pulse_time"], 341e-9)
        self.assertEqual(spec["ringdown"], 159e-9)
        self.assertEqual(spec["T_op"], 500e-9)
        self.assertEqual(spec["selection_mode"], "direct")
        self.assertFalse(spec["filter_enabled"])
        self.assertIsNone(spec["filter_passed"])
        self.assertEqual(spec["status"], "direct")
        self.assertTrue(spec["can_use"])
        self.assertEqual(
            set(result["selected_pulse_simulation"]["trajectory"]),
            {"time", "envelope", "n_g", "n_e"},
        )

    def test_direct_mode_rejects_timing_outside_the_operation_window(self):
        with self.assertRaisesRegex(ValueError, "R_pulse_time.*T_op"):
            self.filter(
                q="q1",
                T_op=100e-9,
                R_amp=0.05,
                R_pulse_time=101e-9,
                pulse_type="Gaussian",
                pulse_shape_info={},
                n_max=40,
                n_th=1,
                time_step=1e-9,
                exper_config=self.exper_config,
                anal_config=self.anal_config,
                filter_enabled=False,
            )
        self.assertEqual(self.final_filter_calls, [])

    def test_direct_mode_rejects_negative_ringdown_before_simulation(self):
        with self.assertRaisesRegex(ValueError, "ringdown.*non-negative"):
            self.filter(
                q="q1",
                R_amp=0.05,
                R_pulse_time=70e-9,
                ringdown=-1e-9,
                pulse_type="Gaussian",
                pulse_shape_info={},
                time_step=1e-9,
                exper_config=self.exper_config,
                anal_config=self.anal_config,
                filter_enabled=False,
            )
        self.assertEqual(self.final_filter_calls, [])

    def test_direct_mode_rejects_inconsistent_legacy_T_op_and_ringdown(self):
        with self.assertRaisesRegex(ValueError, "T_op.*R_pulse_time.*ringdown"):
            self.filter(
                q="q1",
                T_op=100e-9,
                R_amp=0.05,
                R_pulse_time=70e-9,
                ringdown=29e-9,
                pulse_type="Gaussian",
                pulse_shape_info={},
                time_step=1e-9,
                exper_config=self.exper_config,
                anal_config=self.anal_config,
                filter_enabled=False,
            )
        self.assertEqual(self.final_filter_calls, [])


class TestReadoutPulseFilterRealSimulationPath(unittest.TestCase):
    def test_direct_mode_real_simulation_retains_user_duration_and_trajectory(self):
        filter_from_ac_stark = _load_real_pulse_filter_from_ac_stark()
        readout_frequency = 5.99625e9
        exper_config = SimpleNamespace(
            Readout_data=SimpleNamespace(
                R_amp={"q1": 0.01},
                R_F={"q1": readout_frequency},
                pulse_type={"q1": "Square"},
            )
        )
        anal_config = SimpleNamespace(
            Readout_data=SimpleNamespace(
                ac_Stark={
                    "q1": {
                        "Square": {
                            "kc": 1.43e6,
                            "ki": 0.074e6,
                            "X_eff": 1.3709e6,
                            "f_eff_bare": readout_frequency,
                            "photon_number_per_R_amp2": 1.0,
                        }
                    }
                }
            )
        )

        result = filter_from_ac_stark(
            q="q1",
            T_op=50e-9,
            R_amp=0.01,
            R_pulse_time=20e-9,
            pulse_type="Square",
            pulse_shape_info={},
            n_max=1e-12,
            n_th=1e-12,
            time_step=1e-9,
            exper_config=exper_config,
            anal_config=anal_config,
            filter_enabled=False,
        )

        spec = result["selected_pulse_spec"]
        self.assertEqual(spec["R_pulse_time"], 20e-9)
        self.assertAlmostEqual(spec["ringdown"], 30e-9)
        self.assertEqual(spec["T_op"], 50e-9)
        self.assertEqual(spec["status"], "direct")
        self.assertTrue(spec["can_use"])
        self.assertEqual(
            set(result["selected_pulse_simulation"]["trajectory"]),
            {"time", "envelope", "n_g", "n_e"},
        )

    def test_valid_candidate_runs_final_simulation_without_search_only_duration_step(self):
        filter_from_ac_stark = _load_real_pulse_filter_from_ac_stark()
        readout_frequency = 5.99625e9
        exper_config = SimpleNamespace(
            Readout_data=SimpleNamespace(
                R_amp={"q1": 0.01},
                R_F={"q1": readout_frequency},
                pulse_type={"q1": "Square"},
            )
        )
        anal_config = SimpleNamespace(
            Readout_data=SimpleNamespace(
                ac_Stark={
                    "q1": {
                        "Square": {
                            "kc": 1.43e6,
                            "ki": 0.074e6,
                            "X_eff": 1.3709e6,
                            "f_eff_bare": readout_frequency,
                            "photon_number_per_R_amp2": 1.0,
                        }
                    }
                }
            )
        )

        result = filter_from_ac_stark(
            q="q1",
            T_op=50e-9,
            R_amp=0.01,
            pulse_type="Square",
            pulse_shape_info={},
            n_max=40,
            n_th=1,
            time_step=1e-9,
            duration_step=1e-9,
            exper_config=exper_config,
            anal_config=anal_config,
        )

        self.assertIsNotNone(result["selected_pulse_spec"])
        self.assertIsNotNone(result["selected_pulse_simulation"])
        self.assertEqual(
            set(result["selected_pulse_simulation"]["trajectory"]),
            {"time", "envelope", "n_g", "n_e"},
        )

    def test_filtered_mode_accepts_two_dimensional_amplitude_and_operation_time_grid(self):
        filter_from_ac_stark = _load_real_pulse_filter_from_ac_stark()
        readout_frequency = 5.99625e9
        exper_config = SimpleNamespace(
            Readout_data=SimpleNamespace(
                R_amp={"q1": 0.01},
                R_F={"q1": readout_frequency},
                pulse_type={"q1": "Square"},
            )
        )
        anal_config = SimpleNamespace(
            Readout_data=SimpleNamespace(
                ac_Stark={
                    "q1": {
                        "Square": {
                            "kc": 1.43e6,
                            "ki": 0.074e6,
                            "X_eff": 1.3709e6,
                            "f_eff_bare": readout_frequency,
                            "photon_number_per_R_amp2": 1.0,
                        }
                    }
                }
            )
        )

        result = filter_from_ac_stark(
            q="q1",
            R_amp_list=[0.001, 0.01],
            T_op_list=[30e-9, 50e-9],
            pulse_type="Square",
            pulse_shape_info={},
            n_max=40,
            n_th=1,
            time_step=1e-9,
            duration_step=1e-9,
            exper_config=exper_config,
            anal_config=anal_config,
            filter_enabled=True,
        )

        pre_screen = result["pre_screen_result"]
        self.assertEqual(len(pre_screen["candidate_table"]), 4)
        self.assertEqual(pre_screen["valid_mask"].shape, (2, 2))
        self.assertIn("valid_index", pre_screen)
        self.assertIn("valid_parameter_array", pre_screen)
        for candidate in pre_screen["valid_candidates"]:
            self.assertTrue(candidate["filter_enabled"])
            self.assertEqual(candidate["selection_mode"], "filtered")
            self.assertTrue(candidate["filter_passed"])
            self.assertLessEqual(candidate["n_peak"], candidate["n_max"])
            self.assertLessEqual(candidate["n_residual"], candidate["n_th"])

    def test_filtered_mode_keeps_photon_limits_as_hard_constraints(self):
        filter_from_ac_stark = _load_real_pulse_filter_from_ac_stark()
        readout_frequency = 5.99625e9
        exper_config = SimpleNamespace(
            Readout_data=SimpleNamespace(
                R_amp={"q1": 0.01},
                R_F={"q1": readout_frequency},
                pulse_type={"q1": "Square"},
            )
        )
        anal_config = SimpleNamespace(
            Readout_data=SimpleNamespace(
                ac_Stark={
                    "q1": {
                        "Square": {
                            "kc": 1.43e6,
                            "ki": 0.074e6,
                            "X_eff": 1.3709e6,
                            "f_eff_bare": readout_frequency,
                            "photon_number_per_R_amp2": 1.0,
                        }
                    }
                }
            )
        )

        result = filter_from_ac_stark(
            q="q1",
            R_amp_list=[0.001, 0.01],
            T_op_list=[30e-9, 50e-9],
            pulse_type="Square",
            pulse_shape_info={},
            n_max=1e-12,
            n_th=1e-12,
            time_step=1e-9,
            duration_step=1e-9,
            exper_config=exper_config,
            anal_config=anal_config,
            filter_enabled=True,
        )

        pre_screen = result["pre_screen_result"]
        self.assertEqual(len(pre_screen["valid_candidates"]), 0)
        self.assertEqual(len(pre_screen["rejected_candidates"]), 4)
        self.assertFalse(pre_screen["valid_mask"].any())
        self.assertIsNone(result["selected_pulse_spec"])


class TestSelectedPulseStepThreeIntegration(unittest.TestCase):
    @staticmethod
    def _valid_spec():
        return {
            "q": "q1",
            "R_amp": 0.1,
            "R_pulse_time": 341e-9,
            "ringdown": 159e-9,
            "pulse_type": "Gaussian",
            "pulse_shape_info": {},
            "T_op": 500e-9,
            "status": "valid",
            "can_use": True,
            "calibration_source": "photon_number_per_R_amp2",
            "calibration_pulse_type": "Smooth_Square",
        }

    def test_step_three_adapter_is_explicitly_available(self):
        source = READOUT_OPTIMIZATION.read_text(encoding="utf-8")
        self.assertIn(
            "def Readout_pulse_shaping_from_selected_pulse_spec(",
            source,
        )

    def test_readout_pulse_shaping_cell_uses_the_selected_spec_adapter(self):
        source = READOUT_OPTIMIZATION.read_text(encoding="utf-8")
        cell_start = source.index("#%% Readout_pulse_shaping")
        cell_end = source.index("#%% Plot data: Readout_pulse_shaping", cell_start)
        cell_source = source[cell_start:cell_end]

        self.assertIn("pulse_shaping_run = True", cell_source)
        self.assertIn(
            'pulse_shaping_pi_pulse_delay_time = selected_pulse_spec["T_op"]',
            cell_source,
        )
        self.assertIn(
            "Readout_pulse_shaping_from_selected_pulse_spec(\n    selected_pulse_spec,",
            cell_source,
        )
        execution_source = cell_source[cell_source.index("pulse_shaping_run = True"):]
        self.assertNotIn("Stark_amp=", execution_source)
        self.assertNotIn("Stark_Du=", execution_source)
        self.assertNotIn("ring_down=", execution_source)
        for summary_field in (
            "R_pulse_time [ns]",
            "ringdown [ns]",
            "T_op [ns]",
            "xyf_LO",
            "delay_points",
            "Active_reset",
        ):
            self.assertIn(summary_field, cell_source)

    def test_readout_pulse_workflow_cells_are_contiguous_and_ordered(self):
        source = READOUT_OPTIMIZATION.read_text(encoding="utf-8")
        step_two = source.index("#%% Step 2: Readout pulse filter")
        measurement = source.index("#%% Readout_pulse_shaping")
        plot = source.index("#%% Plot data: Readout_pulse_shaping")
        self.assertIn("#%% Step 4: Readout photon validation", source)
        step_four = source.index("#%% Step 4: Readout photon validation")

        self.assertLess(step_two, measurement)
        self.assertLess(measurement, plot)
        self.assertLess(plot, step_four)
        measurement_cell = source[measurement:plot]
        self.assertIn("def Readout_pulse_shaping_from_selected_pulse_spec(", measurement_cell)
        self.assertIn("def Readout_pulse_shaping(", measurement_cell)
        self.assertIn(
            "Raw_data_rpsh, Process_data_rpsh, id_rpsh = Readout_pulse_shaping_from_selected_pulse_spec(",
            measurement_cell,
        )
        self.assertNotIn("#%% RILB", source[step_two:step_four])

    def test_valid_spec_maps_exactly_to_existing_readout_pulse_shaping_api(self):
        calls = []

        def readout_pulse_shaping(**kwargs):
            calls.append(kwargs)
            return "raw", "processed", "id"

        adapter = _load_selected_pulse_step_three_adapter(readout_pulse_shaping)
        spec = self._valid_spec()
        result = adapter(
            spec,
            xyf_LO=3.2e9,
            xyf_start=3e9,
            xyf_end=3.1e9,
            pi_pulse_delay_time=500e-9,
            delay_step=20e-9,
            run=False,
        )

        self.assertEqual(result, ("raw", "processed", "id"))
        forwarded = calls[0]
        self.assertEqual(forwarded["Stark_amp"], spec["R_amp"])
        self.assertEqual(forwarded["Stark_Du"], spec["R_pulse_time"])
        self.assertEqual(forwarded["ring_down"], spec["ringdown"])
        self.assertEqual(forwarded["Stark_pulse_type"], spec["pulse_type"])
        self.assertEqual(forwarded["Stark_pulse_shape_info"], spec["pulse_shape_info"])
        self.assertEqual(forwarded["q"], spec["q"])
        self.assertEqual(forwarded["delay_step"], 20e-9)
        self.assertIs(forwarded["selected_pulse_spec"], spec)

    def test_direct_spec_is_accepted_and_mapped_exactly_to_step_three(self):
        calls = []
        adapter = _load_selected_pulse_step_three_adapter(
            lambda **kwargs: calls.append(kwargs) or ("raw", "processed", "id")
        )
        spec = self._valid_spec()
        spec.update(
            status="direct",
            selection_mode="direct",
            filter_enabled=False,
            filter_passed=None,
        )

        adapter(spec, xyf_LO=3.2e9, run=False)

        self.assertEqual(len(calls), 1)
        self.assertEqual(calls[0]["Stark_amp"], spec["R_amp"])
        self.assertEqual(calls[0]["Stark_Du"], spec["R_pulse_time"])
        self.assertEqual(calls[0]["ring_down"], spec["ringdown"])

    def test_none_or_invalid_spec_is_rejected_before_existing_api_is_called(self):
        calls = []
        adapter = _load_selected_pulse_step_three_adapter(
            lambda **kwargs: calls.append(kwargs)
        )

        with self.assertRaisesRegex(ValueError, "requires a valid selected_pulse_spec"):
            adapter(None, xyf_LO=3.2e9)
        invalid_spec = self._valid_spec()
        invalid_spec.update(can_use=False, status="invalid")
        with self.assertRaisesRegex(ValueError, "can_use"):
            adapter(invalid_spec, xyf_LO=3.2e9)
        self.assertEqual(calls, [])

    def test_inconsistent_operation_time_is_rejected_before_existing_api_is_called(self):
        calls = []
        adapter = _load_selected_pulse_step_three_adapter(
            lambda **kwargs: calls.append(kwargs)
        )
        inconsistent_spec = self._valid_spec()
        inconsistent_spec["ringdown"] = 100e-9

        with self.assertRaisesRegex(ValueError, "R_pulse_time \+ ringdown must equal T_op"):
            adapter(inconsistent_spec, xyf_LO=3.2e9)
        self.assertEqual(calls, [])

    def test_run_false_previews_without_setting_lo_or_executing_measurement(self):
        readout_pulse_shaping_source = ast.get_source_segment(
            READOUT_OPTIMIZATION.read_text(encoding="utf-8"),
            _find_function(_source_tree(READOUT_OPTIMIZATION), "Readout_pulse_shaping"),
        )
        self.assertNotIn(
            "f01_samples[:n_s]",
            readout_pulse_shaping_source,
        )
        lo_calls = []
        preview_calls = []
        exper_config = SimpleNamespace(
            device=object(),
            XY_data=SimpleNamespace(pi_01_Du={"q1": 20e-9}),
        )
        readout_pulse_shaping = _load_readout_pulse_shaping(
            {
                "np": np,
                "Exper_config": exper_config,
                "Readout_pulse_shaping_sche": object(),
                "ManualParameter": lambda name: name,
                "set_LO_frequency": lambda *args, **kwargs: lo_calls.append((args, kwargs)),
                "pulse_preview": lambda *args: preview_calls.append(args),
            }
        )

        result = readout_pulse_shaping(
            Stark_amp=0.1,
            Stark_Du=341e-9,
            ring_down=159e-9,
            xyf_LO=3.2e9,
            xyf_start=3e9,
            xyf_end=3.1e9,
            pi_pulse_delay_time=500e-9,
            delay_step=20e-9,
            f_points=3,
            run=False,
            q="q1",
        )

        self.assertEqual(result, (None, None, None))
        self.assertEqual(lo_calls, [])
        self.assertEqual(len(preview_calls), 1)

    def test_delay_step_derives_the_expected_point_count(self):
        resolve_delay_grid = _load_readout_pulse_shaping_delay_grid_resolver()
        for delay_step, expected_points in ((20e-9, 26), (4e-9, 126)):
            with self.subTest(delay_step=delay_step):
                resolved_step, resolved_points = resolve_delay_grid(
                    500e-9,
                    delay_step=delay_step,
                    pre_meas_time=100e-9,
                )
                self.assertEqual(resolved_step, delay_step)
                self.assertEqual(resolved_points, expected_points)

    def test_legacy_delay_points_remain_supported_when_delay_step_is_absent(self):
        resolve_delay_grid = _load_readout_pulse_shaping_delay_grid_resolver()
        resolved_step, resolved_points = resolve_delay_grid(
            500e-9,
            delay_points=26,
            pre_meas_time=100e-9,
        )
        self.assertEqual(resolved_step, 20e-9)
        self.assertEqual(resolved_points, 26)

    def test_delay_step_and_legacy_delay_points_must_agree(self):
        resolve_delay_grid = _load_readout_pulse_shaping_delay_grid_resolver()
        with self.assertRaisesRegex(ValueError, "delay_step and delay_points are inconsistent"):
            resolve_delay_grid(
                500e-9,
                delay_step=20e-9,
                delay_points=6,
                pre_meas_time=100e-9,
            )

    def test_invalid_delay_step_is_rejected(self):
        resolve_delay_grid = _load_readout_pulse_shaping_delay_grid_resolver()
        for delay_step, error_text in (
                (5e-9, "not an integer multiple"),
                (12e-9, "not an integer multiple of delay_step"),
                (0.0, "finite and positive"),
                (-4e-9, "finite and positive"),
                (float("nan"), "finite and positive"),
        ):
            with self.subTest(delay_step=delay_step):
                with self.assertRaisesRegex(ValueError, error_text):
                    resolve_delay_grid(
                        500e-9,
                        delay_step=delay_step,
                        pre_meas_time=100e-9,
                    )

    def test_delay_points_less_than_two_is_rejected_clearly(self):
        exper_config = SimpleNamespace(
            device=object(),
            XY_data=SimpleNamespace(pi_01_Du={"q1": 20e-9}),
        )
        readout_pulse_shaping = _load_readout_pulse_shaping(
            {
                "np": np,
                "Exper_config": exper_config,
                "Readout_pulse_shaping_sche": object(),
                "ManualParameter": lambda name: name,
            }
        )

        with self.assertRaisesRegex(ValueError, "delay_points must be an integer"):
            readout_pulse_shaping(
                Stark_amp=0.1,
                Stark_Du=341e-9,
                ring_down=159e-9,
                xyf_LO=3.2e9,
                pi_pulse_delay_time=500e-9,
                delay_points=1,
                run=False,
                q="q1",
            )

    def test_pre_measurement_time_must_use_the_qblox_timing_grid(self):
        exper_config = SimpleNamespace(
            device=object(),
            XY_data=SimpleNamespace(pi_01_Du={"q1": 19e-9}),
        )
        readout_pulse_shaping = _load_readout_pulse_shaping(
            {
                "np": np,
                "Exper_config": exper_config,
                "Readout_pulse_shaping_sche": object(),
                "ManualParameter": lambda name: name,
            }
        )

        with self.assertRaisesRegex(ValueError, "pre_meas_time=95 ns"):
            readout_pulse_shaping(
                Stark_amp=0.1,
                Stark_Du=341e-9,
                ring_down=159e-9,
                xyf_LO=3.2e9,
                pi_pulse_delay_time=500e-9,
                delay_step=20e-9,
                run=False,
                q="q1",
            )

    def test_invalid_delay_grid_is_rejected_before_hardware_access(self):
        lo_calls = []
        measurement_calls = []

        class RawData:
            data_save = {"saved": True}

            def Run(self, **kwargs):
                measurement_calls.append(kwargs)

        exper_config = SimpleNamespace(
            device=object(),
            XY_data=SimpleNamespace(pi_01_Du={"q1": 20e-9}),
            Acquisition_data=SimpleNamespace(IQ_g={"q1": (0.0, 0.0)}),
            get_All_info=lambda q: None,
        )
        readout_pulse_shaping = _load_readout_pulse_shaping(
            {
                "np": np,
                "Exper_config": exper_config,
                "Anal_config": object(),
                "Readout_pulse_shaping_sche": object(),
                "ManualParameter": lambda name: name,
                "meas_ctrl": object(),
                "set_LO_frequency": lambda *args, **kwargs: lo_calls.append((args, kwargs)),
                "Measurement_Master": lambda mission: RawData(),
                "Data_processing": lambda: SimpleNamespace(Contrast_1Q=lambda *args: "processed"),
                "Measurement_Save": lambda *args: "saved",
                "datetime": datetime,
            }
        )

        with self.assertRaisesRegex(ValueError, "Invalid Step-3 delay grid"):
            readout_pulse_shaping(
                Stark_amp=0.1,
                Stark_Du=341e-9,
                ring_down=159e-9,
                xyf_LO=3.2e9,
                xyf_start=3e9,
                xyf_end=3.1e9,
                pi_pulse_delay_time=500e-9,
                delay_step=5e-9,
                f_points=3,
                run=True,
                q="q1",
            )

        self.assertEqual(lo_calls, [])
        self.assertEqual(measurement_calls, [])

    def test_step_three_cell_uses_safe_twenty_ns_delay_spacing(self):
        source = READOUT_OPTIMIZATION.read_text(encoding="utf-8")
        cell_start = source.index("#%% Readout_pulse_shaping")
        cell_end = source.index("#%% Plot data: Readout_pulse_shaping", cell_start)
        cell_source = source[cell_start:cell_end]
        self.assertIn("pulse_shaping_delay_step = 20e-9", cell_source)
        self.assertNotIn("pulse_shaping_delay_points =", cell_source)
        self.assertIn("derived delay_points", cell_source)

    def test_step_three_api_exposes_delay_step(self):
        readout_pulse_shaping = _load_readout_pulse_shaping({"np": np})
        parameters = inspect.signature(readout_pulse_shaping).parameters
        self.assertIn("delay_step", parameters)

    def test_readout_pulse_shaping_schedule_preserves_the_supplied_ringdown(self):
        schedule_tree = _source_tree(ROOT / "Pulse_schedule_library.py")
        schedule = _find_function(schedule_tree, "Readout_pulse_shaping_sche")
        schedule_source = ast.get_source_segment(
            (ROOT / "Pulse_schedule_library.py").read_text(encoding="utf-8"),
            schedule,
        )

        self.assertNotIn("ring_down= Active_reset_buffer_time", schedule_source)
        self.assertIn(
            "Stark_pulse(sched,Stark_amp,Stark_Du,q,spec_pulse,ring_down",
            schedule_source,
        )

    def test_measurement_metadata_records_selected_pulse_provenance(self):
        captured = {}

        class RawData:
            data_save = {"saved": True}

            def Run(self, **kwargs):
                captured["run_kwargs"] = kwargs

        def measurement_master(mission):
            captured["mission"] = mission
            return RawData()

        exper_config = SimpleNamespace(
            device=object(),
            XY_data=SimpleNamespace(pi_01_Du={"q1": 20e-9}),
            Acquisition_data=SimpleNamespace(IQ_g={"q1": (0.0, 0.0)}),
            get_All_info=lambda q: captured.setdefault("info_q", q),
        )
        readout_pulse_shaping = _load_readout_pulse_shaping(
            {
                "np": np,
                "Exper_config": exper_config,
                "Anal_config": object(),
                "Readout_pulse_shaping_sche": object(),
                "ManualParameter": lambda name: name,
                "meas_ctrl": object(),
                "set_LO_frequency": lambda *args, **kwargs: "hardware-configuration",
                "Measurement_Master": measurement_master,
                "Data_processing": lambda: SimpleNamespace(Contrast_1Q=lambda *args: "processed"),
                "Measurement_Save": lambda *args: "saved",
                "datetime": datetime,
            }
        )
        adapter = _load_selected_pulse_step_three_adapter(readout_pulse_shaping)
        spec = self._valid_spec()

        raw_data, processed_data, identifier = adapter(
            spec,
            xyf_LO=3.2e9,
            xyf_start=3e9,
            xyf_end=3.1e9,
            pi_pulse_delay_time=500e-9,
            delay_step=20e-9,
            f_points=3,
            run=True,
        )

        self.assertIsInstance(raw_data, RawData)
        self.assertEqual(processed_data, "processed")
        self.assertIsNone(identifier)
        metadata = captured["mission"]["add_kwargs"]
        self.assertEqual(float(metadata["Stark_amp"]), spec["R_amp"])
        self.assertEqual(float(metadata["Stark_Du"]), spec["R_pulse_time"])
        self.assertEqual(float(metadata["ring_down"]), spec["ringdown"])
        self.assertEqual(metadata["Stark_pulse_type"], spec["pulse_type"])
        self.assertEqual(metadata["Stark_pulse_shape_info"], spec["pulse_shape_info"])
        self.assertEqual(metadata["selected_T_op"], spec["T_op"])
        self.assertEqual(
            metadata["pulse_filter_calibration_source"], spec["calibration_source"]
        )
        self.assertEqual(
            metadata["pulse_filter_calibration_pulse_type"],
            spec["calibration_pulse_type"],
        )
        delay_samples = captured["mission"]["second_samples"]
        positive_delay_samples = delay_samples[delay_samples >= 0]
        np.testing.assert_allclose(positive_delay_samples, np.arange(26)*20e-9)
        self.assertEqual(positive_delay_samples[0], 0.0)
        self.assertEqual(positive_delay_samples[-1], 500e-9)


class TestAcStarkPhotonScale(unittest.TestCase):
    def setUp(self):
        self.convert = _load_ac_stark_photon_converter()

    def test_legacy_total_attenuation_matches_sample_plane_power_model(self):
        hbar = 1.054571800e-34
        readout_frequency = 5.99625e9
        total_attenuation_dB = 103.2
        calibration = {
            "kc": 1.43e6,
            "ki": 0.074e6,
            "X_eff": 1.3709e6,
            "wiring_att": total_attenuation_dB,
        }

        converted = self.convert(calibration, R_F=readout_frequency)

        sample_power_per_R_amp2 = 10 ** (-total_attenuation_dB / 10) / 50
        kc_rad = 2 * np.pi * calibration["kc"]
        legacy_drive_scale = np.sqrt(
            kc_rad
            / 2
            * sample_power_per_R_amp2
            / (hbar * 2 * np.pi * readout_frequency)
        )
        self.assertAlmostEqual(converted["sample_power_per_R_amp2"], sample_power_per_R_amp2)
        self.assertAlmostEqual(converted["drive_scale"], legacy_drive_scale)
        self.assertEqual(converted["calibration_source"], "legacy_wiring_att_total")

    def test_direct_sample_power_wins_over_ambiguous_legacy_attenuation(self):
        sample_power_per_R_amp2 = 8.0e-13
        calibration = {
            "kc": 1.43e6,
            "ki": 0.074e6,
            "X_eff": 1.3709e6,
            "wiring_att": 59.2,
            "sample_power_per_R_amp2": sample_power_per_R_amp2,
        }

        converted = self.convert(calibration, R_F=5.99625e9)

        self.assertEqual(converted["sample_power_per_R_amp2"], sample_power_per_R_amp2)
        self.assertEqual(converted["calibration_source"], "sample_power_per_R_amp2")

    def test_direct_ac_stark_photon_mapping_round_trips_through_midpoint_response(self):
        hbar = 1.054571800e-34
        readout_frequency = 5.99625e9
        calibration = {
            "kc": 1.43e6,
            "ki": 0.074e6,
            "X_eff": 1.3709e6,
            "f_eff_bare": readout_frequency,
            "calibration_readout_frequency": readout_frequency,
            "photon_number_per_R_amp2": 728.2092610602984,
        }
        kc_rad = 2 * np.pi * calibration["kc"]
        kappa_rad = 2 * np.pi * (calibration["kc"] + calibration["ki"])
        shift_rad = 2 * np.pi * calibration["X_eff"]
        response_denominator = (kappa_rad / 2) ** 2 + shift_rad**2
        expected_drive_scale = np.sqrt(
            calibration["photon_number_per_R_amp2"] * response_denominator
        )
        expected_sample_power = (
            expected_drive_scale**2
            * hbar
            * 2
            * np.pi
            * readout_frequency
            / (kc_rad / 2)
        )
        calibration.update(
            drive_scale=expected_drive_scale,
            sample_power_per_R_amp2=expected_sample_power,
        )

        converted = self.convert(calibration, R_F=readout_frequency)

        round_trip_photons = converted["drive_scale"] ** 2 / response_denominator
        np.testing.assert_allclose(
            round_trip_photons,
            calibration["photon_number_per_R_amp2"],
            rtol=1e-12,
        )
        self.assertEqual(converted["calibration_source"], "photon_number_per_R_amp2")

    def test_inconsistent_derived_scale_is_rejected_when_direct_mapping_exists(self):
        calibration = {
            "kc": 1.43e6,
            "ki": 0.074e6,
            "X_eff": 1.3709e6,
            "f_eff_bare": 5.99625e9,
            "calibration_readout_frequency": 5.99625e9,
            "photon_number_per_R_amp2": 728.2092610602984,
            "sample_power_per_R_amp2": 2.447506017880117e-08,
            "drive_scale": 183796244359.88422,
        }

        with self.assertRaisesRegex(
            ValueError,
            "photon_number_per_R_amp2.*inconsistent.*sample_power_per_R_amp2",
        ):
            self.convert(calibration, R_F=5.99625e9)

    def test_ac_stark_fit_exports_unambiguous_scale_metadata(self):
        source = VISUALIZED_LIBRARY.read_text(encoding="utf-8")
        fit_plot = _find_function(_source_tree(VISUALIZED_LIBRARY), "Ac_Stark_shift_fit_plot")
        fit_source = ast.get_source_segment(source, fit_plot)

        for field in (
            "total_attenuation_dB",
            "fixed_path_attenuation_dB",
            "output_attenuation_dB",
            "calibration_readout_frequency",
            "calibration_resonator_frequency",
            "photon_number_definition",
            "photon_number_per_R_amp2",
            "response_per_drive2",
            "photon_flux_per_R_amp2",
            "sample_power_per_R_amp2",
            "drive_scale",
        ):
            self.assertIn(field, fit_source)

    def test_fit_derived_scale_matches_known_sample_plane_power(self):
        hbar = 1.054571800e-34
        readout_frequency = 5.99625e9
        kc_hz = 1.43e6
        ki_hz = 0.074e6
        dispersive_shift_hz = 1.3709e6
        sample_power_per_R_amp2 = 8.0e-13
        kc_rad = 2 * np.pi * kc_hz
        kappa_rad = 2 * np.pi * (kc_hz + ki_hz)
        shift_rad = 2 * np.pi * dispersive_shift_hz
        expected_drive_scale = np.sqrt(
            kc_rad
            / 2
            * sample_power_per_R_amp2
            / (hbar * 2 * np.pi * readout_frequency)
        )
        photon_number_per_R_amp2 = expected_drive_scale**2 / (
            (kappa_rad / 2) ** 2 + shift_rad**2
        )
        coefficient = 50 * photon_number_per_R_amp2
        results = SimpleNamespace(
            data_vars={"fitting": np.asarray([3.0e9, 2.99e9]), "data": np.asarray([3.0e9, 2.99e9])},
            coords={"P": np.asarray([1e-8, 2e-8]), "para_fit": np.asarray([1e-8, 2e-8])},
            attrs={"fa_0": 3.01e9, "coeff": coefficient},
        )
        factors = {
            "circuit_scheme": "Notch_type",
            "kc": kc_hz,
            "ki": ki_hz,
            "X_eff": dispersive_shift_hz,
            "f_eff_bare": readout_frequency,
            "R_F": readout_frequency,
        }

        with contextlib.redirect_stdout(io.StringIO()):
            figures = _load_ac_stark_fit_plot()(results, factors, 9, 44)
        ac_info = figures[2]

        np.testing.assert_allclose(
            ac_info["sample_power_per_R_amp2"], sample_power_per_R_amp2, rtol=1e-12
        )
        np.testing.assert_allclose(ac_info["drive_scale"], expected_drive_scale, rtol=1e-12)
        self.assertAlmostEqual(
            ac_info["total_attenuation_dB"],
            -10 * np.log10(50 * sample_power_per_R_amp2),
        )
        plt.close(figures[0])
        plt.close(figures[1])

    def test_fit_rejects_mismatched_midpoint_frequency_metadata(self):
        results = SimpleNamespace(
            data_vars={"fitting": np.asarray([3.0e9]), "data": np.asarray([3.0e9])},
            coords={"P": np.asarray([1e-8]), "para_fit": np.asarray([1e-8])},
            attrs={"fa_0": 3.01e9, "coeff": 50 * 728.0},
        )
        factors = {
            "circuit_scheme": "Notch_type",
            "kc": 1.43e6,
            "ki": 0.074e6,
            "X_eff": 1.3709e6,
            "f_eff_bare": 5.99625e9,
            "R_F": 4.91225e9,
        }

        with self.assertRaisesRegex(ValueError, "f_eff_bare.*R_F.*midpoint"):
            _load_ac_stark_fit_plot()(results, factors, 9, 36)

    def test_ac_stark_cell_uses_actual_readout_clock_as_midpoint_reference(self):
        source = READOUT_OPTIMIZATION.read_text(encoding="utf-8")
        ac_stark_plot_cell = source.split("#%% Plot data: Ac_stark_shift", 1)[1].split(
            "#%% Update ac-Stark shift function parameters", 1
        )[0]

        self.assertIn("f_eff_bare=Exper_config.Readout_data.R_F[q]", ac_stark_plot_cell)
        self.assertNotIn("f_eff_bare=5.99625*1e9", ac_stark_plot_cell)


class TestSelectedPulseStepFourValidation(unittest.TestCase):
    @staticmethod
    def _spec():
        return {
            "q": "q1",
            "R_amp": 0.1,
            "R_pulse_time": 341e-9,
            "ringdown": 159e-9,
            "T_op": 500e-9,
            "pulse_type": "Gaussian",
            "pulse_shape_info": {},
        }

    @staticmethod
    def _simulation():
        return {
            "R_amp": 0.1,
            "R_pulse_time": 341e-9,
            "trajectory": {
                "time": np.asarray([0.0, 341e-9, 500e-9]),
                "envelope": np.asarray([0.0, 0.1, 0.0]),
                "n_g": np.asarray([0.0, 2.0, 0.2]),
                "n_e": np.asarray([0.0, 1.8, 0.1]),
            },
        }

    @staticmethod
    def _raw_data():
        return SimpleNamespace(
            second_samples=np.asarray([0.0, 341e-9, 500e-9]),
            add_kwargs={
                "Stark_amp": "1.000000E-01",
                "Stark_Du": "3.410000E-07",
                "ring_down": "1.590000E-07",
                "Stark_pulse_type": "Gaussian",
                "Stark_pulse_shape_info": {},
            },
        )

    @staticmethod
    def _experiment():
        return {
            "time": np.asarray([0.0, 341e-9, 500e-9]),
            "n_g": np.asarray([0.0, 1.9, 0.25]),
        }

    def test_uses_the_selected_simulation_and_spec_timing_without_constraints(self):
        prepare = _load_selected_pulse_step_four_validation()
        spec = self._spec()
        simulation = self._simulation()

        validation = prepare(
            spec,
            simulation,
            self._raw_data(),
            {"data_fit": [object()]},
            self._experiment(),
        )

        self.assertIs(validation["simulation_result"], simulation)
        self.assertEqual(validation["photon_simulation_args"]["T0"], spec["T_op"])
        self.assertIsNone(validation["photon_simulation_args"]["n_max"])
        self.assertIsNone(validation["photon_simulation_args"]["n_th"])
        self.assertEqual(
            validation["metadata_validation"]["verified_fields"],
            ["Stark_amp", "Stark_Du", "ring_down", "Stark_pulse_type", "Stark_pulse_shape_info"],
        )

    def test_missing_required_step_four_inputs_fail_clearly(self):
        prepare = _load_selected_pulse_step_four_validation()
        valid_args = [
            self._spec(),
            self._simulation(),
            self._raw_data(),
            {"data_fit": [object()]},
            self._experiment(),
        ]
        for index, name in ((0, "selected_pulse_spec"), (1, "selected_pulse_simulation"), (3, "result_rpsh")):
            arguments = list(valid_args)
            arguments[index] = None
            with self.assertRaisesRegex(RuntimeError, name):
                prepare(*arguments)

    def test_mismatched_recorded_pulse_metadata_is_rejected(self):
        prepare = _load_selected_pulse_step_four_validation()
        raw_data = self._raw_data()
        raw_data.add_kwargs["Stark_Du"] = "3.400000E-07"

        with self.assertRaisesRegex(ValueError, "Stark_Du"):
            prepare(
                self._spec(),
                self._simulation(),
                raw_data,
                {"data_fit": [object()]},
                self._experiment(),
            )

    def test_mismatched_recorded_qubit_is_rejected_when_available(self):
        prepare = _load_selected_pulse_step_four_validation()
        raw_data = self._raw_data()
        raw_data.meas_q = "q0"

        with self.assertRaisesRegex(ValueError, "meas_q"):
            prepare(
                self._spec(),
                self._simulation(),
                raw_data,
                {"data_fit": [object()]},
                self._experiment(),
            )


class TestReadoutPhotonValidationComposition(unittest.TestCase):
    def test_step_two_exposes_direct_and_filtered_modes_without_measurement_execution(self):
        source = READOUT_OPTIMIZATION.read_text(encoding="utf-8")
        step_two_source = source.split("#%% Step 2: Readout pulse filter", 1)[1].split(
            "#%% Readout_pulse_shaping", 1
        )[0]

        execution_start = step_two_source.index("if not pulse_filter_enabled:")
        user_parameters = (
            "pulse_filter_enabled",
            "pulse_filter_q",
            "pulse_filter_pulse_type",
            "pulse_filter_pulse_shape_info",
            "pulse_filter_time_step",
            "pulse_filter_calibration_pulse_type",
            "pulse_filter_R_amp",
            "pulse_filter_R_pulse_time",
            "pulse_filter_ringdown",
            "pulse_filter_R_amp_list",
            "pulse_filter_T_op_list",
            "pulse_filter_n_max",
            "pulse_filter_n_th",
            "pulse_filter_duration_step",
        )
        for name in user_parameters:
            assignments = [
                offset
                for offset, line in enumerate(step_two_source.splitlines(True))
                if line.lstrip().startswith(name + " =")
            ]
            self.assertEqual(assignments, [min(assignments)], msg=name)
            self.assertLess(
                sum(len(line) for line in step_two_source.splitlines(True)[: assignments[0]]),
                execution_start,
                msg=name,
            )
        execution_source = step_two_source[execution_start:]
        for name in user_parameters:
            self.assertNotIn(name + " =", execution_source)
        self.assertIn("filter_enabled=False", step_two_source)
        self.assertIn("Visualize().Readout_photon_simulation(", step_two_source)
        self.assertIn("pulse_filter_R_amp_list", step_two_source)
        self.assertIn("pulse_filter_T_op_list", step_two_source)
        self.assertIn("filter_enabled=True", step_two_source)
        self.assertNotIn("Readout_pulse_shape_full_optimization(", step_two_source)
        self.assertNotIn("Readout_pulse_shaping(", step_two_source)
        self.assertNotIn(".Run(", step_two_source)

    def test_step_two_pulse_filter_is_analysis_only_and_uses_stored_calibration(self):
        source = READOUT_OPTIMIZATION.read_text(encoding="utf-8")
        step_two_source = source.split("#%% Step 2: Readout pulse filter", 1)[1].split(
            "#%% Readout_pulse_shaping", 1
        )[0]

        self.assertIn("Readout_pulse_filter_from_ac_stark(", step_two_source)
        self.assertIn("pulse_filter_R_amp = None", step_two_source)
        self.assertIn("pulse_filter_calibration_pulse_type = None", step_two_source)
        self.assertIn("selected_pulse_spec", step_two_source)
        self.assertIn("selected_pulse_simulation", step_two_source)
        self.assertNotIn("Readout_pulse_shape_full_optimization(", step_two_source)
        self.assertNotIn("Readout_pulse_shaping(", step_two_source)
        self.assertNotIn(".Run(", step_two_source)

    def test_validation_cell_reuses_selected_simulation_without_recomputing_it(self):
        source = READOUT_OPTIMIZATION.read_text(encoding="utf-8")
        validation_source = source.split(
            "#%% Step 4: Readout photon validation", 1
        )[1].split("#%% QND_fidelity", 1)[0]

        self.assertIn("# User parameters", validation_source)
        self.assertIn("# Validation / execution", validation_source)
        self.assertIn("Save_figure = True", validation_source)
        self.assertIn("selected_pulse_spec", validation_source)
        self.assertIn("selected_pulse_simulation", validation_source)
        self.assertIn("readout_photon_validation_from_selected_pulse(", validation_source)
        self.assertIn("Readout_pulse_shaping_photon_number(", validation_source)
        self.assertIn("Visualize().Readout_photon_validation(", validation_source)
        self.assertIn("show_constraints=False", validation_source)
        self.assertIn("readout_pulse_waveform_comparison_data(", validation_source)
        self.assertIn("selected_pulse_spec['pulse_type']", validation_source)
        self.assertIn("selected_pulse_spec['pulse_shape_info']", validation_source)
        self.assertIn("Visualize().Readout_photon_validation_waveform(", validation_source)
        self.assertNotIn("Readout_pulse_shape_photon_filter(", validation_source)
        self.assertNotIn("Readout_pulse_filter_from_ac_stark(", validation_source)
        self.assertNotIn("resolve_readout_pulse_shaping_photon_calibration", validation_source)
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

    def test_waveform_visualizer_delegates_plot_and_uses_standard_optional_save(self):
        plot_calls = []
        visualize = _load_waveform_comparison_visualizer(plot_calls)
        comparison = {"actual_pulse_type": "Gaussian"}

        visualize(object(), comparison, True, "graphs/", "run-id")

        self.assertEqual(plot_calls[0][0], comparison)
        save_args, save_kwargs = plot_calls[0][1].savefig_calls[0]
        self.assertEqual(save_args[0], "graphs/Readout_pulse_validation_waveform_run-id.png")
        self.assertEqual(save_kwargs["dpi"], 1000)


class TestReadoutPulseWaveformComparison(unittest.TestCase):
    def test_comparison_uses_schedule_metadata_and_exact_simulation_envelope(self):
        comparison_data = _load_waveform_comparison_data()
        simulation_envelope = np.asarray([0.0, 0.25, 0.75, 0.0])
        simulation_time = np.asarray([0.0, 1e-9, 2e-9, 3e-9])
        simulation_result = {
            "trajectory": {"time": simulation_time, "envelope": simulation_envelope}
        }
        shape_info = {"beta": 3, "tau_edge": 1e-9}

        comparison = comparison_data(
            simulation_result,
            Stark_amp=0.4,
            Stark_Du=3e-9,
            actual_pulse_type="Smooth_Square",
            actual_pulse_shape_info=shape_info,
            sample_time=1e-9,
        )

        self.assertEqual(comparison["actual_pulse_type"], "Smooth_Square")
        self.assertEqual(comparison["actual_pulse_shape_info"], shape_info)
        self.assertEqual(comparison["Stark_amp"], 0.4)
        self.assertEqual(comparison["Stark_Du"], 3e-9)
        np.testing.assert_array_equal(comparison["simulation_time"], simulation_time)
        np.testing.assert_array_equal(comparison["simulation_envelope"], simulation_envelope)
        self.assertEqual(comparison["actual_time"].size, 3)
        self.assertGreater(comparison["actual_envelope"][1], comparison["actual_envelope"][0])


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

    def test_direct_simulation_plot_hides_filter_constraint_guides(self):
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

        original_show = plt.show
        plt.show = lambda: None
        try:
            figure, axis = plot(simulation_result, photon_args, show_constraints=False)
        finally:
            plt.show = original_show

        labels = [line.get_label() for line in axis.lines]
        self.assertNotIn(r"$n_{\rm max}$", labels)
        self.assertNotIn(r"$n_{\rm th}$", labels)
        self.assertIn(r"Simulation: $n_g(t)$", labels)
        self.assertIn(r"Simulation: $n_e(t)$", labels)
        plt.close(figure)


if __name__ == "__main__":
    unittest.main()
