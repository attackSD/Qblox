"""Offline regression tests for Readout_pulse_shaping waveform selection.

The source modules import the laboratory Quantify stack, so this test extracts
only the pure resolver and the schedule function, then supplies local stubs.
It never imports the measurement program or contacts hardware.
"""

import ast
from pathlib import Path
from types import SimpleNamespace
import unittest

import numpy as np


ROOT = Path(__file__).resolve().parent
PULSE_LIBRARY = ROOT / "Pulse_schedule_library.py"
READOUT_OPTIMIZATION = ROOT / "Readout_optimization.py"


def _source_tree(path):
    return ast.parse(path.read_text(encoding="utf-8"), filename=str(path))


def _find_function(tree, name):
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == name:
            return node
    raise AssertionError(f"Function {name!r} was not found.")


def _load_resolver():
    tree = _source_tree(PULSE_LIBRARY)
    resolver = _find_function(tree, "resolve_stark_pulse_shape")
    constants = [
        node
        for node in tree.body
        if isinstance(node, ast.Assign)
        and any(
            isinstance(target, ast.Name) and target.id == "_STARK_PULSE_TYPES"
            for target in node.targets
        )
    ]
    namespace = {}
    exec(compile(ast.Module(body=constants + [resolver], type_ignores=[]), str(PULSE_LIBRARY), "exec"), namespace)
    return namespace["resolve_stark_pulse_shape"]


def _load_smooth_square_pulse():
    tree = _source_tree(PULSE_LIBRARY)
    smooth_square = _find_function(tree, "Smooth_square_pulse")
    namespace = {
        "np": np,
        "NumericalPulse": lambda **kwargs: kwargs,
    }
    exec(compile(ast.Module(body=[smooth_square], type_ignores=[]), str(PULSE_LIBRARY), "exec"), namespace)
    return namespace["Smooth_square_pulse"]


def _load_readout(legacy_calls, compact_calls):
    tree = _source_tree(PULSE_LIBRARY)
    readout = _find_function(tree, "Readout")

    def legacy_smooth_square(*args, **kwargs):
        legacy_calls.append({"args": args, **kwargs})
        return {"kind": "legacy_smooth_square"}

    def compact_smooth_square(*args, **kwargs):
        compact_calls.append({"args": args, **kwargs})
        return {"kind": "compact_smooth_square"}

    namespace = {
        "SquarePulse": lambda **kwargs: {"kind": "square", **kwargs},
        "GaussPulse": lambda **kwargs: {"kind": "gaussian", **kwargs},
        "DRACHMA_two_state": lambda *args, **kwargs: {"kind": "drachma"},
        "Smooth_square_pulse": legacy_smooth_square,
        "add_Smooth_square_pulse": compact_smooth_square,
    }
    exec(compile(ast.Module(body=[readout], type_ignores=[]), str(PULSE_LIBRARY), "exec"), namespace)
    return namespace["Readout"]


class TestStarkPulseShapeResolver(unittest.TestCase):
    def setUp(self):
        self.resolve_stark_pulse_shape = _load_resolver()

    def test_override_uses_requested_waveform_and_info(self):
        pulse_type, shape_info = self.resolve_stark_pulse_shape(
            default_pulse_type="Smooth_Square",
            default_shape_info={"configured": True},
            requested_pulse_type="Gaussian",
            requested_shape_info={"sigma": 8e-9},
        )

        self.assertEqual(pulse_type, "Gaussian")
        self.assertEqual(shape_info, {"sigma": 8e-9})

    def test_none_override_keeps_configured_waveform(self):
        pulse_type, shape_info = self.resolve_stark_pulse_shape(
            default_pulse_type="Smooth_Square",
            default_shape_info={"configured": True},
            requested_pulse_type=None,
            requested_shape_info=None,
        )

        self.assertEqual(pulse_type, "Smooth_Square")
        self.assertEqual(shape_info, {"configured": True})

    def test_invalid_waveform_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "Unsupported Stark pulse type"):
            self.resolve_stark_pulse_shape("Smooth_Square", {}, "Triangle", {})

    def test_drachma_requires_existing_shape_parameters(self):
        with self.assertRaisesRegex(ValueError, "requires 'kl' and 'X_eff'"):
            self.resolve_stark_pulse_shape("Smooth_Square", {}, "DRACHMA", {})


class TestSmoothSquareShapeInfo(unittest.TestCase):
    def test_beta_and_tau_edge_change_the_smooth_square_samples(self):
        smooth_square_pulse = _load_smooth_square_pulse()
        default_pulse = smooth_square_pulse(amp=1.0, Du=40e-9, port="q1:res", clock="q1.ro")
        custom_pulse = smooth_square_pulse(
            amp=1.0,
            Du=40e-9,
            port="q1:res",
            clock="q1.ro",
            beta=2.0,
            tau_edge=4e-9,
        )

        self.assertFalse(np.allclose(default_pulse["samples"], custom_pulse["samples"]))


class TestReadoutWaveformCompaction(unittest.TestCase):
    def test_compact_smooth_square_is_opt_in_and_keeps_shape_info(self):
        legacy_calls = []
        compact_calls = []
        readout = _load_readout(legacy_calls, compact_calls)
        schedule = _FakeSchedule("test")
        shape_info = {"beta": 5, "tau_edge": 8e-9}
        readout(schedule, "q1", {"q1": 0.1}, {"q1": 15e-6}, pulse_shape_info=shape_info)
        readout(
            schedule,
            "q1",
            {"q1": 0.1},
            {"q1": 15e-6},
            pulse_shape_info=shape_info,
            compact_smooth_square=True,
        )

        self.assertEqual(len(legacy_calls), 1)
        self.assertEqual(len(compact_calls), 1)
        self.assertEqual(compact_calls[0]["pulse_shape_info"], shape_info)


class _FakeSchedule:
    def __init__(self, name, repetitions=1):
        self.name = name
        self.repetitions = repetitions
        self.operations = []
        self.resources = []

    def add(self, operation, **kwargs):
        record = {"operation": operation, **kwargs}
        self.operations.append(record)
        return record

    def add_resource(self, resource):
        self.resources.append(resource)


def _test_config():
    return SimpleNamespace(
        XY_data=SimpleNamespace(
            pi_01_amp={"q1": 0.7},
            pi_01_Du={"q1": 180e-9},
            pulse_type={"q1": "Gaussian"},
            pulse_shape_info={"q1": {}},
        ),
        Readout_data=SimpleNamespace(
            R_amp={"q1": 0.1},
            R_duration={"q1": 15e-6},
            R_integration={"q1": 15e-6},
            R_inte_delay={"q1": 240e-9},
            pulse_type={"q1": "Smooth_Square"},
            pulse_shape_info={"q1": {"configured": True}},
        ),
    )


def _load_schedule(readout_calls, stark_calls):
    tree = _source_tree(PULSE_LIBRARY)
    schedule_function = _find_function(tree, "Readout_pulse_shaping_sche")

    def readout_stub(schedule, q, r_amp, r_duration, **kwargs):
        readout_calls.append({"q": q, "R_amp": r_amp, "R_duration": r_duration, **kwargs})
        return {"kind": "readout"}

    def stark_stub(schedule, amp, duration, q, reference, free_duration, **kwargs):
        stark_calls.append(
            {
                "q": q,
                "amp": amp,
                "duration": duration,
                "reference": reference,
                "free_duration": free_duration,
                **kwargs,
            }
        )
        return {"kind": "stark"}

    namespace = {
        "np": np,
        "Schedule": _FakeSchedule,
        "ClockResource": lambda name, freq: {"kind": "clock", "name": name, "freq": freq},
        "SetClockFrequency": lambda **kwargs: {"kind": "set_clock", **kwargs},
        "Reset": lambda q: {"kind": "reset", "q": q},
        "IdlePulse": lambda duration: {"kind": "idle", "duration": duration},
        "ConditionalReset": lambda *args, **kwargs: {"kind": "conditional_reset"},
        "Readout": readout_stub,
        "Stark_pulse": stark_stub,
        "X_pi_p": lambda *args, **kwargs: {"kind": "x_pi"},
        "Integration": lambda *args, **kwargs: {"kind": "integration"},
        "resolve_stark_pulse_shape": _load_resolver(),
    }
    exec(compile(ast.Module(body=[schedule_function], type_ignores=[]), str(PULSE_LIBRARY), "exec"), namespace)
    return namespace["Readout_pulse_shaping_sche"]


class TestReadoutPulseShapingSchedule(unittest.TestCase):
    def _run_schedule(self, **overrides):
        self.readout_calls = []
        self.stark_calls = []
        schedule_function = _load_schedule(self.readout_calls, self.stark_calls)
        arguments = dict(
            pi_pulse_delay=0.0,
            Stark_amp=0.1,
            Stark_Du=1e-6,
            ring_down=1e-6,
            frequencies=np.asarray([3.05e9]),
            q="q1",
            Exper_config_input=_test_config(),
            Active_reset=False,
            Active_reset_buffer_time=1e-6,
        )
        arguments.update(overrides)
        return schedule_function(**arguments)

    def test_override_changes_only_leading_stark_pulse(self):
        self._run_schedule(
            Stark_pulse_type="Gaussian",
            Stark_pulse_shape_info={"sigma": 8e-9},
        )

        self.assertEqual(self.stark_calls[0]["pulse_type"], "Gaussian")
        self.assertEqual(self.stark_calls[0]["pulse_shape_info"], {"sigma": 8e-9})
        self.assertEqual(self.readout_calls[0]["pulse_type"], "Smooth_Square")
        self.assertEqual(self.readout_calls[0]["pulse_shape_info"], {"configured": True})
        self.assertTrue(self.readout_calls[0]["compact_smooth_square"])

    def test_omitted_override_keeps_configured_waveform_for_both(self):
        self._run_schedule()

        self.assertEqual(self.stark_calls[0]["pulse_type"], "Smooth_Square")
        self.assertEqual(self.stark_calls[0]["pulse_shape_info"], {"configured": True})
        self.assertEqual(self.readout_calls[0]["pulse_type"], "Smooth_Square")
        self.assertEqual(self.readout_calls[0]["pulse_shape_info"], {"configured": True})
        self.assertTrue(self.readout_calls[0]["compact_smooth_square"])

    def test_negative_pi_delay_adds_a_timing_guard(self):
        schedule = self._run_schedule(pi_pulse_delay=-900e-9)
        idle_durations = [
            record["operation"]["duration"]
            for record in schedule.operations
            if record["operation"].get("kind") == "idle"
        ]

        self.assertTrue(any(np.isclose(duration, 900e-9) for duration in idle_durations))


class TestReadoutPulseShapingWrapper(unittest.TestCase):
    def test_wrapper_exposes_and_forwards_target_waveform_arguments(self):
        source = READOUT_OPTIMIZATION.read_text(encoding="utf-8")
        tree = ast.parse(source, filename=str(READOUT_OPTIMIZATION))
        wrapper = _find_function(tree, "Readout_pulse_shaping")
        parameter_names = [argument.arg for argument in wrapper.args.args]
        wrapper_source = ast.get_source_segment(source, wrapper)

        self.assertIn("Stark_pulse_type", parameter_names)
        self.assertIn("Stark_pulse_shape_info", parameter_names)
        self.assertGreaterEqual(wrapper_source.count("Stark_pulse_type"), 3)
        self.assertGreaterEqual(wrapper_source.count("Stark_pulse_shape_info"), 3)


if __name__ == "__main__":
    unittest.main()
