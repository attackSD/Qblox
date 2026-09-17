#%%
from tqdm import tqdm
from Hardware_setting import*
from Fit_library import*
from Pulse_schedule_library import*
from Visualized_library import*
from Parameter_Space import*
import Save
from typing import Any
import numpy as np
#%% Readout photon pre-screen

def _require_positive(name: str, value: Any) -> float:
    value = float(value)
    if not np.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be a finite positive number; got {value!r}.")
    return value


def _to_angular_rate(value: Any, frequency_unit: str, name: str) -> float:
    value = _require_positive(name, value) if name == "kappa" else float(value)
    if not np.isfinite(value):
        raise ValueError(f"{name} must be finite; got {value!r}.")

    unit = frequency_unit.lower().replace(" ", "")
    if unit in {"rad/s", "radian/s", "radians/s"}:
        return value
    if unit in {"hz", "1/s", "s^-1"}:
        return 2 * np.pi * value
    raise ValueError("frequency_unit must be either 'rad/s' or 'Hz'.")


def _smooth_square_envelope(
    time: np.ndarray,
    amplitude: float,
    pulse_duration: float,
    beta: float,
    tau_edge: float,
) -> np.ndarray:
    """Reproduce the Smooth_Square window used by the optimization schedule."""
    if pulse_duration <= 2 * tau_edge:
        raise ValueError(
            "Smooth_Square requires pulse_duration > 2 * tau_edge. "
            "Reduce tau_edge or remove this candidate from the scan."
        )

    envelope = np.zeros_like(time, dtype=float)
    in_pulse = (time >= 0) & (time < pulse_duration)
    t = time[in_pulse]
    rise = t < tau_edge
    fall = t > (pulse_duration - tau_edge)
    flat = ~(rise | fall)

    values = np.empty_like(t)
    values[rise] = 0.5 * amplitude * (1 - np.cos(np.pi * t[rise] / tau_edge))
    values[flat] = amplitude
    values[fall] = 0.5 * amplitude * (
        1 + np.cos(np.pi * (t[fall] - (pulse_duration - tau_edge)) / tau_edge)
    )

    # ``beta`` is kept in the public arguments for compatibility with the
    # existing schedule.  The current schedule's Smooth_Square branch does
    # not use it either.
    del beta
    envelope[in_pulse] = values
    return envelope


def readout_drive_envelope(
    time: np.ndarray,
    amplitude: float,
    pulse_duration: float,
    pulse_type: str = "Square",
    pulse_shape_info: dict[str, Any] | None = None,
) -> np.ndarray:
    """Return the dimensionless envelope that maps code amplitude to drive.

    The supported names follow ``Readout_opt_abc_sche``: ``Square``,
    ``Gaussian``, and ``Smooth_Square``.  ``DRACHMA`` is deliberately not
    approximated here because its correction pulse needs additional device
    parameters; use a matching custom waveform model before screening it.
    """
    pulse_shape_info = {} if pulse_shape_info is None else pulse_shape_info
    pulse_type = str(pulse_type)

    if pulse_type == "Square":
        return amplitude * ((time >= 0) & (time < pulse_duration))

    if pulse_type == "Gaussian":
        sigma = float(pulse_shape_info.get("sigma", pulse_duration / 4))
        _require_positive("Gaussian sigma", sigma)
        envelope = amplitude * np.exp(-0.5 * ((time - pulse_duration / 2) / sigma) ** 2)
        return envelope * ((time >= 0) & (time < pulse_duration))

    if pulse_type == "Smooth_Square":
        return _smooth_square_envelope(
            time=time,
            amplitude=amplitude,
            pulse_duration=pulse_duration,
            beta=float(pulse_shape_info.get("beta", 5)),
            tau_edge=_require_positive("Smooth_Square tau_edge", pulse_shape_info.get("tau_edge", 8e-9)),
        )

    if pulse_type == "DRACHMA":
        raise NotImplementedError(
            "DRACHMA is not pre-screened by the generic cavity model. "
            "Its state-dependent correction waveform must be supplied explicitly."
        )

    raise ValueError("pulse_type must be Square, Gaussian, Smooth_Square, or DRACHMA.")


def readout_schedule_envelope(
    time: np.ndarray,
    amplitude: float,
    pulse_duration: float,
    pulse_type: str = "Square",
    pulse_shape_info: dict[str, Any] | None = None,
) -> np.ndarray:
    """Return the digital envelope represented by ``Stark_pulse``.

    This is a schedule-equivalent diagnostic helper, not an analogue output
    measurement. It mirrors ``Pulse_schedule_library.Stark_pulse``: Quantify's
    Gaussian pulse uses its duration/4 width, while Smooth_Square uses the
    schedule's tanh edges.
    """
    time = np.asarray(time, dtype=float)
    pulse_duration = _require_positive("pulse_duration", pulse_duration)
    amplitude = float(amplitude)
    if not np.isfinite(amplitude):
        raise ValueError(f"amplitude must be finite; got {amplitude!r}.")
    pulse_shape_info = {} if pulse_shape_info is None else pulse_shape_info
    pulse_type = str(pulse_type)
    in_pulse = (time >= 0) & (time < pulse_duration)

    if pulse_type == "Square":
        return amplitude * in_pulse

    if pulse_type == "Gaussian":
        sigma = pulse_duration / 4
        envelope = amplitude * np.exp(-0.5 * ((time - pulse_duration / 2) / sigma) ** 2)
        return envelope * in_pulse

    if pulse_type == "Smooth_Square":
        beta = _require_positive("Smooth_Square beta", pulse_shape_info.get("beta", 5))
        tau_edge = _require_positive(
            "Smooth_Square tau_edge", pulse_shape_info.get("tau_edge", 8e-9)
        )
        envelope = 0.5 * amplitude * (
            np.tanh(beta * (time - tau_edge) / tau_edge)
            - np.tanh(beta * (time - (pulse_duration - tau_edge)) / tau_edge)
        )
        return envelope * in_pulse

    if pulse_type == "DRACHMA":
        raise NotImplementedError(
            "DRACHMA waveform comparison needs the schedule's device-specific "
            "correction parameters and is not represented by this generic diagnostic."
        )

    raise ValueError("pulse_type must be Square, Gaussian, Smooth_Square, or DRACHMA.")


def readout_pulse_waveform_comparison_data(
    simulation_result: dict[str, Any],
    *,
    Stark_amp: float,
    Stark_Du: float,
    actual_pulse_type: str,
    actual_pulse_shape_info: dict[str, Any] | None,
    sample_time: float = 1e-9,
) -> dict[str, Any]:
    """Collect schedule-equivalent and exact simulated envelopes for plotting."""
    if "trajectory" not in simulation_result:
        raise KeyError("simulation_result needs trajectory for waveform comparison.")
    trajectory = simulation_result["trajectory"]
    for key in ("time", "envelope"):
        if key not in trajectory:
            raise KeyError(f"simulation_result trajectory needs {key!r} for waveform comparison.")

    pulse_duration = _require_positive("Stark_Du", Stark_Du)
    sample_time = _require_positive("sample_time", sample_time)
    actual_time = np.arange(0, pulse_duration, sample_time)
    actual_envelope = readout_schedule_envelope(
        time=actual_time,
        amplitude=Stark_amp,
        pulse_duration=pulse_duration,
        pulse_type=actual_pulse_type,
        pulse_shape_info=actual_pulse_shape_info,
    )
    simulation_time = np.asarray(trajectory["time"], dtype=float)
    simulation_envelope = np.asarray(trajectory["envelope"], dtype=float)
    if simulation_time.shape != simulation_envelope.shape:
        raise ValueError("simulation trajectory time and envelope must have the same shape.")

    return {
        "actual_time": actual_time,
        "actual_envelope": actual_envelope,
        "simulation_time": simulation_time,
        "simulation_envelope": simulation_envelope,
        "Stark_amp": float(Stark_amp),
        "Stark_Du": pulse_duration,
        "actual_pulse_type": actual_pulse_type,
        "actual_pulse_shape_info": actual_pulse_shape_info,
    }


def readout_photon_validation_from_selected_pulse(
    selected_pulse_spec: dict[str, Any] | None,
    selected_pulse_simulation: dict[str, Any] | None,
    Raw_data_rpsh,
    result_rpsh: dict[str, Any] | None,
    experimental_photon_data: dict[str, Any] | None,
) -> dict[str, Any]:
    """Prepare a Phase-A validation plot from one already-selected pulse.

    This is intentionally a provenance and plotting adapter: it never calls a
    photon simulator or searches pulse durations.  The trajectory from Step 2
    remains the authoritative simulation for comparison with Step-3 data.
    """
    required_objects = {
        "selected_pulse_spec": selected_pulse_spec,
        "selected_pulse_simulation": selected_pulse_simulation,
        "Raw_data_rpsh": Raw_data_rpsh,
        "result_rpsh": result_rpsh,
        "experimental_photon_data": experimental_photon_data,
    }
    missing_objects = [name for name, value in required_objects.items() if value is None]
    if missing_objects:
        raise RuntimeError("Step 4 requires: " + ", ".join(missing_objects))
    if not isinstance(selected_pulse_spec, dict):
        raise TypeError("selected_pulse_spec must be a dict returned by Step 2.")
    if not isinstance(selected_pulse_simulation, dict):
        raise TypeError("selected_pulse_simulation must be a Step-2 simulation dict.")
    if not isinstance(result_rpsh, dict) or "data_fit" not in result_rpsh:
        raise ValueError("result_rpsh must be the completed Readout_pulse_shaping analysis result.")
    if not hasattr(Raw_data_rpsh, "second_samples"):
        raise ValueError("Raw_data_rpsh must provide the Step-3 delay samples.")
    if not isinstance(experimental_photon_data, dict):
        raise TypeError("experimental_photon_data must be a dict.")

    required_spec_keys = (
        "q", "R_amp", "R_pulse_time", "ringdown", "T_op",
        "pulse_type", "pulse_shape_info",
    )
    missing_spec_keys = [key for key in required_spec_keys if key not in selected_pulse_spec]
    if missing_spec_keys:
        raise KeyError("selected_pulse_spec is missing: " + ", ".join(missing_spec_keys))
    R_amp = float(selected_pulse_spec["R_amp"])
    R_pulse_time = float(selected_pulse_spec["R_pulse_time"])
    ringdown = float(selected_pulse_spec["ringdown"])
    T_op = float(selected_pulse_spec["T_op"])
    if not np.isfinite(R_amp):
        raise ValueError("selected_pulse_spec['R_amp'] must be finite.")
    if not np.isfinite(R_pulse_time) or R_pulse_time <= 0:
        raise ValueError("selected_pulse_spec['R_pulse_time'] must be finite and positive.")
    if not np.isfinite(ringdown) or ringdown < 0:
        raise ValueError("selected_pulse_spec['ringdown'] must be finite and non-negative.")
    if not np.isfinite(T_op) or T_op <= 0:
        raise ValueError("selected_pulse_spec['T_op'] must be finite and positive.")
    if not np.isclose(R_pulse_time + ringdown, T_op, rtol=1e-9, atol=1e-12):
        raise ValueError(
            "selected_pulse_spec is inconsistent: R_pulse_time + ringdown must equal T_op."
        )

    trajectory = selected_pulse_simulation.get("trajectory")
    if not isinstance(trajectory, dict):
        raise KeyError("selected_pulse_simulation needs the Step-2 trajectory.")
    missing_trajectory_keys = [
        key for key in ("time", "envelope", "n_g", "n_e") if key not in trajectory
    ]
    if missing_trajectory_keys:
        raise KeyError(
            "selected_pulse_simulation trajectory is missing: "
            + ", ".join(missing_trajectory_keys)
        )
    for simulation_key, selected_value in (("R_amp", R_amp), ("R_pulse_time", R_pulse_time)):
        if simulation_key not in selected_pulse_simulation:
            raise KeyError(f"selected_pulse_simulation is missing {simulation_key!r}.")
        if not np.isclose(
            float(selected_pulse_simulation[simulation_key]), selected_value, rtol=1e-9, atol=1e-12
        ):
            raise ValueError(
                f"selected_pulse_simulation[{simulation_key!r}] does not match selected_pulse_spec."
            )

    if "time" not in experimental_photon_data or "n_g" not in experimental_photon_data:
        raise KeyError("experimental_photon_data needs the existing 'time' and 'n_g' arrays.")
    experimental_time = np.asarray(experimental_photon_data["time"], dtype=float)
    experimental_n_g = np.asarray(experimental_photon_data["n_g"], dtype=float)
    if experimental_time.ndim != 1 or experimental_n_g.shape != experimental_time.shape:
        raise ValueError("experimental photon time and n_g must be matching one-dimensional arrays.")

    metadata_validation = {"verified_fields": [], "unverified_fields": []}
    if hasattr(Raw_data_rpsh, "meas_q"):
        if Raw_data_rpsh.meas_q != selected_pulse_spec["q"]:
            raise ValueError("Raw_data_rpsh.meas_q does not match selected_pulse_spec['q'].")
        metadata_validation["verified_fields"].append("meas_q")
    else:
        metadata_validation["unverified_fields"].append("meas_q")
    metadata = getattr(Raw_data_rpsh, "add_kwargs", None)
    metadata_fields = (
        "Stark_amp", "Stark_Du", "ring_down", "Stark_pulse_type", "Stark_pulse_shape_info",
    )
    if not isinstance(metadata, dict):
        metadata_validation["unverified_fields"].extend(metadata_fields)
    else:
        for raw_key, selected_value in (
            ("Stark_amp", R_amp),
            ("Stark_Du", R_pulse_time),
            ("ring_down", ringdown),
        ):
            if raw_key not in metadata:
                metadata_validation["unverified_fields"].append(raw_key)
                continue
            try:
                matches = np.isclose(float(metadata[raw_key]), selected_value, rtol=1e-9, atol=1e-12)
            except (TypeError, ValueError) as error:
                raise ValueError(f"Raw_data_rpsh.add_kwargs[{raw_key!r}] is not numeric.") from error
            if not matches:
                raise ValueError(
                    f"Raw_data_rpsh.add_kwargs[{raw_key!r}] does not match selected_pulse_spec."
                )
            metadata_validation["verified_fields"].append(raw_key)
        for raw_key, selected_key in (
            ("Stark_pulse_type", "pulse_type"),
            ("Stark_pulse_shape_info", "pulse_shape_info"),
        ):
            if raw_key not in metadata:
                metadata_validation["unverified_fields"].append(raw_key)
                continue
            if metadata[raw_key] != selected_pulse_spec[selected_key]:
                raise ValueError(
                    f"Raw_data_rpsh.add_kwargs[{raw_key!r}] does not match selected_pulse_spec."
                )
            metadata_validation["verified_fields"].append(raw_key)

    return {
        "simulation_result": selected_pulse_simulation,
        "photon_simulation_args": {"T0": T_op, "n_max": None, "n_th": None},
        "experimental_photon_data": experimental_photon_data,
        "metadata_validation": metadata_validation,
    }


def simulate_readout_photon_dynamics(
    *,
    amplitude: float,
    pulse_duration: float,
    kappa: float,
    delta_g: float,
    delta_e: float,
    drive_scale: float,
    n_th: float,
    T0: float,
    time_step: float,
    n_max: float | None = None,
    pulse_type: str = "Square",
    pulse_shape_info: dict[str, Any] | None = None,
    frequency_unit: str = "rad/s",
    post_drive_time: float | None = None,
    enforce_midpoint: bool = True,
    midpoint_tolerance: float = 1e-8,
    return_trajectory: bool = False,
) -> dict[str, Any]:
    """Simulate one readout candidate and test its residual photon threshold.

    ``drive_scale`` converts the amplitude used by the schedule to the drive
    rate ``epsilon`` in the equation above.  It must be calibrated by the user;
    a threshold in photons cannot be predicted from waveform amplitude alone.
    """
    pulse_duration = _require_positive("pulse_duration", pulse_duration)
    time_step = _require_positive("time_step", time_step)
    n_th = float(n_th)
    if not np.isfinite(n_th) or n_th < 0:
        raise ValueError(f"n_th must be finite and non-negative; got {n_th!r}.")
    n_max_limit = n_max
    if n_max_limit is not None:
        n_max_limit = float(n_max_limit)
        if not np.isfinite(n_max_limit) or n_max_limit < 0:
            raise ValueError(f"n_max must be finite and non-negative; got {n_max_limit!r}.")
    T0 = _require_positive("T0", T0)

    kappa = _to_angular_rate(kappa, frequency_unit, "kappa")
    delta_g = _to_angular_rate(delta_g, frequency_unit, "delta_g")
    delta_e = _to_angular_rate(delta_e, frequency_unit, "delta_e")
    drive_scale = _to_angular_rate(drive_scale, frequency_unit, "drive_scale")
    if enforce_midpoint and not np.isclose(
        delta_g, -delta_e, rtol=float(midpoint_tolerance), atol=0.0
    ):
        raise ValueError(
            "Midpoint readout requires delta_g = -delta_e. "
            "Set enforce_midpoint=False only when the readout tone is intentionally off-center."
        )

    if post_drive_time is None:
        post_drive_time = 10 / kappa
    post_drive_time = _require_positive("post_drive_time", post_drive_time)
    total_time = max(T0, pulse_duration + post_drive_time)
    time = np.arange(0, total_time + time_step, time_step)
    if time[-1] < total_time:
        time = np.append(time, total_time)

    envelope = readout_drive_envelope(
        time=time,
        amplitude=float(amplitude),
        pulse_duration=pulse_duration,
        pulse_type=pulse_type,
        pulse_shape_info=pulse_shape_info,
    )
    epsilon = drive_scale * envelope

    alpha_g = np.zeros(time.size, dtype=complex)
    alpha_e = np.zeros(time.size, dtype=complex)
    lambda_g = kappa / 2 + 1j * delta_g
    lambda_e = kappa / 2 + 1j * delta_e
    decay_g = np.exp(-lambda_g * time_step)
    decay_e = np.exp(-lambda_e * time_step)
    drive_g = -1j * (1 - decay_g) / lambda_g
    drive_e = -1j * (1 - decay_e) / lambda_e

    # Exact step for a constant drive in each sampled interval.  This avoids
    # numerical instability when a user chooses a coarser time_step.
    for index in range(time.size - 1):
        alpha_g[index + 1] = alpha_g[index] * decay_g + epsilon[index] * drive_g
        alpha_e[index + 1] = alpha_e[index] * decay_e + epsilon[index] * drive_e

    n_g = np.abs(alpha_g) ** 2
    n_e = np.abs(alpha_e) ** 2
    n_max_trace = np.maximum(n_g, n_e)
    n_g_T0 = float(np.interp(T0, time, n_g))
    n_e_T0 = float(np.interp(T0, time, n_e))
    n_max_T0 = max(n_g_T0, n_e_T0)

    after_pulse = time >= pulse_duration
    threshold_indices = np.flatnonzero(after_pulse & (n_max_trace <= n_th))
    T_op = float(time[threshold_indices[0]]) if threshold_indices.size else None
    tail_pass = T_op is not None and T_op <= T0
    peak_pass = n_max_limit is None or float(np.max(n_max_trace)) <= n_max_limit
    status = "valid" if tail_pass and peak_pass else "invalid"
    if not peak_pass:
        reason = "peak_photons_above_n_max"
    elif not tail_pass:
        reason = "residual_photons_above_threshold_at_T0"
    else:
        reason = "threshold_met"

    result: dict[str, Any] = {
        "R_amp": float(amplitude),
        "R_pulse_time": pulse_duration,
        "amp": float(amplitude),
        "du": pulse_duration,
        "kappa": kappa,
        "delta_g": delta_g,
        "delta_e": delta_e,
        "T_op": T_op,
        "n_g_T0": n_g_T0,
        "n_e_T0": n_e_T0,
        "n_max_T0": n_max_T0,
        "n_peak": float(np.max(n_max_trace)),
        "n_max_limit": n_max_limit,
        "status": status,
        "can_use": status == "valid",
        "reason": reason,
    }
    if return_trajectory:
        result["trajectory"] = {
            "time": time,
            "envelope": envelope,
            "n_g": n_g,
            "n_e": n_e,
        }
    return result


def _prepare_photon_simulation_args(
    Photon_simulation_args: dict[str, Any],
    store_trajectory_default: bool,
) -> tuple[dict[str, Any], bool]:
    """Normalize project-style simulation arguments for one pulse or a grid."""
    required_simulation_keys = ("kappa", "drive_scale", "n_th", "T0")
    missing_simulation_keys = [
        key for key in required_simulation_keys if key not in Photon_simulation_args
    ]
    if missing_simulation_keys:
        raise KeyError(
            "Photon_simulation_args is missing: " + ", ".join(missing_simulation_keys)
        )

    simulation_kwargs = dict(Photon_simulation_args)
    store_trajectories = bool(
        simulation_kwargs.pop(
            "store_trajectory",
            simulation_kwargs.pop("store_trajectories", store_trajectory_default),
        )
    )
    if "nMax" in simulation_kwargs:
        if "n_max" in simulation_kwargs:
            raise ValueError("Use n_max only; nMax is accepted only as a compatibility alias.")
        simulation_kwargs["n_max"] = simulation_kwargs.pop("nMax")

    delta_ge = simulation_kwargs.pop("delta_ge", None)
    has_explicit_detunings = all(
        key in simulation_kwargs for key in ("delta_g", "delta_e")
    )
    if delta_ge is not None and has_explicit_detunings:
        raise ValueError("Provide either delta_ge or explicit delta_g/delta_e, not both.")
    if delta_ge is not None:
        delta_ge = float(delta_ge)
        if not np.isfinite(delta_ge) or delta_ge < 0:
            raise ValueError("delta_ge must be a finite non-negative detuning magnitude.")
        simulation_kwargs["delta_g"] = delta_ge
        simulation_kwargs["delta_e"] = -delta_ge
    elif not has_explicit_detunings:
        raise KeyError(
            "Photon_simulation_args needs delta_ge for midpoint readout, "
            "or both delta_g and delta_e."
        )

    simulation_kwargs.setdefault("time_step", 4e-9)
    simulation_kwargs.setdefault("pulse_type", "Square")
    simulation_kwargs.setdefault("pulse_shape_info", {})
    simulation_kwargs.setdefault("frequency_unit", "rad/s")
    simulation_kwargs.setdefault("enforce_midpoint", True)
    return simulation_kwargs, store_trajectories


def Readout_pulse_shape_photon_filter(
    R_amp_in: float,
    R_pulse_time_in: float,
    Photon_simulation_args: dict[str, Any],
) -> dict[str, Any]:
    """Return whether one project-style readout pulse can be used.

    ``R_amp_in`` and ``R_pulse_time_in`` use the same meanings as
    ``Readout_opt_abc_sche``.  The result includes ``status``, ``reason``,
    ``n_peak``, residual photons at ``T0``, and (by default) the complete
    photon trajectory for the supplied waveform.
    """
    simulation_kwargs, store_trajectory = _prepare_photon_simulation_args(
        Photon_simulation_args, store_trajectory_default=True
    )
    return simulate_readout_photon_dynamics(
        amplitude=R_amp_in,
        pulse_duration=R_pulse_time_in,
        return_trajectory=store_trajectory,
        **simulation_kwargs,
    )


def Readout_pulse_shape_photon_pre_screen(
    R_amp_list: list[float],
    T_op_list: list[float],
    Photon_simulation_args: dict[str, Any],
) -> dict[str, Any]:
    """Find the longest safe readout duration for each ``R_amp`` and ``T_op``.

    ``T_op`` is measured from the start of the first readout pulse to the
    residual-photon deadline.  For every ``(R_amp, T_op)`` pair, this function
    searches durations ``0 < R_pulse_time <= T_op`` and returns the *longest*
    waveform which never exceeds ``n_max`` and has both state populations below
    ``n_th`` at ``T_op``.  The associated wait after the first pulse is
    ``ringdown = T_op - R_pulse_time``.

    To reproduce the conservative behaviour of the legacy
    ``Readout_length_filter.py``, ``reject_amp_if_full_T_op_exceeds_n_max``
    defaults to ``True``: if continuously driving an amplitude until ``T_op``
    exceeds ``n_max``, that amplitude/T_op pair is rejected before the duration
    search.  Set it to ``False`` to permit a shorter pulse for that pair.

    The returned ``valid_parameter_array`` has rows
    ``[R_amp, R_pulse_time]``.  ``valid_candidates`` additionally records
    ``T_op`` and ``ringdown`` for execution by the experiment.
    """
    R_amp_samples = np.asarray(R_amp_list, dtype=float)
    T_op_samples = np.asarray(T_op_list, dtype=float)
    if R_amp_samples.ndim != 1 or R_amp_samples.size == 0:
        raise ValueError("R_amp_list must be a non-empty one-dimensional list.")
    if T_op_samples.ndim != 1 or T_op_samples.size == 0:
        raise ValueError("T_op_list must be a non-empty one-dimensional list.")
    if not np.all(np.isfinite(T_op_samples)) or np.any(T_op_samples <= 0):
        raise ValueError("Every T_op value must be finite and positive.")

    simulation_args = dict(Photon_simulation_args)
    # The duration search evaluates the residual at each supplied T_op, so an
    # independent global T0 is neither needed nor used in this entry point.
    simulation_args.setdefault("T0", float(np.max(T_op_samples)))
    if "store_trajectory" not in simulation_args and "store_trajectories" not in simulation_args:
        simulation_args["store_trajectory"] = False
    duration_step = _require_positive(
        "duration_step", simulation_args.pop("duration_step", simulation_args.get("time_step", 1e-9))
    )
    reject_amp_if_full_T_op_exceeds_n_max = bool(
        simulation_args.pop("reject_amp_if_full_T_op_exceeds_n_max", True)
    )
    if "n_max" not in simulation_args and "nMax" not in simulation_args:
        raise KeyError("Photon_simulation_args needs n_max for the duration search.")

    candidate_table: list[dict[str, Any]] = []
    valid_candidates: list[dict[str, Any]] = []
    rejected_candidates: list[dict[str, Any]] = []
    trajectories: dict[str, dict[str, np.ndarray]] = {}
    valid_mask = np.zeros((len(R_amp_samples), len(T_op_samples)), dtype=bool)
    for amp_index, R_amp_in in enumerate(R_amp_samples):
        for T_op_index, T_op in enumerate(T_op_samples):
            candidate_key = f"{amp_index}_{T_op_index}"
            full_duration_args = dict(simulation_args, T0=float(T_op))
            try:
                full_duration = Readout_pulse_shape_photon_filter(
                    R_amp_in, float(T_op), full_duration_args
                )
            except ValueError as error:
                if "requires pulse_duration > 2 * tau_edge" not in str(error):
                    raise
                full_duration = None

            if full_duration is None:
                candidate = dict(
                    R_amp=float(R_amp_in),
                    R_pulse_time=None,
                    amp=float(R_amp_in),
                    du=None,
                    T_op=float(T_op),
                    ringdown=None,
                    n_peak=None,
                    status="invalid",
                    can_use=False,
                    reason="T_op_too_short_for_pulse_shape",
                )
            elif reject_amp_if_full_T_op_exceeds_n_max and not (
                full_duration["n_peak"] <= full_duration["n_max_limit"]
            ):
                candidate = dict(full_duration)
                candidate.update(
                    T_op=float(T_op),
                    ringdown=None,
                    amp_index=amp_index,
                    T_op_index=T_op_index,
                    duration_index=T_op_index,
                    candidate_key=candidate_key,
                    status="invalid",
                    can_use=False,
                    reason="amp_reaches_n_max_before_T_op",
                )
            else:
                duration_samples = np.arange(duration_step, float(T_op) + duration_step / 2, duration_step)
                if duration_samples.size == 0 or not np.isclose(duration_samples[-1], T_op):
                    duration_samples = np.append(duration_samples, float(T_op))
                duration_samples = duration_samples[duration_samples <= float(T_op) + duration_step * 1e-9]

                duration_candidates: list[dict[str, Any]] = []
                for R_pulse_time_in in duration_samples:
                    try:
                        duration_candidate = Readout_pulse_shape_photon_filter(
                            R_amp_in,
                            float(R_pulse_time_in),
                            dict(simulation_args, T0=float(T_op)),
                        )
                    except ValueError as error:
                        # A short Smooth_Square pulse can be geometrically invalid
                        # (duration <= 2*tau_edge); it is simply not a candidate.
                        if "requires pulse_duration > 2 * tau_edge" in str(error):
                            continue
                        raise
                    duration_candidates.append(duration_candidate)

                feasible = [item for item in duration_candidates if item["can_use"]]
                if feasible:
                    candidate = dict(feasible[-1])
                    candidate.update(
                        T_op=float(T_op),
                        ringdown=float(T_op - candidate["R_pulse_time"]),
                        duration_search_count=len(duration_candidates),
                    )
                else:
                    candidate = dict(full_duration)
                    candidate.update(
                        T_op=float(T_op),
                        ringdown=None,
                        duration_search_count=len(duration_candidates),
                        status="invalid",
                        can_use=False,
                        reason="no_readout_duration_meets_n_th_at_T_op",
                    )
                candidate.update(
                    amp_index=amp_index,
                    T_op_index=T_op_index,
                    duration_index=T_op_index,
                    candidate_key=candidate_key,
                )

            candidate.update(
                amp_index=amp_index,
                T_op_index=T_op_index,
                duration_index=T_op_index,
                candidate_key=candidate_key,
            )
            if "trajectory" in candidate:
                trajectories[candidate_key] = candidate.pop("trajectory")
            candidate_table.append(candidate)
            if candidate["can_use"]:
                valid_mask[amp_index, T_op_index] = True
                valid_candidates.append(candidate)
            else:
                rejected_candidates.append(candidate)

    if valid_candidates:
        valid_parameter_array = np.asarray(
            [[item["R_amp"], item["R_pulse_time"]] for item in valid_candidates],
            dtype=float,
        )
    else:
        valid_parameter_array = np.empty((0, 2), dtype=float)
    return {
        "R_amp_samples": R_amp_samples,
        "T_op_samples": T_op_samples,
        "operation_time_samples": T_op_samples,
        "candidate_table": candidate_table,
        "valid_candidates": valid_candidates,
        "rejected_candidates": rejected_candidates,
        "valid_R_amp_list": valid_parameter_array[:, 0].tolist(),
        "valid_R_pulse_time_list": valid_parameter_array[:, 1].tolist(),
        "valid_R_amp_array": valid_parameter_array[:, 0],
        "valid_R_pulse_time_array": valid_parameter_array[:, 1],
        "valid_parameter_array": valid_parameter_array,
        "valid_index": [
            (item["amp_index"], item["duration_index"]) for item in valid_candidates
        ],
        "valid_mask": valid_mask,
        "trajectories": trajectories,
    }


def Readout_pulse_filter_from_ac_stark(
    *,
    q: str,
    T_op: float | None = None,
    R_amp: float | None = None,
    R_pulse_time: float | None = None,
    ringdown: float | None = None,
    pulse_type: str = "Square",
    pulse_shape_info: dict[str, Any] | None = None,
    n_max: float | None = None,
    n_th: float | None = None,
    time_step: float = 1e-9,
    duration_step: float | None = None,
    exper_config,
    anal_config,
    calibration_pulse_type: str | None = None,
    filter_enabled: bool = True,
    R_amp_list: list[float] | None = None,
    T_op_list: list[float] | None = None,
) -> dict[str, Any]:
    """Simulate or screen readout pulses using stored AC-Stark calibration.

    ``filter_enabled=False`` is direct model validation: it simulates the
    requested ``R_amp``, ``R_pulse_time``, and ``ringdown`` exactly, with
    ``T_op = R_pulse_time + ringdown``.  Photon limits are returned as
    diagnostics but never reject or alter that pulse.

    ``filter_enabled=True`` reuses the duration-search pre-screen.  It accepts
    a one-dimensional ``R_amp_list`` and ``T_op_list`` and returns the full
    Cartesian candidate table.  A single input pair retains the historical
    ``selected_pulse_spec`` convenience result.  This function only performs
    offline analysis; it never constructs or runs a schedule.
    """
    readout_data = exper_config.Readout_data

    def _resolve_R_amp(value: float | None) -> tuple[float, str]:
        if value is None:
            try:
                resolved = float(readout_data.R_amp[q])
            except KeyError as error:
                raise KeyError(
                    f"Missing configured readout amplitude for qubit {q!r} in "
                    "Exper_config.Readout_data.R_amp."
                ) from error
            source = "Exper_config"
        else:
            resolved = float(value)
            source = "explicit"
        if not np.isfinite(resolved):
            raise ValueError(f"R_amp must be finite; got {resolved!r}.")
        return resolved, source

    try:
        configured_pulse_type = readout_data.pulse_type[q]
        readout_frequency = float(readout_data.R_F[q])
    except KeyError as error:
        raise KeyError(
            f"Missing configured readout metadata for qubit {q!r}: "
            "pulse_type and R_F are required."
        ) from error
    calibration_pulse_type = (
        configured_pulse_type if calibration_pulse_type is None else calibration_pulse_type
    )
    ac_stark_by_qubit = getattr(anal_config.Readout_data, "ac_Stark", {})
    if q not in ac_stark_by_qubit or calibration_pulse_type not in ac_stark_by_qubit[q]:
        available = sorted(ac_stark_by_qubit.get(q, {}))
        raise KeyError(
            f"Missing AC-Stark calibration for qubit {q!r}, requested calibration pulse "
            f"type {calibration_pulse_type!r}. Run and store the matching new AC-Stark "
            f"calibration first. Available pulse types: {available}."
        )
    ac_info = ac_stark_by_qubit[q][calibration_pulse_type]
    unambiguous_calibration_keys = (
        "photon_number_per_R_amp2",
        "sample_power_per_R_amp2",
        "drive_scale",
        "total_attenuation_dB",
    )
    if not any(key in ac_info for key in unambiguous_calibration_keys):
        raise KeyError(
            f"AC-Stark calibration for qubit {q!r}, calibration pulse type "
            f"{calibration_pulse_type!r} has no unambiguous photon-drive calibration. "
            "Run and store the new AC-Stark calibration first; legacy wiring_att alone "
            "is not accepted for the pulse filter."
        )

    photon_parameters = Readout_photon_parameters_from_ac_stark(
        ac_info, R_F=readout_frequency
    )

    if not isinstance(pulse_type, str) or not pulse_type:
        raise ValueError("pulse_type must be a non-empty supported pulse-type string.")
    pulse_shape_info = {} if pulse_shape_info is None else pulse_shape_info
    if not isinstance(pulse_shape_info, dict):
        raise TypeError("pulse_shape_info must be a dict.")
    time_step = _require_positive("time_step", time_step)

    common_simulation_args = {
        "kappa": photon_parameters["kappa"],
        "delta_ge": photon_parameters["delta_ge"],
        "drive_scale": photon_parameters["drive_scale"],
        "time_step": time_step,
        "pulse_type": pulse_type,
        "pulse_shape_info": pulse_shape_info,
        "frequency_unit": photon_parameters["frequency_unit"],
    }

    def _calibration_provenance() -> dict[str, Any]:
        return {
            "q": q,
            "pulse_type": pulse_type,
            "pulse_shape_info": pulse_shape_info,
            "calibration_source": photon_parameters["calibration_source"],
            "calibration_pulse_type": calibration_pulse_type,
            "calibration_readout_frequency": readout_frequency,
        }

    if not filter_enabled:
        R_pulse_time = _require_positive("R_pulse_time", R_pulse_time)
        if ringdown is None:
            if T_op is None:
                raise ValueError(
                    "Direct mode requires ringdown, or legacy T_op to derive ringdown."
                )
            T_op = _require_positive("T_op", T_op)
            if R_pulse_time > T_op:
                raise ValueError("R_pulse_time must be less than or equal to T_op in direct mode.")
            ringdown = float(T_op - R_pulse_time)
        else:
            ringdown = float(ringdown)
            if not np.isfinite(ringdown) or ringdown < 0:
                raise ValueError("ringdown must be finite and non-negative in direct mode.")
            derived_T_op = float(R_pulse_time + ringdown)
            if T_op is not None:
                T_op = _require_positive("T_op", T_op)
                if not np.isclose(T_op, derived_T_op, rtol=1e-9, atol=1e-12):
                    raise ValueError(
                        "Direct-mode T_op must equal R_pulse_time + ringdown when both are supplied."
                    )
            T_op = derived_T_op
        selected_R_amp, R_amp_source = _resolve_R_amp(R_amp)
        # The simulator requires a positive threshold, but direct mode must not
        # use it as a constraint.  A finite maximum keeps the simulator's
        # diagnostics well-defined while the returned spec has direct semantics.
        direct_simulation_args = dict(
            common_simulation_args,
            n_max=None,
            n_th=np.finfo(float).max,
            T0=T_op,
            store_trajectory=True,
        )
        simulation = Readout_pulse_shape_photon_filter(
            selected_R_amp, R_pulse_time, direct_simulation_args
        )
        n_g_T0 = float(simulation["n_g_T0"])
        n_e_T0 = float(simulation["n_e_T0"])
        selected_pulse_spec = dict(
            _calibration_provenance(),
            R_amp=selected_R_amp,
            R_amp_source=R_amp_source,
            T_op=T_op,
            R_pulse_time=R_pulse_time,
            ringdown=ringdown,
            n_peak=float(simulation["n_peak"]),
            n_g_T0=n_g_T0,
            n_e_T0=n_e_T0,
            n_residual=max(n_g_T0, n_e_T0),
            n_max=None if n_max is None else float(n_max),
            n_th=None if n_th is None else float(n_th),
            filter_enabled=False,
            selection_mode="direct",
            filter_passed=None,
            status="direct",
            can_use=True,
            reason="direct_simulation",
        )
        display_simulation_args = dict(
            direct_simulation_args,
            n_max=selected_pulse_spec["n_max"],
            n_th=selected_pulse_spec["n_th"],
        )
        return {
            "filter_enabled": False,
            "selection_mode": "direct",
            "photon_simulation_args": display_simulation_args,
            "pre_screen_result": None,
            "candidate": selected_pulse_spec,
            "selected_pulse_spec": selected_pulse_spec,
            "selected_pulse_simulation": simulation,
        }

    if n_max is None or n_th is None:
        raise ValueError("Filtered mode requires finite positive n_max and n_th constraints.")
    n_max = _require_positive("n_max", n_max)
    n_th = _require_positive("n_th", n_th)
    duration_step = _require_positive(
        "duration_step", time_step if duration_step is None else duration_step
    )
    if R_amp_list is None:
        selected_R_amp, R_amp_source = _resolve_R_amp(R_amp)
        R_amp_samples = [selected_R_amp]
    else:
        R_amp_samples = np.asarray(R_amp_list, dtype=float)
        if R_amp_samples.ndim != 1 or R_amp_samples.size == 0 or not np.all(np.isfinite(R_amp_samples)):
            raise ValueError("R_amp_list must be a non-empty one-dimensional list of finite values.")
        R_amp_samples = R_amp_samples.tolist()
        R_amp_source = "R_amp_list"
    if T_op_list is None:
        T_op = _require_positive("T_op", T_op)
        T_op_samples = [T_op]
    else:
        T_op_samples = np.asarray(T_op_list, dtype=float)
        if T_op_samples.ndim != 1 or T_op_samples.size == 0:
            raise ValueError("T_op_list must be a non-empty one-dimensional list.")
        T_op_samples = T_op_samples.tolist()

    photon_simulation_args = dict(
        common_simulation_args,
        n_max=n_max,
        n_th=n_th,
        T0=float(np.max(T_op_samples)),
        duration_step=duration_step,
        store_trajectory=False,
    )
    pre_screen_result = Readout_pulse_shape_photon_pre_screen(
        R_amp_samples, T_op_samples, photon_simulation_args
    )

    def _filtered_candidate(candidate: dict[str, Any]) -> dict[str, Any]:
        enriched = dict(candidate, **_calibration_provenance())
        enriched.update(
            n_max=n_max,
            n_th=n_th,
            filter_enabled=True,
            selection_mode="filtered",
            filter_passed=bool(candidate.get("can_use", False)),
        )
        if "n_g_T0" in enriched and "n_e_T0" in enriched:
            enriched["n_residual"] = max(float(enriched["n_g_T0"]), float(enriched["n_e_T0"]))
        return enriched

    enriched_table = [_filtered_candidate(candidate) for candidate in pre_screen_result["candidate_table"]]
    enriched_valid = [candidate for candidate in enriched_table if candidate["can_use"]]
    enriched_rejected = [candidate for candidate in enriched_table if not candidate["can_use"]]
    pre_screen_result = dict(
        pre_screen_result,
        candidate_table=enriched_table,
        valid_candidates=enriched_valid,
        rejected_candidates=enriched_rejected,
    )
    result = {
        "filter_enabled": True,
        "selection_mode": "filtered",
        "photon_simulation_args": photon_simulation_args,
        "pre_screen_result": pre_screen_result,
        "candidate": enriched_table[0] if len(enriched_table) == 1 else None,
        "selected_pulse_spec": None,
        "selected_pulse_simulation": None,
    }
    if len(enriched_table) != 1:
        return result

    candidate = enriched_table[0]
    if not candidate.get("can_use", False):
        return result

    # ``duration_step`` belongs to the pre-screen duration search only.  Keep
    # it out of the one-pulse simulator's keyword arguments.
    final_simulation_args = dict(photon_simulation_args, store_trajectory=True)
    final_simulation_args.pop("duration_step", None)
    final_simulation = Readout_pulse_shape_photon_filter(
        float(candidate["R_amp"]), float(candidate["R_pulse_time"]), final_simulation_args
    )
    if not final_simulation.get("can_use", False):
        result["candidate"] = _filtered_candidate(final_simulation)
        result["selected_pulse_simulation"] = final_simulation
        return result

    n_g_T0 = float(final_simulation["n_g_T0"])
    n_e_T0 = float(final_simulation["n_e_T0"])
    selected_pulse_spec = dict(
        _calibration_provenance(),
        R_amp=float(candidate["R_amp"]),
        R_amp_source=R_amp_source,
        T_op=float(candidate["T_op"]),
        R_pulse_time=float(candidate["R_pulse_time"]),
        ringdown=float(candidate["ringdown"]),
        n_peak=float(final_simulation["n_peak"]),
        n_g_T0=n_g_T0,
        n_e_T0=n_e_T0,
        n_residual=max(n_g_T0, n_e_T0),
        n_max=n_max,
        n_th=n_th,
        filter_enabled=True,
        selection_mode="filtered",
        filter_passed=True,
        status="valid",
        can_use=True,
        reason=final_simulation["reason"],
    )
    result["selected_pulse_spec"] = selected_pulse_spec
    result["selected_pulse_simulation"] = final_simulation
    return result


def Readout_photon_parameters_from_ac_stark(
    Ac_info: dict[str, Any],
    R_F: float,
    circuit_scheme: str = "Notch_type",
) -> dict[str, float | str]:
    """Convert a single-resonator Notch-type AC-Stark calibration into model parameters.

    ``R_amp`` and the AC-Stark ``Stark_amp`` must have the same dimensionless
    Qblox waveform-amplitude convention.  The direct AC-Stark fit mapping is
    authoritative when present; transient drive and sample-power scales are
    derived from it using the midpoint single-resonator response.  Older
    calibrations retain the historical conversion paths.  This function does
    not contact hardware.
    """
    if circuit_scheme != "Notch_type":
        raise NotImplementedError(
            "Only the current device's single-resonator Notch_type photon model is supported."
        )
    required_keys = ("kc", "ki", "X_eff")
    missing_keys = [key for key in required_keys if key not in Ac_info]
    if missing_keys:
        raise KeyError("Ac_info is missing: " + ", ".join(missing_keys))
    R_F = _require_positive("R_F", R_F)

    hbar = 1.054571800e-34
    kc = 2 * np.pi * float(Ac_info["kc"])
    ki = 2 * np.pi * float(Ac_info["ki"])
    omega_ro = 2 * np.pi * R_F
    if "photon_number_per_R_amp2" in Ac_info:
        photon_number_per_R_amp2 = _require_positive(
            "Ac_info[photon_number_per_R_amp2]", Ac_info["photon_number_per_R_amp2"]
        )
        kappa = kc + ki
        delta_ge = 2 * np.pi * float(Ac_info["X_eff"])
        response_denominator = (kappa / 2) ** 2 + delta_ge**2
        drive_scale = np.sqrt(photon_number_per_R_amp2 * response_denominator)
        photon_flux_per_R_amp2 = drive_scale**2 / (kc / 2)
        sample_power_per_R_amp2 = photon_flux_per_R_amp2 * hbar * omega_ro

        for frequency_key in ("f_eff_bare", "calibration_readout_frequency"):
            if frequency_key in Ac_info and not np.isclose(
                float(Ac_info[frequency_key]), R_F, rtol=0, atol=1
            ):
                raise ValueError(
                    "Ac_info photon_number_per_R_amp2 is a midpoint calibration, but "
                    f"Ac_info[{frequency_key}]={Ac_info[frequency_key]!r} Hz does not "
                    f"match R_F={R_F!r} Hz. Rerun and store the AC-Stark calibration "
                    "with consistent resonator/readout frequency metadata."
                )

        derived_fields = {
            "sample_power_per_R_amp2": sample_power_per_R_amp2,
            "photon_flux_per_R_amp2": photon_flux_per_R_amp2,
            "drive_scale": drive_scale,
            "total_attenuation_dB": -10 * np.log10(50 * sample_power_per_R_amp2),
        }
        for field, derived_value in derived_fields.items():
            if field in Ac_info and not np.isclose(
                float(Ac_info[field]), derived_value, rtol=1e-6, atol=0
            ):
                raise ValueError(
                    "Ac_info photon_number_per_R_amp2 is inconsistent with "
                    f"Ac_info[{field}]: stored={Ac_info[field]!r}, "
                    f"derived={derived_value!r}. Rerun and store the AC-Stark "
                    "calibration before photon validation."
                )
        calibration_source = "photon_number_per_R_amp2"
    elif "sample_power_per_R_amp2" in Ac_info:
        sample_power_per_R_amp2 = _require_positive(
            "Ac_info[sample_power_per_R_amp2]", Ac_info["sample_power_per_R_amp2"]
        )
        drive_scale = np.sqrt(kc / 2 * sample_power_per_R_amp2 / (hbar * omega_ro))
        calibration_source = "sample_power_per_R_amp2"
    elif "drive_scale" in Ac_info:
        drive_scale = _require_positive("Ac_info[drive_scale]", Ac_info["drive_scale"])
        sample_power_per_R_amp2 = drive_scale**2 * hbar * omega_ro / (kc / 2)
        calibration_source = "drive_scale"
    elif "total_attenuation_dB" in Ac_info:
        sample_power_per_R_amp2 = 10 ** (-float(Ac_info["total_attenuation_dB"]) / 10) / 50
        drive_scale = np.sqrt(kc / 2 * sample_power_per_R_amp2 / (hbar * omega_ro))
        calibration_source = "total_attenuation_dB"
    elif "wiring_att" in Ac_info:
        # Legacy Ac_info used this misleading name for total effective
        # attenuation from the R_amp-as-voltage reference to the sample.
        sample_power_per_R_amp2 = 10 ** (-float(Ac_info["wiring_att"]) / 10) / 50
        drive_scale = np.sqrt(kc / 2 * sample_power_per_R_amp2 / (hbar * omega_ro))
        calibration_source = "legacy_wiring_att_total"
    else:
        raise KeyError(
            "Ac_info is missing a photon-drive calibration: drive_scale, "
            "photon_number_per_R_amp2, sample_power_per_R_amp2, "
            "total_attenuation_dB, or legacy wiring_att"
        )
    return {
        "kappa": kc + ki,
        "delta_ge": 2 * np.pi * float(Ac_info["X_eff"]),
        "drive_scale": drive_scale,
        "sample_power_per_R_amp2": sample_power_per_R_amp2,
        "calibration_source": calibration_source,
        "frequency_unit": "rad/s",
    }


def resolve_readout_pulse_shaping_photon_calibration(
    raw_data, exper_config, anal_config, calibration_pulse_type=None
):
    """Resolve validation waveform and independently selected AC-Stark calibration.

    ``Readout_pulse_shaping`` can override its leading Stark/readout drive, so
    photon validation uses the waveform metadata recorded in ``add_kwargs``.
    The AC-Stark source instead provides device/readout-chain parameters and
    may be selected independently with ``calibration_pulse_type``.
    """
    q = raw_data.meas_q
    readout_data = exper_config.Readout_data
    default_pulse_type = readout_data.pulse_type[q]
    default_pulse_shape_info = readout_data.pulse_shape_info[q]
    add_kwargs = getattr(raw_data, "add_kwargs", {}) or {}
    requested_pulse_type = add_kwargs.get("Stark_pulse_type")
    requested_pulse_shape_info = add_kwargs.get("Stark_pulse_shape_info")
    actual_pulse_type = default_pulse_type if requested_pulse_type is None else requested_pulse_type
    actual_pulse_shape_info = (
        default_pulse_shape_info
        if requested_pulse_shape_info is None
        else requested_pulse_shape_info
    )
    calibration_pulse_type = (
        default_pulse_type if calibration_pulse_type is None else calibration_pulse_type
    )

    ac_stark_by_qubit = getattr(anal_config.Readout_data, "ac_Stark", {})
    if q not in ac_stark_by_qubit:
        raise KeyError(
            f"Missing AC-Stark calibration for qubit {q!r}, requested calibration pulse type "
            f"{calibration_pulse_type!r}. "
            "Run and store the matching AC-Stark calibration first."
        )
    ac_stark_by_pulse_type = ac_stark_by_qubit[q]
    if calibration_pulse_type not in ac_stark_by_pulse_type:
        available_pulse_types = sorted(ac_stark_by_pulse_type)
        raise KeyError(
            f"Missing AC-Stark calibration for qubit {q!r}, calibration pulse type "
            f"{calibration_pulse_type!r}; requested AC-Stark calibration was not found. "
            "Run and store the requested AC-Stark calibration first. "
            f"Available pulse types: {available_pulse_types}."
        )

    ac_info = ac_stark_by_pulse_type[calibration_pulse_type]
    required_keys = ("kc", "ki", "X_eff", "f_eff_bare", "f01_bare")
    missing_keys = [key for key in required_keys if key not in ac_info]
    photon_calibration_keys = (
        "drive_scale",
        "photon_number_per_R_amp2",
        "sample_power_per_R_amp2",
        "total_attenuation_dB",
    )
    if not any(key in ac_info for key in photon_calibration_keys):
        missing_keys.append(
            "unambiguous photon-drive calibration (rerun and store the AC-Stark analysis; "
            "the legacy wiring_att field alone cannot distinguish wiring from total attenuation)"
        )
    if missing_keys:
        raise KeyError(
            f"AC-Stark calibration for qubit {q!r}, calibration pulse type {calibration_pulse_type!r} "
            f"is missing required fields: {', '.join(missing_keys)}. "
            "Run and store the matching AC-Stark calibration first."
        )

    return {
        "q": q,
        "actual_pulse_type": actual_pulse_type,
        "actual_pulse_shape_info": actual_pulse_shape_info,
        "calibration_pulse_type": calibration_pulse_type,
        "ac_info": ac_info,
        "f_eff_bare": ac_info["f_eff_bare"],
    }


def Readout_pulse_shape_simulation(
    Monitor_args: dict[str, Any],
    Photon_simulation_args: dict[str, Any],
) -> dict[str, Any]:
    """Pre-screen the full readout amplitude/duration grid without hardware.

    Required keys in ``Photon_simulation_args`` are ``kappa``, ``drive_scale``,
    ``n_th``, and ``T0``.  For midpoint readout, provide ``delta_ge`` as the
    magnitude of either state's detuning; the function sets
    ``delta_g=delta_ge`` and ``delta_e=-delta_ge``.  Alternatively, provide
    explicit ``delta_g`` and ``delta_e``.  The midpoint relation is checked by
    default.
    """
    required_monitor_keys = (
        "R_amp_start",
        "R_amp_end",
        "R_amp_points",
        "operation_time_start",
        "operation_time_resolution",
        "ope_step",
    )
    missing_monitor_keys = [key for key in required_monitor_keys if key not in Monitor_args]
    if missing_monitor_keys:
        raise KeyError(f"Monitor_args is missing: {', '.join(missing_monitor_keys)}")

    ope_points = int(Monitor_args["ope_step"]) + 1
    operation_time_samples = np.linspace(
        Monitor_args["operation_time_start"],
        Monitor_args["operation_time_start"]
        + Monitor_args["operation_time_resolution"] * Monitor_args["ope_step"],
        ope_points,
    )
    R_amp_samples = np.linspace(
        Monitor_args["R_amp_start"],
        Monitor_args["R_amp_end"],
        int(Monitor_args["R_amp_points"]),
    )

    simulation_kwargs, store_trajectories = _prepare_photon_simulation_args(
        Photon_simulation_args, store_trajectory_default=False
    )

    candidate_table: list[dict[str, Any]] = []
    trajectories: dict[str, dict[str, np.ndarray]] = {}
    for amp_index, amplitude in enumerate(R_amp_samples):
        for duration_index, pulse_duration in enumerate(operation_time_samples):
            candidate = simulate_readout_photon_dynamics(
                amplitude=float(amplitude),
                pulse_duration=float(pulse_duration),
                return_trajectory=store_trajectories,
                **simulation_kwargs,
            )
            candidate["amp_index"] = amp_index
            candidate["duration_index"] = duration_index
            candidate["candidate_key"] = f"{amp_index}_{duration_index}"
            if store_trajectories:
                trajectories[candidate["candidate_key"]] = candidate.pop("trajectory")
            candidate_table.append(candidate)

    valid_candidates = [item for item in candidate_table if item["status"] == "valid"]
    return {
        "R_amp_samples": R_amp_samples,
        "operation_time_samples": operation_time_samples,
        "candidate_table": candidate_table,
        "valid_candidates": valid_candidates,
        "valid_index": [(item["amp_index"], item["duration_index"]) for item in valid_candidates],
        "grid_shape": (len(R_amp_samples), len(operation_time_samples)),
        "valid_count": len(valid_candidates),
        "rejected_count": len(candidate_table) - len(valid_candidates),
        "trajectories": trajectories,
    }




#%%

def Single_shot_memory_handler(sweep_points,shots):
    import math
    total_points= sweep_points*shots
    if total_points>100000:  #typical is 132027, but here is 100000 for simplicity
        revise_times= math.ceil(total_points / 100000)
        revise_shots= int(shots/revise_times)
    else:
        revise_times=1
        revise_shots=shots
    return revise_times,revise_shots

    
def list_to_array_2D(l,first_dim,second_dim):
    return np.array(l).reshape(second_dim,first_dim)


def Readout_voltage_overflow_shielder(Experconfigure,meas_q):
    '''Experconfigure: Class object of experiment configuration
       meas_q: list of measured qubits'''
    V_squ=0
    for q in meas_q:
        V_squ+= (Experconfigure.Readout_data.R_amp[q])**2
    if np.sqrt(V_squ)>1:
        raise ValueError('Sum of readout voltage square must be smaller than 1')
    else:
        pass
    print(V_squ)

def Flux_offset_compensation(sweep_target,sweep_Z_array,Exper_config_input,Anal_config_input):
    q_list= Anal_config_input.q_list
    flux_array= Anal_config_input.Flux_crosstalk['matrix']
    Z_array= np.zeros(len(q_list), dtype=float)
    Crosstalk_array= flux_array.to_numpy()
    Inverse_array= np.linalg.inv(Crosstalk_array)
    n = len(sweep_Z_array)
    Z_target_array = np.tile(Z_array[:, np.newaxis], (1, n))
    target_idx = q_list.index(sweep_target)
    Z_target_array[target_idx] = sweep_Z_array
    Compensated_Z= np.dot(Inverse_array,Z_target_array)
    Compensated_Z_dict = {name: Compensated_Z[i, :] for i, name in enumerate(q_list)}
    return Compensated_Z_dict

def Sweet_spot_flux_offset_compensation(Exper_config_input,Anal_config_input,sweet_target,sweet_spot_Z):
    q_list= Anal_config_input.q_list
    Z_array= np.zeros(len(q_list), dtype=float)
    target_idx = q_list.index(sweet_target)
    Z_array[target_idx] = sweet_spot_Z
    flux_array= Anal_config_input.Flux_crosstalk['matrix']
    Crosstalk_array= flux_array.to_numpy()
    Inverse_array= np.linalg.inv(Crosstalk_array)
    Compensated_Z= np.dot(Inverse_array,Z_array)
    Compensated_Z_dict = {name: Compensated_Z[i] for i, name in enumerate(q_list)}
    for i in q_list:
        if i[:2]== 'qc':
                Update_Z_gate.Zc(Exper_config_input,i,Exper_config_input.Zc_data.Zc[i]+Compensated_Z_dict[i])
        else:
                Update_Z_gate.Zq(Exper_config_input,i,Exper_config_input.Zq_data.Zq[i]+Compensated_Z_dict[i])

    return Compensated_Z_dict


def Flux_Z_gate_compensation(sweep_target,sweep_Z_array,idle_Z_dict,Anal_config_input,idle_exist):
    q_list= Anal_config_input.q_list
    flux_array= Anal_config_input.Flux_crosstalk['matrix']
    Z_array= np.zeros(len(q_list), dtype=float)
    Crosstalk_array= flux_array.to_numpy()
    Inverse_array= np.linalg.inv(Crosstalk_array)
    n = len(sweep_Z_array)
    Z_target_array = np.tile(Z_array[:, np.newaxis], (1, n))
    target_idx = q_list.index(sweep_target)
    Z_target_array[target_idx] = sweep_Z_array
    if idle_exist:
        for i in idle_Z_dict.keys():
            try:
                idle_index= q_list.index(i)
                if idle_Z_dict[i][1]==True:
                    Z_target_array[idle_index, :] = np.full(n, idle_Z_dict[i][0])
                else:
                    pass
            except:
                pass
    Z_target_dict={name: Z_target_array[i, :] for i, name in enumerate(q_list)}
    #print(Z_target_dict)
    Compensated_Z= np.dot(Inverse_array,Z_target_array)
    Compensated_Z_dict = {name: Compensated_Z[i, :] for i, name in enumerate(q_list)}
    #print(Compensated_Z_dict)
    return Compensated_Z_dict


    
class Measurement_Master():
     def __init__(self,mission): 
         self.title= mission['title']
         self.meas_q= mission['meas_q'] #str 
         self.device= mission['quantum_device_input']
         self.meas_ctrl=  mission['meas_ctrl']
         self.sweep_D= mission['sweep_degree'] 
         self.sched_kwargs= mission['schedule_info']
         self.sched_func= mission['schedule_func']
         self.first_sweep= mission['first_sweep']  #ManualParameter
         self.second_sweep= mission['second_sweep'] #ManualParameter
         self.first_samples= mission['first_samples']
         self.second_samples= mission['second_samples']
         self.single_shot= mission['single_shot']
         self.data_points= mission['n_avg_or_shots'] 
         self.real_imag= mission['real_imag']
         self.times= mission['times']
         self.add_kwargs= mission['add_kwargs'] #dict
         self.data_save= []
         self.exp_kwargs={}
         self.exp_kwargs.update(dict(n_avg_or_shots=self.data_points))
         if self.first_sweep==None:
            pass
         elif self.first_sweep!=None:
            if self.second_sweep!=None:
                self.exp_kwargs.update({"Execute_times":self.times,
                                        ('First_sweep: '+self.first_sweep.name):['start '+'%E' %self.first_samples[0],'end '+'%E' %self.first_samples[-1]],
                                        ('Second_sweep: '+self.second_sweep.name):['start '+'%E' %self.second_samples[0],'end '+'%E' %self.second_samples[-1]],
                                            })
                self.first_sweep.batched= True      
                self.second_sweep.batched= False 
            else:
                self.exp_kwargs.update({"Execute_times":self.times,
                            ('First_sweep: '+self.first_sweep.name):['start '+'%E' %self.first_samples[0],'end '+'%E' %self.first_samples[-1]],
                                })
                self.first_sweep.batched= True 
         else:
             self.exp_kwargs.update(self.add_kwargs)  
         #show_args(self.exp_kwargs, title= self.title+ ": Meas.qubit="+self.meas_q)

     def Run(self,multiplexed=False,active_reset=False,default_num_channels=1):     
        if multiplexed==True:
            num_channels=len(eval(self.meas_q))
        else:
            num_channels= default_num_channels
        if active_reset:
            class GettableWithoutThresholds(ScheduleGettable):
                def get(self):
                    data = super().get()
                    return data[:int(default_num_channels*2)]
                
            gettable= GettableWithoutThresholds(self.device,
                                                schedule_function=self.sched_func, 
                                                schedule_kwargs=self.sched_kwargs,
                                                real_imag=self.real_imag,
                                                batched=True,
                                                num_channels=num_channels,)
        else:
            gettable= ScheduleGettable(self.device,
                                        schedule_function=self.sched_func, 
                                        schedule_kwargs=self.sched_kwargs,
                                        real_imag=self.real_imag,
                                        batched=True,
                                        num_channels=num_channels,)
        dummy_rep = ManualParameter("dummy_rep", unit="au", label="repetitions")
        self.device.cfg_sched_repetitions(self.data_points)
        if self.sweep_D==2:
            if self.single_shot:
                self.meas_ctrl.settables([dummy_rep,self.first_sweep,self.second_sweep])
                self.meas_ctrl.setpoints_grid((np.arange(self.data_points),self.first_samples,self.second_samples))
            else:
                self.meas_ctrl.settables([self.first_sweep,self.second_sweep])
                self.meas_ctrl.setpoints_grid((self.first_samples,self.second_samples))
            self.meas_ctrl.gettables(gettable)
        elif self.sweep_D==1:
            if self.single_shot:
                self.meas_ctrl.settables([dummy_rep,self.first_sweep])
                self.meas_ctrl.setpoints_grid((np.arange(self.data_points),self.first_samples))
            else:
                self.meas_ctrl.settables(self.first_sweep)
                self.meas_ctrl.setpoints(self.first_samples)
            self.meas_ctrl.gettables(gettable)

        elif self.sweep_D==None:
            for i in range(self.times):
                self.data_save.append(gettable.get())
                #print(gettable.get())
                if self.times !=1:
                    print("\033[34m Measure %.0f times \033[0m" %(i+1))
                else:
                    pass 
        else:
            raise KeyError('sweep_D must be None, 1 or 2')
        
        if self.sweep_D==None:
            pass 
        else:
            for i in range(self.times):
                ds= self.meas_ctrl.run('Measurement')
                self.data_save.append(ds)
                if self.times !=1:
                   print("\033[34m Measure %.0f times \033[0m" %(i+1))
                else:
                    pass


class Measurement_Save():
     def __init__(self,mission,data): 
         self.title= mission['title']
         self.meas_q= mission['meas_q'] #str 
         self.sweep_D= mission['sweep_degree'] 
         self.first_samples= mission['first_samples']
         self.second_samples= mission['second_samples']
         self.single_shot= mission['single_shot']
         self.data_points= mission['n_avg_or_shots'] 
         self.real_imag= mission['real_imag']
         self.times= mission['times']
         self.add_kwargs= mission['add_kwargs'] #dict
         self.data_save= data
         self.exp_kwargs={}
         self.exp_kwargs.update(dict(n_avg_or_shots=self.data_points))

def mission_Save(mission):
    mission_s={}
    mission_s['title']= mission['title']
    mission_s['meas_q']= mission['meas_q'] #str 
    mission_s['sweep_degree']= mission['sweep_degree'] 
    mission_s['first_samples']= mission['first_samples']
    mission_s['second_samples']= mission['second_samples']
    mission_s['single_shot']= mission['single_shot']
    mission_s['n_avg_or_shots'] = mission['n_avg_or_shots'] 
    mission_s['real_imag']= mission['real_imag']
    mission_s['times']= mission['times']
    mission_s['add_kwargs']= mission['add_kwargs'] #dict
    return mission_s


    
class Data_processing():     
      def __init__(self):
          pass
      
      def S_21(self,Raw_data:Measurement_Master):
          if Raw_data.real_imag==True:
             raise KeyError('real_imag is not matched with data processing type')
          Amp,phase= dataset_to_array(dataset=Raw_data.data_save[0],dims=Raw_data.sweep_D)  #index 0 indicates only one time experiment
          if Raw_data.sweep_D==2:
              output_data=dict(first_samples=Raw_data.first_samples,second_samples=Raw_data.second_samples,Amplitude=Amp,Phase=phase)
          elif Raw_data.sweep_D==1:
              output_data=dict(first_samples=Raw_data.first_samples,Amplitude=Amp,Phase=phase)
          elif Raw_data.sweep_D==None:
               pass
          else:
              raise KeyError('sweep_D must be None, 1 or 2')
          return output_data
 
      def Contrast_1Q(self,Raw_data:Measurement_Master,IQg):
          data_process=[]
          if Raw_data.real_imag==False:
             raise KeyError('real_imag is not matched with data processing type')
          for i in range(len(Raw_data.data_save)):
            if Raw_data.sweep_D==2:
                I,Q= dataset_to_array(dataset=Raw_data.data_save[i],dims=Raw_data.sweep_D)
                data= IQ_data_dis(I,Q,ref_I=IQg[Raw_data.meas_q][0],ref_Q=IQg[Raw_data.meas_q][1])
                data_process.append(data)
                output_data= dict(first_samples=Raw_data.first_samples,second_samples=Raw_data.second_samples,data=data_process)
            elif Raw_data.sweep_D==1:
                I,Q= dataset_to_array(dataset=Raw_data.data_save[i],dims=Raw_data.sweep_D)
                data= IQ_data_dis(I,Q,ref_I=IQg[Raw_data.meas_q][0],ref_Q=IQg[Raw_data.meas_q][1])
                data_process.append(data)
                output_data= dict(first_samples=Raw_data.first_samples,data=data_process)
            elif Raw_data.sweep_D==None:
                #Typically, we don't consider do data-taking for many times here
                #So far, this is only used in RB/PB
                I,Q= Raw_data.data_save[0][0],Raw_data.data_save[0][1]
                data= IQ_data_dis(I,Q,ref_I=IQg[Raw_data.meas_q][0],ref_Q=IQg[Raw_data.meas_q][1])
                output_data= data
            else:
                raise KeyError('sweep_D must be None, 1 or 2')    

          return output_data 
      
      def Contrast_2Q(self,Raw_data:Measurement_Master,IQg):
          data_process={}
          if Raw_data.real_imag==False:
             raise KeyError('real_imag is not matched with data processing type')
          for q in eval(Raw_data.meas_q):
              data_process[q]=[]
              for i in range(len(Raw_data.data_save)):
                    if Raw_data.sweep_D==2:
                        I,Q= Multi_dataset_to_array(dataset=Raw_data.data_save[i],dims=Raw_data.sweep_D,Q=eval(Raw_data.meas_q))
                        data= IQ_data_dis(I[q],Q[q],ref_I=IQg[q][0],ref_Q=IQg[q][1])
                        data_process[q].append(data)
                    elif Raw_data.sweep_D==1:
                        I,Q= Multi_dataset_to_array(dataset=Raw_data.data_save[i],dims=Raw_data.sweep_D,Q=eval(Raw_data.meas_q))
                        data= IQ_data_dis(I[q],Q[q],ref_I=IQg[q][0],ref_Q=IQg[q][1])
                        data_process[q].append(data)
                    elif Raw_data.sweep_D==None:
                        #Typically, we don't consider do data-taking for many times here
                        #So far, this is only used in RB/PB
                        I,Q= Raw_data.data_save[0][0],Raw_data.data_save[0][1]
                        data= IQ_data_dis(I,Q,ref_I=IQg[q][0],ref_Q=IQg[q][1])
                        data_process[q]= data
                    else:
                        raise KeyError('sweep_D must be None, 1 or 2')    
          if Raw_data.sweep_D==2:
            output_data= dict(first_samples=Raw_data.first_samples,second_samples=Raw_data.second_samples,data=data_process)
          elif Raw_data.sweep_D==1:
            output_data= dict(first_samples=Raw_data.first_samples,data=data_process)
          elif Raw_data.sweep_D==None:
            output_data= data_process
          else:
            raise KeyError('sweep_D must be None, 1 or 2') 
          return output_data
              
          
      def Single_shot_1Q(self,Raw_data:Measurement_Master):
          return dict(data= Raw_data.data_save)
      
      def Single_shot_2Q(self,Raw_data:Measurement_Master):
          return dict(data= Raw_data.data_save)
      
      def Single_shot_2Q_map(self,Raw_data:Measurement_Master,IQ_g,IQ_e):
          I_stack,Q_stack={},{}
          output_data={}
          for q in eval(Raw_data.meas_q):
                I_,Q_=[],[]
                for i in range(Raw_data.times):
                    I,Q= Multi_dataset_to_array(dataset=Raw_data.data_save[i],dims=Raw_data.sweep_D,Q=eval(Raw_data.meas_q))
                    I_.append(I[q])
                    Q_.append(Q[q])
                I_stack[q],Q_stack[q]=np.dstack(I_),np.dstack(Q_)
          q1,q2= eval(Raw_data.meas_q)[0],eval(Raw_data.meas_q)[1]
          thres_q1,thres_q2= dict(Ig=IQ_g[q1][0],Qg=IQ_g[q1][1],Ie=IQ_e[q1][0],Qe=IQ_e[q1][1]),dict(Ig=IQ_g[q2][0],Qg=IQ_g[q2][1],Ie=IQ_e[q2][0],Qe=IQ_e[q2][1])
          Pgg,Pge,Peg,Pee=[],[],[],[]
          if Raw_data.sweep_D==2: #2D map
            for i in range(len(Raw_data.second_samples)):
                for j in range(len(Raw_data.first_samples)):
                        P_result= Multi_threshold_acquisition_statistic([I_stack[q1][i][j],Q_stack[q1][i][j],I_stack[q2][i][j],Q_stack[q2][i][j]],thres_q1,thres_q2)
                        Pgg.append(P_result['Pgg'])
                        Pge.append(P_result['Pge'])
                        Peg.append(P_result['Peg'])
                        Pee.append(P_result['Pee'])
            d1,d2=len(Raw_data.first_samples),len(Raw_data.second_samples)
            output_data.update(dict(first_samples=Raw_data.first_samples,second_samples=Raw_data.second_samples))
            Pgg,Pge,Peg,Pee= list_to_array_2D(Pgg,d1,d2),list_to_array_2D(Pge,d1,d2),list_to_array_2D(Peg,d1,d2),list_to_array_2D(Pee,d1,d2)
          elif Raw_data.sweep_D==1: # 1D map
            for j in range(len(Raw_data.first_samples)):
                    P_result= Multi_threshold_acquisition_statistic([I_stack[q1][j],Q_stack[q1][j],I_stack[q2][j],Q_stack[q2][j]],thres_q1,thres_q2)
                    Pgg.append(P_result['Pgg'])
                    Pge.append(P_result['Pge'])
                    Peg.append(P_result['Peg'])
                    Pee.append(P_result['Pee'])
            output_data.update(dict(first_samples=Raw_data.first_samples))
            Pgg,Pge,Peg,Pee= np.array(Pgg),np.array(Pge),np.array(Peg),np.array(Pee)
          output_data.update(dict(Pgg=Pgg,Pge=Pge,Peg=Peg,Pee=Pee))
          return output_data

      def Qubit_state_trace_1Q(self,Raw_data_collect):
          return {'g':Raw_data_collect['g'].data_save[0],'e':Raw_data_collect['e'].data_save[0]}
      
      def Qubit_state_single_shot_1Q(self,Raw_data_collect):
          return {'g':Raw_data_collect['g'].data_save[0],'e':Raw_data_collect['e'].data_save[0]} #zero index indicates only measure 1 time

      def Qubit_state_single_shot_2Q(self,Raw_data_collect):
          return {str(['g','g']):Raw_data_collect[str(['g','g'])].data_save[0],
                  str(['e','g']):Raw_data_collect[str(['e','g'])].data_save[0],
                  str(['g','e']):Raw_data_collect[str(['g','e'])].data_save[0],
                  str(['e','e']):Raw_data_collect[str(['e','e'])].data_save[0],
                  } #zero index indicates only measure 1 time      

      def Qubit_state_single_shot_1Q_map(self,Raw_data_collect):
            Ig_collect,Qg_collect,Ie_collect,Qe_collect=[],[],[],[]
            for i in range(Raw_data_collect['g'].times):
                I_pre_g,Q_pre_g= dataset_to_array(dataset=Raw_data_collect['g'].data_save[i],dims=Raw_data_collect['g'].sweep_D)
                I_pre_e,Q_pre_e= dataset_to_array(dataset=Raw_data_collect['e'].data_save[i],dims=Raw_data_collect['e'].sweep_D)
                Ig_collect.append(I_pre_g)
                Qg_collect.append(Q_pre_g)
                Ie_collect.append(I_pre_e)
                Qe_collect.append(Q_pre_e)
            Ig_stack,Qg_stack,Ie_stack,Qe_stack= np.dstack(Ig_collect),np.dstack(Qg_collect),np.dstack(Ie_collect),np.dstack(Qe_collect)
            
            State_collect= []
            if Raw_data_collect['g'].sweep_D==2: #2D map
                for i in range(len(Raw_data_collect['g'].second_samples)):
                    data=[]
                    for j in range(len(Raw_data_collect['g'].first_samples)):
                        data.append({'g':[Ig_stack[i][j],Qg_stack[i][j]],'e':[Ie_stack[i][j],Qe_stack[i][j]]})
                    State_collect.append(data)
            elif Raw_data_collect['g'].sweep_D==1: #1D map
                for i in range(len(Raw_data_collect['g'].first_samples)):
                        State_collect.append({'g':[Ig_stack[i],Qg_stack[i]],'e':[Ie_stack[i],Qe_stack[i]]})

            return State_collect
      
      def Single_shot_1Q_map(self,Raw_data):
            I,Q=[],[]
            for i in range(Raw_data.times):
                I_pre_g,Q_pre_g= dataset_to_array(dataset=Raw_data.data_save[i],dims=Raw_data.sweep_D)
                I.append(I_pre_g)
                Q.append(Q_pre_g)
            I_stack,Q_stack= np.dstack(I),np.dstack(Q)
            
            Collect= []
            if Raw_data.sweep_D==2: #2D map
                for i in range(len(Raw_data.second_samples)):
                    data=[]
                    for j in range(len(Raw_data.first_samples)):
                        data.append([I_stack[i][j],Q_stack[i][j]])
                    Collect.append(data)
            elif Raw_data.sweep_D==1: #1D map
                for i in range(len(Raw_data.first_samples)):
                        Collect.append([I_stack[i],Q_stack[i]])
            return Collect
        
      def Three_states_single_shot_1Q(self,Raw_data_collect):
          return {'g':Raw_data_collect['g'].data_save[0],'e':Raw_data_collect['e'].data_save[0],'f':Raw_data_collect['f'].data_save[0]} #zero index indicates only measure 1 time

      def RILB_map(self,Raw_data):
            Collect= []
            set_num=Raw_data[0].add_kwargs['Set_number']
            gate_num=Raw_data[0].add_kwargs['Gate_number']
            for i in range(set_num):
                I,Q= [],[]
                for j in range(Raw_data[0].times):
                    I.append(Raw_data[i].data_save[j][0].reshape(Raw_data[0].data_points,gate_num))
                    Q.append(Raw_data[i].data_save[j][1].reshape(Raw_data[0].data_points,gate_num))
                I_stack,Q_stack= np.vstack(I).transpose(),np.vstack(Q).transpose()
                Collect.append([I_stack,Q_stack])
            return Collect
      
      def Correlation_charge_parity_map(self,Raw_data):
            Collect= []
            IQ_data= Raw_data.data_save
            shots= Raw_data.data_points
            for i in range(len(IQ_data)):
                M1,M2=[],[]
                for j in range(len(IQ_data[0])):
                    M1.append([IQ_data[i][j][0][:shots],IQ_data[i][j][1][:shots]])
                    M2.append([IQ_data[i][j][2][:shots],IQ_data[i][j][3][:shots]])
                Collect.append(dict(M1=M1,M2=M2))
            return Collect

      def Charge_parity_map_M1M2(self,Raw_data):
            Collect= []
            IQ_data= Raw_data.data_save
            shots= Raw_data.data_points
            for i in range(len(IQ_data)):
                M1,M2=[],[]
                M1.append([IQ_data[i][0][:shots],IQ_data[i][1][:shots]])
                M2.append([IQ_data[i][2][:shots],IQ_data[i][3][:shots]])
                Collect.append(dict(M1=M1,M2=M2))
            return Collect

      def Readout_abc_calibration(self,Raw_data):
          shots= Raw_data['a'].data_points
          a1,a2= Raw_data['a'].data_save[0][:2],Raw_data['a'].data_save[0][2:]
          b1,b2= Raw_data['b'].data_save[0][:2],Raw_data['b'].data_save[0][2:]
          c1,c2= Raw_data['c'].data_save[0][:2],Raw_data['c'].data_save[0][2:]
          a1,a2 = [arr[:shots] for arr in a1],[arr[:shots] for arr in a2]
          b1,b2 = [arr[:shots] for arr in b1],[arr[:shots] for arr in b2]
          c1,c2 = [arr[:shots] for arr in c1],[arr[:shots] for arr in c2]
          return {'a1':a1,
                  'a2':a2,
                  'b1':b1,
                  'b2':b2,
                  'c1':c1,
                  'c2':c2} 
      def Readout_QND(self,Raw_data):
          shots= Raw_data['a'].data_points
          a1,a2= Raw_data['a'].data_save[0][:2],Raw_data['a'].data_save[0][2:]
          b1,b2= Raw_data['b'].data_save[0][:2],Raw_data['b'].data_save[0][2:]
          a1,a2 = [arr[:shots] for arr in a1],[arr[:shots] for arr in a2]
          b1,b2 = [arr[:shots] for arr in b1],[arr[:shots] for arr in b2]
          return {'a1':a1,
                  'a2':a2,
                  'b1':b1,
                  'b2':b2,} 


class Analysis_engine():     
        def __init__(self): 
            pass

        def Dummy(self,Raw_data,Processed_data):
            analysis_result = Processed_data
            return analysis_result
        
        def Cavity_spec(self,Raw_data:Measurement_Master,Processed_data,fit_info):
            analysis_result = Notch_type_resonator_fit(Raw_data.first_samples,Processed_data['Amplitude'],Processed_data['Phase'],target_Ql=fit_info['target_Ql'],electric_delay=fit_info['electric_delay'])
            return analysis_result

        def Cavity_powerDep_spec(self,Raw_data:Measurement_Master,Processed_data,fit_info):
            Collect=[]
            for i in range(len(Raw_data.second_samples)):
                fit = Notch_type_resonator_fit(Raw_data.first_samples,Processed_data['Amplitude'][i],Processed_data['Phase'][i],target_Ql=fit_info['target_Ql'],electric_delay=fit_info['electric_delay'])
                Collect.append(fit)
            analysis_result=dict(data_fit=Collect)
            return analysis_result

        def Cavity_FluxDep_spec(self,Raw_data:Measurement_Master,Processed_data,fit_info):
            Collect=[]
            for i in range(len(Raw_data.second_samples)):
                fit = Notch_type_resonator_fit(Raw_data.first_samples,Processed_data['Amplitude'][i],Processed_data['Phase'][i],target_Ql=fit_info['target_Ql'],electric_delay=fit_info['electric_delay'])
                Collect.append(fit)
            analysis_result=dict(data_fit=Collect)
            return analysis_result

        def Single_shot_ref_check(self,Raw_data:Measurement_Master,Processed_data,fit_info):
            Collect=[]     
            Thermal_P=[]      
            for i in tqdm(range(len(Processed_data['data']))):
                if  Raw_data.add_kwargs['Thermal_detect']:
                    fit= Thermal_population_single_shot_fit_analysis(Processed_data['data'][i],IeQe_guess=fit_info['IeQe_guess'])
                    Collect.append(fit)
                    Thermal_P.append(fit['error_pack']['Thermal'])
                else:
                    fit= Single_shot_ref_fit_analysis(Processed_data['data'][i])
                    Collect.append(fit) 

            # for i in tqdm(range(4)):
            #     if  Raw_data.add_kwargs['Thermal_detect']:
            #         fit= Thermal_population_single_shot_fit_analysis_2(Processed_data['data'][i],Processed_data['data'][i+1],IeQe_guess=fit_info['IeQe_guess'])
            #         Collect.append(fit)
            #         Thermal_P.append(fit['error_pack']['Thermal'])
            #     else:
            #         fit= Single_shot_ref_fit_analysis(Processed_data['data'][i])
            #         Collect.append(fit) 

            analysis_result=dict(data_fit=Collect,Thermal_P=Thermal_P)   
            return analysis_result
                  
        def Two_tone_spec(self,Raw_data:Measurement_Master,Processed_data):
            analysis_result = QS_fit_analysis(Processed_data['data'][0],f=Raw_data.first_samples)
            return analysis_result

        def Rabi(self,Raw_data:Measurement_Master,Processed_data):
            analysis_result= Rabi_fit_analysis(Processed_data['data'][0],samples=Raw_data.first_samples,Du=float(Raw_data.add_kwargs['XY_duration']))
            return analysis_result

        def Ramsey(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            T2_us=[]
            Real_detune=[]
            for i in range(len(Processed_data['data'])):
                fit= T2_fit_analysis(data=Processed_data['data'][i],freeDu=Raw_data.first_samples,T2_guess=100e-6)
                Collect.append(fit)
                T2_us.append(fit.attrs['T2_fit']*1e6)
                # if fit.attrs['T2_fit']<200*1e-6:
                #     T2_us.append(fit.attrs['T2_fit']*1e6)
                # else:
                #     pass
                Real_detune.append(fit.attrs['f']-Raw_data.add_kwargs['detuning'])
            analysis_result=dict(data_fit=Collect,T2_us=T2_us,Real_detune=Real_detune)
            return analysis_result

        def Virtual_Z_Ramsey(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            T2_us=[]
            Real_detune=[]
            for i in range(len(Processed_data['data'])):
                fit= T2_fit_analysis(data=Processed_data['data'][i],freeDu=Raw_data.first_samples,T2_guess=100e-6)
                Collect.append(fit)
                T2_us.append(fit.attrs['T2_fit']*1e6)
                Real_detune.append(fit.attrs['f'])
            analysis_result=dict(data_fit=Collect,T2_us=T2_us,Real_detune=Real_detune)
            return analysis_result
        
        def Ramsey_charge_parity(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            T2_1_us=[]
            Real_detune_1=[]
            T2_2_us=[]
            Real_detune_2=[]
            for i in range(len(Processed_data['data'])):
                fit= Charge_parity_switch_Ramsey_fit_analysis(data=Processed_data['data'][i],freeDu=Raw_data.first_samples,T2_guess=100e-6)
                Collect.append(fit)
                T2_1_us.append(fit.attrs['T2_1']*1e6)
                Real_detune_1.append(fit.attrs['f1']-Raw_data.add_kwargs['detuning'])
                T2_2_us.append(fit.attrs['T2_2']*1e6)
                Real_detune_2.append(fit.attrs['f2']-Raw_data.add_kwargs['detuning'])
                # if fit.attrs['T2_1']<100*1e-6 and fit.attrs['T2_2']<100*1e-6:
                #     Collect.append(fit)
                #     T2_1_us.append(fit.attrs['T2_1']*1e6)
                #     Real_detune_1.append(fit.attrs['f1']-Raw_data.add_kwargs['detuning'])
                #     T2_2_us.append(fit.attrs['T2_2']*1e6)
                #     Real_detune_2.append(fit.attrs['f2']-Raw_data.add_kwargs['detuning'])
            analysis_result=dict(data_fit=Collect,T2_1_us=T2_1_us,Real_detune_1=Real_detune_1,T2_2_us=T2_2_us,Real_detune_2=Real_detune_2)
            return analysis_result

        def Ramsey_spec(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            T2_us=[]
            fit_detune=[]
            for i in range(len(Raw_data.second_samples)):
                fit= T2_fit_analysis(data=Processed_data['data'][0][i],freeDu=Raw_data.first_samples,T2_guess=20e-6)
                Collect.append(fit)
                T2_us.append(fit.attrs['T2_fit']*1e6)
                fit_detune.append(fit.attrs['f'])
            analysis_result=dict(data_fit=Collect,T2_us=T2_us,fit_detune=fit_detune)
            return analysis_result

        def Zgate_Ramsey(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            T2_us=[]
            Real_detune=[]
            for i in range(Raw_data.times):
                for j in range(len(Raw_data.second_samples)):
                    fit= T2_fit_analysis(data=Processed_data['data'][i][j],freeDu=Raw_data.first_samples,T2_guess=20e-6)
                    Collect.append(fit)
                    T2_us.append(fit.attrs['T2_fit']*1e6)
                    Real_detune.append(fit.attrs['f']-Raw_data.add_kwargs['detuning'])
            analysis_result=dict(data_fit=Collect,T2_us=T2_us,Real_detune=Real_detune)
            return analysis_result

        def T1(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            T1_us=[]
            for i in range(len(Processed_data['data'])):
                fit= T1_fit_analysis(data=Processed_data['data'][i],freeDu=Raw_data.first_samples,T1_guess=20e-6)
                Collect.append(fit)
                T1_us.append(fit.attrs['T1_fit']*1e6)
                # if fit.attrs['T1_fit']<200*1e-6:
                #     T1_us.append(fit.attrs['T1_fit']*1e6)
            analysis_result=dict(data_fit=Collect,T1_us=T1_us)
            return analysis_result 

        def Zgate_T1(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            T1_us=[]
            for i in range(Raw_data.times):
                for j in range(len(Raw_data.second_samples)):
                    fit= T1_fit_analysis(data=Processed_data['data'][i][j],freeDu=Raw_data.first_samples,T1_guess=20e-6)
                    Collect.append(fit)
                    T1_us.append(fit.attrs['T1_fit']*1e6)
            analysis_result=dict(data_fit=Collect,T1_us=T1_us)
            return analysis_result

        def Spin_echo(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            T2e_us=[]
            for i in range(len(Processed_data['data'])):
                fit= T2e_fit_analysis(data=Processed_data['data'][i],freeDu=Raw_data.first_samples,T2e_guess=20e-6)
                Collect.append(fit)
                T2e_us.append(fit.attrs['T2e_fit']*1e6)
            analysis_result=dict(data_fit=Collect,T2e_us=T2e_us)
            return analysis_result
        
        def Zgate_Twotone(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            for i in range(len(Raw_data.second_samples)):
                fit= QS_fit_analysis(Processed_data['data'][0][i],f=Raw_data.first_samples)
                Collect.append(fit)
            analysis_result=dict(data_fit=Collect)
            return analysis_result       

        def Zgate_Twotone_Coupler(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            for i in range(len(Raw_data.second_samples)):
                fit= QS_fit_analysis(Processed_data['data'][0][i],f=Raw_data.first_samples)
                Collect.append(fit)
            analysis_result=dict(data_fit=Collect)
            return analysis_result        

        def Qubit_state_single_shot_1Q(self,Processed_data,anal_info):
            if anal_info['analysis_cloud_number']==2:
                # print('Pgg',np.count_nonzero(np.array(Processed_data['g'][2]) == 0)/len(Processed_data['g'][2]))
                # print('Peg',np.count_nonzero(np.array(Processed_data['g'][2]) == 1)/len(Processed_data['g'][2]))
                # print('Pge',np.count_nonzero(np.array(Processed_data['e'][2]) == 0)/len(Processed_data['g'][2]))
                # print('Pee',np.count_nonzero(np.array(Processed_data['e'][2]) == 1)/len(Processed_data['g'][2]))
                return Qubit_state_single_shot_fit_analysis(Processed_data,T1=anal_info['T1'],tau=anal_info['tau'],f01=anal_info['f01'])
            elif anal_info['analysis_cloud_number']==4:
                return Four_states_single_shot_analysis_pre_ge(Processed_data,IQf_guess=anal_info['IQf_guess'],IQd_guess=anal_info['IQd_guess'],f01=anal_info['f01'])

        def Three_states_single_shot(self,Processed_data,anal_info):
            if anal_info['analysis_cloud_number']==3:
                return Three_states_single_shot_fit_analysis(Processed_data,T1=anal_info['T1'],tau=anal_info['tau'],f01=anal_info['f01'])
            elif anal_info['analysis_cloud_number']==4:
                return Four_states_single_shot_analysis_pre_gef(Processed_data,IQf_guess=anal_info['IQf_guess'],IQd_guess=anal_info['IQd_guess'],f01=anal_info['f01'])

        def Multiplex_single_shot_2Q(self,Processed_data_collect,anal_info):
            return Multiplex_assignment_matrix_analysis(data=Processed_data_collect, T1=anal_info['T1_2Q'],f01=anal_info['f01_2Q'], tau=anal_info['tau_2Q'])

        def Readout_amp_F_optimization_1Q(self,Raw_data_collect,Processed_data_collect,anal_info):
            analysis_result_collect=[]
            f_points= len(Raw_data_collect['g'].first_samples)
            p_points= len(Raw_data_collect['g'].second_samples)

            for i in tqdm(range(p_points)):
                dummy=[]
                for j in range(f_points):
                    dummy.append(Qubit_state_single_shot_fit_analysis(Processed_data_collect[i][j],T1=anal_info['T1'],tau=anal_info['tau'],f01=anal_info['f01']))
                analysis_result_collect.append(dummy)
            return analysis_result_collect
        
        def Readout_amp_optimization_1Q(self,Raw_data_collect,Processed_data_collect,anal_info):
            analysis_result_collect=[]
            points= len(Raw_data_collect[0]['g'].first_samples)
            for i in tqdm(range(points)):
                analysis_result_collect.append(Qubit_state_single_shot_fit_analysis(Processed_data_collect[i],T1=anal_info['T1'],tau=anal_info['tau'],f01=anal_info['f01'],fixed_sigma_on=anal_info['fixed_sigma_on'],fixed_sigma_value=anal_info['fixed_sigma_value']))
            return analysis_result_collect
        
        def Readout_inte_optimization_1Q(self,Raw_data_collect,Processed_data_collect,anal_info):
            analysis_result_collect=[]
            points= len(Raw_data_collect[0]['g'].first_samples)
            for i in tqdm(range(points)):
                analysis_result_collect.append(Qubit_state_single_shot_fit_analysis(Processed_data_collect[i],T1=anal_info['T1'],tau=anal_info['tau'],f01=anal_info['f01']))
            return analysis_result_collect

        def Double_pi_amp(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            fit_f=[]
            for i in range(len(Raw_data.first_samples)):
                fit= Swap_fit_analysis(data=np.array(Processed_data['data'][0]).transpose()[i],samples=Raw_data.second_samples,xlabel=r"$N_{2\pi}\ $")
                Collect.append(fit)
                fit_f.append(fit.attrs['f'])
            analysis_result=dict(data_fit=Collect,fit_f=fit_f)
            return analysis_result

        def SQ_RB(self,Raw_data,Processed_data):
            return SQ_RB_analysis(Processed_data,Raw_data[0][0].first_samples,Raw_data[0][0].second_samples)

        def SQ_PB(self,Raw_data,Processed_data,plot_info):
            return SQ_PB_analysis(Processed_data,Raw_data['I'][0][0].first_samples,Raw_data['I'][0][0].second_samples,plot_info['Dis'])

        def iSwap_chevron(self,Raw_data,Processed_data,fit_info):
            if fit_info['fitting_on']==True:
                Collect={}
                fit_f={}
                for q in eval(Raw_data.meas_q):
                    Collect[q]=[] 
                    fit_f[q]=[]
                    for i in range(len(Raw_data.first_samples)):
                        fit= iSwap_fit_analysis(data=Processed_data['data'][q][0].transpose()[i],freeDu=Raw_data.second_samples)
                        Collect[q].append(fit)
                        fit_f[q].append(fit.attrs['f'])
                analysis_result=dict(data_fit=Collect,fit_f=fit_f)
                return analysis_result
            else:
                pass
        
        
        def Charge_parity_switching(self,Processed_data,anal_info): 
            if anal_info['analysis_cloud_number']==4:
                sequence_label_collect,filter_sequence_label_collect,sequence_phase_deg_collect=[],[],[]
                cloud_phase,Center_fit= Phase_threshold_circle_fit(anal_info['IQ_g'] ,anal_info['IQ_e'], anal_info['IQ_f'], anal_info['IQ_d'],anal_info['analysis_cloud_number'])
                for i in tqdm(range(len(Processed_data['data']))):    
                    filter_sequence_label,sequence_label,sequence_phase_deg= Phase_threshold_acquisition(Processed_data['data'][i],cloud_phase,Center_fit,anal_info['analysis_cloud_number'])
                    sequence_label_collect.append(sequence_label)
                    filter_sequence_label_collect.append(filter_sequence_label)
                    sequence_phase_deg_collect.append(sequence_phase_deg)
                analysis_result=dict(cloud_phase_deg=np.rad2deg(cloud_phase),filter_sequence_label=filter_sequence_label_collect,sequence_label=sequence_label_collect,sequence_phase_deg=sequence_phase_deg_collect) 
            elif anal_info['analysis_cloud_number']==2:
                analysis_result,P1_array=[],[]
                for i in tqdm(range(len(Processed_data))):
                    M1=SQ_threshold_acquisition(Processed_data[i]['M1'][0],anal_info['IQ_g'] ,anal_info['IQ_e'])
                    M2=SQ_threshold_acquisition(Processed_data[i]['M2'][0],anal_info['IQ_g'] ,anal_info['IQ_e'])
                    fit= Thermal_population_single_shot_fit_analysis(Processed_data[i]['M1'][0],anal_info['IQ_e'])
                    analysis_result.append(dict(M1=M1,M2=M2,fit=fit))
            return analysis_result

        def Ramsey_charge_parity_versus_ng(self,Raw_data:Measurement_Master,Processed_data,anal_info):
            Collect=[] 
            T2_1_us=[]
            Real_detune_1=[]
            T2_2_us=[]
            Real_detune_2=[]
            for i in range(len(Raw_data.second_samples)):
                fit= Charge_parity_switch_Ramsey_fit_analysis(data=Processed_data['data'][0][i],freeDu=Raw_data.first_samples,T2_guess=50e-6)
                Collect.append(fit)
                T2_1_us.append(fit.attrs['T2_1']*1e6)
                Real_detune_1.append(fit.attrs['f1']-Raw_data.add_kwargs['detuning'])
                T2_2_us.append(fit.attrs['T2_2']*1e6)
                Real_detune_2.append(fit.attrs['f2']-Raw_data.add_kwargs['detuning'])
            charge_disper_result= charge_spec_fit(Raw_data.second_samples, Real_detune_1, Real_detune_2,anal_info['f01'],anal_info['f_guess'])
            analysis_result=dict(data_fit=Collect,T2_1_us=T2_1_us,Real_detune_1=Real_detune_1,T2_2_us=T2_2_us,Real_detune_2=Real_detune_2,charge_disper_result=charge_disper_result)
            return analysis_result

        def Ac_stark_shift(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            for i in range(len(Raw_data.second_samples)):
                fit= QS_fit_analysis(Processed_data['data'][0][i],f=Raw_data.first_samples)
                Collect.append(fit)
            analysis_result=dict(data_fit=Collect)
            return analysis_result   
         
        def Readout_pulse_shaping(self,Raw_data:Measurement_Master,Processed_data):
            Collect=[] 
            for i in range(len(Raw_data.second_samples)):
                fit= QS_fit_analysis(Processed_data['data'][0][i],f=Raw_data.first_samples)
                Collect.append(fit)
            analysis_result=dict(data_fit=Collect)
            return analysis_result    

        def Readout_pulse_shaping_photon_number(self,Analysis_result,time_samples,Ac_info,baseline_time_max:float=0):
            """Convert pulse-shaping AC-Stark fits into calibrated photon data.

            ``time_samples`` are the pi-pulse start times relative to the
            Stark/readout-pulse start in ``Readout_pulse_shaping_sche``.  The
            returned ``n_g`` is appropriate for comparison with the simulated
            ground-state cavity trajectory, because the cavity is in |g> up to
            the spectroscopy pi pulse.  Negative-delay points are used only to
            remove a residual photon-number offset when they are present.
            """
            required_keys=('f01_bare','X_eff')
            missing_keys=[key for key in required_keys if key not in Ac_info]
            if missing_keys:
                raise KeyError('Ac_info is missing: '+', '.join(missing_keys))
            time=np.asarray(time_samples,dtype=float)
            f01=np.asarray([fit.attrs['f01_fit'] for fit in Analysis_result['data_fit']],dtype=float)
            if time.ndim!=1 or f01.ndim!=1 or time.shape!=f01.shape:
                raise ValueError('time_samples and pulse-shaping fit results must be matching one-dimensional arrays.')
            X_eff=float(Ac_info['X_eff'])
            if not np.isfinite(X_eff) or X_eff==0:
                raise ValueError('Ac_info[X_eff] must be a finite non-zero value.')
            n_g=(float(Ac_info['f01_bare'])-f01-X_eff)/(2*X_eff)
            baseline_mask=time<baseline_time_max
            if np.any(baseline_mask):
                n_g=n_g-np.mean(n_g[baseline_mask])
            return dict(time=time,n_g=n_g,f01=f01,baseline_mask=baseline_mask)

        def Flux_crosstalk_two_tone(self,Raw_data:Measurement_Master,Processed_data,fit_info):
            V_target, V_meas=[],[]
            for i in range(len(Raw_data.first_samples)):
                max_index= np.argmax(Processed_data['data'][0].transpose()[i])
                V_target.append(Raw_data.first_samples[i]) 
                V_meas.append(Raw_data.second_samples[max_index])
            fit= Flux_crosstalk_linear_fit(V_target,V_meas,fit_window_data_index = fit_info['fit_window_data_index'])
            analysis_result = dict(data= Processed_data,max_data_cor=dict(V_target=V_target,V_meas=V_meas),fit=fit)
            return analysis_result
        
        def iSwap_spectroscopy(self,Raw_data:Measurement_Master,Processed_data,fit_info):
            Collect1,Collect2=[],[] 
            idx= find_nearest(Raw_data.first_samples,fit_info['fxy_cross'])
            data1= Processed_data['data'][0][:, :idx]
            data2= Processed_data['data'][0][:, idx:]
            for i in range(len(Raw_data.second_samples)):
                fit1= QS_fit_analysis(data1[i],f=Raw_data.first_samples[:idx])
                fit2= QS_fit_analysis(data2[i],f=Raw_data.first_samples[idx:])
                Collect1.append(fit1)
                Collect2.append(fit2)
            analysis_result=dict(data_fit1=Collect1,data_fit2=Collect2)
            return analysis_result     

        def iSwap_chevron_multiplexed_single_shot(self,Raw_data:Measurement_Master,Processed_data):
            analysis_result = Processed_data
            return analysis_result

        def RILB(self,Raw_data:Measurement_Master,Processed_data,plot_info):
            state_label=[]
            Circuit= Raw_data[0].add_kwargs['Circuit_base']
            for i in range(Raw_data[0].add_kwargs['Set_number']):
                data=[]
                for j in range(Raw_data[0].add_kwargs['Gate_number']):
                    data.append(SQ_threshold_acquisition([Processed_data[i][0][j],Processed_data[i][1][j]],IQ_g=plot_info['IQ_g'],IQ_e=plot_info['IQ_e'])['label'])
                state_label.append(data)
            return dict(state_label=state_label,Circuit=Circuit)

        def Correlation_charge_parity_switching(self,Raw_data:Measurement_Master,Processed_data,anal_info): 
            analysis_result= []
            for i in tqdm(range(len(Processed_data))):
                M1_,M2_= [],[]
                Collect= []
                for j in range(len(Processed_data[i]['M1'])):
                    M1_.append(SQ_threshold_acquisition_error_filter(Processed_data[i]['M1'][j],anal_info['IQ_g'] ,anal_info['IQ_e'],central_deviation_thres=anal_info['central_deviation_thres'],sigma=anal_info['sigma'])['label'])
                    M2_.append(SQ_threshold_acquisition_error_filter(Processed_data[i]['M2'][j],anal_info['IQ_g'] ,anal_info['IQ_e'],central_deviation_thres=anal_info['central_deviation_thres'],sigma=anal_info['sigma'])['label'])
                    CP= CP_probabilities(M1_[j],M2_[j])
                    Collect.append(CP)
                P_data= {k: np.array([d[k] for d in Collect]) for k in Collect[0]}
                analysis_result.append(CP_correlation_analysis(tau_m= Raw_data.add_kwargs['correlation_time_samples']+Raw_data.add_kwargs['ringdown'],
                                                               P_data= P_data))
            return analysis_result

        def QND_fidelity(self,Processed_data,anal_info):
            a1,a2= Processed_data['a1'],Processed_data['a2']
            b1,b2= Processed_data['b1'],Processed_data['b2'] 
            return dict(First=Qubit_state_single_shot_fit_analysis({'g':a1,'e':b1},T1=anal_info['T1'],tau=anal_info['tau'],f01=anal_info['f01']),
                        Second=Qubit_state_single_shot_fit_analysis({'g':a2,'e':b2},T1=anal_info['T1'],tau=anal_info['tau'],f01=anal_info['f01']),
                        Mix_data=QND_fidelity_analysis({'g':[a1[0],a1[1],a2[0],a2[1]],'e':[b1[0],b1[1],b2[0],b2[1]]}),)




class Visualize():     
        def __init__(self):
            pass
       
        def Large_range_spec(self,Analysis_result,Save,Save_graph_path,id):
            fig= plot_cavity_spectrum(Analysis_result['first_samples'],Analysis_result['Amplitude'],Analysis_result['Phase'])
            if Save:
                if id==None:
                    pass
                else:
                    fig.savefig(Save_graph_path+"Large_range_spectrum"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Cavity_spec(self,Analysis_result,Save,Save_graph_path,id):
            fig= Resonator_analysis_plot(Analysis_result)
            if Save:
                if id==None:
                    pass
                else:
                    fig.savefig(Save_graph_path+"Cavity_spec"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            
        def Cavity_powerDep_spec(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            fig1= Resonator_analysis_plot(Analysis_result['data_fit'][plot_info['linecut']])
            y_label= Raw_data.meas_q+' Readout amplitude'+" [V]"
            if plot_info['data_type']=='Amplitude':
                z_data= Process_data['Amplitude']
            elif plot_info['data_type']=='Phase': 
                z_data= Process_data['Phase']
            fig2= plot_2D_cavitypowerdep(Process_data['first_samples']/1e9,Process_data['second_samples'],z_data,
                                        label=["Frequency [GHz]",y_label],
                                        title="One tone PowerDep "+Raw_data.meas_q,
                                        S21_normalize = plot_info['S21_normalize'],
                                        data_type     = plot_info['data_type'], #'Amplitude' or 'Phase'
                                        color_bound   = plot_info['color_bound'],
                                        bound_value   = plot_info['bound_value'],
                                        plot_linecut  = False,
                                        linecut       = 0)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Cavity_powerDep_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Cavity_powerDep_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Cavity_FluxDep_spec(self,Raw_data:Measurement_Master,Process_data,Analysis_result,fit_info,plot_info,Save,Save_graph_path,id):
            
            bias_label="Z"+Raw_data.add_kwargs['target_q'][1:]+" offset [V]"
            fig1= Resonator_analysis_plot(Analysis_result['data_fit'][plot_info['linecut']])
            if fit_info['Fitting_on']==True:
                M,N,F,fig2= Resonator_Fluxdep_fit_parameters_plot(Analysis_result['data_fit'],
                                                                    bias_label = bias_label,
                                                                    bias_array = Raw_data.add_kwargs['original_Z_sweep_samples'],
                                                                    fit_window_data_index = fit_info['fit_window_data_index'], #fitting window
                                                                    )
                for i in range(len(N)):
                    print('sweet spot=',np.around(N[i],5),' R_F=',np.around(F[i],5),' with idx=',i)
            else:
                M,N,F=None,None,None  
            if plot_info['data_type']=='Amplitude':
                z_data= Process_data['Amplitude'].transpose()
            elif plot_info['data_type']=='Phase': 
                z_data= Process_data['Phase'].transpose()    
            fig3= plot_2D_cavityfluxdep(Raw_data.add_kwargs['original_Z_sweep_samples'],Process_data['first_samples']/1e9,z_data,
                                        label = [bias_label,"Frequency [GHz]"],
                                        title = "One tone FluxDep "+Raw_data.meas_q,
                                        S21_normalize = plot_info['S21_normalize'],
                                        data_type     = plot_info['data_type'], #'Amplitude' or 'Phase'
                                        color_bound   = plot_info['color_bound'],
                                        bound_value   = plot_info['bound_value'],
                                        plot_linecut  = False,
                                        linecut       = 0,
                                        fit_plot      = fit_info['Fitting_on'],
                                        fit_info      = [M,N],)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Cavity_FluxDep_spec_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    if fit_info['Fitting_on']==True:
                        fig2.savefig(Save_graph_path+"Cavity_FluxDep_spec_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Cavity_FluxDep_spec_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return N,F
  
        def Single_shot_ref_check(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            loop=4
            if Raw_data.add_kwargs['Thermal_detect'] is True:
                f01=plot_info['f01']
                fig1,fig2= Thermal_population_single_shot_plot(Process_data['data'][linecut],Analysis_result['data_fit'][linecut],y_scale='log')
                show_args(Analysis_result['data_fit'][linecut]['error_pack'],title='Readout analysis (error budget)')
                fig3= P_th_hist_plot(Analysis_result['Thermal_P'] ,f01=f01,loop=loop)
                fig4= P_th_cdf_plot(Analysis_result['Thermal_P'] ,f01=f01,loop=loop)
                fig5= P_th_Timeflow_plot(Analysis_result['Thermal_P'] ,f01=f01,Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'],loop=loop)
                fig6,fig7,fig8,fig9= SQ_state_Timeflow_single_shot_ref_plot(Process_data['data'][linecut],plot_info['Reset_time'],plot_info['IQ_g'],plot_info['IQ_e'],plot_info['R_integration'])
                #fig10,fig11,T1_s= T1_Timeflow_from_single_shot_plot(Process_data['data'],plot_info['Realtime'],plot_info['total_exp_time'],plot_info['Reset_time'],plot_info['IQ_g'],plot_info['IQ_e'],plot_info['R_integration'])
                fig10= Single_shot_2D_hist_plot(Process_data['data'][linecut]) 
                print('average_P_1=', np.mean(np.array(Analysis_result['Thermal_P']))*100,'%')
                if Save:
                    if id==None:
                        pass
                    else:
                        fig1.savefig(Save_graph_path+"Single_shot_ref_check_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig2.savefig(Save_graph_path+"Single_shot_ref_check_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Single_shot_ref_check_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Single_shot_ref_check_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig5.savefig(Save_graph_path+"Single_shot_ref_check_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig6.savefig(Save_graph_path+"Single_shot_ref_check_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig7.savefig(Save_graph_path+"Single_shot_ref_check_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig8.savefig(Save_graph_path+"Single_shot_ref_check_8"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig9.savefig(Save_graph_path+"Single_shot_ref_check_9"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)   
                        fig10.savefig(Save_graph_path+"Single_shot_ref_check_10"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)               
                #return T1_s         
            else:  
                fig1,fig2,fig3= Single_shot_fit_plot(Analysis_result['data_fit'][linecut]) 
                if Save:
                    if id==None:
                        pass
                    else:
                        fig1.savefig(Save_graph_path+"Single_shot_ref_check_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig2.savefig(Save_graph_path+"Single_shot_ref_check_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Single_shot_ref_check_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)  

        def Two_tone_spec(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            fig= Fit_analysis_plot(Analysis_result,P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            if Save:
                if id==None:
                    pass
                else:
                    fig.savefig(Save_graph_path+"Two_tone_spec"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Two_tone_powerDep(self,Raw_data,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            fig1= plot_2D(Process_data['first_samples']/1e9,Process_data['second_samples'],Process_data['data'][0], # 0 means zero times
                            label=[r"$f_{XY}\ $[GHz]" ,'XY amp'+' [V]'],
                            title="Two tone powerdep "+Raw_data.meas_q,
                            readout_qubit_info= plot_info['readout_qubit_info'],
                            P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],
                            color_bound   = plot_info['color_bound'],
                            bound_value   = plot_info['bound_value'],
                            plot_linecut = True,
                            linecut      = linecut,)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Two-tone-powerdep_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            print("\033[34m Current linecut value= %.3f \033[0m" %Process_data['second_samples'][linecut])

        def Rabi(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            fig= Fit_analysis_plot(Analysis_result,P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            if Save:
                if id==None:
                    pass
                else:
                    fig.savefig(Save_graph_path+"Rabi"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
        
        def f_Rabi(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            fig= Fit_analysis_plot(Analysis_result,P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            if Save:
                if id==None:
                    pass
                else:
                    fig.savefig(Save_graph_path+"f_Rabi"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Ramsey(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            T2_hist= Analysis_result['T2_us']
            Actual_detune= Analysis_result['Real_detune']
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            if len(T2_hist) !=1:
                fig2= hist_plot(T2_hist, xlabel=r"$T_{2}\  [\mu$s]")
                fig3= cdf_plot(T2_hist, xlabel=r"$T_{2}\  [\mu$s]")
                fig4= Timeflow_plot(T2_hist, ylabel=r"$T_{2}\  [\mu$s]",Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
                fig5= f01_Timeflow_plot(Actual_detune, Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
                fig6= Welch_PSD_analysis(T2_hist, ylabel=r' $S_{T_{2}}\ [\mu s^{2}$/Hz]',analysis_type='Time',Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
                fig7= Welch_PSD_analysis(Actual_detune, ylabel=r' $S_{f_{01}}\ [\rm{Hz}^{2}$/Hz]',analysis_type='Frequency',Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
                fig8= f01_hist_plot(Actual_detune)
                print('average_actual_detune=', np.average(np.array(Actual_detune))*1e-6,'MHz')
                print('average_T2=', np.mean(np.array(T2_hist)),'us')
                print('T2_std=',np.std(np.array(T2_hist)),'us')
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Ramsey_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    if len(T2_hist) !=1:
                        fig2.savefig(Save_graph_path+"Ramsey_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Ramsey_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Ramsey_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig5.savefig(Save_graph_path+"Ramsey_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig8.savefig(Save_graph_path+"Ramsey_8"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        if plot_info['Realtime']:
                            fig6.savefig(Save_graph_path+"Ramsey_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                            fig7.savefig(Save_graph_path+"Ramsey_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Virtual_Z_Ramsey(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,anal_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            Actual_detune= Analysis_result['Real_detune']
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            f01_spec= anal_info['f01_spec'] 
            Ec         = f01_spec['Ec']
            Ejmax      = f01_spec['Ejmax']   
            m_fit      = f01_spec['m']
            phi_offset = f01_spec['phi_offset']
            d_fit      = f01_spec['d']
            f01_target= anal_info['f01']- Actual_detune[0]  
            def equation(phi_ex):
                return Transmon(phi_ex, m_fit, Ejmax, Ec, phi_offset, d_fit) - f01_target
            sol = root_scalar(equation, bracket=anal_info['Fitted_detuning_versus_Z_voltage_guess_range'], method='brentq')
            print(f"phi_ex = {sol.root}",'V')
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Virtual_Z_Ramsey_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
 

        def Ramsey_charge_parity(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            T2_1_hist= Analysis_result['T2_1_us']
            Actual_detune_1= Analysis_result['Real_detune_1']
            T2_2_hist= Analysis_result['T2_2_us']
            Actual_detune_2= Analysis_result['Real_detune_2']
            Ave_detune= 0
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            if len(T2_1_hist) !=1:
                fig2= hist_plot(T2_1_hist, xlabel=r"$T_{2}(1)\  [\mu$s]")
                fig3= hist_plot(T2_2_hist, xlabel=r"$T_{2}(2)\  [\mu$s]")
                fig4,fig5,Ave_detune,filter_f01_bar= f01_Charge_parity_timeflow_plot(Actual_detune_1,Actual_detune_2,filter_on=True, ng_precise_normalize=plot_info['ng_precise_normalize'],precise_max_delta_f01=plot_info['precise_max_delta_f01'],Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
                fig6= T2_Charge_parity_timeflow_plot(T2_1_hist,T2_2_hist, Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
                fig7= f01_hist_plot(filter_f01_bar)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Ramsey_charge_parity_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    if len(T2_1_hist) !=1:
                        fig2.savefig(Save_graph_path+"Ramsey_charge_parity_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Ramsey_charge_parity_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Ramsey_charge_parity_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig5.savefig(Save_graph_path+"Ramsey_charge_parity_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig6.savefig(Save_graph_path+"Ramsey_charge_parity_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig7.savefig(Save_graph_path+"Ramsey_charge_parity_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return Ave_detune*1e6
        
        def Ramsey_charge_parity_versus_ng(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            T2_1_hist= Analysis_result['T2_1_us']
            Actual_detune_1= Analysis_result['Real_detune_1']
            T2_2_hist= Analysis_result['T2_2_us']
            Actual_detune_2= Analysis_result['Real_detune_2']
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis']) 
            fig2= charge_spec_plot(Actual_detune_1,Actual_detune_2,Analysis_result['charge_disper_result'])
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Ramsey_charge_parity_versus_ng_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Ramsey_charge_parity_versus_ng_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return Analysis_result['charge_disper_result']

        def Ramsey_charge_parity_f01_bar(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            T2_hist= Analysis_result['T2_us']
            Actual_detune= Analysis_result['Real_detune']
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            if len(T2_hist) !=1:
                fig2= hist_plot(T2_hist, xlabel=r"$T_{2}\  [\mu$s]")
                fig3= cdf_plot(T2_hist, xlabel=r"$T_{2}\  [\mu$s]")
                fig4= Timeflow_plot(T2_hist, ylabel=r"$T_{2}\  [\mu$s]",Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
                fig5= Detuning_Timeflow_plot(Actual_detune, Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
                fig6= f01_hist_plot(Actual_detune)
                print('average_actual_detune=', np.average(np.array(Actual_detune))*1e-6,'MHz')
                print('Max. delta_f01=',np.max(Actual_detune)*1e-6,'MHz')
                print('average_T2=', np.mean(np.array(T2_hist)),'us')
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Ramsey_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    if len(T2_hist) !=1:
                        fig2.savefig(Save_graph_path+"Ramsey_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Ramsey_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Ramsey_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig5.savefig(Save_graph_path+"Ramsey_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
    
        def Ramsey_spec(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,fit_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            fit_detune_spec= Analysis_result['fit_detune']
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            fig2= plot_2D(Process_data['first_samples']*1e6,Process_data['second_samples']/1e9,Process_data['data'][0], # 0 means zero times
                            label=[r"$t_{f}$"+r"$\ [\mu$s]" ,r"$f_{XY}\ $[GHz]"],
                            title="Ramsey spec "+Raw_data.meas_q,
                            readout_qubit_info= plot_info['readout_qubit_info'],
                            P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],
                            color_bound   = plot_info['color_bound'],
                            bound_value   = plot_info['bound_value'],
                            plot_linecut = False,
                            linecut      = linecut,)
            R=Ramsey_spec_F_fit(fit_detune_spec,Process_data['second_samples'],fit_info['fit_window_data_index'])
            fig3= Ramsey_spec_fit_plot(R)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Ramsey_spec_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Ramsey_spec_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Ramsey_spec_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            print("\033[34m Current linecut value= %.3f \033[0m" %Process_data['second_samples'][linecut])
            return R
        
        def Zgate_Ramsey(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            times= Raw_data.times
            times_idx=plot_info['times_idx']
            T2_bp= Analysis_result['T2_us']
            Real_detune_bp= Analysis_result['Real_detune']
            xlabel= "Z"+Raw_data.meas_q[1]+' gate voltage'+" [V]"
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            fig2= Z_bias_error_bar_plot(times,Process_data['second_samples'],T2_bp,xlabel=xlabel,ylabel=r"$T_{2}\  [\mu$s]",inverse_ylabel=r"$\Gamma_{2}\  [1/\mu$s]") 
            fig3= Ramsey_F_Z_bias_error_bar_plot(times,Process_data['second_samples'],Real_detune_bp,xlabel=xlabel)
            
            found_data= show_above_threshold(data=T2_bp,threshold_low=plot_info['threshold_low'],threshold_high=plot_info['threshold_high'])
            if plot_info['plot_data_above_threshold']:
                for i in range(len(found_data)):
                    Fit_analysis_plot(Analysis_result['data_fit'][found_data[i][0]],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            fig4= plot_2D(Process_data['second_samples'],Process_data['first_samples']*1e6,Process_data['data'][times_idx].transpose(),
                            label=[xlabel,r"$t_{f}$"+r"$\ [\mu$s]" ],
                            title="Zgate Ramsey "+Raw_data.meas_q,
                            readout_qubit_info= plot_info['readout_qubit_info'],
                            P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],
                            color_bound   = plot_info['color_bound'],
                            bound_value   = plot_info['bound_value'],
                            plot_linecut = False,
                            linecut      = linecut,) 
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Zgate_Ramsey_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Zgate_Ramsey_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Zgate_Ramsey_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Zgate_Ramsey_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            
        def T1(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            
            linecut=plot_info['linecut']
            T1_hist= Analysis_result['T1_us'] 
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale =plot_info['P_rescale'],Dis=plot_info['Dis'])
            if len(T1_hist) !=1:
                fig2= hist_plot(T1_hist ,xlabel=r"$T_{1}\  [\mu$s]")
                fig3= cdf_plot(T1_hist ,xlabel=r"$T_{1}\  [\mu$s]")
                fig4= Timeflow_plot(T1_hist ,ylabel=r"$T_{1}\  [\mu$s]",Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time']) 
                fig5= Welch_PSD_analysis(T1_hist ,ylabel=r' $S_{T_{1}}\ [\mu s^{2}$/Hz]',analysis_type = 'Time',Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
            print('average_T1=', np.mean(np.array(T1_hist)),'us')
            print('T1_std=',np.std(np.array(T1_hist)),'us')
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"T1_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    if len(T1_hist) !=1:
                        fig2.savefig(Save_graph_path+"T1_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"T1_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"T1_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        if plot_info['Realtime']:
                            fig5.savefig(Save_graph_path+"T1_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Zgate_T1(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            times= Raw_data.times
            times_idx=plot_info['times_idx']
            Z_vs_f01_conversion= plot_info['Z_vs_f01_conversion']
            T1_bp= Analysis_result['T1_us']
            xlabel= "Z"+Raw_data.meas_q[1]+' gate voltage'+" [V]"
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            if plot_info['convert_bias_to_f01'] == True:
                fig2= Z_bias_f01_T1_plot(times=times, Z_bias= Process_data['second_samples'],data=T1_bp,f01_spec=Z_vs_f01_conversion,bias_to_Ej_Ec=[0,0.1,0.2])
            else: 
                fig2= Z_bias_error_bar_plot(times=times,Z_bias= Process_data['second_samples'],data=T1_bp,xlabel=xlabel,ylabel=r"$T_{1}\  [\mu$s]",inverse_ylabel=r"$\Gamma_{1}\  [1/\mu$s]")
            fig3= Zgate_T1_Swap_plot(times=times,Z_bias= Process_data['second_samples'],
                               convert_bias_to_f01 = plot_info['convert_bias_to_f01'],
                               Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'],
                               data=T1_bp,f01_spec=Z_vs_f01_conversion,xlabel=xlabel)
            found_data= show_above_threshold(data=T1_bp,threshold_low=plot_info['threshold_low'],threshold_high=plot_info['threshold_high'])
            if plot_info['plot_data_above_threshold']:
                for i in range(len(found_data)):
                    Fit_analysis_plot(Analysis_result['data_fit'][found_data[i][0]],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            fig4= plot_2D(Process_data['second_samples'],Process_data['first_samples']*1e6,Process_data['data'][times_idx].transpose(),
                    label=[xlabel,r"$t_{f}$"+r"$\ [\mu$s]" ],
                    title="Zgate T1 "+Raw_data.meas_q,
                    readout_qubit_info= plot_info['readout_qubit_info'],
                    P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],
                    color_bound   = plot_info['color_bound'],
                    bound_value   = plot_info['bound_value'],
                    plot_linecut = False,
                    linecut      = linecut,) 
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Zgate_T1_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Zgate_T1_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Zgate_T1_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Zgate_T1_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Spin_echo(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut']
            T2e_hist= Analysis_result['T2e_us'] 
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale =plot_info['P_rescale'],Dis=plot_info['Dis'])
            if len(T2e_hist) !=1:
                fig2= hist_plot(T2e_hist ,xlabel=r"$T_{2e}\  [\mu$s]")
                fig3= cdf_plot(T2e_hist ,xlabel=r"$T_{2e}\  [\mu$s]")
                fig4= Timeflow_plot(T2e_hist ,ylabel=r"$T_{2e}\  [\mu$s]",Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time']) 
                fig5= Welch_PSD_analysis(T2e_hist ,ylabel=r' $S_{T_{2e}}\ [\mu s^{2}$/Hz]',analysis_type = 'Time',Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
            print('average_T2e=', np.mean(np.array(T2e_hist)),'us')
            print('T2e_std=',np.std(np.array(T2e_hist)),'us')
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Spin_echo_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    if len(T2e_hist) !=1:
                        fig2.savefig(Save_graph_path+"Spin_echo_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Spin_echo_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Spin_echo_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        if plot_info['Realtime']:
                            fig5.savefig(Save_graph_path+"Spin_echo_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)


        def Zgate_Twotone(self,Raw_data_collect,Process_data_collect,Analysis_result_collect,fit_info,plot_info,Save,Save_graph_path,id_collect):
            data_idx = plot_info['data_idx']
            linecut     = plot_info['linecut']
            Ec_given    = fit_info['Ec_given']
            fit_window_data_index= fit_info['fit_window_data_index']
            ylabel= "Z"+Raw_data_collect[0].meas_q[1]+' gate voltage'+" [V]"
            fig1= Fit_analysis_plot(Analysis_result_collect[data_idx]['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            fig2= plot_2D(Process_data_collect[data_idx]['first_samples']/1e9,Raw_data_collect[data_idx].add_kwargs['original_Z_sweep_samples'],Process_data_collect[data_idx]['data'][0],
                            label=[r"$f_{XY}\ $[GHz]",ylabel],
                            title="Zgate two tone "+Raw_data_collect[0].meas_q,
                            readout_qubit_info= plot_info['readout_qubit_info'],
                            P_rescale    = plot_info['P_rescale'], Dis = plot_info['Dis'],
                            color_bound   = plot_info['color_bound'],
                            bound_value   = plot_info['bound_value'],
                            plot_linecut = False,
                            linecut      = linecut,)

            M = Qubit_spectrum_analysis(Raw_data_collect[0].meas_q,
                                        Raw_data_collect,Analysis_result_collect,
                                        Ec_given = Ec_given,
                                        fit_window_data_index = fit_window_data_index,
                                        bias_to_Ej_Ec         = [0,0.1,0.2],
                                        fit_filter            = False,
                                        fit_error_threshold   = 0.01)

            fig3= Fit_analysis_plot(M, P_rescale = plot_info['P_rescale'],Dis = plot_info['Dis']) 
            print("\033[34m Current linecut value= %.3f \033[0m" %Process_data_collect[data_idx]['second_samples'][linecut])
            Ec         = M.attrs['Ec']
            Ejmax      = M.attrs['Ejmax_fit']   
            m      = M.attrs['m_fit']
            phi_offset = M.attrs['phi_offset_fit']
            d      = M.attrs['d_fit']
            Z_bias     = M.coords['Z'].to_numpy()
            fit_data   = M.data_vars['data'].to_numpy()
            sweet_Z = M.coords['para_fit'].to_numpy()[np.argmax(M.data_vars['fitting'].to_numpy())]
            fig4= plot_2D_Zgate_two_tone_combined(Process_data_collect,
                                                    label = [r"$f_{XY}\ $[GHz]",ylabel],
                                                    title = "Zgate two tone "+Raw_data_collect[0].meas_q,
                                                    readout_qubit_info= plot_info['readout_qubit_info'],
                                                    P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],
                                                    color_bound   = plot_info['color_bound'],
                                                    bound_value   = plot_info['bound_value'],
                                                    )
            if Save:
                if id_collect[0] ==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Zgate_Twotone_1"+'_'+id_collect[0]+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Zgate_Twotone_2"+'_'+id_collect[0]+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Zgate_Twotone_3"+'_'+id_collect[0]+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Zgate_Twotone_4"+'_'+id_collect[0]+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                
            return dict(Z_bias=Z_bias,fit_data=fit_data,Ec=Ec,Ejmax=Ejmax,m=m,phi_offset=phi_offset,d=d,sweet_Z=sweet_Z)

        def Zgate_Twotone_Coupler(self,Raw_data_collect,Process_data_collect,Analysis_result_collect,fit_info,plot_info,Save,Save_graph_path,id_collect):
            data_idx = plot_info['data_idx']
            linecut     = plot_info['linecut']
            Ec_given    = fit_info['Ec_given']
            fit_window_data_index= fit_info['fit_window_data_index']
            ylabel= "Z"+Raw_data_collect[0].add_kwargs['Z_target_q'][1:]+' gate voltage'+" [V]"
            fig1= Fit_analysis_plot(Analysis_result_collect[data_idx]['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            fig2= plot_2D(Process_data_collect[data_idx]['first_samples']/1e9,Process_data_collect[data_idx]['second_samples'],Process_data_collect[data_idx]['data'][0],
                            label=[r"$f_{XY}\ ($"+Raw_data_collect[0].add_kwargs['XY_target_q']+") [GHz]",ylabel],
                            title="Zgate two tone coupler "+Raw_data_collect[0].meas_q,
                            readout_qubit_info= plot_info['readout_qubit_info'],
                            P_rescale    = plot_info['P_rescale'], Dis = plot_info['Dis'],
                            color_bound   = plot_info['color_bound'],
                            bound_value   = plot_info['bound_value'],
                            plot_linecut = False,
                            linecut      = linecut,)
            print("\033[34m Current linecut value= %.3f \033[0m" %Process_data_collect[data_idx]['second_samples'][linecut])
            if Save:
                if id_collect[0] ==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Zgate_Twotone_coupler_1"+'_'+id_collect[0]+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Zgate_Twotone_coupler_2"+'_'+id_collect[0]+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

                
 

        def Qubit_state_single_shot_1Q(self,Raw_data_collect,Processed_data,Analysis_result,anal_info,Save,Save_graph_path,id):
            if anal_info['analysis_cloud_number']==2:
                fig1= Single_shot_Rawdata_plot(Processed_data)
                fig2,fig3= Qubit_state_single_shot_plot(Analysis_result)
                Direct_g=SQ_threshold_acquisition_statistic(data=Processed_data['g'],SQ_thres=dict(Ig=Analysis_result['Ig'],Qg=Analysis_result['Qg'],Ie=Analysis_result['Ie'],Qe=Analysis_result['Qe']))
                Direct_e=SQ_threshold_acquisition_statistic(data=Processed_data['e'],SQ_thres=dict(Ig=Analysis_result['Ig'],Qg=Analysis_result['Qg'],Ie=Analysis_result['Ie'],Qe=Analysis_result['Qe']))
                M_direct=np.array([[Direct_g['Pg'],Direct_g['Pe']],[Direct_e['Pg'],Direct_e['Pe']]])
                fig4= Plot_assignment_matrix_SQ(Analysis_result['M'],Q=Raw_data_collect['g'].meas_q,title='Single shot fitting')
                fig5= Plot_assignment_matrix_SQ(M_direct,Q=Raw_data_collect['g'].meas_q,title='Direct counting')
                fig6= Single_shot_2D_hist_plot(Processed_data['g']) 
                fig7= Single_shot_2D_hist_plot(Processed_data['e']) 
                show_args(Analysis_result['error_pack'],title='Readout analysis (error budget)')
                IQg= [Analysis_result['error_pack']['Ig'],Analysis_result['error_pack']['Qg']]
                IQe= [Analysis_result['error_pack']['Ie'],Analysis_result['error_pack']['Qe']]
                sig= Analysis_result['fit_pack'][5]
                central_deviation_thres_mulitplyer=2
                M1= SQ_threshold_acquisition_error_filter(Processed_data['g'],IQg,IQe,central_deviation_thres=sig*central_deviation_thres_mulitplyer,sigma=sig)
                M2= SQ_threshold_acquisition_error_filter(Processed_data['e'],IQg,IQe,central_deviation_thres=sig*central_deviation_thres_mulitplyer,sigma=sig)

                fig8,P1= Filtered_single_shot_data_plot(M1,central_deviation_thres=sig*central_deviation_thres_mulitplyer,sigma=sig)
                fig9,P2= Filtered_single_shot_data_plot(M2,central_deviation_thres=sig*central_deviation_thres_mulitplyer,sigma=sig)
                M_direct_filtered=np.array([[P1['Pg'],P1['Pe']],[P2['Pg'],P2['Pe']]])
                fig10= Plot_assignment_matrix_SQ(M_direct_filtered,Q=Raw_data_collect['g'].meas_q,title='Direct counting (data filtering)')

                if Save:
                    if id==None:
                        pass
                    else:
                        fig1.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig2.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
                        fig5.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
                        fig6.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
                        fig7.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
            elif anal_info['analysis_cloud_number']==4:
                fig1=Raw_data_hist_plot(Analysis_result)
                fig2= Plot_assignment_matrix_SQ(Analysis_result['M'],Q=Raw_data_collect['g'].meas_q,title='Single shot fitting')
                M_direct=Four_states_threshold_acquisition_pre_ge(Analysis_result)
                fig3= Plot_assignment_matrix_SQ(M_direct,Q=Raw_data_collect['g'].meas_q,title='Direct count')
                fig4=Four_states_single_shot_plot_pre_ge(Analysis_result)
                fig5,fig6=Four_states_threshold_plot_pre_ge(Analysis_result,anal_info['Reset_time'],anal_info['tau'])
                show_args(Analysis_result['error_pack'],title='Readout analysis (error budget)')
                if Save:
                    if id==None:
                        pass
                    else:
                        fig1.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig2.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig5.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig6.savefig(Save_graph_path+"Qubit_state_single_shot_1Q_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Three_states_single_shot(self,Raw_data_collect,Processed_data,Analysis_result,anal_info,Save,Save_graph_path,id):
            if anal_info['analysis_cloud_number']==3:
                fig1= Three_states_single_shot_Rawdata_plot(Processed_data)
                fig2= Three_states_single_shot_plot(Analysis_result)
                M_direct=Three_state_threshold_acquisition(Analysis_result)
                fig3= Plot_assignment_matrix_SQ(Analysis_result['M'],Q=Raw_data_collect['g'].meas_q,title='Single shot fitting')
                fig4= Plot_assignment_matrix_SQ(M_direct,Q=Raw_data_collect['g'].meas_q,title='Direct counting')
                fig5,fig6=Three_states_threshold_plot(Analysis_result,anal_info['Reset_time'],anal_info['tau'])
                fig7= Single_shot_2D_hist_plot(Processed_data['g']) 
                fig8= Single_shot_2D_hist_plot(Processed_data['e'])
                fig9= Single_shot_2D_hist_plot(Processed_data['f']) 
                show_args(Analysis_result['error_pack'],title='Readout analysis (error budget)')
                if Save:
                    if id==None:
                        pass
                    else:
                        fig1.savefig(Save_graph_path+"Three_states_single_shot_1Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig2.savefig(Save_graph_path+"Three_states_single_shot_1Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Three_states_single_shot_1Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Three_states_single_shot_1Q_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
                        fig5.savefig(Save_graph_path+"Three_states_single_shot_1Q_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
                        fig6.savefig(Save_graph_path+"Three_states_single_shot_1Q_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
                        fig7.savefig(Save_graph_path+"Three_states_single_shot_1Q_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig8.savefig(Save_graph_path+"Three_states_single_shot_1Q_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig9.savefig(Save_graph_path+"Three_states_single_shot_1Q_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
    
            elif anal_info['analysis_cloud_number']==4:
                fig1=Raw_data_hist_plot(Analysis_result)
                fig2= Plot_assignment_matrix_SQ(Analysis_result['M'],Q=Raw_data_collect['g'].meas_q,title='Single shot fitting')
                M_direct=Four_states_threshold_acquisition_pre_gef(Analysis_result)
                fig3= Plot_assignment_matrix_SQ(M_direct,Q=Raw_data_collect['g'].meas_q,title='Direct count')
                fig4=Four_states_single_shot_plot_pre_gef(Analysis_result)
                fig5,fig6=Four_states_threshold_plot_pre_gef(Analysis_result,anal_info['Reset_time'],anal_info['tau'])
                show_args(Analysis_result['error_pack'],title='Readout analysis (error budget)')
                if Save:
                    if id==None:
                        pass
                    else:
                        fig1.savefig(Save_graph_path+"Three_states_single_shot_1Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig2.savefig(Save_graph_path+"Three_states_single_shot_1Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Three_states_single_shot_1Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Three_states_single_shot_1Q_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig5.savefig(Save_graph_path+"Three_states_single_shot_1Q_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig6.savefig(Save_graph_path+"Three_states_single_shot_1Q_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Multiplex_single_shot_2Q(self,Raw_data_collect,Processed_data,Analysis_result,Save,Save_graph_path,id):
            fig1= Multi_2Q_single_shot_Rawdata_plot(Processed_data)
            fig2= Plot_assignment_matrix_2Q(Analysis_result['M'],Q1Q2=['Q1','Q2'])
            fig3,fig4= Multi_2Q_single_shot_plot(Analysis_result['fit_results'])
            show_args(Analysis_result['error_pack_Q1'],title='Readout analysis for Q1 (error budget)')
            show_args(Analysis_result['error_pack_Q2'],title='Readout analysis for Q2 (error budget)')
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Multiplex_single_shot_2Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Multiplex_single_shot_2Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Multiplex_single_shot_2Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Multiplex_single_shot_2Q_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         

        def Qubit_state_Avgtimetrace(self,Raw_data_collect,Processed_data,Analysis_result,anal_info,Save,Save_graph_path,id):
            fig1= Qubit_state_Avgtimetrace_plot(Processed_data,IF=anal_info['Digital_down_convert_IF'],trace_recordlength=anal_info['trace_recordlength'])
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Qubit_state_Avgtimetrace_1Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Readout_amp_F_optimization_1Q(self,Raw_data,Processed_data,Analysis_result,plot_info,fit_info,Save,Save_graph_path,id):
            linecut_p= plot_info['linecut_p']
            linecut_f= plot_info['linecut_f']
            q= Raw_data['g'].meas_q
            f_samples= Raw_data['g'].first_samples
            p_samples= Raw_data['g'].second_samples
            fig1= Single_shot_Rawdata_plot(Processed_data[linecut_p][linecut_f])
            fig2,fig3= Qubit_state_single_shot_plot(Analysis_result[linecut_p][linecut_f])
            Direct_g=SQ_threshold_acquisition_statistic(data=Processed_data[linecut_p][linecut_f]['g'],SQ_thres=dict(Ig=Analysis_result[linecut_p][linecut_f]['Ig'],Qg=Analysis_result[linecut_p][linecut_f]['Qg'],Ie=Analysis_result[linecut_p][linecut_f]['Ie'],Qe=Analysis_result[linecut_p][linecut_f]['Qe']))
            Direct_e=SQ_threshold_acquisition_statistic(data=Processed_data[linecut_p][linecut_f]['e'],SQ_thres=dict(Ig=Analysis_result[linecut_p][linecut_f]['Ig'],Qg=Analysis_result[linecut_p][linecut_f]['Qg'],Ie=Analysis_result[linecut_p][linecut_f]['Ie'],Qe=Analysis_result[linecut_p][linecut_f]['Qe']))
            M_direct=np.array([[Direct_g['Pg'],Direct_g['Pe']],[Direct_e['Pg'],Direct_e['Pe']]])
            fig4= Plot_assignment_matrix_SQ(Analysis_result[linecut_p][linecut_f]['M'],Q=q,title='Single shot fitting')
            fig5= Plot_assignment_matrix_SQ(M_direct,Q=q,title='Direct counting')
            print("\033[34m Current linecut R_amp= %.3f \033[0m" %p_samples[linecut_p])
            print("\033[34m Current linecut R_F= %.3f \033[0m" %f_samples[linecut_f])
            show_args(Analysis_result[linecut_p][linecut_f]['error_pack'],title='Readout analysis (error budget)')
            Fit_result,f_eff_bare=Readout_F_opt_Fit(Analysis_result[linecut_p],f_samples,target_Ql=fit_info['target_Ql'],electric_delay=fit_info['electric_delay'])
            fig6= Resonator_analysis_plot(Fit_result['g_fit'])
            fig7= Resonator_analysis_plot(Fit_result['e_fit'])
            fig8= Readout_opt_resonator_analysis_plot(Fit_result['g_fit'],Fit_result['e_fit'])
            fig9,f_bare_info= Readout_F_amp_opt_resonator_analysis_plot(f_samples,p_samples,Analysis_result,target_Ql=fit_info['target_Ql'],electric_delay=fit_info['electric_delay'],
                                                                        plot_idx=plot_info['plot_amp_index'],fit_idx=fit_info['fit_amp_index'], f_bare=fit_info['f_bare_given'])
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Readout_amp_F_optimization_1Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Readout_amp_F_optimization_1Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Readout_amp_F_optimization_1Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Readout_amp_F_optimization_1Q_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig5.savefig(Save_graph_path+"Readout_amp_F_optimization_1Q_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig6.savefig(Save_graph_path+"Readout_amp_F_optimization_1Q_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig7.savefig(Save_graph_path+"Readout_amp_F_optimization_1Q_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig8.savefig(Save_graph_path+"Readout_amp_F_optimization_1Q_8"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig9.savefig(Save_graph_path+"Readout_amp_F_optimization_1Q_9"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return f_bare_info
            
        def Readout_amp_optimization_1Q(self,Raw_data,Processed_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut= plot_info['linecut']
            q= Raw_data[0]['g'].meas_q
            p_samples= Raw_data[0]['g'].second_samples
            fig1= Single_shot_Rawdata_plot(Processed_data[linecut])
            fig2,fig3= Qubit_state_single_shot_plot(Analysis_result[linecut])
            Direct_g=SQ_threshold_acquisition_statistic(data=Processed_data[linecut]['g'],SQ_thres=dict(Ig=Analysis_result[linecut]['Ig'],Qg=Analysis_result[linecut]['Qg'],Ie=Analysis_result[linecut]['Ie'],Qe=Analysis_result[linecut]['Qe']))
            Direct_e=SQ_threshold_acquisition_statistic(data=Processed_data[linecut]['e'],SQ_thres=dict(Ig=Analysis_result[linecut]['Ig'],Qg=Analysis_result[linecut]['Qg'],Ie=Analysis_result[linecut]['Ie'],Qe=Analysis_result[linecut]['Qe']))
            M_direct=np.array([[Direct_g['Pg'],Direct_g['Pe']],[Direct_e['Pg'],Direct_e['Pe']]])
            fig4= Plot_assignment_matrix_SQ(Analysis_result[linecut]['M'],Q=q,title='Single shot fitting')
            fig5= Plot_assignment_matrix_SQ(M_direct,Q=q,title='Direct counting')
            print("\033[34m Current linecut value= %.3f \033[0m" %p_samples[linecut])
            show_args(Analysis_result[linecut]['error_pack'],title='Readout analysis (error budget)')
            fig6,fig7,Safe_amp,Best_SNR_amp= Readout_opt_amp_plot(p_samples,Analysis_result)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Readout_amp_optimization_1Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Readout_amp_optimization_1Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Readout_amp_optimization_1Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Readout_amp_optimization_1Q_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig5.savefig(Save_graph_path+"Readout_amp_optimization_1Q_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig6.savefig(Save_graph_path+"Readout_amp_optimization_1Q_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig7.savefig(Save_graph_path+"Readout_amp_optimization_1Q_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
        
        def Readout_inte_optimization_1Q(self,Raw_data,Processed_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut= plot_info['linecut']
            q= Raw_data[0]['g'].meas_q
            in_samples= Raw_data[0]['g'].first_samples
            fig1= Single_shot_Rawdata_plot(Processed_data[linecut])
            fig2,fig3= Qubit_state_single_shot_plot(Analysis_result[linecut])
            Direct_g=SQ_threshold_acquisition_statistic(data=Processed_data[linecut]['g'],SQ_thres=dict(Ig=Analysis_result[linecut]['Ig'],Qg=Analysis_result[linecut]['Qg'],Ie=Analysis_result[linecut]['Ie'],Qe=Analysis_result[linecut]['Qe']))
            Direct_e=SQ_threshold_acquisition_statistic(data=Processed_data[linecut]['e'],SQ_thres=dict(Ig=Analysis_result[linecut]['Ig'],Qg=Analysis_result[linecut]['Qg'],Ie=Analysis_result[linecut]['Ie'],Qe=Analysis_result[linecut]['Qe']))
            M_direct=np.array([[Direct_g['Pg'],Direct_g['Pe']],[Direct_e['Pg'],Direct_e['Pe']]])
            fig4= Plot_assignment_matrix_SQ(Analysis_result[linecut]['M'],Q=q,title='Single shot fitting')
            fig5= Plot_assignment_matrix_SQ(M_direct,Q=q,title='Direct counting')
            print("\033[34m Current linecut value= %.3f \033[0m" %(in_samples[linecut]*1e9),'ns')
            show_args(Analysis_result[linecut]['error_pack'],title='Readout analysis (error budget)')
            linecut_target,tau_target,fig6= Readout_opt_inte_plot(Analysis_result,in_samples,plot_info['Target_Fs_value'])
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Readout_inte_optimization_1Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Readout_inte_optimization_1Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Readout_inte_optimization_1Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Readout_inte_optimization_1Q_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig5.savefig(Save_graph_path+"Readout_inte_optimization_1Q_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig6.savefig(Save_graph_path+"Readout_inte_optimization_1Q_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return linecut_target,tau_target

        def Double_pi_amp(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,fit_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            fit_f_spec= Analysis_result['fit_f']
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            pi_opt=Ramsey_spec_F_fit(fit_f_spec,Process_data['first_samples'],fit_info['fit_window_data_index'])
            fig2= Swap_f_fit_plot(pi_opt,r"$\pi_{amp}\ $"+'[V]')
            fig3= plot_2D_with_lines(Process_data['first_samples'],Process_data['second_samples'],Process_data['data'][0], # 0 means zero times
                                    label=[r"$\pi_{amp}\ $"+'[V]' ,r"$N_{2\pi}\ $"],
                                    title="Double_pi_amp_"+Raw_data.meas_q,
                                    readout_qubit_info= plot_info['readout_qubit_info'],
                                    P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],
                                    color_bound   = plot_info['color_bound'],
                                    bound_value   = plot_info['bound_value'],
                                    plot_linecut = False,
                                    linecut      = linecut,
                                    vertical=True,
                                    horizontal=False,
                                    vertical_X_value=pi_opt['central'],
                                    horizontal_Y_value=None)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Double_pi_amp_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Double_pi_amp_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Double_pi_amp_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            print("\033[34m Current linecut value= %.3f \033[0m" %Process_data['first_samples'][linecut])
            return pi_opt['central']
   
        def SQ_RB(self,Raw_data,Process_data,Analysis_result,anal_info,plot_info,Save,Save_graph_path,id):
            if Raw_data[0][0].add_kwargs['method']=='Standard':
                fig1=SQ_RB_analysis_plot(RB_method='Standard',SRB_results=Analysis_result,IRB_results=None,
                                        interleaved_gate=None,
                                        P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
                SQ_RB_info= Analysis_result
            else:
                fig1=SQ_RB_analysis_plot(RB_method='Interleaved',SRB_results=anal_info['SRB_para'],IRB_results=Analysis_result,
                                        interleaved_gate=Raw_data[0][0].add_kwargs['interleaved_gate'],
                                        P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
                SQ_RB_info= anal_info['SRB_para']
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"SQ_RB"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return SQ_RB_info
        
        def SQ_PB(self,Raw_data,Process_data,Analysis_result,anal_info, plot_info,Save,Save_graph_path,id):
            fig1=SQ_PB_analysis_plot(Analysis_result,SRB_results=anal_info['SRB_para'])
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"SQ_PB"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Coherence_monitor(self,result_combined,plot_info,Save,Save_graph_path,id):
            fig1= Coherence_monitor_plot(result_combined,f01=plot_info['f01'],
                                         Realtime=plot_info['Realtime'],
                                         total_exp_time=plot_info['total_exp_time'])
            fig2,fig3= Cross_correlation_plot(result_combined)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Coherence_monitor_1Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Coherence_monitor_1Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Coherence_monitor_1Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)


        def Coherence_monitor_2Q(self,result_combined,plot_info,Save,Save_graph_path,id):
            fig1= Coherence_monitor_plot_2Q(result_combined,f01=plot_info['f01'],
                                         Realtime=plot_info['Realtime'],
                                         total_exp_time=plot_info['total_exp_time'])
            fig2,fig3= Cross_correlation_plot_2Q(result_combined)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Coherence_monitor_2Q_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Coherence_monitor_2Q_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Coherence_monitor_2Q_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def XY_Z_timing(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,anal_info,Save,Save_graph_path,id):
            fig1, align_time =XY_Z_timing_plot(Process_data['first_samples'],Process_data['data'][0],anal_info['threshold'],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            predict_aligned_time= Raw_data.add_kwargs['three_pulse_gap']+(1/2)*anal_info['pi_Du']+(1/2)*Raw_data.add_kwargs['Z_Du']
            print("Predict pulse aligned time=",predict_aligned_time)
            XY_Z_delay_info= 1e-9*round(align_to_4ns(align_time-predict_aligned_time)*1e9)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"XY_Z_timing_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return XY_Z_delay_info
        
        def Cryoscpe(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,anal_info,Save,Save_graph_path,id):
            fig1,fig2,fig3,fig4,fig5,cryo_info=Cryoscope_plot(Process_data,times_idx=plot_info['times_idx'],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],Z_waveform=Raw_data['X_pi_2'].add_kwargs['Z_waveform'],n_exp=anal_info['n_exp'])
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Cryoscpe_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Cryoscpe_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Cryoscpe_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Cryoscpe_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig5.savefig(Save_graph_path+"Cryoscpe_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return cryo_info
        
        def Cryoscpe_combined(self,cryo_info_without_correction,cryo_info_with_correction):
            Cryoscope_correction_plot(cryo_info_without_correction,cryo_info_with_correction)
 

        def iSwap_chevron(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,fit_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            swap_opt_collect={}
            for q in eval(Raw_data.meas_q):
                ylabel= "Z"+Raw_data.add_kwargs['sweep_bias_q'][1]+' gate voltage'+" [V]"
                if fit_info['fitting_on']==True:
                    fit_f_spec= Analysis_result['fit_f'][q]
                    fig1= Fit_analysis_plot(Analysis_result['data_fit'][q][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'][q])
                    swap_opt=Rabi_spec_F_fit(fit_f_spec,Raw_data.add_kwargs['original_Z_sweep_samples'])
                    swap_opt_collect[q]=swap_opt['central']
                    fig2= Swap_f_fit_plot(swap_opt,ylabel)
                    fig3= plot_2D_with_lines(Process_data['second_samples']*1e6,Raw_data.add_kwargs['original_Z_sweep_samples'],Process_data['data'][q][0].transpose(), # 0 means zero times
                                            label=[r"$t_{f}$"+r"$\ [\mu$s]" ,ylabel],
                                            title="iSwap chevron "+q,
                                            readout_qubit_info= plot_info['readout_qubit_info'],
                                            P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'][q],
                                            color_bound   = plot_info['color_bound'],
                                            bound_value   = plot_info['bound_value'],
                                            plot_linecut = False,
                                            linecut      = linecut,
                                            vertical=False,
                                            horizontal=True,
                                            vertical_X_value=None,
                                            horizontal_Y_value=swap_opt['central'])
                    print(swap_opt_collect)
                else:
                    fig1= plot_2D_with_lines(Process_data['second_samples']*1e6,Raw_data.add_kwargs['original_Z_sweep_samples'],Process_data['data'][q][0].transpose(), # 0 means zero times
                                            label=[r"$t_{f}$"+r"$\ [\mu$s]" ,ylabel],
                                            title="iSwap chevron "+q,
                                            readout_qubit_info= plot_info['readout_qubit_info'],
                                            P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'][q],
                                            color_bound   = plot_info['color_bound'],
                                            bound_value   = plot_info['bound_value'],
                                            plot_linecut = True,
                                            linecut      = linecut,
                                            vertical=False,
                                            horizontal=None,
                                            vertical_X_value=None,
                                            horizontal_Y_value=None)
                
                if Save:
                    if id==None:
                        pass
                    else:
                        if fit_info['fitting_on']==True:
                            fig1.savefig(Save_graph_path+q+"iSwap_chevron_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                            fig2.savefig(Save_graph_path+q+"iSwap_chevron_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                            fig3.savefig(Save_graph_path+q+"iSwap_chevron_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        else:
                            fig1.savefig(Save_graph_path+q+"iSwap_chevron_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                print("\033[34m Current linecut value= %.3f \033[0m" %Process_data['second_samples'][linecut])
            

        def iSwap_spectroscopy(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,fit_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            ylabel= "Z"+Raw_data.add_kwargs['sweep_bias_q'][1]+' gate voltage'+" [V]"
            fig1= plot_2D(Process_data['first_samples']/1e9,Process_data['second_samples'],Process_data['data'][0], # 0 means zero times
                            label=[r"$f_{XY}\ $[GHz]" ,ylabel],
                            title="iSwap spectroscopy "+Raw_data.meas_q,
                            readout_qubit_info= plot_info['readout_qubit_info'],
                            P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],
                            color_bound   = plot_info['color_bound'],
                            bound_value   = plot_info['bound_value'],
                            plot_linecut = False,
                            linecut      = linecut,)
            #fig2= Fit_analysis_plot(Analysis_result['data_fit1'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            #fig3= Fit_analysis_plot(Analysis_result['data_fit2'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            #fig4= Avoid_crossing_fit_plot(Raw_data.add_kwargs['original_Z_sweep_samples'],Analysis_result,xlabel,fit_info['Upper_branch_window_index'],fit_info['Lower_branch_window_index'])
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"iSwap_spectroscopy_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    #fig2.savefig(Save_graph_path+"iSwap_spectroscopy_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    #fig3.savefig(Save_graph_path+"iSwap_spectroscopy_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def iSwap_chevron_multiplexed_single_shot(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            ylabel= "Z"+Raw_data.add_kwargs['sweep_bias_q'][1]+' gate voltage'+" [V]"
            P_list= ["Pgg","Pge","Peg","Pee"]
            fig_list=[]
            for i in P_list:
                if i== "Pgg":
                    z_label= r"$P_{00}$"
                elif i== "Pge":
                    z_label= r"$P_{01}$"
                elif i== "Peg":
                    z_label= r"$P_{10}$"
                elif i== "Pee":
                    z_label= r"$P_{11}$"
                fig= plot_2D_2Q_population(Process_data['second_samples']*1e6,Raw_data.add_kwargs['original_Z_sweep_samples'],Process_data[i].transpose(), 
                                            label=[r"$t_{f}$"+r"$\ [\mu$s]" ,ylabel,z_label],
                                            title="iSwap chevron ")
                fig_list.append(fig)

            if Save:
                if id==None:
                    pass
                else:
                    for i in range(len(fig_list)):
                        fig_list[i].savefig(Save_graph_path+"iSwap_spectroscopy_"+str(i)+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)


        def CZ_spectroscopy(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            ylabel= "Z"+Raw_data.add_kwargs['sweep_bias_q'][1]+' gate voltage'+" [V]"
            fig1= plot_2D(Process_data['first_samples']/1e9,Process_data['second_samples'],Process_data['data'][0], # 0 means zero times
                            label=[r"$f_{XY}\ $[GHz]" ,ylabel],
                            title="CZ spectroscopy "+Raw_data.meas_q,
                            readout_qubit_info= plot_info['readout_qubit_info'],
                            P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],
                            color_bound   = plot_info['color_bound'],
                            bound_value   = plot_info['bound_value'],
                            plot_linecut = False,
                            linecut      = linecut,)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"CZ_spectroscopy_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            print("\033[34m Current linecut value= %.3f \033[0m" %Process_data['second_samples'][linecut])
        
        def Charge_parity_switching(self,Raw_data:Measurement_Master,Process_data,Analysis_result_cps,Analysis_result_ram,anal_info,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut']
            loop=1
            Delta_f01= Analysis_result_ram['Real_detune']
            single_exp_time= Raw_data.add_kwargs['single_exp_time']
            HMM_analysis_on= anal_info['HMM_analysis_on']
            SD,Gamma_p,P1_array,Collect_ss=[],[],[],[]
            
            max_delta_f01= anal_info['precise_max_delta_f01']
            def delta_f01_to_ng(delta_f01_data):
                ratio = delta_f01_data / max_delta_f01
                safe_ratio = np.clip(ratio, -1.0, 1.0)
                return np.arccos(safe_ratio) / (2 * np.pi)
            ng= delta_f01_to_ng(np.array(Delta_f01))
            max_ng= delta_f01_to_ng(Raw_data.add_kwargs['Min_Delta_f01'])
            if anal_info['analysis_cloud_number']==2: 
                fig1,fig2= SQ_state_Timeflow_plot(Analysis_result_cps[linecut],single_exp_time)
                P= Parity_transformation(Analysis_result_cps[linecut])
                for i in range(len(Process_data)):
                    fit = Analysis_result_cps[i]['fit']
                    Collect_ss.append(fit)
                    P1_array.append(fit['error_pack']['Thermal'])
                flow=np.linspace(0,(single_exp_time)*Raw_data.data_points,Raw_data.data_points+1)[1:]
                if HMM_analysis_on:
                    fig3,P,HMM_succ= Parity_HMM_analysis(P, single_exp_time,plot=True)
                    fig4,result= Parity_switch_HMM_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=True)
                    f_SD= result['f']
                else:
                    fig3= Parity_Timeflow_plot(flow,P)
                    fig4,result= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=True)
                    f_SD= result['f']
                

                for i in range(len(Analysis_result_cps)):
                    if HMM_analysis_on:
                        P= Parity_transformation(Analysis_result_cps[i])
                        _,P,HMM_succ= Parity_HMM_analysis(P, single_exp_time,plot=False)
                        if HMM_succ:
                            _,result= Parity_switch_HMM_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)
                            SD.append(result['SD'])
                            Gamma_p.append(result['Gamma_p'])
                        else:
                            SD.append(None)
                            Gamma_p.append(None)
                    else:
                        P= Parity_transformation(Analysis_result_cps[i])
                        _,result= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)
                        SD.append(result['SD'])
                        Gamma_p.append(result['Gamma_p'])


            elif anal_info['analysis_cloud_number'] !=2:
                fig1,fig2= Phase_Timeflow_plot(Process_data['data'][linecut],Analysis_result_cps['cloud_phase_deg'],Analysis_result_cps['sequence_phase_deg'][linecut],Analysis_result_cps['sequence_label'][linecut],single_exp_time,anal_info['analysis_cloud_number'])
                P= Parity_transformation(Analysis_result_cps['filter_sequence_label'][linecut])
                flow=np.linspace(0,(single_exp_time)*(len(Analysis_result_cps['filter_sequence_label'][linecut])-1),len(Analysis_result_cps['filter_sequence_label'][linecut]))[1:]
                fig3= Parity_Timeflow_plot(flow,P)
                fig4= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=True)
                
                f_SD= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)['f']
                for i in range(len(Process_data['data'])):
                    P= Parity_transformation(Analysis_result_cps['filter_sequence_label'][i])
                    result= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)
                    SD.append(result['SD'])
                    Gamma_p.append(result['Gamma_p'])
            print("Current linecut P1=",P1_array[linecut]*100,"%")
            if HMM_analysis_on:
                fig5, Gamma_p_filter= Parity_switch_HMM_Welch_PSD_analysis_average(f_SD,SD,ng,anal_info['Delta_ng_thres'],max_ng,anal_info['min_ng_thres'],anal_info['max_ng_thres'],Gamma_p,single_exp_time=single_exp_time,loop=loop)
            else:
                fig5, Gamma_p_filter= Parity_switch_Welch_PSD_analysis_average(f_SD,SD,ng,anal_info['Delta_ng_thres'],max_ng,anal_info['min_ng_thres'],anal_info['max_ng_thres'],Gamma_p,single_exp_time=single_exp_time,loop=loop)


            fig6, data_idx= ng_threshold_data_Timeflow_plot(ng,anal_info['Delta_ng_thres'],max_ng,anal_info['min_ng_thres'],anal_info['max_ng_thres'], Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
            fig7= hist_plot(np.array(Gamma_p_filter) ,xlabel=r"$\Gamma_{p}\ $[1/s]",loop=loop)
            fig8= cdf_plot(np.array(Gamma_p_filter) ,xlabel=r"$\Gamma_{p}\ $[1/s]",loop=loop)
            fig9= Gamma_p_timeflow_plot(Gamma_p, ng,anal_info['Delta_ng_thres'],max_ng,anal_info['min_ng_thres'] ,anal_info['max_ng_thres'],Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'],loop=loop) 

            fig10= P1_timeflow_plot(P1_array, ng,anal_info['Delta_ng_thres'],max_ng,anal_info['min_ng_thres'],anal_info['max_ng_thres'] ,Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'],loop=loop) 
            fig11,fig12= Thermal_population_single_shot_plot(Process_data[linecut]['M1'][0],Collect_ss[linecut],y_scale='log')
            print("ng_thres=",'[',anal_info['min_ng_thres'],',',anal_info['max_ng_thres'],']') 
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Charge_parity_switching_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Charge_parity_switching_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Charge_parity_switching_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Charge_parity_switching_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig5.savefig(Save_graph_path+"Charge_parity_switching_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig6.savefig(Save_graph_path+"Charge_parity_switching_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig7.savefig(Save_graph_path+"Charge_parity_switching_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig8.savefig(Save_graph_path+"Charge_parity_switching_8"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig9.savefig(Save_graph_path+"Charge_parity_switching_9"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig10.savefig(Save_graph_path+"Charge_parity_switching_10"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig11.savefig(Save_graph_path+"Charge_parity_switching_11"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig12.savefig(Save_graph_path+"Charge_parity_switching_12"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

            return dict(P1=P1_array,Gamma_p=Gamma_p,max_ng=max_ng,ng=ng)

        def Charge_parity_switching_2Q(self,meas_q,Raw_data:Measurement_Master,Process_data,Analysis_result_cps,Analysis_result_ram,anal_info,plot_info,Save,Save_graph_path,id):
            Q1,Q2= meas_q[0],meas_q[1]
            P_collect={}
            Gamma_p_collect={}
            for q in meas_q:
                if id != None:
                    if q==Q1:
                        id_new= id+'_'+Q1
                        Min_Delta_f01= 'Min_Delta_f01_Q1'
                    elif q==Q2:
                        id_new= id+'_'+Q2
                        Min_Delta_f01= 'Min_Delta_f01_Q2'
                else:
                    if q==Q1:
                        Min_Delta_f01= 'Min_Delta_f01_Q1'
                    elif q==Q2:
                        Min_Delta_f01= 'Min_Delta_f01_Q2'

                linecut=plot_info['linecut']
                Delta_f01= Analysis_result_ram[q]['Real_detune']
                single_exp_time= Raw_data[q].add_kwargs['single_exp_time']
                SD,Gamma_p=[],[]
                if anal_info['analysis_cloud_number']==2: 
                    fig1,fig2= SQ_state_Timeflow_plot(Analysis_result_cps[q][linecut],single_exp_time)
                    P= Parity_transformation(Analysis_result_cps[q][linecut]['label'])
                    P_collect[q]=P
                    flow=np.linspace(0,(single_exp_time)*(len(Analysis_result_cps[q][linecut]['label'])-1),len(Analysis_result_cps[q][linecut]['label']))[1:]
                    fig3= Parity_Timeflow_plot(flow,P)
                    fig4= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=True)
                    f_SD= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)['f']
                    for i in range(len(Process_data[q]['data'])):
                        P= Parity_transformation(Analysis_result_cps[q][i]['label'])
                        result= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)
                        SD.append(result['SD'])
                        Gamma_p.append(result['Gamma_p'])
                        

                elif anal_info['analysis_cloud_number'] !=2:
                    fig1,fig2= Phase_Timeflow_plot(Process_data[q]['data'][linecut],Analysis_result_cps[q]['cloud_phase_deg'],Analysis_result_cps[q]['sequence_phase_deg'][linecut],Analysis_result_cps[q]['sequence_label'][linecut],single_exp_time,anal_info['analysis_cloud_number'])
                    P= Parity_transformation(Analysis_result_cps[q]['filter_sequence_label'][linecut])
                    P_collect[q]=P
                    flow=np.linspace(0,(single_exp_time)*(len(Analysis_result_cps[q]['filter_sequence_label'][linecut])-1),len(Analysis_result_cps[q]['filter_sequence_label'][linecut]))[1:]
                    fig3= Parity_Timeflow_plot(flow,P)
                    fig4= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=True)
                    
                    f_SD= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)['f']
                    for i in range(len(Process_data[q]['data'])):
                        P= Parity_transformation(Analysis_result_cps[q]['filter_sequence_label'][i])
                        result= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)
                        SD.append(result['SD'])
                        Gamma_p.append(result['Gamma_p'])
                Gamma_p_collect[q]= Gamma_p
                fig5, Gamma_p_filter= Parity_switch_Welch_PSD_analysis_average(f_SD,SD,Delta_f01,Raw_data[q].add_kwargs[Min_Delta_f01],anal_info['Delta_f01_thres'],Gamma_p,single_exp_time=single_exp_time)
                fig6= ng_threshold_data_Timeflow_plot(Delta_f01,anal_info['Delta_f01_thres'],Raw_data[q].add_kwargs[Min_Delta_f01], Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
                fig7= hist_plot(np.array(Gamma_p_filter)/1000 ,xlabel=r"$\Gamma_{p}\ $[kHz]")
                fig8= cdf_plot(np.array(Gamma_p_filter)/1000 ,xlabel=r"$\Gamma_{p}\ $[kHz]")
                fig9= Gamma_p_timeflow_plot(Gamma_p, Delta_f01,Raw_data[q].add_kwargs[Min_Delta_f01],anal_info['Delta_f01_thres'] ,Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time']) 

                if Save:
                    if id==None:
                        pass
                    else:
                        fig1.savefig(Save_graph_path+"Charge_parity_switching_1"+'_'+id_new+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig2.savefig(Save_graph_path+"Charge_parity_switching_2"+'_'+id_new+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"Charge_parity_switching_3"+'_'+id_new+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"Charge_parity_switching_4"+'_'+id_new+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig5.savefig(Save_graph_path+"Charge_parity_switching_5"+'_'+id_new+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig6.savefig(Save_graph_path+"Charge_parity_switching_6"+'_'+id_new+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig7.savefig(Save_graph_path+"Charge_parity_switching_7"+'_'+id_new+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig8.savefig(Save_graph_path+"Charge_parity_switching_8"+'_'+id_new+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig9.savefig(Save_graph_path+"Charge_parity_switching_9"+'_'+id_new+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            fig10= Parity_Timeflow_2Q_plot(flow,P_collect[Q1],P_collect[Q2])
            fig11= Gamma_p_timeflow_2Q_plot (Gamma_p_collect[Q1],Gamma_p_collect[Q2],
                                             Analysis_result_ram[Q1]['Real_detune'],Raw_data[Q1].add_kwargs['Min_Delta_f01_Q1'],
                                             Analysis_result_ram[Q2]['Real_detune'],Raw_data[Q2].add_kwargs['Min_Delta_f01_Q2'],
                                             anal_info['Delta_f01_thres'] ,filter_on=True,
                                             Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time']) 

        def Ac_stark_shift(self,Raw_data,Process_data,Analysis_result,fit_info,plot_info,Save,Save_graph_path,id):
            linecut     = plot_info['linecut']
            fit_window_data_index= fit_info['fit_window_data_index']
            given_factors= fit_info['given_factors']
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            fig2= plot_2D(Process_data['first_samples']/1e9,Process_data['second_samples'],Process_data['data'][0],
                            label=[r"$f_{XY}\ $[GHz]",'Stark amp'+' [V]'],
                            title="Ac_Stark_shift_"+Raw_data.meas_q,
                            readout_qubit_info= plot_info['readout_qubit_info'],
                            P_rescale    = plot_info['P_rescale'], Dis = plot_info['Dis'],
                            color_bound   = plot_info['color_bound'],
                            bound_value   = plot_info['bound_value'],
                            plot_linecut = False,
                            linecut      = linecut,)
            Ac_info= Ac_Stark_shift_analysis(Process_data['second_samples'],Analysis_result,X_eff=given_factors['X_eff'],fit_window_data_index=fit_window_data_index,)
            fig3,fig4,Ac_info = Ac_Stark_shift_fit_plot(Ac_info,
                                                        given_factors=given_factors,
                                                        target_average_photon_number=fit_info['target_average_photon_number'],
                                                        ro_output_att=fit_info['ro_output_att'])
            if Save:
                if id ==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Ac_stark_shift_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Ac_stark_shift_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Ac_stark_shift_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Ac_stark_shift_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return Ac_info    
            

        def Readout_pulse_shaping(self,Raw_data,Process_data,Analysis_result,fit_info,plot_info,Save,Save_graph_path,id):
            linecut = plot_info['linecut']
            fig1= Fit_analysis_plot(Analysis_result['data_fit'][linecut],P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'])
            fig2= plot_2D(Process_data['second_samples']*1e6,Process_data['first_samples']/1e9,Process_data['data'][0].transpose(),
                            label=[r"$t_{d}\ [\mu$s]",r"$f_{XY}\ $[GHz]"],
                            title="Readout_pulse_shaping_"+Raw_data.meas_q,
                            readout_qubit_info= plot_info['readout_qubit_info'],
                            P_rescale    = plot_info['P_rescale'], Dis = plot_info['Dis'],
                            color_bound   = plot_info['color_bound'],
                            bound_value   = plot_info['bound_value'],
                            plot_linecut = False,
                            linecut      = linecut,)
            fig3= Readout_shaping_plot(Process_data['second_samples']*1e6,Analysis_result['data_fit'],fit_info['Photon_convert'],fit_info['Ac_info'],plot_info['log_scale'])
            if Save:
                if id ==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Readout_pulse_shaping_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Readout_pulse_shaping_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Readout_pulse_shaping_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)


        def Readout_photon_validation(self,simulation_result,Photon_simulation_args,Experimental_photon_data,Save,Save_graph_path,id,show_constraints=True):
            if show_constraints:
                fig,axis= Readout_photon_evolution_plot(simulation_result,Photon_simulation_args,Experimental_photon_data)
            else:
                fig,axis= Readout_photon_evolution_plot(
                    simulation_result,
                    Photon_simulation_args,
                    Experimental_photon_data,
                    show_constraints=False,
                )
            if Save:
                if id ==None:
                    pass
                else:
                    fig.savefig(Save_graph_path+"Readout_photon_simulation_validation"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return fig,axis

        def Readout_photon_simulation(self,simulation_result,Photon_simulation_args,Save=False,Save_graph_path='',id=None):
            """Plot a direct model-validation trajectory without filter constraints."""
            fig,axis= Readout_photon_evolution_plot(
                simulation_result,
                Photon_simulation_args,
                show_constraints=False,
            )
            if Save:
                if id ==None:
                    pass
                else:
                    fig.savefig(Save_graph_path+"Readout_photon_simulation"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return fig,axis

        def Readout_photon_validation_waveform(self,waveform_comparison,Save,Save_graph_path,id):
            fig,axis= Readout_pulse_waveform_comparison_plot(waveform_comparison)
            if Save:
                if id ==None:
                    pass
                else:
                    fig.savefig(Save_graph_path+"Readout_pulse_validation_waveform"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return fig,axis



        def Flux_crosstalk_two_tone(self,Raw_data:Measurement_Master,Process_data,Analysis_result,plot_info,Save,Save_graph_path,id):
            linecut=plot_info['linecut'] 
            xlabel= "Source "+"Z"+Raw_data.add_kwargs['source_q'][1]+" [V]"
            ylabel= "Detect "+"Z"+Raw_data.add_kwargs['detect_q'][1]+" [V]"
            
            fig1= plot_flux_crosstalk(Process_data['first_samples'],Process_data['second_samples'],Process_data['data'][0], # 0 means zero times
                                        Analysis_result,label=[xlabel,ylabel],
                                        title="Flux crosstalk two tone "+Raw_data.meas_q,
                                        readout_qubit_info= plot_info['readout_qubit_info'],
                                        P_rescale=plot_info['P_rescale'],Dis=plot_info['Dis'],
                                        color_bound   = plot_info['color_bound'],
                                        bound_value   = plot_info['bound_value'],
                                        plot_linecut = False,
                                        linecut      = linecut,)
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Flux_crosstalk_two_tone_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            print("\033[34m Current linecut value= %.3f \033[0m" %Process_data['second_samples'][linecut])
            return Analysis_result['fit']['m_fit']

        def Correlation_charge_parity_switching(self,Raw_data:Measurement_Master,Process_data,Analysis_result_ccp_mo,Analysis_result_ram,anal_info,plot_info,Save,Save_graph_path,id):
            freeDu_idx = plot_info['freeDu_idx']
            times_idx = plot_info['times_idx']
            Delta_f01= Analysis_result_ram['Real_detune']
            fig1, data_idx= Detuning_threshold_data_Timeflow_plot(Delta_f01,anal_info['Delta_f01_thres'],Raw_data.add_kwargs['Min_Delta_f01'], Realtime=plot_info['Realtime'],total_exp_time=plot_info['total_exp_time'])
            data= Correlation_charge_parity_switching_filter_ng(Analysis_result_ccp_mo,
                                                                Delta_f01,
                                                                Raw_data.add_kwargs['Min_Delta_f01'],
                                                                anal_info['Delta_f01_thres'],)             
            M1= SQ_threshold_acquisition_error_filter(Process_data[times_idx]['M1'][freeDu_idx],anal_info['IQ_g'] ,anal_info['IQ_e'],central_deviation_thres=anal_info['central_deviation_thres'],sigma=anal_info['sigma'])
            M2= SQ_threshold_acquisition_error_filter(Process_data[times_idx]['M2'][freeDu_idx],anal_info['IQ_g'] ,anal_info['IQ_e'],central_deviation_thres=anal_info['central_deviation_thres'],sigma=anal_info['sigma'])
            def merge_threshold_results(M1:dict,M2:dict):
                merged = {}
                for key in M1.keys():
                    if key in ['used_data_I_g', 'used_data_Q_g', 
                            'used_data_I_e', 'used_data_Q_e',
                            'non_used_data_I', 'non_used_data_Q', 
                            'label']:
                        merged[key] = np.array(M1[key] + M2[key])
                    else:
                        merged[key] = np.array(M1[key])
                return merged
            M= merge_threshold_results(M1,M2)
            fig2,_= Filtered_single_shot_data_plot(M,central_deviation_thres=anal_info['central_deviation_thres'],sigma=anal_info['sigma'])
            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Correlation_charge_parity_switching_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Correlation_charge_parity_switching_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
            return data


        def Correlation_charge_parity_switching_combined(self,result_list,anal_info,Save,Save_graph_path,id):
            fig1,fig2,fig3,fig4,fit_params_avg= Correlation_charge_parity_switching_average(result_list,
                                                                                            anal_info['ini_err_guess'],
                                                                                            anal_info['ini_rates_guess'],
                                                                                            anal_info['rate_lower_bound'],
                                                                                            anal_info['rate_upper_bound'],
                                                                                            anal_info['error_lower_bound'],
                                                                                            anal_info['error_upper_bound'])
            fig5= Transition_rates_plot(fit_params_avg)                
            if Save:
                if id[0]==None:
                    pass
                else:
                    separator=''
                    id= separator.join(id)
                    fig1.savefig(Save_graph_path+"Correlation_charge_parity_switching_combined_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Correlation_charge_parity_switching_combined_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Correlation_charge_parity_switching_combined_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Correlation_charge_parity_switching_combined_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig5.savefig(Save_graph_path+"Correlation_charge_parity_switching_combined_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)

        def Coherence_monitor_parity(self,Raw_data:Measurement_Master,
                                     Process_data,
                                     Analysis_result_t1,
                                     Analysis_result_cps,
                                     Analysis_result_ram1,
                                     Analysis_result_ram2,
                                     anal_info,
                                     Save,
                                     Save_graph_path,
                                     id):
            linecut=anal_info['linecut']
            loop=1
            single_exp_time= Raw_data.add_kwargs['single_exp_time']
            HMM_analysis_on= anal_info['HMM_analysis_on']
            SD,Gamma_p,P1_array,Collect_ss=[],[],[],[]

            fig1,fig2= SQ_state_Timeflow_plot(Analysis_result_cps[linecut],single_exp_time)
            P= Parity_transformation(Analysis_result_cps[linecut])

            for i in range(len(Process_data)):
                fit = Analysis_result_cps[i]['fit']
                Collect_ss.append(fit)
                P1_array.append(fit['error_pack']['Thermal'])

            fig3,fig4= Thermal_population_single_shot_plot(Process_data[linecut]['M1'][0],Collect_ss[linecut],y_scale='log')
            
            flow=np.linspace(0,(single_exp_time)*Raw_data.data_points,Raw_data.data_points+1)[1:]
            if HMM_analysis_on:
                fig5,P,HMM_succ= Parity_HMM_analysis(P, single_exp_time,plot=True)
                fig6,result= Parity_switch_HMM_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=True)
                f_SD= result['f']
            else:
                fig5= Parity_Timeflow_plot(flow,P)
                fig6,result= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=True)
                f_SD= result['f']
            

            for i in range(len(Analysis_result_cps)):
                if HMM_analysis_on:
                    P= Parity_transformation(Analysis_result_cps[i])
                    _,P,HMM_succ= Parity_HMM_analysis(P, single_exp_time,plot=False)
                    _,result= Parity_switch_HMM_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)
                    SD.append(result['SD'])
                    Gamma_p.append(result['Gamma_p'])
                else:
                    P= Parity_transformation(Analysis_result_cps[i])
                    _,result= Parity_switch_Welch_PSD_analysis(P,ylabel=r' $S_{P}\ $[1/Hz]',single_exp_time=single_exp_time,plot=False)
                    SD.append(result['SD'])
                    Gamma_p.append(result['Gamma_p'])

            T1= np.array(Analysis_result_t1['T1_us'])#!
            T2_ram1= np.array(Analysis_result_ram1['T2_us'])#!
            T2_1_ram2= np.array(Analysis_result_ram2['T2_1_us'])#!
            T2_2_ram2= np.array(Analysis_result_ram2['T2_2_us'])#!
            T_phi = 1/(1/T2_ram1-1/(2*T1))
            Delta_f01_ram1= np.array(Analysis_result_ram1['Real_detune'])#!
            Delta_f01_1_ram2= np.array(Analysis_result_ram2['Real_detune_1'])#!
            Delta_f01_2_ram2= np.array(Analysis_result_ram2['Real_detune_2'])#!
            delta_f01_bar= (Delta_f01_1_ram2+Delta_f01_2_ram2)/2#!

            max_delta_f01= anal_info['precise_max_delta_f01']
            def delta_f01_to_ng(delta_f01_data):
                        ratio = delta_f01_data / max_delta_f01
                        safe_ratio = np.clip(ratio, -1.0, 1.0)
                        return np.arccos(safe_ratio) / (2 * np.pi) 
            ng= delta_f01_to_ng(np.array(Delta_f01_ram1)) #!
            # ng= delta_f01_to_ng(np.array(Delta_f01_2_ram2-Delta_f01_1_ram2)/2) #!
            min_ng= delta_f01_to_ng(Raw_data.add_kwargs['Min_Delta_f01'])

            # for i in range(len(Gamma_p)):
            #     if Gamma_p[i]>1.5: #larger than XXHz
            #         Gamma_p[i]=(Gamma_p[i-1]+Gamma_p[i+1])/2
            #         T1[i]=(T1[i-1]+T1[i+1])/2
            #         T2_ram1[i]=(T2_ram1[i-1]+T2_ram1[i+1])/2
            #         T_phi[i]=(T_phi[i-1]+T_phi[i+1])/2
            #         ng[i]=(ng[i-1]+ng[i+1])/2
            #         P1_array[i]=(P1_array[i-1]+P1_array[i+1])/2
            #         delta_f01_bar[i]=(delta_f01_bar[i-1]+delta_f01_bar[i+1])/2
            fig7= hist_plot(np.array(Gamma_p) ,xlabel=r"$\Gamma_{p}\ $[Hz]")
            result_combined= dict(T1=T1,T2_ram1=T2_ram1,T_phi=T_phi,
                                  ng=ng,P1=P1_array,delta_f01_bar=delta_f01_bar,Gamma_p=Gamma_p)
                        


            fig8= Coherence_monitor_parity_plot(result_combined,f01=anal_info['f01'],
                                                Realtime=anal_info['Realtime'],
                                                total_exp_time=anal_info['total_exp_time'])
            fig9,fig10= Cross_correlation_parity_plot(result_combined)

            if Save:
                if id==None:
                    pass
                else:
                    fig1.savefig(Save_graph_path+"Coherence_monitor_parity_1"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig2.savefig(Save_graph_path+"Coherence_monitor_parity_2"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig3.savefig(Save_graph_path+"Coherence_monitor_parity_3"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig4.savefig(Save_graph_path+"Coherence_monitor_parity_4"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig5.savefig(Save_graph_path+"Coherence_monitor_parity_5"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig6.savefig(Save_graph_path+"Coherence_monitor_parity_6"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig7.savefig(Save_graph_path+"Coherence_monitor_parity_7"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig8.savefig(Save_graph_path+"Coherence_monitor_parity_8"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig9.savefig(Save_graph_path+"Coherence_monitor_parity_9"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig10.savefig(Save_graph_path+"Coherence_monitor_parity_10"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)


        def QND_fidelity(self,Raw_data,Processed_data,Analysis_result,Save,Save_graph_path,id):
            a1,a2= Processed_data['a1'],Processed_data['a2']
            b1,b2= Processed_data['b1'],Processed_data['b2']
            raw1,raw2= {'g':a1,'e':b1},{'g':a2,'e':b2}
            raw_list=[raw1,raw2]
            anal_list= [Analysis_result['First'],Analysis_result['Second']]
            for k in range(2):
                fig1= Single_shot_Rawdata_plot(raw_list[k])
                fig2,fig3= Qubit_state_single_shot_plot(anal_list[k])
                Direct_g=SQ_threshold_acquisition_statistic(data=raw_list[k]['g'],SQ_thres=dict(Ig=anal_list[k]['Ig'],Qg=anal_list[k]['Qg'],Ie=anal_list[k]['Ie'],Qe=anal_list[k]['Qe']))
                Direct_e=SQ_threshold_acquisition_statistic(data=raw_list[k]['e'],SQ_thres=dict(Ig=anal_list[k]['Ig'],Qg=anal_list[k]['Qg'],Ie=anal_list[k]['Ie'],Qe=anal_list[k]['Qe']))
                M_direct=np.array([[Direct_g['Pg'],Direct_g['Pe']],[Direct_e['Pg'],Direct_e['Pe']]])
                fig4= Plot_assignment_matrix_SQ(anal_list[k]['M'],Q=Raw_data['a'].meas_q,title='Single shot fitting')
                fig5= Plot_assignment_matrix_SQ(M_direct,Q=Raw_data['a'].meas_q,title='Direct counting')
                fig6= Single_shot_2D_hist_plot(raw_list[k]['g']) 
                fig7= Single_shot_2D_hist_plot(raw_list[k]['e']) 
                show_args(anal_list[k]['error_pack'],title='Readout analysis (error budget)')
                if Save:
                    if id==None:
                        pass
                    else:
                        fig1.savefig(Save_graph_path+"QND_1Q_1_"+str(k)+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig2.savefig(Save_graph_path+"QND_1Q_2_"+str(k)+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig3.savefig(Save_graph_path+"QND_1Q_3_"+str(k)+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                        fig4.savefig(Save_graph_path+"QND_1Q_4_"+str(k)+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
                        fig5.savefig(Save_graph_path+"QND_1Q_5_"+str(k)+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
                        fig6.savefig(Save_graph_path+"QND_1Q_6_"+str(k)+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
                        fig7.savefig(Save_graph_path+"QND_1Q_7_"+str(k)+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)         
            fig8= Plot_QND_matrix_SQ(Analysis_result['Mix_data']['M1'],Q=Raw_data['a'].meas_q,Pre_state='|g>')
            fig9= Plot_QND_matrix_SQ(Analysis_result['Mix_data']['M2'],Q=Raw_data['a'].meas_q,Pre_state='|e>')
            if Save:
                if id==None:
                    pass
                else:
                    fig8.savefig(Save_graph_path+"QND_1Q_8"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    fig9.savefig(Save_graph_path+"QND_1Q_9"+'_'+id+'.png', pad_inches=0.1, bbox_inches='tight', format='png',dpi=1000)
                    
# %%
