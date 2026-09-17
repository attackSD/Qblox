# Qblox measurement source baseline

This repository preserves the shareable Python source from a Qblox/Quantify
measurement workflow.  It deliberately does **not** contain measurement data,
Quantify snapshots, credentials, local network endpoints, or workstation
configuration.

## Safety

Do not execute acquisition, calibration, or setup scripts against a live
instrument until a lab operator has reviewed the parameters and supplied a
local hardware configuration.  The source in this repository is not a
hardware simulator or a certified instrument configuration.

## Local-only material intentionally omitted

- Quantify data and snapshots under `.data/`.
- Local hardware/database configuration (`Hardware_setting.py`, `Save.py`) and
  setup variants containing local endpoints or workstation paths.
- Editor settings, Python bytecode, and operating-system metadata.
- Python files that do not pass a standalone syntax check; they may be
  notebook-export fragments and need manual conversion before publication.

Several retained modules import the omitted local configuration modules.  This
is intentional: provide compatible, untracked local configuration before using
hardware-coupled code.  Do not commit that configuration or its endpoint and
credential values.

## Dependencies

No dependency lockfile is included because the source folder did not provide a
verified lab environment manifest.  The code imports packages from the Qblox,
Quantify, QCoDeS, Qiskit, NumPy/SciPy, plotting, and fitting ecosystems.  Record
exact versions from the operator-confirmed measurement interpreter before
attempting a lab deployment.

## Long Smooth Square pulses

Long `Smooth_Square` AC-Stark pulses are decomposed into short numerical
rise/fall edges plus a Qblox `VoltageOffset` plateau in
`Pulse_schedule_library.py`. The plateau is implemented with sequencer
offset-and-wait instructions rather than AWG samples, avoiding the Qblox
16,384-sample waveform-table limit while retaining the existing smooth edge
shape. Ordinary readout pulses, including the readout inside
`ConditionalReset`, retain their original numerical-waveform implementation.
DRACHMA remains a fully numerical waveform and must still stay within the
sequencer waveform limit.

## Photon pre-screen for readout-pulse optimization

The cavity model, AC-Stark parameter conversion, and pre-screen functions are
part of `Measurement_Master.py`. The photon-evolution plot is in
`Visualized_library.py`, following the project’s existing measurement,
analysis, and visualization structure.

For a readout tone placed at the midpoint between the two state-dependent
resonator frequencies, use `delta_ge` (the magnitude of either detuning). The
pre-screen expands it to `delta_g=+delta_ge` and `delta_e=-delta_ge`. The sign
convention is `Delta_q = omega_r,q - omega_RO`; swap the signs together if the
state ordering in your calibration is opposite. `kappa`, detunings, and
`drive_scale` must use one shared unit: choose `frequency_unit='rad/s'`
(default) or `'Hz'`.

```python
import numpy as np

from Measurement_Master import Readout_pulse_shape_simulation
from Measurement_Master import Readout_pulse_shape_photon_filter
from Measurement_Master import Readout_pulse_shape_photon_pre_screen

Photon_simulation_args = dict(
    kappa=2 * np.pi * 1.0e6,
    delta_ge=2 * np.pi * 0.5e6,
    drive_scale=2 * np.pi * 25e6,
    n_max=40,
    n_th=0.05,
    T0=1.5e-6,
    time_step=4e-9,
    pulse_type='Smooth_Square',
    pulse_shape_info=dict(beta=5, tau_edge=8e-9),
    store_trajectories=True,
)

# Check one desired waveform first. The result contains status/reason and
# trajectory['time'], trajectory['n_g'], trajectory['n_e'].
single_result = Readout_pulse_shape_photon_filter(
    R_amp_in=0.03,
    R_pulse_time_in=400e-9,
    Photon_simulation_args=Photon_simulation_args,
)

# Then use the same arguments to pre-screen the complete optimization grid.
Photon_simulation_result = Readout_pulse_shape_simulation(
    Monitor_args, Photon_simulation_args
)
Raw_data, Process_data, id = Readout_pulse_shape_full_optimization(
    Monitor_args,
    Photon_simulation_result=Photon_simulation_result,
    run=True,
    q='q0',
    Save=True,
)
```

The readout-pulse-shape pre-screen accepts an amplitude list and a `T_op` list.
For each `(R_amp, T_op)` pair it searches candidate readout durations and
retains the longest one that stays below `n_max` throughout the waveform and
is below `n_th` at `T_op`. Each retained candidate includes
`R_pulse_time` and `ringdown = T_op - R_pulse_time`.

```python
R_amp_list = [0.01, 0.02, 0.03, 0.04]
T_op_list = [200e-9, 300e-9, 400e-9]

Photon_simulation_result = Readout_pulse_shape_photon_pre_screen(
    R_amp_list, T_op_list, Photon_simulation_args
)

# Keep the original lists here. The full optimization uses the selected
# R_pulse_time and ringdown stored in the pre-screen result, and skips
# rejected R_amp/T_op points before measurement.
Raw_data, Process_data, id = Readout_pulse_shape_full_optimization(
    Monitor_args,
    Photon_simulation_result=Photon_simulation_result,
    R_amp_list=R_amp_list,
    T_op_list=T_op_list,
    run=True,
    q='q0',
    Save=True,
)
```

`Readout_photon_evolution_plot` in `Visualized_library.py` plots one selected
waveform. Supply
optional calibrated experimental photon data as `dict(time=..., n_g=...,
n_e=...)` or `dict(time=..., n_bar=...)` to overlay experimental points on the
same photon-evolution axis. Raw IQ shots from the full optimization are not
photon-number data and are therefore not overlaid automatically.

`Readout_optimization.py` also contains a disabled-by-default
`plot_photon_simulation_validation` cell. When enabled after the existing
AC-Stark and `Readout_pulse_shaping` cells have run, it converts the fitted
frequency shifts into calibrated experimental `n_g` points and overlays them
on the simulation for that experiment's actual `Stark_amp` and `Stark_Du`.
Use identical waveform settings and AC-Stark calibration for the comparison.

`drive_scale` is the user-calibrated conversion from the program's readout
amplitude to cavity drive rate; without it, a photon-number threshold cannot
be calculated. Set `store_trajectories=True` only when the arrays are needed
for plotting, since retaining every grid point can use substantial memory. A
single-pulse call retains its trajectory by default. `n_max` is optional and
limits photon population anywhere during the pulse; `n_th` limits residual
photons at `T0` for a single-waveform check, or at each supplied `T_op` during
the duration-search pre-screen. Set `duration_step` (normally 1 ns) to control
the resolution of the selected readout duration.
The existing optimization schedule does not retune its readout frequency for
each amplitude. Thus the midpoint relation above is a pre-screen assumption:
update the actual readout-frequency calibration per amplitude before treating
the resulting hardware sweep as midpoint readout.

## Readout-pulse-shaping waveform selection

`Readout_pulse_shaping` can use a waveform different from the configured
ordinary readout for its leading Stark/readout-drive pulse. Use
`Stark_pulse_type` and, when needed, `Stark_pulse_shape_info`:

```python
Raw_data_rpsh, Process_data_rpsh, id_rpsh = Readout_pulse_shaping(
    Stark_amp=0.1,
    Stark_Du=15e-6,
    ring_down=5e-6,
    xyf_LO=3.2e9,
    xyf_start=3e9,
    xyf_end=3.1e9,
    pi_pulse_delay_time=20e-6,
    Stark_pulse_type="Gaussian",
    Stark_pulse_shape_info={},
    run=True,
    q="q1",
)
```

Supported target-pulse waveforms are `Square`, `Smooth_Square`, `Gaussian`,
and `DRACHMA`. `DRACHMA` requires `Stark_pulse_shape_info` to include both
`kl` and `X_eff`. Set both new arguments to `None` (the default) to retain the
previous behavior, where the target pulse follows the configured readout
waveform.

These arguments affect only the preceding `Stark_pulse`. The final ordinary
`Readout` used to measure the qubit continues to use
`Exper_config.Readout_data.pulse_type[q]` and its configured
`pulse_shape_info[q]`; its amplitude, duration, and integration settings are
unchanged.
