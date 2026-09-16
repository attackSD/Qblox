# Readout-pulse-shaping target waveform override

## Goal

Allow `Readout_pulse_shaping` to select the waveform used by the leading
Stark/readout-drive pulse, without changing the normal readout pulse that
measures the qubit after the spectroscopy `pi` pulse.

## Interface

Add two optional keyword arguments to `Readout_pulse_shaping` and its
schedule function:

```python
Stark_pulse_type: str | None = None
Stark_pulse_shape_info: dict | None = None
```

`None` retains the existing behavior: the target pulse uses the current
readout pulse type and shape information from the experiment configuration.
When supplied, the arguments apply only to `Stark_pulse`.

## Supported waveform types

The override accepts the waveform names already supported by `Stark_pulse`:
`Square`, `Smooth_Square`, `Gaussian`, and `DRACHMA`.

`DRACHMA` requires the existing `kl` and `X_eff` entries in
`Stark_pulse_shape_info`; invalid waveform input must fail before a hardware
schedule is submitted.

## Invariants

- The final `Readout(...)` call keeps using the normal readout configuration
  (`R_amp`, `R_duration`, `R_integration`, pulse type, and shape info).
- Existing calls that do not pass either new argument behave unchanged.
- The mission metadata records the requested target-pulse override so saved
  data can be interpreted later.
- No top-level measurement is run during validation.

## Verification

Add an offline schedule-level test using stubs. It will prove that:

1. a Gaussian override reaches `Stark_pulse`;
2. the following ordinary `Readout` call still receives the configured
   waveform;
3. omitted override retains the configured waveform;
4. an unsupported waveform is rejected without constructing a schedule.

Run the focused test, syntax compilation for modified source, and
`git diff --check`.
