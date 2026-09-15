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
