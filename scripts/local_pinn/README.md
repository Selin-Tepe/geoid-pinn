# Finite-basis (local-net) PINN experiments

Exploratory scripts, not part of the thesis pipeline. Soft Laplace penalty, local tanh sub-networks, SOAP optimiser, prior on the disturbing potential.

- `fb.py` / `fb2.py`: network and training (`fb2` adds a prior on survey offsets).
- `run.py`, `run2.py`: setting selection on held-out gravity blocks and synthetic fields; GSVS17 observations are not read.
- `final3.py`, `final4.py`: frozen settings on all gravity (`frozen2190.json`, `frozen_c2.json`); `score3.py`, `gps2190.py`: scoring.

Paths are hard-coded for the machine they were run on (`ROOT` in `common.py`, the project output folder); adjust before running.
