# Network with an exactly solved last layer (Supplementary Material, "Exactly Solved Last Layer")

A single hidden layer of random, frozen neurons; the last-layer weights of the PINN (and of its DDN) are fitted by one
linear solve. `kk.py` the model, `uz.py` shared settings, `final2.py` the frozen candidates, `score.py` the single
GSVS17 score, `gps.py` the check at the GPS/leveling marks.

The files are kept as they were run: the paths point to the original working directories and have to be adapted
before a new run. Settings were chosen on synthetic series before GSVS17 was scored.
