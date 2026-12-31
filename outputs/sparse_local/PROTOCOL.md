# Local PINN with few terrestrial points (written 2026-12-31T01:41Z, before any run)

Question (Extensibility criterion, Section 1.4): is the local PINN clearly better than its DDN with only 500
terrestrial points?

Data: the main data set (e6c4). All airborne cell means and 500 terrestrial cell means drawn at random
(splits.subsample_terrestrial with seed s), s = 0..4. PINN and DDN of the same seed get the same points.
Setting: frozen2190.json, unchanged (w_L = 0 for the DDN). Nothing is chosen from these runs.
Score: standard deviation at GSVS17, against the network-free baseline 2.20 cm.
Criterion: the PINN is "clearly better" only if its score is smaller than that of the DDN in all five seeds and the
95% block-bootstrap interval (50 km) of the mean difference excludes zero. The result is reported either way.
