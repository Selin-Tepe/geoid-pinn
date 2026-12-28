"""A4/B4: n=1000 (hold-out + early stopping, FINAL_SPARSE setting), 3 seeds: plain PINN/DDN, DDN + weight decay / small net, PINN without T prior."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
rows = []
for f in Path(sys.argv[1]).glob("runs/*/metrics.json"):
    m = json.load(open(f)); n = m["model"]
    var = next((v for v in ("wd10", "wd1", "small", "noprior") if n.endswith("_" + v) or f"_{v}_" in n), "plain")
    rows.append(dict(mode=m["mode"], var=var, seed=m["seed"], std_cm=100 * m["std_m"], best_step=m["best_step"], gap=m["gap"], val_gain=m["val_gain"], wall_s=m["wall_s"]))
d = pd.DataFrame(rows).sort_values(["mode", "var", "seed"])
print(d.to_string(index=False))
g = d.groupby(["mode", "var"]).agg(n=("std_cm", "size"), std=("std_cm", "mean"), sd=("std_cm", "std"), vg=("val_gain", "mean"), best=("best_step", "mean"))
print(g.round(3))
d.to_csv(Path(__file__).resolve().parents[1] / "results" / "eksik_analizler" / "A4_kosular.csv", index=False)
