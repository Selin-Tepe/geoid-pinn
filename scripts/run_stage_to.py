"""Run (a subset of) a tune_sweep stage with a different --out directory, N jobs in parallel.

    python scripts/run_stage_to.py --stage FINAL_EA --out outputs/rerun --workers 2 --only pinn_s0,ddn_s0
Used for the 28 Dec re-runs (per-station dumps for the extra analyses); nothing is tuned here.
"""
import argparse, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import tune_sweep as T  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--stage", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--workers", type=int, default=2); ap.add_argument("--only", default=None, help="comma list of substrings; job name must contain one")
ap.add_argument("--extra", nargs=argparse.REMAINDER, default=[], help="extra train.py args appended to every job (put last)")
ap.add_argument("--tagsuffix", default="")
a = ap.parse_args()
jobs = T.STAGES[a.stage]
if a.only:
    keys = a.only.split(",")
    jobs = [j for j in jobs if any(k in j[0] for k in keys)]
env = {**os.environ, "OMP_NUM_THREADS": str(max(1, 4 // a.workers)), "PYTHONIOENCODING": "utf-8"}
common = [c for c in T.COMMON if c != "--tune"]

def run(job):
    tag, extra = job
    cmd = [sys.executable, str(ROOT / "scripts" / "train.py"), *common, *extra, *a.extra, "--tag", tag + a.tagsuffix, "--out", a.out]
    o = subprocess.run(cmd, env=env, capture_output=True, text=True)
    line = [l for l in o.stdout.splitlines() if "GSVS17 zeta STD" in l or "FAILED" in l or "skipping" in l]
    print(f"[{tag}] " + (line[-1] if line else f"no result; stderr: {o.stderr[-400:]}"), flush=True)

with ThreadPoolExecutor(a.workers) as ex:
    list(ex.map(run, jobs))
