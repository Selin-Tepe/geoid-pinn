"""Station-level extra analyses on the per-station GSVS17 dumps of finished runs (no new GSVS17 pass, no tuning).

    python scripts/analyze_stations.py --runs outputs/rerun/runs --tag FINALea6c4 --out results/eksik_analizler

A1  learned correction c = zeta_pred - zeta_base (net minus reference+RTM): STD, max, correlation with the base residual
A3  block bootstrap over stations (contiguous blocks along the survey line) for PINN-base, DDN-PINN, DDN-base STD differences
B2  slope RMS (mm/km) per baseline bin, base vs PINN vs DDN
B8  base (no network) STD inside/outside the leave-out longitude bands
Everything is mean-removed STD in cm (as the project metric).
"""
import argparse, json, sys
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pinngeoid.metrics import haversine_matrix_km, slope_rms, std_after_mean_removal   # noqa: E402
from pinngeoid.evaluate import SLOPE_BINS_KM                                           # noqa: E402


def load(runs, tag):
    rows = {}
    for d in sorted(Path(runs).glob(f"*{tag}_*_s*")):
        f = d / "gsvs17_stations.csv"
        if not f.exists():
            continue
        mode = "pinn" if d.name.startswith("PINN") else "ddn"
        seed = int(d.name.split("_s")[-1].split("_")[0])
        rows[(mode, seed)] = pd.read_csv(f)
    return rows


def sd(x, ddof=1):
    x = np.asarray(x, float); x = x - x.mean()
    return float(np.sqrt((x ** 2).sum() / (len(x) - ddof)))


def blocks_along_track(lat, lon, length_km):
    order = np.argsort(lon)
    la, lo = lat[order], lon[order]
    d = np.r_[0, np.cumsum(haversine_matrix_km(la, lo)[np.arange(len(la) - 1), np.arange(1, len(la))])]
    b = np.floor(d / length_km).astype(int)
    idx = [order[b == k] for k in np.unique(b)]
    return d, order, idx


def boot(stats_fn, blocks, n_total, B, rng):
    out = []
    nb = len(blocks)
    for _ in range(B):
        pick = rng.integers(0, nb, nb)
        ii = np.concatenate([blocks[k] for k in pick])
        out.append(stats_fn(ii))
    return np.array(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default=str(ROOT / "outputs" / "rerun" / "runs"))
    ap.add_argument("--tag", default="FINALea6c4")
    ap.add_argument("--out", default=str(ROOT / "results" / "eksik_analizler"))
    ap.add_argument("--B", type=int, default=4000)
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    R = load(a.runs, a.tag)
    modes = {m: sorted(s for (mm, s) in R if mm == m) for m in ("pinn", "ddn")}
    print("runs:", modes)
    ref = next(iter(R.values()))
    lat, lon, obs = ref["lat"].to_numpy(), ref["lon"].to_numpy(), ref["zeta_obs"].to_numpy()
    base = ref["zeta_base"].to_numpy()
    for k, v in R.items():
        assert np.allclose(v["zeta_base"], base) and np.allclose(v["zeta_obs"], obs), k
    pred = {k: v["zeta_pred"].to_numpy() for k, v in R.items()}
    eb = base - obs
    n = len(obs)
    log = []
    P = lambda s="": (print(s), log.append(s))

    # ---------------- headline
    P("## Başlık sayıları (cm, ortalama çıkarılmış STD, ddof=1, n=%d)" % n)
    P(f"- Ağsız taban (EIGEN-6C4+RTM): {100*sd(eb):.3f}")
    for m in ("pinn", "ddn"):
        v = [100 * sd(pred[(m, s)] - obs) for s in modes[m]]
        P(f"- {m.upper()}: {np.mean(v):.3f} ± {np.std(v, ddof=1) if len(v)>1 else float('nan'):.3f} (seed {len(v)}: {', '.join(f'{x:.2f}' for x in v)})")

    # ---------------- A1 correction
    P("\n## A1. Ağın taban üzerine eklediği düzeltme c = ζ_ağ − ζ_taban (istasyonlarda)")
    P("| model | seed | STD(c) cm | maks |c−ort| cm | ort(c) cm | korelasyon(c, taban artığı) | regresyon eğimi c~e_b | STD(taban)→STD(ağ) |")
    P("|---|---|---|---|---|---|---|---|---|")
    corr_rows = []
    for (m, s), p in sorted(pred.items()):
        c = p - base
        cc = c - c.mean(); ee = eb - eb.mean()
        r = float((cc * ee).sum() / np.sqrt((cc ** 2).sum() * (ee ** 2).sum()))
        slope = float((cc * ee).sum() / (ee ** 2).sum())
        P(f"| {m} | {s} | {100*sd(c):.2f} | {100*np.abs(cc).max():.2f} | {100*c.mean():+.2f} | {r:+.2f} | {slope:+.2f} | {100*sd(eb):.2f}→{100*sd(p-obs):.2f} |")
        corr_rows.append(dict(model=m, seed=s, std_c_cm=100 * sd(c), max_c_cm=100 * np.abs(cc).max(), corr=r, slope=slope))
    pd.DataFrame(corr_rows).to_csv(out / "A1_duzeltme_istatistik.csv", index=False)
    cm = {m: np.mean([pred[(m, s)] for s in modes[m]], axis=0) - base for m in ("pinn", "ddn") if modes[m]}
    if "pinn" in cm and "ddn" in cm:
        cp, cd = cm["pinn"] - cm["pinn"].mean(), cm["ddn"] - cm["ddn"].mean()
        P(f"\nSeed ortalaması: STD(c_PINN) = {100*sd(cm['pinn']):.2f} cm, STD(c_DDN) = {100*sd(cm['ddn']):.2f} cm; korelasyon(c_PINN, c_DDN) = {np.corrcoef(cp, cd)[0,1]:+.2f}; "
          f"korelasyon(c_PINN, e_taban) = {np.corrcoef(cp, eb - eb.mean())[0,1]:+.2f}, korelasyon(c_DDN, e_taban) = {np.corrcoef(cd, eb - eb.mean())[0,1]:+.2f}")
    if len(modes["pinn"]) > 1:
        cs = np.array([pred[("pinn", s)] - base for s in modes["pinn"]]); cs = cs - cs.mean(1, keepdims=True)
        cor = np.corrcoef(cs)[np.triu_indices(len(cs), 1)]
        P(f"PINN seed'leri arası düzeltme korelasyonu (ort): {cor.mean():+.2f} (min {cor.min():+.2f})")
    if len(modes["ddn"]) > 1:
        cs = np.array([pred[("ddn", s)] - base for s in modes["ddn"]]); cs = cs - cs.mean(1, keepdims=True)
        cor = np.corrcoef(cs)[np.triu_indices(len(cs), 1)]
        P(f"DDN seed'leri arası düzeltme korelasyonu (ort): {cor.mean():+.2f} (min {cor.min():+.2f})")
    # correction per wavelength band along track: simple smoothing split (running mean 50 km)
    d, order, _ = blocks_along_track(lat, lon, 1e9)
    np.savez(out / "A1_istasyon_duzeltme.npz", lat=lat, lon=lon, base_err=eb, **{f"{m}_s{s}": pred[(m, s)] - base for (m, s) in pred})

    # ---------------- effective sample size of the base residual along the line
    eo = (eb - eb.mean())[order]
    ac = np.correlate(eo, eo, "full")[len(eo) - 1:] / (eo ** 2).sum()
    k = 0
    while k + 1 < len(ac) and ac[k + 1] > 0:
        k += 1
    n_eff = n / (1 + 2 * ac[1:k + 1].sum())
    step_km = np.median(np.diff(d))
    P(f"\nTaban artığının hat boyu özilintisi: ilk sıfır geçişi {k} istasyon (~{k*step_km:.1f} km); etkin bağımsız örnek ≈ {n_eff:.0f} / {n}")

    # ---------------- A3 block bootstrap
    P("\n## A3. İstasyon düzeyi blok-bootstrap (hat boyunca bitişik bloklar, %d tekrar; seed ortalaması üzerinden)" % a.B)
    rng = np.random.default_rng(0)
    seeds_p, seeds_d = modes["pinn"], modes["ddn"]
    E_p = np.array([pred[("pinn", s)] - obs for s in seeds_p]); E_d = np.array([pred[("ddn", s)] - obs for s in seeds_d]) if seeds_d else None

    def sd_rows(E, ii):
        x = E[:, ii]; x = x - x.mean(1, keepdims=True)
        return np.sqrt((x ** 2).sum(1) / (x.shape[1] - 1))

    def stat(ii):
        sb = sd(eb[ii]); sp = sd_rows(E_p, ii).mean()
        r = [sp - sb]
        if E_d is not None:
            sdd = sd_rows(E_d, ii).mean(); r += [sdd - sp, sdd - sb]
        return r

    full = [100 * (sd_rows(E_p, np.arange(n)).mean() - sd(eb))]
    if E_d is not None:
        sdd0 = sd_rows(E_d, np.arange(n)).mean(); sp0 = sd_rows(E_p, np.arange(n)).mean()
        full += [100 * (sdd0 - sp0), 100 * (sdd0 - sd(eb))]
    names = ["PINN − taban", "DDN − PINN", "DDN − taban"][:len(full)]
    P("| blok uzunluğu | blok sayısı | " + " | ".join(f"{nm} (cm) [%95 GA]" for nm in names) + " |")
    P("|---|---|" + "---|" * len(names))
    for L in (None, 10, 25, 50):
        if L is None:
            blocks = [np.array([i]) for i in range(n)]; lab = "tek istasyon (iid, karşılaştırma)"
        else:
            _, _, blocks = blocks_along_track(lat, lon, L); lab = f"{L} km"
        res = 100 * boot(stat, blocks, n, a.B, rng)
        cells = []
        for j in range(len(names)):
            lo, hi = np.percentile(res[:, j], [2.5, 97.5])
            cells.append(f"{full[j]:+.2f} [{lo:+.2f}, {hi:+.2f}]")
        P(f"| {lab} | {len(blocks)} | " + " | ".join(cells) + " |")
    # paired seed-level: PINN better than base?
    P("\nNot: GSVS17'nin kendi doğruluğu ~1,2 cm; bootstrap yalnız istasyon örneklemesini (ve eğitim seed'lerini) kapsar, ölçü gürültüsünü değil.")

    # ---------------- B2 slope RMS
    P("\n## B2. Eğim RMS (mm/km), baz uzunluğu sınıfına göre (seed ortalaması ± sd)")
    dm = haversine_matrix_km(lat, lon)
    sl = lambda diff: {(lo, hi): r for lo, hi, r, _ in slope_rms(diff, dm, SLOPE_BINS_KM)}
    sb = sl(eb); sp = [sl(pred[("pinn", s)] - obs) for s in seeds_p]; sdn = [sl(pred[("ddn", s)] - obs) for s in seeds_d]
    P("| baz (km) | taban | PINN | DDN |"); P("|---|---|---|---|")
    rows = []
    for key in sb:
        f = lambda L: (f"{np.mean([x[key] for x in L]):.2f} ± {np.std([x[key] for x in L], ddof=1):.2f}" if len(L) > 1 else (f"{L[0][key]:.2f}" if L else "-"))
        P(f"| {key[0]}–{key[1]} | {sb[key]:.2f} | {f(sp)} | {f(sdn)} |")
        rows.append(dict(lo=key[0], hi=key[1], base=sb[key], pinn=np.mean([x[key] for x in sp]), ddn=np.mean([x[key] for x in sdn]) if sdn else np.nan))
    pd.DataFrame(rows).to_csv(out / "B2_egim_rms.csv", index=False)

    # ---------------- B8 band in/out base STD (ddof=0 as train.py)
    P("\n## B8. Mekânsal blok testi: ağsız tabanın bant içi/dışı STD (cm, ddof=0, train.py ile aynı tanım)")
    lon_g = np.mod(lon, 360.0)
    sd0 = lambda x: 100 * float(np.std(np.asarray(x) - np.mean(x)))
    P("| bant (boylam) | n içi | n dışı | taban içi | taban dışı |"); P("|---|---|---|---|---|")
    for lo_, hi_ in ((252.0, 253.0), (253.0, 254.0), (254.0, 255.3)):
        inb = (lon_g >= lo_) & (lon_g <= hi_)
        P(f"| {lo_:g}–{hi_:g} | {int(inb.sum())} | {int((~inb).sum())} | {sd0(eb[inb]):.2f} | {sd0(eb[~inb]):.2f} |")
    (out / "analyze_stations_cikti.md").write_text("\n".join(log), encoding="utf-8")


if __name__ == "__main__":
    main()
