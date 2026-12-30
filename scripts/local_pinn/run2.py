"""Candidate 2 (cleaned gravity, joint survey offsets). One run. python run.py '<json>'  keys: tag, world ('syn'|'real'), block, split_seed, model kwargs. Never reads GSVS17 observations."""
import sys, json, time, numpy as np
from fb2 import *

def evalset(world_syn, G=None):
    lat, lon, h = stations(); a = area_points(3000)
    out = []
    for la, lo, hh in ((lat, lon, h), a):
        p = torch.tensor(enu(la, lo, hh)[0], dtype=torch.float32)
        T = (sample2190(G, la, lo, hh, 'T') if G is not None else band_truth(la, lo, hh)[0]) if world_syn else None
        out.append((p, T, C.normal_gravity_at_height(la, hh)))
    return out

def zerr(T_pred, T, gam):
    return float(100*np.std((T_pred - T)/gam, ddof=1))

def synthetic2190_t(tr, va, scen, seed=0, noise_t=1.6, noise_a=1.0, off=1.2):
    """common.synthetic2190 with room for 137 survey groups."""
    G = truth2190(scen, seed); rng = np.random.default_rng(100+seed); offs = rng.normal(0, off, 200); out = []
    for d in (tr, va):
        if d is None:
            out.append(None); continue
        d = d.copy(); _, _, r = enu(d.lat, d.lon, d.h_ell)
        terr = (d.kind == 'terrestrial').to_numpy()
        la, lo, h = d.lat.to_numpy(), d.lon.to_numpy(), d.h_ell.to_numpy()
        g = sample2190(G, la, lo, h, 'dg'); T = sample2190(G, la, lo, h, 'T')
        g = np.where(terr, g - 2*T/r, g)/C.MGAL
        g = g + rng.normal(0, 1, len(d))*np.where(terr, noise_t, noise_a)
        g = g + np.where(terr, offs[np.clip(d.grp.to_numpy()+1, 0, 199)], 0.0)
        d['res_mgal'] = g; d['res'] = g*C.MGAL; out.append(d)
    return out + [G]

def main(cfg):
    world, block = cfg.pop('world'), cfg.pop('block', 0.0); tag = cfg.pop('tag'); sseed = cfg.pop('split_seed', 0)
    out = cfg.pop('out', 'res.jsonl')
    tr, va = real_split(block, sseed)
    G = None
    scen = cfg.pop('scen', None)
    if world == 'syn' and scen:
        tr, va, G = synthetic2190_t(tr, va, scen)
    elif world == 'syn':
        tr, va = synthetic(tr, va, seed=cfg.pop('noise_seed', 0))
    ev = evalset(world == 'syn', G)
    dv = tensors(va) if va is not None else None
    dt = tensors(tr.sample(min(len(tr), 6000), random_state=0))
    scale = float(tr.res.std())
    def curve(m, off):
        r = {}
        for name, d in (('tr', dt), ('va', dv)):
            if d is None: continue
            t, a = resid(m, d, off)
            r[name+'_t'] = float(np.sqrt(np.mean(t**2))); r[name+'_a'] = float(np.sqrt(np.mean(a**2)))
        if world == 'syn':
            r['z_st'], r['z_ar'] = (zerr(m.T_np(p), T, g) for p, T, g in ev)
        return r
    t0 = time.time()
    m, off, hist = train(tr, curve=curve, scale=scale, **cfg)
    row = dict(tag=tag, scen=scen, proc=PROC, world=world, block=block, split_seed=sseed, cfg=cfg, sec=time.time()-t0, hist=hist)
    with open(out, 'a') as f: f.write(json.dumps(row)+'\n')
    last = hist[-1]
    print(tag, ' '.join(f'{k}={v:.3f}' for k, v in last.items() if isinstance(v, float)), f'{row["sec"]:.0f}s', flush=True)
    if cfg.get('seed', 0) == 0 and out == 'res.jsonl':
        pass

if __name__ == '__main__':
    main(json.loads(sys.argv[1]))
