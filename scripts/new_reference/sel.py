"""One held-out-gravity run (0.1 deg blocks, 20 %). python sel.py NAME '<json>' ; env OBS. Never reads GSVS17."""
import sys, json, time, os
from fb import *
BASE = dict(opt_name='soap', lr=0.02, H=30000.0, omega=1.5, w_d=10.0, steps=2000, seed=0)
tag, cfg = sys.argv[1], dict(BASE, **json.loads(sys.argv[2]))
tr, va = real_split(0.1, 0)
dv, dt = tensors(va), tensors(tr.sample(6000, random_state=0))
def curve(m, off):
    a, b = resid(m, dt, off), resid(m, dv, off); rms = lambda v: float(np.sqrt(np.mean(v**2)))
    return dict(tr_t=rms(a[0]), tr_a=rms(a[1]), va_t=rms(b[0]), va_a=rms(b[1]))
t0 = time.time()
m, off, hist = train(tr, scale=float(tr.res.std()), curve=curve, every=500, **cfg)
y = va.res.to_numpy()/1e-5; t = (va.kind == 'terrestrial').to_numpy()
z_t, z_a = float(np.sqrt(np.mean(y[t]**2))), float(np.sqrt(np.mean(y[~t]**2)))
h = hist[-1]; score = (h['va_t']/z_t + h['va_a']/z_a)/2
row = dict(tag=tag, cfg=cfg, score=score, zero_t=z_t, zero_a=z_a, sec=time.time()-t0, **h, hist=hist)
open(os.environ['SELOUT'], 'a').write(json.dumps(row)+'\n')
print(tag, {k: round(float(row[k]), 4) for k in ('score', 'tr_t', 'tr_a', 'va_t', 'va_a', 'zero_t', 'zero_a', 'sec')}, flush=True)
