"""One withheld-gravity run. python withheld.py '<json>' ; keys: tag, block, split_seed, out, and train() options. GSVS17 is never read."""
import os, sys, json, time
os.environ.setdefault('PROC', 'e6c4')
from fb import *
cfg = json.loads(sys.argv[1])
tag, block, sseed, out = cfg.pop('tag'), cfg.pop('block'), cfg.pop('split_seed'), cfg.pop('out')
base = dict(opt_name='soap', lr=0.02, H=30000.0, omega=1.5, w_L=1.0, w_d=10.0, w_T=300.0, steps=2000)
cfg = dict(base, **cfg)
tr, va = real_split(block, sseed)
dv = tensors(va)
z = va.res.to_numpy()/1e-5; t = (va.kind == 'terrestrial').to_numpy()
rms = lambda v: float(np.sqrt(np.mean(v**2)))
t0 = time.time()
m, off, hist = train(tr, scale=float(tr.res.std()), **cfg)
a, b = resid(m, dv, off)
row = dict(tag=tag, block=block, split_seed=sseed, cfg=cfg, va_t=rms(a), va_a=rms(b), none_t=rms(z[t]), none_a=rms(z[~t]), sec=time.time()-t0)
row['score'] = 0.5*(row['va_t']/row['none_t'] + row['va_a']/row['none_a'])
open(out, 'a').write(json.dumps(row) + '\n')
print(tag, block, sseed, round(row['va_t'], 3), round(row['va_a'], 3), round(row['score'], 4), round(row['sec']))
