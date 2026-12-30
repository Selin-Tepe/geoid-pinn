import json, sys, numpy as np
exec(open('classic_tune.py').read().split("if __name__")[0])
for block in (0.1, 0.25):
    for s in (2, 3, 4):
        tr, va = real_split(block, s); t = (va.kind == 'terrestrial').to_numpy(); y = va.res.to_numpy()/1e-5
        rms = lambda v: float(np.sqrt(np.mean(v**2)))
        src, m, N, b = normal(tr, 5000.0, 30.0); _, coef, off = solve(src, m, N, b, 5000.0, 1.0)
        r = (va.res.to_numpy() - predict_g(src, coef, off, va))/1e-5
        print(json.dumps(dict(block=block, s=s, none=[rms(y[t]), rms(y[~t])], klasik=[rms(r[t]), rms(r[~t])])), flush=True)
