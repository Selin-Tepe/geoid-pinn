"""python cv.py OUT spacing depth '[[w_air,mu,lam],...]'  — withheld 0.1 deg blocks, no GSVS17 value used."""
exec(open('tg.py').read())
out, spacing, depth, combos = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), json.loads(sys.argv[4])
tr, va = split(0.1); t0 = time.time()
s = Set(tr, spacing, depth, prior=any(c[1] for c in combos)); Av = amat(va, s.S, s.sc)
for w_air, mu, lam in combos:
    coef, off = s.solve(w_air, mu, lam)
    class r: pass
    r.sc, r.coef, r.off = s.sc, coef, off
    rt, ra, score, zt, za = misfit(r, va, Av)
    row = dict(spacing=spacing, depth_km=depth, w_air=w_air, mu=mu, lam=lam, va_terr=rt, va_air=ra, score=score, zt=zt, za=za)
    print(json.dumps({k: round(v, 4) for k, v in row.items()}), f'{time.time()-t0:.0f}s', flush=True)
    with open(out, 'a') as f: f.write(json.dumps(row)+'\n')
