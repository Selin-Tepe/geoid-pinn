"""4 workers: held-out selection for both models, then (rule of PROTOKOL) 5+5 final seeds and the classical solution. No GSVS17 values read."""
import subprocess, json, os, time, sys
from pathlib import Path
K = Path(__file__).resolve().parent; W = Path('/home/user/yr/w'); os.chdir(W); (W/'log').mkdir(exist_ok=True); (W/'final').mkdir(exist_ok=True)
MODELS = dict(SGG='rtm', WHU='nortm')
GRID = [dict(w_L=l, w_T=t) for l in (1.0, 10.0) for t in (30.0, 300.0, 3.0)]
def env(name):
    return dict(os.environ, OBS=f'/home/user/yr/root/data/processed/obs_{name}_{MODELS[name]}.parquet', SELOUT=str(W/f'sel_{name}.jsonl'),
                OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMBA_NUM_THREADS='1', PYTHONPATH=str(K))
def sel(n, c): return (f'sel_{n}_wL{c["w_L"]:g}_wT{c["w_T"]:g}', n, ['sel.py', f'wL{c["w_L"]:g}_wT{c["w_T"]:g}', json.dumps(c)])
queue = [sel('SGG', c) for c in GRID] + [sel('WHU', c) for c in GRID]
running, done, frozen = {}, set(), {}
while queue or running:
    while queue and len(running) < 4:
        tag, n, a = queue.pop(0)
        running[tag] = (subprocess.Popen([sys.executable, str(K/a[0])] + ([n] if a[0] != 'sel.py' else []) + a[1:], env=dict(env(n), SELOUT=str(W/f'ddn_{n}.jsonl')) if tag.startswith('ayrik') else env(n), stdout=open(W/'log'/f'{tag}.log', 'w'), stderr=subprocess.STDOUT), time.time(), n)
    time.sleep(3)
    for tag, (p, t0, n) in list(running.items()):
        if p.poll() is None: continue
        del running[tag]; done.add(tag); print(tag, 'rc', p.returncode, f'{time.time()-t0:.0f}s', flush=True)
        if tag.startswith('sel_') and n not in frozen and sum(t.startswith(f'sel_{n}_') for t in done) == len(GRID):
            R = [json.loads(l) for l in open(W/f'sel_{n}.jsonl')]; assert len(R) == len(GRID)
            best = min(r['score'] for r in R)
            c = sorted([r for r in R if r['score'] <= 1.01*best], key=lambda r: (-r['cfg']['w_T'], r['score']))[0]['cfg']
            frozen[n] = dict(w_L=c['w_L'], w_T=c['w_T']); json.dump(frozen, open(W/'frozen.json', 'w'))
            print('FROZEN', n, frozen[n], time.strftime('%H:%M:%S', time.gmtime()), 'UTC', flush=True)
            new = [(f'final_{n}_{m}_{s}', n, ['final.py', m, str(s), json.dumps(frozen[n])]) for s in range(5) for m in ('pinn', 'ddn')] + [(f'klasik_{n}', n, ['classic.py']), (f'ayrik_ddn_{n}', n, ['sel.py', 'ddn_frozen', json.dumps(dict(w_L=0.0, w_T=frozen[n]['w_T']))])]
            queue = new + queue
print('ALL DONE', flush=True)
