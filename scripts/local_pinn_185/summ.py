import json, sys, numpy as np, collections
Z = json.load(open('zero.json')); R = collections.defaultdict(dict)
for f in sys.argv[1:]:
    for line in open(f):
        r = json.loads(line); h = r['hist'][-1]; s = str(r['split_seed']); name = r['tag'].rsplit('_b', 1)[0]
        R[name][s] = (0.5*(h['va_t']/Z[s][0] + h['va_a']/Z[s][1]), h['va_t'], h['va_a'], h['tr_t'], h['tr_a'])
for n, v in sorted(R.items(), key=lambda kv: np.mean([x[0] for x in kv[1].values()])):
    m = np.mean(list(v.values()), 0)
    print(f'{n:14s} n={len(v)} score {m[0]:.4f}  va {m[1]:.3f}/{m[2]:.3f}  tr {m[3]:.3f}/{m[4]:.3f}  ' + ' '.join(f'{v[s][0]:.4f}' for s in sorted(v)))
