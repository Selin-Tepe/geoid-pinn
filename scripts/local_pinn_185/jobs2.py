import json, sys
exec(open('jobs1.py').read().split('V = ')[0])
V = {'wT1000_huber': dict(w_T=1000.0, huber=1.0), 'wT3000': dict(w_T=3000.0), 'wT3000_huber': dict(w_T=3000.0, huber=1.0),
     'wT10000_huber': dict(w_T=10000.0, huber=1.0), 'wT1000_huber_st1000': dict(w_T=1000.0, huber=1.0, steps=1000), 'wT1000_st1000': dict(w_T=1000.0, steps=1000)}
for wt in (30, 100, 300, 1000, 3000):
    for hub in (0.0, 1.0):
        V[f'ddn_wT{wt}' + ('_huber' if hub else '')] = dict(w_L=0.0, w_T=float(wt), huber=hub)
for k, v in V.items():
    for s in (0, 1):
        print(json.dumps(dict(base, **v, tag=f'{k}_b{s}', split_seed=s, out='r2.jsonl')))
