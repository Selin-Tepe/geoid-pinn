import json, sys
base = dict(world='real', block=0.1, opt_name='soap', lr=0.02, H=30000.0, omega=1.5, w_L=1.0, w_T=300.0, w_d=10.0, steps=2000, seed=0)
V = {'base': {}, 'wT30': dict(w_T=30.0), 'wT100': dict(w_T=100.0), 'wT1000': dict(w_T=1000.0), 'wL03': dict(w_L=0.3), 'wL10': dict(w_L=10.0),
     'wd1': dict(w_d=1.0), 'wd3': dict(w_d=3.0), 'huber': dict(huber=1.0), 'off': dict(w_off=1.0), 'om3': dict(omega=3.0),
     'st4000': dict(steps=4000), 'H15': dict(H=15000.0)}
for k, v in V.items():
    for s in (0, 1):
        print(json.dumps(dict(base, **v, tag=f'{k}_b{s}', split_seed=s, out='r1.jsonl')))
