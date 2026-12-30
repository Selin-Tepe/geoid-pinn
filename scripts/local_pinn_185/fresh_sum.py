import json, numpy as np
F = {(r['block'], r['s']): r for r in map(json.loads, open('fresh.jsonl'))}
R = {}
for l in open('r6.jsonl'):
    r = json.loads(l); h = r['hist'][-1]; R[(r['tag'].split('_')[0], r['block'], r['split_seed'])] = [h['va_t'], h['va_a']]
rows = []
for k, f in sorted(F.items()):
    v = {'none': f['none'], 'pinn': R[('pinn',) + k], 'ddn': R[('ddn',) + k], 'klasik': f['klasik']}
    for n, (t, a) in v.items():
        rows.append(dict(block=k[0], seed=k[1], model=n, terr=round(t, 3), air=round(a, 3), score=round(0.5*(t/f['none'][0] + a/f['none'][1]), 4)))
import pandas as pd
T = pd.DataFrame(rows); T.to_csv('/mnt/project-files/pinn_guclendirme_30aralik/gravite_yeni_bolmeler.csv', index=False)
print(T.pivot_table(index=['block', 'seed'], columns='model', values='score').round(3).to_string())
print(T.groupby(['block', 'model'])[['terr', 'air', 'score']].mean().round(3).to_string())
