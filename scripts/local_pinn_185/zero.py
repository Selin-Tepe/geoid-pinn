import json, numpy as np
from common import *
Z = {}
for b in (0.1,):
    for s in (0, 1):
        tr, va = real_split(b, s); t = (va.kind == 'terrestrial').to_numpy(); r = va.res_mgal.to_numpy()
        Z[str(s)] = [float(np.sqrt(np.mean(r[t]**2))), float(np.sqrt(np.mean(r[~t]**2)))]
json.dump(Z, open('zero.json', 'w')); print(Z)
