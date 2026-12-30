exec(open('tg.py').read())
from scipy.ndimage import gaussian_filter
tr, _ = split(0); s = Set(tr, 0.05, 5); coef, off = s.solve(10, 0.3, 0.3); S = s.S; del s; gc.collect()
def T_(a, o_, hh):
    x = ecef(a, o_, hh)
    return np.concatenate([(1/np.sqrt((x[i:i+200]**2).sum(1)[:, None] + (S**2).sum(1)[None, :] - 2*x[i:i+200]@S.T))@coef for i in range(0, len(x), 200)])
c = T_(la, lo, h)/gam; print('check vs scored corr, max diff cm', 100*np.abs(c-np.load('corr_primary.npy')).max())
LA, LO = np.meshgrid(np.arange(36.0, 39.001, 1/40), np.arange(251.5, 256.501, 1/40), indexing='ij')
G = (T_(LA.ravel(), LO.ravel(), np.full(LA.size, 2200.0))/9.8).reshape(LA.shape); np.save('grid_2190.npy', G)
def split150(v):
    sig = (0.187*150/(111.2/40), 0.187*150/(111.2*np.cos(np.radians(37.5))/40))
    lo_ = gaussian_filter(v, sig, mode='nearest'); return 100*v.std(), 100*lo_.std(), 100*(v-lo_).std()
for n, f in (('2190 tuned', 'grid_2190.npy'), ('1080 tuned', 'grid_e1080.npy')):
    print(n, 'total %.2f longer than 150 km %.2f shorter %.2f' % split150(np.load(f)))
