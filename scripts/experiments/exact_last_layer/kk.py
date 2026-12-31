"""Physics-informed network with a random frozen hidden layer and an exactly solved last layer.

T(x) = sum_j a_j s_j f(w_j . u + b_j),  u = (east, north, up) in km from spherical coordinates (lambda, phi, r).
Loss (quadratic in a, survey offsets and nuisance field -> solved exactly):
  mean_terr r^2 + w_d mean_air r^2 + w_L mean_colloc (Lap T / alpha_L)^2 + ridge |a|^2 + protection of the long part
"""
import sys; sys.path.insert(0,'/home/user/work/uz')
from uz import MODES, LAT0, LAT1, LON0, LON1, H0, ALPHA_LW, coords
import numpy as np
from scipy.linalg import cho_factor, cho_solve
R0=6371.0; PH0=np.radians(37.3); L0=np.radians(254.0)          # km

def sph(lat,lon,h):
    x=np.column_stack(coords.geodetic_to_ecef(np.asarray(lat,float),np.asarray(lon,float),np.asarray(h,float)))/1000
    r=np.linalg.norm(x,axis=1); ph=np.arcsin(x[:,2]/r); la=np.unwrap(np.radians(np.asarray(lon,float)))
    return la,ph,r

class Net:
    def __init__(self,M=3000,lmin=20.,lmax=400.,q=1.0,kz=1.0,act='sin',seed=0,J=3):
        """horizontal wavelengths log-uniform in [lmin, lmax] km; vertical weight ~ N(0, (kz |k_h|)^2); prior scale of a neuron ~ wavelength^q"""
        g=np.random.default_rng(seed); lam=np.exp(g.uniform(np.log(lmin),np.log(lmax),M)); k=2*np.pi/lam; az=g.uniform(0,2*np.pi,M)
        self.w=np.column_stack([k*np.cos(az),k*np.sin(az),kz*k*g.standard_normal(M)]); self.act=act
        self.s=(lam/100)**q; self.M=M
        if act=='azal':                                            # groups of J neurons share (k, b); random vertical decay c |k|, c log-uniform in [1/kz, kz]
            K=M//J; M=self.M=K*J; lam=np.repeat(lam[:K],J); k=2*np.pi/lam; az=np.repeat(az[:K],J); self.s=(lam/100)**q
            c=np.exp(g.uniform(-np.log(kz),np.log(kz),M)); self.w=np.column_stack([k*np.cos(az),k*np.sin(az),c*k]); self.b=np.repeat(g.uniform(0,2*np.pi,K),J)
        elif act=='sin': self.b=g.uniform(0,2*np.pi,M)
        else:                                                      # tanh: the transition of each neuron crosses the region
            c=np.column_stack([g.uniform(-370,370,M),g.uniform(-290,290,M),g.uniform(-3,5,M)]); self.b=-(self.w*c).sum(1)
    def parts(self,lat,lon,h,lap=False,grad=True):
        la,ph,r=sph(lat,lon,h); rc=R0*np.cos(PH0)
        u=np.column_stack([(la-L0)*rc,(ph-PH0)*R0,r-R0])                 # km
        if self.act=='azal':
            w=self.w; z=u[:,:2]@w[:,:2].T+self.b; e=np.exp(-np.outer(u[:,2]-2.0,w[:,2]))*self.s; T=np.sin(z)*e
            if not (lap or grad): return T
            if not lap: return T,-w[:,2]*T/1000,r*1000
            a=(rc/(r*np.cos(ph)))[:,None]; b=(R0/r)[:,None]
            L=T*(w[:,2]**2-2/r[:,None]*w[:,2]-(a*w[:,0])**2-(b*w[:,1])**2)-np.cos(z)*e*(np.tan(ph)[:,None]*R0/r[:,None]**2*w[:,1])
            return T,L/1e6
        z=u@self.w.T+self.b
        if self.act=='sin': f=np.sin(z); f1=np.cos(z) if (lap or grad) else None; f2=-f
        else: f=np.tanh(z); f1=1-f*f; f2=-2*f*f1
        s=self.s; T=f*s
        if not (lap or grad): return T
        dr=f1*(self.w[:,2]*s)/1000                                  # d/dr per m
        if not lap: return T,dr,r*1000
        a=(rc/(r*np.cos(ph)))[:,None]; b=(R0/r)[:,None]; w=self.w
        L=f2*(w[:,2]**2+(a*w[:,0])**2+(b*w[:,1])**2)+f1*(2/r[:,None]*w[:,2]-np.tan(ph)[:,None]*R0/r[:,None]**2*w[:,1])
        return T,L*s/1e6                                             # per m^2

class KK:
    """Normal-equation blocks for one hidden layer; many right-hand sides / weights are then cheap."""
    def __init__(self,cells,region,net,nc=8000,seed=0,koruma='sert+'):
        self.net=net; self.kor=koruma; M=net.M
        la,lo,h=(cells[k].to_numpy() for k in ('lat','lon','h_ell')); t=(cells.kind=='terrestrial').to_numpy(); self.t=t
        gi=np.clip(cells.grp.to_numpy()+1,0,None); G=int(gi[t].max())+1; nz=np.flatnonzero(MODES.kap>0); self.nz=nz
        # projection: coefficients of the long part of every neuron at H0
        gy,gx=np.meshgrid(LAT0+(np.arange(64)+.5)/64*5,LON0+(np.arange(80)+.5)/80*8,indexing='ij'); gy,gx=gy.ravel(),gx.ravel()
        Q=(MODES.horiz(gy,gx)*MODES.norm/len(gy)).T@net.parts(gy,gx,np.full(len(gy),H0),grad=False)      # [modes, M]
        self.K=MODES.w[:,None]*Q; sert=koruma.startswith('sert'); plus=koruma=='sert+'
        T,d,r=net.parts(la,lo,h); P=MODES.at(la,lo,h)
        if sert: T=T-P@self.K; d=d+(P*MODES.kap)@self.K
        A=-d; A[t]-=2*T[t]/r[t][:,None]; A*=1e5                    # mGal per unit
        self.n_ex=G+(len(nz)+1 if plus else 0)
        X=np.zeros((len(la),self.n_ex)); X[np.flatnonzero(t),gi[t]]=1
        if plus: X[:,G:G+len(nz)]=P[:,nz]; X[~t,-1]=1
        self.A=np.hstack([A,X]).astype(np.float32)
        self.Nt=(self.A[t].T@self.A[t]).astype(float)/t.sum(); self.Na=(self.A[~t].T@self.A[~t]).astype(float)/(~t).sum()
        g=np.random.default_rng(1000+seed); cl=g.uniform(LAT0,LAT1,nc); co=g.uniform(LON0,LON1,nc); ch=g.uniform(region['h_lo'](cl,co),region['h_hi'])
        _,L=net.parts(cl,co,ch,lap=True)
        if sert: L=L+2*(MODES.at(cl,co,ch)*MODES.kap/(6371000.+ch)[:,None])@self.K
        L=L/1e-8; self.NL=(L.T@L)/nc
        self.NK=(self.K.T/MODES.norm)@self.K/ALPHA_LW**2
        self.trace=np.trace(self.Nt[:M,:M])/M
    def solve(self,Y,w_L,ridge,w_d=1.0):
        """Y: cell residuals [mGal] (n, k). ridge: penalty per a_j^2 (prior std of a neuron = data scale 1 mGal / sqrt(ridge))."""
        M,t=self.net.M,self.t; Y=Y.astype(np.float32)
        N=self.Nt+w_d*self.Na; N[:M,:M]+=w_L*self.NL+(self.NK if self.kor=='ceza' else 0); N=N.copy()
        i=np.arange(len(N)); N[i[:M],i[:M]]+=ridge+1e-10*np.trace(N[:M,:M])/M; N[i[M:],i[M:]]+=1e-3      # offsets / nuisance: weak prior, ~30 mGal/sqrt(...)
        b=(self.A[t].T@Y[t]).astype(float)/t.sum()+w_d*(self.A[~t].T@Y[~t]).astype(float)/(~t).sum()
        c=cho_solve(cho_factor(N,overwrite_a=True,check_finite=False),b,check_finite=False); self.c=c
        self.fit=np.sqrt(((Y-self.A@c.astype(np.float32))**2).mean(0)); return c[:M]
    def pot(self,lat,lon,h):
        T=self.net.parts(lat,lon,h,grad=False)
        if self.kor.startswith('sert'): T=T-MODES.at(lat,lon,h)@self.K
        return T
