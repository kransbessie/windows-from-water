# Ray counts from the formula alone, compared with the simulated sweep; then note pairs for a layered rose with n walls.
import os; os.environ['OMP_NUM_THREADS']=os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,json,numpy as np
from concurrent.futures import ProcessPoolExecutor
from draw import coefficients,bessel,wave
from walls import cup
RINGS=((.1,.3),(.3,.5),(.5,.7),(.7,.95)); T=np.arange(720)/720*2*np.pi; SHIFT=.0003
def steep(n,hz,shift=SHIFT,ex=1.):
    """Mean steepness of the long exposure on circles; angles 0..2 pi. Returns rings x 10 circles x 720."""
    r0,_=cup(n); k=wave(hz,ex); o,a,_=coefficients(n,r0+shift,k); out=[]
    for A,B in RINGS:
        R=np.linspace(A,B,10)*r0; ur=0; ut=0
        for m,c in zip(o,a):
            d=1e-6; J=bessel(m,k*R); dJ=(bessel(m,k*(R+d))-bessel(m,k*(R-d)))/(2*d); ur=ur+c*np.outer(dJ,np.cos(m*T)); ut=ut-c*np.outer(J*m/R,np.sin(m*T))
        out.append((abs(ur)**2+abs(ut)**2)/2)
    return np.array(out)
def share(S): p=(abs(np.fft.rfft(S,axis=2))**2).sum(1)[:,:65]; return p[:,1:]/p[:,1:].sum(1)[:,None],np.sqrt(p[:,1:].sum(1)/p[:,0])
def top(a): s,c=share(steep(*a)); return s.argmax(1)+1,s,c
if __name__=='__main__':
    Q=json.load(open('out/n/counts.json'))+json.load(open('out/nf/counts.json'))+json.load(open('out/nf2/counts.json')); N=len(Q)-21
    with ProcessPoolExecutor(8) as e: P=list(e.map(top,[(q['n'],q['hz'],.0003) for q in Q],chunksize=8))
    ok=np.array([[p[0][i]==q['top'][i] for i in range(4)] for p,q in zip(P,Q)]); co=np.array([q['contrast'] for q in Q]); cp=np.array([p[2] for p in P])
    print('coarse runs: strongest count right in %.0f%% of rings; where the walls show (contrast>0.15) %.0f%%'%(100*ok[:N].mean(),100*ok[:N][co[:N]>.15].mean()))
    print('fine runs:   %.0f%%; where the walls show %.0f%%'%(100*ok[N:].mean(),100*ok[N:][co[N:]>.15].mean())); print('contrast: correlation %.3f'%np.corrcoef(co.ravel(),cp.ravel())[0,1])
    n=int(sys.argv[1]); H=np.arange(14,75.1,.25)
    with ProcessPoolExecutor(8) as e: S=dict(zip(H,e.map(steep,[n]*len(H),H,chunksize=8)))
    F=np.array([np.fft.rfft(S[h]/S[h].mean(),axis=2)[:,:,:65] for h in H])      # adds up, so pairs are cheap
    for want in ((1,1,3,3),(1,1,2,2),(1,2,3,3),(1,1,2,3)):
        best=[]
        for i,a in enumerate(H):
            for g in (.3,1,3):
                p=(abs(F[i][None]+g*F[i+1:])**2).sum(2); s=p[:,:,1:]/p[:,:,1:].sum(2)[:,:,None]; w=np.stack([s[:,r,n*m-1] for r,m in enumerate(want)],1); c=np.sqrt(p[:,:,1:].sum(2)/p[:,:,0])
                for j in np.argsort(-w.min(1))[:3]: best.append((w[j].min(),a,H[i+1+j],g,w[j].round(2).tolist(),c[j].round(2).tolist()))
        best.sort(key=lambda x:-x[0]); print('want',[n*w for w in want]); [print('   ',*b[1:]) for b in best[:5]]
