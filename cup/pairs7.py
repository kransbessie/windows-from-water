# Pair search on the simulated single notes (not the formula): 7 inside, 14 or 21 outside.
import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import glob,re,numpy as np
from concurrent.futures import ProcessPoolExecutor
from count_walls import RINGS,T
r0,box=.036333,.09
def f(name):
    H=np.array([np.fromfile(q,np.float32) for q in sorted(glob.glob(name+'+*.raw'))]); N=int(H.shape[1]**.5); H=H.reshape(-1,N,N).astype(float); H-=H.mean(0); gy,gx=np.gradient(H,box/N,axis=(1,2)); s=(gx**2+gy**2).mean(0); o=[]
    for a,b in RINGS:
        R=np.linspace(a,b,10)[:,None]*r0; x,y=N/2-.5+R*np.cos(T)*N/box,N/2-.5+R*np.sin(T)*N/box; i,j=x.astype(int),y.astype(int); u,v=x-i,y-j
        o.append(np.fft.rfft(s[j,i]*(1-u)*(1-v)+s[j,i+1]*u*(1-v)+s[j+1,i]*(1-u)*v+s[j+1,i+1]*u*v,axis=1)[:,:65])
    F=np.array(o); return float(re.match(r'.*-([\d.]+)$',name).group(1)),F/abs(F[:,:,0]).mean(),abs(F[:,:,0]).mean()
if __name__=='__main__':
    names=[q[:-7] for q in glob.glob('out/n7/n7*+27.raw')]
    with ProcessPoolExecutor(8) as e: Q=sorted(e.map(f,names,chunksize=4),key=lambda q:q[0])
    h=np.array([q[0] for q in Q]); F=np.array([q[1] for q in Q]); M=np.array([q[2] for q in Q])
    for want in ((1,1,3,3),(1,1,2,2),(1,1,2,3),(1,2,3,3),(2,2,3,3)):
        best=[]
        for i in range(len(h)):
            for g in (0,.2,.35,.6,1,1.7,3,5):
                p=(abs(F[i][None]+g*F[i+1:])**2).sum(2)
                if not len(p): continue
                s=p[:,:,1:]/p[:,:,1:].sum(2)[:,:,None]; w=np.stack([s[:,r,7*m-1] for r,m in enumerate(want)],1); c=np.sqrt(p[:,:,1:].sum(2)/p[:,:,0]); v=np.where(c.min(1)>.08,w.min(1),0); j=int(v.argmax()); best.append((round(v[j],3),h[i],h[i+1+j] if g else 0,g,round((g*M[i]/M[i+1+j])**.5,3),w[j].round(2).tolist(),c[j].round(2).tolist()))
        best.sort(key=lambda b:-b[0]); print([7*m for m in want]); [print('  ',*map(str,b)) for b in best[:4]]
