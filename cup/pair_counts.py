import glob,numpy as np
from count_walls import RINGS,T
r0,box=.036333,.09
import sys
def one(nm):
        g=int(nm.split('/')[-1][2:5]); F=sorted(glob.glob(nm+'+*.raw'))
        H=np.array([np.fromfile(f,np.float32) for f in F]); N=g; H=H.reshape(-1,N,N).astype(float); H-=H.mean(0); gy,gx=np.gradient(H,box/N,axis=(1,2)); s=(gx**2+gy**2).mean(0); o=[]
        for a,b in RINGS:
            p=0
            for r in np.linspace(a,b,10)*r0:
                x,y=N/2-.5+r*np.cos(T)*N/box,N/2-.5+r*np.sin(T)*N/box; i,j=x.astype(int),y.astype(int); u,v=x-i,y-j
                p=p+abs(np.fft.rfft(s[j,i]*(1-u)*(1-v)+s[j,i+1]*u*(1-v)+s[j+1,i]*(1-u)*v+s[j+1,i+1]*u*v))[:65]**2
            q=p[1:]/p[1:].sum(); k=np.argsort(-q)[:2]; o.append(' '.join(f'{m+1}:{q[m]:.2f}' for m in k)+f' (c {np.sqrt(p[1:].sum()/p[0]):.2f})')
        return nm+' '+' | '.join(o)

from concurrent.futures import ProcessPoolExecutor
if __name__=='__main__':
    N=sorted({f.split('+')[0].replace(chr(92),'/') for d in ('pair7b','pair7c') for f in glob.glob(f'out/{d}/p*+0.raw')+glob.glob(f'out/{d}/p*+00.raw')+glob.glob(f'out/{d}/p*+000.raw')})
    with ProcessPoolExecutor(6) as e: print(*e.map(one,N),sep='\n')
