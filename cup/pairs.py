# Which two notes together put 5 lights inside and 15 outside? Mean steepness of far-apart notes simply adds.
import glob,re,sys,numpy as np
from glass import surface
BOX=.09; F={}
for f in glob.glob('w*+00.raw'):
    n=f[:-7]; H=np.array([surface(g,1) for g in sorted(glob.glob(n+'+*.raw'))]); H-=H.mean(0)
    gy,gx=np.gradient(H,BOX/128,axis=(1,2)); F[float(n[1:])]=(gx**2+gy**2).mean(0)
t=np.arange(360)/360*2*np.pi
def ring(s,a,b):
    out=[]
    for r in np.linspace(a,b,8)*.035:
        x,y=64-.5+r*np.cos(t)/BOX*128,64-.5+r*np.sin(t)/BOX*128; i,j=x.astype(int),y.astype(int); u,v=x-i,y-j
        out.append(s[j,i]*(1-u)*(1-v)+s[j,i+1]*u*(1-v)+s[j+1,i]*(1-u)*v+s[j+1,i+1]*u*v)
    return np.array([np.fft.rfft(o)[:46] for o in out])
R={h:(ring(s,.1,.35),ring(s,.65,.95)) for h,s in F.items()}
def share(z,m): p=(abs(z)**2).sum(0); return p[m]/p[1:].sum()
best=[]
for a in R:
    for b in R:
        if a==b: continue
        for g in (0.3,.6,1,1.7,3):
            i,o=R[a][0]+g*R[b][0],R[a][1]+g*R[b][1]; best.append((min(share(i,5),share(o,15)),share(i,5),share(o,15),a,b,g))
for x in sorted(best,reverse=True)[:12]: print('inside 5: %.2f outside 15: %.2f  %.2f Hz with %.2f Hz, light x%.1f'%x[1:])
print('single',sorted(((round(min(share(i,5),share(o,15)),2),h) for h,(i,o) in R.items()),reverse=True)[:4])
