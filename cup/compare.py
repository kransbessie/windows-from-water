import os; os.environ['OPENBLAS_NUM_THREADS']='1'
# How well does draw.py match the simulated runs? compare.py folder shift(mm) extra-friction
import sys,glob,re,numpy as np
from concurrent.futures import ProcessPoolExecutor
from draw import field,wave
from walls import cup
def inside(n,r0,x,y): return np.max([x*np.sin(2*np.pi*i/n)-y*np.cos(2*np.pi*i/n) for i in range(n)],0)<r0
def load(name,n):
    r0,box=cup(n); H=np.array([np.fromfile(f,np.float32) for f in sorted(glob.glob(name+'+*.raw'))]); N=int(H.shape[1]**.5); H=H.reshape(-1,N,N).astype(float); H-=H.mean(0)
    p=np.exp(-2j*np.pi*np.arange(len(H))/28); y,x=(np.mgrid[:N,:N]+.5-N/2)*box/N
    return (H*p[:,None,None]).mean(0)*2,x,y,r0,H
def one(a):
    name,shifts,ex=a; n,hz=re.match(r'.*n(\d+)-([\d.]+)$',name).groups(); n=int(n); hz=float(hz); U,x,y,r0,H=load(name,n); q=inside(n,r0*.93,x,y); U=U[q]; out=[]
    swing=(abs(U)**2).mean()/2/(H[:,q]**2).mean()
    for s in shifts:
        u,err=field(n,r0+s,wave(hz,ex),x,y); u=u[q]; c=abs(np.vdot(u,U))/np.sqrt(np.vdot(u,u).real*np.vdot(U,U).real)
        out.append((c,abs(np.vdot(u,U)/np.vdot(u,u)),err))
    return n,hz,swing,out
if __name__=='__main__':
    d=sys.argv[1]; S=[float(v)/1000 for v in sys.argv[2].split(',')]; ex=float(sys.argv[3]); names=sorted(f[:-7].replace('\\','/') for f in glob.glob(d+'/n*+27.raw'))
    if len(sys.argv)>4: names=names[::int(sys.argv[4])]
    with ProcessPoolExecutor(8) as e: R=list(e.map(one,[(m,S,ex) for m in names],chunksize=4))
    print(len(R),'runs; share of motion at the note itself %.4f'%np.median([r[2] for r in R]))
    for i,s in enumerate(S):
        c=np.array([r[3][i][0] for r in R]); print('shift %+.2f mm: match median %.4f, tenth %.3f, worst %.3f, over 0.95: %.2f, wall misfit max %.1e, strength %.2e'%(s*1000,np.median(c),np.percentile(c,10),c.min(),(c>.95).mean(),max(r[3][i][2] for r in R),np.median([r[3][i][1] for r in R])))
