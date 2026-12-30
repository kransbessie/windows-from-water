import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import re,glob,numpy as np
from draw import wave,bessel
R0,BOX=.0376,.09
def modes(k,R,ms,x,y):
    r=np.hypot(x,y); t=np.arctan2(y,x)+np.pi/2; return np.array([bessel(m,k*r)/bessel(m,k*R)*np.cos(m*t) for m in ms])
if __name__=='__main__':
    for q in open('out/rim/jobs'):
        name=q.split()[0]; hz=float(re.search(r'tones=([\d.]+)',q)[1]); c={0:float(re.search(r'meniscus=(\S+)',q)[1])}; c.update({int(a):float(b) for a,b in (z.split(':') for z in re.search(r'rim=(\S+)',q)[1].split(','))})
        H=np.array([np.fromfile(f,np.float32) for f in sorted(glob.glob(f'out/rim/{name}+*.raw'))]); N=int(H.shape[1]**.5); H=H.reshape(-1,N,N).astype(float); H-=H.mean(0); U=(H*np.exp(-2j*np.pi*np.arange(len(H))/28)[:,None,None]).mean(0)*2
        y,x=(np.mgrid[:N,:N]+.5-N/2)*BOX/N; z=np.hypot(x,y)<.93*R0; ms=list(c); v=np.array(list(c.values()))
        for sh in (0,.0002,.0003,.0004):
            u=(v[:,None]*modes(wave(hz),R0+sh,ms,x[z],y[z])).sum(0); m=abs(np.vdot(u,U[z]))/np.sqrt(np.vdot(u,u).real*np.vdot(U[z],U[z]).real)
            a,*_=np.linalg.lstsq(modes(wave(hz),R0+sh,ms,x[z],y[z]).T,U[z],rcond=None); print(name,hz,'shift',sh*1000,'match %.3f'%m,'| strength per metre of rim:',' '.join(f'{k}:{abs(q)/abs(w) if w else 0:.1e}<{np.degrees(np.angle(q/w)) if w else 0:.0f}' for k,q,w in zip(ms,a,v)))
