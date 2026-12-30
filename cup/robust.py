# Note pairs whose layered counts survive small errors: walls 0.2 to 0.4 mm out, friction 1 to 1.4, loudness off by a third.
import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,json,numpy as np
from concurrent.futures import ProcessPoolExecutor
from predict import steep
n=int(sys.argv[1]); H=np.arange(14,66.1,.5); V=[(.0002,1.),(.0003,1.2),(.0004,1.),(.0003,1.4)]
def f(a): S=steep(n,a[0],*a[1]); return np.fft.rfft(S,axis=2)[:,:,:65],S.mean()
if __name__=='__main__':
    with ProcessPoolExecutor(12) as e: R=list(e.map(f,[(h,v) for v in V for h in H],chunksize=8))
    N=len(H); F=np.array([r[0] for r in R]).reshape(len(V),N,4,10,65); M=np.array([r[1] for r in R]).reshape(len(V),N); F=F/M[1][None,:,None,None,None]
    for want in ((1,1,3,3),(1,1,2,2),(2,2,3,3),(1,1,2,3),(1,2,3,3),(2,1,3,3)):
        best=[]
        for i in range(N):
            for g in (.2,.35,.6,1,1.7,3,5):
                worst=9
                for v in range(len(V)):
                    for wob in (.7,1.4):
                        p=(abs(F[v,i][None]+g*wob*F[v,i+1:])**2).sum(2); s=p[:,:,1:]/p[:,:,1:].sum(2)[:,:,None]; w=np.stack([s[:,r,n*m-1] for r,m in enumerate(want)],1).min(1); c=np.sqrt(p[:,:,1:].sum(2)/p[:,:,0]).min(1); worst=np.minimum(worst,np.where(c>.1,w,0))
                if i<N-1: j=int(np.argmax(worst)); best.append((round(float(worst[j]),3),float(H[i]),float(H[i+1+j]),g))
        best.sort(reverse=True); print([n*w for w in want],best[:5])
