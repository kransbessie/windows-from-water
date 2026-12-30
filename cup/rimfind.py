# From a drawn window to a round cup: the note, and a rim that rises and falls. Wave at the wall = shape of the rim.
import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,json,numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import minimize
from draw import wave,bessel
from back import corr,light
from windows import W
R0=.0376; NR,NT=48,20; RHO=(np.arange(NR)+.5)/NR*.96; SH=.00025
def spots(n): t=(np.arange(NT)+.5)/NT*np.pi/n; r=np.broadcast_to(RHO[:,None],(NR,NT)); return r,np.broadcast_to(t,r.shape),(r/r.sum()).ravel()
def target(n,f,s=1.):
    r,t,_=spots(n); o=0
    for a in (-.03,0,.03):
        for b in (-.03,0,.03): o=o+f((r*np.sin(t)+a)*s,(r*np.cos(t)+b)*s)/9
    return o.ravel()
def slopes(n,hz,sh=SH,ex=1.,top=None):
    """slope outward and slope round, at every spot, for each rim wave 0, n, 2n ... that has room"""
    k=wave(hz,ex); r,t,w=spots(n); ms=range(0,int(k.real*R0)+1,n) if top is None else [n*j for j in range(top)]; d=1e-6; X=[];Y=[]
    for m in ms:
        J=lambda q:bessel(m,k*q); s=J(np.array([R0+sh]))[0]; q=RHO*R0; X.append(np.outer((J(q+d)-J(q-d))/(2*d)/s,np.cos(m*t[0])).ravel()); Y.append(np.outer(-m/q*J(q)/s,np.sin(m*t[0])).ravel())
    X,Y=np.array(X),np.array(Y); z=np.sqrt(((abs(X)**2+abs(Y)**2)*w).sum(1)); return X,Y,z
def shine(X,Y,c,w):
    x,y=c@X,c@Y; a=(abs(x)**2+abs(y)**2)/2; b=abs(x*x+y*y)/2; g=(a*w).sum(-1,keepdims=True)+1e-30; return light(a/g,b/g)
def fit(X,Y,T,w,c):
    def f(c):
        P=np.vstack([c,c+1e-4*np.eye(len(c))]); v=corr(shine(X,Y,P,w),T,w); return -v[0],-(v[1:]-v[0])/1e-4
    q=minimize(f,c,jac=True,method='BFGS',options=dict(maxiter=60)); return -q.fun,q.x/np.sqrt((q.x**2).sum())
def one(n,T,hz,starts,seed=0):
    X,Y,z=slopes(n,hz); X/=z[:,None]; Y/=z[:,None]; w=spots(n)[2]; g=np.random.default_rng(seed); b=max((fit(X,Y,T,w,g.normal(size=len(X))) for _ in range(starts)),key=lambda q:q[0]); return float(b[0]),float(hz),(b[1]/z).tolist()
VAR=((SH,1.),(.0001,1.),(.0004,1.),(SH,1.5))
def hold(n,T,b,rng):
    """the worst match when walls, friction or the cutting of the rim (5% of its height) are a little off"""
    w=spots(n)[2]; c=np.array(b[2]); s=[]
    for v in VAR:
        X,Y,_=slopes(n,b[1],*v,top=len(c)); P=np.vstack([c]+[c+rng.normal(size=len(c))*.05*abs(c).max() for _ in range(6)]); s.append(corr(shine(X,Y,P,w),T,w).min())
    return float(min(s))
def go(a):
    if isinstance(a,str): n,f=W[a]; T=target(n,f,1/np.cos(np.pi/n) if 'star' in a else 1.); name=a
    else:
        from chance import blobs
        n,s,z=a; T=target(n,blobs(n,s,z)); name='random'
    B=sorted((one(n,T,h,4) for h in np.arange(16,90,2.)),key=lambda b:-b[0])[:6]; F=[one(n,T,b[1]+d,6,1) for b in B[:3] for d in (-1.5,-1,-.5,0,.5,1,1.5)]+B; g=np.random.default_rng(5); F=sorted(((hold(n,T,b,g),)+tuple(b) for b in F),reverse=True); m=max(F,key=lambda q:q[1]); return name,n,m,F[0]
if __name__=='__main__':
    J=list(W) if sys.argv[1]=='mine' else [(n,s,z) for n in (5,6,7,9,12) for z in (.5,.75) for s in range(4)]
    with ProcessPoolExecutor(16) as e: R=list(e.map(go,J))
    json.dump(R,open(f'out/back/rim-{sys.argv[1]}.json','w'))
    if sys.argv[1]=='mine':
        for r in R: print(f'{r[0]:28s} best {r[2][1]:.2f} at {r[2][2]} Hz (worst {r[2][0]:.2f}) | sturdy {r[3][1]:.2f} at {r[3][2]} Hz (worst {r[3][0]:.2f}), rim',(np.array(r[3][3])/max(map(abs,r[3][3]))).round(2).tolist())
    else: q=np.array([[r[2][1],r[3][1],r[3][0]] for r in R]); print('random drawings: best median %.2f, sturdy %.2f (worst %.2f), top %.2f'%(*np.median(q,0),q[:,0].max()))
