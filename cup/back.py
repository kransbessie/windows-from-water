# Backwards: from a drawn window to the cup and the notes. Uses only draw.py.
import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,json,numpy as np
from concurrent.futures import ProcessPoolExecutor
from draw import coefficients,bessel,wave
from walls import cup
NR,NT=36,16; RHO=(np.arange(NR)+.5)/NR*.97; PHI=(np.arange(NT)+.5)/NT       # rho: share of the way to the wall; phi: 0 middle of a wall, 1 corner
NOTES=np.arange(14,90.1,.25)
def spots(n):
    """r (in wall distances) and angle of the half wedge, and the area of each spot"""
    t=PHI*np.pi/n; r=RHO[:,None]/np.cos(t)[None]; w=r*r/RHO[:,None]; return r,np.broadcast_to(t,r.shape),w/w.sum()
def steep(a):
    """mean square steepness and its swing, on the half wedge, both over the area mean of the first"""
    n,hz,shift,ex=a; r0,_=cup(n); r,t,w=spots(n); R=r*r0; k=wave(hz,ex); o,c,_=coefficients(n,r0+shift,k); ur=ut=0; d=1e-6
    for m,q in zip(o,c):
        J=bessel(m,k*R); ur=ur+q*(bessel(m,k*(R+d))-bessel(m,k*(R-d)))/(2*d)*np.cos(m*t); ut=ut-q*J*m/R*np.sin(m*t)
    a=(abs(ur)**2+abs(ut)**2)/2; b=abs(ur**2+ut**2)/2; g=(a*w).sum(); return (a/g).ravel(),(b/g).ravel()
def light(A,B):
    """brightness of the long exposure, as painted (cup.js)"""
    return np.clip((np.exp(-.8*A)*np.i0(.8*B)-.3)/.6,0,1)**1.3
def corr(L,T,w):
    L=L-(L*w).sum(-1,keepdims=True); T=T-(T*w).sum(); return (L*T*w).sum(-1)/np.sqrt((L*L*w).sum(-1)*(T*T*w).sum()+1e-30)
LIB={}
def lib(n):
    if n not in LIB:
        f=f'out/back/lib{n}.npz'; q=np.load(f); LIB[n]=(q['a'],q['b'])
    return LIB[n]
G=(.12,.25,.5,1,2,4,8)
def search(n,T,keep=5):
    """best single notes and pairs for target T (half wedge, flat): first every pair by steepness alone, then the best 3000 by painted light"""
    A,B=lib(n); w=spots(n)[2].ravel(); N=len(A); t=T-(T*w).sum(); t=t/np.sqrt((t*t*w).sum()); C=A-1; K=(C*w)@C.T; p=-(C*w)@t; d=np.diag(K)
    one=corr(light(A,B),T,w); out=[(float(one[i]),float(NOTES[i]),0,0) for i in np.argsort(-one)[:keep]]
    S=np.array([(p[:,None]+g*p[None])/np.sqrt(d[:,None]+2*g*K+g*g*d[None]) for g in G]); S[:,np.tril_indices(N)[0],np.tril_indices(N)[1]]=-9
    I=np.argpartition(-S.ravel(),3000)[:3000]; g,i,j=np.unravel_index(I,S.shape); q=np.array(G)[g][:,None]
    c=corr(light((A[i]+q*A[j])/(1+q),np.hypot(B[i],q*B[j])/(1+q)),T,w); two=[(float(c[m]),float(NOTES[i[m]]),float(NOTES[j[m]]),float(q[m,0])) for m in np.argsort(-c)[:200]]
    return out,two
VAR=((.0003,1.),(.0002,1.),(.0004,1.),(.0003,1.4))
def sturdy(a):
    """lowest match when the walls or the friction are a little off"""
    n,T,c=a; w=spots(n)[2].ravel(); s=[]
    for v in VAR:
        A,B=steep((n,c[1])+v)
        if not c[2]: s.append(corr(light(A,B),T,w)); continue
        E,F=steep((n,c[2])+v); s+=[corr(light((A+q*E)/(1+q),np.hypot(B,q*F)/(1+q)),T,w) for q in ((c[3],) if v is not VAR[0] else (c[3],c[3]*.6,c[3]*1.6))]
    return float(min(s)),c
if __name__=='__main__':
    os.makedirs('out/back',exist_ok=True); J=[(n,h,.0003,1.) for n in range(3,14) for h in NOTES]
    with ProcessPoolExecutor(16) as e: R=list(e.map(steep,J,chunksize=20))
    for i,n in enumerate(range(3,14)): q=R[i*len(NOTES):(i+1)*len(NOTES)]; np.savez(f'out/back/lib{n}.npz',a=np.float32([x[0] for x in q]),b=np.float32([x[1] for x in q]))
