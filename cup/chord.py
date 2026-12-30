# The chord that draws a window: up to 10 notes in one cup, chosen one at a time, each time trying every note and loudness, then re-tuned.
import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,json,numpy as np
from concurrent.futures import ProcessPoolExecutor
from back import *; from windows import W,sample
def shine(A,B,g):
    """A,B: notes x spots, g: shares of the light bending"""
    g=np.asarray(g,float); g=g/g.sum(); return light0(g@A,np.log(np.i0(.8*g[:,None]*B)).sum(0))
def light0(S,I): return np.clip((np.exp(-.8*S+I)-.3)/.6,0,1)**1.3
U=(0.,.05,.1,.17,.26,.38,.5,.62)                                            # share given to the newcomer
def retune(i,g,T,w,A,B,passes=2):
    best=corr(shine(A[i],B[i],g),T,w)
    for _ in range(passes):
        for m in range(len(i)):
            for f in (.6,.8,1.25,1.6):
                h=g.copy(); h[m]*=f; c=corr(shine(A[i],B[i],h),T,w)
                if c>best: best,g=c,h
    return best,g
def chord(n,T,most=10,ban=None):
    A,B=lib(n); w=spots(n)[2].ravel(); c=corr(light(A,B),T,w); i=[int(c.argmax())]; g=np.array([1.]); out=[(float(c.max()),list(i),[1.])]
    while len(i)<most:
        g=g/g.sum(); top=(-9,)
        for u in U[1:]:
            S=(1-u)*(g@A[i])+u*A; I=np.log(np.i0(.8*(1-u)*g[:,None]*B[i])).sum(0)+np.log(np.i0(.8*u*B)); c=corr(light0(S,I),T,w); j=int(c.argmax())
            if c[j]>top[0]: top=(c[j],j,u)
        i=i+[top[1]]; g=np.append(g*(1-top[2]),top[2]); _,g=retune(i,g,T,w,A,B)
        for m in range(len(i)):                                             # try to swap each note for a better one
            o=[a for a in range(len(i)) if a!=m]; G=g/g.sum(); S=G[o]@A[[i[a] for a in o]]+G[m]*A; I=np.log(np.i0(.8*G[o][:,None]*B[[i[a] for a in o]])).sum(0)+np.log(np.i0(.8*G[m]*B)); c=corr(light0(S,I),T,w); i[m]=int(c.argmax())
        c,g=retune(i,g,T,w,A,B); out.append((float(c),list(i),(g/g.sum()).tolist()))
    return out
def go(a):
    if isinstance(a,str): n,f=W[a]; return a,n,chord(n,sample(n,f))
    from chance import blobs
    n,s,z=a; return 'random',n,chord(n,sample(n,blobs(n,s,z)))
if __name__=='__main__':
    J=list(W)+[(n,s,z) for n in (5,6,7,9,12) for z in (.5,.75) for s in range(4)]
    with ProcessPoolExecutor(16) as e: R=list(e.map(go,J))
    json.dump(R,open('out/back/chords.json','w')); K=(1,2,3,4,6,8,10)
    print(' '*28,*('%5d'%k for k in K))
    for r in R[:len(W)]: print(f'{r[0]:28s}',*('%5.2f'%r[2][k-1][0] for k in K))
    print(f'{"random drawings, median":28s}',*('%5.2f'%np.median([r[2][k-1][0] for r in R[len(W):]]) for k in K))
