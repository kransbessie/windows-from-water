# How good a match does any drawing get? Random blobs with the same symmetry and about the same softness and share of glass as the drawn windows.
import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,json,numpy as np
from concurrent.futures import ProcessPoolExecutor
from back import *; from windows import W,sample
def blobs(n,seed,size):
    """smooth noise folded to n mirrored wedges, cut at its own middle value, as glass and lead"""
    q=np.random.default_rng(seed); K=2*np.pi/size; m=40; a=q.uniform(0,2*np.pi,m); p=q.uniform(0,2*np.pi,m); cut=None
    def f(x,y):
        r=np.hypot(x,y); s=2*np.pi/n; t=np.arctan2(x,y); t=abs((t+s/2)%s-s/2); u,v=r*np.sin(t),r*np.cos(t); z=sum(np.cos(K*(u*np.cos(b)+v*np.sin(b))+c) for b,c in zip(a,p))
        return (z>0)*1.
    return f
def go(a): n,s,z=a; T=sample(n,blobs(n,s,z)); one,two=search(n,T,1); return n,z,one[0][0],two[0][0]
if __name__=='__main__':
    J=[(n,s,z) for n in (5,6,7,8,9,12) for z in (.5,.75) for s in range(12)]
    with ProcessPoolExecutor(12) as e: R=list(e.map(go,J,chunksize=2))
    json.dump(R,open('out/back/chance.json','w'))
    for n in (5,6,7,8,9,12): q=np.array([r[2:] for r in R if r[0]==n]); print(n,'one note: median %.2f best %.2f | two notes: median %.2f, tenth best %.2f, best %.2f'%(np.median(q[:,0]),q[:,0].max(),np.median(q[:,1]),np.percentile(q[:,1],90),q[:,1].max()))
