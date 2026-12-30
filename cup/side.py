# Simulated beside formula, painted alike; and ring counts of the pairs.
import os,sys,glob; os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from PIL import Image
from draw import field,wave
from walls import cup
from predict import steep,share
from concurrent.futures import ProcessPoolExecutor
def light(G,H,r,r0):
    """G: moments x 2 slopes, H: moments of height -> picture as in glass.py"""
    q=r<r0*.985; s=np.array([(g**2).sum(0) for g in G]); s/=s.mean(0)[q].mean()*1.; L=np.exp(-1.6*s*.5).mean(0) if False else np.exp(-.8*s).mean(0)
    h=(abs(H)/np.array([1.])[:,None,None]).mean(0); h=h/h[q].std()/1.9*.95 if False else h/np.sqrt((H**2).mean(0)[q].mean())
    L=np.clip((L-.3)/.6,0,1)**1.3; a=np.clip(h/2.2,0,1)[...,None]; deep,ruby,gold=(np.array(c)/255. for c in((22,60,170),(190,24,40),(255,205,90)))
    c=np.where(a<.5,deep+(ruby-deep)*a*2,ruby+(gold-ruby)*(a*2-1))*L[...,None]*1.15+np.array((.02,.02,.03)); c[~q]=0; c[(r>=r0*.985)&(r<r0*1.05)]=(.79,.75,.68)
    A=np.dstack([np.clip(c,0,1),(r<r0*1.05).astype(float)]); return Image.fromarray((A*255).astype(np.uint8))
def grid(n,N,box):
    y,x=(np.mgrid[:N,:N]+.5-N/2)*box/N; return x,y,np.max([x*np.sin(2*np.pi*i/n)-y*np.cos(2*np.pi*i/n) for i in range(n)],0)
def sim(name,n,box,r0,step=1):
    from glass import surface
    H=np.array([surface(f,4 if os.path.getsize(f)<9e5 else 2) for f in sorted(glob.glob(name+'+*.raw'))[::step]]); H-=H.mean(0); N=H.shape[1]; gy,gx=np.gradient(H,box/N,axis=(1,2)); x,y,r=grid(n,N,box)
    return light(np.stack([gx,gy],1),H,r,r0)
def formula(n,tones,r0,box,N=512):
    """tones: (hz, weight)"""
    x,y,r=grid(n,N,box); U=[(hz,w*field(n,r0+.0003,wave(hz),x,y)[0]) for hz,w in tones]; t=np.linspace(0,1 if len(tones)>1 else 1/tones[0][0],97 if len(tones)>1 else 28,endpoint=False)
    H=np.array([sum((u*np.exp(2j*np.pi*hz*s)).real for hz,u in U) for s in t]); gy,gx=np.gradient(H,box/N,axis=(1,2)); return light(np.stack([gx,gy],1),H,r,r0)
