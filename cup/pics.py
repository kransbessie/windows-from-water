# The pictures of parts 1 and 3: the simulated cups (s*) and the same cups from the formula (f*). Also checks the triangle solved by hand.
import os,sys; os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from PIL import Image
from side import sim,formula
from walls import cup
P=[('nf',3,28.5),('nf',4,47.25),('nf',5,25.75),('nf',6,24.5),('nf2',7,30),('nf',8,52.25),('nf2',9,28.5),('nf',10,47.25),('nf',11,55),('nf2',12,75),('nf',13,85)]
def find(n,h):
    for d in ('nf2','nf'):
        if os.path.exists(f'out/{d}/n{n}-{h:g}+27.raw'): return f'out/{d}/n{n}-{h:g}'
def go(a):
    n,h,k=a; r0,box=cup(n); m=find(n,h)
    if not m: return n,h,'missing'
    im=(sim(m,n,box,r0) if k=='s' else formula(n,[(h,1)],r0,box)).rotate(180); im=im.crop(im.getbbox()); im.thumbnail((560,560),Image.LANCZOS); im.save(f'out/pics/{k}{n}.webp',quality=86); return n,h,im.size
if __name__=='__main__':
    os.makedirs('out/pics',exist_ok=True)
    with ProcessPoolExecutor(8) as e: print(*e.map(go,[(n,h,'s') for _,n,h in P]+[(7,30,'f'),(5,25.75,'f'),(9,28.5,'f'),(13,85,'f')]),sep='\n')
    # the triangle solved by hand: u = sum sin(k(H/2 - p_i)) / sin(k H/2), p_i the distance from wall i
    from draw import field,wave
    r0=cup(3)[0]+.0003; k=wave(28.5); x,y=np.random.default_rng(1).uniform(-.03,.03,(2,4000)); p=np.array([r0-(x*np.sin(2*np.pi*i/3)-y*np.cos(2*np.pi*i/3)) for i in range(3)]); q=p.min(0)>0; H=3*r0
    u=sum(np.sin(k*(H/2-a)) for a in p)/np.sin(k*H/2); v,_=field(3,r0,k,x,y); print('triangle by hand against fitted, largest difference',abs(u-v)[q].max(),'of',abs(v)[q].max(),q.sum())
