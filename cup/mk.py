import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from predict import steep
from walls import job
# strength of the push from the wall, from the 69 single notes: falls as hz^-1.14
S=lambda f:f**-1.14; jobs=[]
for nm,a,b,g in (('E',14.5,32,.35),('F',14.5,32,.6),('G',31,57,.6),('H',18,51,.6)):
    q=np.sqrt(g)*steep(7,a).mean()**.5*S(a)/(steep(7,b).mean()**.5*S(b)); aa,ab=(.8,.8*q) if q<1 else (.8/q,.8); print(nm,a,b,round(aa,3),round(ab,3))
    for grid in ((128,256) if nm in 'EG' else (128,)): jobs.append(f"p{nm}{grid} sides=7 tones={a:g}:{aa:.3f},{b:g}:{ab:.3f} meniscus=0.0004 cup=0.03632 box=0.09 n={grid} dt={1/b/(56 if b>40 else 70):.8f} noise=1e-6 seconds={14 if grid==128 else 9} every=20 shots=320 stop=9 threads={2 if grid==128 else 7}")
os.makedirs('out/pair7b',exist_ok=True); open('out/pair7b/jobs','w',newline='\n').write('\n'.join(jobs)+'\n')
