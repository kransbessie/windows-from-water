# Match with the formula for all 69 single notes in the seven-walled cup, how strongly each note drives the water, and a first set of note pairs.
import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import glob,json,numpy as np
from concurrent.futures import ProcessPoolExecutor
from compare import one
from predict import steep
if __name__=='__main__':
    N=sorted(f[:-7].replace('\\','/') for f in glob.glob('out/n7/n7*+27.raw'))
    with ProcessPoolExecutor(8) as e: R=sorted(e.map(one,[(m,[.0003],1.) for m in N],chunksize=4))
    h=np.array([r[1] for r in R]); m=np.array([r[3][0][0] for r in R]); s=np.array([r[3][0][1] for r in R])
    print('match median %.3f tenth %.3f worst %.3f'%(np.median(m),np.percentile(m,10),m.min())); print([(float(a),round(float(b),2),round(float(c*1e6),2)) for a,b,c in zip(h,m,s)][::4])
    good=m>.9; p=np.polyfit(np.log(h[good]),np.log(s[good]),1); print('strength ~ hz^%.2f'%p[0]); S=lambda f:np.exp(np.polyval(p,np.log(f)))
    jobs=[]
    for a,b,g,nm in ((26.25,50.25,1,'A'),(26.25,50,1,'B'),(44.5,47.25,.3,'C'),(31,44.5,.3,'D')):
        ra=(steep(7,a).mean()**.5*S(a)); rb=(steep(7,b).mean()**.5*S(b)); q=np.sqrt(g)*ra/rb; aa,ab=(.8,.8*q) if q<1 else (.8/q,.8); print(nm,a,b,'shake %.3f %.3f'%(aa,ab))
        for grid in (128,256): jobs.append(f"p{nm}{grid} sides=7 tones={a:g}:{aa:.3f},{b:g}:{ab:.3f} meniscus=0.0004 cup=0.03632 box=0.09 n={grid} dt={1/b/56:.8f} noise=1e-6 seconds={6 if grid==128 else 4} every=20 shots=300 stop=9 threads={1 if grid==128 else 4}")
    os.makedirs('out/pair7',exist_ok=True); open('out/pair7/jobs','w',newline='\n').write('\n'.join(jobs)+'\n')
