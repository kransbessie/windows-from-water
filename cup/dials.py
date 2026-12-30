import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from draw import *
from walls import cup
from compare import load,inside
for name,n,hz in (('out/nf2/n7-30',7,30),('out/nf/n5-25.75',5,25.75),('out/nf/n13-85',13,85),('out/nf/n6-24.5',6,24.5)):
    U,x,y,r0,H=load(name,n); q=inside(n,r0*.93,x,y); k=wave(hz); print(n,hz,'k r = %.1f, corner %.1f, ripple %.2f mm'%(k.real*r0,k.real*r0/np.cos(np.pi/n),2000*np.pi/k.real))
    full,_=field(n,r0+.0003,k,x,y); c=lambda a,b:abs(np.vdot(a,b))/np.sqrt(np.vdot(a,a).real*np.vdot(b,b).real)
    print('   terms: match with full formula / with simulation / wall misfit',[(t,)+(lambda u,e:(round(c(u[q],full[q]),3),round(c(u[q],U[q]),3),round(e,2)))(*field(n,r0+.0003,k,x,y,terms=t)) for t in range(1,10)])
