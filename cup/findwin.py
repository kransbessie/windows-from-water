import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import json,numpy as np
from concurrent.futures import ProcessPoolExecutor
from back import *; from windows import W,sample
def go(name):
    n,f=W[name]; T=sample(n,f); one,two=search(n,T); best=max(sturdy((n,T,c)) for c in one[:3]); pair=max(sturdy((n,T,c)) for c in two[:40]); return name,n,one[0],best,two[0],pair
if __name__=='__main__':
    with ProcessPoolExecutor(10) as e: R=list(e.map(go,W))
    for r in R: print(f'{r[0]:28s} one {r[2][1]:6.2f} {r[2][0]:.2f} | pair {r[4][1]:.2f}+{r[4][2]:.2f} x{r[4][3]} {r[4][0]:.2f} | sturdy pair {r[5][1][1]:.2f}+{r[5][1][2]:.2f} x{r[5][1][3]} {r[5][1][0]:.2f} (worst {r[5][0]:.2f})')
    json.dump(R,open('out/back/found.json','w'))
