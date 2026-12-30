# The notes of a cup whose water is pinned at the rim: drive tone = twice the ripple's own pitch.
import math,sys
from scipy.special import jn_zeros
def note(m,n,R=.035,T=7.2e-5,H=.01524):
    k=jn_zeros(m,n)[-1]/R; return 2*math.sqrt(k*math.tanh(k*H)*(9.81+T*k*k))/2/math.pi
if __name__=='__main__':
    for f,m,n in sorted((note(m,n),m,n) for m in range(1,17) for n in range(1,9)):
        if 20<f<72: print('%.2f Hz  m=%d, row %d'%(f,m,n))
