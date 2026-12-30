# Draw a softly shaken cup without simulating it.
# The steady ripple u obeys  u_xx + u_yy + k^2 u = 0  inside, u = 1 on the wall (water there only goes up and down with the meniscus).
# So u = sum a_j J_{jn}(k r) cos(j n angle); the a_j are fitted so that u = 1 along half of one wall. Friction makes k slightly complex.
import math,numpy as np
from scipy.special import jve
T,G,NU,DEPTH=7.2e-5,9.81,1e-6,.01524
def wave(hz,extra=1.):
    w=2*math.pi*hz; lo,hi=1.,1e5
    f=lambda k:(G*k+T*k**3)*math.tanh(k*DEPTH)
    for _ in range(80):
        m=(lo+hi)/2; lo,hi=(m,hi) if f(m)<w*w else (lo,m)
    cg=(f(lo*1.0001)-f(lo*.9999))/(2*w*lo*.0002)
    return lo-1j*extra*2*NU*lo*lo/cg
def bessel(orders,z): return jve(orders,z)*np.exp(abs(np.imag(z)))
def coefficients(n,r0,k,terms=None):
    """Wall 0 has its middle at angle 0. Every order is divided by its largest size in the cup, to keep the numbers tame."""
    far=r0/math.cos(math.pi/n); J=terms or int(abs(k)*far/n)+12; o=n*np.arange(J)
    t=(np.arange(4*J)+.5)/(4*J)*math.pi/n; r=r0/np.cos(t)
    size=np.array([max(abs(bessel(m,k*np.linspace(.02,1,80)*far)).max(),1e-280) for m in o])
    A=np.array([bessel(m,k*r)/s*np.cos(m*t) for m,s in zip(o,size)]).T
    a,*_=np.linalg.lstsq(A,np.ones(len(t),complex),rcond=1e-11)
    return o,a/size,abs(A@a-1).max()
def field(n,r0,k,x,y,**kw):
    """Wall 0 lies towards -y, as in sim.jai (its outward direction is (0,-1))."""
    o,a,err=coefficients(n,r0,k,**kw); r=np.hypot(x,y); t=np.arctan2(y,x)+math.pi/2
    R=np.linspace(0,r.max()*1.001,3000); u=0
    for m,c in zip(o,a): f=c*bessel(m,k*R); u=u+(np.interp(r,R,f.real)+1j*np.interp(r,R,f.imag))*np.cos(m*t)
    return u,err
