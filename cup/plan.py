# Writes the job lists for the lattice dishes (oil) and the small cups (water).
import math
def wn(f,T,H,g=9.81):
    lo,hi=1,1e5
    for _ in range(80):
        m=(lo+hi)/2
        if math.sqrt(m*math.tanh(m*H)*(g+T*m*m))<2*math.pi*f: lo=m
        else: hi=m
    return lo
def fit(N,r):   # how badly N directions fit whole waves in a box r wavelengths wide, best over turning
    best=9
    for q in range(0,180):
        a0=q/180*math.pi/N; e=0
        for j in range(N):
            x,y=r*math.cos(a0+j*math.pi/N),r*math.sin(a0+j*math.pi/N)
            e=max(e,abs(math.hypot(round(x),round(y))/r-1)*1.0,math.hypot(round(x)-x,round(y)-y)/r)
        best=min(best,e)
    return best
size={}
for N in (4,5,6):
    r=min((x/20 for x in range(12*20,21*20)),key=lambda r:fit(N,r)); size[N]=r; print(N*2,'fold box',r,'wavelengths, misfit %.4f'%fit(N,r))
T,nu=2.05e-5,3.397e-6; out=[]
for N,fs in ((4,(27,29,33,45)),(5,(26,27,45)),(6,(27,))):
    for f in fs:
        k=wn(f/2,T,.02); a=8*nu*k*math.pi*f
        out.append(f"l{2*N}-{f} tones={f}:{a*1.08:.4f} tension={T} viscosity={nu} depth=0.02 box={size[N]*2*math.pi/k:.5f} n=128 dt={1/f/28:.7f} noise=2e-4 seconds=120 every=20")
open('l/jobs','w',newline='\n').write('\n'.join(out)+'\n')
T,nu=7.2e-5,1e-6; out=[]
for i in range(24):
    f=round(24*(100/24)**(i/23),1); k=wn(f/2,T,.01524); a=8*nu*k*math.pi*f; d=2*nu*k*k
    out.append(f"r{f} tones={f}:{a*1.9:.4f} cup=0.035 meniscus=0.0002 box=0.076 n=128 dt={1/f/28:.7f} noise=2e-4 seconds={min(90,16/d):.0f} every={min(90,16/d)/4:.2f}")
open('r/jobs','w',newline='\n').write('\n'.join(out)+'\n')
