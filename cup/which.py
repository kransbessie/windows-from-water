# Shown only the simulated water: which of the drawings does it look most like? Any turn allowed.
from rimfind import *; import glob
from scipy.ndimage import map_coordinates as mc
def f(i):
    H=np.array([np.fromfile(q,np.float32) for q in sorted(glob.glob(f'out/rimwin/w{i}+*.raw'))]); H=H.reshape(-1,256,256); H-=H.mean(0); gy,gx=np.gradient(H,axis=(1,2)); e=gx**2+gy**2; e/=e.mean(0).mean(); L=np.exp(-e).mean(0)
    r=(np.arange(40)+.5)/40*.95; t=np.arange(360)*np.pi/180; return mc(L,[(r[:,None]*np.cos(t)*R0/.09+.5)*256-.5,(r[:,None]*np.sin(t)*R0/.09+.5)*256-.5],order=1)
if __name__=='__main__':
    N=list(W); I=[i for i in range(10) if i!=3]
    with ProcessPoolExecutor(5) as e: S=list(e.map(f,I))
    r=(np.arange(40)+.5)/40*.95; t=np.arange(360)*np.pi/180; w=np.broadcast_to(r[:,None],(40,360)); w=w/w.sum(); D=[]
    for i in I: n,g=W[N[i]]; s=1/np.cos(np.pi/n) if 'star' in N[i] else 1; D.append(sum(g((r[:,None]*np.sin(t)+a)*s,(r[:,None]*np.cos(t)+b)*s) for a in (-.03,0,.03) for b in (-.03,0,.03))/9)
    ok=0
    for a,i in enumerate(I):
        q=[max(corr(np.roll(S[a],k,1).ravel(),d.ravel(),w.ravel()) for k in range(0,360,2)) for d in D]; o=np.argsort(q)[::-1]; ok+=o[0]==a; print(f'{N[i]:26s} own {q[a]:.2f}, most like: {N[I[o[0]]]} {q[o[0]]:.2f}, next: {N[I[o[1]]]} {q[o[1]]:.2f}')
    print(ok,'of',len(I))
