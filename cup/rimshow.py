# Drawn window, formula, simulation, side by side; and how well each pair matches.
from rimfind import *; from rimchord import shineq
import glob
from scipy.special import i0e
from PIL import Image
from draw import wave,bessel
BOX=.09
def logi0(z): return np.log(i0e(z))+z
def paint(L,A,r):
    deep,ruby,gold=(np.array(c)/255. for c in((22,60,170),(190,24,40),(255,205,90))); a=np.clip(A,0,1)[...,None]
    c=np.where(a<.5,deep+(ruby-deep)*a*2,ruby+(gold-ruby)*(a*2-1))*L[...,None]*1.15+np.array((.02,.02,.03)); c[r>=.985]=0; c[(r>=.985)&(r<1.05)]=(.89,.85,.78); return Image.fromarray((np.dstack([np.clip(c,0,1),(r<1.05)*1.])*255).astype(np.uint8)).rotate(180)
def go(a):
    i,name,n,b=a; M=400; y,x=(np.mgrid[:M,:M]+.5-M/2)/M*2.12; r=np.hypot(x,y); s=1/np.cos(np.pi/n) if 'star' in name else 1.; f=W[name][1]; q=0
    for u in (-.012,0,.012):
        for v in (-.012,0,.012): q=q+f((x+u)*s,(-y+v)*s)/9
    v=np.clip(q,0,1)[...,None]*np.array((.96,.90,.72))+np.array((.02,.02,.03)); v[r>=.985]=0; v[(r>=.985)&(r<1.05)]=(.89,.85,.78); drawn=Image.fromarray((np.dstack([np.clip(v,0,1),(r<1.05)*1.])*255).astype(np.uint8)).rotate(180)
    # formula on the same grid
    c=np.array(b[3]); S0=0; I=0; hh=0; t=np.arctan2(y,x)+np.pi/2; Rm=np.linspace(0,1.55,1500)
    for hz,g in zip(b[2],b[4]):
        k=wave(hz); u=0
        for m,z in enumerate(c): J=bessel(n*m,k*Rm*R0)/bessel(n*m,k*(R0+SH)); u=u+z*(np.interp(r,Rm,J.real)+1j*np.interp(r,Rm,J.imag))*np.cos(n*m*t)
        uy,ux=np.gradient(u); e=(abs(ux)**2+abs(uy)**2)/2; m=e[r<.96].mean(); S0=S0+g*e/m; I=I+logi0(.8*g*abs(ux**2+uy**2)/2/m); hh=hh+g*abs(u)**2/m
    F=lambda S0,I:np.clip((np.exp(-.8*S0+I)-.3)/.6,0,1)**1.3
    form=paint(F(S0,I),.6366*np.sqrt(hh)/np.sqrt(hh[r<.96].mean()/2)/2.2,r)
    fs=sorted(glob.glob(f'out/rimwin/w{i}+*.raw'))
    if not fs: return i,name,None,[drawn,form]
    H=np.array([np.fromfile(q,np.float32) for q in fs]); N=int(H.shape[1]**.5); H=H.reshape(-1,N,N).astype(np.float32); H-=H.mean(0); gy,gx=np.gradient(H,axis=(1,2)); Y,X=(np.mgrid[:N,:N]+.5-N/2)*BOX/N/R0; rr=np.hypot(X,Y); e=gx**2+gy**2; e/=e.mean(0)[rr<.96].mean(); L=np.clip((np.exp(-.8*e).mean(0)-.3)/.6,0,1)**1.3; A=abs(H).mean(0)/np.sqrt((H**2).mean(0)[rr<.96].mean())/2.2
    from scipy.ndimage import map_coordinates as mc
    to=lambda Z:mc(Z,[(y*R0/BOX+.5)*N-.5,(x*R0/BOX+.5)*N-.5],order=1); sim=paint(to(L),to(A),r)
    # matches on the wheel of spots, all n wedges and both mirror halves of the simulation
    p,t0,w=spots(n); T=target(n,f,s); G=shineq([slopes(n,h,top=len(c))[:2] for h in b[2]],c[None],np.array(b[4])[None],w)[0]; Z=0; al=[]
    for j in range(n):
        for sg in (1,-1): a0=2*np.pi*j/n+sg*t0-np.pi/2; al.append(mc(L,[(p*np.sin(a0)*R0/BOX+.5)*N-.5,(p*np.cos(a0)*R0/BOX+.5)*N-.5],order=1).ravel())
    al=np.array(al); return i,name,(corr(G,T,w),corr(al.mean(0),T,w),corr(al.mean(0),G,w)),[drawn,form,sim]
if __name__=='__main__':
    R=json.load(open('out/back/rimchord-mine.json')); J=[(i,r[0],r[1],r[3]) for i,r in enumerate(R)]
    with ProcessPoolExecutor(5) as e: Q=list(e.map(go,J))
    o=Image.new('RGB',(200*len(Q),600),(13,26,82))
    for k,(i,name,m,P) in enumerate(Q):
        print(f'{name:28s}','not simulated' if m is None else 'formula to drawing %.2f, simulation to drawing %.2f, simulation to formula %.2f'%m)
        for j,p in enumerate(P): p.save(f'out/rimwin/{"dfs"[j]}{i}.png'); q=p.resize((192,192),Image.LANCZOS); o.paste(q,(k*200+4,j*200+4),q)
    o.save('out/rimwin.png')
