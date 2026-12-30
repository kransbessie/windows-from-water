# Rays per ring for every run of walls.py. python count_walls.py folder -> folder/counts.json and a summary
import sys,glob,json,re,numpy as np
from concurrent.futures import ProcessPoolExecutor
from walls import cup
RINGS=((.1,.3),(.3,.5),(.5,.7),(.7,.95)); T=np.arange(1440)/1440*2*np.pi
def rings(name,n):
    """Share of each ray count (1..64) in each ring of the long exposure, and the ripple height in mm."""
    r0,box=cup(n); H=np.array([np.fromfile(f,np.float32) for f in sorted(glob.glob(name+'+*.raw'))]); N=int(H.shape[1]**.5); H=H.reshape(-1,N,N).astype(float); H-=H.mean(0)
    gy,gx=np.gradient(H,box/N,axis=(1,2)); s=(gx**2+gy**2).mean(0); out=[]
    for a,b in RINGS:
        p=0
        for r in np.linspace(a,b,10)*r0:
            x,y=N/2-.5+r*np.cos(T)*N/box,N/2-.5+r*np.sin(T)*N/box; i,j=x.astype(int),y.astype(int); u,v=x-i,y-j
            p=p+abs(np.fft.rfft(s[j,i]*(1-u)*(1-v)+s[j,i+1]*u*(1-v)+s[j+1,i]*(1-u)*v+s[j+1,i+1]*u*v))[:65]**2/len(T)**2
        out.append((p[1:]/p[1:].sum(),(p[1:].sum()/p[0])**.5))
    yy,xx=(np.mgrid[:N,:N]+.5-N/2)*box/N; return out,float(H[:,np.hypot(xx,yy)<r0].std()*1000)
def one(name):
    n,hz=re.match(r'.*n(\d+)-([\d.]+)$',name).groups(); n=int(n); o,h=rings(name,n)
    return dict(n=n,hz=float(hz),mm=h,top=[int(p.argmax())+1 for p,_ in o],share=[[float(x) for x in p] for p,_ in o],contrast=[float(c) for _,c in o],own=[float(p[n-1::n].sum()) for p,_ in o])
if __name__=='__main__':
    d=sys.argv[1]; names=[f[:-7].replace('\\','/') for f in glob.glob(d+'/n*+27.raw')]
    with ProcessPoolExecutor(6) as e: R=sorted(e.map(one,names,chunksize=8),key=lambda q:(q['n'],q['hz']))
    json.dump(R,open(d+'/counts.json','w'))
    for n in range(3,14):
        Q=[q for q in R if q['n']==n]
        if not Q: continue
        print(f"\n{n} walls, {len(Q)} notes, multiples of {n}: {np.mean([q['own'] for q in Q]):.2f} of the pattern")
        for k in (1,2,3):
            m=n*k; B=sorted(Q,key=lambda q:-min(s[m-1] for s in q['share']))[:2]
            print(f"  {m:2d} everywhere:",' | '.join(f"{q['hz']:g} Hz "+' '.join(f"{s[m-1]:.2f}" for s in q['share'])+f" contrast {min(q['contrast']):.2f} {q['mm']:.4f} mm" for q in B))
    # Does one rule say when the walls show? k r / n^2: how many ripples deep the corners are, up to a constant.
    import math
    def k(hz,T=7.2e-5,g=9.81):
        lo,hi=1.,1e5
        for _ in range(60):
            m=(lo+hi)/2
            if (g*m+T*m**3)*math.tanh(m*.015)<(2*math.pi*hz)**2: lo=m
            else: hi=m
        return lo
    x=np.array([k(q['hz'])*cup(q['n'])[0]/q['n']**2 for q in R]); y=np.array([np.mean(q['contrast']) for q in R]); own=np.array([np.mean(q['own']) for q in R])
    print('\nripples counted by k r / n^2 -> contrast (median), share of the walls\' own counts')
    for a,b in ((0,.08),(.08,.12),(.12,.18),(.18,.27),(.27,.4),(.4,.6),(.6,1),(1,2),(2,9)):
        z=(x>=a)&(x<b)
        if z.any(): print(f"  {a:4.2f}-{b:4.2f}  {np.median(y[z]):.3f} ({np.percentile(y[z],25):.3f} to {np.percentile(y[z],75):.3f})  {own[z].mean():.2f}  {z.sum()} runs, walls {sorted({R[i]['n'] for i in np.where(z)[0]})}")
