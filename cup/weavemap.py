# How fast does a square net feed ripples twice as long? For any liquid, note, loudness and skin.
import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, subprocess, sys, json, time
from concurrent.futures import ThreadPoolExecutor
from scipy.optimize import brentq
O='out/map/'; os.makedirs(O,exist_ok=True); DEEP=.02
LIQ={'water':(7.2e-5,1e-6),'warm water':(6.7e-5,4.7e-7),'soapy water':(3.0e-5,1e-6),'ethanol':(2.8e-5,1.5e-6),'thin oil':(2.07e-5,1e-6),'oil':(2.05e-5,3.4e-6),'half glycerol':(5.95e-5,5e-6),'mercury':(3.6e-5,1.13e-7)}
class L:
    def __init__(s,name,skin=0): s.name,s.skin=name,skin; s.T,s.nu=LIQ[name]
    def om(s,k): return np.sqrt(k*np.tanh(k*DEEP)*(9.81+s.T*k*k))
    def k(s,hz): return brentq(lambda k:s.om(k)-2*np.pi*hz,1,1e5)
    def wear(s,k): w=np.sqrt(s.nu*s.om(k)/2)*k; return 2*s.nu*k*k+(w/np.sinh(2*k*DEEP) if k*DEEP<20 else 0)+s.skin*w/2/np.tanh(k*DEEP)
    def start(s,hz): k=s.k(hz/2); return 4*s.wear(k)*s.om(k)/k
    def note(s): return s.om(2*np.sqrt(9.81/2/s.T))/np.pi
def run(a):
    name,skin,hz,push,n,fine=a[:6]; finest=a[6] if len(a)>6 else 0; l=L(name,skin); K=l.k(hz/2); m=6*n//64//(fine or 1); box=m*2*np.pi/K; W=l.wear(K)
    sec=min(float(os.environ.get('CAP','60')),max(10/W/(push-1)*.6+4,8/l.wear(K/2)*.5+6)); sec=round(sec*hz/2)*2/hz; tag=O+f'{name}-{skin}-{hz}-{push}-{n}-{fine}-{finest}'.replace(' ','_')
    x,y=np.meshgrid(*[np.arange(n)/n*2*np.pi]*2); h0=.3*np.sqrt(W/l.om(K))/K*1.4; r=np.random.default_rng(1)
    h=h0*(np.cos(m*x)+np.cos(m*y+1))+1e-8*(np.cos(m//2*x+.7)+np.cos(m//2*y+2)); np.concatenate([h,h*0]).astype(np.float32).tofile(tag+'.in')
    c=['./cup.exe','run',f'tones={hz}:{push*l.start(hz):.6f}',f'tension={l.T}',f'viscosity={l.nu}',f'skin={skin}',f'depth={DEEP}',f'box={box:.7f}',f'n={n}',f'dt={1/hz/28/(fine or 1):.9f}',f'finest={finest}','noise=1e-12',f'seconds={sec}','every=1000','threads=1',f'load={tag}.in',f'png={tag}',f'snap={56*(fine or 1)*max(1,round(hz/8))}']
    q=subprocess.run(c,capture_output=True,text=True); g=dict(liquid=name,skin=skin,hz=hz,push=push,n=n,fine=fine,finest=finest,start=l.start(hz),wear=W,wear2=l.wear(K/2),om=l.om(K),k=K,seconds=sec)
    if 'blew' in q.stdout or not os.path.exists(tag+'.snaps'): g['growth']=None; g['why']=(q.stdout+q.stderr)[-80:]; return g
    s=np.fromfile(tag+'.snaps',np.float32).reshape(-1,2,n,n)[:,0].astype(float); F=2*abs(np.fft.fft2(s))/n/n; net=(F[:,0,m]+F[:,m,0])/2; j=m//2; t=np.arange(len(s))*2*max(1,round(hz/8))/hz; best=None
    for e in (F[:,0,j],F[:,j,0]):                 # the long ripple along x, along y: fit where the net stands still and the long one is small
        ok=(e<.03*net)&(e>1e-11)&(abs(net/np.median(net[np.arange(len(net))>len(net)//5][:max(4,int((e<.03*net).sum()))])-1)<.06)&(t>1)
        if ok.sum()>6:
            i=np.where(ok)[0]; i=i[len(i)//3:]; v=np.polyfit(t[i],np.log(e[i]),1); best=max(best if best is not None else -99,v[0])
    g.update(growth=None if best is None else float(best),net=float(np.median(net[len(net)//4:len(net)//2])*1000),long=float(max(F[-1,0,j],F[-1,j,0])*1000),last=float(net[-1]*1000)); 
    for f in ('.in','.snaps','.png','.raw'):
        if os.path.exists(tag+f): os.remove(tag+f)
    return g
def go(J,at=14):
    with ThreadPoolExecutor(at) as e: return list(e.map(run,J))
if __name__=='__main__':
    print({q:round(L(q).note(),1) for q in LIQ}); t=time.time()
    for skin in (0,1): l=L('water',skin); print(skin,'start',l.start(39.5),'wear',l.wear(l.k(19.75)),l.wear(l.k(19.75)/2))
    for g in go([('water',0,39.,1.5,64,0),('water',0,37.,1.5,64,0),('water',1,39.5,1.5,64,0),('oil',0,51.,1.3,64,0),('water',1,39.5,1.2,64,0)]): print({k:(round(v,4) if isinstance(v,float) else v) for k,v in g.items()})
    print(time.time()-t)
