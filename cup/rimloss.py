# How much do my walls soak up? Free long ripples (24 mm) in a dish, no friction, no shaking.
from weavemap import *
l=L('water',0); K=l.k(9.75); n=128
def one(a):
    R,sides=a; box=2*R*(1.42 if sides==4 else 1.06); f=np.fft.fftfreq(n,box/n)*2*np.pi/K; k=np.hypot(*np.meshgrid(f,f)); s=np.zeros((2,n,n)); e=np.fft.ifft2(np.fft.fft2(np.random.default_rng(4).normal(size=(n,n)))*((k>.85)&(k<1.15))).real; g=(np.arange(n)+.5-n/2)*box/n; X,Y=np.meshgrid(g,g); s[0]=1e-6*e/e.std()*((np.hypot(X,Y) if sides!=4 else np.maximum(abs(X),abs(Y)))<R); t=O+f'rl{R}{sides}'; s.astype(np.float32).tofile(t+'.in')
    subprocess.run(['./cup.exe','run','tones=40:0','viscosity=1e-12','tension=7.2e-5','depth=0.015',f'box={box}',f'cup={R}',f'sides={sides}','n=128','dt=0.0009','noise=1e-15','seconds=4','every=99',f'load={t}.in',f'png={t}','snap=111'],capture_output=True)
    v=np.fromfile(t+'.snaps',np.float32).reshape(-1,2,n,n)[:,0].std((1,2)); return R,sides,'left after 0,1,2,3,4 s',np.round(v[::10]/v[0],3)
cg=(l.om(K*1.01)-l.om(K*.99))/(K*.02); print('24 mm ripples: energy travels %.0f cm/s; clean friction %.2f, half skin %.2f per second'%(cg*100,l.wear(K),L('water',.5).wear(K)))
with ThreadPoolExecutor(3) as e:
    for r in e.map(one,[(.085,0),(.085,4),(.055,0)]): print(*r)
