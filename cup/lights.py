# Counts lights ring by ring in long exposures of saved surfaces: lights.py name ...   (name+00.raw, name+01.raw, ...)
import sys,glob,numpy as np
from glass import surface,BOX,CUP
if sys.argv[1].startswith('box='): BOX=float(sys.argv.pop(1)[4:])
for name in sys.argv[1:]:
    fs=sorted(glob.glob(name+'+*.raw'))
    if not fs: print(name,'nothing saved'); continue
    H=np.array([surface(f,1) for f in fs]); H-=H.mean(0); N=H.shape[1]; dx=BOX/N
    gy,gx=np.gradient(H,dx,axis=(1,2)); s=(gx**2+gy**2).mean(0)           # mean steepness: dark where high
    t=np.arange(720)/720*2*np.pi; out=[]
    for a,b in ((.1,.3),(.3,.5),(.5,.7),(.7,.95)):
        p=0; level=0
        for r in np.linspace(a,b,10)*CUP:
            v=s[((N/2+r*np.sin(t)/dx)).astype(int),((N/2+r*np.cos(t)/dx)).astype(int)]; level+=v.mean()/10
            p=p+abs(np.fft.rfft(v-v.mean()))[:49]**2
        o=np.argsort(p)[::-1][:3]; out.append('%.1f-%.1f (steep %.3f) '%(a,b,level**.5)+' '.join('%d:%.2f'%(m,p[m]/p.sum()) for m in o))
    print(name,'|',' | '.join(out))
