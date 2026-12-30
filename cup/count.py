# Counts petals ring by ring in a photo: count.py photo cx cy radius (pixels)
import sys,numpy as np
from PIL import Image
im=np.asarray(Image.open(sys.argv[1]).convert('L')).astype(float); cx,cy,R=map(float,sys.argv[2:5])
t=np.arange(720)/720*2*np.pi
if len(sys.argv)>5: t=t[(t<np.radians(20))|(t>np.radians(160))]      # upper part only, image y points down
for a,b in ((.12,.25),(.25,.4),(.4,.55),(.55,.7),(.7,.85),(.85,.97)):
    p=0
    for r in np.linspace(a,b,12)*R:
        v=im[np.clip((cy+r*np.sin(t)).astype(int),0,im.shape[0]-1),np.clip((cx+r*np.cos(t)).astype(int),0,im.shape[1]-1)]; v=v-v.mean()
        p=p+np.array([abs((v*np.exp(-1j*m*t)).sum())**2 for m in range(0,61)])
    p[:4]=0; o=np.argsort(p)[::-1][:4]; print('ring %.2f-%.2f'%(a,b),' '.join('%d:%.2f'%(m,p[m]/p.sum()) for m in o))
