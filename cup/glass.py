# Turns saved surfaces into window pictures: python glass.py out.png columns name[:label] ...
# Long exposure, as the eye sees it: tops and hollows, which swap places, both count as glass; steep places as lead.
import sys,glob,numpy as np
from PIL import Image,ImageDraw,ImageFont
BOX,CUP=0.076,0.035
def font(size):
    for f in ('C:/Windows/Fonts/segoeui.ttf','DejaVuSans.ttf','Arial.ttf'):
        try: return ImageFont.truetype(f,size)
        except OSError: pass
    return ImageFont.load_default(size)
def surface(name,up=6):
    h=np.fromfile(name,np.float32); n=int(len(h)**.5); h=h.reshape(n,n).astype(float)
    F=np.fft.fftshift(np.fft.fft2(h)); P=np.zeros((n*up,n*up),complex); a=(n*up-n)//2; P[a:a+n,a:a+n]=F
    return np.fft.ifft2(np.fft.ifftshift(P)).real*up*up
def polar(h,cup,box,sides=0):
    N=len(h); y,x=(np.mgrid[:N,:N]+.5-N/2)*box/N; r=np.hypot(x,y)
    if sides: r=np.max([x*np.sin(2*np.pi*i/sides)-y*np.cos(2*np.pi*i/sides) for i in range(sides)],0)
    return r,np.arctan2(y,x)
def glass(names,round_=True,rings=False,sides=0,box=BOX,cup=CUP,up=6):
    """One name: the light over one swing of that shape. Several, joined by '+': the true long exposure of those moments."""
    light=high=0; names=sorted(glob.glob(names)) if '*' in names else names.split('+')
    still=sum(surface(n,up) for n in names)/len(names) if rings else 0       # rings: keep the plain rings that move, drop only the shape of still water
    for name in names:
        h=surface(name,up); N=len(h); r,t=polar(h,cup,box,sides)
        if rings: h=h-still
        elif round_:                    # leave out the plain rings: still water climbing the wall
            b=(r/box*N/2).astype(int).ravel(); c=np.bincount(b); h=h-(np.bincount(b,h.ravel())/np.maximum(c,1))[b].reshape(N,N)
        inside=r<cup*.985 if round_ else np.ones_like(h,bool)
        gy,gx=np.gradient(h,box/N); s=gx*gx+gy*gy; s/=s[inside].mean()
        swing=np.linspace(0,np.pi,24,endpoint=False) if len(names)==1 else [np.pi/4]
        light=light+sum(np.exp(-1.6*s*np.cos(p)**2) for p in swing)/len(swing)/len(names)
        high=high+abs(h)/h[inside].std()/len(names)
    light=np.clip((light-.3)/.6,0,1)**1.3
    a=np.clip(high/2.2,0,1)[...,None]
    deep,ruby,gold=(np.array(c)/255. for c in((22,60,170),(190,24,40),(255,205,90)))
    col=np.where(a<.5,deep+(ruby-deep)*a*2,ruby+(gold-ruby)*(a*2-1))
    im=(col*light[...,None]*1.15+np.array((.02,.02,.03)))
    if round_:
        im[~inside]=0; ring=(r>=cup*.985)&(r<cup*1.05); im[ring]=np.array((.42,.38,.33))
        m=int(N*(.5-cup*(1.065/np.cos(np.pi/sides) if sides else 1.07)/box)); m=max(m,0); im=im[m:N-m,m:N-m]
    return Image.fromarray((np.clip(im,0,1)*255).astype(np.uint8))
if __name__=='__main__':
    out,cols=sys.argv[1],int(sys.argv[2]); W=420; items=sys.argv[3:]
    letters=font(22); rows=-(-len(items)//cols)
    sheet=Image.new('RGB',(cols*W,rows*(W+36)),(14,14,18)); d=ImageDraw.Draw(sheet)
    for i,it in enumerate(items):
        n,_,l=it.partition(':'); flat=n.startswith('flat='); n=n.removeprefix('flat='); five=n.startswith('five='); n=n.removeprefix('five='); rings=five or n.startswith('rings='); n=n.removeprefix('rings=')
        im=glass(n,not flat,rings,5 if five else 0,.09 if five else BOX,up=5 if rings else 6).resize((W-16,W-16),Image.LANCZOS); x,y=i%cols*W,i//cols*(W+36); sheet.paste(im,(x+8,y+8)); d.text((x+W/2,y+W+8),l,font=letters,fill=(210,205,195),anchor='mm')
    sheet.save(out)
