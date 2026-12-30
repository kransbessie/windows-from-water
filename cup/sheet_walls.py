# Paint cups as glass: sheet_walls.py out.png columns folder/name[:label] ...   (name = n<walls>-<note>)
import sys,re,numpy as np
from concurrent.futures import ProcessPoolExecutor
from PIL import Image,ImageDraw
from glass import glass,font
from walls import cup
W=420
def paint(it):
    name,_,l=it.partition(':'); n=int(re.match(r'.*n(\d+)-',name)[1]); r,b=cup(n)
    im=glass(name+'+*.raw',True,True,n,b,r,up=3)
    if n!=4: im=im.rotate(180)
    s=im.size[0]; k=max(1,int(s*.0)); return im.resize((W-16,W-16),Image.LANCZOS),l
if __name__=='__main__':
    out,cols=sys.argv[1],int(sys.argv[2]); its=sys.argv[3:]
    with ProcessPoolExecutor(6) as e: P=list(e.map(paint,its))
    f=font(22); o=Image.new('RGB',(cols*W,-(-len(P)//cols)*(W+36)),(14,14,18)); d=ImageDraw.Draw(o)
    for i,(im,l) in enumerate(P): x,y=i%cols*W,i//cols*(W+36); o.paste(im,(x+8,y+8)); d.text((x+W/2,y+W+8),l,font=f,fill=(210,205,195),anchor='mm')
    o.save(out)
