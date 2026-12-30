# The windows I drew before searching. Each: brightness 0..1 (glass 1, lead 0) at x,y in wall distances; wall 0 towards +y, corners at pi/n.
import numpy as np
def lead(d,w=.035): return np.clip(abs(d)/w-.5,0,1)            # a dark line where d=0
def turn(x,y,n,off=0): r=np.hypot(x,y); t=np.arctan2(x,y)-off; s=2*np.pi/n; t=(t+s/2)%s-s/2; return r*np.sin(t),r*np.cos(t)   # folded on one of n directions
def disc(x,y,n,at,size,off=0): u,v=turn(x,y,n,off); return np.hypot(u,v-at)-size
def roundels(x,y,n): c=np.pi/n; return np.maximum(disc(x,y,n,.62,.17,c)<0,np.hypot(x,y)<.2)*1.      # n round lights and a hub, stone between
def wheel(x,y,n,k):                                                  # hub, k long lights with round heads
    u,v=turn(x,y,k); h=.92*np.tan(np.pi/k)*.72; body=(abs(u)<np.minimum(h,v*np.tan(np.pi/k)*.72))&(v>.32)&(v<.92-h); return np.maximum.reduce([body,np.hypot(u,v-.92+h)<h,np.hypot(x,y)<.2])*1.
def amiens(x,y,n): u,v=turn(x,y,5,np.pi/5); a=(np.hypot(u/.13,(v-.3)/.17)<1); p,q=turn(x,y,15); return np.maximum(a,np.hypot(p/.09,(q-.76)/.17)<1)*1.
def daisy(x,y,n):                                                    # the compass flower: arcs of n circles
    c=np.pi/n; d=1.
    for i in range(n): a=2*np.pi*i/n+c; d=np.minimum(d,lead(np.hypot(x-.85*np.sin(a),y-.85*np.cos(a))-.85,.05))
    return d
def star(x,y,n):                                                     # star polygon n/2 drawn in lead, corner to corner
    d=1.; R=.98/np.cos(np.pi/n); k=n//2 if n%2 else n//2-1; h=R*np.cos(np.pi*k/n)
    for i in range(n): a=2*np.pi*(i+k/2)/n+np.pi/n; d=np.minimum(d,lead(x*np.sin(a)+y*np.cos(a)-h,.05))
    return d
def chapter(x,y,n): return np.maximum.reduce([np.hypot(x,y)<.16,disc(x,y,n,.4,.11)<0,disc(x,y,n,.74,.14,np.pi/n)<0,disc(x,y,n,.8,.08)<0])*1.   # rings of round lights, set in the gaps of the ring inside
W={'seven roundels':(7,lambda x,y:roundels(x,y,7)),'nine roundels':(9,lambda x,y:roundels(x,y,9)),'wheel of twelve':(12,lambda x,y:wheel(x,y,12,12)),'wheel of twelve, six walls':(6,lambda x,y:wheel(x,y,6,12)),'Amiens, 5 and 15':(5,lambda x,y:amiens(x,y,5)),
 'compass daisy':(6,lambda x,y:daisy(x,y,6)),'five-pointed star':(5,lambda x,y:star(x,y,5)),'seven-pointed star':(7,lambda x,y:star(x,y,7)),'eight, set in the gaps':(8,lambda x,y:chapter(x,y,8)),'seven, set in the gaps':(7,lambda x,y:chapter(x,y,7))}
def sample(n,f):
    """target on the half wedge of back.py, softened over a few neighbours as the eye would"""
    from back import spots
    r,t,_=spots(n); o=0; G=[(a,b) for a in (-.03,0,.03) for b in (-.03,0,.03)]
    for a,b in G: o=o+f(r*np.sin(t)+a,r*np.cos(t)+b)/9
    return o.ravel()
