# One rim, up to three notes at once. Starts from rimfind.py and adds a note at a time, refitting rim and loudness.
from rimfind import *
def shineq(L,c,g,w):
    """L: per note (X,Y); c: rims x waves; g: rims x notes, shares of light bending"""
    a=0; I=0
    for q,(X,Y) in enumerate(L):
        x,y=c@X,c@Y; s=(abs(x)**2+abs(y)**2)/2; b=abs(x*x+y*y)/2; m=(s*w).sum(-1,keepdims=True)+1e-30; a=a+g[:,q:q+1]*s/m; I=I+np.log(np.i0(.8*g[:,q:q+1]*b/m))
    return np.clip((np.exp(-.8*a+I)-.3)/.6,0,1)**1.3
def share(e): g=np.exp(np.concatenate([np.zeros((len(e),1)),np.clip(e,-4,4)],1)); return g/g.sum(1,keepdims=True)
def fitq(L,T,w,c,e,it=60):
    K=len(c); p=np.concatenate([c/np.sqrt((c**2).sum()),e])
    def f(p):
        P=np.vstack([p,p+1e-4*np.eye(len(p))]); v=corr(shineq(L,P[:,:K],share(P[:,K:]),w),T,w); return -v[0],-(v[1:]-v[0])/1e-4
    q=minimize(f,p,jac=True,method='BFGS',options=dict(maxiter=it)); return -q.fun,q.x[:K],q.x[K:]
def holdq(n,T,notes,c,e,rng,full=False):
    w=spots(n)[2]; s=[]
    for v in VAR:
        L=[slopes(n,h,*v,top=len(c))[:2] for h in notes]; P=np.vstack([c]+[c+rng.normal(size=len(c))*.05*abs(c).max() for _ in range(5)]); E=np.vstack([e]+[e+rng.normal(size=len(e))*.3 for _ in range(5)]); s.append(corr(shineq(L,P,share(E),w),T,w).min())
    return float(min(s))
def go(a):
    name,n,starts=a
    if name in W: T=target(n,W[name][1],1/np.cos(np.pi/n) if 'star' in name else 1.)
    else:
        from chance import blobs
        T=target(n,blobs(n,*eval(name[6:])))
    w=spots(n)[2]; rng=np.random.default_rng(3); G=np.arange(16,90,2.); best=[]
    J=max(len(s[3]) for s in starts); S={}
    def sl(h):
        if h not in S: S[h]=slopes(n,h,top=J)[:2]
        return S[h]
    for st in starts:
        notes=[st[2]]; c=np.array(st[3]+[0.]*(J-len(st[3]))); e=np.zeros(0)
        for _ in range(2):
            Q=[(corr(shineq([sl(h) for h in notes+[b]],c[None],share(np.append(e,u)[None]),w),T,w)[0],b,u) for b in G for u in (-2,-1,0,1)]; Q.sort(reverse=True); C=[]
            for v,b,u in Q[:5]:
                r,cc,ee=fitq([sl(h) for h in notes+[b]],T,w,c,np.append(e,u)); C.append((r,b,cc,ee))
            r,b,c,e=max(C,key=lambda q:q[0]); notes=notes+[b]; best.append((holdq(n,T,notes,c,e,rng),float(r),[float(h) for h in notes],c.tolist(),share(e[None])[0].tolist()))
    two=max([b for b in best if len(b[2])==2],key=lambda b:b[0]); three=max([b for b in best if len(b[2])==3],key=lambda b:b[0]); return name,n,two,three
if __name__=='__main__':
    if sys.argv[1]=='mine': J=[(r[0],r[1],[r[2],r[3]]) for r in json.load(open('out/back/rim-mine.json'))]
    else: K=[(n,s,z) for n in (5,6,7,9,12) for z in (.5,.75) for s in range(4)]; J=[('random'+str((k[1],k[2])),r[1],[r[2],r[3]]) for k,r in zip(K,json.load(open('out/back/rim-chance.json')))]
    with ProcessPoolExecutor(12) as e: R=list(e.map(go,J))
    json.dump(R,open(f'out/back/rimchord-{sys.argv[1]}.json','w'))
    if sys.argv[1]=='mine':
        for r in R: print(f'{r[0]:28s} two {r[2][1]:.2f} (worst {r[2][0]:.2f}) {r[2][2]} | three {r[3][1]:.2f} (worst {r[3][0]:.2f})',r[3][2],'shares',np.round(r[3][4],2).tolist(),'rim',(np.array(r[3][3])/max(map(abs,r[3][3]))).round(2).tolist())
    else: print('random: two notes %.2f, three %.2f (worst %.2f)'%tuple(np.median([[r[2][1],r[3][1],r[3][0]] for r in R],0)))
