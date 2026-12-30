from rimfind import *
if __name__=='__main__':
    R={r[0]:r for r in json.load(open('out/back/rimchord-mine.json'))}; os.makedirs('out/rimwin',exist_ok=True); J=[]
    for i,(name,r) in enumerate(R.items()):
        if name in ('wheel of twelve, six walls',): continue
        n=r[1]; _,_,H,c,g=r[3]; c=np.array(c); w=spots(n)[2]; a=[]
        for h,q in zip(H,g): X,Y,_=slopes(n,h,top=len(c)); a.append((q/((abs(c@X)**2+abs(c@Y)**2)*w).sum())**.5/h**-1.14)
        a=np.array(a)/max(a)*.8; c=c/abs(c).max()*.0001; rim=','.join(f'{n*m}:{v:.7f}' for m,v in enumerate(c) if m); print(name,[f'{h:g}:{x:.3f}' for h,x in zip(H,a)])
        J.append(f"w{i} sides=0 rim={rim} tones={','.join(f'{h:g}:{x:.4f}' for h,x in zip(H,a))} meniscus={c[0]:.7f} cup={R0} box=0.09 n=256 threads=4 dt={1/max(H)/40:.8f} noise=1e-7 seconds=2.5 every=20 shots=420 stop=9")
    open('out/rimwin/jobs','w',newline='\n').write('\n'.join(J)+'\n')
