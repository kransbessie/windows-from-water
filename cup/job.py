# job.py name times-threshold half-note seed hz [extra keys]: one line for batch.sh, a small cup of water
import sys,math
exec(open(__file__.replace('job.py','plan.py')).read().split("size={}")[0])
n,x,b,seed,f=sys.argv[1],*map(float,sys.argv[2:6]); k=wn(f/2,7.2e-5,.01524)
print((f"{n} tones={f:g}:{8e-6*k*math.pi*f*x:.4f}"+(f",{f/2:g}:{b:g}" if b else "")+f" meniscus=0.0004 cup=0.035 box=0.076 n=128 dt={1/f/28:.8f} noise=2e-4 seconds=12 every=20 shots=28 stop=0.05 seed={seed:.0f} "+' '.join(sys.argv[6:])).strip())
