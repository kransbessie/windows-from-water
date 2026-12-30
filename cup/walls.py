# Cups with 3 to 13 straight walls, all with the water surface of the five-sided one: cup(n) = middle to wall, box size.
import math
AREA=5*.035**2*math.tan(math.pi/5)
def cup(n):
    r=math.sqrt(AREA/(n*math.tan(math.pi/n))); return r,max(.09,2*r/math.cos(math.pi/n)+.006)
def job(n,hz,name,grid=128,seconds=3,extra=''):
    r,b=cup(n); return f"{name} sides={n} tones={hz:g}:0.8 meniscus=0.0004 cup={r:.5f} box={b:.5f} n={grid} dt={1/hz/56:.8f} noise=1e-6 seconds={seconds} every=20 shots=28 stop=9 {extra}".strip()
NOTES=sorted({round(14*(55/14)**(i/27)*4)/4 for i in range(28)})
if __name__=='__main__':
    open('out/n/jobs','w',newline='\n').write('\n'.join(job(n,h,f'n{n}-{h:g}') for h in NOTES for n in range(3,14))+'\n')
    for n in range(3,14): print(n,'walls: middle to wall %.1f mm, box %.0f mm'%(cup(n)[0]*1000,cup(n)[1]*1000))
    print(len(NOTES),'notes')
