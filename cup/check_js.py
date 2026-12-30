# Does cup.js, which draws the cups in the browser, agree with draw.py?   python check_js.py path/to/cup.js   (needs node)
import subprocess,json,sys,os,numpy as np
from draw import field,wave
from walls import cup
P=[(3,28.5),(5,25.75),(7,30),(9,45),(13,85)]
js="const C=require(%s);const o=[0,0],R=[];for(const [n,hz] of %s){const s=C.solve(n,hz),v=[];for(let i=0;i<200;i++){const r=C.toWall(n)*(.01+.98*i/200),a=i*.37;C.at(s,r,a,o);v.push([...o])}R.push(v)}console.log(JSON.stringify(R))"%(json.dumps(os.path.abspath(sys.argv[1])),json.dumps(P))
R=json.loads(subprocess.run(['node','-e',js],capture_output=True,text=True,check=True).stdout); bad=0
for (n,hz),v in zip(P,R):
    i=np.arange(200); r=cup(n)[0]*(.01+.98*i/200); a=i*.37-np.pi/2; u,_=field(n,cup(n)[0]+.0003,wave(hz),r*np.cos(a),r*np.sin(a)); off=abs(u-np.array(v)@[1,1j]).max()/abs(u).max(); bad=max(bad,off); print(n,'walls,',hz,'Hz: largest difference %.2f%%'%(100*off))
sys.exit(bad>.005)
