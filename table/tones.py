# Tone files for the table test: python tones.py [inside width of the cup in cm, default 7.0]
# Plain sine waves, 44.1 kHz mono, soft start and end. The notes come from the simulated 7 cm cup, moved to your width.
import math,struct,sys,wave,os
WIDTH=float(sys.argv[1]) if len(sys.argv)>1 else 7.0
RATE=44100
def pitch(k): return 2*math.sqrt(k*(9.81+7.2e-5*k*k))/2/math.pi       # shaking note for ripples of wave number k, deep clean water
def move(hz):                                                          # the same shape in a cup of another width
    lo,hi=1.,1e5
    for _ in range(80):
        k=(lo+hi)/2
        if pitch(k)<hz: lo=k
        else: hi=k
    return pitch(lo*7.0/WIDTH)
def save(name,seconds,wave_at):
    n=int(seconds*RATE); out=bytearray()
    for i in range(n):
        t=i/RATE; soft=min(1,t/2,(seconds-t)/2)
        out+=struct.pack('<h',round(32767*.9*soft*wave_at(t)))
    with wave.open(os.path.join(folder,name+'.wav'),'wb') as w: w.setnchannels(1); w.setsampwidth(2); w.setframerate(RATE); w.writeframes(bytes(out))
    print(name)
folder='tones-%.1fcm'%WIDTH; os.makedirs(folder,exist_ok=True)
sine=lambda hz: lambda t: math.sin(2*math.pi*hz*t)
A,B,C,D,E=(move(h) for h in (28.25,29.,33.5,35.,35.75))
low,high=C-2.5,E+2.5                                                   # slow slide, 1 Hz every 20 s
save('1-slide-%.1f-to-%.1f'%(low,high),(high-low)*20,lambda t: math.sin(2*math.pi*(low*t+t*t/40)))
save('2-lights24-%.2f'%D,90,sine(D))
save('3-lights12-%.2f'%E,90,sine(E))
save('4-lights16-%.2f'%C,90,sine(C))
save('5-lights12wide-%.2f'%A,90,sine(A))
save('6-quiet-%.2f'%B,90,sine(B))
# Two notes. The simulated cup was shaken at 1.64 and 2.07 m/s2; a speaker may favour one, so two more mixes.
for name,a,b in (('7-paris',1.6392,2.0675),('8-paris-more-low',2.3154,2.0675),('9-paris-more-high',1.6392,2.9204)):
    save('%s-%.2f+%.2f'%(name,A,D),120,lambda t,a=a/(a+b),b=b/(a+b): a*math.sin(2*math.pi*A*t)+b*math.sin(2*math.pi*D*t))
