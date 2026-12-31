"""PC-3993. Memory, causal controller, loss, sampling and clock reconstruction."""
from math import pi,sin,cos,tan,exp,log,sqrt,asin
from cmath import phase,exp as cis
from random import Random
from itertools import product
from collections import Counter
rng = Random(39931231)
N = 160000
frequencies = (.0001,.008,.040)  # cycles / ps
jitter = 2
eps = .002
rate = 40000
p,q,a = .30,.25,.75
T = .100
attempts = int(rate*T/4)
def survival(n):
    return 10**(-(.2*(2+.2+.4*n)+.35*(n+1))/10)
def event(n):
    return p*q*(1-q)**(n-1)*a**4*survival(n)/4
def control():
    first=Counter()
    for mask in product((0,1),repeat=4):
        # An unloaded switch remains in the dump state after the last failure.
        release=next((i+1 for i,v in enumerate(mask) if v),None)
        first[release]+=q**sum(mask)*(1-q)**(4-sum(mask))
        if release is None:continue
        n=release
        launch=4+2*n
        flag=launch+.5
        swap=5+2*n
        assert swap-2<launch<flag<swap and launch+1==swap
        assert launch+5<swap+6<25
    assert abs(first[None]-(1-q)**4)<1e-14
    for n in range(1,5):
        assert abs(first[n]-q*(1-q)**(n-1))<1e-14
        for f in frequencies[1:]:
            # Explicitly propagate both alternatives. Distinct launch times cancel.
            tau=(0,5e6+2e6*n+203.7*n,1e6+9.1,5e6+8.3)
            v={}
            for x,y in product((0,1),repeat=2):
                bits=(x,1-x,y,1-y)
                if bits[1]==bits[2]:continue
                z=1
                for b,t,launch in zip(bits,tau,(0,0,4e6+2e6*n,4e6+2e6*n)):
                    z*=cis(2j*pi*f*(b-.5)*(launch+t))
                v[x,1-y]=(1-2*x)*sqrt(survival(n))*z/(2*sqrt(2))
            assert abs(sum(abs(z)**2 for z in v.values())-survival(n)/4)<1e-10
            D=tau[1]+tau[3]-tau[0]-tau[2]
            assert abs(-v[0,1]/v[1,0]-cis(2j*pi*f*D))<2e-8
    print("16 controller histories, two-colour amplitudes, causal release and path signs pass")
def pairs(r):
    # E min(X,Y) by survival sums, X,Y independent Bin(attempts,r)
    tail=1.
    term=(1-r)**attempts
    expectation=0.
    for k in range(attempts):
        tail-=term
        expectation+=tail*tail
        term*=r*(attempts-k)/((1-r)*(k+1))
    return expectation
def rates():
    for n in range(1,5):
        r=event(n)
        print('turn',n,'survival %.8f fourfold %.9f paired/s/frequency %.5f'%(survival(n),r,pairs(r)/T))
    prob=sum(event(n) for n in range(1,5))
    rr=sum(pairs(event(n)) for n in range(1,5))/T
    print('nominal fourfold/s %.6f best fixed slot/s %.6f gain %.6f'%(rate*prob,rate*event(1),prob/event(1)))
    print('paired/s/frequency %.6f nominal seconds %.3f'%(rr,N/rr))
    bad=(5+4+4*6)*1e-8
    assert bad/(event(4)-bad)<.001
    print('branchwise spoilage bound %.7f'%(bad/(event(4)-bad)))
    # 100 ms pair, worst branch. All drift bounds apply to the effective transfer.
    assert 50*.00016/T<=.1
    assert 40000*p*q*a**4/4 < rate*prob
    for f in (.0001,.008,.040):
        d=.10+2*.02+.10*.10
        assert d<=.151
        print('GHz',1000*f,'pilot per-reading rad %.10f residual pair ps %.3f'%(2*pi*f*.02,d))
    assert cos(2*pi*.001*5)**2>.999
def C(f):
    u=f/.002
    return (1-u)*cos(pi*u)+sin(pi*u)/pi if u<=1 else 0.
def bound():
    radius=sqrt(4*log(12/.01)/N)
    print('99%% sampling radius %.8f'%radius)
    e=[]
    for f,w in zip(frequencies,(11.,.70,.70)):
        damp=exp(-(2*pi*f*jitter)**2)
        base=C(f)**2 if f<.001 else .94/2
        mu=(1-eps)*(base*damp)**2*cos(2*pi*f*w)
        b=asin((eps+radius)/mu)/(2*pi*f)
        e.append(w+b)
        print('GHz %g paired magnitude floor %.8f sampling+outlier ps %.6f absolute twice-offset error ps %.6f'%(1000*f,mu,b,e[-1]))
    assert 3000+e[0]<5000 and e[0]+e[1]<62.5 and e[1]+e[2]<12.5
    print('offset error <= %.7f ps'%(e[-1]/2))
    assert e[-1]/2<1
def packet():
    while True:
        s=tan(pi*(rng.random()-.5))
        v=1 if abs(abs(s)-.5)<1e-12 else cos(pi*s)/(pi*(.25-s*s))
        if rng.random()*12<=pi*(1+s*s)*v*v:
            return s/.002
theta=1218.2
def tag(sign,f,n,common):
    # No access to the common delay or true offset in reconstruction.
    if rng.random()<.0009: return 55.3
    s=sign*3.
    xi=sign*.08
    while True:
        diff=packet()-packet()
        if 2*rng.random()<1-.94*cos(2*pi*f*(diff+s-xi)):break
    return (9+2*n)*1e6+common+sign*(theta+.21)+s+diff+rng.gauss(0,sqrt(2)*jitter)
def simulate():
    hist=Counter()
    obs={}
    for f in frequencies[1:]:
        vec=coarse=0j
        count=blocks=0
        while count<N:
            blocks+=1
            # Multinomial accepted slots. Each record has one definite turn.
            sides=[]
            for direction in (1,-1):
                groups=Counter()
                for slot in range(attempts):
                    u=rng.random()
                    if u>=total: continue
                    for n,r in enumerate(prob,1):
                        u-=r
                        if u<0:
                            groups[n]+=1
                            break
                sides.append(groups)
            for n in range(1,5):
                common=845.3+201.6*n+50*sin(.00016*blocks)
                for _ in range(min(sides[0][n],sides[1][n],N-count)):
                    diff=tag(1,f,n,common)-tag(-1,f,n,common)
                    vec+=cis(2j*pi*f*diff)
                    if f==.008: coarse+=cis(2j*pi*.0001*diff)
                    count+=1
                    hist[f,n]+=1
        obs[f]=vec/N
        if f==.008:obs[.0001]=coarse/N
        print('GHz',1000*f,'blocks',blocks,'paired counts',[hist[f,n] for n in range(1,5)])
    estimate=0.
    for f in frequencies:
        principal=phase(obs[f])/(2*pi*f)
        estimate=principal+round((estimate-principal)*f)/f
        print('GHz %g magnitude %.7f lifted pair ps %.7f'%(1000*f,abs(obs[f]),estimate))
    print('synthetic offset %.7f true %.7f error %.7f ps'%(estimate/2,theta,estimate/2-theta))
    assert abs(estimate/2-theta)<1
    print("PASS")
prob=list(map(event,range(1,5)))
total=sum(prob)
if __name__=='__main__':
    control()
    rates()
    bound()
    simulate()
