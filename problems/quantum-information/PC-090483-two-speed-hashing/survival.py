"""Directed terminal check with no external dependencies."""
from fractions import Fraction
from math import exp, isqrt, sqrt, tanh

S = 10**19
N = 800000
assert __debug__ and N % 800 == 0
rows = []
offsets = []
inside = False
with open('shape_table.h') as data:
    for row in data:
        if row.startswith('constexpr int offsets'):
            inside = True
        elif row.startswith('};'):
            inside = False
        elif inside:
            offsets.extend(map(int,row.strip().rstrip(',').split(',')))
        elif row.startswith('{'):
            rows.append(tuple(map(int, row.strip().strip(',{}').split(','))))
assert len(offsets) == 501
assert [a[0] for a in rows] == list(range(7,33))

def up(n,d):
    assert d>0
    return -(-n//d)

def raw(n,d):
    assert d<=n<=2*d
    t=(n-d)*S//(n+d)
    b=t*t//S
    power=t
    total=0
    for j in range(1,48,2):
        total+=power//j
        power=power*b//S
    return 2*total

assert 18*S<8*49*3**49
err=4096
log2=raw(2,1)

def lower(n,d):
    assert n>=d
    a=0
    while n>2*d:
        d*=2
        a+=1
    assert a<=8
    return raw(n,d)+a*log2

def weak(i):
    if not i:
        return S
    a=(lower(N+3*i,N-i)//2)
    v=a/S
    u=sqrt(v*(1+v))
    for _ in range(6):
        g=tanh(u)
        u-=(u*g-v)/(g+u*(1-g*g))
    m=max(S,int(exp(u)*S)-10**9)
    assert (lower(m,S)+err)*(m*m-S*S)<=a*(m*m+S*S)
    return up(2*m*S*S,m*m+S*S)

def point(i):
    k=min((i-140)//20,24)
    t=i-20*(k+7)
    assert 0<=t<=20
    def lerp(j):
        return (rows[k][j]*(20-t)+rows[k+1][j]*t)*S//(2*10**7)
    z,F,g,h,w=i*S//800,lerp(1),lerp(2),lerp(3),lerp(4)-offsets[i-140]*S//10**6
    assert S%(2*10**7)==S%800==0
    L=up((z-F)*(isqrt(S*S-g*g)+1),S)
    assert z*h%S==0
    return F,z*h//S,w,L

nodes={i:point(i) for i in range(140,641)}

def data(i):
    j,t=divmod(i,N//800)
    l=nodes[j]
    if not t:
        return l
    u=nodes[j+1]
    def mix(a):
        b=(l[a]*(N//800-t)+u[a]*t)
        assert b%(N//800)==0 or a==3
        return up(b,N//800)
    return tuple(mix(a) for a in range(4))

def den(i):
    return (N+3*i)*(N-i)

def entropy(x,y):
    return up(x*(lower(y,x)+err)*S,y*log2)

def certify(cell,alpha):
    j=N-cell
    m=S-entropy(j,2*N)-entropy(2*N-j,2*N)
    d=2*S-entropy(4*N-3*j,4*N)-3*entropy(j,4*N)
    print('scale',S,'mesh',N,'cell',cell,'total p',Fraction(3*j,4*N))
    print('m* lower',m,'d* lower',d)
    print('m upper',P+J,'d upper',2*P+3*J)
    print('m slack',m-P-J,'d slack',d-2*P-3*J)
    assert m-P-J>=alpha and d-2*P-3*J>=2*alpha
    assert m-alpha>523*S//1000 and 2*m-S>alpha
    print('alpha',Fraction(alpha,S),'witness base',Fraction(523,1000))

P,J=S,0
assert N==800000
for i in range(635946):
    d_lo=min(den(i),den(i+1))
    d_hi=den(i)+2*N
    if 800*i<140*N:
        amin=3*i*S//d_hi
        bmax=up((i+1)*weak(i),d_lo)
    else:
        L=data(i)
        U=data(i+1)
        j_lo=min(3*i*S//N-L[0],3*(i+1)*S//N-U[0])
        b_hi=max(L[3],U[3])
        hmin=min(L[1]*N//i,U[1]*N//(i+1))
        hmax=max(up(L[1]*N,i),up(U[1]*N,i+1))
        wmin,wmax=min(L[2],U[2]),max(L[2],U[2])
        amin=j_lo*S*N//((S+hmax-wmin)*d_hi)
        bmax=up(b_hi*S*N,(S+hmin-wmax)*d_lo)
    assert amin>=0 and bmax>=0
    P=up(P*S,S+amin)
    J=up(J*S,S+amin)+bmax

    if i+1 in (140*N//800, N//2, 635945, 635946):
        print('through cell',i+1,'plane',P,'one line',J)
    if i+1==635945:
        certify(i+1,29*S//10**7)
    if i+1==635946:
        certify(i+1,65*S//10**7)
