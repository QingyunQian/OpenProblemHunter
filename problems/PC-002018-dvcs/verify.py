"""Deterministic design study. No experimental measurements, no simulation noise."""
from mpmath import mp as m
import sys, csv
m.dps=int(sys.argv[1]) if len(sys.argv)>1 else 65
R=m.mpf
I=m.eye
fmt=lambda x:m.nstr(x,12)
def modes(n):
    H=m.harmonic(n+1)
    a=R(4)/3*(2*H-R('1.5')-R(1)/((n+1)*(n+2)))
    b=-R(3)/2*(n*n+3*n+4)/(n*(n+1)*(n+2))
    c=-R(8)/3*(n*n+3*n+4)/((n+1)*(n+2)*(n+3))
    d=1+3*(R(1)/6-R(2)/(n*(n+1))-R(2)/((n+2)*(n+3))+2*(H-1))
    gap=m.sqrt((a-d)**2+4*b*c)
    lo=(a+d-gap)/2
    hi=(a+d+gap)/2
    assert lo>=-m.eps*100 and lo<a<hi
    return a,lo,hi,(hi-a)/gap
def vec(t,n):
    a,l,h,w=modes(n)
    u,v=m.exp(-t*l),m.exp(-t*h)
    return [w*u+(1-w)*v,u-v,m.exp(-t*a)]
def times(top):
    return [R(2)/9*m.log(1+R(j)/8*m.log(R(top)/2)/m.log(50)) for j in range(9)]
def check():
    assert m.almosteq(modes(1)[0],R(16)/9) and m.almosteq(modes(3)[0],R(157)/45)
    assert m.almosteq(modes(1)[1],0)
    for n in (1,3,5,15):
        a,l,h,w=modes(n)
        assert m.almosteq(w*l+(1-w)*h,a)
        assert m.almosteq(m.expm(-times(100)[-1]*m.matrix([[a,-(h-l)],[-w*(1-w)*(h-l),h+l-a]]))[0,1],vec(times(100)[-1],n)[1])
    z=lambda x:(1-x*x)*x**3
    assert m.almosteq(m.quad(lambda x:z(x)*3*x,[-1,1]),R(12)/35)
    assert m.almosteq(m.quad(lambda x:z(x)*R(5)/2*(7*x**3-3*x),[-1,1]),R(16)/63)
    print('precision',m.dps,'gamma_1, gamma_3, spin-2 zero, exponential & spin-4 projection PASS')
    print('modes n, gammaNS, gamma-, gamma+, w')
    for n in [1,3,5]:print(n,*map(fmt,modes(n)))
    # Interpolate the n=1 slow eigenmode via n>=5 slow modes.
    T=times(100);tmax=T[-1];lam=[modes(n)[1] for n in range(5,22,2)]
    coef=[-m.fprod(-b/(a-b) for b in lam if a!=b) for a in lam]
    bound=tmax**9*m.fprod(lam)/m.factorial(9)
    err=max(abs(1+sum(c*m.exp(-a*tmax*j/1000) for c,a in zip(coef,lam))) for j in range(1001))
    assert err<bound
    print('continuous shadow Lagrange weights',*map(fmt,coef))
    print('analytic bound / sampled max / l1 cost',*map(fmt,[bound,err,sum(map(abs,coef))]))
    M=m.matrix([[m.exp(-a*t) for a in lam] for t in T])
    exact=m.lu_solve(M,-m.ones(9,1))
    print('nine exact-node shadow residual / l1 cost',fmt(m.norm(M*exact+m.ones(9,1),m.inf)),fmt(m.norm(exact,1)))
    assert m.norm(M*exact+m.ones(9,1),m.inf)<R('1e-28')
    # Verify rank with all six low components.
    for top in [10,100]:
        X=m.matrix([vec(t,1)+vec(t,3) for t in times(top)])
        assert m.det(X[:6,:])!=0
        print('top / smallest singular value',top,fmt(min(m.svd(X,compute_uv=False))))
def design(top,J):
    ts=times(top)
    X=m.matrix([vec(t,1)+vec(t,3) for t in ts])
    K=m.zeros(9)
    for n in range(5,J+1,2):
        Z=m.matrix([vec(t,n) for t in ts])
        K+=(R(5)/n)**6*(Z*Z.T)
    return X,K
def solve(top,case,X,K,J):
    # column order q1,h1,r1,q3,h3,r3. q means flavor average.
    e=R('.01')
    tail=R('.1') if 'tail' in case else R(0)
    ix=[0,3] if case.startswith("fixed") else ([0,1,3,4] if 'flavor' not in case else list(range(6)))
    B=m.matrix([[X[i,j] for j in ix] for i in range(9)])
    D=e**2*I(9)+tail**2*K
    H=m.zeros(len(ix))
    if 'aux' in case:
        for j in ix:
            if j%3==1:H[ix.index(j),ix.index(j)]+=R('.05')**-2
            if j%3==2:H[ix.index(j),ix.index(j)]+=R('.02')**-2
        spin=m.matrix([R(12)/35 if j==0 else R(16)/63 if j==3 else R(0) for j in ix])
        H+=spin*spin.T/R('.01')**2
    delta=tail**2*27*5**6/(5*R(J)**5)
    def cov(E):return (B.T*E**-1*B+H)**-1
    L,U=cov(D),cov(D+delta*I(9))
    def project(k):
        return m.matrix([1 if i==k else (2 if i==k+2 and 'flavor' in case else 0) for i in ix])
    s=[project(0),project(3)]
    def widths(A):return [m.sqrt(m.fdot(t,A*t)) for t in s]
    lo,hi=widths(L),widths(U)
    assert max(hi[i]-lo[i] for i in range(2))<R('0.00001')
    # Attain the lower endpoint in coefficient space for the finite tail.
    for i in (0,1):
        theta=L*s[i]/lo[i]
        b=B*theta
        assert abs(m.fdot(theta,H*theta)+m.fdot(b,D**-1*b)-1)<R('1e-23')
    return [top,case,*map(fmt,[lo[0],hi[0],lo[1],hi[1],m.fdot(s[0],L*s[1])/(lo[0]*lo[1])])]
if __name__=='__main__':
    check()
    J=2001
    with open('results.csv','w',newline='') as f:
        out=csv.writer(f);out.writerow(['Q2max','case','d1_low','d1_high','d3_low','d3_high','ellipse_corr_J'])
        for top in [10,100]:
            X,K=design(top,J)
            for case in ['fixed','fixed_tail','mix','mix_tail','mix_tail_aux','flavor_tail_aux']:
                v=solve(top,case,X,K,J)
                out.writerow(v);print(*v)
    print('PASS. Widths are deterministic radii. Only tail truncation is bracketed, not floating-point rounding.')
