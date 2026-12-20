"""Verify a stationary point in a ball for t(gamma,2 beta), in exact rational arithmetic."""
from fractions import Fraction as Q
from math import gcd
from tensor import angle,leaf,branch,root,prop,link,ze,times,mult,scale,dot,mv,cross
def tree(t):
    g=[angle(u.numerator,u.denominator)for u in t[:3]]
    b=[angle(u.numerator,u.denominator)for u in t[3:]]
    c,s,d=g[0]
    lv=[scale(prop(x,b),c*c if x[0][1]<0 else d*d)for x in leaf]
    def passup(left,right,vec):
        out=[]
        for site in left:
            a=dot([link(site,y,g)for y in right],vec)
            out.append(mult(prop(site,b),a,a))
        return out
    br=passup(branch,leaf,lv)
    rt=passup(root,branch,br)
    rt=[times(z,ze(p[2],b[2]))for p,z in zip(root,rt)]
    val,im=dot(rt,[dot([link(p,z,g)for z in root],rt)for p in root])
    assert im==0
    e,f,k=[x[2]for x in g]
    v,w,x=[t[2]for t in b]
    den=(2*(2*v)*e**3*f)**8*(2*(2*v)*(2*w)*e*f*k)**4*(2*(2*v)*(2*w)*x)**2*e*f*k
    return Q(den-val,2*den)
def pert(t,i,x):
    return tuple((v+x)/(1-v*x) if i==j else v for j,v in enumerate(t))
def fround(x,den=10**20):
    return Q(round(x*den),den)
def derivatives(v):
    # Displacement 2 atan(h/2) per coordinate
    h=Q(1,10**10)
    f=tree(v)
    D=[]; A=[[0]*6 for i in range(6)]
    for i in range(6):
        a,b=pert(v,i,h/2),pert(v,i,-h/2)
        fa,fb=tree(a),tree(b)
        D.append(fround((fa-fb)/(2*h)))
        A[i][i]=fround((fa+fb-2*f)/h**2)
        for j in range(i):
            aa,ab=pert(a,j,h/2),pert(a,j,-h/2)
            ba,bb=pert(b,j,h/2),pert(b,j,-h/2)
            A[j][i]=A[i][j]=fround((tree(aa)+tree(bb)-tree(ab)-tree(ba))/(4*h*h))
    return D,A
def solve(M):
    for i in range(6):
        z=M[i][i]
        assert z>0
        for j in range(7):M[i][j]/=z
        for k in range(6):
            if i==k:continue
            p=M[k][i]
            for j in range(7):M[k][j]-=p*M[i][j]
    return [row[-1]for row in M]
def newton():
    from math import tan
    v=[Q(tan(x/2)).limit_denominator(10**8) for x in [.4218611331,.7984024732,.9369806192,1.2179004148,.9191354374,.4713403534]]
    D,A=derivatives(v)
    dx=solve([[-a for a in row]+[d]for d,row in zip(D,A)])
    for limit in [100000,300000,1000000,2000000]:
        p=[((x+z/2)/(1-x*z/2)).limit_denominator(limit)for x,z in zip(v,dx)]
        err=[d+sum(a*2*(u-w)/(1+u*w)for a,u,w in zip(row,p,v))for d,row in zip(D,A)]
        print(limit,[(x.numerator,x.denominator)for x in p],max(map(float,map(abs,err))),flush=True)
def certify(data):
    assert __debug__
    t=[Q(a,b)for a,b in data]
    v=tree(t)
    D,A=derivatives(t)
    print("tree",float(v),"gradient approx",list(map(float,D)),flush=True)
    assert v>Q(792398428763,10**12)
    assert v<Q(7923984287636,10**13)
    m=Q(1,5)
    solve([[-a-(m if i==j else 0)for j,a in enumerate(row)]+[d]for i,(d,row) in enumerate(zip(D,A))])
    dn=sum(abs(x)+Q(1,10**14)for x in D)
    assert dn<Q(2,10**11)
    rad=Q(5,10**8)
    assert m-6*Q(1,10**5)-69**3*rad>Q(18,100)
    assert 2*69*rad<Q(1,10**5)
    assert dn<rad*Q(18,100)/2
    print("Passed. Gradient upper bound",dn,"Hessian margin",m,"ball radius",rad)
if __name__=='__main__':
    from girth5 import DATA
    certify(DATA)
