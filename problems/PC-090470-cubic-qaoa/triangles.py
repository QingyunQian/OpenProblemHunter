"""An isolated triangle at root, at a root endpoint, or at the following branch."""
from tensor import *
from girth5 import chosen,edge_solver

def isolated(g,b):
    c,s,d=g[0]
    e,f,k=[a[2]for a in g]
    v,w,x=[a[2]for a in b]
    lv=[scale(prop(p,b),c*c if p[0][1]<0 else d*d)for p in leaf]
    ca=[dot([link(p,z,g)for z in leaf],lv)for p in branch]
    br=[prop(p,b)for p in branch]
    one=cross(br,ca)
    two=cross(one,ca)
    mat=[[link(p,z,g)for z in branch]for p in root]
    pair=[[link(p[:2],z[:2],g)for p in branch]for z in branch]
    rt=[times(prop(z,b),ze(z[-1],b[-1]))for z in root]
    msg=mv(mat,two)
    rr=[[link(p,z,g)for z in root]for p in root]
    leafden=2*(2*v)*e**3*f
    rest=(e*f*k)**5*(2*(2*v)*(2*w)*x)**2
    brden=2*(2*v)*(2*w)
    # One common neighbor. It is summed once and has one ordinary descendant.
    l=cross(msg,rt)
    tmp=[cross(row,one)for row in mat]
    weighted=[[times(value,dot(p,q)) for q,value in zip(mat,row)]for p,row in zip(tmp,rr)]
    def frac(y,den):
        assert y[1]==0
        return Fraction(den-y[0],2*den)
    A=frac(dot(l,mv(weighted,l)),leafden**5*brden**3*rest)
    # Opposite branches of a triangle attached at one endpoint interact twice.
    attached=[dot(p,mv(pair,p))for p in tmp]
    B=frac(dot(cross(rt,attached),mv(rr,cross(rt,cross(msg,msg)))),leafden**6*brden**4*rest*e*f)
    # One triangle on two siblings in layer two, which uses their direct link.
    f0,D=edge_solver(g,b)([(i,)for i in range(8)],[(1,0,1)])
    C=Fraction(f0((0,)),D)
    return Fraction(f0(()),D),A,B,C
if __name__=='__main__':
    assert __debug__
    t,a,b,c=isolated(*chosen())
    assert t-a < Fraction(139,1000) and b>t+Fraction(1,1000) and c>t+Fraction(1,1000)
    assert t>Fraction(792398428763,10**12)
    print("tree and three isolated-triangle cases:",*(float(y)for y in (t,a,b,c)))
    print("losses",*(float(t-y)for y in (a,b,c)))
    print("debit",float(3*max(0,t-a)+3*max(0,t-b)+6*max(0,t-c)))
