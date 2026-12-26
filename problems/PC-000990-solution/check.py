# SPDX-License-Identifier: Apache-2.0
"""Exact local checks, independent of the global causal argument."""
import sympy as s
u,v,x,y=s.symbols("u v x y",real=True)
p=s.Function("p")
def geometry(g,z):
    n=len(z)
    inv=g.inv()
    def gamma(i,j,k):
        return s.simplify(sum(inv[i,a]*(g[a,j].diff(z[k])+g[a,k].diff(z[j])-g[j,k].diff(z[a]))
                              for a in range(n))/2)
    G=[[[gamma(i,j,k) for k in range(n)]for j in range(n)]for i in range(n)]
    def R(i,j,k,l):
        return s.simplify(G[i][j][l].diff(z[k])-G[i][j][k].diff(z[l])
             +sum(G[i][a][k]*G[a][j][l]-G[i][a][l]*G[a][j][k] for a in range(n)))
    Ric=s.Matrix(n,n,lambda j,l:s.simplify(sum(R(i,j,i,l) for i in range(n))))
    return G,R,Ric

a=p(u)
g=s.Matrix([[a*(x*x-y*y),-1,0,0],[-1,0,0,0],[0,0,1,0],[0,0,0,1]])
G,R,Ric=geometry(g,(u,v,x,y))
assert Ric==s.zeros(4)
assert all(G[0][i][j]==0 for i in range(4)for j in range(4))
assert R(2,0,2,0)==-a and R(3,0,3,0)==a
print("vacuum wave, parallel du, opposite tidal eigenvalues")
t,V,X,Y=s.symbols("t V X Y",real=True)
h=s.Function("h")(t)
Q=s.Matrix([s.exp(t),V+(X*X+Y*Y)/4,s.exp(t/2)*X,s.exp(t/2)*Y])
J=Q.jacobian([t,V,X,Y])
tgt=(J.T*g.subs({a:h*s.exp(-2*t)}).subs({u:Q[0],v:Q[1],x:Q[2],y:Q[3]})*J*s.exp(-t)).applyfunc(s.simplify)
assert tgt==s.Matrix([[(X*X+Y*Y)/4+h*(X*X-Y*Y),-1,0,0],[-1,0,0,0],[0,0,1,0],[0,0,0,1]])
print("verified conformal cone comparison")
for e in (1,-1):
    g1=e*s.diag(-1,s.cosh(t)**2)
    g2=4*s.eye(2)/(1+e*(x*x+y*y))**2
    for G,z in [(g1,(t,V)),(g2,(x,y))]:
        err=geometry(G,z)[2]-e*G
        assert all(s.simplify(s.expand_trig(v))==0 for v in err)
    print("both product factors Einstein with constant",e)
