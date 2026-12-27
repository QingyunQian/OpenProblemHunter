"""Exact independent checks, pole integrals versus the six-moment equations."""
from fractions import Fraction as F
from math import comb


class C:
    def __init__(self, x=0, y=0):
        if isinstance(x, C):
            self.a,self.b=x.a,x.b
        else:
            self.a,self.b=F(x),F(y)
    def __add__(self, z):
        z=C(z)
        return C(self.a+z.a,self.b+z.b)
    __radd__=__add__
    def __neg__(self):
        return C(-self.a,-self.b)
    def __sub__(self,z):
        return self+(-C(z))
    def __rsub__(self,z):
        return C(z)+(-self)
    def __mul__(self,z):
        z=C(z)
        return C(self.a*z.a-self.b*z.b,self.a*z.b+self.b*z.a)
    __rmul__=__mul__
    def reciprocal(self):
        r=self.a*self.a+self.b*self.b
        return C(self.a/r,-self.b/r)
    def __truediv__(self,z):
        return self*C(z).reciprocal()
    def __rtruediv__(self,z):
        return C(z)*self.reciprocal()
    def __pow__(self,n):
        if n<0:
            return self.reciprocal()**(-n)
        z=C(1)
        for _ in range(n):
            z*=self
        return z
    def __eq__(self,z):
        z=C(z)
        return (self.a,self.b)==(z.a,z.b)
    def __repr__(self):
        return "("+str(self.a)+", "+str(self.b)+"i)"


I=C(0,1)


def kinetic(k,s,wp2):
    # k positive, close below. Extract degree two in v-z at z=a-i.
    values=[]
    for j in range(6):
        K=C()
        for a in [-1,1]:
            z=a-I
            coeff=C()
            for r in range(min(j,2)+1):
                for p in range(3-r):
                    q=2-r-p
                    coeff+= (comb(j,r)*z**(j-r)
                        * (-1)**p*comb(p+2,2)/(-2*I)**(3+p)
                        * (-I*k)**q/(s+I*k*z)**(q+1))
            K+=-8*I*a*coeff/3
        values.append(K)
    return [v/(1-wp2/(I*k)*values[0]) for v in values]


def fluid(k,s,wp2):
    d=[1]
    for _ in range(3):
        e=[0]*(len(d)+2)
        for j,x in enumerate(d):
            for a,f in enumerate([2*k*k,2*k,1]):
                e[j+a]+=x*f
        d=e
    # Build the six rows for unit applied acceleration, solve by elimination.
    c=[0,1,0,2,0,F(28,3)]
    rows=[]
    for i in range(6):
        row=[C() for j in range(6)]
        row[i]=C(s)
        row[0]-=c[i]*wp2/(I*k)
        if i<5:
            row[i+1]+=I*k
        else:
            for j in range(6):
                row[j]+=d[j]*(-I*k)**(j-5)
        rows.append(row+[C(c[i])])
    for j in range(6):
        p=next(i for i in range(j,6) if rows[i][j]!=0)
        rows[j],rows[p]=rows[p],rows[j]
        rows[j]=[x/rows[j][j] for x in rows[j]]
        for i in range(6):
            if i!=j:
                rows[i]=[x-rows[i][j]*y for x,y in zip(rows[i],rows[j])]
    return [row[-1] for row in rows]


checks=0
for k in [2,3,5]:
    for wp2 in [0,1,4]:
        for s in [1,2,7,F(9,2)]:
            y=kinetic(k,s,wp2)
            assert y==fluid(k,s,wp2)
            assert s*y[0]+I*k*y[1]==0
            if (k,wp2,s)==(2,1,2):
                print("k=2 wp^2=1 s=2, momentum",y[1],"parallel heat",(y[3]-2*y[1])/2)
            checks+=1
print("PASS:",checks,"held-out kinetic vs fluid transfer tests with six moments each")


def determinant(a):
    if not a:
        return 1
    return sum((-1)**j * x * determinant([row[:j]+row[j+1:] for row in a[1:]])
               for j,x in enumerate(a[0]))


# Verify the moment-coordinate transfer under independent gradients and forces.
jump=[F(1), F(2), F(-2), F(-1)]
edge=[F(-3), F(-1), F(2), F(5)]
J=[[-c*v**j for c,v in zip(jump,edge)] for j in range(4)]
assert determinant(J)!=0
mom=[-sum(c*v**(j+1) for c,v in zip(jump,edge))/(j+1) for j in range(5)]
for force in [F(-3,7), F(0), F(5,4)]:
    for i in range(4):
        grads=[F(int(l==i)) for l in range(4)]
        dt=[force-v*g for v,g in zip(edge,grads)]
        for j in range(4):
            mt=sum(x*y for x,y in zip(J[j],dt))
            flux_x=-sum(c*v**(j+1)*g for c,v,g in zip(jump,edge,grads))
            assert mt+flux_x==j*force*mom[j-1]
print("PASS: four-edge Jacobian determinant",determinant(J),"and 48 nonlinear moment identities")
