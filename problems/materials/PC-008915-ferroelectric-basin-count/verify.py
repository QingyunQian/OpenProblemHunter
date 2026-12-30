import sympy as s
T,r,u,z,t=s.symbols('T r u z t')
R=s.Rational
# G/10^9, Table V, column order A B C D E F H I J K.
bc=[R('.000334')*(T-381),R('-2.045')+R('.00469')*T,R('.323'),
    R('24.45')-R('.0552')*T,R('4.47'),R('4.91'),0,0,0,0]
li=[R('.0004124')*(T-388),*map(R,['-.2097','.7974','1.294','-1.950','-2.5',
                                  '38.63','25.29','16.37','13.67'])]
def ang(co):
    A,B,C,D,E,F,H,I,J,K=co
    x,y=s.symbols('x y')
    p=[x,y,z]
    cross=lambda f:sum(f(i,j) for i in p for j in p if i!=j)
    G=sum(A*i+B*i**2+D*i**3+H*i**4 for i in p)+C*(x*y+x*z+y*z)+F*x*y*z
    G+=cross(lambda i,j:E*i**2*j+I*i**3*j+J*i**2*j**2/2)+K*x*y*z*(x+y+z)
    f=C-2*B+(E-3*D)*u+(F-2*E)*z+(I-4*H)*u**2
    f+=2*(J-2*I+2*H)*r+(K-3*I)*u*z+(K-2*J)*z**2
    assert s.expand(s.diff(G,x)-s.diff(G,y)+(x-y)*f.subs({u:x+y,r:x*y}))==0
    return f
def positive(P):
    p=s.Poly(P,T)
    assert p.eval(380)>0 and p.count_roots(380,410)==0
A,B,C,D,E,F,*_=bc
b=s.Rational('.06')
for p in [D,-B,A+2*B*b+3*D*b*b,2*B+6*D*b,3*D*(A+C*R('.024'))-B**2,
          3*D-E,2*E-F,C-2*B-6*R('.084'),6+E-3*D]:
    positive(p)
assert 2*E-F<6
print('BC angular certificate',ang(bc))
A,B,C,D,E,F,H,I,J,K=li
lb=C+2*B-((E+F/2)**2/(4*I)+E**2/(3*I))
print('Li derivative lower coefficient',float(lb))
assert A.subs(T,380)+lb*R('.016')>0
assert J-2*I+2*H>0 and K-3*I<0 and F-2*E>0
lower=C-2*B+(E-3*D)*R('.032')+(I-4*H)*R('.032')**2+(K-2*J)*R('.016')**2+(K-3*I)*R('.016')*R('.032')
print('Li angular expression and small-box bound',ang(li),float(lower))
assert lower>0
for name,co in [('BC',bc),('Li',li)]:
    A,B,C,D,E,F,H,I,J,K=co
    d=A+2*B*t+3*D*t*t+4*H*t**3
    disc=s.Poly(s.discriminant(d,t),T)
    print(name,'axial fold temperatures K in [380,410]')
    for (a,b),m in disc.intervals(eps=R('1e-10'),inf=380,sup=410):
        print(float((a+b)/2),'multiplicity',m)
    assert disc.count_roots(380,410)==1
    for temp in [380,381,382,385,388,389,390,393,395,397,399,400,405,410]:
        p=s.Poly(d.subs(T,temp),t)
        roots=[(a+b)/2 for (a,b),m in p.intervals(eps=R('1e-13')) if a>0]
        mins=[float(s.sqrt(x)) for x in roots if p.diff().eval(x)>0]
        print(name,temp,'K: minima',int(bool(A.subs(T,temp)>0))+len(mins),
              'nonzero |P|',mins)
