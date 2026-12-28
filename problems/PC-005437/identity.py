import sympy as sp
q,m,p=sp.symbols('q m p')
r=1-q
s=r+m*q
k=m*(m-1)/2
u=1/r;v=-q/(r*s)
a=(u+v)**2+v**2-(p-1)/(r*s)
b=u*v+2*v**2;c=2*v**2
L=a+2*(m-2)*b+(m-2)*(m-3)*c/2
A=a+(m-4)*b-(m-3)*c
R=a-2*b+c
G3=(1/L-1/R)/k-4*(1/A-1/R)/(m*(m-2))
fmm=q**2/(p*r*s)-q**2/(2*s**2)
fqm=k*q*q/(r*s**2)
fqq=k*((p-2)/(r*s)-q/(r**2*s)+q*(m-1)/(r*s**2))
assert sp.factor(G3-fqm**2/(fqq*(fqq*fmm-fqm**2)))==0
print("symbolic cancellation verified on the nonsingular branch")
