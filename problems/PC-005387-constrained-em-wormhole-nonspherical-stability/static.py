import sympy as s
r,Q,M=s.symbols("r Q M",positive=True)
e,k,j=s.symbols('e k j')
for n in range(2,9):
    f=1-2*M/r**(n-1)+Q**2/r**(2*n-2)
    d=1-Q**2/r**(2*n-2)
    assert s.simplify((n-1)*f+r*f.diff(r)-(n-1)*d)==0
    # Unit harmonic value at a point. j denotes the fractional radial slope.
    U=(1+e)/s.sqrt(f)
    Up=U*(-f.diff(r)/(2*f))+e*j/s.sqrt(f)
    R=n*(n-1)/r**2*(1-U**(-2))+2*n/r*Up/U**3+2*k*e/(r**2*U*s.sqrt(f))
    assert s.simplify(R.subs(e,0)-n*(n-1)*Q**2/r**(2*n))==0
    assert s.simplify(R.diff(e).subs(e,0)-2*(n*r*f*j+k+n*(n-1)*d)/r**2)==0
    for l in [2,3,7]:
        # M=Q=0, r0=1. Magnitude in units of 2 beta/(16 pi G).
        g=s.Rational(l*(l+n-1),n)+n-1
        a=n*(n-1)/(2*g-n+1)
        assert a>0
        print(n,l,-a)
