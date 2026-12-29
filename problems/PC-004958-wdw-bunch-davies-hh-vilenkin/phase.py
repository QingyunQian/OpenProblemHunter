from cmath import exp,tan,pi
for n in (2,3,6,11):
    N=n*(n*n-1)
    def calc(t,A,B):
        y=exp(1j*n*t)*(n+1j/tan(t))
        r=exp(-1j*n*t)*(n-1j/tan(t))/y
        G=A/y**4
        O=(B-1.5*A*(r-(-1)**n)/N)/y**2
        u=N/abs(y)**2
        d=-O.real/u-1.5*G.real/u**2
        if not t.imag:
            assert abs(d+((B+1.5*A*(-1)**n/N)*r).real/N)<1e-13
        return G,O,d
    for t in (-.5,.5,-2.,2.):
        g,o,_=calc(-pi/2+1j*t,1j,2j)
        assert max(abs(x.real)/abs(x) for x in [g,o])<2e-13
    changes=[]
    for j in range(1,50):
        t=-pi*j/100
        changes.append(calc(t,0,1j)[2])
        g,o,d=calc(t,1+1j,-1.5*(1+1j)*(-1)**n/N)
        assert abs(d)<1e-13
    assert max(map(abs,changes))>1e-5
    print('n, sampled variance coefficient range for B=i',n,min(changes),max(changes))
