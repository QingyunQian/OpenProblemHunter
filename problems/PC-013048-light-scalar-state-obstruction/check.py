from mpmath import mp as m
m.dps=50
for n in ["0.37","0.8","0.5"]:
    v=m.mpf(n); b=m.mpf("1.5")-v; a=b-2*v
    u=m.mpf("1e-16")
    c=(m.gamma(v)*2**(v-1))**2
    I=m.quad(lambda z:m.exp(b*z)*m.besselk(v,m.exp(z))**2,[m.log(u),-10,-3,0,1,3,5])
    fp=I+(c*u**a/a if a else c*m.log(u))
    def J(p):
        return 2**(p-3)*m.gamma(p/2)**2*m.gamma(p/2+v)*m.gamma(p/2-v)/m.gamma(p)
    h=m.mpf("1e-14")
    ref=J(b) if a else (J(b+h)+J(b-h))/2
    print("nu",v,"finite part",m.nstr(fp,11),"error",m.nstr(abs(fp-ref),4))
    assert abs(fp-ref)<m.mpf('1e-9')
