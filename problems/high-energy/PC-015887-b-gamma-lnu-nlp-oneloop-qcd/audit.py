import verify_all as v, inspect
import sympy as s
t,L=s.symbols("t L")
g=(t**4+2*t**3-4*t**2-2*t+2)/(t**2*(t-1)*(2*t-1))
p=(t**2+4*t-2)/(t**2*(2*t-1))
n=(t**2+4*t-3)/(t*(2*t-1))
q=s.cancel(g-p-n)
print("conditional bare difference",q)
assert s.limit(t*q,t,0)==1
assert s.limit((1-t*L)*q-1/t,t,0)==3-L
source=inspect.getsource(v.run_suite_8)
assert source.count('(-Lp - 3.0)')==1
for k in [6,12]:
    print("photon-energy quadrature order",k)
    body=source.replace('(-Lp - 3.0)','(3.0 - Lp)').replace('leggauss(6)','leggauss('+str(k)+')')
    exec(body,v.__dict__)
    v.run_suite_8()
