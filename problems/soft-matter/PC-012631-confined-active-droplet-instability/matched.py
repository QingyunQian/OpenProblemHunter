from verify_all import HelicalActiveDroplet3D
from scipy.optimize import brentq
for m,a,r in [(1,3.5,1.9),(2,2.5,4.5)]:
 for n in (6,7,8):
    for model in ('rigid','N','P'):
        h=HelicalActiveDroplet3D(m,r,5.5,n,n,n,'odd',model)
        def rate(q):return h.spectrum(q,2.,'free')[0].real
        u=brentq(rate,a-.4,a+.05,xtol=1e-7)
        print(m,n,model,rate(a),u,flush=True)
