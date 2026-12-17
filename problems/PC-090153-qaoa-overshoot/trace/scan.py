"""Replay of exploratory depth-one scale scan. Non-rigorous. Angles by bisection."""
import math
for q in (32,64,128,256,512,1024,2048,4096,8192,10000,100000,1000000,100000000):
    l,r=1,math.log(q)+4
    for _ in range(68):
        t=(l+r)/2
        a=math.exp(-t/2)
        if (q-1)*math.atan(a/math.sqrt(q*t-1))>math.atan(a*math.sqrt(q*t-1)):l=t
        else:r=t
    theta=math.asin(1/math.sqrt(q*t))
    n=round(math.pi/theta)
    val=((complex(math.cos(theta),a*math.sin(theta)))**q).imag
    lam=t*n/(4*q)
    # A heuristic using independent fair site parities only in the M=0 sector.
    trial=math.exp(-lam)*math.cos(theta/2)**n*math.sin(n*theta/2)
    print(q,t,theta,n,lam,val,trial,trial-lam)
    if q==10**8:
        n=120000
        print('Rounded size',n,'phase',theta*n/2,'gamma',math.sqrt(t)/2,
              'beta',theta/2,'finite estimate from moment bound',
              1-(theta*n/2-math.pi/2)**2-theta**2*n/2-t*n/(2*q))
