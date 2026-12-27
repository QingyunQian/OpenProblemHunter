"""Finite diagnostics for the analytic proof. Standard library, one CPU, no GPU."""
from math import acos, asin, cos, exp, fsum, pi, sin, sqrt, tanh, ceil
from random import Random

random = Random(15484)


def norm(v):
    return sqrt(fsum(x*x for x in v))


def scale(a, u):
    return tuple(a*x for x in u)


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def dot(a, b):
    return fsum(x*y for x, y in zip(a, b))


def direction():
    v = tuple(random.gauss(0, 1) for _ in range(3))
    return scale(1/norm(v), v)


def gibbs(h):
    # Bloch vector for exp(-h.sigma) / Tr exp(-h.sigma)
    r = norm(h)
    return scale(-tanh(r)/r if r else -1., h)


def card(p, z):
    a = acos(8*z-1)
    return [(1 + 2*fsum(cos(i*a)*cos(i*(k+.5)*pi/p)
                       for i in range(1,p)))/p for k in range(p)]


def path_test():
    # A binary stack of finished intervals. Check all prefixes, axes and weights.
    K, p, epochs = 64, 18, 6
    eta = 1/(8*K)
    xs = [(1+cos((j+.5)*pi/p))/8 for j in range(p)]
    left = card(p,0)
    h = scale(2.1, direction())
    worst = 0.
    cost = 0
    nmerge = 0
    for _ in range(epochs):
        anchor = gibbs(h)
        stack = []
        for step in range(K):
            est = anchor
            for a,l,dh,inc in stack:
                est = add(est,inc)
            assert sum(item[1] for item in stack)==step
            assert all(stack[i][1] > stack[i+1][1] for i in range(len(stack)-1))
            assert sum(item[1]**2 for item in stack)<=K*K
            worst = max(worst,norm(add(est,scale(-1,gibbs(h)))))
            obs = direction()
            # A choice depending on the current estimated answer
            if dot(est, obs) < 0:
                obs = scale(-1,obs)
            a,l,dh = h,1,obs
            h = add(h,scale(eta,obs))
            while stack and stack[-1][1]==l:
                a,_,earlier,_=stack.pop()
                dh = add(earlier,dh)
                l *= 2
            assert norm(dh) <= l*(1+1e-12)
            d = eta*l
            coeff=[x-y for x,y in zip(card(p,d),left)]
            assert fsum(map(abs,coeff)) <= 16*p**3*d
            states=[gibbs(add(a,scale(z/l,dh))) for z in xs]
            inc=tuple(fsum(c*v[j] for c,v in zip(coeff,states)) for j in range(3))
            stack.append((a,l,dh,inc))
            nmerge += l>1
            cost += l*l
    assert worst < 1e-11
    assert cost <= epochs*2*K*K
    print("PASS dyadic path:", epochs*K, "prefixes,", nmerge,
          "merged outputs, worst Bloch error %.3g" % worst, "interval cost",cost)


def or_test():
    trials=0
    for b in (1,2,3,4,8,17,63,64,97,500,1024):
        M=ceil(32*sqrt(b))
        for j in range(33):
            for x in ((1/(16*b))**(1-j/32), j/32, j/(16*b*32)):
                a = asin(sqrt(x))
                value = (x+fsum(sin((2*t+1)*a)**2 for t in range(M))/M)/2
                assert value <= 4*M*M*x + 1e-13
                if x >= 1/(16*b):
                    assert value >= .125-1e-13
                trials+=1
    print("PASS binary OR:", trials,"Grover averages")


def rewind_test():
    # Direct two-component vectors in the acceptance basis
    n=0
    for p in (1e-12,.001,.02,.11,.25,.5,.95,.999,1-1e-12):
        psi=(sqrt(p),sqrt(1-p))
        orth=(-psi[1],psi[0])
        def transfer(v,u):
            return fsum((x*y)**2 for x,y in zip(v,u))
        fail=transfer(psi,orth)
        ret=transfer(orth,psi)
        assert abs(fail-2*p*(1-p))<1e-14
        assert abs(1+fail/ret-2)<1e-12
        n+=1
    print("PASS recovery:", n,"two-plane tests, including rare outcomes")


def filter_test():
    # Check both scalar filters and their DCT realization at small scales.
    trials=0
    for A in (1.,3.,7.):
        h=16
        d=512
        def obs(x):
            u=A*x
            return u/(1+(u/2)**(2*h))
        def thermal(x):
            return exp(-A*x/2)/(1+exp(-h*(A*x+1)))
        for f in (obs,thermal):
            samples=[f(cos(pi*(i+.5)/d)) for i in range(d)]
            coeff=[(2 if k else 1)*fsum(v*cos(pi*(i+.5)*k/d)
                             for i,v in enumerate(samples))/d for k in range(d)]
            for j in range(81):
                x=j/40-1
                approx=fsum(c*cos(k*acos(x)) for k,c in enumerate(coeff))
                assert abs(f(x)-approx) < 3e-6
                if f is obs and abs(A*x)<=1:
                    assert abs(f(x)-A*x) < 1e-8
                if f is thermal and x>=0:
                    assert abs(f(x)-exp(-A*x/2)) < 2e-7
                trials+=1
    print("PASS Chebyshev filters:", trials,"scalar grid tests")


def sdp_test():
    # Maximize Tr(X sigma_x) with Tr X <= 1, X_11 <= u.
    # Optimum 2 sqrt(u(1-u)) for u<1/2. Check the dual certificate
    # produced by K=4 full-horizon MMW at infeasible targets.
    from math import log
    K=4
    T=ceil(64*K*K*log(6))
    eta=1/(8*K)
    for u in (.015,.04,.06,.09):
        trial=1.75
        # Represent physical 2D matrices by scalar part and Bloch vector
        matrices=[(0.,(-1.,0.,0.)),(1.,(0.,0.,0.)),(.5,(0.,0.,.5))]
        b=[-trial,1.,u]
        a,h=0.,(0.,0.,0.)
        counts=[0,0,0]
        for _ in range(T):
            z=exp(-a+norm(h))+exp(-a-norm(h))
            v=gibbs(h)
            vals=[z/(1+z)*(w+dot(v,d))-rhs for (w,d),rhs in zip(matrices,b)]
            j=max(range(3),key=vals.__getitem__)
            assert vals[j] >= 1/K
            a+=eta*matrices[j][0]
            h=add(h,scale(eta,matrices[j][1]))
            counts[j]+=1
        p=[c/T for c in counts]
        c=-dot(p,b)
        assert p[0]>0 and c>=3/(4*K)
        y=[(p[1]+c)/p[0],p[2]/p[0]]
        assert y[0]+y[1]/2>=sqrt(1+(y[1]/2)**2)
        assert abs(y[0]+u*y[1]-trial)<1e-12
    print("PASS SDP:",4,"noncommuting dual certificates,",T,"rounds each")


if __name__ == "__main__":
    path_test()
    or_test()
    rewind_test()
    filter_test()
    sdp_test()
