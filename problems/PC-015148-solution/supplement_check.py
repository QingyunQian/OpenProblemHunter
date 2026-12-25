# SPDX-License-Identifier: Apache-2.0
"""Finite Fock-space checks for PC-15148, with the Dirac sea included."""
from itertools import combinations
from functools import lru_cache
from math import sqrt, exp, pi, factorial, sin
import numpy as np
from scipy.sparse import coo_matrix


def displacement(i, j, z):
    # Matrix element <i|exp(z b^dagger - z* b)|j>.
    return (exp(-abs(z)**2/2) * sqrt(factorial(i)*factorial(j)) *
            sum(z**(i-k)*(-z.conjugate())**(j-k) /
                (factorial(i-k)*factorial(j-k)*factorial(k))
                for k in range(min(i,j)+1)))


def hop(state, a, b):
    if not state >> b & 1:
        return None
    x = state ^ (1 << b)
    if x >> a & 1:
        return None
    parity = (x & ((1 << a)-1)).bit_count() + (x & ((1 << b)-1)).bit_count()
    return x | (1 << a), (-1 if parity % 2 else 1)


def lift(A, basis):
    ind = {x:j for j,x in enumerate(basis)}
    M = np.zeros((len(ind),len(ind)),complex)
    for a,b in zip(*np.nonzero(A)):
        for x,j in ind.items():
            out = hop(x,int(a),int(b))
            if out:
                y,d = out
                M[ind[y],j] += d*A[a,b]
    return M


def kernel(R, a, b):
    w,g,z,U = a
    h,k,x,V = b
    value = 0.j
    for i in range(R):
        u = sqrt(i+1)
        f = displacement(i,0,z)*displacement(i,0,x).conjugate()
        for j in range(R):
            v = sqrt(j+1)
            l = displacement(j,0,x)*displacement(j,0,z).conjugate()
            value += 2*(w*h-u*v)*f*l/((u+v)*(w+u)*(w+v)*(h+u)*(h+v))
    assert abs(value.imag)<1.e-12
    return value.real*g*g*k*k


def test(n, flavors, R, specs):
    # Magnetic translations on a finite torus, E=1. Allow arbitrary
    # oscillator factors to test the algebra independently of the geometry.
    shift = np.roll(np.eye(n),1,axis=0)
    clock = np.diag(np.exp(2j*pi*np.arange(n)/n))
    M = n*flavors
    modes = [(w,g,z,np.kron(np.eye(flavors),
              np.linalg.matrix_power(shift,a) @ np.linalg.matrix_power(clock,b)))
             for w,g,z,a,b in specs]
    zero = (0,)*len(modes)
    sea = (1 << (R*M))-1
    band = (1 << M)-1
    terms = []
    for m,(w,g,z,U) in enumerate(modes):
        for r in range(-R,R+1):
            if r==0:
                continue
            for s in range(-R,R+1):
                t = g*displacement(abs(r)-1,abs(s),z)
                if s!=0:
                    t *= (1 if s>0 else -1)/sqrt(2)
                if t==0:
                    continue
                for i,j in zip(*np.nonzero(U)):
                    a = (r+R)*M+int(i)
                    b = (s+R)*M+int(j)
                    v = t*U[i,j]
                    terms.append((a,b,m,1,v))
                    terms.append((b,a,m,-1,v.conjugate()))

    def step(x,p):
        for a,b,m,d,t in terms:
            if p[m]+d<0:
                continue
            pair = hop(x,a,b)
            if pair:
                y,sign = pair
                q = p[:m]+(p[m]+d,)+p[m+1:]
                yield (y,q), t*sign*sqrt(max(p[m],q[m]))

    @lru_cache(None)
    def energy(x,p):
        return (sum(sqrt(k)*(((x >> ((R+k)*M))&band).bit_count()+
                             M-((x >> ((R-k)*M))&band).bit_count())
                    for k in range(1,R+1))+
                sum(m[0]*c for c,m in zip(p,modes)))

    def sparse(cols):
        idx,ii,jj,vals = {},[],[],[]
        for j,col in enumerate(cols):
            for key,val in col.items():
                i = idx.setdefault(key,len(idx))
                ii.append(i)
                jj.append(j)
                vals.append(val)
        return (coo_matrix((vals,(ii,jj)),shape=(len(idx),len(cols))).tocsr(),
                np.array([energy(*key) for key in idx]))

    def gram(X,Y):
        return (X.conj().T @ Y).toarray()

    def direct(basis):
        first,second = [],[]
        for x in basis:
            one,two = {},{}
            for key,v in step(sea | (x << (R*M)),zero):
                one[key] = one.get(key,0.)+v
            for key,v in one.items():
                v = v/energy(*key)
                for k,t in step(*key):
                    if energy(*k)>0.:
                        two[k] = two.get(k,0.)+v*t
            first.append(one)
            second.append(two)
        X,e = sparse(first)
        Z,h = sparse(second)
        Y = X.multiply(1./e[:,None])
        L = gram(X,Y)
        D = gram(Y,Y)
        return -L, -gram(Z,Z.multiply(1./h[:,None]))+(L@D+D@L)/2

    def target(K,basis):
        I = np.eye(len(basis))
        H = np.zeros_like(I,dtype=complex)
        L = 0.
        for a in modes:
            w,g,z,U = a
            L -= g*g*sum(abs(displacement(i,0,z))**2/(w+sqrt(i+1)) for i in range(R))
            for b in modes:
                V = b[-1]
                A = lift(V.conj().T @ U,basis)
                H += .5*kernel(R,a,b)*(A@A.conj().T-K*I)
        return K*L*I,H

    error = 0.
    for K in range(M+1):
        basis = [sum(1 << i for i in occ) for occ in combinations(range(M),K)]
        I = np.eye(len(basis))
        L,H = direct(basis)
        A,B = target(K,basis)
        if K==0:
            l0,h0 = L[0,0],H[0,0]
        if K==1:
            h1 = H[0,0]-h0
        if K==M//2:
            width = np.ptp(np.linalg.eigvalsh(H))
        error = max(error,np.max(abs(L-A-l0*I)),
                    np.max(abs(H-B-(h0+K*(h1 if K else 0.))*I)))
    assert error < 2.e-10, error
    print(n,flavors,R,len(modes),2**M,'%.3g'%error,'%.9g'%width,flush=True)
    return width


def main():
    uniform = (.38,1.,0.j,0,0)
    mod = (.73,.87,.4+.28j,0,1)
    other = (1.48,.65,-.13+.44j,1,0)
    print('flux flavors cutoff modes total_ground_basis max_matrix_error half_filled_width')
    assert test(2,2,2,[uniform])<1.e-11
    assert test(2,2,2,[mod])<1.e-11
    def special(a,b):
        w,g,_,_,_ = a
        h,k,z,_,_ = b
        predicted = (4*(g*k)**2 * exp(-abs(z)**2)*abs(w*h-1.)/
                     ((w+1)**2*(h+1)**2))
        for R in (1,2,3):
            width = test(2,2,R,[a,b])
            assert abs(predicted-width)<2.e-10
    special(uniform,mod)
    special((2.,1.,0.j,0,0),(.5,*mod[1:]))
    special((2.,1.,0.j,0,0),mod)
    test(2,2,2,[uniform,mod,other])
    test(3,1,3,[mod,other])
    test(3,2,1,[uniform,mod,other])

    e,h,B = 1.602176634e-19,6.62607015e-34,.2
    vf,freq = 1.e6,.42e12
    l = sqrt(h/(2*pi*e*B))
    E = sqrt(2)*vf*h/(2*pi*l*e)*1000
    w = h*freq/e*1000
    n = 5000
    S = n*h/(e*B)
    g = 1.35e-4/sqrt(S)*vf/(2*pi*freq)*1000
    coef = g**4*exp(-.5)*(w-E)/(E*(w+E)**3)
    r = 4/sin(pi/n)
    print('Nphi, E, w, g, coefficient, many-body width, upper bound per single move (meV)')
    print(n,*['%.8g'%v for v in [E,w,g,coef,r*r*abs(coef),4*r*abs(coef)]])

if __name__=="__main__":
    main()
