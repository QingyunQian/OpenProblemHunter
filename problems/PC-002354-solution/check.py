# SPDX-License-Identifier: Apache-2.0
"""Reproducible finite-family look-elsewhere calculation. Units MeV."""
import itertools
import math
import numpy as np

M25 = np.array([2.16, 4.70, 93.5, 1273., 4183., 162500.])
M26 = np.array([2.16, 4.70, 92.9, 1272.9, 4186., 162500.])
W25 = np.array([.07, .07, .8, 4.6, 7.])
W26 = np.array([.07, .07, .7, 4.5, 6.])
Z90 = 1.6448536269514722
S25 = np.r_[np.arcsinh(W25/M25[:5])/Z90, np.arcsinh(1800./M25[5])]
S26 = np.r_[np.arcsinh(W26/M26[:5])/Z90, np.arcsinh(1800./M26[5])]
SIZE = 4_000_000
BLOCK = 25_000
OBS = 500_000
SEED = 23541225


def signed(m):
    return (3*np.sqrt(m[2])+np.sqrt(m[3]))**2/m[4]-1.


def scan(m):
    # Rows are mass labels. Reorder only when the scan is permutation-invariant.
    z = np.sqrt(np.sort(m, axis=0))
    best = [np.full(z.shape[1], np.inf) for _ in range(3)]
    for i, j, k in itertools.combinations(range(len(z)), 3):
        x, y = z[i]/z[k], z[j]/z[k]
        step = x+y
        for delta in (x-y, y-x):
            # Positive prediction monotone in r. Check both bracketing integers.
            r0 = np.floor((1.-delta)/step)
            for h, cap in enumerate([2, 6, 10]):
                if cap == 2:
                    e = abs((2*step+delta)**2-1)
                else:
                    r = np.clip(r0, 2., cap-1.)
                    e = np.minimum(abs((r*step+delta)**2-1),
                                   abs(((r+1)*step+delta)**2-1))
                np.minimum(best[h], e, out=best[h])
    return best


def explicit(m, cap):
    return min((abs(((r+1)*math.sqrt(m[i])+(r-1)*math.sqrt(m[j]))**2/m[k]-1),
                'udscbt'[i]+'udscbt'[j]+'udscbt'[k], r)
               for i,j,k in itertools.permutations(range(len(m)), 3)
               for r in range(2, cap+1))


def wilson(k, n):
    z = 1.95996398454
    p = k/n
    center = (p+z*z/(2*n))/(1+z*z/n)
    half = z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
    return p, center-half, center+half


def fixed_integral(tol, order):
    # Top-three spacings k=log(c/s), h=log(b/c) for five sorted uniforms.
    length = math.log(10000.)
    x,w = np.polynomial.legendre.leggauss(order)
    k = (x+1)*length/2
    a = 2*np.log1p(3*np.exp(-k/2))
    lo = np.maximum(0., a-math.log1p(tol))
    hi = np.maximum(0., a-math.log1p(-tol))
    p = 5/length**5*(np.maximum(0.,length-k-lo)**4
                     -np.maximum(0.,length-k-hi)**4)
    return (w @ p)*length/2


def errors(rng, size, mode):
    z = rng.standard_normal((size, 5))
    if mode == "corr":
        z = (z+rng.standard_normal((size,1)))/math.sqrt(2.)
    return z.T


def draws(rng, model, n, s, size):
    if model == "gaps":
        # Scale cancels. Each adjacent log gap has mean 1.8.
        logm = np.cumsum(np.vstack((np.zeros(size),rng.gamma(2.,.9,(n-1,size)))),axis=0)
    else:
        L = math.log({"wide":1.e6,"six":1.e6}.get(model,1.e4))
        logm = np.sort(rng.uniform(0.,L,(n,size)),axis=0)
    return np.exp(logm), np.exp(logm+s[:n,None]*rng.standard_normal((n,size)))


def main():
    rng = np.random.Generator(np.random.PCG64(SEED))
    tol = abs(signed(M25))
    print("N_null per model", SIZE, "N_error per case", OBS, "seed", SEED)
    for m, year in [(M25,2025),(M26,2026)]:
        print(year, "prediction %.7f signed %.9f"%(m[4]*(1+signed(m)),signed(m)))
        for n in (5,6):
            for cap in (2,6,10):
                v, abc, r = explicit(m[:n],cap)
                print("minimum",year,n,cap,abc,r,"%.9f"%v)
    for n in (5,6):
        q = np.exp(rng.uniform(0,12,(n,64)))
        for cap, out in zip([2,6,10],scan(q)):
            ref = [explicit(row,cap)[0] for row in q.T]
            assert np.max(abs(out-ref)) < 1e-12
    print("brute-force ordered scans agree")
    exact = fixed_integral(tol,256)
    assert abs(exact-fixed_integral(tol,128)) < 1e-9
    print("noiseless named probability by quadrature %.9f"%exact)
    examples = {}
    for mode, data, scale in [("base",M25,S25),("corr",M25,S25),
                               ("one_sigma",M25,S25*Z90),("update",M26,S26)]:
        m = data[:5,None]*np.exp(scale[:5,None]*errors(rng,OBS,mode))
        rr = signed(m)
        obs_scan = scan(m)[1]
        assert np.all(obs_scan <= abs(rr)+1e-12)
        print(mode,"signed q05 q50 q95"," ".join("%.7f"%x for x in np.quantile(rr,[.05,.5,.95])),
              "Pr(abs<=0.0004) %.6f"%(np.mean(abs(rr)<=.0004)),
              "median |named| %.7f"%np.median(abs(rr)),
              "median best %.7f"%np.median(obs_scan))
        examples[mode] = (abs(rr),obs_scan)
    print("model rule tolerance hits probability Wilson-low Wilson-high")
    for model in ("base","wide","gaps","six","update"):
        n = 6 if model == "six" else 5
        scale = S26 if model == "update" else S25
        central = abs(signed(M26)) if model == "update" else tol
        observed10 = explicit((M26 if model=="update" else M25)[:n], 10)[0]
        records = {}
        def add(name, values, cut=central):
            records[name,cut] = records.get((name,cut),0)+int(np.sum(values<=cut))
        assert SIZE % BLOCK == 0 and OBS % BLOCK == 0
        for off in range(0,SIZE,BLOCK):
            true,noisy = draws(rng,model,n,scale,BLOCK)
            b2,b6,b10 = scan(noisy)
            assert np.all(b6 <= b2+1e-12) and np.all(b10 <= b6+1e-12)
            add("r2",b2)
            add("r2-6",b6)
            add("r2-10",b10)
            add("best10",b10,observed10)
            add("quoted",b6,.0004)
            add("named",abs(signed(noisy)))
            if model == "base":
                add("latent_named",abs(signed(true)))
                add("latent_scan",scan(true)[1])
                add("2026cut",b6,abs(signed(M26)))
                for key,v in zip(("blur_named","blur_best"),examples["base"]):
                    if off < OBS:
                        add(key,b6-v[off:off+BLOCK],0.)
        for (name, cut), hits in records.items():
            trials = OBS if name.startswith("blur") else SIZE
            print(model, name, "%.8f"%cut, hits, *("%.8f"%v for v in wilson(hits,trials)))
            if name == "latent_named":
                assert abs(hits/SIZE-exact)<6*math.sqrt(exact*(1-exact)/SIZE)
        print("completed",model,flush=True)


if __name__=="__main__":
    main()
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    import conditional
    conditional.run(M25,M26,S25,S26,signed)
