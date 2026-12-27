"""Paired memory benchmark. All probability bounds use integer counts and fractions."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb, lcm
from pathlib import Path
import json
from verify_tanner128 import basis, build, require, syndrome, vector


def toric(d):
    require(d >= 3 and d % 2, "side")
    def h(x, y):
        return d*(x % d)+y % d
    def v(x, y):
        return d*d+h(x,y)
    sites = [(x,y) for x in range(d) for y in range(d)]
    X = [[h(x,y),v(x,y),h(x-1,y),v(x,y-1)] for x,y in sites]
    Z = [[h(x,y),v(x+1,y),h(x,y+1),v(x,y)] for x,y in sites]
    def schedule(rows):
        return [[[i,row[t]] for i,row in enumerate(rows)] for t in range(4)]
    return dict(n=2*d*d, k=2, HX=X, HZ=Z, x_layers=schedule(X), z_layers=schedule(Z))


def validate(code):
    x,z = ([vector(r) for r in code[k]] for k in ("HX","HZ"))
    n = code["n"]
    require(len(x) == len(z), "reuse")
    require(n-len(basis(x))-len(basis(z)) == code["k"], "dimension")
    require(all(not syndrome(q,z) for q in x),"CSS")
    for rows,layers in zip((x,z),(code["x_layers"],code["z_layers"])):
        found = [[] for _ in rows]
        for layer in layers:
            require(all(len(set(g)) == len(layer) for g in zip(*layer)),"matching")
            for a,i in layer:
                require(0 <= a < len(rows) and 0 <= i < n,"coordinate")
                found[a].append(i)
        require(rows == [vector(f) for f in found],"measured rows")
    if n == 18:
        for same, opp in [(x,z),(z,x)]:
            span = basis(same)
            for w in (1,2,3):
                hit = any(not syndrome(v,opp) and len(basis(list(span.values())+[v])) > len(span)
                          for v in (vector(s) for s in combinations(range(n),w)))
                require(hit == (w==3), "toric distance")
        print("toric n 18 k 2 dX 3 dZ 3 weights 4 degrees 4 ranks",len(basis(x)),len(basis(z)))


def period(c):
    return 4+len(c["x_layers"])+len(c["z_layers"])


def records(c, rounds, error):
    # A fault signature encodes data modulo same-type checks in its low n bits,
    # then (rounds + 1) consecutive differences of opposite-type check results.
    n, a = c["n"], len(c["HX"])
    opposite = "Z" if error=="X" else "X"
    rows = list(map(vector,c["H"+opposite]))
    piv = basis(map(vector,c["H"+error]))
    def normal(v):
        for b in sorted(piv,reverse=True):
            if (v>>(b-1))&1:
                v ^= piv[b]
        return v
    def mark(t,j):
        return 1 << (n+t*a+j)
    u = [normal(1<<i) | (syndrome(1<<i,rows)<<(n+rounds*a)) for i in range(n)]
    table = []
    def idle(x):
        table.append(((0,5),(x,10)))
    for x in u:
        table.append(((x,15),))  # destructive data readout
    for t in reversed(range(rounds)):
        for sector in ("Z","X"):
            # Propagate the linear response to a flip backwards through the
            # circuit. A check measurement toggles two differences.
            v = [(mark(t,j)^mark(t+1,j)) if sector==opposite else 0 for j in range(a)]
            for x in u:
                idle(x)
            for x in v:
                table.append(((x,15),))
            for layer in reversed(c[sector.lower()+"_layers"]):
                idle_data = set(range(n))
                idle_anc = set(range(a))
                for j,i in layer:
                    idle_data.remove(i)
                    idle_anc.remove(j)
                    x,y = u[i],v[j]
                    table.append(((0,3),(x,4),(y,4),(x^y,4)))
                    # On X checks the ancilla controls, on Z checks the data
                    # controls. X spreads forwards and Z backwards.
                    if error==sector:
                        v[j] ^= x
                    else:
                        u[i] ^= y
                for i in sorted(idle_data):
                    idle(u[i])
                for j in sorted(idle_anc):
                    idle(v[j])
            for x in u:
                idle(x)
            for x in v:
                table.append(((x if sector==opposite else 0,15),))
    # An initial error produces a single detector at the first read and the
    # same terminal data class. This also checks the cancellation of differences.
    require(all(x == normal(1<<i) | (syndrome(1<<i,rows)<<n)
                for i,x in enumerate(u)),"initial-data signature")
    return table


def count(c, rounds, error):
    n,a = c["n"],len(c["HX"])
    records_by_location = records(c,rounds,error)
    locs = len(records_by_location)
    expected = (n+a)*period(c)*rounds+n-rounds*sum(
        len(layer) for k in ["x_layers","z_layers"] for layer in c[k])
    require(locs == expected,"location count")
    data_mask, check_mask = (1<<n)-1,(1<<a)-1
    single = Counter()
    lookup = {0:0}
    for record in records_by_location:
        require(sum(w for _,w in record)==15,"atom weights")
        for v,w in record:
            single[v] += w
            d, x = v>>n, v & data_mask
            require(lookup.setdefault(d,x)==x,"unresolvable single fault")
            if d:
                low = ((d & -d).bit_length()-1)//a
                require((d.bit_length()-1)//a <= low+1,"long fault")
    def fails(v):
        d,x = v>>n,v & data_mask
        if d in lookup:
            return x != lookup[d]
        run = 0
        for j in range(rounds+2):
            piece = d & check_mask
            d >>= a
            if piece:
                run |= piece << (j*a)
            elif run:
                if run not in lookup:
                    return True
                x ^= lookup[run]
                run = 0
        return x != 0

    require(not any(fails(v) for v in single),"single failure")
    # Pair atoms from all locations. Equal signatures cancel. Subtract all
    # within-location pairs because at most one alternative can occur there.
    bad = sum(w*z for (u,w),(v,z) in combinations(single.items(),2) if fails(u^v))
    for record in records_by_location:
        bad -= sum(w*z for (u,w),(v,z) in combinations(record,2) if fails(u^v))
    require(sum(single.values())==15*locs and 0<=bad<=225*comb(locs,2),"pairs")
    print("error",error,"locations",locs,"lookup",len(lookup),"bad pair units",bad,
          "out of",225*comb(locs,2),flush=True)
    return locs,bad


def bounds(locs, bad, p, copies):
    # With p=a/b, work in units of 1/(225*b**locs). Include exactly two
    # faults on both sides and the full higher-order tail on the upper side.
    a,b = p.numerator,p.denominator
    c = b-a
    scale = 225*b**locs
    mass = c**(locs-2)
    lo = bad*a*a*mass
    tail = scale-225*mass*(c*c+locs*a*c+comb(locs,2)*a*a)
    hi = lo+tail
    require(0 <= lo <= hi <= scale,"probability interval")
    # Round the block outwards before taking independent copies.
    prec = 10**18
    low = Q(lo*prec//scale,prec)
    high = Q((hi*prec+scale-1)//scale,prec)
    return 1-(1-low)**copies,1-(1-high)**copies


def show(x, upper=False):
    scale = 10**12
    num = (x.numerator*scale + (x.denominator-1 if upper else 0))//x.denominator
    return str(num//scale)+"."+str(num%scale).zfill(12)


def main():
    good = build()
    require(good == json.loads(Path(__file__).with_name("tanner128.json").read_text()),"instance")
    ref = toric(3)
    duration = lcm(period(good),period(ref))
    width = lcm(good["k"],ref["k"])
    print("width",width,"storage ticks",duration,"readout ticks 1")
    for label,c in [("Tanner",good),("toric",ref)]:
        validate(c)
        copies = width//c["k"]
        rounds = duration//period(c)
        space = copies*(c["n"]+len(c["HX"]))
        print(label,"copies",copies,"rounds",rounds,"space",space,"volume",space*(duration+1))
        counts = [count(c,rounds,e) for e in ["X","Z"]]
        for k in [1,3,10,30,100]:
            p = Q(k,10**6)
            intervals = [bounds(l,b,p,copies) for l,b in counts]
            print("p",k,"ppm",*(f"{basisname} [{show(lo)}, {show(hi,True)}]"
                  for basisname,(lo,hi) in zip(["Z","X"],intervals)),
                  "meets target" if max(hi for lo,hi in intervals) <= Q(1,1000)
                  else "misses target" if max(lo for lo,hi in intervals) > Q(1,1000)
                  else "inconclusive")


if __name__ == "__main__":
    main()
