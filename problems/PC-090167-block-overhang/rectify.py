import json
from pathlib import Path
from fractions import Fraction as Q

def certify(x, lev, pairs, f, output, den=10**10):
    # Store each contact's total force and moment on a shared integer grid.
    X = [int(round(a * den)) for a in x]
    n = len(X)
    contacts = [[] for _ in X]
    for k, (i, j) in enumerate(pairs):
        a = X[i] if j < 0 else max(X[i], X[j])
        b = min(0, X[i] + den) if j < 0 else min(X[i], X[j]) + den
        assert b > a
        l, r = f[2*k:2*k+2]
        F = int(round((l+r)*den))
        M = int(round(a*l+b*r))
        contacts[i].append((j, a, b, F, M, (b-a)*min(l,r)))
    forces = []
    force = [den] * n
    moment = [v+den//2 for v in X]
    for i in reversed(range(n)):
        row = sorted(contacts[i], key=lambda c: c[-1])
        for k, (j, a, b, F, M, _) in enumerate(row):
            if k == len(row)-1:
                F, M = force[i], moment[i]
            l = Q(b*F-den*M, den*(b-a))
            r = Q(den*M-a*F, den*(b-a))
            assert min(l,r) >= 0, (i,j,l,r)
            forces.append([int(i), int(j) if j>=0 else "table", str(l), str(r)])
            force[i] -= F
            moment[i] -= M
            if j>=0:
                assert j < i
                force[j] += F
                moment[j] += M
        assert force[i] == moment[i] == 0
    out = dict(schema=1, n=n, blocks=[[str(Q(v, den)), int(h)] for v,h in zip(X,lev)], forces=forces[::-1])
    output = Path(output)
    output.parent.mkdir(exist_ok=True,parents=True)
    output.write_text(json.dumps(out, separators=(',',':')).replace('],[','],\n[')+'\n')
    print(n, len(forces), Q(max(X),den)+1)
