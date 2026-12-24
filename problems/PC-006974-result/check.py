# SPDX-License-Identifier: Apache-2.0
from math import sin, cos, pi
# Propagate each pure input. Pull the final excitation projector back
# to the insertion time to include the loss term for each jump.
def evolve(v, edges, theta):
    w = v.copy()
    for i, j in edges:
        w[i] = cos(theta)*v[i]-1j*sin(theta)*v[j]
        w[j] = cos(theta)*v[j]-1j*sin(theta)*v[i]
    return w
def emission(v, after, m, src):
    jump = [0j]*(2*m)
    loss = [0j]*(2*m)
    for a in range(m):
        j = src*m+a
        loss[j] = jump[(1-src)*m+a] = v[j]
    x, y, z = [after(u)[m:] for u in (jump, loss, v)]
    return sum(abs(a)**2-(b.conjugate()*c).real for a,b,c in zip(x,y,z))
for mode,m in [('proposal',3),('reset',3),('coherent',6)]:
    first = [(0,m+(3 if m==6 else 1))]
    last = [(m+a,a+1) for a in range(m) if a%3 != 2]
    for bit in (0,1):
        v = [0j]*(2*m)
        v[m*bit] = 1
        intervals = []
        if mode!='proposal':
            if m==3:
                # After tracing out the ancilla, each reset Kraus branch
                # starts in 00 or 10 or their span. Check erasure.
                for i in (0,m):
                    z = evolve([int(i==j) for j in range(2*m)],last,pi/2)
                    assert sum(abs(c)**2 for c in z[m:]) < 1e-28
                v = [int(i==m) for i in range(2*m)]
            else:
                intervals.append((v,first,True))
                v = evolve(v,first,pi/2)
        intervals.append((v,last,False))
        for src in (0,1):
            total = 0
            for init,edges,extra in intervals:
                for k in range(200):
                    t = (k+.5)*pi/400
                    state = evolve(init,edges,t)
                    def after(u):
                        w = evolve(u,edges,pi/2-t)
                        return evolve(w,last,pi/2) if extra else w
                    total += emission(state,after,m,src)*8/200
            assert abs(total - (0 if src else 4-bit if mode=='proposal' else 3)) < 1e-11
            print(mode,bit,'jump from',src,'coefficient in pi/16',round(total))
