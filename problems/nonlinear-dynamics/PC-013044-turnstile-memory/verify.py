"""SPDX-License-Identifier: Apache-2.0
Check the exact finite itineraries used in the symplectic realization.
"""
from collections import Counter
from fractions import Fraction as Q

def check(m,a,b):
    w = "B"*m+"A"*a+"B"*m+"A"*b+"B"*m+"O"
    cursors = []
    shift = 0
    for c in w:
        cursors.append((c,shift%3))
        shift += {"A":1,"B":-1,"O":0}[c]
    # Gate locations and phase on both sides.
    gates = Counter((cursors[i],cursors[i+1]) for i in range(len(w)-1)
                    if w[i]!=w[i+1])
    transitions = Counter(zip(w,w[1:]))
    starts = [i for i in range(len(w)) if w[i]=="A"]
    passage = Counter(w.index("B",i)-i for i in starts)
    def F(n):
        val = Q(sum(v for k,v in passage.items() if k<=n),len(starts))
        assert val == Q(min(a,n)+min(b,n),4*m)
        return val
    assert all(F(n+1)>=F(n) for n in range(3*m+1))
    # Every observed label word of at most m symbols, including phase.
    counts = [Counter(tuple(cursors[i:i+h]) for i in range(len(w)-h+1))
              for h in range(1,min(20,m)+1)]
    return gates,transitions,counts,F(2*m)

for m in (3,9,30,90,300):
    A = check(m,2*m,2*m)
    B = check(m,m,3*m)
    assert A[:3] == B[:3]
    assert A[3]-B[3]==Q(1,4)
    print("m",m,"one-step exit fraction",Q(1,2*m),
          "F(2m)",A[3],B[3],"forced worst error",Q(1,8))
print("Finite itinerary and flux checks passed.")
