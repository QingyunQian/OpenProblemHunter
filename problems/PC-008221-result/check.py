# SPDX-License-Identifier: Apache-2.0
"""Check an integral facet certificate. Each bad table has a descent to
one chosen bad table modulo saturated tables and one-site relations."""
from itertools import product
from collections import deque
def verify(n,marked):
    words=list(product(range(4),repeat=n))
    def wins(f):
        hits=0
        for start in (0,1):
            x=start
            parity=0
            for i,v in enumerate(f):
                if i in marked: parity ^= x
                x=v if v<2 else x^(v-2)
            hits+=int(x==start and parity==0)
        assert hits<=1
        return hits
    bad={f for f in words if not wins(f)}
    # In every two-against-two single-site relation with just two
    # nonsaturators, connect them if they occur on opposite sides.
    seed=min(bad)
    todo=deque([seed])
    seen={seed}
    while todo:
        f=todo.popleft()
        for i in range(n):
            changes=[f[:i]+(v,)+f[i+1:] for v in range(4)]
            b=[v for v,u in enumerate(changes) if u in bad]
            if len(b)==2 and b[0]<2<=b[1]:
                for v in b:
                    u=changes[v]
                    if u not in seen:
                        seen.add(u)
                        todo.append(u)
    assert seen==bad
    print(n,sorted(marked),'good',len(words)-len(bad),'connected bad',len(seen))
for n in range(4,10,2):
    verify(n,set(range(n-1)))
verify(7,{0,2,5})
verify(8,{1,3,7})
