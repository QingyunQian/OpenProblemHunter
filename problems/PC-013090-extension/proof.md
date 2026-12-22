# Exact-length spanning at the conjectured bound with a short rank-one return

[PC-13090](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13090) · [Prior result #3012](https://github.com/OpenRSI-Foundation/physics-commons/issues/3012) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/6d3cb25ef36dd2b7b00eb94f29b0950189ab9500/problems/PC-013090-word-length)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

Extend the nilpotent-plus-rank-one setting of #3012 to arbitrary primitive word spaces containing a rank-one element $uv^*$ with a return $v^*S^{g-1}u\ne0$ for some $g\le D-1$. The index is at most $g(D-1)+D\le D^2-D+1$. Even at g=D this conclusion holds if either endpoint branches immediately. No general resolution is claimed.

## Argument

Let S denote the linear span of the letters, powers the exact product spans and $S^0=\mathbb C I$. Because some power is full, S has full collective range and trivial common kernel. Thus every later power is full. Both S and each positive power therefore act irreducibly.

Put $U_k=S^k u$. A return gives $u\in U_g$ by applying the rank-one letter last. Hence $U_k\subset U_{k+g}$ always. An equality before reaching full dimension would give a nonzero invariant subspace of $S^g$, impossible. No $U_k$ vanishes. Therefore from any t, the endpoint becomes full by length
$$h=t+g(D-\dim U_t)$$
and remains full. For each $0\le j\le D-1$, words of length $h+D$ contain the span
$$S^{h+D-1-j}(uv^*) S^j=\mathbb C^D(v^*S^j).$$
The sum of these row spaces is the dual space because cumulative row growth must be strict up to saturation by irreducibility. This proves the bound at t=0. At t=1 and $\dim Su\ge2$ one gets $h+D\le 1+D(D-2)+D$. Apply adjoints for the dual version.

A return exists by g=D from the same cumulative argument. In particular a failure of this test for a given rank-one letter forces $\dim S^j u=1$ at j=1, and **cumulative** dimensions $j+1$ up to $D-1$ on both sides, as an earlier full cumulative span forces an earlier return. All tests after supplying the letter require only ordinary subspace propagation. They leave the delayed unbranched case and spaces without rank-one letters unresolved.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
