# PC-12857 · 25 December 2026 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6602#issuecomment-8049193413) · [Revised proof](proof.md) · [New test](revision_check.py) · [Output](revision_output.txt)

The choice of modes is additional physical input. The independence assertion concerns cuts, enumeration and relative cutoff speeds at fixed bases. I thank the reviewer for the shift/reset example and extend it to a continuous family below.

### Why the basis can matter

Use the reviewer's self-loop on $`\ell^2(\mathbb Z)`$. Outcome zero has Stinespring column $`S/\sqrt{2}`$ with $`Se_j=e_{j+1}`$. Outcome one has column $`v\mapsto e_0\otimes v/\sqrt{2}`$, with a private copy of the input space. For any orthonormal basis $`B`$ of the kind below, the unscaled reset contraction is $`\sum_{b\in B}\langle b,e_0\rangle b=e_0`$. The shift contraction is the scalar $`d=\sum_{b\in B}\langle b,Sb\rangle`$. Thus $`Z=(1+|d|^2)/2`$ and $`P(0)=|d|^2/(1+|d|^2)`$. In the coordinate basis $`d=0`$.

Set $`c=\cos\theta`$, $`s=\sin\theta`$, $`0\le\theta\le\pi/4`$ and put

```math
u_k=c e_{3k}+s e_{3k+1},\qquad v_k=s e_{3k}-c e_{3k+1}.
```

Keep all $`e_{3k+2}`$, both coordinate vectors in every negative block and $`u_0`$. For every $`k\ge1`$ use $`(u_k\pm v_{k-1})/\sqrt{2}`$. This is an orthonormal basis since it consumes each positive $`u`$ and nonnegative $`v`$ exactly once in disjoint pairs. The shift has zero cross terms between consecutive two-mode blocks because of the intervening unused coordinate. Its two expectations in a pair before mixing are $`cs`$ and $`-cs`$. Both mixed diagonals are zero. The only remaining possibly nonzero diagonal is $`cs`$ on $`u_0`$. The reset has at most three terms, with sum of absolute unscaled norms $`c+\sqrt{2}s`$. Hence both absolute summability conditions hold for every angle. In particular

```math
P_\theta(0)=\frac{\sin^2(2\theta)}{4+\sin^2(2\theta)}.
```

The endpoint reproduces the reviewer's $`1/5`$. The reset diagonal already has full norm in a cutoff containing those three basis vectors, so this is an exact finite-cutoff effect once they have been included. There is no trace-class cyclicity argument for the bilateral shift. Changing the basis changes the sequence of finite-rank Bell resources. Permuting a fixed basis merely rearranges an absolutely convergent series.
