# Work log for PC-9841

I read the thermal-loss decomposition and the sector collision bound in its Appendix G. A total collision bound growing with mode count would not justify naïve fixed-degree enumeration. I instead computed per-degree weights from the coherent symbol and Jacobi polynomials. For threshold projection, an operator-norm approach misses functions preserved by the mask. I used the trace on the degree space and conditioned on unordered pairs with unresolved swaps, then examined the extension with unsqueezed inputs.

1. At $j=0$ the kernel and the normalized symbol have mean one. For $n=2,\ k=m$, $g=t(m+1)/2$ has variance $(m-1)/(m+3)$. The sole nonconstant operator component has normalized squared mass $(m-1)(m+2)/2=D_2-1$ after division by $\lambda_{m,2,2}$. This agrees with purity.
2. For $n=2$ the mask actually determines all occupations. This is outside the size-uniform retained sector as $m$ grows. There is no degreewise attenuation assumption in finitely many dilute sectors.
3. At degree one the kernel is the zero-sum coefficient space. Its norm sum is $D_{n-1}(m+2)$ times the coefficient norm squared. Direct second factorial moments of a uniform weak composition give the same formula.
4. For an unresolved pair, conditional positive geometrics equal one plus independent geometrics. The mean squared difference is twice their original variance, so the discarded squared fraction is $q^2/2$, independent of the sign convention. A count-resolving measurement would retain both labels and erase this gain.
5. The negative-binomial mass in the restriction estimate uses shape $m+2j$ and observed index $n-j$. Its mean is exactly $n-j$ at the stated tilt. The unused sites bound is applied before dividing by this mass.
6. In [the algorithm](algorithm.md) setting every weight equal to $w$ gives $(1-tw^2)^{-k/2}$ and therefore conditional generating function $w^{2s}$. At $L=0$ the signed proposal is identically one. For $L\ge n$ the orthogonal expansion reproduces the exact law.
7. In [the filling calculation](filling.md) the first angular index $l=0$ and radial degree $h=1$ give $W_1=[n/(m+n)](m-k)/k$. This vanishes at full filling, where odd degrees must vanish by symmetry.
8. The projected density has unit integral before clipping. Rejecting its negative part and normalizing costs at most its original $L^1$ error in TV. No uniform pointwise relative accuracy is required.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)

## Revision, 28 December 2026

The first diagnostic used floating-point division at angular degree zero. After switching to exact fractions, the reduced purity at (3,2,2,1) showed a genuine normalization error. The [derivation and exact tests](correction.md) describe the fix. The earlier degree-one check above has been corrected.
