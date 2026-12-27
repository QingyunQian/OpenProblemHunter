# Independent checks and limitations

1. At $j=0$ the kernel and the normalized symbol have mean one. For $n=2,\ k=m$, $g=t(m+1)/2$ has variance $(m-1)/(m+3)$. The sole nonconstant operator component has normalized squared mass $(m-1)(m+2)/2=D_2-1$ after division by $\lambda_{m,2,2}$. This agrees with purity.
2. For $n=2$ the mask actually determines all occupations. This is outside the size-uniform retained sector as $m$ grows. There is no degreewise attenuation assumption in finitely many dilute sectors.
3. At degree one the kernel is the zero-sum coefficient space. Its norm sum is $D_{n-1}(m+2)$ times the coefficient norm squared. Direct second factorial moments of a uniform weak composition give the same formula.
4. For an unresolved pair, conditional positive geometrics equal one plus independent geometrics. The mean squared difference is twice their original variance, so the discarded squared fraction is $q^2/2$, independent of the sign convention. A count-resolving measurement would retain both labels and erase this gain.
5. The negative-binomial mass in the restriction estimate uses shape $m+2j$ and observed index $n-j$. Its mean is exactly $n-j$ at the stated tilt. The unused sites bound is applied before dividing by this mass.
6. In [the algorithm](algorithm.md) setting every weight equal to $w$ gives $(1-tw^2)^{-k/2}$ and therefore conditional generating function $w^{2s}$. At $L=0$ the signed proposal is identically one. For $L\ge n$ the orthogonal expansion reproduces the exact law.
7. In [the filling calculation](filling.md) the first angular index $l=0$ and radial degree $h=1$ give $W_1=[n/(m+n)]m(m-k)/[k(m-1)]$. This vanishes at full filling, where odd degrees must vanish by symmetry.
8. The projected density has unit integral before clipping. Rejecting its negative part and normalizing costs at most its original $L^1$ error in TV. No uniform pointwise relative accuracy is required.

The degree and polynomial exponent may be large and depend on the fixed tolerances and squeezing. The proof does not establish a practical runtime, an inverse-polynomial-accuracy bound or an answer at every lower filling. See algorithm.md and filling.md in the materials.
