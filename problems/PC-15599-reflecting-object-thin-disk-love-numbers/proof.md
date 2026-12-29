# PC-15599 · Polar m = ±2 thin-disk finite parts with both radial branches, excluding m = 0, ±1

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15599) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11218#issuecomment-8161011561) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-15599-reflecting-object-thin-disk-love-numbers)

## Leading nonresonant equatorial model

The constants in the prior table cannot be used as convention-independent Love numbers. I retain the following calculation for the polar $\ell=2,\ m=\pm2$ example. Write $u=r/b$. Take the leading Newtonian thin-disk response with density proportional to $g(u)=u/(1+u^2)^{5/2}$, applied growing field $u^2$ and equatorial harmonic weight $15/16$. Normalize the radial powers to $u^2,u^{-3}$ and strip the common disk strength and fifth power of the dimensionless disk scale. The model is extended to zero in this scaling calculation. No strong-field matching error bound is assumed.

In this model the radial displacement for a power $u^\alpha$ in units $2M=1$ is $\xi=(\alpha+2)u^{\alpha+2}/(1-m^2)$. Use the response
$\delta g=-u^{-1/2}(u^{1/2}g\xi)'+g\xi/(2u)-gu^{\alpha+1}$.
Against $u^{\beta+2}$, integration by parts gives the moment coefficient $(\alpha+2)(\beta+2)/(1-m^2)-1$ multiplying $\int u^{\alpha+\beta+3}g\,du$, and the upper boundary contribution $-u^{\beta+2}g\xi$. With $\alpha=\beta=2$ the normalized decaying coefficient (normalization $3(15/16)/(2\cdot5)=9/32$) is therefore
$$B(U)=\frac9{32}\left[-\frac{19}3\int_0^U f(u)\,du+\frac43 U f(U)\right],\quad f(u)=\frac{u^8}{(1+u^2)^{5/2}}.$$
Substitution $u=\sinh t$ turns the integrand into $\cosh^4 t-4\cosh^2 t+6-4\,\mathrm{sech}^2t+\mathrm{sech}^4t$. Removing positive powers leaves $35\log(2U)/8-389/96$ for the integral, and $35/8$ for the boundary factor. Thus $B$ has finite part $9071/1024+L\log(2U)$, $L=-1995/256$.

## The missing tail and a general rule

Write $y=A(U)U^2+B(U)U^{-3}$ with the variation-of-parameters condition $A'U^2+B'U^{-3}=0$. For unit incident normalization, $A(U)-A(\infty)=\int_U^\infty t^{-5}B'(t)\,dt$. Since $B'=c_3U^3+c_1U+L/U+O(U^{-3})$, the growing factor contributes $c_3 U+c_1/(3U)+L/(5U^3)+O(U^{-5})$. Removing the entire growing solution with its running coefficient removes this last term as well. Retaining the actual coefficient at $U^{-3}$ gives instead
$$
\boxed{\frac{7475}{1024}-\frac{1995}{256}\log(2U)}.
$$
The shift $L/5=-1596/1024$ agrees with the review. Even the latter constant depends on the logarithm's reference scale. In the same pure Euler basis $U^\ell,U^{-\ell-1}$, an isolated $L\log U$ in $B$ contributes $L/(2\ell+1)$ through the growing solution by exactly the same integral. Subleading corrections to the homogeneous basis require recomputation.

I withdraw the other constant tables and the assertion of completeness. For $m=0$ the displacement pole at $6M$ lies inside the disk. A fixed-density rule changes the problem and the large-scale power counting. For $m=\pm1$ the vertical response can resonate. Neither has a supplied physical continuation prescription.

## Scope of the conclusion

Partial result for the leading polar quadrupole with m = ±2 only. The axisymmetric radial pole, the m = ±1 vertical resonance, finite-radius matching and exact Love numbers are unresolved.

[Sources and reproduction](README.md)
