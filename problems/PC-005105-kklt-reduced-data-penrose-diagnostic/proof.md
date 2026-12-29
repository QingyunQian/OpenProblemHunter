# PC-5105 · Finite-uplift obstruction for a shifted vacuum on a fixed BPS path

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5105) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11055#issuecomment-8160117386) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-005105-kklt-reduced-data-penrose-diagnostic)

## A comparison that does not differentiate at the far vacuum

Consider a fixed unit-speed path $s\in[0,b]$ with
$V_0=2P_0'^2-3P_0^2$, $P_0>0$, $P_0'(0)=P_0'(b)=0$ and $P_0'>0$ inside.
Take $V_Z=V_0+ZU$ with $U>0$, $(U/P_0)'\le0$, $Z>0$ and
$B=\sqrt{P_0^2-ZU/3}>0$. Assume the functions are smooth.
Suppose there is an interior shifted starting vacuum $a$ with $V_Z(a)<0$ and require $P(a)=\sqrt{-V_Z(a)/3}$.

**Proposition.** No absolutely continuous real branch from this datum can reach $b$ while satisfying
$2P'^2\le V_Z+3P^2$ almost everywhere. This includes the maximal increasing branch. In fact any point $s$ reached with $P_0'(s)^2<3B_{\min}D/2$ is impossible, where
$D=B(a)-P(a)$ and $B_{\min}=\min_{[a,b]}B$.

Indeed $B(a)^2-P(a)^2=2P_0'(a)^2/3>0$. On the interior,
$$B(B'-P_0')=\frac{ZU P_0'}{3(P_0+B)}-\frac{ZU'}6
\ \ge\ \frac{ZU P_0'(P_0-B)}{6P_0(P_0+B)}>0.$$
As long as $|P|<B$, one has $|P'|\le P_0'$ almost everywhere. Integrating up to any first contact shows that $B-|P|$ stays at least $D>0$, contradicting contact. The radicand must be nonnegative everywhere by continuity, yet
$$V_Z+3P^2=2P_0'^2-3(B-|P|)(B+|P|)\le 2P_0'^2-3DB_{\min}.$$
This excludes a whole terminal interval. If $|P_0''|\le L$, its width is at least $\min(b-a,\sqrt{3DB_{\min}/2}/L)$ with the equality boundary left open.

If $V_0''(0)>0$ and $U'(0)<0$, the implicit function theorem gives
$a=-ZU'(0)/V_0''(0)+O(Z^2)>0$ for small $Z$. A critical point of the restricted potential must separately be a physical vacuum to use this interpretation. An explicit one-field case is
$P_0=1+3s^2-2s^3$, $U=2-s$, $b=1$. The curvature at zero is 108. Exact root counts in the check certify the assumptions also at $Z=1/10$.

## Corrections

The old endpoint formula divided by a vanishing integrating factor. The comparison uses a finite positive deficit and requires the shifted vacuum to lie on the specified path. I withdraw Theorem 0 in its stated generality. On a manifold of diameter at most the prescribed core radius there is no exterior left to modify. The old construction also fails once the quadratic core already meets the depth safety criterion. The published data for 4i and 4j do not fix their masses and jets. I withdraw their asserted equality of local data, the region-wide conclusions from isolated scans of Fig. 5(b), and the ten channel bounds based on pairwise depths in place of a global depth. None of those tests enters this proposition.

## Scope of the conclusion

This addresses the one-dimensional superpotential test under the stated path and shift assumptions. A failure of this test by itself does not establish a Penrose violation, a landscape-wide classification or the existence of such a path in a given compactification.

[Sources and reproduction](README.md)
