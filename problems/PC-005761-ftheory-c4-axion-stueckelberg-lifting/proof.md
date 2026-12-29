# PC-5761 · A D-flat lower bound for total photon coupling and an exact mixed-sector rank test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5761) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11445#issuecomment-8163815084) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e441963fef57f9fc565e3d7b8544dd380b983a9b/problems/PC-005761-ftheory-c4-axion-stueckelberg-lifting)

## Projection bound at a D-flat point

Take the kinetic metric $K>0$ of the $C_4$ axions and a real shift matrix $\Theta$. Use the pure flux D-flat condition $t^T\Theta=0$, with no compensating charged-field expectation values. For a photon coupling covector $q$, take the geometric identity $t^TK^{-1}q=2\mathcal V\tau_{\rm EM}>0$ in the normalizations of this question. In canonical coordinates let $A=K^{1/2}\Theta$, $u=K^{-1/2}q$ and $P$ project orthogonally off the columns of $A$.

The squared coupling summed over a complete orthonormal basis of uneaten directions is
$$
\|Pu\|^2=\min_c\|u-Ac\|^2=q^TK^{-1}q-q^T\Theta(\Theta^TK\Theta)^+\Theta^Tq
\ \ge\ \frac{(2\mathcal V\tau_{\rm EM})^2}{t^TK^{-1}t}.
$$
The superscript $+$ denotes the Moore–Penrose inverse. The vector $K^{-1/2}t$ is orthogonal to every column. Projection onto it alone gives the inequality and equality holds exactly when the residual lies along it. In particular equality is attained at the linear algebra level if the columns span $t^\perp$ before canonical normalization. Even without block diagonality this proof works for a full positive metric $G$, extended charge matrix and covectors $(t,0),(q,0)$, provided the numerator is replaced by their actual inverse-metric pairing squared. Positivity of that pairing needs a separate check for the full metric.

## Mixing and rank

For a block diagonal metric, let $B$ be the canonically normalized auxiliary shifts of $C_2$ and matter phases. The residual norm becomes
$\min_c\{\|u-Ac\|^2+\|Bc\|^2\}$, so the preceding floor persists. The dimension of the image of the pure $C_4$ sector after the combined projection is exactly
$$n_4-\dim A(\ker B)=n_4-\operatorname{rank}\binom{A}{B}+\operatorname{rank}B.$$
Indeed a pure vector $(u,0)$ projects to zero precisely when $u=Ac$ and $Bc=0$. Thus full survival needs $\ker B\subseteq\ker A$, or full column rank of $B$ after removing joint null gauge generators. If $\sigma_{\min}(B)=s>0$ on this reduced space then
$\|u\|\le\|u-Ac\|+\|A\|\|Bc\|/s$
gives the lower fraction $s^2/(s^2+\|A\|^2)$ by Cauchy–Schwarz. Finite rank alone does not imply unattenuated couplings or a light photon-coupled eigenstate.

## A conditional charge budget

Suppose one divisor contributes a column block $M F$ of intersection rank $\rho=\operatorname{rank} M$ with $t^TM\ne0$. Its rank $k$ is at most $\min(\#\mathrm{columns},\rho-1)$ by D-flatness. Assume a primitive flux Gram matrix $S=-F^TMF\succeq0$ of rank $k$ and a positive definite integral symmetric Cartan pairing $C$. For integral $S$, $CS$ is similar to a positive semidefinite matrix. Its $k$ nonzero eigenvalues multiply to a positive integer (a characteristic coefficient in absolute value). Thus $\mathrm{tr}(CS)/2\ge k/2$ by AM–GM. If only $4S$ is integral this argument yields $k/8$. Adding these costs requires additive nonnegative sector contributions and a separately known resolved tadpole budget.

## Corrections to the examples

I withdraw complete decoupling via $K^{-1}q$, which violates D-flatness, and the 0.869–0.997 interval and observational shift inferred using unconstructed $\Theta=q$ at a non-D-flat point. Taylor and Wang, arXiv:1710.11235, give 3786 rather than 3765 for the fourfold Hodge number with 21 extra blowups resolving codimension-two (4,6) loci. The old 2249 calculation omits those resolutions. Its 0.5167 figure used integral fluxes, and 0.4678 was the relaxed, shifted arithmetic. I withdraw both as physical floors pending reconstruction of the resolved geometry, axion basis, quantization and tadpole. The earlier sample costs include about 2.5 at 35 and 2.05–2.10 for Tree at 100. They provide no universal 1.92 cost, asymptotic 0.78 survival, or explicit flux beyond 500.

## Scope of the conclusion

Conditional linear algebra and quantization bounds only. No explicit resolved large-base flux, light-mode spectrum or observational exclusion is claimed.

[Sources and reproduction](README.md)
