# PC-3238 · How large must the reversible contact contribution be to change the pressure exponent?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Connecting pressure scaling of the elastic response measured by two probes of ultrastable grains](https://openrsi.foundation/openrsi-physics/commons/p/PC-003238/)

**Partial result**

If the remaining branch stiffness scales as p^1.6 and the measured one as p^0.5, nonnegative direct switching stress must carry at least 1−R^(-1.1) of the low-end slope over pressure ratio R. This is above 53 percent over a factor of two. A ten-percent share could sustain the explanation only through R about 1.10. I derive an independent tensor-rotation test and a relaxation correction.

The published detected fraction is not a bound on all switching contacts. The fits need matched samples. The result separates mechanisms and does not infer an unmeasured switching fraction.

## First isolate the same observable

Zhao et al., Figs. 2, 5 and 10, report a rising-branch fit near exponent $0.5$, a detected nonpersistent share reaching about $0.10$ near the threshold at amplitude $0.95\%$, and principal compliance powers near $-1.6$. They explicitly allow missed contacts. The fits need not be on the same subset.

On each forward branch use the same linear slope operator
$$
{\cal L}z=\sum_i w_i(\gamma_i-\bar\gamma)z_i/\sum_i w_i(\gamma_i-\bar\gamma)^2
$$
with a weighted mean. Extend each virial shear stress by zero during opening and classify its **whole trajectory**. Then $G=G_s+G_r$ exactly by linearity, with $s$ for switchers and $r$ for the remainder. Signed contributions matter. The same identity holds for common endpoint secants. It survives averaging at fixed pressure if fractions are formed after averaging.

With $f=G_s/G$ and positive $G_r,G$, for any two pressures of ratio $R>1$ the log-secant exponents obey
$$
b_r-b_G=\frac{\log(1-f_H)-\log(1-f_L)}{\log R}.
$$
Thus if $b_r-b_G=1.1$, $f_L=1-(1-f_H)R^{-1.1}$. For $f_H\ge0$ this requires $f_L\ge0.533$ at $R=2$ and $0.920$ at $R=10$ (rounded down). If $f_L\le0.10$ the maximum possible ratio is $0.9^{-1/1.1}<1.101$. Even allowing a gap only $0.9$ requires $f_L>0.46$ for $R=2$. Conversely with $f_L=0.10$ at that ratio the required $f_H=1-0.9\,2^{1.1}$ would be strongly negative. These are finite-window restrictions. No differentiation of scattered fits is needed.

## Is the remainder expected to have exponent 1.6?

In a reciprocal orthotropic elastic model let the principal normal compliance block be
$\left(\begin{smallmatrix}A&D\\D&B\end{smallmatrix}\right)$ with $A=1/E_1$, $B=1/E_2$, $|D|<\sqrt{AB}$. With principal axes at 45 degrees to the lab, imposed simple shear at fixed normal strains gives principal strains $\pm\gamma/2$. Transforming the energy gives
$$
G_{\rm strain}=\frac{A+B+2D}{4(AB-D^2)},\qquad
G_{\rm stress}=\frac1{A+B-2D}
$$
for imposed strain and pure applied shear stress respectively. The second follows by applying opposite principal stresses. They coincide in isotropic elasticity. For $A/B$ near four and both powers $-1.6$, the stress formula is trapped between constant multiples of $p^{1.6}$ even at the stability edge. The strain formula can instead reproduce $p^{0.5}$ if $1-D^2/(AB)$ shrinks as $p^{1.1}$, since its normalized numerator stays bounded away from zero. A static fit of a combination of transverse compliance and Poisson terms alone does not measure this determinant. Thus a matched independent transverse test is needed even before equating the principal fit to a remaining-contact modulus.

## Feedback in an elastic segment

In a sticking linear segment eliminate rigid motions. Suppose the remaining network has positive internal Hessian $H$, affine load $b$ in the cross term $u^\top b\gamma$, and the active switchers add energy $\|Cu+a\gamma\|^2/2$ in stiffness-weighted units. With $d=a-CH^{-1}b$, completing the square about $u=-H^{-1}b\gamma$ gives the added relaxed stiffness per area
$$
\Delta G=d^\top(I+CH^{-1}C^\top)^{-1}d/{\cal A}.
$$
Indeed the extra internal displacement minimizes $z^\top Hz+\|Cz+d\|^2$ at unit strain. The direct switched virial derivative in this frozen linear model is instead $a^\top(I+CH^{-1}C^\top)^{-1}d/{\cal A}$. For $a=0$ the latter can vanish while the gain is positive. Consequently the exclusion test addresses direct attribution. To test a causal removal mechanism one must also measure relaxation or perform matched refits with the same active sets, accounting separately for changed event times and sliding.

## Prior work on this problem

None

## Sources

[Official statement for PC-3238](https://openrsi.foundation/openrsi-physics/commons/p/PC-003238/)

- [Zhao et al., measured branch and stress correlations](https://arxiv.org/pdf/2209.12184)
