# PC-7973 | A curvature-dependent pairing before the scattering-equation integral

There is an affirmative comparison for an integrand prescription. The data used here are **marked**, so the statement is stronger in background order but requires more input than the integrated gluon S matrix at a single profile. It applies to the on-shell coherent-state option in the question.

## Set-up and data retained

Take flat asymptotic scattering data, for example a nonzero smooth incoming positive-helicity packet supported away from zero frequency in two small nonparallel angular caps, with outgoing coherent label zero. Use complex in-out classical solutions (positive frequency incoming data and the conjugate negative frequency outgoing data specified), vacuum-normalized connected trees and the same Feynman Green function for the particular solutions in both constructions. This is an asymptotically free radiative background in perturbation theory, not a finite null slab with exact compact support. Work as a formal series in the packet strength. Equivalently first use separately marked on-shell waves and then smear. Use generic momenta, keeping the amplitudes meromorphic until smearing, with the usual common boundary value at poles. No assertion of convergence for large real fields is needed.

On the gauge side use a colored coherent profile with the given scalar mode coefficients and vector polarizations $e_a$. Keep color labels until doing the color replacement. On the metric side keep the scalar coefficient **once** and use $e_a\otimes e_a$ with $e_a^2=e_a\cdot k_a=0$. This fixes pure graviton data and the linearized curvature is nonzero for a transverse physical packet. Pair the probe polarizations in the same way to make external gravitons. Take $n\ge4$ hard legs $G$ and $m$ background legs $B$. Strip couplings, momentum delta functions and external packet coefficients before pairing. Restore a single common delta function, a single packet product, $1/m!$ and $(\kappa/2)^{n+m-2}$ in the standard stripped gravity convention.

Compute the gluon response on the fixed Einstein background. In a trace ordering $\alpha$ of the $n$ probes, retain its CHY integrand **at each marked order before integration**, in the single-trace representative below. To see why this is a curved gluon calculation, expand the classical vacuum metric with the given free radiation and insert it in the Yang–Mills action. Each insertion attaches a pure gravitational rooted tree, with all attachments at the same YM vertex included by the metric Taylor expansion. Conversely in a connected EYM tree at order $g^{n-2}\kappa^m$ the gluon lines must form one connected tree. A gluon forest of $c$ components would carry $g^{n-2c}$ by counting gluon valences. Each remaining graviton branch can meet that tree only once, or it makes a loop. These are precisely the fixed-background diagrams including distortion of the external lines. This excludes backreaction exchanges linking two distinct gluon traces. The factorials agree by partitioning the marked labels among the rooted trees.

## Rule

With punctures $\sigma_i$, denote the Parke–Taylor cycle by $C_\alpha=\prod_j(\sigma_{\alpha_j}-\sigma_{\alpha_{j+1}})^{-1}$. Define
$$
D_B=\operatorname{Pf}\begin{pmatrix} A_B&-C_B^T\\ C_B&B_B\end{pmatrix}
$$
where off-diagonal entries are respectively $k_a\cdot k_b/\sigma_{ab}, e_a\cdot k_b/\sigma_{ab}, e_a\cdot e_b/\sigma_{ab}$ for $a,b\in B$, in the order $A,C,B$. The $A,B$ diagonals vanish and **$C_{aa}=-\sum_{j\in B\cup G,\ j\ne a}e_a\cdot k_j/\sigma_{aj}$**, including probes. Set $D_\varnothing=1$. Choose Pfaffian and overall phases consistently with the stripped CHY single-trace formula. The inputs $I_\alpha,\widetilde I_\beta$ are two such curved gluon integrands on the same marked metric, with independent choices of probe vectors. Use one set of $n+m$ punctures and one scattering-equation measure $d\mu_{n+m}$. Pair by
$$
\mathcal P_B=\int d\mu_{n+m}\,
  \frac{ I_\alpha\,\widetilde I_\beta }
       {C_\alpha C_\beta D_B^2}.
$$
The curvature correction relative to removing just the two trace cycles is multiplication by $D_B^{-2}$ **at matched marks**. Do not convolve the orders of the two series. This is a nonlocal momentum-space correction depending on the asymptotic radiative data of the metric. In transverse gauge these data can equally be read from the linearized radiation curvature by division by the nonzero frequency squared. Under a background gauge shift $e_a\mapsto e_a+c k_a$ the relevant Pfaffian row operation holds on the scattering equations. The final pairing is independent of these gauge representatives.

Division means exact symbolic cancellation in this representative before restricting to helicities or roots. For example, already at one mark, for four probes,
$$
\mathcal P_{\{5\}}=\int d\mu_5\,
\frac{I_{1234}\widetilde I_{1324}}
{C_{1234}C_{1324}(\sum_{j=1}^4 e_5\cdot k_j/\sigma_{5j})^2}.
$$
The naive product carries two unwanted copies of this puncture-dependent square root factor. At higher orders the background-background contractions in the Pfaffian prevent treating the marks as independent one-leg corrections. The symbolic polynomial $D_B$ is nonzero before specialization (the all-diagonal product contains the monomial choosing probe 1 in every row). At zeros the **quotient after cancellation** defines the rule. Numerically dividing two evaluated zeros would be ill-defined.

## Equality

Use the [single-trace EYM formula](https://arxiv.org/abs/1409.8256) in the convention $I_\alpha=C_\alpha D_B\,\operatorname{Pf}'\Psi_{G\cup B}$, with the remaining polarization slot of each mark in the full matrix. The second input has the same $D_B$. Cancellation leaves exactly the product of the two full reduced Pfaffians. This proves both removability and independence of the chosen cycles. By the [tree scattering equations](https://arxiv.org/abs/1307.2199) this product is also the color-to-kinematics replacement on the all-gluon tree with the $m$ marked gluons. That replacement order by order with unchanged profiles is the perturbative [coherent gauge-background map](https://arxiv.org/abs/2505.16852). Extra dilaton and two-form modes do not change pure external graviton trees in Einstein frame, since every vertex involving these fields has at least two such legs and a finite internal subgraph of minimum degree two would contain a loop. Equality holds before smearing, hence coefficientwise wherever the same packet limit exists.

This construction uses the known EYM and gravity representations as identities in the proof. Its input does not require gravitational probe amplitudes or their differences from gluon squares. Changing the integrand by a term whose integral vanishes need not preserve this operation. It neither defines a product on integrated numbers nor repairs the local sandwich-wave square of [the plane-wave comparison](https://arxiv.org/abs/1706.08925) by fiat.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
