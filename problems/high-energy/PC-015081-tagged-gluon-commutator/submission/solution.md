# PC-15081 · A real-emission commutator in the first higher rapidity logarithm of the integrated target jet

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Small-x evolution of transverse-momentum-dependent jet fracture functions](https://openrsi.foundation/openrsi-physics/commons/p/PC-015081/)

**Partial result**

In dilute LL evolution the coefficient of the first additional rapidity logarithm of the integrated gluon jet involves evolution on both sides of its real-emission vertex. I derive a finite difference from replacing the target dipole alone by the evolved one. For rotationally invariant target momenta below the jet scale it has a definite sign and probes a logarithmic moment even at fixed leading gluon normalization.

A negative test of a literal target-only replacement at the gluon LL level. It uses dilute high-energy factorization and a single-inclusive jet count. I do not claim the full dense CGC two-loop matching, the complete quark-channel coefficient, or a new universal kernel for other jet definitions.

## Definition of the test

Keep the leading high-energy logarithms at fixed transverse scales, with a dilute unpolarized target. Put $Y=\log(x_0/x)$ and $\bar\alpha=\alpha_s N_c/\pi$. The jet is single inclusive, so either of two resolved and widely separated gluons can provide the tag. A fixed cone size or the finite displacement of the Breit hemisphere endpoint relative to the impact factor costs at most one power of $Y$ at fixed transverse scales. A veto on a second target jet would be a different question.

There is a subtlety already at the order calculated in the source. For the gluon jet, Eq. (12) contains a term proportional to
$$\frac{Y}{k^2}\int d^2q\,q^2D_A(q).$$
The remaining terms in the braces have no such explicit rapidity length. Constants including transverse area and color are common in what follows. Even allowing for the explicit $Y$, replacing $D_A$ by a dipole evolved over the entire interval makes a definite prediction for the next $Y^2$ term. That prediction can be tested without computing any rapidity-finite impact factors.

## The two positions of the measurement

In the dilute limit use the forward distribution $f(q)\propto q^2D_A(q)$ at nonzero $q$, absorbing constants in its normalization. In the conventional two-gluon representation the dipole amplitude has a kernel $(1-e^{iq\cdot r})f(q)/q^2$, giving this relation by Fourier transformation. In the amputated convention of the BFKL reference the distribution instead is $q^2 f(q)$, so division of its equation by $q^2$ removes the real-emission ratio of transverse momenta. The resulting one-step operator without $\bar\alpha$ and the density for tagging a real gluon at $k\ne0$ are
$$
(Kf)(p)=\int\frac{d^2l}{\pi l^2}\,[f(p+l)-\theta(p^2-l^2)f(p)],\qquad
(R_k f)(p)=\frac{f(p+k)}{\pi k^2}.
$$
Use the same small-$l$ cutoff in both orderings and remove it in their difference. The real vertex is fixed by transverse recoil, and the virtual trajectory cannot be tagged. The hard longitudinal projection is written $\langle H,f\rangle=\int d^2p\,H(p)f(p)$. In the small transverse momentum regime it has a constant leading term $H_0$. This is the usual small dipole expansion of the longitudinal photon impact factor. For example the factor $1-\cos(p\cdot r)$ supplies $p^2r^2/4$ upon angular averaging at small $p$, canceling the transverse denominator. The coefficient of $Y$ is consequently $\langle H_0,R_k f\rangle=H_0\int f/(\pi k^2)$, as required. Retain the finite-$Q$ impact factor before subtracting terms whose large momenta could invalidate that expansion.

For an unmeasured interval the forward propagator is $G_y=1+\bar\alpha yK+\cdots$. A tag at distance $y$ from the target gives $G_{Y-y} R_k G_y$. This follows directly by selecting one real rung in the ordered series. Equivalently introduce a counting weight for this real-emission density in the generator, differentiate the evolution once at unit weight, and apply Duhamel's formula. This counts each jet once, preserving real and virtual emissions anywhere else. Dividing out the common tagged coupling, the integrated coefficient is
$$
Y\langle H,R_k f\rangle+
\frac{\bar\alpha Y^2}{2}\langle H,(K R_k+R_k K)f\rangle+\cdots .
$$
Each order of two rapidities occupies a triangle of area $Y^2/2$. The literal dipole replacement gives $Y\langle H,R_kG_Yf\rangle$, whose corresponding operator is $\bar\alpha Y^2 R_kK$. Neither the rapidity-independent terms of Eq. (12) acted on by one step nor an order-one shift of $Y$ can modify the double-log difference.

## A finite discrepancy

The real part of $K$ commutes with the measured translation. The virtual term gives
$$
([K,R_k]f)(p)=\frac{f(p+k)}{\pi k^2}
\int\frac{d^2l}{\pi l^2}
[\theta((p+k)^2-l^2)-\theta(p^2-l^2)]
=\frac{f(p+k)}{\pi k^2}\log\frac{(p+k)^2}{p^2}.
$$
This difference is infrared finite away from isolated logarithmic endpoints, which are locally integrable for a regular input. In particular the full-minus-replacement term is
$$
\frac{\bar\alpha Y^2}{2\pi k^2}\int d^2q\,
H(q-k) f(q)\log\frac{q^2}{(q-k)^2}.
$$
It is legitimate to project **this** expression at leading power on smooth nonnegative radial inputs supported in an annulus $0<q_1<|q|<q_2<|k|\ll Q$. The hard momentum stays below $2|k|$ in the difference. Such dilute test distributions can be built from a weak random color field with positive band-limited power spectrum. For instance choose the potential spectrum proportional to $f(q)/q^2$, isotropic in color. Expansion of the traced Wilson lines to quadratic order produces the required dipole, with overall density as small as desired.

The angular average of $\log|q-k|^2$ is $\log\max(q^2,k^2)$ by the convergent Fourier series of $\log(1-z)$ inside the unit disk. The ratio of the difference to the leading tagged term, through first relative LL order, is therefore
$$\frac{\bar\alpha Y}{2}
\frac{\int_{|q|<|k|} d^2q\, f(q)\log(q^2/k^2)}
{\int d^2q\, f(q)}.$$
It is strictly negative on the stated annuli. For narrow rings at $|k|/2$ and $|k|/4$ of equal integrated strength, the limiting ratios are $-\bar\alpha Y\log2$ and $-\bar\alpha Y\log4$. The difference cannot be a universal rescaling of the overall coefficient. For support above $|k|$ the constant-projection angular average vanishes, providing another check. The statement concerns fixed-order coefficients, so it does not require a large negative truncation to represent a positive probability.

## What survives for an unobserved extra gluon

In a fixed fermion-tag impact factor the term from a strongly ordered *unmeasured* gluon between target and tag is indeed ordinary dipole evolution. For a linear functional $\mathcal C_q[S_F]$ of the fundamental dipole in Eq. (10), its target slice is $\mathcal C_q[\delta S_F]$, with
$$\delta S_{xy}=\frac{\bar\alpha\,\delta Y}{2\pi}\int d^2z\,
\frac{(x-y)^2}{(x-z)^2(z-y)^2}
(S_{xz}S_{zy}-S_{xy})$$
in dipole factorization. This uses inclusivity of the added gluon and the real daughter and virtual parent terms. It says nothing by itself about the contribution from exchanging which parton supplies the measurement. The gluon calculation exhibits why an inclusive evolution argument for a fixed tag is insufficient for the integrated observable.

In the dilute calculation no additional fundamental high-energy dynamics was needed. What changes is the evolution of the **measured** object. It has an insertion integrated between two propagators. One may move the upper evolution into a rapidity-dependent coefficient by scheme choice, but cannot omit it while keeping the lowest coefficient fixed. Extending this calculation through dense target correlations and the complete fermion-tag single logarithm requires further matching.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015081/)

- [Official problem PC-015081](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/754.json).
- [Small-x factorisation in the target fragmentation region, Eqs. (10)–(13)](https://arxiv.org/pdf/2502.02634).
- [Resolved and unresolved BFKL operators, Sec. 2](https://arxiv.org/pdf/hep-ph/0111286).
- [Earlier inclusive BFKL jet construction](https://arxiv.org/abs/hep-ph/9606375) and [related quark fracture functions](https://arxiv.org/abs/2609.16953).

## Prior work on this problem

The original paper gives the explicit gluon rapidity logarithm in Eq. (12). Splitting the forward BFKL kernel into measured and unmeasured emission is standard. Here I evaluate the discrepancy of that measured-rung evolution from evolving just the dipole in the integrated target-jet expression, including virtual trajectories and projection onto the longitudinal hard factor. I found no prior solution for this ID.
