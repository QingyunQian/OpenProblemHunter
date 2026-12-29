# The one-caloron determinant at real quark chemical potential

Qingyun Qian

## Result

For the charge-one trivial-holonomy background in [PC-003735](https://openrsi.foundation/openrsi-physics/commons/p/PC-003735/), in the common chiral Pauli–Villars convention detailed below, I obtain
\[
 \boxed{\displaystyle
 \left[
 \frac{\det' D_A(\mu)/\det D_0(\mu)}
      {\det' D_A(0)/\det D_0(0)}
 \right]^{N_f}=\exp(-N_f\rho^2\mu^2).}
\]
This is at every \(T>0,\rho>0\) and every finite real quark \(\mu\). There is **no residual dependence on \(\rho T\)** in this relative factor. The screening expression happens to be exact here. This is a statement about the prime, at one loop. Zero-mode insertions, the absolute weight at \(\mu=0\), interactions, massive quarks and nontrivial holonomy are outside it.

The key published input is the fundamental-representation variation **before summing** thermal images. The extra issue is that weighting that massless series by a real fugacity gives a divergent series. I handle this by an infinite-volume regulated determinant holomorphic on domains exhausting a strip, with an explicit heavy-field remainder. In particular the calculation does not continue a truncated sum of windings to large real chemical potential.

## 1. Reduction and imaginary chemical potential

Write \(\beta=1/T,\ \lambda=\pi\rho T\). The SU(3) fundamental restricts to a doublet and a free singlet for this embedded SU(2) caloron. The singlet cancels. Use anti-Hermitian gauge potentials and write
\[
 L_A(\mu)=-(\partial+A-\mu\,d\tau)^2
\]
on the antiperiodic doublet with the usual removable-core condition. Self-duality identifies one Weyl block of \(-D_A^2\) with \(L_A\otimes I_2\), since the spin curvature in that chirality vanishes. The constant shift adds no curvature. The nonzero blocks pair by the Weyl maps. Equivalently in the small Dirac mass convention, eliminating one Weyl component gives the determinant of \(L_A+m^2\) twice and an index factor \(m\) for charge one. Use this chiral regulation for the free and interacting determinants, removing the index factor. Regulator powers associated with the index cancel between the two chemical potentials. Thus one Dirac flavor contributes **twice** the scalar log relative determinant. No conjugation of \(\mu\) occurs in the two Weyl maps. Squaring singular values at real \(\mu\) would implement a different prescription. In §3 we also establish invertibility of the scalar block along the full real axis.

At \(\mu=i\nu\), undo the shift at the expense of twist \(\alpha=1/2-\beta\nu/(2\pi)\) modulo 1. The other sign gives the same answer by pairing images. Let \(w_n\), \(n\ne0\), be the scalar log determinant coefficient of the image at displacement \(n\beta\), with the free term subtracted. Precisely, for heat kernels on the time cover, integrating \(x\) over one period and all of space, put
\[
 b_n(s)=\int dx\,\mathrm{tr}_c(K_0(s;x,x_n)-K_A(s;x,x_n)),
 \qquad w_n=\int_0^\infty b_n(s)\frac{ds}{s}.
\]
Here the kernels are at zero chemical potential and \(x_n=x+n\beta e_4\). The sign uses \(\log\det L=-\int\mathrm{Tr}\,e^{-sL}\,ds/s\) in differences.

Use [Korthals Altes and Sastre](https://arxiv.org/pdf/1406.6911), Eqs. (10)–(14), (59), (62), (73)–(76) and Table I. Their fixed-image variation is the derivative of \(w_n\) (the variation of the log is the inverse Green kernel paired with \(\partial_\lambda L\)). At \(R=1/2\), the bulk coefficient vanishes and the symmetric remainder \(F_{RS}\) vanishes. Their surface contribution (74), with \(c_\lambda=2/\lambda\) and \(2R=1\), gives
\[
 \partial_\lambda w_n=\frac{2\lambda}{\pi^2 n^2},
 \qquad w_n=\frac{\lambda^2}{\pi^2 n^2}.
\]
The zero integration constant also follows from the bound in §2. This step uses the **fundamental** result, not the adjoint twisted-gluino bulk function. As a normalization check, summing with phases \(1,(-1)^n\) gives respectively \(\lambda^2/3,-\lambda^2/6\), their Eq. (34) without the common zero image.

For \(|\nu|<\pi T\), the scalar log change from the antiperiodic reference therefore equals
\[
 \sum_{n\ne0}\big(e^{2\pi i n\alpha}-(-1)^n\big) w_n
 =2\lambda^2[B_2(\alpha)-B_2(1/2)]
 =\rho^2\nu^2/2,\qquad B_2(a)=a^2-a+1/6. \tag{1}
\]
The zero image drops out identically. Equation (1) is a unitary-twist calculation only.

## 2. Bounds on the noncompact cylinder

Here are details ensuring that the continuation uses the same infinite-volume determinant. They also give bounds at the small-instanton endpoint in (1).

In the periodic singular gauge of Eqs. (15)–(18) of the cited paper, \(A\) is a fixed antisymmetric 't Hooft tensor times \(\partial\log\Pi\), is divergence-free, and
\(\|A\|_{L^2(\text{one cell})}^2\le C\rho^2\). Indeed
\(-\Delta\log\Pi=|\nabla\log\Pi|^2\) off the core, whose small-sphere flux vanishes. The spatial flux from \(\Pi=1+\pi\rho^2/(\beta r)+o(1/r)\) gives \(4\pi^2\rho^2\) for the integral of the squared log gradient.

For an arbitrary displacement \(z\) on the cover, let \(U\) be unitary parallel transport around the open Brownian bridge from \(x\) to \(x+z\) of duration \(s\), with generator \(\Delta\). Then
\[
 \int dx\,\mathbb E\|U-I\|_{\rm HS}^2
 \le C(s+|z|^2)\|A\|_2^2 . \tag{2}
\]
To see this, write the stochastic parallel transport equation in Itô form. The martingale has integrated mean square at most \(C s\|A\|_2^2\) by isometry and translation of the bridge with \(x\). The bridge drift at time \(v\) has rms at most \(|z|/s+C/\sqrt{s-v}\). In the product with \(A(X_v)\), integrate over \(x\) first for each fixed bridge increment. Periodicity makes the resulting squared gauge norm exactly \(\|A\|_2^2\). Minkowski's inequality therefore bounds this drift integral in joint \(L^2\) by \(C(|z|+\sqrt s)\|A\|_2\). The remaining Itô drift is quadratic in \(A\), since its divergence vanishes. Its joint \(L^1\) norm is bounded by \(Cs\|A\|_2^2\). These estimates suffice because \(Y=U-I\) is bounded. If \(Y=M+D\), then \(|Y|^2\le |Y|^2/2+|M|^2/2+C|D|\), taking the quadratic drift for \(D\). One can localize off the isolated gauge singularities before these estimates and then remove the localization, since almost every finite bridge misses all those points. This is the heat kernel for the smooth connection in the corresponding trivialization.

By covariant Feynman–Kac the kernel is the free Gaussian times expected parallel transport (up to inversion). For SU(2) the trace is real and \(\mathrm{tr}(I-U)=\|I-U\|_{\rm HS}^2/2\). Thus with \(G_s(z)=(4\pi s)^{-2}e^{-|z|^2/(4s)}\),
\[
 0\le b_n(s)\le C\rho^2(s+n^2\beta^2)G_s(n\beta e_4).
\]
Its \(ds/s\) integral for \(n\ne0\) is at most \(C\rho^2/(n\beta)^2\). This controls all unitary-twist differences absolutely, independently of their phases.

## 3. A holomorphic regulator for arbitrary finite real chemical potential

Choose \(M>0\) of dimension mass squared. Put \(\omega=e^{2\pi i/3}\) and use the ultraviolet factor
\[
 1-F(L)=1-\frac{M^3}{(L+M)^3}
 =\frac{L[L+M(1-\omega)][L+M(1-\bar\omega)]}{(L+M)^3}.
 \tag{3}
\]
This Pauli–Villars combination has a conjugate pair of heavy shifts and cancels the first two powers in the large-\(L\) expansion of the log. Define \(F_A=F(L_A(\mu)), F_0=F(L_0(\mu))\), and work in the connected rectangle
\[
 |\Im\mu|<\pi T,\qquad |\Re\mu|<\sqrt M/4 .
\]
All massive shifts in (3) give invertible operators by accretivity, since \(\Re L_A(\mu)\ge-(\Re\mu)^2\) in form sense. The free antiperiodic symbol is
\(\mathbf p^2+((2j+1)\pi T+i\mu)^2\), nonzero with bounded inverse on compact subsets of the rectangle. Consequently \(I-F_0\) is invertible. Define
\[
 K=(F_0-F_A)(I-F_0)^{-1},\qquad
 D_M(\mu)=\det{}_2(I+K)\exp\{\tau(K)\}.
\]
Here \(\det_2\) is the Hilbert–Schmidt determinant with the linear term removed, and \(\tau\) integrates the color trace on the diagonal. This is the relative determinant of (3) with the first trace put back, using the same gauge at both chemical potentials. Equivalently compress \(K\) by spatial cutoffs expanding to infinity and take ordinary determinants. On bounded regions the order \(-6\) smoothing suffices for trace class in four dimensions (use smooth gauges separately for the two kernels). For the factor containing an extra free smoothing convolution the same follows by a product of two Hilbert–Schmidt operators with cutoff. The convergence is in Hilbert–Schmidt norm for the subtracted determinant and in the integrated diagonal for the first term.

Here are explicit checks of holomorphy and convergence. In the integral for \(F_A\) the cover heat kernel is multiplied by \(M^3 s^2e^{-Ms}/2\), summed over antiperiodic images with the flat-connection factor of modulus at most \(e^{|\Re\mu|\,|z_4|}\), where \(z\) is the full displacement. By (2) and Jensen, for fixed \(z\) the difference of cover heat kernels has \(L_x^2\) norm bounded by
\(C\rho (\sqrt s+|z|)G_s(z)\). Its color trace has \(L_x^1\) norm bounded by \(C\rho^2(s+|z|^2)G_s(z)\), by the same SU(2) trace identity. The weighted heat integrals of these bounds are bounded near \(z=0\) and exponentially decreasing in \(|z|\). Indeed retain half of the Gaussian and half of \(e^{-Ms}\) to absorb the linear exponential by \(Ms/2+|z|^2/(8s)\ge\sqrt M |z|/2\). Thus \(F_A-F_0\) is Hilbert–Schmidt and the traced kernel is integrable in \(x\) uniformly with exponential displacement decay. The free convolution \((I-F_0)^{-1}-I\) is color scalar with bounded kernel, by its order \(-6\) absolutely integrable Fourier multiplier including the frequency sum. This proves absolute convergence of \(\tau(K)\). The estimates hold locally uniformly, hence \(D_M\) is holomorphic, without assuming absence of interacting zeros.

For imaginary \(\mu\) inside the rectangle, both \(L\)'s are strictly positive with a gap. For the interacting operator the free positive essential threshold is unchanged by the decaying connection and smooth compact core (local Rellich compactness and exterior comparison), and a zero mode would be covariantly constant and square integrable. Thus both \(F\)'s have norm below one. Expand the log of (3) in powers of \(F\). To specify why this is legitimate for the relative trace, first replace \(F\) by \(uF\) with \(|u|\) small. In the determinant expansion the linear-in-\(F_A-F_0\) terms equal the diagonal trace with only free convolution factors, cyclic by the above integrability. All terms with two or more differences are trace class and cyclic by the ideal inequalities. The ordinary log quotient power-series identity thus gives
\[
 \log D_M=\sum_{k\ge1}\frac{1}{k}\tau(F_0^k-F_A^k)
\]
at \(u=1\), with \(u^k\) inserted before setting \(u=1\). For clarity, continuation to 1 is justified directly by the heat representation of these coefficients. Summing the absolute heat weights at \(|u|=1\) gives
\[
 \Theta_M(s)=3e^{-Ms}\sum_{k\ge1}\frac{(Ms)^{3k}}{(3k)!}
 =1+e^{-M(1-\omega)s}+e^{-M(1-\bar\omega)s}-3e^{-Ms}.
\]
It is bounded, nonnegative and \(O(s^3)\) at zero for fixed \(M\). The bound in §2 controls all nonzero images and also the zero image with this weight (\(b_0(s)\le C\rho^2/s\)). Hence the series is absolutely convergent through 1, and the exponentiated identity extends there by continuity.

It follows from (1) that on the imaginary axis the regulated ratio equals
\[
 \frac{D_M(\mu)}{D_M(0)}
 =\exp\{-\rho^2\mu^2/2 + H_M(\mu)\},
\quad
 H_M(\mu)=\sum_{n\ne0}(-1)^n(e^{-n\beta\mu}-1)
 \int_0^\infty b_n(s)(\Theta_M(s)-1)\frac{ds}{s}.
\]
Crucially **only the heavy remainder** has been left as a fugacity series. It is holomorphic throughout the rectangle. Indeed \(|\Theta_M-1|\le5e^{-Ms}\) and
\(Ms+(n\beta)^2/(8s)\ge |n|\beta\sqrt{M/2}\).
The remaining half Gaussian yields the majorant
\[
 |H_M(\mu)|\le C\rho^2\sum_{n\ne0}
 \frac{e^{-|n|\beta(\sqrt{M/2}-|\Re\mu|)}}{n^2\beta^2}.
\]
Both sides of the regulated ratio identity are now holomorphic throughout the rectangle, so equality follows by the identity theorem. Its right side never vanishes. The Fredholm determinant criterion and (3) imply invertibility of \(L_A(\mu)\) there, excluding accidental extra zeros. Taking \(M\to\infty\) at fixed finite \(\mu,T\) removes the heavy remainder locally uniformly. This proves the scalar answer directly in infinite spatial volume. Finally apply the spin and flavor multiplicities of §1.

## Relation to earlier results

[The motivating paper, Appendix I](https://arxiv.org/pdf/1910.14052) uses a screening estimate for the size distribution. The nonzero-image surface reduction is due to earlier thermal determinant work as detailed in §1. [Topological zero modes at nonzero chemical potential](https://arxiv.org/abs/1305.1241) studies the separately inserted modes. The calculation here establishes the full real-\(\mu\) relative **nonzero-mode** factor, with a regulator argument controlling the infinite-volume continuation beyond the convergence range of the original image expansion.
