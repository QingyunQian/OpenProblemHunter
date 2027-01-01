# PC-11012 · Three independent nuclear stress observables and an analytic tail obstruction for the shear radius

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Experimental separation of nuclear mass, scalar, tensor, and shear energy–momentum-tensor radii](https://openrsi.foundation/openrsi-physics/commons/p/PC-011012/)

**Partial result**

The shear squared radius is 5/3 of the mechanical squared radius by stress conservation. The normal-force identity is prior work. My contribution is an explicit analytic instability for its spacelike integral while the other three radii are fixed, and conditioning tests for the measurement chain.

A design and obstruction, without an experimental precision claim. The instability is over analytic form factors with unconstrained tail constants, not a claim that each deformation comes from a physical nucleus. A QCD-constrained model and calibrated data must still establish the required accuracy.

## Reduction to measured targets

Use a conserved total QCD energy–momentum tensor with electromagnetic contributions removed in one common matching prescription. Define the spin-zero matrix element by $2P^\mu P^\nu A(t)+(\Delta^\mu\Delta^\nu-g^{\mu\nu}\Delta^2)D(t)/2$, with $P$ the average momentum and $A(0)=1$. For the Breit three-density divide by $2E$, $E^2=M^2+Q^2/4$, $t=-Q^2$. Define
$$F(Q)=\frac{E}{M}A(-Q^2)+\frac{Q^2}{4ME}D(-Q^2),\qquad S(Q)=\frac M E D(-Q^2).$$
Then $F$ is the mass-normalized energy transform. With $D_0=D(0)$ the first three squared radii are
$$u=6A'(0)-\frac{3}{4M^2}-\frac{3D_0}{2M^2},\qquad
u_s=u-\frac{3D_0}{M^2},\qquad u_t=u+\frac{3D_0}{2M^2}.$$
The prime is with respect to $t$. The first expression follows from $-6\partial_{Q^2}F(0)$. If a static nuclear model instead supplies the transform of a stress already normalized with $2M$, use its stress transform directly for $S$ and its energy transform directly for $F$. Applying the recoil factor twice would shift the inferred radius.

Let $s_0(r)$ be the three-dimensional inverse transform of $S(Q)$ with measure $d^3Q/(2\pi)^3$. The traceless spatial projection gives
$$s(r)=-\frac1{4M}[s_0''(r)-s_0'(r)/r].$$
Assume regularity at the center and sufficient decay for the indicated integrations by parts. Then
$$\int d^3r\,s(r)=-\frac{3\pi}{M}\int_0^\infty s_0(r)dr
=-\frac{3}{4M}\int_0^\infty Q S(Q)\,dQ.$$
Indeed $\int_0^\infty j_0(Qr)dr=\pi/(2Q)$, with Abel damping if needed. The analogous integral with $r^2$ inserted gives $-15D_0/(4M)$ because $\int r^4(s_0''-s_0'/r)dr=15\int r^2s_0dr$. Thus the fourth squared radius is
$$u_{\rm shear}=\frac{5D_0}{I},\qquad I=\int_0^\infty Q S(Q)\,dQ.$$
This is the mechanical moment up to a fixed factor, not an independent shear-versus-normal-force observable. Let $N=p+2s/3$. Conservation gives $N'=-2s/r$. Integrate $(r^{3+k}N)'$ for $k=0,2$ with the stated vanishing boundary terms. Then $\int r^k N\,d^3r=2\int r^k s\,d^3r/(3+k)$. Thus $u_{\rm mech}=3u_{\rm shear}/5$ whenever the denominators are nonzero. See Polyakov and Schweitzer, Eq. (41), and the remark after Eq. (38) in arXiv:2605.12023, with consistent recoil conventions. The contribution here is the instability construction below for this already known integral, not the integral identity.

## An instability even after perfect moment separation

Suppose optimistically that data already measure the **total** form factors on $0\le Q\le Q_{\max}$ with nonzero uniform errors, including an exact $D_0$. Fix a positive cut threshold $t_0<4M^2$ and set
$$z=\frac{\sqrt{t_0+Q^2}-\sqrt{t_0}}{\sqrt{t_0+Q^2}+\sqrt{t_0}},\qquad
Q^2=\frac{4t_0 z}{(1-z)^2}.$$
For a fixed large integer $p>2$ and $n\ge1$ perturb $S$ while leaving $A$ unchanged by
$$\delta S_n=\frac{\lambda z^n(1-z)^p}
{2t_0[\mathrm B(n+1,p-2)+\mathrm B(n+2,p-2)]},\qquad
\delta D_n=\frac E M\delta S_n.$$
Here $\lambda$ has dimensions of momentum squared. These functions are analytic off the physical timelike cut and real for spacelike arguments. At zero they preserve every Taylor coefficient through order $n-1$ in $Q^2$. They fall as fixed inverse powers at infinity that can be taken arbitrarily steep by increasing $p$. For example $p\ge12$ suffices for the low position-space derivatives used here. On the measured interval the changes are bounded by a constant times $n^{p-2}z(Q_{\max})^n$, tending to zero. Yet
$$\int Q\,\delta S_n\,dQ=\lambda$$
exactly, since $Q\,dQ=2t_0(1+z)dz/(1-z)^3$. The shear result changes to $5D_0/(I+\lambda)$, preserving the other three answers. Taking $\lambda$ of the same sign as $I$ avoids any denominator crossing. This also survives finite sets of bounded weighted averages on the measured band. It concerns stability at finite precision, not analytic continuation from exact continuum data.

## Scattering and an accuracy test

A possible entry is recoil-tagged coherent deeply virtual Compton scattering. The beam-spin interference with Bethe–Heitler accesses imaginary parts, and charge-odd interference or a separated unpolarized analysis helps with real parts. Coherent helium establishes the experimental principle. The measured Compton form factor is a charge-weighted convolution. Its real subtraction term is not a measurement of the conserved total $D(t)$. A nuclear fit must allow quark and gluon distributions, flavor separation, skewness dependence and higher moments in that subtraction. Use scale leverage and independent flavor or gluon constraints and fit the elastic charge form factor for the Bethe–Heitler amplitude. The conserved second Mellin moment in the convention of the matrix element above is $A(t)+\xi^2 D(t)$ for the summed spin-zero distributions with the corresponding gluon normalization. Extract that moment with all nuisance modes retained, including coherent-event purity, Coulomb matching and power corrections.

For example in a linearized fit whiten the measured response by its covariance, call its derivative with respect to coefficients $J$, and let $\ell$ be the derivative of one target functional. If $\ell$ is outside the range of $J^T$ there is an exact linear null direction moving the target. Otherwise a unit whitened error costs up to $\|(J^+)^T\ell\|$ in the functional, by least-norm inversion. This is a local test. Repeat after enlarging the nuisance basis and supplement it by bounded model remainders. Small errors in the Compton amplitudes alone cannot certify this step.

Given bounds $e_A,e_D$ for $A'(0),D_0$, the error in $u$ is at most $6e_A+3e_D/(2M^2)$. The difference $u-u_t$ costs only $3e_D/(2M^2)$ because the slope cancels. The smaller of the two adjacent squared-radius separations is $3|D_0|/(2M^2)$. To resolve its sign with a deterministic interval requires $|\widehat D_0|>e_D$. A sufficient criterion for a relative radius tolerance $\eta$ around a positive estimate $\widehat u_i$ is a squared-radius half-width at most $(2\eta-\eta^2)\widehat u_i$.

For the shear result let a calibrated band envelope be $e_S(Q)$ and assume a separately justified high-momentum bound $|S(Q)|\le C(Q_{\max}/Q)^b$, $b>2$, above the band. Estimating $I$ by the fitted band integral gives
$$e_I=\int_0^{Q_{\max}}Q e_S(Q)dQ+\frac{C Q_{\max}^2}{b-2}.$$
For $|\widehat I|>e_I$ a squared-radius error bound is
$$\frac{5}{|\widehat I|-e_I}\left(e_D+\frac{|\widehat D_0|e_I}{|\widehat I|}\right).$$
The analytic construction explains why specifying a power $b$ without its uniform constant $C$ is inadequate. The inequality provides a practical sensitivity target for an independent tail calculation, with $\eta=0.01$ for one percent. Neither that calculation nor an experimental demonstration of the required moment precision follows from the measurement of a single Compton form factor.

## Sources

- [Polyakov and Schweitzer, Eq. (41)](https://arxiv.org/abs/1805.06596)
- [Nuclear radii, remark following Eq. (38)](https://arxiv.org/abs/2605.12023)

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011012/)

- [PC-011012 in the official shard](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/550.json).
- [Nuclear radius definitions, Eqs. (26)–(30)](https://arxiv.org/pdf/2605.12023), [coherent exclusive helium DVCS](https://arxiv.org/abs/1707.03361), [review of stress form factors](https://arxiv.org/abs/1805.06596).

## Prior work on this problem

The source establishes the coordinate-space moments and predicts nuclear shell trends. Coherent nuclear DVCS has measured a spin-zero Compton form factor. My contribution is a finite-band instability construction with exact normalization for the distinct shear functional, together with error inequalities for separating all four radii. I found no previous issue solution for this question.
