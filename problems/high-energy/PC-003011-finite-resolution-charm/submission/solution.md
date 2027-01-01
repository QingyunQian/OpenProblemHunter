# PC-3011 · A finite-resolution light-front charm prior with one-loop operator conversion and cross-current tests

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Rigorous QCD factorization mapping between light-front intrinsic-charm models and leading-twist fitted charm PDFs](https://openrsi.foundation/openrsi-physics/commons/p/PC-003011/)

**Full solution**

For an explicitly completed five-parton light-front model I give a one-loop convolution into the four-flavor MS-bar charm operator. A finite transverse-resolution gluon cloud is removed before adding the scheme's perturbative charm. The conversion of a pre-existing charm leg survives at threshold. The model gives closed Mellin constraints and a common moment estimator for independent massive hard observables, with higher-twist residuals separated by scale dependence.

The gauge-invariant finite scheme and the model's boundary condition are specified assumptions. The overlap alone cannot fix either one. This is a leading-twist matching through one loop, with no extraction of a numerical intrinsic probability and no assertion that a finite set of measurements uniquely separates arbitrary unknown power terms.

## What is assumed and what is matched

A low-resolution wave function does not determine the finite renormalization of a twist-two operator. I specify a model including that convention. The matching is through one loop, retaining terms of order $\alpha_s$ times the intrinsic component even if the latter is small. Use $m=m_c$ in the pole convention at this order, $a_s=\alpha_s/(2\pi)$, and scales $L=m$, $\mu_0$ of order $m$ (take $\mu_0=m$ for the explicit threshold check). Fixed-order expressions have $O(a_s^2)$ uncertainties.

The target is the unpolarized four-flavor $\overline{\rm MS}$ distribution. With $n$ lightlike, $P\cdot n=1$, it is the spin average of
$$c^{(4)}(x,\mu)=\int\frac{d\xi}{4\pi}e^{-ix\xi}
\langle P|\bar c(\xi n)\slashed n\,W(\xi n,0)c(0)|P\rangle_{\overline{\rm MS},\mu}.$$
The straight fundamental Wilson line is essential. Negative $x$ gives minus the antiquark density at $-x$. Convolutions below use $\int_x^1 dz\,A(z)B(x/z)/z$.

## A five-body input

Use the heavy-mass BHPS energy-denominator model for $uudc\bar c$ with equal heavy masses and negligible spectator masses and target mass in that denominator. Take the transverse wave function to be normalized with support inside the chosen resolution (one may use constant modulus on $\sum k_{\perp i}^2<L^2$ with $\sum k_{\perp i}=0$ in the independent transverse measure). Choose a normalized color-singlet, unpolarized spin sum with the proton's quantum numbers, antisymmetrizing the identical light quarks. Use the longitudinal probability measure $\prod_i dx_i\,\delta(1-\sum x_i)$ times $(x_c x_{\bar c}/(x_c+x_{\bar c}))^2$, normalized to probability $P_5$. This defines a model, not a solution for a QCD wave function. One may take the light pair in the usual antisymmetric color state with symmetric spin and momentum and the heavy pair in a singlet.

After integrating the light spectators their volume is $(1-x_c-x_{\bar c})^2/2$. Set $u=x_c+x_{\bar c}$, $v=x_c/u$. The Jacobian $u$ shows that $u,v$ have independent Beta$(4,3)$ and Beta$(3,3)$ distributions. The unit-normalized one-body marginal $B$ of $uv$ has moments
$$B_N=\int x^{N-1}B(x)dx
=\frac{{\rm B}(N+3,3){\rm B}(N+2,3)}{{\rm B}(4,3){\rm B}(3,3)}.$$
In particular $B_1=1$, $B_2=2/7$. Its charge-conjugate marginal is identical. Thus the five-body sector carries combined charm momentum $4P_5/7$ before operator conversion, not $P_5$.

## Completing the resolution convention

Use as an intermediate basis $f^{(3)}$ the decoupling-scheme twist-two operators with independent, non-evolving heavy input, in the convention of the quoted fitted-heavy-quark matching calculation. Keep light evolution in this basis. At $\mu_0$ the standard one-loop conversion is $f^{(4)}=(1+a_s K)f^{(3)}$. The entries needed here are
$$K_{cg}=T_R A(z)\log(\mu_0^2/m^2),\quad
K_{cc}=C_F\left[\frac{1+z^2}{1-z}\left(\log\frac{\mu_0^2}{m^2(1-z)^2}-1\right)\right]_+,\quad A(z)=z^2+(1-z)^2.$$
Use $T_R=1/2,C_F=4/3$ and the same entries for anticharm. Plus acts on the entire bracket, subtracting the test function at one. The remaining heavy-induced entries are $K_{gc}(z)=K_{cc}^{\rm real}(1-z)$ and its antiparticle analogue, and $K_{gg}=-(2T_R/3)\log(\mu_0^2/m^2)\delta(1-z)$. Light rows are unchanged at this order. These are full matching operators in this convention, in particular including the finite part of the heavy leg.

Define the finite light-front scheme by $f^{L}=(1+a_s U)f^{(3)}$ at the common reference scale. The finite terms defining it are the following transverse-resolution kernels, where $t=k_\perp^2$:
$$U_{cg}=T_R\int_0^{L^2}\frac{A(z)t+m^2}{(t+m^2)^2}\,dt
=T_R\left[A(z)\log(1+L^2/m^2)+2z(1-z)\frac{L^2}{L^2+m^2}\right],$$
$$U_{cc}=C_F\left[\int_0^{L^2}
\frac{[(1+z^2)/(1-z)]t+m^2(1-z)^3}{[t+m^2(1-z)^2]^2}\,dt\right]_+.$$
These are the spin-summed tree light-front splitting shapes in four dimensions. The first has helicity-preserving weight $A(z)$ and the mass-flip term, and the second uses relative transverse momentum of a heavy quark retaining $z$. Equivalently take the displayed integrals as the definition of the finite scheme. For $d=m^2(1-z)^2$, the two primitives for the latter are $\log(1+L^2/d)-L^2/(L^2+d)$ and $L^2/[d(L^2+d)]$. Complete it with $U_{gc}(z)=U_{cc}^{\rm real}(1-z)$, the reflected antiquark entries, and $U_{gg}=-2U_{cg,2}\delta(1-z)$. All other entries vanish. The plus term preserves heavy valence number, and the second moment of each column sums to zero, including the two daughters of a gluon. The same checks apply to $K$.

This defines a gauge-invariant twist-two basis by a finite linear combination of gauge-invariant operators. More directly, $f^L=[1+a_s(U-K)]f^{(4)}$. No claim about the gauge invariance of an unrestricted transverse cutoff on a proton state is needed. The low-resolution model assumption is that the **total** charm expectation value in this convention is
$$c^L=\bar c^L=P_5 B+a_s U_{cg}\otimes g^L.$$
The first term is the input overlap inclusive of unresolved dressing on its own leg in the chosen convention. The second is a separate perturbative pair cloud, produced by one resolved splitting below $L$. This prescription and the assumed absence of other independent heavy components are the phenomenological content. The parton sum rules are imposed on the full input. For example the light sector mixed with weight $1-P_5$ can be any normalized charmless baseline and the five-body sector supplies its own three spectator marginals. From the resulting gluon remove $2a_s U_{cg,2}$ times that gluon to pay for the added perturbative cloud. The change inside the cloud is then of second order. In a joint fit one can equivalently refit the light sector subject to those sum rules.

## Conversion and nontrivial checks

Eliminate $f^{(3)}$ by the perturbative inverse. The result is
$$c^{(4)}=c^L+a_s(K_{cg}-U_{cg})\otimes g^L+
a_s(K_{cc}-U_{cc})\otimes c^L
=P_5[1+a_s(K_{cc}-U_{cc})]\otimes B+a_s K_{cg}\otimes g^L.\tag{1}$$
The same formula holds for $\bar c$. The cloud is removed in its actual cutoff convention. The generated contribution appropriate to the target PDF is restored only once. In particular $L=\mu_0=m$ gives $K_{cg}=0$ but $U_{cg,2}=T_R[(\log 2)/3+1/12]\ne0$. Matching by simply assigning the total overlap to the threshold PDF would leave a spurious charm momentum $2a_s U_{cg,2}g_2^L$ even when $P_5=0$. Conversely subtracting $U_{cg}g$ from a supplied *cloud-free* overlap would remove a term that was never included. The heavy-leg term is distinct. At $\mu_0=m$, $K_{cc,2}=-17C_F/9$ by integrating the real bracket against $z-1$. The matched total heavy momentum is
$$\frac{4P_5}{7}[1+a_s(-17C_F/9-U_{cc,2})].$$
The light and gluon entries compensate in the full conversion. A change in the finite convention requires transforming the input along with $U$. Holding the same wave-function prior fixed in two different schemes is a change of model.

## Separating a universal constraint from other mechanisms

Evolve the **whole** vector from (1) with four-flavor DGLAP. For concreteness use spin-averaged DIS structure functions of an external charm vector current, and an independent weak current converting charm to a light flavor (with known light and gluon backgrounds). One may use charge-conjugate averages and $F_2$ moments in both cases. Use general-mass factorization with heavy-initiated terms. At fixed order if $H_i^{(3)}(Q,m)$ is the row of massive coefficients in the decoupling basis, the matched hard row at a common scale is
$$C_i^{(4)}=H_i^{(3)}\otimes(1-a_s K)+O(a_s^2).$$
For a resummed prediction use the same operation at the hard factorization scale and evolve the PDFs from $\mu_0$. In particular the gluon row subtracts both heavy Born channels times $K_{cg}$, and the incident charm coefficient subtracts its own Born coefficient times $K_{cc}$ as well as any other Born mixing. Re-expansion verifies $C^{(4)}f^{(4)}=H^{(3)}f^{(3)}$ to this order. The massive Born and one-loop functions, including threshold support and $m^2/Q^2$ dependence, are retained **before** this multiplication. This hard subtraction removes overlap between flavor excitation and pair production. It serves a different purpose from subtracting the model cloud. Neither subtraction labels a final-state charm hadron as intrinsic.

A direct universality test uses fixed Mellin moments, away from endpoint-enhanced kinematics. Use target-mass corrected moments, or include the known kinematic target-mass terms. With other baseline parameters held fixed define $b_N=\partial f_N^{(4)}(\mu_0)/\partial P_5$ from the full mixture and conversion above. Let $E_N$ be the evolution matrix. For a normalized DIS moment $F_{i,N}$ define
$$R_{i,N}(Q)=\frac{F_{i,N}(Q)-C^{(4)}_{i,N}(Q,m)E_N f^{(4)}_{N}|_{P_5=0}}
{C^{(4)}_{i,N}(Q,m)E_N b_N}.$$
Use channels with nonvanishing sensitivity. By linearity the leading-twist prediction is the same $P_5$ for every such current, moment and scale. For example, multiplying one current's subtracted moment by the other's denominator and antisymmetrizing eliminates $P_5$ entirely. Varying $Q$ tests the residual against dynamical twist-four matrix elements with their own coefficients and evolution divided by $Q^2$, plus higher powers and perturbative uncertainties. Coherent scattering on spectators and hadron formation mechanisms in more exclusive measurements cannot automatically be folded into $b_N$. A suppression by inverse powers of $m$ in a boundary matrix element does not itself imply suppression by $Q$.

This is an asymptotic separation and a correlated prior for a fit. Other input PDFs must be constrained or profiled jointly. Arbitrary unknown power corrections cannot be uniquely separated on a finite range from a single charm-sensitive measurement. The calculation therefore specifies what information the particular model supplies and what remains a test of the model.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003011/)

- [PC-003011 in the official expert shard](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/150.json) and [The persistent nonperturbative charm enigma](https://arxiv.org/pdf/2211.01387) for the distinction between fitted distributions and Fock models.
- [Ball et al., Appendix, Eqs. (20)–(22)](https://arxiv.org/pdf/1510.00009) for heavy-leg conversion and [Ball, Bonvini and Rottoli](https://arxiv.org/pdf/1510.02491) for massive DIS with an independent charm input.
- [A determination of the charm content of the proton](https://arxiv.org/abs/1605.06515) for the fitted-PDF setting.

## Prior work on this problem

The all-state search found no earlier PC-3011 solution. I use the established fitted-heavy-quark matching matrix and general-mass factorization. The contribution is the explicit finite light-front prescription, separation of the two distinct subtraction operations, and the resulting set of correlated moment tests.
