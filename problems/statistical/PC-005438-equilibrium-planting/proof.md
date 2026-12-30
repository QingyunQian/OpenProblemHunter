# Equilibrium planting leaves the ROM susceptibility scatter unchanged

## A matched equilibrium intervention

The answer about preparation is exact at finite \(N\). **Changing the ROM from joint annealing to conditional planting cannot change either scatter plot in equilibrium.** This holds for the entire post-preparation trajectory law, even after selection on \(q>q_{\rm EA}\). Thus the stated contrast survives if both systems are planted. The difference between the two sampling algorithms cannot generate it.

The replica-symmetric calculation below compares two continuations at the same overlap. The size of the split depends on how displacement and response are normalized. The equilibrium equivalence does not rely on a ranking of the two models.

### 1. Plant the ROM instead of changing the spherical model

Use the Hamiltonian of the question,
\(H=-s^\top J s/2,\ J=O^\top D O\),
at zero field. Work first conditional on the spectrum \(D\), with \(r\) positive entries. Use Haar probability \(dO\) and counting measure on the Ising spins. The equilibrium distribution sampled by joint annealing of the spins and the orthogonal frame is

\[
 d\mu(s,O\mid D)=
 \frac{\exp(\beta s^\top O^\top D O s/2)\,dO}
 {\sum_t\int\exp(\beta t^\top O^\top D O t/2)\,dO}.
\]

For every \(s\), substitute \(O'=O\,\mathrm{diag}(s)\). The numerator integrated over \(O\) equals the same constant \(c_D\) for every \(s\). The denominator is \(2^N c_D\). Equivalently one can

1. draw the reference \(s\) uniformly,
2. draw \(O\) from Haar probability tilted by \(\exp(\beta s^\top O^\top D O s/2)/c_D\),
3. freeze \(J\) and perform the same intra-state dynamics.

This is an exact conditional planting operation, with a uniform random initial spin as in the comparison of preparation methods. Fixing a single reference spin by gauge is sufficient for gauge-invariant observables when the dynamics respects that gauge.

Here is a constructive conditional sampler. Put \(y=Os/\sqrt N\) and \(p=\|P_+y\|^2\), with \(P_+\) the orthogonal projector onto the \(+1\) coordinates of \(D\). An untilted uniform vector on the sphere is a normalized standard Gaussian. The squared lengths of its two blocks before normalization are independent chi squares, hence for \(0<r<N\) the planted marginal is

\[
 f_D(p)\ \propto\ p^{r/2-1}(1-p)^{(N-r)/2-1}e^{\beta Np},\quad 0<p<1,
 \qquad H/N=1/2-p.
\]

Draw \(p\) from this one-dimensional law. Use independent uniform unit vectors in each block scaled by \(\sqrt p,\sqrt{1-p}\). Complete the map \(s/\sqrt N\mapsto y\) with an independent Haar isometry of the perpendicular complements. The tilt depends only on \(p\), so the remaining conditional law is unchanged. For \(r=0,N\) the projection is deterministic.

If \(D\) is drawn from the prescribed bimodal ensemble and then kept fixed during joint relaxation, average the equality above over exactly that draw, including any rank fluctuation. If one anneals the eigenvalues too, a consistent planting must draw \(D\) with probability proportional to its prior times \(c_D\). Indeed \(c_D=e^{-\beta N/2}\,{}_1F_1(r/2;N/2;\beta N)\) by the beta integral. Confusing these two spectral prescriptions can change the model substantially. The quoted \(\alpha=0.3\) mean-field curves refer to a fixed limiting spectral fraction.

For any subsequent observation kernel \(K(dZ\mid s,J)\), integrating \(K\) against the two preparation laws now gives identical measures for \(Z\). This includes a finite overlap matrix, its two variance estimators, the energy and the overlap used as abscissa. The equality holds for every joint event and hence for any non-null overlap or energy bin. In particular a rare-event cost obtained from \(-N^{-1}\log \Pr(Z\in A)\) is identical at each size. No assumption about replica symmetry, the duration of the observation or the shape of the large-deviation function enters.

This comparison holds the *actual diluted three-spin ensemble* unchanged. It replaces the other algorithm so that both use planting. Reversing the intervention by annealing spherical spins with their diluted couplings demands care. For a general quenched prior \(\nu(dJ)\) and initial-spin prior \(\sigma(ds)\), define \(c(s)=\int e^{-\beta H(s,J)}\nu(dJ)\). Unweighted joint annealing has spin marginal proportional to \(c(s)\sigma(ds)\). Uniform spherical planting has marginal \(\sigma(ds)\). With sparse distinct triples there is no reason for \(c(s)\) to be constant. For Gaussian couplings its logarithm contains \(\tfrac12\beta^2\sum_{ijk}{\rm Var}(J_{ijk})s_i^2s_j^2s_k^2\) on the retained triples. Joint sampling with the factor \(1/c(s)\) targets the original planted law. A change induced by dropping it tests a different sample ensemble.

The equality concerns the two equilibrium **preparations**. The distribution of couplings after annealing generally includes a partition-function tilt relative to the bare quenched prior. No equality of annealed and quenched measures at finite size is invoked. A chain stopped before equilibration, changed eigenvalue statistics or changed measurement kernel is outside this test.

### 2. Why the branch comparison is more delicate for the ROM

A fixed-\(q\) response and a temperature scan are different probes. The following calculation compares their local curvatures using the replica-symmetric (RS) framework underlying [Figs. 10 and 13](https://arxiv.org/pdf/2202.07560). It provides a model-dependent explanation for their distinguishability. It is a mean-field diagnostic. Conditioning finite Monte Carlo histories could introduce additional effects.

Work in unordered off-diagonal pair coordinates, with covariance of a single overlap normalized to the usual \(N\)-scaled variance. Write \(g_d,g_s,g_o\) for entries of the overlap covariance for identical pairs, pairs sharing one index, and disjoint pairs. The replicon and anomalous eigenvalues at replica number \(n\to1\) are
\(r_g=g_d-2g_s+g_o\) and \(a_g=g_d-3g_s+2g_o\).
The first follows by acting on a symmetric off-diagonal perturbation with zero row sums, the second on \(u_i+u_j\), \(\sum_i u_i=0\), and continuing \(n\) to one. Consequently

\[
 (\chi_{\rm intra}^{\rm FP},\chi_{\rm intra}^{\rm M})
 =(g_d-g_s,g_d-g_o)=(2r_g-a_g,3r_g-2a_g).
\]

The saddle relation between the source and a specified overlap deserves attention. For the symmetric two-atom spectral support with unequal weights \(\alpha,1-\alpha\), the resolvent is \(w=(z+2\alpha-1)/(z^2-1)\). Invert on the branch \(z\sim1/w\) to obtain the spectral derivative

\[
 R(w)=z-1/w=
 \frac{2(w+2\alpha-1)}{1+\sqrt{1+4w(w+2\alpha-1)}},\quad
 R'(w)=\frac{1-R(w)^2}{1+2wR(w)} .
\]

In the orthogonal-model overlap action of [Sec. VI](https://arxiv.org/pdf/2202.07560) the two variables are the overlap \(Q\) and its source \(\Lambda\). The gradient of the spectral term in pair coordinates is \(\beta R(\beta Q)_{ij}\). Put \(Q=(1-q)I+q{\bf1}{\bf1}^{\top}\) and continue to \(n=1\). Variation in \(Q\) at an unconstrained saddle prescribes the off-diagonal source

\[
 \lambda_*(q,\beta)=\beta[R(\beta)-R(\beta(1-q))].
\]

In contrast, varying the source at prescribed \(Q\) enforces the actual spin-trace overlap. In the one-replica limit the field weight is a centered Gaussian of variance \(\lambda\) reweighted by \(\cosh h\). Define

\[
 I_j(\lambda)=\frac{e^{-\lambda/2}}{\sqrt{2\pi\lambda}}
 \int_{\mathbb R}e^{-h^2/(2\lambda)}\cosh^{1-2j}h\,dh .
\]

At fixed overlap solve \(I_1(\lambda_q)=1-q\). The heat equation for the Gaussian kernel and two integrations by parts give \(I'_1=-I_2<0\), so the source is unique for \(0<q<1\). At a typical equilibrium point both equations hold. Away from that saddle, inserting \(\lambda_*(q,\beta)\) into the spin trace generally evaluates it at **a different overlap**. A constraint on \(Q\) requires eliminating the source by its own stationarity equation before computing the curvature of the constrained entropy.

The Ising pair covariance of the spin trace has entries \(1-q^2,\ q-q^2,\ \langle\tanh^4 h\rangle-q^2\). Its two eigenvalues are \(l_r=I_2(\lambda_q)\) and \(l_a=2I_2(\lambda_q)-I_1(\lambda_q)\). The spectral Hessian has corresponding eigenvalues

\[
 m_r=\beta^2R'(\beta(1-q)),\qquad m_a=2m_r-\lambda_*(q,\beta)/q .
\]

For the second formula, the spectral derivative on the off-diagonal blocks between the uniform vector and its orthogonal complement uses the divided difference \(\lambda_*/q\). For an anomalous perturbation \(H_{ij}=u_i+u_j\) off the diagonal, \(PH+HP\) has off-diagonal entries \((n-2)H_{ij}/n\) with \(P={\bf1}{\bf1}^\top/n\) and \(PHP=0\). At \(n=1\) the derivative is \(m_r-(\lambda_*/q-m_r)\). The constrained negative entropy has curvature \(l^{-1}\) by the Legendre transform. Including the spectral term gives \(r_g=l_r/(1-m_rl_r)\), \(a_g=l_a/(1-m_al_a)\).

For the spherical three-spin model with the leading thermodynamic covariance \(f(q)=q^3/2\), the entropy term is \(\tfrac12\log\det Q\). Differentiating twice, with \(Q^{-1}=(I-q{\bf1}{\bf1}^\top)/(1-q)\) at \(n=1\), gives

\[
 r_g^{-1}=(1-q)^{-2}-3\beta^2q,\qquad
 a_g^{-1}=2(1-q)^{-2}-(1-q)^{-1}-3\beta^2q.
\]

The nonzero saddle satisfies \(T^2=3q(1-q)/2\). This section uses the same thermodynamic spherical reference as the comparison curves. It does not assume an exactly rotation-invariant finite diluted sample.

### 3. Sensitivity to the overlap step

To compare the two probes at the same \(q\), start on the high-overlap branch, move up by 20% of the remaining distance to one, then evaluate the two responses at the original temperature and at the temperature making that \(q\) a saddle. The displacement is a diagnostic, independent of any digitized scatter. The [verifier](verify.py) also prints a 10% displacement and the effect of substituting the unconstrained source away from the saddle.

| Model and initial \(T\) | \(q_{\rm EA}\) | \(q\) | Fixed \(T\), FP and M | Moving \(T\), FP and M |
|---|---:|---:|---:|---:|
| ROM 0.19 | .98051 | .98441 | .02055, .02984 | .02120, .03080 |
| ROM 0.21 | .96768 | .97414 | .03957, .05740 | .04167, .06052 |
| ROM 0.23 | .94689 | .95751 | .08539, .12405 | .09312, .13554 |
| Spherical 0.59 | .63392 | .70713 | .28699, .39428 | .33760, .46816 |

The raw relative differences use unequal overlap displacements. To compare each split to the motion of the temperature curve over the same step, define
\[
 D=(\chi_{\rm fixed}-\chi_T)/(\chi_T-\chi(q_{\rm EA})).
\]
The starting value is shared by both continuations. The diagnostic at the 20% choice is

| System | Overlap step | D, FP | D, M |
|---|---:|---:|---:|
| ROM .19 | .003898 | .09182 | .09398 |
| ROM .21 | .006464 | .12621 | .12880 |
| ROM .23 | .010623 | .14298 | .14495 |
| Spherical .59 | .073217 | .09836 | .10042 |

The spherical comparison lies within the range of ROM values. The verifier also reports the ten-percent steps. I withdraw the model ranking. There is no weighting here by the empirical spread of the simulated overlaps. At ROM temperature .21 the unconstrained source would give .04949 and .07185 at the displaced point, showing why the spin-trace constraint matters even within a single model.

The exact conclusion is narrower and stronger than any particular RS prediction. Taking the observed scatter as stated in the question, the contrast persists under a matched equilibrium planting of both models. Its remaining sources are the model-dependent statistics of the sampled states and their finite-size and observation effects. The scatter alone does not establish a distinct thermodynamic large-deviation phase or exact equality with a temperature branch. The exact protocol identity excludes the proposed change of equilibrium sampling as the source of the contrast.
