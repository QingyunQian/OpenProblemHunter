# Exact local flags and dimension reduction for subgroup-invariant Weyl–Bell roofs

[PC-90485](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90485) · [Prior result #4288](https://github.com/OpenRSI-Foundation/physics-commons/issues/4288) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/fde58def0af725d67a23e68f8ed106564e327430/problems/PC-090485-bell-roof)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

If the Bell probabilities in dimension d are invariant under translations by H, the roof splits into a weighted sum of roofs in dimension m=d/sqrt(|H| |H∩H⊥|). For m=2 this is an explicit formula on the whole family with an attaining ensemble. We allow noncommuting H and composite d. This is a structural evaluation, not a new general-purpose approximation algorithm.

## Argument

Use the conventions of [#4288](https://github.com/OpenRSI-Foundation/physics-commons/issues/4288) and base-two entropy. Let $G=\mathbb Z_d^2$ with the Weyl commutation pairing, $R=H\cap H^\perp$, $r=|R|$, $s=\sqrt{|H|/r}$. A label g induces the shift $\delta(g)$ on simultaneous eigenspaces of $\{W_u:u\in R\}$ by the commutator with those operators. The shifts form the character group of R and vanish on H. Write $w_c=\sum_{g\in c}p_g$ for cosets c of H, $q_\delta=\sum_{c:\delta(c)=\delta}w_c$. Omit zero weights.

### How to reduce the state

The algebra spanned by H has center spanned by R. This follows by conjugating the orthogonal Weyl basis by each generator. The commuting center has r minimal projections, since its dimension is r. Their joint eigenvalue lists differ by characters even if the representatives have nontrivial multiplication phases. Conjugation by G realizes all r characters, since the commutation pairing is perfect and the annihilator of R has size $d^2/r$ by character orthogonality. Thus the sectors have equal dimension $d/r$. In each sector the restricted algebra is a full matrix algebra with multiplicity by finite-dimensional star algebra decomposition. Its dimension is $|H|/r$ by transitivity. Write each sector in a basis where it is $M_s\otimes I_m$, so $m=d/(rs)$.

Apply the conjugate basis on Alice. In these coordinates the standard maximally entangled vector is the sum over matching sectors with coefficients $1/\sqrt r$, with factors $\Phi_s\otimes\Phi_m$. For label g the Bob sector j moves to $j+\delta(g)$. On this block the unitary factors as $U_{g,j}\otimes V_{g,j}$ because conjugation preserves the simple algebra, whose automorphisms are inner, and after removing the implementing unitary the remainder belongs to its commutant. Choices up to phase do not affect the next steps.

Averaging Bob over H is exact by the distribution hypothesis. The subgroup R first dephases different sectors, and H depolarizes Bob's s factor completely, by the commutant description. The result has local flags $(j,j+\delta)$ with probability $q_\delta/r$, a product of two maximally mixed s factors and, on the m factors, the state
$$
 \sigma_{j,\delta}=\sum_{c:\delta(c)=\delta}\frac{w_c}{q_\delta}
 (I\otimes V_{g_c,j})\Phi_m\Phi_m^*(I\otimes V_{g_c,j})^* .
$$
Representatives $g_c$ are arbitrary since multiplying by H affects just the first factor up to phase.

For fixed j and shift these are orthogonal Bell vectors. Indeed the trace on sector j of $W_g^*W_{g'}$ multiplied on the right by any $W_h$, $h\in H$, is zero for distinct cosets by expanding the sector projection in R and using Weyl trace orthogonality. Linear combinations of these restricted $W_h$ span the entire first matrix factor, so one can cancel the relative U factor in the trace. This forces $\operatorname{Tr} V_{g,j}^*V_{g',j}=0$. Their number is $d^2/(r|H|)=m^2$.

Consequently
$$
 E_F(\rho_p)=\frac1r\sum_{j,\delta} q_\delta E_F(\sigma_{j,\delta}).
$$
Measuring the two local flags and discarding product factors gives the lower inequality by pure-state entropy concavity and refinement of any ensemble. Conversely tensor each attaining ensemble with basis-state decompositions of the two maximally mixed factors and attach the flags. This gives the same cost and the exact state. For $m=1$ this is separable.

### Closed qubit expression

When $m=2$, put $C_\delta=\max(0,2\max_{c:\delta(c)=\delta} w_c/q_\delta-1)$. Then the result is
$$
 \sum_\delta q_\delta h_2((1+\sqrt{1-C_\delta^2})/2)
$$
with binary entropy $h_2$. Indeed a two-dimensional orthogonal unitary basis is Pauli up to phases and left and right unitaries. Remove the first unitary, and the three traceless ones are Pauli vectors on orthogonal real axes up to phase. Use the [two-qubit concurrence formula](https://arxiv.org/abs/quant-ph/9709029). Explicitly in a phased Bell basis where pure concurrence is the modulus of the sum of squared coefficients, choose coefficient moduli equal to square roots of the probabilities. Choose doubled phases to minimize the polygon resultant to $C_\delta$, possible by the polygon inequality. Random independent signs then give the required diagonal mixture without changing concurrence. The lower bound follows also by the reverse triangle inequality for each ensemble member followed by convexity and monotonicity of the displayed entropy as a function of concurrence.

For example in $d=12$ take H generated by $(2,0),(0,4)$. It has order 18, R has order two and $s=3,m=2$. Its generators do not commute. Each of the two shift classes has four independently weighted cosets. Thus this seven-dimensional simplex includes full-support examples as well as boundary points. The general constructive evaluations of #4288 and [#4291](https://github.com/OpenRSI-Foundation/physics-commons/issues/4291) provide context for this exact reduction.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
