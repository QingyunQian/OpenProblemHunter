# A two-loop double-box residue test for cancellation of a formal quartic scale term

## Revised result

Equation (3) tests the formal quartic scale logarithm in the minimally Laurent-subtracted finite part of an ansatz with an uncancelled fourth-order infrared pole. This pole cancels in physical two-loop N=8 supergravity, leaving leading order 1/ε². No residual physical quartic log, pure Einstein result or loop orders 3–7 are asserted.

### Subtraction convention

[The two-loop relation, Eqs. 2.14–2.19](https://arxiv.org/abs/0805.2347) supplies the known dimensional amplitude and soft cancellation. The coefficient of the fourth log power below comes from expanding the scale exponential against a possible fourth-order pole before enforcing those cancellations. A diagnostic for a wrong relative weight can be nonzero even though the physical coefficient vanishes. In particular the integrated implication here does not reconstruct finite hard functions. The algebraic increment is selecting this known cancellation by the specified cut within the restricted scalar ansatz.
There is an integrated consequence in the actual two-loop four-graviton $\mathcal N=8$ example. In the dimensionally complete scalar double-box representation, a **single type of double residue of the missing power** forces equal planar and crossed weights channel by channel, with the standard quadratic dependence. On integration this eliminates a quartic scale logarithm in the minimally pole-subtracted answer. We identify which extra input makes this inference safe.

The improved scaling and the determination of numerators by UV constraints are prior results of [Edison et al., (3.9)–(3.11) and §4](https://arxiv.org/pdf/1909.02003). The integrated amplitude and its softer infrared poles are also known. The point here is a direct map from two coefficients of the directional cancellation to an integrated restriction, with a test of nontriviality and a failure criterion if the dimensional hypothesis is dropped.

## 1. Representation and unknown coefficients

Use dimensional reduction, $D=4-2\epsilon$, external four-dimensional gravitons, and the scalar planar and nonplanar double-box family supported by the full $`D`$-dimensional two- and three-particle sewing in [Bern et al., (4.2) and §5](https://arxiv.org/pdf/hep-th/9802162). We use its **support** and absence of extra terms, not the relative coefficients as an input to the cut calculation. Strip the common tree and $stu$ and coupling factors. Denote $`s=s_{12}`$, $`t=s_{13}`$, $`u=s_{14}`$ with $s+t+u=0$.

Think of the graphs as three paths between two trivalent nodes. Their lengths are $`(3,3,1)`$ and $`(3,2,2)`$ respectively. The pair of external legs on a long path fixes the invariant $s$ or a permutation. Use each distinct labeled graph once. Allow an arbitrary crossing-compatible loop-independent local quadratic weight in the invariants:

$$
 P_s=A s^2+Btu,\qquad N_s=C s^2+Dtu,
$$

and their permutations, for planar and nonplanar respectively. For planar graphs this uses the same coefficient on the two orderings at fixed long pair, as in the scalar representation. This restriction is important. The constants in the cut calculation are four-dimensional values. The issue of their continuation is treated below.

## 2. Extracting just two equations

On the $`12|34`$ three-particle cut take $`\ell_i`$ outgoing on the left, with $`\sum\ell_i=-p_1-p_2`$. Shift by $`z q_i`$ with $`q_i=c_i\lambda_{\ell_i}\tilde\eta`$, $`\sum q_i=0`$. Define $`x_{ai}=2p_a\cdot q_i`$. Each row and each column sums to zero. The missing $z^{-4}$ coefficient of the cut is a rational function of the shift data and must vanish identically.

Multiply this coefficient by $`x_{11}x_{22}`$ and restrict to $`x_{11}=x_{22}=0`$ with generic reference spinor. Equivalently $`q_1`$ and $`q_2`$ have angle spinors 1 and 2, with arbitrary nonzero scales, and $`q_3=-q_1-q_2`$. This restriction is reached by continuation from generic cut data: one can choose the three angles generically first and solve the linear conservation equations for their square spinors, also near the indicated locus. The two poles are independent. Only the left tree with cherries $`(p_1,\ell_1),(p_2,\ell_2)`$ survives. No right-hand denominator vanishes generically there. In particular a cut-pair invariant has leading coefficient $`\pm(x_{1i}+x_{2i})`$ for the complementary index $i$, generically nonzero.

Put $`X=x_{31}, Y=x_{32}, Z=x_{41}, W=x_{42}`$, so $`x_{33}=-X-Y`$, $`x_{43}=-Z-W`$. The double residue gives

$$
 0=\frac{P_t}{XW}+\frac{P_u}{ZY}
 -N_t\left(\frac1{X(Z+W)}+\frac1{W(X+Y)}\right)
 -N_u\left(\frac1{Z(X+Y)}+\frac1{Y(Z+W)}\right)
 +\frac{N_s}{(X+Y)(Z+W)} . \tag{1}
$$

Here is the counting, suppressing the common choice of cut-line labeling.

* If legs 3 and 4 pair with distinct cut lines, the ordered choices $`(1,2),(2,1)`$ give the two planar terms. The choices $`(1,3),(3,2)`$ give the two $`N_t`$ terms since the long path carries $13$ or $24$. The other two choices give $`N_u`$.
* If two cut lines pair together on the right, only $`(1,2)`$ avoids a triangle. The other cherry pairs line 3 with either external leg. The sum of the two products of propagator inverses is $`(1/x_{33}+1/x_{43})/(x_{33}+x_{43})`$. This gives the last term. An external-external cherry would require a bridge, absent here.

Set $`a=Y/X,\ b=Z/W,\ r=XW/(ZY)=-t/u`$. The last equality follows by four-point spinor conservation. Thus $ab=1/r$ and $a+b$ varies freely with the scale ratio. Multiplying (1) by $`(X+Y)(Z+W)`$ gives

$$
 0=(P_t+rP_u)(1+a)(1+b)-N_t(2+a+b)-N_u(2+r(a+b))+N_s .
$$

The coefficient of $a+b$ and then the constant give

$$
 \frac{P_t-N_t}{t}=\frac{P_u-N_u}{u},\qquad
 \frac{N_s}s+\frac{N_t}t+\frac{N_u}u=0. \tag{2}
$$

The second forces $D=0$ since $tu/s+us/t+st/u$ is not identically zero. The first now reads $`(t-u)(A-C+B s^2/(tu))=0`$. Thus

$$
                     P_s=N_s=A s^2
$$

and likewise in the other channels. The overall factor needs an ordinary normalization cut. The argument used a double pole of the leading coefficient, without solving a full numerator ansatz.

## 3. Integration and subtraction

Here the scale logarithm of degree four is a diagnostic of an uncancelled fourth-order infrared pole in the ansatz. It vanishes in the physical sum. It is not a logarithm of the UV-renormalized, infrared-subtracted observable.

Denote by $\mathcal P$ the integrated sum of the two planar orderings in each channel with weights $s^2$ and permutations, and by $\mathcal N$ the analogous crossed sum. Use the scalar integrals with the same measure and relative sign as [0805.2347, (2.14)–(2.20)](https://arxiv.org/pdf/0805.2347). At this loop order the actual dimensional sewing has no separate evanescent function or independent higher-order-in-$`\epsilon`$ numerators. This is an independent fact from the cited dimensional construction. Thus (2) selects $`A(\mathcal P+\mathcal N)`$ also in the integrated representation.

To see that this restricts a nontrivial integrated direction, let $p$ be the coefficient of $\epsilon^{-4}$ in $\mathcal P$. A planar scalar box pair in the $s$ channel has leading coefficient proportional to $`s^{-2}(1/t+1/u)`$ with a common nonzero proportionality constant, by the planar integral (2.15). Therefore $p$ is proportional to $`- (s^2+t^2+u^2)/(stu)`$ and is generically nonzero. For the crossed sum the coefficient is $-p$, as follows from the integrated cancellation in (2.14)–(2.20). In particular this uses an evaluated integral identity, independent of taking any large-momentum limit under an integral sign.

Use minimal subtraction of the Laurent poles after expanding at fixed kinematics, with no finite local counterterms. There is no four-dimensional UV counterterm required for this two-loop maximal-supergravity amplitude. Write $`L=\log(\mu^2/\mu_0^2)`$. For general constant coefficients $`a_P,a_N`$ of the two weighted sums, the highest scale term in the finite part is

$$
 [L^4]\operatorname{FP}_{\epsilon=0}
 e^{2\epsilon L}(a_P\mathcal P+a_N\mathcal N)
 =\frac{2^4}{4!}\,p\,(a_P-a_N), \tag{3}
$$

where the sums on the left are measured at $`\mu_0`$. It vanishes by (2). In fact the known integrated sum has no pole above order two, so the cubic scale term vanishes as well in this representation. Equation (3) already distinguishes the selected combination from, for instance, the planar sum. The scale statement is for the specified finite part. It is not an assertion of a new scheme-independent UV beta function.

Even regular $`O(\epsilon)`$ changes of the scalar coefficients could not affect (3), since these scalar integrals have at most fourth-order poles. They could affect lower logarithms. More generally, given extra dimensionally invisible sectors $E$, the exact correction to (3) is $`2^4[\epsilon^{-4}]E/4!`$ for the same two-loop scale convention. Invisible terms cannot just be discarded: e.g. an $\epsilon$ times a scalar integral with a fourth-order pole changes the cubic logarithm despite being zero on every strict four-dimensional cut. The full dimensional support result above is what excludes that ambiguity for the actual example. No extrapolation of (2) or (3) to the seven-loop divergence follows.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
