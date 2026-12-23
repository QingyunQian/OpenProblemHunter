# PC-12106 | Analytic six-point superamplitudes at finite color by six gluon projections

We give a series representation, including the constants, for the two superamplitudes through the finite term and for their minimally subtracted hard functions. The six inputs below are **explicit scalar sums**. There is one MHV projection and five NMHV projections. Color indices stay free. The sums can be long and individual diagrams have spurious poles.

The [four-dimensional integrands](https://arxiv.org/pdf/2112.06934) specify the cuts. Their authors explicitly warn that integrating the four-dimensional answer in dimensional regularization may miss finite terms. The recent [full-color hard-function paper](https://arxiv.org/pdf/2612.28027) gives the symbols and the subtraction convention in (2). We keep that subtraction and use a dimensional completion to fix functions beyond symbol level. The series builds on [our PC-5733 graph expansion](https://github.com/QingyunQian/OpenProblemHunter/tree/23db8d2b52b3e0d35cf25be2e14283da83ae1925/problems/PC-005733-mhv-color-regulated-series). The NMHV projections, reconstruction and finite hard functions are specified here.

## 1. The answer

Use outgoing momenta, $`\operatorname{tr}(T^aT^b)=\delta^{ab}/2`$, adjoint charge operators $`\mathbf T_i`$ and $`D=4-2\epsilon`$. Strip the tree coupling and expand in $`g^2 N_c/(4\pi)^2`$ with a factor $`(\mu^2 e^{\gamma_E}/4\pi)^\epsilon`$ in the bare coupling squared. Strip also the common tree dimensional scale. Use on-shell dimensional reduction with four-dimensional external states. Write $`G_{S,L,j}`$ for the sum in §3 with negative gluon set $`S`$, loop order $`L`$ and Laurent index $`j`$. Use the six sets

```math
 12,\qquad \mathcal B=(123,124,125,126,134).
```

Write $`l_{ij}=\log[(-s_{ij}-i0)/\mu^2]`$. Form the tensors

```math
 B_S=G_{S,2,0}+6G_{S,1,2}
 +\frac2{N_c}\sum_{i<j} l_{ij}\,\mathbf T_i\cdot\mathbf T_j\,G_{S,1,1}. \tag{1}
```

Let $`a,b`$ be rows of length six in the kernel of the square-spinor matrix. Set $`a_1=a_2=b_1=b_2=0`$, $`(a_3,a_4)=(1,0)`$ and $`(b_3,b_4)=(0,1)`$. Solve for entries 5,6 with the two-by-two matrix of square spinors 5 and 6. Define

```math
 v_{ijk}(a)=\langle ij\rangle a_k+\langle jk\rangle a_i+\langle ki\rangle a_j,\qquad
 V_S=(v_S(a),v_S(b)).
```

For row pairs use $`[U,V]_2=U_1V_2-U_2V_1`$. Introduce the binary quartics

```math
 P_S(X,Y)=\prod_{T\in\mathcal B,\ T\ne S}
 \frac{[(X,Y),V_T]_2}{[V_S,V_T]_2}.
```

Let $`\mathcal P`$ send $`X^{4-j}Y^j`$ to the average over the $`\binom4j`$ products, in R-index order $`A=1,\ldots,4`$, of $`(b\cdot\eta^A)`$ on $`j`$ slots and $`(a\cdot\eta^A)`$ elsewhere. Set $`\Delta_Q=\prod_{A=1}^4\sum_{i<j}\langle ij\rangle\eta_i^A\eta_j^A`$. Then

```math
 \boxed{\quad H^{(2)}_{\rm MHV}=\Delta_Q B_{12}/\langle12\rangle^4,\qquad
 H^{(2)}_{\rm NMHV}=\Delta_Q\sum_{S\in\mathcal B} B_S\,\mathcal P(P_S).\quad} \tag{2}
```

For the regulated amplitudes through order zero replace $`B_S`$ everywhere by $`\sum_{j=-4}^0 \epsilon^j G_{S,2,j}`$. These are color tensors in the original external indices, so there is no trace-basis rank assumption at special $`N_c`$.

**Verification.** In the supersymmetric Ward solution, cf. [0911.3169](https://arxiv.org/abs/0911.3169), the linear forms left after extracting $`\Delta_Q`$ lie in the kernel of the square-spinor matrix modulo the two angle rows. This follows by quotienting by the two Grassmann generators of $`Q`$ per index and imposing the two remaining derivative Ward identities. Our rows are representatives since $`\langle12\rangle[56]\ne0`$. At NMHV degree the invariant contraction of four R-indices is alternating, hence the coefficient in the two remaining directions is symmetric by Grassmann statistics. It is a binary quartic. Its three-negative-gluon projections are evaluations at $`V_S`$ by expansion of $`\Delta_Q`$. Reordering the four triples into leg order gives positive sign. The five points are generically distinct: the first two are coordinate axes, the next two are the columns of the invertible change between the two square-spinor pairs, and the last is $`(-\langle14\rangle,\langle13\rangle)`$. The angles and square spinors 3 through 6 may be varied independently by solving conservation for square spinors 1 and 2. Thus $`P_S(V_T)=\delta_{ST}`$. Apparent singular charts are removable by relabeling or continuation.

For the subtraction, write $`A=ZH`$ with $`Z`$ pure poles. At one loop in this normalization $`Z_1=-6/\epsilon^2-(2/N_c)\sum_{i<j}l_{ij}\mathbf T_i\cdot\mathbf T_j/\epsilon`$. The double pole uses $`\sum_{i<j}\mathbf T_i\cdot\mathbf T_j=-3N_c`$ on the singlet tensor. In $`H_2=A_2-Z_1 A_1+(Z_1^2-Z_2)A_0`$ the last term has zero finite coefficient. This gives (1), including the color mixing. The subtraction commutes with the Ward solution.

## 2. A specified completion of the integrand

Start with the prescriptive data of [2112.06934](https://arxiv.org/pdf/2112.06934). For dimensional integration choose the local covariant tree-rule representative on their four-dimensional cuts. Here are precise replacement instructions, important because choices of surface terms or evanescent lifts can otherwise change a finite answer.

With the action and propagator conventions of [PC-5733, §1](https://github.com/QingyunQian/OpenProblemHunter/tree/23db8d2b52b3e0d35cf25be2e14283da83ae1925/problems/PC-005733-mhv-color-regulated-series), form connected amputated contractions with the specified external gluons of

```math
 \sum_{v+2w=4+2L} (iS_3)^v(iS_4)^w/(v!w!).
```

$`S_j`$ is the degree-$`j`$ part of ten-dimensional super Yang–Mills reduced to the momentum space in use, in Feynman gauge including ghosts. Use the full quadratic inverse, all Wick signs, and the on-shell prescription dropping external self energies and scaleless loops. At four dimensions this represents the same physical tree cuts by the cutting rules: after summing contractions, the longitudinal states cancel with the ghosts and the remaining physical-state products are exactly the input trees. This replacement does not require termwise equality of differently routed rational integrands. It fixes the cut-free completion by the action.

In this representative the precise extra numerator on each graph is

```math
 N_g(\bar l+l_\perp;\,g_D,g_{10}-g_D)
 -N_g(\bar l;\,g_4,g_{10}-g_4).
```

Here $`N_g`$ is the above finite contraction, the indicated projectors are the momentum and reduced-scalar projectors, and $`l_\perp`$ is orthogonal to the external four-space. Both terms use the same $`D`$-dimensional denominators. Add this difference to the second numerator. In particular keep $`10-D`$ scalars, the ten-dimensional fermion contractions and the $`D`$-metric in every Gaussian covariance, as in [1103.3298, §III](https://arxiv.org/pdf/1103.3298). This defines every correction by tensor multiplication before integration. It makes no assumption that a naive lift of the original prescriptive integrals has zero integrated remainder.

## 3. Explicit scalar coefficients

For each graph $`g`$ strip the indicated coupling and loop expansion parameter. Wick rotate with Euclidean loop measure $`d^Dl/\pi^{D/2}`$, absorbing $`i/(4\pi)^{D/2}`$ per loop, the propagator rotation signs, bridges, scale factors and external coefficients into $`C_g`$. Keep the full color contractions. Let a loop line have momentum $`c_i^tl+r_i`$ and temporary Euclidean power $`\nu_i`$ with sum $`\nu`$. Define

```math
 A=\sum\alpha_i c_i c_i^t,\quad b=\sum\alpha_i c_i r_i,\quad H=\operatorname{adj} A,\quad
 U=\det A,\qquad F=U\sum\alpha_i r_i^2-b^tHb .
```

For a numerator monomial sum over partial matchings $`M`$ of loop slots. Replace each pair by $`H_{ij}g_D^{\mu\nu}/2`$ and each singleton by $`-(Hb)_i^\mu`$. Write $`P_{M,m}`$ for the coefficient of $`\alpha^m`$ in the resulting polynomial including contractions. With $`k`$ pairs and $`h`$ singletons let

```math
 \lambda=\nu-(L+1)D/2-2k-h,\qquad \sigma=LD/2+k-\nu.
```

For each primary index set its parameter to 1. Delete vanishing forest coefficients using the **massless** data. Triangulate the positive log orthant into common minimum-monomial cones of $`U,F`$, with primitive ray columns in $`V`$, as in [geometric sectors](https://arxiv.org/abs/1806.01086). Set $`\alpha_i=\prod_a t_a^{V_{ia}}`$ off the primary index and give the omitted row zero entries when used in sums. Factor $`U=t^u U_*`$, $`F=t^f F_*`$. Put

```math
 z_a=\sum_i V_{ia}(\nu_i+m_i)+u_a\lambda+f_a\sigma,\quad
 R=1-U_*/c,\qquad T=1-F_*/d .
```

For $`L=1,2`$ the answer is

```math
\begin{aligned}
 G_{S,L,j}=[\epsilon^j]\left.
 \sum_{g,M,m,{\rm primary},V}
 \frac{C_g P_{M,m}\Gamma(\nu-LD/2-k)}{\prod_i\Gamma(\nu_i)}
 |\det V|c^\lambda d^\sigma
 \sum_{p,q\ge0}\frac{(-\lambda)_p(-\sigma)_q}{p!q!}
 \sum_{\beta}\frac{[t^\beta](R^pT^q)}{\prod_a(z_a+\beta_a)}
 \right|_{\nu_i\to1}.
\end{aligned} \tag{3}
```

The determinant is of the square ray matrix. Keep the finite polynomial sum grouped. In the Euclidean branch $`c,d`$ may be the respective maxima of the units on the cube. Continue nonzero forest coefficients to the physical values through the lower half-plane. At interior continuation points rotate the $`F_*`$ values into $`\Re F_*\ge b_0>0`$ and take the rotated center larger than $`\max|F_*|^2/(2b_0)`$, undoing the rotation afterwards. Both expansion variables then have modulus uniformly below one. Take boundary values after summation.

To verify (3), Gaussian integration gives mean $`-Hb/U`$, covariance $`Hg_D/(2U)`$ and determinant $`U^{-D/2}`$. A common Schwinger scale contributes one inverse power per covariance and none per mean. Integrating it gives $`\Gamma(\nu-LD/2-k)(U/F)^{\nu-LD/2-k}`$. The log-coordinate Jacobian now gives the displayed $`z_a`$. Two binomial expansions and the elementary cube moments give (3). For divergent endpoints use meromorphic monomial integration. Subtraction of finitely many Taylor coefficients on the zero faces bounds the pole-cleared functional by finitely many derivatives on each compact exponent range. Those derivatives of $`R^pT^q`$ decay geometrically times polynomial factors, proving normal convergence of the grouped prescription. Combine sectors before taking unit powers at generic $`D`$ and expand in $`\epsilon`$ last. This also explains why a constant term extracted from the integrand before summing endpoint poles would be incorrect.

The result is a function-level series. Its cost can be large and we have not performed a numerical or symbol comparison.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
