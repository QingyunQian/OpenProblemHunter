# Helicity-resolved quantum channels for bicircular harmonic generation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## PC-006939 • Scope

A linear response of the harmonic *mean amplitudes* does not fix the output quantum state. Even within Gaussian dynamics one needs the noise transferred to the emitted modes. We derive the state in terms of that response and noise, give explicit helicity-resolved Gaussian channels for the third and fourth harmonics, and solve a nonlinear conversion model. In the latter, a conditional photon-count inequality certifies non-Gaussianity of the reduced harmonic state at finite interaction for **every** nonzero squeezing strength. This is a model-resolved result. An atom-specific susceptibility or transition matrix is still needed to predict a particular gas.

## 1. What survives tracing out the pumps?

Use the helicities of [the bicircular proposal, Eqs. (11)–(12)](https://arxiv.org/pdf/2603.24377#page=4). Denote the pump modes by $a=(1,-)$, $b=(2,+)$ and $c=(2,-)$, in units of $\omega$. The mean drives occupy $a,b$. After displacing these means, mode $d=(b+c)/\sqrt2$ is squeezed and the orthogonal combination is in vacuum. A linear polarization at another angle changes the relative phase. For real squeezing parameter $r$, the centered input moments on $b,c$ are

$$
 \langle i^\dagger j\rangle=\tfrac12\sinh^2r,\qquad
 \langle ij\rangle=-\tfrac12\sinh r\cosh r,\qquad i,j\in\{b,c\}.
 \tag{1}
$$

These cross terms matter even when the two mean pumps are treated as classical backgrounds.

In a monochromatic scattering description let $C_n$ be the incident pump Fock amplitudes, $n=(n_a,n_b,n_c)$, and take a fixed initial atomic energy and magnetic sublevel $g$. Let $S_{f,p,h;n}$ be the amplitude for final atomic channel $f$, residual pumps $p$, and emitted occupation tuple $h$ with incident harmonics in vacuum. Include unmeasured modes among the residual labels if needed. The reduced density matrix is

$$
 \rho_{h,h'}=\sum_{f,p}\left(\sum_n S_{f,p,h;n}C_n\right)
                  \left(\sum_{n'} S_{f,p,h';n'}C_{n'}\right)^* .
 \tag{2}
$$

An incoherent atomic preparation is handled by averaging (2) over its initial components. A final-channel continuum entails an integral. Only amplitudes with identical residual records interfere, and different incoming pump occupations can give identical records.

For a given amplitude put $u=n-p$, let $E_h=\sum qh_{q,\sigma}$, $J_h=\sum\sigma h_{q,\sigma}$, and measure atomic changes in units of $\hbar\omega,\hbar$. Energy and axial angular momentum balance give

$$
 E_h+\Delta E=u_a+2u_b+2u_c,\qquad
 J_h+\Delta m=-u_a+u_b-u_c .
 \tag{3}
$$

Thus $E_h+J_h+\Delta E+\Delta m=3u_b+u_c$. For an elastic single harmonic the residue $q+\sigma$ modulo three specifies the net number of $c$ photons absorbed modulo three. Negative numbers represent stimulated or spontaneous emission. With $u_c=0$ the native helicities are $3j+1,-$ and $3j-1,+$. To first order in $c,c^\dagger$, residue 1 selects annihilation and residue 2 selects creation. At second order $c^2$ also carries residue 2. In particular

| Output | Net absorption $(u_a,u_b,u_c)$ | Example interaction monomial |
| --- | --- | --- |
| $X=(3,+)$ | $(-1,1,1)$ | $X^\dagger a^\dagger b c$ |
| $Y=(3,-)$ | $(3,1,-1)$ | $Y^\dagger a^3 b c^\dagger$ |
| $L=(4,-)$ | $(2,1,0)$ | $L^\dagger a^2 b$ |
| $Y=(3,-)$ | $(-1,0,2)$ | $Y^\dagger a^\dagger c^2$ |
| $(5,+)$ | $(1,2,0)$ | $h_{5,+}^\dagger a b^2$ |

Here letters also denote mode annihilators. The entries are allowed elastic effective vertices. Symmetry alone does not imply a nonzero coefficient. Each vertex has even total field degree as required for an inversion-symmetric elastic electric-dipole channel. For example the fourth row consumes two $2\omega$ photons and returns one $\omega$ photon with the emitted third harmonic.

Subtracting (3) between the two amplitudes in (2) cancels the atomic changes and the residual occupations. The difference in harmonic charges must equal the difference in incident charges. Consequently a pump density diagonal in both conserved charges gives no output coherences between distinct charge sectors. The phase-referenced displaced squeezed input generally has off-diagonal charge blocks. Imposing that diagonal restriction on it would discard physically allowed coherences. Exact energy selection presumes scattering in energy eigenmodes. Pulses require integration over their frequency envelopes.

## 2. Gaussian state with both forbidden helicities

With quadratures satisfying $[x,p]=i$, let $R$ collect all centered input quadratures including unused ports and Gaussian reservoirs. The vacuum covariance is $I/2$. On $b,c$ the covariance equals vacuum plus

$$
 \tfrac12(e^{-2r}-1)u_xu_x^T+\tfrac12(e^{2r}-1)u_pu_p^T,
$$

where $u_x,u_p$ are unit directions of the $d$ quadratures. Let $S$ be the symplectic matrix of the linearized evolution on all ports and $\Pi$ select the harmonic outputs. Then the output characteristic function for $e^{i t^TR_{\rm out}}$ is exactly

$$
 \exp\!\left(i t^T\mu-\tfrac12t^T V t\right),
 \qquad V=\Pi S V_{\rm in}S^T\Pi^T .
 \tag{4}
$$

Indeed the exponent's linear observable pulls back to $t^T\mu+t^T\Pi SR$ on the inputs. This formula traces every omitted port. In a reduced description $V=T V_{\rm drive}T^T+N$, one also needs the independent noise block $N$, which satisfies $N+i(\Omega_{\rm out}-T\Omega_{\rm drive}T^T)/2\succeq0$ for a Gaussian channel. Adding independent centered displacement noise, for instance, leaves the same mean-response matrix but changes $V$.

A concrete realization of (4) uses two beam splitters followed by a two-mode squeezer. In the following equations $b,c$ denote the centered pump operators. The input ports $X_0,L_0,Y_0$ are independent vacua. For $0<k<1$ put $h=\sqrt{1-k^2}$, and take a real gain parameter $g$.

$$
 \begin{aligned}
 X&=kc+hX_0,\quad C=hc-kX_0,\\
 L&=kb+hL_0,\quad B=hb-kL_0,\\
 Y&=\cosh(g)Y_0+\sinh(g)C^\dagger,\quad
 C_{\rm out}=\cosh(g)C+\sinh(g)Y_0^\dagger .
 \end{aligned}
 \tag{5}
$$

The physical $L$ has an additional coherent displacement $k\langle b_{\rm lab}\rangle$. The modes $B,C_{\rm out}$ are discarded. Equations (1), (4) and (5) specify the entire joint Gaussian state, including the creation noise in the $Y$ channel. The latter can produce spontaneous pairs even at zero squeezing. Its strength is independent of the squeezing parameter and may vanish for a particular response.

For $N=\sinh^2r$ and $M=-\sinh r\cosh r$, the centered moments include

$$
 \langle XL\rangle=k^2M/2,\quad
 \langle X^\dagger L\rangle=k^2N/2,\quad
 \langle XY\rangle=\langle LY\rangle=kh\sinh(g)N/2,\quad
 \langle X^\dagger Y\rangle=\langle L^\dagger Y\rangle=kh\sinh(g)M/2 .
$$

For example $[X,C^\dagger]=0$ because the unused vacuum amplitude cancels the pump commutator. Neglecting the vacuum in that identity would produce a spurious cross term. The collective mode $U=(X+L)/\sqrt2$ has squeezed variance $(h^2+k^2 e^{-2r})/2<1/2$ for $r>0$. This excludes any positive mixture of multimode coherent states. All centered cumulants above second order vanish in (4).

## 3. A nonlinear channel with an exact non-Gaussian witness

Keep the first two lines of (5) and replace the last by the nonlinear conversion

$$
 V_t=\exp[t(Y^\dagger C^2-Y C^{\dagger 2})],\qquad Y_{\rm in}=Y_0 .
 \tag{6}
$$

This selects the fourth vertex of the table in place of the second. The two examples describe different allowed responses. At fixed pulse strength the generator matrix elements grow with the residual occupation, so small-fluctuation linearization need not control the squeezed tails. The explicit model isolates that mechanism.

The joint state is obtained by applying (6) to the beam-splitter output and tracing $B,C$. More explicitly, work after removing the known displacements. The centered state before (6) equals a squeezed vacuum in the single collective creation operator

$$
 d_{\rm out}^\dagger=k U^\dagger+h(B^\dagger+C^\dagger)/\sqrt2 .
$$

All orthogonal modes, including $Y$, are vacuum. Its ket is $(\cosh r)^{-1/2}\exp[-\tanh(r)(d_{\rm out}^\dagger)^2/2]|0\rangle$. Expand this exponential in number states. Replace each $|n,0\rangle_{C,Y}$ by

$$
 \sum_{j=0}^{\lfloor n/2\rfloor}
 [\exp(tG_n)]_{j0}\,|n-2j,j\rangle_{C,Y},
 \qquad (G_n)_{j+1,j}=\sqrt{(j+1)(n-2j)(n-2j-1)}
$$

with opposite superdiagonal and zero elsewhere. Sum the outer products of the resulting conditional kets at each fixed pair of residual occupations $(B,C)$. This gives **all** harmonic density matrix elements and preserves their phases. The finite blocks follow from conservation of $n_C+2n_Y$. Truncation of the initial pair expansion after $J$ pairs has omitted probability at most $\tanh^{2J+2}(r)/[(1-\tanh^2 r)\cosh r]$ by the central binomial bound. The trace distance after normalization is at most the square root of this probability by contractivity.

**Witness.** Set $k^2=3/4$ and $\sin^2(\sqrt2 t)\ge 2/3$. The reduced state on $X,L,Y$ is non-Gaussian for every $r>0$.

The initial even parity and (6) imply invariance under joint sign reversal of $U,B,C$ leaving $Y$ unchanged. After tracing out the residual ports, all centered second cross moments of $U,Y$ vanish. A Gaussian state on $U,Y$ would therefore be a product, since its characteristic function would factor. Their number counts are in fact dependent.

Let $x=h^2\tanh r$ so $0<x<1/4$, and condition on $m=0$ or 2 counts in $U$. This measurement commutes with (6). Before conversion the residual collective mode $(B+C)/\sqrt2$ then contains $2j$ photons with probability proportional to

$$
 \binom{2j}{j}4^{-j}x^{2j}
 \begin{cases}
  1 & m=0,\\
  (2j+1)^2 & m=2 .
 \end{cases}
$$

This follows by binomial splitting of the squeezed-pair coefficients and dividing by the $j=0$ weight. With $z=x^2$, the sums are $(1-z)^{-1/2}$ and $(1+2z)(1-z)^{-5/2}$, respectively, the latter obtained by applying $(2z\partial_z+1)^2$ to the former. Different residual totals do not interfere in the count probability because $n_B+n_C+2n_Y$ is conserved.

For $m=0$ nonvacuum $Y$ requires nonvacuum residual input. Hence

$$
 \Pr(n_Y>0\mid n_U=0)
 \le 1-\sqrt{1-x^2}\le (16/31)x^2 .
$$

For $m=2$ keep only the contribution $j=1$. Both residual photons enter $C$ with probability $1/4$, and then convert with probability $\sin^2(\sqrt2 t)$ by the two-dimensional block. Therefore

$$
 \Pr(n_Y>0\mid n_U=2)
 \ge \frac{9x^2}{2}\frac{(1-x^2)^{5/2}}{1+2x^2}
       \frac14\sin^2(\sqrt2t)
 \ge \frac23(15/16)^3 x^2 > (16/31)x^2 .
$$

Both conditioning probabilities are positive. The contradiction rules out a Gaussian state even after the driving modes have been discarded. The anomalous $XL$ coherence is unchanged by (6), since the conversion acts on its complement. Thus correlations survive in two distinct forms, namely squeezed second moments within the untouched channels and higher-order count dependence with the nonlinear channel.

## 4. Relation to conserved dynamics and limits of prediction

The effective unitaries above admit a quantized-pump origin. For example take real positive displacements $\alpha,\beta$ on $a,b$. Use successive pulses with generator equal to a listed monomial minus its adjoint. For the $X,L$ pulses divide the monomials by $\alpha\beta,\alpha^2$ respectively and take angles with sine $k$. Use the linear $Y$ pulse divided by $\alpha^3\beta$ before the $L$ pulse, or the nonlinear $Y$ pulse divided by $\alpha$. These finite-pump operators preserve both charges exactly and exponentiate block by block in the finite-dimensional total-energy sectors. In the linear version the $L$ and $Y$ stages commute **in the undepleted limit** because their remaining modes are disjoint.

First let $\alpha\to\infty$ with $\beta,r$ and pulse strengths fixed, then let $\beta\to\infty$ after displacing $b$ in the pulses preceding $L$. The $X$ vertex then becomes $X^\dagger c$, the linear $Y$ vertex becomes $Y^\dagger c^\dagger$, and the nonlinear one becomes $Y^\dagger c^2$. The $L$ pulse with $a$ removed is an ordinary beam splitter on the physical $b$ port, so its large output displacements can be removed exactly. These replacements hold in state norm at fixed finite squeezing. For the first limit, after displacement the generator error is a sum of polynomials with coefficients $O(1/\alpha)$ on states with bounded number moments. The limiting evolution conserves $n_b+n_L$ for the $L$ pulse and $n_C+2n_Y$ for the nonlinear $Y$ pulse. For $X$ it preserves $n_b+n_X$ and $n_c+n_X$, and for the linear $Y$ pulse it preserves $n_b+n_Y$ and $n_b+n_c$. These sums bound all participating mode numbers. For the second limit the comparison dynamics is Gaussian or the finite-sector conversion (6), again with bounded moments on bounded pulse intervals. Integrating the generator error on the limiting trajectory by Duhamel's formula gives convergence for each stage. Errors add by unitarity. This argument does not assert uniformity as $r\to\infty$.

The approximation specifies effective elastic vertices, their order and strengths. It does not compute them from a particular atomic potential. More general scattering amplitudes enter (2), and general linearized Gaussian coefficients enter (4). In particular one can keep (5) Gaussian at any finite $r$ by choosing a purely quadratic effective evolution. The selection rules alone cannot prescribe a universal crossover or a unique strong-squeezing state.
