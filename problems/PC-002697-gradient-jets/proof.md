# How much of a chemical starting point determines gradient variance?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

## Answer

For [PC-2697](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2697), a compact determinant **can** avoid exponential suppression on an entire initialization ensemble. Compactness alone does not guarantee this. We give a criterion for bounded-generator circuits that uses only mixed derivatives at the start and has optimal worst-case order. We then exhibit number-preserving electronic examples, including a determinant with a sharp neighborhood-width threshold. We compare the same reference, observable and circuit in the two ensembles. The criterion concerns initial gradient statistics. It gives no guarantee about where optimization goes subsequently.

## 1. A test on the Hamiltonian, reference and circuit

Let $n$ count spin orbitals. Use a polynomial number $m$ of tunable gates $e^{-i\theta_j G_j}$ interleaved with arbitrary fixed unitaries. Write $L_j$ for the spectral diameter of $G_j$ on the working space. Repeated appearances of a parameter are allowed by adding their diameters. For a Hermitian electronic Hamiltonian $H$ put $B=\inf_c\|H-cI\|$. Let $f$ be its expectation on the output from a specified reference. Fix a center $\theta^0$ and a gradient component $g=\partial_i f$. The preparation, including any active-space circuit, is a fixed part of this model. All results hold for mixed references as well.

Use independent uniform offsets $x_j\in[-w_j,w_j]$. Write $R^2=\sum_j w_j^2 L_j^2$, $A=B L_i$. At the center compute
$$
 c_\alpha=\partial^\alpha g(\theta^0)/\alpha!,\qquad
 M_\alpha=\prod_j\begin{cases}
 w_j^{\alpha_j}/(1+\alpha_j)&\alpha_j\text{ even},\\
 0 &\alpha_j\text{ odd}.
 \end{cases}
$$
Use the convention $0^0=1$. Form the positive semidefinite quadratic expression
$$
 V_K=\sum_{1\le|\alpha|,|\beta|\le K}c_\alpha c_\beta
 (M_{\alpha+\beta}-M_\alpha M_\beta).
 \tag{1}
$$
The entries $c_\alpha$ require no off-center landscape data. They are computed by differentiating Heisenberg conjugations in circuit order. At an occurrence of $G_j$, a derivative of order $p$ inserts $(i[G_j,\cdot])^p$ in the conjugation. Apply the product rule for shared parameters and take the reference expectation at the end.

**Theorem.** For all widths,
$$
 \left|\sqrt{\operatorname{Var}g(\theta^0+x)}-\sqrt{V_K}\right|
 \le A\sum_{l>K}\sqrt{\frac{(2R^2)^l}{l!}}.
 \tag{2}
$$
If $2R^2<K+2$, one may replace the sum by its first term divided by $1-\sqrt{2R^2/(K+2)}$.

Suppose $R=O(1)$ and $A\le n^b$ for a fixed $b\ge0$. To compare a variance against $n^{-a}$, $a>0$, take
$$
 K=\left\lceil C\frac{\log n}{\log\log n}\right\rceil,
 \qquad C>a+2b .
$$
Then
$$
 \operatorname{Var}g=\Omega(n^{-a})\quad\Longleftrightarrow\quad
 V_K=\Omega(n^{-a}).
 \tag{3}
$$
In particular, whenever the random-angle control has exponentially small variance, (3) characterizes a polynomial improvement at the specified scale. If the control already has polynomial variance, chemical initialization is unnecessary for that criterion. For an exact control test at independent uniform full angles on $[-\pi,\pi]^m$, expand the finite exponential polynomial $f=\sum_\nu a_\nu e^{i\nu\cdot\theta}$ with frequencies given by sums of gate eigenvalue differences. For $b_\nu=i\nu_i a_\nu$ and $s(v)=\prod_j\mathrm{sinc}(\pi v_j)$, the variance is
$$
 \sum_{\nu,\mu} b_\nu\overline{b_\mu}\,[s(\nu-\mu)-s(\nu)s(\mu)] .
$$
Here $\mathrm{sinc}(x)=\sin(x)/x$ continuously extended at zero. For integer frequencies and merged equal terms this is simply $\sum_\nu \nu_i^2|a_\nu|^2$. These are mathematical criteria. Computing general circuit expectations can still be hard.

**Proof of (2).** Subtract scalar centers of the generators and the observable. Commutator norm bounds and the multinomial theorem give $|\partial^\alpha g|\le A\prod_j L_j^{\alpha_j}$. Write $P_l(x)=\sum_{|\alpha|=l}c_\alpha x^\alpha$. In its mean square all terms of odd combined degree in any one coordinate vanish. Taking absolute values of the remaining coefficients and majorizing every even moment by the corresponding centered Gaussian moment with standard deviation $w_j$ gives
$$
 \|P_l\|_2^2\le
 \frac{A^2}{(l!)^2}\mathbb E\left(\sum_j L_j w_j Z_j\right)^{2l}
 =A^2\frac{\binom{2l}l}{2^l l!}R^{2l}
 \le A^2\frac{(2R^2)^l}{l!},
$$
where the $Z_j$ are independent standard normals. The first inequality follows by expanding the two copies of the $l$th power with the multinomial coefficients. Finite-dimensional exponential conjugations give an entire Taylor series. The $L^2$ triangle inequality, contraction of centering and the reverse triangle inequality for the two centered norms prove (2), since (1) is exactly the centered squared norm of the truncated polynomial. The ratio bound gives the advertised tail. Stirling's estimate makes the error at the displayed $K$ at most $n^{b-C/2+o(1)}=o(n^{-a/2})$, proving (3).

With $m=\operatorname{poly}(n)$ the number of derivatives in (1) is at most $\binom{m+K}K$, quasipolynomial for the displayed choice. This counts derivatives, not quantum measurement shots. One should retain all the covariances in (1). A single large derivative or a nonzero mean gradient is a different diagnostic.

## 2. Electronic realizations

Use orbital pairs $(a_j,b_j)$ with one fermion per pair. On that subspace write
$$
 Z_j=n_{a_j}-n_{b_j},\quad
 X_j=a_j^\dagger b_j+b_j^\dagger a_j,\qquad
 Y_j=-i(a_j^\dagger b_j-b_j^\dagger a_j).
$$
These are logical Pauli matrices on the two possible occupations, taking the modes of each pair consecutively. Products on distinct pairs commute. A penalty $P=\Delta\sum_j(n_{a_j}+n_{b_j}-1)^2$ uses only one- and two-body terms and a scalar. It vanishes on the whole working space. Use $\Delta>4$. The reference has all $a$ modes filled and all $b$ modes empty. A real logical rotation $e^{-i\theta Y_j/2}$ is an orbital rotation. Encoded controlled-Z uses a density-density phase. Conjugating it by target basis changes implements encoded CNOT. Thus all gates conserve particle number, and the displayed Hamiltonians have at most two-body interactions. The examples are synthetic electronic Hamiltonians. They make no claim about a particular molecule.

### A determinant with a sharp width threshold

Take $m$ pairs and
$$
 H=P-Z_1-\frac{1}{m}\sum_{j=2}^m Z_1Z_j .
$$
The reference is its unique ground determinant and hence is Hartree–Fock optimal. The first assertion follows by simultaneously minimizing the diagonal terms and the penalty. Rotate all $m$ pairs independently and apply the fixed CNOTs from $j>1$ into pair 1. The fixed circuit preserves the reference. Conjugation maps $Z_1$ to $\prod_j Z_j$, so
$$
 f=-\prod_j\cos\theta_j-\frac1m\sum_{j=2}^m\prod_{\ell\ne j}\cos\theta_\ell.
$$
The circuit and Hamiltonian stay fixed for both initialization choices. The neighborhood is centered at zero. For common half-width $w$, set
$$
 S_w=(1-\mathrm{sinc}(2w))/2,\qquad C_w=1-S_w .
$$
Every component has mean zero by oddness. For $0<w\le1$ the derivative terms have the same sign pointwise. Keeping the leading term for the lower bound and applying the $L^2$ triangle inequality for the upper gives for every $i$
$$
 S_w C_w^{m-1}\le\operatorname{Var}\partial_i f\le4 S_w C_w^{m-2}.
$$
At full uniform angles distinct derivative monomials are orthogonal by a lone cosine. The exact variance is $2^{-m}(1+2t_i/m^2)$ where $t_1=m-1$ and $t_i=m-2$ for $i>1$.

Since $S_w\asymp w^2$ and $-\log C_w\asymp w^2$ in the local range, a polynomial lower bound holds **if and only if** $w\ge m^{-O(1)}$ and $m w^2=O(\log m)$. In particular at $w=c/\sqrt m$ with fixed $c>0$ each variance is $\Theta(1/m)$ and the expected squared gradient norm is $\Theta(1)$. The random control has exponentially small variance in $n=2m$. Keeping a fixed positive per-angle local width eventually loses the polynomial guarantee. The example isolates gradient scaling, not a need to improve an already optimal reference.

### A nonoptimal compact reference and sharpness of the derivative order

Here $m$ is the number of independent parameter occurrences. Choose $2\le k\le m/2$, $h=\lfloor m/(2k)\rfloor$, $s=m-kh$. Use $k+s$ orbital pairs with optional inert pairs to bring the count to $m$. The Hamiltonian is
$$
 H=P+X_1X_2 .
$$
The determinant at zero is stationary against all single orbital variations, because $H$ maps it to a double excitation. Its energy is zero, while energy $-1$ is reachable. This supplies a genuine refinement direction. The determinant is not asserted to be a minimizing Hartree–Fock solution.

On each of the first $k$ pairs perform $h$ successive rotations with different independent angles, writing $T_j$ for their sum. On each remaining active pair use one angle $\theta_l$. Apply CZ gates from pair 1 to the $s$ latter pairs, then CNOTs controlled by 1 into $3,\ldots,k$. These fixed gates preserve the initial determinant. Conjugating $X_1X_2$ gives the product of $X$ on the first $k$ pairs and $Z$ on the last $s$. Thus
$$
 f=\prod_{j=1}^k\sin T_j\,\prod_{l=1}^s\cos\theta_l .
$$
This identity immediately gives the claimed reachable minimum. Successive rotations could be compiled into one per group. We specify the independent initialization in the uncompiled angles in both ensembles, so the sum has the intended convolution law.

Put $S_h^*=(1-\mathrm{sinc}(2w)^h)/2$, $C_h^*=1-S_h^*$. Every gradient component has zero mean because at least one sine group remains. For a parameter in a sine group and a single spectator angle, respectively, the exact variances are
$$
 C_h^*(S_h^*)^{k-1} C_w^s,\qquad
 (S_h^*)^k S_w C_w^{s-1}.
$$
At full uniform angles both equal $2^{-(k+s)}$, exponentially small since $s\ge m/2$. Take $w=c/\sqrt m$. For fixed $k$ the first variance is order one and the second is order $1/m$. For growing $k=o(m)$ one has $S_h^*=\Theta_c(1/k)$ and $C_w^s=\Theta_c(1)$. At $k\sim a\log m/\log\log m$ the two local variances are $m^{-a+o(1)}$ and $m^{-a-1+o(1)}$. At $k=\lfloor m/2\rfloor$ they are suppressed as $\exp[-\Theta(m\log m)]$.

All energy derivatives at zero of orders below $k$ vanish exactly. Hence gradient derivatives through order $k-2$ are identically zero in the polynomial example and also in the much flatter example with $k'=\lfloor m/2\rfloor$ at the same parameter and orbital counts. Choosing $a$ strictly smaller than a desired test exponent proves that no test using only gradient derivatives of order $o(\log n/\log\log n)$ at the center can always decide a polynomial-versus-exponential promise. This proves worst-case order sharpness of the local information used in (3). It says nothing about lower bounds on algorithms with direct access to other circuit data.

## 3. Gradient estimation and limitations

In both electronic examples each independent angle has a first-harmonic dependence. The exact parameter-shift gradient is half the difference of two energy expectations at shifts $\pm\pi/2$. Energy on the working space can be sampled with bounded outcomes (at most two in magnitude). With independent repetitions the estimator variance is $O(1/M)$ for $M$ shots per shift. Thus $O(1/V)$ shots give root-mean-square noise at most a constant times a gradient standard deviation $\sqrt V$. This is a sufficient cost for estimating individual gradients at that scale. It is not a lower bound for estimating a variance. Independent duplicate estimates at a common sampled parameter point can be multiplied to remove the additive shot-noise bias in the second moment. These sample statements do not certify progress of an optimizer, state fidelity, or quantum advantage.
