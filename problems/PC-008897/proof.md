# Certified two-way rates for thermal loss from binned grid syndromes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result for PC-008897

Let $Q_2(\eta,N)$ be the two-way assisted capacity in the question, in qubits per use. Put $s=(1-\eta)(1+N)$, which ranges from $1-\eta$ to $1$ in the open region of the question. We give a lower bound using every channel use, including those whose pairs are later discarded. The bounds are uniform in the following sense. A row at $s_0$ applies whenever $s\le s_0$.

| $s_0$ | Grid | Binned hashing | With adaptive recurrence |
|---:|:---|---:|---:|
| 0.30 | Hexagonal | 0.339269 | 0.360607 |
| 0.33 | Hexagonal | 0.257584 | 0.281913 |
| 0.35 | Hexagonal | 0.209557 | 0.235469 |
| 0.37 | Hexagonal | 0.167325 | 0.194244 |
| 0.40 | Hexagonal | 0.113680 | 0.141723 |
| 0.50 | Square | 0.014573 | 0.051440 |
| 0.60 | Square | 0 | 0.013369 |
| 0.75 | Square | 0 | 0.001086 |
| 0.90 | Square | 0 | 0.00001077 |

All entries are rigorous lower bounds, rounded down from integer interval computations in [verify.py](verify.py). The third column allows the parties to discard any bin. The last column includes this choice and permits the recurrence depth to vary with the bin.

Here $C=-\log_2(1-\eta)-g(N)$ denotes the signed high-energy reverse coherent information (RCI), with $g(N)=(N+1)\log_2(N+1)-N\log_2N$. Barber and Pirandola already established $Q_2>\max(0,C)$ throughout this region [in Theorem 2](https://arxiv.org/pdf/2612.37471). Their Appendix B.8 gives the explicit guarantee $C+0.002$ at $(0.97,10)$. Our comparisons concern numerical guarantees. Optimality of either protocol is open.

In particular the bounds give

$$
Q_2(0.97,10)>0.281913>C+0.0569,\qquad
Q_2(0.99,36)>0.194244>C+0.1822,
$$

where $C$ is evaluated at the respective channel. In fact, on the full strip $\eta\ge0.97$ and $0.33\le s\le0.35$ the improvement over RCI is greater than $0.0104$ qubits per use. Indeed,

$$
C=-\log_2 s-N\log_2(1+1/N).
$$

The second term is decreasing in $N$, since $\ln(1+x)>x/(1+x)$ for $x>0$. Thus $N\ge10$ on the strip gives $C\le C(0.97,10)<9/40$. Also $C(0.99,36)<3/250$. Both strict comparisons follow by clearing denominators and raising to integer powers, checked in the script. At the second channel the gain closes more than one third of the gap from RCI to the PLOB bound, since $-36\log_2(0.99)<0.54$ by $100^{1800}<2^{27}99^{1800}$.

## 1. Physical implementation

Use $[q,p]=i$ with vacuum variance $1/2$. Alice locally applies a quantum-limited amplifier of gain $1/\eta$ to the encoded oscillator before transmission. With an independent vacuum $v$ and the channel's thermal mode $e$, the output annihilation operator is

$$
a_{\rm out}=a_{\rm in}+\sqrt{1-\eta}\,(v^\dagger+e).
$$

The two noise quadratures commute and have the centered product Gaussian law with variance $s$ each. Equivalently, the dual map on Weyl operators multiplies by the classical characteristic function of that law. This gives an additive random displacement channel. Bob can increase its variance to any $s_0\ge s$ by an independent displacement. No shared entanglement is required. Below we work at the chosen variance $s_0$.

For $a,b>0$ with $ab=\pi$ and $\gamma\in\{0,1/2\}$, take lattice generators $v_1=(a,0)$ and $v_2=(\gamma a,b)$. The rectangular region

$$
\mathcal F=[-a/2,a/2)\times[-b/2,b/2)
$$

is a fundamental domain, by first reducing the vertical coordinate, then the horizontal coordinate. A physical displacement has the unique representation $z+k v_1+l v_2$ with $z\in\mathcal F$ and $k,l\in\mathbb Z$. The square choice has $a=b=\sqrt\pi$ and $\gamma=0$. The hexagonal choice has $\gamma=1/2$, $a^2=2\pi/\sqrt3$ and $b^2=\sqrt3\pi/2$. The generators in the latter case have equal length and meet at $60$ degrees.

Use a grid qubit, sending one half of a locally prepared Bell pair. In the limiting description Bob records a bin of $z$ and the Bell error is $(k\bmod 2,l\bmod 2)$. Here is a normalizable construction justifying this description. It uses the [Zak representation of grid codes](https://arxiv.org/abs/2210.09494).

Write $L=\sqrt\pi$. For the square lattice define the two components of a wavefunction on its fundamental domain by

$$
F_j(x,y)=L^{-1/2}\sum_{m\in\mathbb Z}
 e^{-iy(x+(2m+j)L)} f(x+(2m+j)L),\qquad j=0,1.
$$

Fourier series in $y$ give a unitary identification with a qubit times an $L^2$ register on the domain. For each $x,j$, multiplying by $e^{iy(x+jL)}$ reduces the transform to the ordinary Fourier basis of period $L$. Extend the pair of functions by the relations

$$
F_j(x+L,y)=F_{1-j}(x,y),\qquad
F_j(x,y+L)=e^{-iLx}(-1)^j F_j(x,y).
$$

These unitary transition rules permit any measurable fundamental domain. Displacing the oscillator by $(u,v)$ translates the functions to $F_j(x-u,y-v)$ times a common phase, as is seen by substituting $e^{iv(t-u/2)}f(t-u)$ in the series. Reducing the translated arguments back to the domain introduces the two Pauli errors given by the translation parities, up to a common phase.

For the general cell, the real matrix $S$ with columns $v_1/L,v_2/L$ has determinant one. It is a one-mode symplectic transformation, implemented by squeezing and a shear (quadratic phase in momentum). Apply the corresponding Gaussian unitary in encoding and its inverse before decoding. In square coordinates use $S^{-1}\mathcal F$ as the fundamental domain. Thus the translation indices are exactly $k,l$ above.

Encode a qubit with the same smooth normalized bump in the register for either logical value, supported in a disk of radius $\epsilon$ centered at zero. For small enough $\epsilon$ the disk lies inside both the usual square and $S^{-1}\mathcal F$. Each encoded state has finite energy. Indeed, inverse Fourier coefficients and their $x$ derivatives decay faster than any inverse power of $|m|$ by integration by parts, and vanish near the cell seams. This bounds both the squared position moment and the squared derivative norm. The fixed Gaussian transformations also preserve finite mean energy.

Measure the finite partition of the register and trace out the register. For each physical displacement away from the translated bin boundaries, a sufficiently small bump lies wholly in the correct bin with the same two parities throughout. Consequently the finite classical and Bell outputs converge in trace norm to the claimed ones by dominated convergence. If necessary a bilateral Pauli twirl makes each finite-energy conditional pair Bell diagonal. This also preserves the limiting law. For any strict target below the eventual rate, fix the bump first and take the coding limit at that fixed energy.

## 2. Cell masses

Divide the scaled interval $[-1/2,1/2)$ into $M=24$ equal intervals $I_i$. The label $(i,j)$ records the intervals containing the two coordinates of $z$ divided by $a,b$. Set $c_x=a^2/(2s_0)$ and $c_y=b^2/(2s_0)$. The four initial **unnormalized** Bell masses in this bin are

$$
w_{pq}=\frac1{2s_0}\sum_{\substack{k\equiv p\ (2)\\ l\equiv q\ (2)}}
 \int_{I_i+k+\gamma l} e^{-c_x x^2}\,dx
 \int_{I_j+l} e^{-c_y y^2}\,dy .
\tag{1}
$$

The prefactor uses $ab=\pi$. For the hexagonal lattice, write $l=q+2r$ and change horizontal index to $m=k+r$. The horizontal offset is then $q/2$ and the parity of $m$ is $p+r\bmod 2$. This is why the certificate separates the vertical index modulo **four**, including the dependence between the two errors. The square case needs only the vertical parity.

## 3. A separate stopping decision for each bin

For a vector $w$ of four nonnegative masses let $W=\sum_i w_i$. The hashing yield per original use from this bin is

$$
H_+(w)=W[1-H_2(w/W)]_+,
$$

where $H_2$ is Shannon entropy in bits and the yield is zero at $W=0$. This uses the [Bell-diagonal hashing protocol](https://arxiv.org/abs/quant-ph/9604024). To take an additional recurrence step, put masses $A,D$ on labels $00,01$ and $B,C'$ on $10,11$. Any permutation is available by a local Pauli translation and a bilateral Clifford operation fixing the target Bell pair. The affine group on two binary coordinates realizes all 24 permutations.

On two independent pairs in the bin, use a bilateral CNOT and compare the two target measurements in the computational basis. Retain the control only for agreement. Agreement means the two bit-error labels coincide. The retained bit label is the common one and the phase label is the XOR of the two phase labels. Hence the next masses, including both the success probability and the two input pairs consumed, are

$$
T(w)=\frac1{2W}(A^2+D^2,\ 2AD,\ B^2+C'^2,\ 2BC').
\tag{2}
$$

In each bin consider depths zero through 14, ordering $(A,B,C',D)$ by descending certified lower endpoints each time, and choose the largest certified hashing yield. Any ordering is operationally valid. There is no assumption that the ordering or depth globally optimizes distillation. Different bins may stop after different numbers of steps. In particular the procedure can exploit a bin even when its initial hashing yield is zero.

The bound is the sum of these yields over bins. To justify this accounting, first fix the choices and permutations. For each finite-depth stage disjoint pairs give independent trials conditional on the retained labels. With high probability one obtains at least the expected asymptotic fraction minus an arbitrarily small allowance. Keep prescribed slightly smaller counts and abort to a fixed output on any shortage. The number of bins and steps is fixed, so all shortages and hashing errors together vanish. Summing over bins counts disjoint channel uses. The finite-depth expressions are continuous in the initial masses, including zero mass by the bound $H_+(w)\le W$ and $\sum T(w)\le W/2$. Thus the limiting rates follow from the finite-energy construction by fixing a successful protocol for each strictly smaller target. The distilled Bell pairs enable qubit transmission by teleportation.

## 4. Integer certificate

Run `python3 verify.py` with the standard library. No floating-point quadrature, entropy evaluation or bin sampling is needed.

* The program encloses $\pi$ by Machin's identity and the alternating arctangent series. It encloses $\sqrt3$ by integer square root. The scale is $D=10^{27}$. All divisions used in bounds round outwards.
* Each one-dimensional mass uses a lower integral with the larger certified coefficient and an upper integral with the smaller one. For $u\ge0$ the primitive is
  $$
  \int_0^u e^{-cx^2}\,dx=u\sum_{k\ge0}\frac{(-cu^2)^k}{k!(2k+1)}.
  $$
  The term magnitudes are propagated with enclosing integer arithmetic and extra guard digits. Once $k>cu^2$, the remaining terms decrease. The first omitted upper magnitude bounds the alternating remainder. Oddness gives the primitive at negative arguments.
* Both horizontal (after reindexing) and vertical sums retain indices from $-8$ through $8$. The omitted intervals for each one-dimensional class are disjoint and lie at $|x|\ge8$. All $c\ge5/4$. The missing integral is at most $2\int_8^\infty e^{-5x^2/4}\,dx<2(2/5)^{80}<1/D$, using $x^2\ge8x$ and $e>5/2$. The upper mass receives an extra unit. The program also checks that the total mass interval contains one.
* Given lower and upper masses $u_i/D,v_i/D$, let $a'=\sum_i u_i$ and $b'=\sum_i v_i$. Each probability is at least $\lfloor D u_i/b'\rfloor/D$. To upper bound the negative logarithm of this number, rescale by a power of two to $z\in[1,2)$ and lower bound $\ln z$ with 14 nonnegative terms of $2\operatorname{atanh}((z-1)/(z+1))$. The upper bound for $\ln 2$ uses the same series at $1/3$ plus a geometric tail. Multiplication by the upper masses bounds the weighted entropy from above. Subtracting it from $a'/D$ gives a lower yield. The recurrence encloses (2) using the opposite denominator endpoints. Stopping early when an interval is too small to evaluate only removes optional depths.

This establishes achievable rates under the stated LOCC model. The [PLOB upper bound](https://arxiv.org/abs/1510.08863) is $C-N\log_2\eta$. Its attainability with [completely PPT-preserving operations](https://arxiv.org/abs/2610.26783) leaves a gap for the LOCC capacity in PC-008897.
