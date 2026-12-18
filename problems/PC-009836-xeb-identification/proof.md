# How much gate error does ordinary linear XEB identify?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou)

## 1. Answer

For [PC-9836](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/2dc91a23b1ada28ac88a9923064caac698288a3b/data/commons/p/491.json), there is no unconditional conversion. Even perfectly known scores at **all** depths fail to determine mean physical gate infidelity. We give a positive result and matching worst-case precision for a specified regime.

* Use independent identically distributed steps and stationary gate-dependent Markovian noise. A step can be a single randomly located gate or a random layer. For an ideal moment gap $g$ and mean induced noise norm at most $\epsilon\le g/16$, a ratio of ordinary depth averages divided by their respective ideal values estimates mean step infidelity. The error is at most $2\epsilon^2/g$ plus an explicit finite-depth term given below. The latter contains a factor $\epsilon$ and vanishes for noiseless gates even before mixing.
* The order $\epsilon^2/g$ cannot be improved uniformly, even by observing every circuit's output law, already for one-qubit gate-dependent stochastic Pauli errors with perfect preparation and measurement. In contrast, with coherent errors even a noiseless-looking curve can hide all the infidelity.

This uses the mixed-moment approach of [filtered randomized benchmarking](https://arxiv.org/pdf/2212.06181). The short-depth problem with ratio estimates motivates [Köhne et al.](https://arxiv.org/pdf/2610.11540), who develop different filters. We analyze the ratio itself and exhibit a matching physical ambiguity. The gauge issue is related to [Carignan-Dugas et al.](https://arxiv.org/abs/1804.01122) and [Chen et al.](https://arxiv.org/abs/2206.06362).

## 2. Target, assumptions and finite-depth bound

Let $D=2^n$ and $\mathcal U$ be conjugation by one random ideal step. Its implementation is $\mathcal N_U\mathcal U$ with arbitrary step-dependent CPTP $\mathcal N_U$. Assume exact input $P_0=|0^n\rangle\langle0^n|$ and computational readout $P_x$. Write $S_m$ for the population linear XEB averaged after $m$ steps and $I_m$ for the same average with ideal implementations. Let
$$
\bar r=\mathbb E_U[1-F_{\rm avg}(\mathcal N_U,\mathrm{id})],\qquad
\mathbb E_U\|\mathcal N_U-\mathrm{id}\|_{2\to2}\le\epsilon .
$$
Here the norm is induced by the Hilbert–Schmidt norm. The target uses fidelity on the whole register. If each error acts on just a fixed local dimension $h$ tensored with identity, the local infidelity is the global one times $h(D+1)/(D(h+1))$, by equality of entanglement fidelities. For layers the target is the layer infidelity.

Work on traceless Hermitians tensored with all Hermitians, complexifying for resolvents. Define
$$
T_0=\mathbb E(\mathcal U\otimes\mathcal U),\qquad
T=\mathbb E(\mathcal U\otimes\mathcal N_U\mathcal U).
$$
For a real orthonormal basis $F_j$ of traceless Hermitians put $e=\sum_j F_j\otimes F_j/\sqrt{D^2-1}$ and $P=ee^*$. Assume
$$
\|T_0-P\|\le1-g,\qquad 0<g\le1,\qquad 0\le\epsilon\le g/16 .
$$
This is a singular gap on a specified space, verifiable from the ideal distribution. It is not assumed for every architecture. One may take iid blocks as steps, changing the physical target to block error. The second factor retains the identity to cover nonunital channels.

Use
$$
Z_m=S_m/I_m,\quad
\widehat r_m=\frac{D-1}{D}(1-Z_{m+1}/Z_m),\qquad
\alpha=\frac{D-1}{D+1},\quad K=\sqrt D(D+1).
$$
Only use nonzero denominators. For $j=m,m+1$ put
$$
q=\frac{1-g/2}{1-2\epsilon}<1,\qquad
B_j=\frac{\alpha K\epsilon}{|I_j|}\left(\frac5{g^2}+2j+\frac{5K}{g}\right)q^j .
$$
Then
$$
\boxed{\quad
|\widehat r_m-\bar r|\le
\frac{D-1}{D}\left(\frac{2\epsilon^2}{g}+
\frac{B_m+B_{m+1}}{|Z_m|}\right).
\quad}
$$
The denominator $|Z_m|$ in this bound may instead be replaced by $1-5K\epsilon/g-B_m$ whenever the latter is positive. This gives an a priori depth choice. For example, with $5K\epsilon/g\le 1/4$, take $m$ large enough that both $B$ terms are at most $\min(1/4,\epsilon^2/g)$, for total error at most $6\epsilon^2/g$. Such depths exist since $I_j\to\alpha$. This is a sufficient condition. The measured-signal version can be more useful when $K$ is large.

For stochastic Pauli noise with nonidentity probability $p_U$, the induced norm is at most $2p_U$ and $\bar r=D\mathbb E p_U/(D+1)$ by the pure-state second moment. Thus a budget on the physical error controls $\epsilon$ linearly. In this regime the systematic error is second order for fixed gap after mixing. This interpretation need not apply to coherent errors.

## 3. Proof of the upper bound

Set $u=D\sum_x (P_x-I/D)\otimes P_x$ and $v=(P_0-I/D)\otimes P_0$. Independence gives $S_m=u^*T^m v$ and $I_m=u^*T_0^m v$ by expanding the probabilities. Direct contraction gives $u^*Pv=\alpha$ and $\|u\|\|v\|=\alpha K$. Each ideal tensor action fixes $e$ on both sides, and $\|T-T_0\|\le\epsilon$. Moreover
$$
p=e^*Te=\frac{\mathbb E\operatorname{Tr}_{\rm super}(\mathcal N_U)-1}{D^2-1}
=1-\frac{D}{D-1}\bar r.
$$
Indeed contraction with $e$ averages the diagonal entries on traceless inputs, the remaining normalized identity diagonal is 1 by trace preservation, and integrating the pure input twice gives $F_{\rm avg}=(\operatorname{Tr}_{\rm super}\mathcal N+D)/(D(D+1))$ by the symmetric projector formula.

On both circles $|z-1|=g/2$ and $|z|=1-g/2$ the ideal resolvent has norm at most $2/g$ by splitting off $P$ and summing the geometric series on its complement. By the perturbation series the noisy resolvent has norm at most $(2/g)/(1-2\epsilon/g)$, and their difference has norm at most $5\epsilon/g^2$. The same bounds hold on the straight interpolation of the operators. The two disjoint interiors therefore retain the ideal eigenvalue counts. A single simple real eigenvalue $\lambda$ lies near 1 with spectral projection $\Pi$. Its reality follows from conjugation. Integrating on the first circle gives $\|\Pi-P\|\le5\epsilon/g$.

In the splitting $e\oplus e^\perp$ the complementary block has norm at most $1-g+\epsilon$, and both off-diagonal blocks have norm at most $\epsilon$. The Schur complement first gives $|\lambda-p|\le\epsilon^2/(g/2-\epsilon)$, so $|\lambda-1|\le2\epsilon$. Repeating gives $|\lambda-p|\le\epsilon^2/(g-3\epsilon)\le2\epsilon^2/g$. Also $\lambda\le1$: on the full operator space the mixed moment is an average of tensor products of channels, hence CPTP, with spectral radius at most one, and the space in use is invariant.

Put $R_j=T^j-\lambda^j\Pi$, $R^0_j=T_0^j-P$. Integration on the second circle gives
$$
\|R_j-R_j^0\|\le (5\epsilon/g^2)(1-g/2)^j .
$$
Also $\|R_j^0\|\le(1-g)^j$ with the zeroth power interpreted as one. Write $A=u^*\Pi v/\alpha$, so $|A-1|\le5K\epsilon/g$. The cancellation responsible for the finite-depth bound is
$$
Z_j/\lambda^j-A=\frac{u^*(\lambda^{-j}R_j-A R_j^0)v}{I_j}.
$$
Use $1-\lambda^j\le2j\epsilon$ and $\lambda\ge1-2\epsilon$ to bound the right side in modulus by $B_j$. Taking differences at consecutive depths yields the two denominator versions of §2. This argument needs no reversibility or diagonalization of the complementary block.

For finite data, draw independent circuits with one shot each at each depth. A sample $Dp_C(X)-1$ has range length $D$. With $N_j$ draws the two sample means differ from the population means by at most $d_j=D\sqrt{\log(4/\delta)/(2N_j)}$ simultaneously with probability at least $1-\delta$ by Hoeffding. Divide the corresponding intervals by the known $I_j$ and propagate the ratio by interval arithmetic. Enlarge the resulting error interval by the systematic bound using the smallest possible $|Z_m|$ in its interval, or the a priori version. If the denominator interval crosses zero this ratio prescription is inconclusive. This is a confidence guarantee without a claim of efficient sampling at arbitrary width.

## 4. Matching obstruction for stochastic Pauli errors

For any $0<g\le1$ and $0<\epsilon\le g/16$ set $\beta=\epsilon/(2g)$, $a=1-\beta$, $s=1-\beta/4$. With probability $1-g$ do nothing and otherwise use a uniform one-qubit Clifford. The uniform average on the moment space is $P$: averaging signs kills unmatched axes and averaging permutations equalizes the three matching ones. Thus the gap is exactly $g$.

Model 1 uses a perfect idle and, in the uniform draw, depolarization with Bloch multiplier $a$ after the Clifford. Model 2 conjugates every implemented Bloch matrix by the same similarity $W=\operatorname{diag}(s,1,1)$ on $X,Y,Z$. The idle is unchanged. For a Clifford rotation $R$, the post-gate error is $aWRW^{-1}R^{-1}$, diagonal with eigenvalues either all $a$, or a permutation of $as,a,a/s$. These are physical stochastic Pauli channels. In the latter case the smallest signed numerator for a nonidentity Pauli probability is $1+as-a-a/s=\beta-a(1/s-s)\ge0$, since $a\le s$ and $1-s^2\le\beta/2$. The identity probability is positive. The norm distance from identity is at most $1-as\le2\beta$. Both models meet the mean budget. If the identity must have a single noise channel, merge its two draws by conditional averaging in each model. This preserves the similarity and cannot increase the budget.

The similarity telescopes through every gate sequence and fixes both the initial and measured $Z$ axis. Hence even the circuit-conditioned outcome distributions coincide. The physical average errors differ: a uniform Clifford moves the $X$ axis off itself with probability $2/3$ (axis signs ignored). The qubit formula in §3 gives
$$
\bar r_1=g\beta/2,\qquad
\bar r_1-\bar r_2=\frac{ga}{9}(s+1/s-2)
=\frac{ga\beta^2}{144s}\ \ge\ \frac{\epsilon^2}{1152g}.
$$
Any estimate based on the entire data has worst-case absolute error at least $\epsilon^2/(2304g)$ for one of the two models, also in expectation for randomized estimators. Together with §2 this proves the order of the minimax error in the small-budget regime at fixed width already for qubits. The lower bound is a worst-case result over allowed experiments, not a claim about every particular architecture.

This example also gives a depth check. For both models
$$
I_m=\tfrac13+\tfrac23(1-g)^m,\qquad
S_m=\tfrac13(1-g\beta)^m+\tfrac23(1-g)^m .
$$
Indeed model 1 has mixed operator $(1-g)I+gaP$ on the paired traceless sector contributing to the signal. At depth zero to one the ideal-normalized estimate is $g\beta/[2(3-2g)]$ instead of $g\beta/2$ in model 1. The bias is first order for fixed $g<1$. The limiting ratio gives precisely model 1's error, leaving the irreducible second-order ambiguity in model 2.

## 5. Without the stochastic or small-norm assumptions

Even a perfect-looking curve does not imply small relative infidelity. Use a perfect implementation in one case and implement every $U$ as $VUV^\dagger$ in the other, with a common diagonal unitary $V$. The complete circuit probabilities agree on computational input and measurement. Gate infidelity is positive whenever the commutator is nonscalar in the sense that $VUV^\dagger$ differs from $U$ by more than a phase. For example take the above Clifford ensemble and a nontrivial arbitrarily small $Z$ rotation. The $X$ gate has this property. The same construction with a product of diagonal single-site rotations preserves gate locality at any width. The decay parameter is operationally meaningful under the visibility conditions of §2, but the translation to physical mean gate error needs the stated error control.
