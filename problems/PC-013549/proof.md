# The power threshold for low energy near products

Write $g=b-a$, $D\ge\|H\|$ an efficiently available polynomial bound and $r=d_Y/2$.

**Results.**

* For every fixed constant $c>0$, the restriction $g\ge c D d_Y^2$ is in QMA and is QMA-complete including the allowed zero threshold. This replaces the linear sufficient scale by an arbitrarily small constant times the quadratic scale.
* For every fixed $\nu>0$, even $g\ge D d_Y^{2+\nu}$ admits a QMA(2)-complete restriction with $d_Y$ inverse polynomial and $d_N=1/2$. Here we may take $D$ equal to the term count. The two conclusions locate the boundary **in fixed powers**, without classifying every slowly varying factor or proving any separation of classes.

The background linear rule, small-gap hardness and general QMA(2) membership are from [the LEAPS paper, section 7](https://arxiv.org/abs/2510.06796). All distances here use the full trace norm.

## Upper bound

Assume $D>0$ and put $K=H/D$, $\gamma=g/D$, $\epsilon=\min(\gamma,1)$. Trivial thresholds outside the spectral interval can be decided separately. For a unit product vector $u$ the squared overlap required at YES is $1-r^2$.

### Compressing a feasible direction

Run the abstract Lanczos recurrence from $q_0=u$ for a constant $L$ chosen below. Use a positive off-diagonal convention. Stop if any next coefficient is below $\tau=\epsilon/200$. This is an existence argument for a short polynomial certificate, so the verifier does not run Lanczos on an unknown state. At every step $q_j$ is a real polynomial in $K$ applied to $u$. The diagonal and off-diagonal recurrence coefficients have modulus at most one, and divisions use numbers at least $\tau$. By the three-term recurrence the coefficient one-norm is bounded by $(4/\tau)^{L+1}$.

Let $v$ be a YES state, phased so its overlap with $u$ is positive. If the recurrence stops, project $v$ onto the computed span. Across this cut the absolute cross energy is at most $2\tau$. Otherwise, with $q_0,\ldots,q_L$ available, cut just after some $q_j$ for $1\le j<L$. The only coupling out of the prefix comes through $q_j,q_{j+1}$. For the projections $P_j$ onto these prefixes,
$$
 \sum_{j=1}^{L-1} 2|\langle P_jv,K(1-P_j)v\rangle|
 \le 2\sum_{j=1}^L |\langle q_j,v\rangle|^2 \le 2r^2.
$$
Choose $L$ so that $2r^2/(L-1)\le\epsilon/50$ for all instances, possible by the promise and $r\le1/2$. Thus for some polynomial $p$ of degree at most $L$ and polynomially bounded coefficients, the retained vector $w=p(K)u$ has norm at most one and the original overlap. Replacing the lost component by a ground-state **mixture** gives
$$
 \operatorname{Re}\langle u,w\rangle\ge\sqrt{1-r^2},\qquad
 \langle w,K w\rangle+(1-\|w\|^2)\lambda_{\min}(K)\le a/D+\epsilon/50 .
$$
This replacement pays only the cross energy. In particular it does not require a good low-degree approximation to an unknown sharp spectral projection.

### What one Merlin certifies

Guess the coefficients of $p$ and local marginal lists for three states $\rho_A,\rho_B,\omega_{AB}$. Check consistency separately for each list. For $\xi=\rho_A\otimes\rho_B$ evaluate
$$
 x=\operatorname{Re}\operatorname{Tr}\xi p(K),\quad
 y=\operatorname{Tr}\xi p(K)^\dagger p(K),\quad
 z=\operatorname{Tr}\xi p(K)^\dagger Kp(K),\quad e=\operatorname{Tr}\omega K.
$$
These expressions use only polynomially many constant-local terms (locality at most $(2L+1)k$). The verifier computes them classically from the lists by expanding the powers. All amplification of local errors is at most polynomial by the coefficient cap and term count. List consistency to any specified inverse-polynomial tolerance is in QMA. Classical guesses can be measured first. For clarity about rounded data, one can use the following direct consistency check on each list of Pauli expectations.

For a fixed list ask for many registers intended as identical copies of one state. Select a listed Pauli at random, measure it on every register, and compare the empirical mean to the claim within tolerance $\delta$. For honest copies with rounding error below $\delta/4$, failure is exponentially small in the copy count times $\delta^2$. If the list is more than $2\delta$ in sup norm from every attainable list, the average register marginal has some Pauli expectation off by more than $2\delta$. Even for entangled registers the expected empirical mean equals that expectation. Since the absolute deviation is at most two, that test fails with probability at least $\delta/2$. Randomly selecting the list and the coordinate gives an inverse-polynomial gap. This is a one-witness verification and admits ordinary amplification.

Choose $\eta=\min(\epsilon,d_N^2-d_Y^2)/10^4$. Allow slack $\eta$ in the two tests $x\ge\sqrt{1-r^2}$ and $0\le y\le1$, and require $z+(1-y)e\le a/D+\epsilon/10$. Take the moments, list tolerances and coefficient rounding sufficiently precise that passing consistent data imply those first tests with slack $2\eta$ and the energy test with slack increased by at most $\eta$ on genuine states. Honest data pass by the preceding construction. For example choose a power-of-two inverse accuracy below $\eta/100$ divided by one plus the sum of absolute expanded Pauli coefficients in the four tests and their first-order coefficient variations on the allowed box. All degrees are fixed and that bound is polynomial.

### Eliminating mixed marginal certificates

This step is needed since consistency supplies mixed states. Fix $\rho_B$ and preserve the two real numbers $x,y$ while minimizing $z$ over $\rho_A$. A minimum occurs at a pure state. At rank $d\ge2$ the real vector space of supported Hermitian variations has dimension $d^2>3$, so trace and the two real constraints leave a two-sided direction, excluding extremality. Repeat on $B$. We now have a pure product $u$ preserving $x,y$ without increasing the tested energy. Put $w=p(K)u$.

If $y\le1$, use $\sigma=|w\rangle\langle w|+(1-y)\omega$. If $y>1$, use $|w\rangle\langle w|/y$, changing the energy expression by at most $2(y-1)$. Either way
$$
 \langle u|\sigma|u\rangle \ge
 \frac{(\sqrt{1-r^2}-2\eta)^2}{1+2\eta}
 > 1-d_N^2/4,\qquad \operatorname{Tr}K\sigma<b/D .
$$
Minimize energy among states with that overlap fixed. The same supported-variation argument with only trace and overlap gives a pure minimizer. This contradicts NO, proving soundness. QMA hardness at zero threshold also follows by taking $H$ entirely on one side of the cut.

## Lower bound at every exponent above two

Take an amplified QMA(2) verifier with both errors below $10^{-6}$, padded to $T$ gates, with at least as many time steps as work qubits. Use unary legal times $0,\ldots,T$ and assign the second message to one side, everything else (including clock) to the other. Choose a rational $d_Y=T^{-p}$ with fixed sufficiently large integer $p$ and $d_N=1/2$. Write $\alpha=d_Y/(8T)$.

Use standard clock penalties for substring 01, unit input penalties on nonzero ancillas at time zero, and rejection at time $T$. On the legal clock, for time amplitudes $v_j$ the propagation energy is
$$
 \frac{\|v_1-\alpha U_1v_0\|^2}{1+\alpha^2}
 +\frac12\sum_{j=2}^T\|v_j-U_jv_{j-1}\|^2.
$$
For unary clock $1^j0^{T-j}$ implement each edge on the local patterns 100 and 110, with fixed virtual boundary bits 1 and 0 outside. The two-by-two block is the projector onto the weighted difference, with gate on the off-diagonal, zero off those patterns. At most two work bits are used. These terms preserve the legal space, so also its orthogonal complement. Illegal weight costs at least one. Input and output checks use the first and last clock bits. All terms have norm at most one.

Set $b=\alpha^2/(10^3 T)$. For completeness amplify the YES error further to at most $1/(10^5 T)$ before building the Hamiltonian. This is possible with exponential amplification in original input size and polynomial circuit size. The normalized legal history with amplitudes proportional to $1,\alpha,\ldots,\alpha$ has energy at most $b/100$ and distance at most $2\sqrt T\alpha$ to the product at time zero. Take $a=b/10$.

For soundness suppose energy is at most $b$ and the vector is within distance $1/2$ of a pure product. By telescoping,
$$
 \|v_j-\alpha U_j\cdots U_1v_0\|\le\sqrt{2Tb}\le0.045\alpha\quad(j\ge1).
$$
The total weight away from legal time zero is at most $b+T(1.045\alpha)^2<0.018$. Bad ancilla weight at zero is at most $b$. The norm of the accepting component of $U_T\cdots U_1 v_0$ is at least $\sqrt{1-0.018}-0.045-\sqrt b/\alpha>0.91$, using the rejection bound. A unit product after phase alignment is within vector distance $\sqrt{2-2\sqrt{15/16}}<0.253$ of the hypothesized vector. Project this product to time zero with correct ancillas. This leaves a subnormalized product of the two messages. Its distance from $v_0$ is at most $0.253+\sqrt b$, so it has acceptance amplitude above $0.65$. Normalizing cannot decrease it. This contradicts soundness.

The reduction uses $D=O(T)$, whereas $g$ is a positive constant times $d_Y^2/T^3$. Taking $p\nu>4$ gives $g\ge D d_Y^{2+\nu}$ for sufficiently large padded inputs. Algebraic gate entries may equivalently be approximated with total norm error below $b/100$ and the thresholds adjusted inward within the margins (for example lower the NO threshold to $0.95b$). Terms can be shrunk before rounding to keep the norm promise. This places hard instances inside the stated restriction. The general two-proof upper bound finishes the classification there.
