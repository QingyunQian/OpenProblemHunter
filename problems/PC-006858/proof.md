# Verifying a universal dissipative simulator by local tests of a mixed history

I use the choice of family in PC-6858 and the steady-state option. The construction below has a unique rank-two stationary density, a bounded local Lindblad generator and polynomial relaxation from arbitrary inputs. The tested observable is a single physical $Z$. The verifier never computes the simulated circuit output. The tests certify the actual stationary density in this family, so a correct answer cannot require trusting the noise model of a device.

## Register and jumps

Use $M$ times $0,\dots,M-1$, represented by $M-1$ clock bits in the strings $1^t0^{M-1-t}$. Let $n$ clean data bits include all workspace and an output bit $o$. There is one additional bit $d$, to be mixed with target $\tau=\mathrm{diag}(3/4,1/4)$. Let $V_t$ be circuit prefixes, $V_0=I$. Until the final gate leave $d,o$ alone. At that gate xor both the circuit's answer bit and $d$ into $o$. Write $W=\sum |t\rangle\langle t|\otimes V_t$ on legal clocks and $|s\rangle=M^{-1/2}\sum_t |t\rangle$. The target is
\[
 \rho_*=W(|s\rangle\langle s|\otimes |0^n\rangle\langle0^n|\otimes\tau)W^\dagger.
\]
If the circuit answer has expectation $z$ in the $Z$ basis then
$\mathrm{Tr}(\rho_* Z_o)=1-1/M+z/(2M)$.
The mixed bit affects the signal. Estimation with inverse polynomial error suffices.

Use the sum of dissipators $J\rho J^\dagger-\{J^\dagger J,\rho\}/2$ for these jumps.

1. On each adjacent clock pair send $01$ to $00$ with the matrix unit.
2. On each time edge $t,t+1$ conjugate $|+\rangle\langle-|\otimes I$ by $W$, where $|\pm\rangle=(|t\rangle\pm|t+1\rangle)/\sqrt2$. Implement this on the two local patterns $100,110$ with fixed sentinel bits 1 and 0 at the ends. The off-diagonal blocks require just $V_{t+1}V_t^\dagger$ or its inverse, and diagonal blocks only the local pattern. This defines the jump also on illegal clocks.
3. For each clean bit $i$ choose a time $s_i$ before its first use. At its local clock wall $10$ apply $|0\rangle\langle1|_i$ conditionally, with zero jump off that pattern. In the legal undressed frame this is $|s_i\rangle\langle s_i|\otimes |0\rangle\langle1|_i$.
4. Use the four jumps $W(\sqrt{\tau_{aa}}|a\rangle\langle b|_d)W^\dagger$ with identities suppressed. These are strictly local. Conjugate the bare jump by the final controlled xor from $d$ to $o$ conditional only on the last clock bit, since that bit detects the final time on legal strings. In the undressed frame these jumps sum to the generator of replacement of $d$ by $\tau$ at rate one.

A fixed-dimensional layout suffices. Compile to a nearest-neighbor line circuit with at most one adjacent gate per layer. Lay consecutive rows of fresh data sites out on a rectangular grid, one row per layer, swapping each live wire to the next row after its layer. Thread a separate adjacent clock track back and forth in row order. On the pass over each column visit the gate before moving its participants, then swap the old-row wire into the new row. A two-wire gate is performed at the first of its sites visited. Give each fresh physical bit a separate clock checkpoint immediately before its first interaction, inserting identity edges as needed. The initial row is initialized on its first sweep before each use. Reserve the final output and mixed sites next to the last answer location. Constant spacing and an extra track layer suffice for distinct clock and data sites. Each physical bit meets a bounded number of operations, the range and local strengths are bounded, and the volume and $M$ grow polynomially. This construction avoids a nonlocal fanout of the initial clock test.

## Convergence including illegal inputs

For a clock word use the diagonal potential $\sum_{j=1}^{M-2}(M-j)\mathbf1_{01\text{ at }j,j+1}$. All jumps except the first group preserve the potential since $100\leftrightarrow110$ changes no occurrence of $01$. Repair removes a defect or moves it one place to the right. Thus its expectation decays at least as fast as $\exp(-t/M)$ times $M^2$. Illegal probability is bounded by that expectation. Projection and normalization on the legal space cost trace distance at most the square root of this probability (by projecting a purification). The legal space is invariant. This gives a polynomial burn-in for any specified error.

On the legal space undo $W$. The mixed-bit reset commutes with the remaining evolution and leaves error at most $e^{-t}$ from the product with $\tau$. In the remaining state use $P=|s\rangle\langle s|$, $N_1=\sum_i |1\rangle\langle1|_i$ and $D=\sum_i\langle |s_i\rangle\langle s_i|\otimes |1\rangle\langle1|_i\rangle$. Then
\[
 \partial_t\langle N_1\rangle=-D,\qquad
 \partial_t\langle P\rangle\ge
 \frac{2}{M^3}(1-\langle P\rangle)-\sqrt{nD}.
\]
Indeed each edge gains $2/M$ times its minus probability. The sum of minus projectors is half the path Laplacian with nonzero gap $1-\cos(\pi/M)\ge M^{-2}$. Each initialization gain is positive and the anticommutator loss is at most the square root of its defect probability by Cauchy–Schwarz. Integrating to time $T$ gives
\[
 \bar D\le n/T,\qquad \bar e=\overline{1-\langle P\rangle}
 \le (M^3/2)(1/T+n/\sqrt T).
\]
Replacing a state by $P\otimes$ its data marginal changes trace distance by at most $2\sqrt e$ by the purification estimate and a partial trace. Thus $\langle N_1\rangle\le M(D+2n\sqrt e)$. The missing overlap with the pure clean history in the undressed frame is at most $e+\langle N_1\rangle$. That pure state is stationary. Contractivity and averaging over earlier times imply final trace distance at most
\[
 \sqrt{\bar e+M(\bar D+2n\sqrt{\bar e})}
\]
on clock and clean bits. Together these bounds prove polynomial convergence and uniqueness. A free input choice was used nowhere in the convergence guarantee.

## Classical certificate and adversarial soundness

Let $H$ be the sum of $J^\dagger J$ over the **first three** groups. Also test the three dressed Pauli operators of $d$ using the last-bit construction, and $Z_o$. All are sums of polynomially many bounded-weight Pauli strings with polynomial total absolute coefficient weight. If $h=\langle H\rangle\le1/2$, illegal probability is at most $h$. Each term respects the legal/illegal decomposition, so the normalized legal state has energy at most $2h$. In the undressed frame it obeys $e\le2M^2 h$, $D\le2h$. Its missing clean history overlap is at most
\[
 f(h)=2M^2h+M(2h+2n\sqrt{2M^2h}).
\]
On projecting the original state to the two-dimensional history subspace and normalizing, the trace distance cost is at most $\delta=\sqrt{h+f(h)}$ for sufficiently small $h$. If each dressed Pauli mean was within $b$ of $(0,0,1/2)$, the projected logical bit has each component within $b+2\delta$. The entire original state therefore has distance at most $\delta+\sqrt3(b+2\delta)/2$ from $\rho_*$. Without the signed logical tests energy zero would allow even a pure wrong branch.

Fix tolerance $0<\epsilon<1$. Choose inverse polynomial $b,h_0>0$ making the last bound at $h_0,b$ at most $\epsilon/8$, for example by halving the thresholds until it holds. The reported scalar $y$ is fixed before verification. For each new prepared register choose a fresh independent Pauli test **after preparation**, using the trusted single-site readout. Estimate the five quantities $H$, three logical means and $Z_o$ to errors at most $h_0/4,b/4,\epsilon/8$ respectively. Accept when the energy estimate is at most $h_0/2$, logical deviations at most $b/2$, and the last estimate within $\epsilon/2$ of $y$.

One implementation draws the quantity uniformly and a string proportionally to absolute coefficient, returning five times the signed total weight times the observed product to that estimator and zero to the others. Conditional expectations equal the five expectations on the same conditional pretest state. Scores are polynomially bounded. Azuma–Hoeffding therefore suffices with polynomially many registers and logarithmic dependence on inverse failure probability, including adaptive preparations or entanglement across rounds. All estimates refer to the common empirical mean of the conditional density operators. For those estimates within tolerance, acceptance implies
$|y-\mathrm{Tr}(\rho_* Z_o)|\le\epsilon/2+\epsilon/8+\epsilon/4<\epsilon$.
Conversely sufficiently accurate preparations (e.g. mean energy at most $h_0/4$, logical errors at most $b/4$ and mean readout error at most $\epsilon/8$) with report error at most $\epsilon/4$ pass. Trace distance accuracy inverse polynomial in all parameters suffices by the polynomial operator norm bounds. Coefficients of a fixed universal gate set can be rounded far below the test tolerances with polynomial precision, or the estimates can use half the stated statistical errors and reserve the remainder for rounding.

As with measurement-only verification, a register must be committed before the random basis choice. Allowing the device to replace it after learning all tests would defeat the stated preparation/readout separation. The construction verifies this designed family and its reported observable. A black-box certificate for every preassigned Lindbladian is a different quantifier.
