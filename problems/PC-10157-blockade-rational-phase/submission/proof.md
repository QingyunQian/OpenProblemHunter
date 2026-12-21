# Exact rational-phase obstruction and a two-pulse CZ at finite Rydberg blockade

A leakage-free entangling pulse for a symmetric driven pair, assuming individual rotations and an idle cavity during the gate.

In the finite-blockade three-level model every exactly returning global square pulse with rational conditional phase in turns has denominator dividing three. A nontrivial third is attainable at explicit parameters, and two copies interleaved with local gates give exact CZ, optimal in the class of individually returning pulses. The combined cavity experiment is still required.

## Revival arithmetic

Take logical 0 dark, logical 1 coupled to a Rydberg state with real matrix element $g\ne0$, detuning $d$ and doubly excited shift $B$. Scale angular frequencies by $2\pi/T$ for duration $T$, so evolution is $\exp(-2\pi iH)$. The single-active block and symmetric double-active block are

$$H_1=\begin{pmatrix}0&g\\g&d\end{pmatrix},\qquad H_2=\begin{pmatrix}0&\sqrt2g&0\\\sqrt2g&d&\sqrt2g\\0&\sqrt2g&2d+B\end{pmatrix}.$$

In both tridiagonal blocks the first vector is cyclic since the subdiagonal never vanishes. Exact return therefore requires all eigenphases equal within each block. In particular $d^2+4g^2=k^2$ for a positive integer $k$. The product of the two single-active return phases is $\exp(-2\pi i d)$ by the determinant. Thus after local corrections the conditional phase is $\exp(-2\pi i x)$, where the eigenvalues of $H_2-dI$ are $x,y=x+p,z=x+p+q$ for positive integers $p,q$.

Let $S,E,P$ be their elementary symmetric functions of orders one, two, three. Direct expansion gives

$$S=B,\quad E=-k^2-dB,\quad 2P=-(k^2-d^2)B.$$

Eliminating $d$ without division gives

$$(E+k^2)^2-k^2S^2-2PS=0.$$

As a polynomial in $x$ the coefficients are integers and the leading coefficient is $9-6=3$. The rational root theorem gives the obstruction, with no large-blockade limit. In particular one pulse cannot make CZ even up to local unitaries. A controlled phase makes a maximally entangled state from a product only if its phase is minus one, since the pure-state concurrence is twice the absolute coefficient determinant and the product of the four local input amplitudes is at most $1/4$.

## Exact witness and composition

Use $k=3,p=4,q=3$, $x=-5/3$, $d=-13/9$, $g^2=140/81$, $B=6$. The shifted eigenvalues are $(-5,7,16)/3$ as verified by the three coefficients. Thus the remaining phase is $\exp(-2\pi i/3)$. On plus inputs the concurrence is $\sqrt3/2$.

Remove local diagonal phases and absorb a control phase to implement a controlled target rotation through $2\pi/3$. Conjugate its target by local rotations to set the axis. Two such controlled rotations with axes of dot product $1/3$ have active-block half trace $\cos^2(\pi/3)-(1/3)\sin^2(\pi/3)=0$. Their product in SU(2) has eigenvalues $\pm i$ and is conjugate to Z up to a control phase. This proves the pulse count in the specified model.

With a measured positive shift in angular frequency units set $T=12\pi/B_{\rm physical}$. The result requires a coherent finite interaction and allows transient double excitation. For each pulse an operator-norm Hamiltonian error in scaled units bounded by $\epsilon$ costs at most $2\pi\epsilon$ in unitary norm by Duhamel integration. Decay, cavity dressing, motional variation and local errors require separate budgets. A test would prepare plus inputs and verify Bell fidelity above one half after the composed gate and local basis changes, then independently verify atom-photon entanglement on each of the same two sites in interleaved trials. No photon interface is inferred from the Hamiltonian calculation.

## Sources

[Physics Commons PC-10157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10157) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/4836638b38cae1f5a3b3a03133e96dcbc83e678f/data/commons/p/507.json)

Background abstract — A quantum-network register assembled with optical tweezers in an optical cavity (https://arxiv.org/abs/2407.09109)
