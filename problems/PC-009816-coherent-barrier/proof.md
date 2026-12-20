# An equivalence between coherent energy barriers and ground-space circuit distinguishability

Qingyun Qian and Huai-Ming Yu

## Statement

Use the allowed gates in PC-9816, including a mobile constant-dimensional work register. A polynomial circuit $U$ need not preserve the code. Initialize its work to zero and put $Q=P\otimes|0\rangle\langle0|$. Define
$$
 \delta(U)=\inf_{z\in\mathbb C}\|QUQ-zQ\|.
$$
For a family of the specified Hamiltonians the following are equivalent, allowing polynomial lengths and any fixed additional constant workspace.

1. Some ground input and circuit meet the two final inequalities, with no energy constraint.
2. There are circuits with $\delta(U)\ge1/\mathrm{poly}(N)$.
3. For any fixed $b>0$ there are circuits meeting the final inequalities and with maximum expected energy above the ground energy at most $N^{-b}$.

This also applies without local topological order. Length and local unitary choices are existential, as in the question.

## Endpoint implies distinguishability

In (1) the joint success projection onto ground vectors perpendicular to the starting vector has probability at least $2/3-1/3=1/3$. In some final work basis component the norm of this projection is at least $1/\sqrt{3a}$ for work dimension $a$. Rotate that component to zero after the circuit. Applied to the starting vector the perpendicular component of the compression cannot be canceled by any scalar. This proves (2). Clearly (3) implies (1).

## An exact ground reflection with constant work

Let $R=2Q-I$. The tests are the commuting local ground projectors and the initial work condition. On one scratch qubit implement any prescribed $SU(2)$ matrix conditional on all tests passing. For one test this is an allowed controlled local operation. Recursively split into halves and take the commutator of the conditional operations for the two halves. On each simultaneous eigenspace this is identity unless both pass. Every desired matrix is a commutator, since after diagonalization $e^{i\theta Z}=[e^{i\theta Z/2},iX]$ in the multiplicative convention. The length for the padded balanced tree is quadratic in the test count. The matrix $-I$ gives $-R$ on the system with scratch unchanged. A controlled version can include a separate flag test. This argument concerns implementation complexity. We will only run these circuits on a small-amplitude branch.

## A low-energy simulation of a compressed Hamiltonian

One of the Hermitian parts of $U$ and $iU$ has spectral diameter at least $\delta(U)$ on $Q$ after compression. Otherwise subtracting the two spectral midpoints contradicts the definition by the triangle inequality. Denote the chosen phased unitary by $V$, its Hermitian part by $H$, and put
$$
 H_0=(H+RHR)/2 .
$$
It commutes with $Q$, with the desired compression. Let $g$ be its spectral diameter on $Q$. Starting with the equal superposition of two extreme eigenvectors there, time $\tau=\pi/g$ produces an orthogonal vector still in $Q$. These vectors have work zero. Choosing an initial ground state requires no preparation circuit.

Use another flag in state zero and the skew generators in flag block order
$$
 A(W)=\begin{pmatrix}0&-W^\dagger\\W&0\end{pmatrix},\qquad B=A(I).
$$
Their exponential $e^{sA(W)}$ is implemented by the flag-one controlled $W^\dagger$, a flag rotation by $s$, then the flag-one controlled $W$. This is exact. The zero block of $[A(W),B]$ is $W-W^\dagger$ and the commutator is block diagonal. For $W=-iV$ and $W=-iRVR$ concatenate the two group commutators
$$
 e^{sA(W)} e^{sB} e^{-sA(W)} e^{-sB}.
$$
Their product differs from the exponential of the sum of the two Lie commutators times $s^2$ by $O(s^3)$ in norm, uniformly in dimension. This follows by expanding all eight factors to second order, with tail bounded by $\sum_{j\ge3}(8|s|)^j/j!$ plus the exponential comparison tail. Its ideal zero block is $e^{-4is^2H_0}$.

Take $m$ identical steps and $s=\sqrt{\tau/(4m)}\le1$. At step boundaries the state differs by at most $O(ms^3)$ from the ideal evolution. Inside each step the ideal starting state has zero flag-one amplitude. There are at most eight rotations, each changing a state by at most $s$, and every other elementary gate fixes a flag-zero input. In particular the **entire** reflection implementation, down to its elementary gates, is controlled on that flag. This includes the scratch rotations, with the signs of the two $-R$ factors canceling. Thus at every intermediate time the distance to a ground state with zero flags is at most $O(ms^3+ s)$. No factor proportional to the depth of $U$ is needed for this estimate.

The shifted physical Hamiltonian is positive with norm at most the number of nonconstant terms, $O(N)$. Its expectation is at most $O(N(ms^3+s)^2)$ by annihilation of the comparison state. Since $\tau$ is polynomial, polynomial $m$ makes this smaller than $N^{-b}$ and the final norm error below $1/10$. The endpoint probabilities then have the required margins. Extra controls are all on constant workspace and preserve the original spatial radius. This proves (3).

## Consequences

If even one state of the ground space has a polynomial preparation circuit with constant clean workspace, conjugate the product-input reflection by that circuit. Its compression has eigenvalues of both signs. The conclusion persists for sufficiently small constant preparation error by continuity of rank-one projectors. More generally a circuit with outcome probabilities differing by an inverse polynomial on two ground states suffices, by uncomputing a phase on its outcome. Conversely a negative family for the ancillary version must be indistinguishable even to such polynomial circuits. This leaves a question of circuit complexity. Local topological order alone has not been shown here to supply the circuit. The small expected energy does not control the largest energy present with nonzero amplitude or imply a thermal lifetime bound.

## Sources

- [PC-9816](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9816)
- [Landon-Cardinal and Poulin, Local topological order inhibits thermal stability in 2D](https://arxiv.org/abs/1209.5750)
- [Gharibian and Sikora, Ground state connectivity of local Hamiltonians](https://arxiv.org/abs/1409.3182)
- [Classifying 2D topological phases](https://arxiv.org/abs/2405.17379)
