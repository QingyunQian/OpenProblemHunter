# Two NP barriers and a commuting-plus-bounded-residual normal form

[PC-9845](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9845)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

A separating stabilizer witness exists if the gap exceeds (1+√2) times the allowed YES shortfall from the Pauli budget. More generally it suffices to keep logarithmically many exceptional strings after deleting less than half the gap in weight, with all remaining ordinary strings commuting. Amplifiability itself gives a polynomial-time commuting-plus-residual decomposition of residual weight O(1/t) on YES instances. We do not decide QMA-hardness in the remaining regime.

## Argument

We take the explicit local input and standard polynomial-precision promises of PC-9845. Combine equal strings, put their signs in $P_i$, and write $H=\sum_i w_i P_i$ with positive weights summing to W. The two barriers concern different promises. In the first we place a numerical constraint on the input family. In the second we bound the number of exceptional strings without bounding their weight. Neither requires the amplified operator as input. See [Natarajan and Nirkhe](https://arxiv.org/abs/2403.13084) for the amplification issue.

### What the amplification forces

Write $g=b-a$, $D=W-1+a$. On YES, $D\ge0$ and there is a state with
$$
 \sum w_i(1-x_i)\le D,\qquad x_i=\langle P_i\rangle.
$$
The promises give $tg\ge\gamma$ by the mean-value theorem and $ta\le2\log(2/\gamma)$ by the exponential bound. Also
$$
 W\le 2((C_1-1)/2)^{1/t}-1.
$$
In particular $D=O(1/t)=O(g)$ on YES. These statements concern the specified *upper bound*, not the possibly smaller actual norm after cancellations.

### Stabilizer rounding

All strings with $x_i>1/\sqrt2$ commute. Indeed anticommuting observables obey $x_i^2+x_j^2\le1$ by squaring any real linear combination. Extend this commuting set to a maximal commutative Pauli group modulo phases by symplectic elimination. Dephase the state in the joint stabilizer basis. Each expectation either survives unchanged or vanishes, the latter only for strings with $x_i\le1/\sqrt2$. For such a string the new deficit one is at most $(2+\sqrt2)(1-x_i)$. Some pure basis vector thus has energy at least
$$
 W-(2+\sqrt2)D=1-a-(1+\sqrt2)D.
$$
A list of n independent commuting signed generators certifies this energy by binary elimination including Pauli phases. Accept if it exceeds $1-b$. This proves the NP claim if $g>(1+\sqrt2)D$ on YES. Exact rational energies allow a strict comparison without a rounding assumption. In particular $D=o(g)$ suffices asymptotically. This argument puts no locality restriction on strings in a polynomial list.

### Effective decomposition

Form the anticommutation graph. Give vertex i capacity $w_i$. Repeatedly take an edge of positive capacities, subtract the smaller endpoint capacity from both, and record that amount on the edge. At termination the saturated vertices cover every edge. Their total original weight is at most twice the total recorded mass M. For any state each edge has combined deficit at least $2-\sqrt2$. Charging the records to their endpoints gives
$$
 (2-\sqrt2)M\le\sum_i w_i(1-x_i).
$$
Thus one may reject if $(2-\sqrt2)M>D$. Otherwise the algorithm itself splits the input into commuting strings and an exceptional list of total weight at most $(2+\sqrt2)D$. In scaled units tH this second list has bounded weight, even when the commuting part has order t weight. This does not justify dropping the full second list, since the scaled gap can also be constant.

### Exceptional directions

Suppose some list of total weight $\eta<g/2$ can be deleted, leaving commuting ordinary terms and at most $s=O(\log n)$ arbitrary exceptions. A certificate may specify the deletion and exceptions. This applies in particular when the preceding algorithm has exceptional tail of weight below $g/2$ after its s heaviest exceptional terms. Require polynomial slack $g-2\eta$ for approximate arithmetic.

The span of ordinary masks in binary symplectic space is isotropic. Its subspace orthogonal to every exception has codimension at most s in that span, and is central in the full retained span. Quotienting by the center therefore leaves dimension at most $2s$. Symplectic elimination selects r paired generators and independent central generators, with $r\le s$. Explicitly, extract an anticommuting pair and clear its two pairings from the others by multiplication, keeping track of phases, until everything left commutes. Guess signs on the independent Hermitian central generators. All joint sectors occur, since the joint projector has positive trace by Pauli orthogonality. Within one sector the pairs act as ordinary X,Z on r qubits up to multiplicity. This follows by taking a joint Z eigenbasis and translating its all-positive subspace by the X generators. Consequently a polynomial-size matrix suffices to check the sector maximum to error below $(g-2\eta)/4$. The maximum changes by at most $\eta$ on deletion, so comparing to $1-(a+b)/2$ separates the cases.

These NP subfamilies cannot capture QMA under deterministic polynomial reductions unless QMA equals NP. Large diffuse exceptional lists with $D$ comparable to g remain a genuine gap in this analysis.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
