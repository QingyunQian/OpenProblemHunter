# A five-qubit unitary without a causally faithful finite channel circuit

**Answer to PC-12856: no.** Even allowing arbitrary finite-dimensional resources, arbitrary finite DAGs, entangled state preparations and discards, four prescribed absent influences can be preserved by a unitary and yet cannot all be absent as paths in any exact implementation.

The tool is an extension of the differential rigidity method of Folkertsma, Grinko, Muuss and Speelman ([arXiv:2609.40228](https://arxiv.org/abs/2609.40228)). Their two-party non-local computation theorem alone does not give such a counterexample. In particular a fully influencing bipartite unitary always has the single-gate implementation. Below the *unitary itself* has the missing edges. The two-sided gate derivative observation is also used in my [PC-14012 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/9499).

## 1. The unitary and its absent influences

Let $x=(a,b,c,d)$ and $t$ be bits. Write
\[
 f(x)=(a\oplus b)(c\oplus d),\quad
 F(x)=(-1)^{f(x)},\quad
 g(x)=(b-a)(1-(c\oplus d)),\quad h(x,t)=(-1)^t g(x).
\]
Subtraction in $g$ is ordinary integer subtraction. With $s$ real, $w=(1+is)/(1-is)$, define
\[
 U_s|x,t\rangle=w^{h(x,t)}|x,t\oplus f(x)\rangle .
\]
Use **$s=\exp(1)$** for a fixed example. The five input and five output qubits are separate boundary systems. This ordinary source-to-sink unitary can in particular be used as a global process between five source labs and five sink labs, taking the other legs trivial (or supplying source inputs from the past and sending sink returns to the future). There is no need for a closed causal loop.

Forbid both cross directions within the pair $a,b$ and both within $c,d$. Each prohibition holds for **all** $s$. To see this, the pullback of output $Z_j$ for a control $j$ is $Z_j$. The pullback of $X_j$ takes $(x,t)$ to $(x^j,t\oplus f(x)\oplus f(x^j))$, superscript denoting a flip. Its multiplier is $w$ to the power
\[
 (-1)^t [g(x)-F(x)F(x^j)g(x^j)] .
\]
The target flip depends just on the parity of the opposite pair. For $j=a$ or $b$, the bracket vanishes if $c\ne d$, and otherwise is the corresponding difference of $b-a$, independent of the other bit in the first pair. For $j=c$ or $d$, it vanishes if $a=b$ and otherwise is the sum of the two $g$ values, namely $b-a$. Thus the output algebra of each control pulls back trivially on the forbidden input. This proves noninfluence even for correlated joint inputs. We need only these prohibitions. The accompanying exact test also finds that all remaining pairs do influence.

## 2. Necessary tangent condition for channel circuits

Suppose $U_s$ is realized smoothly on an interval by a fixed finite shape and fixed dimensions. Use smooth isometries at the gates (the existence needed here is justified in Section 4). Retain all environments. The overall isometry satisfies
$V_s=U_s\otimes |e_s\rangle$
by rank one of the channel Choi matrix. The vector $e_s$ is smooth by contracting with $U_s^\dagger$ on the outputs and taking normalized trace over the system.

Write $\dot V=\sum_v D_v$ by differentiating one vertex at a time, and let $I_v,O_v$ denote its input ancestors and output descendants. With boundary algebras tensored by identities, we have
\[
 U^\dagger\dot U+\langle e|\dot e\rangle I
   =\sum_v T_v,\qquad
 T_v=V^\dagger D_v\in\mathcal A_{I_v}\cap U^\dagger\mathcal B_{O_v}U. \tag{1}
\]
Indeed the later isometries cancel in $V^\dagger D_v$, and pulling back $V_v^\dagger\dot V_v$ uses only ancestors. In the other direction insert $\dot V_v V_v^\dagger$ after $v$ and push this operator through all later gates in its future. Across any isometry $W$ on overlapping legs one may extend the pushed operator on the image by $W K W^\dagger$, with identities on spectator legs understood. Disjoint gates require no extension. This yields $D_v=K_v V$ with support only on $O_v$ and environments. The matrix element in $e$ gives the output inclusion. This step allows arbitrary entanglement in the final environment.

If none of the forbidden paths exists, every $I_v\times O_v$ is a rectangle avoiding the four forbidden pairs, since paths concatenate at $v$.

## 3. A separating functional for every allowed rectangle

Let $H=\operatorname{diag}(h)$. We show $\mathrm{Tr}(H T)=0$ whenever $T$ is in either-sided intersection in (1) for an allowed rectangle $I\times O$. It suffices to inspect diagonal entries because $H$ is diagonal. Since $U$ is monomial, those entries simultaneously have the form
\[
 D(x,t)=p((x,t)_I)=q((x,t\oplus f(x))_O).
\]
The phases cancel. Take the coefficient of $(-1)^t$ by half-difference over $t$, allowing the target in both sets. This produces
\[
 k(x)=p_1(x_{I'})= F(x)\,q_1(x_{O'}),\qquad I',O'\subseteq\{a,b,c,d\}.
\]
Enlarge to a maximal allowed rectangle. On each of the two pairs the input/output membership options are (both, none), (none, both), or (the same singleton, the same singleton). These are all maximal options since the two excluded cross directions per pair are independent.

* If a pair has the singleton option, flipping the other member changes neither $p_1$ nor $q_1$ but reverses $F$ when the opposite pair has odd parity. Hence both functions must vanish there. At least one of the two functions omits a member of that opposite pair. Its vanishing on odd parity forces it to vanish everywhere.
* If the pairs lie wholly on opposite shores, $p_1$ is a function of one pair and $q_1$ of the other. A nonzero solution would make $F$ a rank-one matrix across that split, since $F$ never vanishes and any nonzero entry forces both functions everywhere nonzero. Its even/odd parity minor is the two-by-two Hadamard matrix.
* If both pairs lie wholly on the same shore, $k$ is constant or proportional to $F$.

In all cases $\sum_x g(x)k(x)=0$ since $g$ is odd under exchanging $a,b$ while $1,F$ are even. This proves the assertion by summing over $t$. Also $\mathrm{Tr}(H)=0$ but $\mathrm{Tr}(H^2)=8$. As
\[
 U_s^\dagger\dot U_s=\frac{2i}{1+s^2}H ,
\]
pairing (1) with $H$ gives an immediate contradiction.

## 4. Why a single fixed unitary is excluded

Fix any proposed finite architecture with dimensions. Dilate each CPTP gate by adding a finite environment bounded in size by the product of the gate input and output dimensions. Feasibility is a semialgebraic condition over the real algebraic numbers in $s$ and the real and imaginary entries of all local isometries. The isometry equations are polynomial, and channel equality can be imposed on matrix units by clearing the nonvanishing denominators of the rational target. Entangled preparations are unknown gates too, with no fixed transcendental constants required in the equations.

Projection to $s$ gives a semialgebraic set over the real algebraic numbers. If it contained an interval, semialgebraic choice followed by one-variable smooth cell decomposition would give a differentiable family of isometries on a subinterval. Sections 2–3 rule this out. Hence the feasible set for this architecture is finite and consists of real algebraic points. The same argument applies to **each** finite architecture. Transcendence of $\exp(1)$ excludes all of them, even those tailored to the target. The argument gives no lower bound on approximation error as dimensions grow.

## Independent combinatorial check

[verify.py](verify.py) treats powers of the phase symbolically. It checks the two Pauli generators for all 25 pairs. For each of the 324 allowed rectangles including nonmaximal ones, it builds the components generated on the 32 basis labels by equality of the selected input coordinates or equality of the selected permuted output coordinates. Every allowed diagonal is constant on these components. The program sums $h$ on each component and checks zero, independently of the maximal-rectangle case split. This is a supplement to the analytic proof.
