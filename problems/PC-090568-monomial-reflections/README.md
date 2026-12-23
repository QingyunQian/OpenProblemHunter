# A classical witness for commuting monomial reflections with unbounded site degree

We prove a subcase of [PC-90568](https://github.com/OpenRSI-Foundation/physics-commons/issues/4140). Write $`R_i=I-2\Pi_i`$, $i=1,\ldots,m$, and let $`S_i`$ be their given supports. Assume qubits, monomial $`R_i`$ in the computational basis, fixed locality $k$, and at most $`C\log_2(n+m+2)`$ supports containing **any given pair** of different sites, for fixed $C$. The kernel problem is in NP, with an $`n`$-bit witness. In particular we allow arbitrarily many terms through one site, nonlinear reversible permutations, and arbitrary phases subject to the rational input and commuting reflection promises. The restriction is on reflections, so the projectors themselves need not be monomial.

The orbit criterion is part of the [monomial stabilizer formalism of Van den Nest](https://arxiv.org/abs/1108.0531). Our contribution is a polynomial-time stabilizer computation for this locality regime. It combines a cancellation for two overlapping classical permutations with linear algebra on sparse Boolean polynomials. The hypotheses differ from rank-one lattice conditions in [Bostanci and Hwang](https://arxiv.org/abs/2410.10495).

## 1. A single orbit

The reflections commute and square to identity. Their underlying permutations do too. For $`t\in\mathbb F_2^m`$ and witness $x$ define

$$
 R(t)|x\rangle=\prod_i R_i^{t_i}|x\rangle=\alpha(t)|f(t)\rangle.
$$

Both outputs are computable by direct evaluation. Let $`K=\{t:f(t)=x\}`$. This is the period space of $f$, since $`R(u)`$ commutes with $`R(t)`$ and monomial action takes basis states to basis states up to phase. On $K$ the phase is a character. The common-kernel projector is $`2^{-m}\sum_t R(t)`$ and its $x$ diagonal is $`2^{-m}\sum_{t\in K}\alpha(t)`$. This is positive exactly when the character is trivial. Some diagonal is positive exactly in the YES case. Hence it suffices to test $\alpha=1$ on a basis of $K$. Products of polynomially many input phases can be tested exactly with polynomial bit lengths by using Gaussian integer numerators and integer denominators.

## 2. Locality forces a sparse polynomial even at a high-degree site

For an output bit $j$, the coordinate $`f_j`$ depends only on gates incident to $j$, since we may apply all others last. For two incident gates $A,B$ with $`S_A\cap S_B=\{j\}`$ the mixed Boolean difference in their two selector bits vanishes identically.

To see this, apply all other selected gates first. If one permutation never changes $j$, use commutativity to put it last. Otherwise, choose an input at which $B$ flips $j$. As the private bits of $A$ vary freely, equality of the **private outputs of $`A`$** in $AB$ and $BA$ implies those outputs are independent of the input bit $j$. This uses that there are only two input values of that bit. Bijectivity then forces the bit update of $A$ to be XOR by a function of its private inputs alone. Apply the same argument to $B$. Their private inputs are disjoint, so the joint update on $j$ adds both flips with no mixed term.

In the unique multilinear polynomial over $`\mathbb F_2`$ for $`f_j`$, every nonconstant monomial is therefore a clique of the graph on incident gates joining pairs sharing an additional site. This graph has maximum degree at most $`(k-1)C\log_2(n+m+2)`$. Enumerate a vertex and all subsets of its neighborhood, along with the constant monomial. There are polynomially many candidates, each of logarithmic size. For a candidate $T$, its coefficient is $`\bigoplus_{U\subseteq T} f_j(1_U)`$ by Boolean inversion. Deduplicate the candidates. Thus we have a polynomial-size exact representation and the submonomials of all terms also number only polynomially many.

## 3. Filtering the period space without exponential substitutions

Let $`\Delta_v f(t)=f(t+v)+f(t)`$. If the degree of $f$ is $a$, every difference has degree at most $a-1$. Start with $`B=\mathbb F_2^m`$. For $h=a-1,\ldots,0$ maintain the invariant that $`\Delta_v f`$ has degree at most $h$ for $v\in B$. On this space the map to the homogeneous degree-$`h`$ part of $`\Delta_v f`$ is linear, since

$$
 \Delta_{u+v}f(t)=\Delta_u f(t+v)+\Delta_v f(t)
$$

and translation preserves the leading degree-$`h`$ coefficients of every polynomial of degree at most $h$. Evaluate this linear map on a basis of $B$, expanding only submonomials of the sparse list. Replace $B$ by its kernel using Gaussian elimination. At the end $B=K$, including for constant $f$ where no iterations are needed. The calculation leaves the input variables $t$ in their original coordinates throughout, avoiding an expansion after a dense change of basis.

This proves deterministic polynomial verification for each fixed $k,C$. For example, a star of controlled-controlled flips onto a common target with disjoint control pairs has bounded pair multiplicity even though all gates meet. Neither arbitrary nonmonomial reflections nor large pair multiplicities are settled.

## Reproduction

`python3 check.py` tests the cancellation on all commuting two-bit permutation pairs sharing one bit, compares the sparse filter and character test against direct enumeration on nonlinear signed orbits, and checks a forty-term star at a fixed witness. The code tests the combinatorial core with signs. The proof covers complex rational phases.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
