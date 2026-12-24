# Uniform entanglement-breaking time in an explicit near-infinite-temperature Pauli regime

Bounded-degree stabilizer checks in any dimension with independent local Pauli jumps. The sufficient near-infinite-temperature condition is $6\mathrm e rM\,64^r\gamma t_*\epsilon\le1/3$ at $t_*=\log(6)/(4\gamma)$, or the improved small-variation condition below.

For Pauli rates differing from a common rate by relative error at most $\epsilon$, the encoded channel is entanglement breaking at the stated time under either sufficient condition. For $r=M=7$ the original condition allows about $2.12\times10^{-16}$, and a sharpened comparison at $\log(60)/(4\gamma)$ permits $1.79\times10^{-9}$. The proof is dimension independent and uses neither topological order nor an energy barrier. General finite temperatures remain open.

## Reduction and parameters

Use a frustration-free bounded-degree bounded-range stabilizer Hamiltonian, a sum of nonnegative multiples of commuting Pauli violation projectors, with local X,Y,Z Davies jumps. Allow an arbitrary subspace of the common ground space. For any accumulated Pauli error $e$ modulo phase the whole errored code has a definite syndrome. Each jump therefore has only one active Bohr block on this space, with scalar no-jump loss there. This follows directly by inserting the energy projectors before and after the Pauli. The Hamiltonian commutator vanishes on the errored density, including when a reference is attached. Consequently the evolution on encoded inputs is exactly the mixture of Pauli errors with classical continuous-time law $p_t$ starting at identity. A local update at site $i$ adds one of three nonzero elements of $\mathbb Z_2^2$ at rate $c_{ia}(e)$ determined by the flipped check energies. This representation does not require unique Pauli representatives for physical errors.

Take $S_i$ containing $i$ and the supports of the incident checks. Let $r=\max_i|S_i|$, $M=\max_j|\{i:j\in S_i\}|$. Assume $|c_{ia}/\gamma-1|\le\epsilon$ for every update. A sufficient condition is

$$\xi=6\mathrm e\,rM\,64^r\gamma t_*\epsilon\le1/3.$$

This includes a nonempty interval of strictly positive inverse temperatures. For example $c=\gamma e^{-\beta\Delta E/2}$ with energy increase $\Delta E$ satisfies detailed balance and permits $\epsilon=e^{\beta\Delta_{\max}/2}-1$ for uniformly bounded local energy changes. No rescaling with system size is used. The constant is conservative.

## Classical factorization

Let $D$ be the stochastic convolution on one Pauli label which retains the label with probability $1/3$ and otherwise replaces it uniformly. As an error channel its kernel is the depolarizing channel with Bloch multiplier $1/3$, realized by measuring a uniformly selected Pauli basis and preparing the observed eigenstate. Thus it suffices to show

$$q=(D^{-1})^{\otimes N}p_{t_*}\ge0$$

entrywise. This vector already has sum one. Sample $q$ as a correlated Pauli error, then apply the independent measure-and-prepare channels. Any decoder leaves the reference separable, with Bell overlap at most $1/2$. Subsequent physical evolution cannot restore this entanglement.

Write the forward generator as $G_0+\sum_i B_i$, where the baseline has each rate $\gamma$. Each $B_i$ acts on $S_i$ with induced column $\ell^1$ norm at most $6\gamma\epsilon$, including diagonals. The baseline propagator factors over sites and contracts $\ell^1$. Its one-site law at $t_*$ is uniform plus $1/6$ times the initial deviation, since the decay rate is $4\gamma$. After $D^{-1}=3I-J/2$ with $J$ all ones, the baseline entries are $5/8,1/8,1/8,1/8$.

## A volume-independent positivity argument

Fix any output string. Divide its deconvolved probability by the positive deconvolved baseline. Expand the propagator by ordered Duhamel insertions of $B_i$. For each sequence connect two insertions when their supports intersect. For a connected sequence of length $n$ let $X$ denote the union of its supports. Define $w_X$ by summing its time-integrated normalized contributions over all such sequences with exactly that union. Only sites in the union are needed since other factors cancel. Each individual sequence contributes in modulus at most

$$32^{|X|}(6\gamma\epsilon t_*)^n/n!.$$

Indeed the inverse has norm four per site and dividing by the baseline costs at most eight more. The remaining factor is the simplex volume and the insertion norms.

Disjoint components factor, because baseline propagation is a product and summing all order-preserving shuffles integrates independent simplices. Hence the ratio equals the sum $Z(\Lambda)$ of products of $w_X$ over unordered disjoint subsets of the sites, including the empty product. The regrouping is absolutely convergent at each finite volume by the exponential series.

For any site $v$, the number of length-$n$ connected ordered label sequences touching $v$ is at most $n^{n-1}M(rM)^{n-1}$. Choose a marked insertion containing the site, a labeled spanning tree rooted there (Cayley count, one choice at $n=1$), its label, and each child's label intersecting its parent. Using $|X|\le rn$ and $n!\ge(n/\mathrm e)^n$ gives

$$\sum_{X\ni v}2^{|X|-1}|w_X|\le\sum_{n\ge1}\xi^n\le1/2.$$

For any set $A$ restrict the same weights to subsets of $A$. Induct on its size to prove $Z(A)/Z(A\setminus v)\ge1/2$ for every $v\in A$, starting from $Z(\emptyset)=1$. Separate terms with no support containing $v$. The difference of this ratio from one is

$$\sum_{v\in X\subseteq A}w_X Z(A\setminus X)/Z(A\setminus v).$$

The quotient in each summand is positive and at most $2^{|X|-1}$ by deleting the remaining sites one at a time using the induction hypothesis. This proves the claim and positivity of every entry of $q$. Importantly, no approximation in total variation growing with volume is used.

## Scope of the check

The small classical Ising syndrome tests exercise the factorization algebra. At larger variations a negative inverse entry is possible even on two sites. This only obstructs the particular factorization at the stated time. The uniform theorem uses the connected expansion, not extrapolation of these tests.

## Sources

[Physics Commons PC-3857](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3857) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/192.json)

Background abstract — Local topological order inhibits thermal stability in 2D (https://arxiv.org/abs/1209.5750)

[[Challenge] PC-3857: A complete norm-one bath basis with bounded spectral rates can still have vanishing dissipative strength](https://github.com/OpenRSI-Foundation/physics-commons/issues/4570)

## Sharper sufficient regime and worked example

The original seven-site example gives $\epsilon_{\max}=1/(18\mathrm e\,49\,64^7\gamma t_*)\simeq2.1172\,10^{-16}$. In the exponential-rate example this means $\beta\Delta_{\max}\le 2\log(1+\epsilon_{\max})\simeq4.23\,10^{-16}$. A toric-code edge with just the two incident star neighborhoods (or just two plaquettes) sees seven edge sites. With all X,Y,Z rates, the union at a bulk edge of the square torus generally includes two more opposite edges for the Y update. The safe full support is $r=M=9$, giving about $3.13\,10^{-20}$ for the original test.

Here is a less restrictive sufficient condition. Write $z=e^{-4\gamma t}=1/60$ and $C=4(1+3z)/(1-3z)=84/19$. Replace the earlier smallness criterion by

$$6\mathrm e\,rM\,\gamma t\,\epsilon(7C/6)^r\le 1/7.$$

To see this, take entrywise absolute values in a connected ordered term on the union $X$. Each insertion is dominated entrywise by $\gamma\epsilon(J+2I)$ on the update site tensored with identity elsewhere, since off-diagonal changes have magnitude at most $\gamma\epsilon$ and diagonal changes at most three times this. All other propagators are positive. The dominating matrices commute with the product baseline. Dividing each by $6\gamma\epsilon$ gives a doubly stochastic matrix, so the output before inversion is bounded pointwise by $[(1+3z)/4]^{|X|}$ times the insertion factors. The absolute inverse has row sums four and the smallest deconvolved baseline entry per site is $(1-3z)/4$. Thus the connected bound uses $C^{|X|}$ in place of $32^{|X|}$.

Run the same deletion induction with target $6/7$ instead of one half. The weighted sum with $(7/6)^{|X|-1}$ is bounded by $(6/7)\sum_{n\ge1}(1/7)^n=1/7$, giving positivity. At $t=\log(60)/(4\gamma)$ the resulting sufficient relative tolerances are at least $1.79\,10^{-9}$ for seven and $4.08\,10^{-11}$ for nine. Both still describe a small neighborhood of the flat-rate limit.

## Comparison

[Temme](https://arxiv.org/abs/1412.2858) gives lower bounds on the Davies spectral gap for commuting Pauli Hamiltonians across temperatures. A gap bound controls relaxation, and converting it to worst-input global trace distance generally introduces a size-dependent prefactor. At exactly constant rates the product depolarizing law itself reaches Bloch multiplier one third at $\log(3)/(4\gamma)$. Here positivity after local inversion persists for nonconstant rates uniformly in volume. That yields a separability statement for encoded inputs and every decoder without requiring global equilibration. The argument works in any dimension, makes no use of local topological order or of an energy barrier, and does not establish a generic finite-temperature storage theorem.
