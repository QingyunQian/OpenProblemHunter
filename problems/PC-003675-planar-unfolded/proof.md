# A one-layer planar CCZ factory with distance seven in the dominant fault model

We answer [PC-3675](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3675) using a square grid, fixed data, mobile parity ancillas, and one parallel non-Clifford layer. The price of the construction is space and a longer syndrome cycle. We give a circuit, a lower bound on acceptance and a conditional fidelity guarantee. No probabilistic extrapolation is needed.

[Ruiz et al.](https://arxiv.org/abs/2507.12511) give the unfolded protocol and repetition output (Fig. 5). [Londe](https://arxiv.org/abs/2605.06284) gives a planar distance-four CCZ block, a 3D distance-seven punctured Reed–Muller T block and leading-order fault counts (Secs. 6–10). [The later survey](https://arxiv.org/abs/2607.20143) discusses higher distances in Sec. IV.C.2. We use the known quadratic code. We supply the 2D check circuit, a joint input constraint for **direct CCZ** production, and a finite-rate circuit analysis including noisy checks. This avoids comparing the fidelity of a T state with that of a CCZ state.

## 1. One combined projection

Throughout, label product **X eigenstates** by bits, with eigenvalue $(-1)^b$. Thus physical $Z$ flips the label. In this convention the target is

$$
2^{-3/2}\sum_{a\in\mathbb F_2^3}(-1)^{a_1a_2a_3}|a\rangle_X
$$

with each label stored on 21 wires by repetition. This is a CCZ magic state in exchanged bases. Use the usual logical fidelity after ideal sign-majority recovery of the repetition registers, at handoff. A coherent recovery takes each string to majority and its bitwise difference from the repeated majority, so a correctable flip mask discloses no logical bit.

Index seven disjoint 127-wire blocks by nonzero $g\in\mathbb F_2^3$. For each use the labels

$$
f_g(t)=g\cdot a+\sum_{1\le |S|\le2}b_{g,S}\prod_{j\in S}t_j,\qquad
t\in\mathbb F_2^7\setminus\{0\}.
$$

The 196 coefficients $b_{g,S}$ and three output bits $a$ are free. Write $C$ for the length-952 space including the 63 output wires. The encoding is injective, since the outputs give $a$ and then evaluation, including the known origin, determines every polynomial.

Prepare every wire in physical $|0\rangle$. Repeatedly measure the X checks imposing membership in $C$. They are 60 neighbor equalities in the repetition registers and 99 affine three-cube parities per block. Where a cube contains the puncture, replace that label by the parity of the selected output bits. All checks vanish on $C$ by the third-difference identity. [verify.py](verify.py) checks the actual supports of the scheduled gates against all 199 columns and row reduces them to rank 753. Thus they impose exactly $C$. The code generator [layout.py](layout.py) chooses short coordinate cubes first and uses only one puncture check per block.

Run 14 rounds. Keep only identical reported syndrome vectors across the 14 rounds. The first vector can be arbitrary. Apply physical $Z$ on the subset specified by any binary solution to that syndrome (a fixed pivot rule suffices). In the ideal case the result is the uniform superposition on $C$, since all amplitudes began equal and the checks measured a coset. No exponentially unlikely all-plus projection is required.

## 2. The non-Clifford layer and final selection

Write $\sigma_g=(-1)^{|g|+1}$. On every wire of block $g$ apply the X-diagonal gate with entries $1,\exp(-i\sigma_g\pi/4)$. Do this once, in parallel. Measure the 889 rotated wires destructively in physical Z. Let $m_{gt}$ be the recorded bits.

Every quadratic binary polynomial on seven bits has weight divisible by eight on the full cube. Expand the parity of its monomials as an integer sum of nonempty products with coefficient $(-2)^{j-1}$ for a product of $j$ terms. For $j=1,2,3$ the support size is divisible by $2^{7-2j}$, so each contribution is a multiple of eight. Larger $j$ already supply the factor eight. Puncturing leaves weight $-g\cdot a$ modulo eight, where the binary inner product is lifted to zero or one before negation. The total phase is therefore $(-1)^{a_1a_2a_3}$ since

$$
\sum_{g\ne0}\sigma_g(g\cdot a)=4a_1a_2a_3.
$$

Accept the readout precisely when $\sum_t m_{gt}\prod_{j\in S}t_j=0$ mod two for every block and every nonconstant linear or quadratic monomial. Apply the logical X-frame character indexed by $\sum_g g\sum_t m_{gt}$, realized in the frame by one physical X per selected output register. Indeed the overlap of a Z outcome with a label is its binary character times a constant. Summing over each free coefficient gives exactly the selection conditions, and the output character is precisely canceled. There is no second distillation stage, intermediate logical magic state, or nonlocal quantum gate.

## 3. Planar circuit

[round.json](round.json) gives physical positions and clocked gates for one round. Coordinates use a $112\times38$ rectangle, $0\le x\le111$, $-4\le y\le33$. The data occupy even-even points. Checks use the remaining rows and columns as paths. Each record contains a start tick, target names and one operation per successive tick. The symbols have the following meanings.

* "+" prepares a parity ancilla in $|+\rangle$. "0" resets a fresh neighbor to $|0\rangle$.
* "C" is directed control-to-target CNOT on the two indicated adjacent vertices. To move from $s$ to a reset $t$, use $s\to t,t\to s$. This maps $|\psi\rangle_s|0\rangle_t$ to $|0\rangle_s|\psi\rangle_t$ even with a reference. Reserve the old vertex during the reset.
* A CNOT onto data uses the parity ancilla as control. Finish by measuring that ancilla in X, denoted "X".

All checks commute ideally. The interleaving implements their joint projective measurement because the interactions on shared data have distinct controls and the ancilla transfers preserve the logical control. The verifier checks every step, including overlapping lifetimes and idle holds. The 311 ticks include 34,601 CNOTs. No data wire moves or is a CNOT control. This is locality of the physical gates. The design trades depth for routing and does not require a check to be a single plaquette with one stationary ancilla.

## 4. Fault model and a clean-round argument

Use these independent stochastic rates. They specify an example, with no claim about a particular device.

* At an active check wire slot, a Z fault occurs with probability $p=10^{-6}$ independently per participating wire, after preparation or gate, before measurement. This includes both outputs of each CNOT independently. At every live idle wire slot use $i=10^{-8}$. Idle data are live throughout the check schedule. A released ancilla is reset before reuse.
* The four other ticks are data preparation, syndrome-frame correction, transversal layer and destructive readout. Bound Z faults by $p$ per wire per tick, including storage. The frame and later classical parity computations are reliable. The noise convention puts rotation-tick Z faults immediately before the gate.
* In addition, a rotated wire has independent probability $t=10^{-3}$ of an X immediately after the rotation, equivalently a flipped final measurement bit. This is the usual twirled noisy quarter-turn input. For example independent rotation X faults and readout assignment flips with respective probabilities $0.0009$ and $(0.001-0.0009)/(1-2\cdot0.0009)$ realize the same rate. The protected stabilizer circuit has pure dephasing in the base model. An additional arbitrary-fault budget is analyzed below.

Under these Z faults a data error stays on that wire and can only put a Z on the parity control, changing a reported bit. A control Z cannot propagate onto data. During a move, ancilla phase errors remain phase errors and a discarded wire carries no data after the move. Thus the noisy checks can be analyzed by commuting Pauli errors through projective parity measurements. Each actual measurement projects one coset, possibly reporting the opposite sign. Subsequent Z errors simply translate that coset. There are no relative phases of X-label amplitudes from the Z flips.

If **any** one round was clean, its reported vector is a correct full syndrome then. Conditioned on equal reports, the final correction cancels that coset exactly. Only subsequent data flips can remain. This matters because an erroneous decoded syndrome by itself could specify a high-weight correction. With at most six total elementary faults there is always a clean round.

For a residual Z on rotated wire $(g,t')$, the bit entering the gate has been toggled. Relative to the intended phase this gives a factor depending only on $f_g(t')$, hence a linear combination of the constant and its binary character. The extra Z-measurement sign is independent of the logical input. An X or assignment error adds just a character. Expand the product. Every term is indexed by a subset of affected coordinates. Postselection forces its subset in each block to annihilate all nonconstant monomials. A term can disturb the logical state only if **some block has an odd such subset**. Otherwise it contributes a scalar after frame correction, even if several terms interfere. Output-register flips are corrected separately up to ten per register.

An odd such subset becomes orthogonal to all quadratics including the constant on adding the origin. The full dual is $\mathrm{RM}(4,7)$ by monomial orthogonality (total degree at most six) and dimension. Its minimum weight is eight. For completeness the degree-$r$ evaluation minimum in $m$ variables is $2^{m-r}$: split as $(f,f+g)$ with $\deg g\le r-1$, use twice the induction bound if $g=0$, and the weight of $g$ otherwise. A monomial attains it. Consequently a harmful subset requires at least seven sites in a block. The seven nonzero points of a linear three-space give an undetected logical character fault via seven final flips. Thus the stated fault distance is exactly seven. It concerns the given phase-biased check and noisy-rotation model. Arbitrary single X faults on repetition outputs would be unprotected.

## 5. Certified finite-rate bounds

The schedule has 85,174 active and 304,869 live idle wire slots per round. No data wire has more than 11 visits per round. Let $R=14$, $n=952$,

$$
b=85174p+304869i,\quad q_0=R(11p+311i)+4p,\quad q=q_0+t .
$$

By a union bound per round and independence across rounds, the probability of having no clean round is at most $b^R$. For the clean-round case take the larger set of all sites ever directly afflicted, without conditioning on acceptance or on when a clean round occurred. Distinct data wires have independent direct-fault sets by the noise model. This gives a subset bound $q^w$ on $w$ specified rotated sites, and $q_0^w$ on output sites.

Two distinct odd harmful masks of the same weight differ by a word of weight at least eight (the two added origins cancel). They cannot share a $(w-3)$-subset. Hence there are at most $\binom{127}{w-3}/\binom w3$ masks at weight $w$. By union bounds, the probability of an accepted bad history is bounded above by

$$
B=b^R+7\sum_{\substack{7\le w\le127\\w\ {\rm odd}}}
\frac{\binom{127}{w-3}}{\binom w3}q^w
+3\binom{21}{11}q_0^{11}.
$$

The probability of no faults lower bounds acceptance, so use $A=(1-b)^R(1-4np)(1-t)^{889}$. The [rational calculation](check_output.txt) gives $A>0.1123$ and $1-F_{\rm cond}\le B/A<8.20\times10^{-14}$. Fidelity here is squared overlap with the pure target, averaged on success.

For sensitivity, allow each active or live idle slot an additional arbitrary stochastic fault with probability at most $10^{-17}$. The union probability is at most $\epsilon=[R(85174+304869)+4n]10^{-17}$. By coupling to the base model, acceptance exceeds $A-\epsilon>0.11$ and conditional infidelity is at most $(B+\epsilon)/(A-\epsilon)<4.87\times10^{-10}$. This is an extreme bias requirement for that conservative guarantee. There is no assertion of distance seven to arbitrary Pauli noise.

## 6. A same-output floor for the planar distance-four factory

Take the standard 64-site big unfolded CCZ code of [Londe, Secs. 6 and 9](https://arxiv.org/abs/2605.06284) in the exchanged bases. Its free check functions are constant and the six linear coordinates. Its three information monomials are $x_1x_2,x_3x_4,x_5x_6$. Thus the seven-bit syndrome column is $(1,x)$ and the three-bit logical column consists of those pair products. The published alternating rotation signs affect the ideal logical phase, leaving this final character map unchanged. On the ideal block the output is the same logical CCZ target.

Even allowing perfect earlier checks, the same independent final bit-flip channel puts a floor on conditional infidelity. More strongly, condition on the actual Z outcomes before independent final flips and the previous record. Acceptance fixes a syndrome $s$ of the flip mask, given this conditioning. The remaining feedforward depends on its logical character $l$. Write $W_{sl}$ for the probability mass of masks with these labels. The eight character translates of the target are orthonormal by uniformity of its label probabilities. For **any** pre-frame output independent of the final flips, the conditional fidelity under the standard character frame is at most $\max_l W_{sl}/\sum_l W_{sl}$ by orthogonality. The argument permits a syndrome-dependent frame offset. It does not cover a different factory with additional information about the final faults.

The verifier enumerates every mask of weights 0 through 4 and all 128 syndromes. It finds 8,256 nontrivial zero-syndrome weight-four masks as in the paper. In units of $t^4(1-t)^{60}$ each mask of weight $w$ has mass $999^{4-w}$. Lower bound the total mass outside the largest character by its truncated value and upper bound the denominator by adding the entire binomial tail above four. Minimizing this ratio over syndromes gives **more than $8\times10^{-9}$**, with exact rational comparisons. The same bound holds after averaging the conditioning.

Accordingly a target of $10^{-9}$ conditional logical infidelity is reached in one combined higher-distance stage. The standard planar distance-four stage misses it at the same final noise rate and would require further purification at fixed device quality and protocol. This comparison is about fidelity. The construction uses 889 rotations and substantial routing resources, and makes no claim of superior cost or yield.
