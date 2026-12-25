# Recursive synthesis of arbitrary unitary processes by extracting matrix factors from the future

A generative circuit characterization for arbitrary finite slot dimensions. The circuit language permits feedback selected by a finite algebra decomposition. It does not decide the narrower weak-loop routed-graph conjecture.

Begin with a unitary gate. At each step choose a return wire at the past. From the previous circuit alone compute a maximal future algebra by linear equations. A new laboratory with input dimension $`d`$ can be attached exactly when $`d`$ divides every simple block size of that algebra. Independent block unitaries and a residual output unitary parametrize all such attachments. Every unitary process can be built this way in any specified order of introducing the slots.

## What can be wired next?

All spaces are finite dimensional. Use ordinary tensor wiring of amplitudes (output index identified with input index, with no dimension factor). Older laboratory slots are left open. A diagram at stage $`s`$ has global input and output and $`s`$ slots. Its unconnected tensor maps the global input and all laboratory outputs to the global output and all laboratory inputs. Validity means complete reversible preservation as in the question, equivalently a unitary tensor obeying process normalization. Auxiliary input and output dimensions may differ so as to balance each inserted gate.

Here is a circuit grammar.

1. Start with any ordinary unitary, using standard gates if desired. The original input and output dimensions are the desired final dimensions multiplied by all the laboratory output and input dimensions respectively.
2. Expose a tensor factor $`B`$ of the present past by any unitary identification with $`P\otimes B`$. It will receive the new laboratory output. Call the entire current future $`D`$. Do **not** yet split off a new laboratory input.
3. Compute the algebra $`\mathcal A_B\subseteq\mathcal L(D)`$ below from the existing diagram. In a unitary basis of $`D`$ write

```math
D=\bigoplus_\ell \mathbb C^{m_\ell}\otimes\mathbb C^{r_\ell},
\qquad \mathcal A_B=\bigoplus_\ell (M_{m_\ell}\otimes 1_{r_\ell}).
```

4. Choose the new laboratory input $`I`$ of dimension $`d`$. Require $`d\mid m_\ell`$ for every $`\ell`$. In each sector apply any unitary identification of its first wire with $`I\otimes\mathbb C^{m_\ell/d}`$. Pull the common $`I`$ wire outside the direct sum coherently. The other wires, including the sector label, are the residual future $`F`$. One may apply any unitary there.
5. Connect $`I`$ to the new laboratory, returning its output to $`B`$. Repeat.

All choices after the block sizes are known are free subject to dimensions. The divisibility test is for extending the **current** circuit at the chosen past factor. A particular sequence of early choices could get stuck. There is no process-validity filter on any candidate produced by a successful step.

## Computing the algebra before splitting the future

For a product of old lab channels $`\Phi=(\Phi_j)`$ let $`T_\Phi`$ be the resulting channel $`PB\to D`$. Solve the homogeneous linear systems


```math
\mathcal A_B=\{X:\ T_\Phi^*(X)\in\mathcal L(P)\otimes 1_B\text{ for all frame tuples }\Phi\}.
```


Concretely set the off-diagonal $`B`$ blocks to zero and equate the diagonal ones. The single-slot frame in Choi coordinates consists of the depolarizing channel and that channel plus a sufficiently small multiple of each Hermitian basis direction with zero output partial trace. Such multiples exist by strict positivity. With slot dimensions $`i,o`$ the frame has $`1+i^2(o^2-1)`$ members. Linearity in each channel means that one can equally use the depolarizer and the directions themselves. Their complex span consists of matrices whose output partial trace is a scalar identity.

To see why the solution is an algebra, independently insert arbitrary auxiliary-extended unitaries at the old labs. Write the resulting unitary as $`V:PB E\to D E'`$ with all auxiliaries grouped together. Then the same space is


```math
\bigcap_V\{X:\ [X\otimes 1_{E'},V(1_P\otimes Y_B\otimes 1_E)V^\dagger]=0\quad\forall Y_B\}.
```


Indeed the commutant condition says that $`V^\dagger(X\otimes1)V`$ is identity on $`B`$ tensored with an operator on $`PE`$. Its matrix blocks between arbitrary product basis states of $`E`$ are evaluations of the linear tests above. At a single slot, tracing the output auxiliary with input auxiliary matrix unit $`|u\rangle\langle v|`$ gives a map with trace functional $`\delta_{uv}\operatorname{Tr}`$ by unitarity. Its Choi matrix is in the stated span. Taking products gives every block, including off-diagonal auxiliary blocks. Conversely every ordinary channel is a pure-auxiliary block of a dilation unitary, padding the environment if necessary. This proves equality. The intersection description makes closure under multiplication and adjoint automatic, a property that a single noisy-channel preimage need not have.

The finite-dimensional algebra form in step 3 can be computed by splitting its center into minimal central projections and using equivalent minimal projections and matrix units in each summand. On each summand the matrix units identify their equal-dimensional ranges, producing the indicated multiplicity wire. In particular this prescription takes only finite linear algebra on the old circuit.

## The wiring lemma

For a fixed choice of the older extended gates, regard $`E,E'`$ as part of the past and future. Given a proposed split $`D=I F`$, the condition for all operators on $`I`$ is precisely no signalling from $`B`$ to $`I`$ for the unitary $`V`$. This implies a two-gate comb. Pulling back $`\mathcal L(I)`$ gives a unital representation of $`M_d`$ on $`PE`$ tensored by identity on $`B`$. Matrix units identify $`PE`$ unitarily with $`I R`$ for a memory $`R`$. After this identification $`V`$ intertwines every matrix on $`I`$, and hence acts as identity there tensored with a unitary $`RB\to F E'`$. This gives gates before and after the new lab. Connecting any extended lab unitary between them preserves unitarity. The two gates may depend on the older insertions. Only the proof uses them. The diagram produced in steps 1–5 does not.

For necessity one may also see the one-slot criterion directly. Write $`V=\sum_{i,b}|i\rangle\langle b|\otimes V_{ib}`$, suppressing wire permutations. Filling the slot with Kraus matrices $`L_\alpha:I\to B`$ gives Kraus matrices $`\sum_{i,b}(L_\alpha)_{bi}V_{ib}`$. Trace preservation for all such channels requires the sum of their adjoint-products to be identity. Taking differences over the Choi frame annihilates every traceless output direction for each pair $`i,j`$. Thus


```math
V_{ib}^\dagger V_{jb'}=\delta_{bb'}D_{ij}
```


for some operators on $`PE`$. This is exactly the pullback condition on $`|i\rangle\langle j|`$. The use of channels follows by inserting their unitary dilations and discarding the output auxiliaries. This proves necessity also with arbitrary old auxiliaries.

## Exhaustiveness and parameters

The wiring lemma shows that an allowable $`I`$ is exactly a unital copy of $`M_d`$ in $`\mathcal A_B`$. On each central summand its representation on $`\mathbb C^{m_\ell}`$ must be a direct sum of copies of the defining representation, by the same matrix-unit argument. This proves the divisibility criterion and shows that the sector identifications produce **all** choices. Two identifications realizing the same labeled input algebra pointwise differ by a unitary on the residual future. This is the freedom already in step 4.

Inductively every generated diagram is valid. Its open tensor remains unitary by wire relabeling and composition with the boundary unitaries. Conversely cut the wires of any one lab in a valid process, making its output an extra past wire and its input an extra future wire. The result is a valid process on one fewer slots. Operationally one inserts a swap of the lab input to a fresh auxiliary output and the auxiliary input to the lab output. For unequal dimensions this is the canonical permutation between the two products. The original split must then belong to the algebra by necessity. Induct to zero slots and reverse the cuts. This works in every order and proves completeness.

This is a synthesis result with a semantic wiring rule. It computes the entire set of available next ports, including the largest possible dimension $`\gcd_\ell m_\ell`$, before an input port is specified. It allows a broader operation than the branch-graph rules of the routed-circuit conjecture. In particular the proof gives no reduction to those rules.

## Nontrivial test

Use the reversible dilation of the three-bit cyclic process, with


```math
w(a,b,c)=((1-b)c,(1-c)a,(1-a)b),\quad
(p,o)\mapsto(o,p\oplus w(o)).
```


The second register on the right supplies the labs. The first is the final record. Starting with this permutation gate, the check tests the specified input matrix units at every growth step in every order. Identity on the record enforces equality of the two output strings in a Heisenberg matrix element. Thus all off-diagonal output directions of the old channel frames vanish and the remaining terms use only twice the depolarizer and traceless diagonal directions tensored with each input matrix unit. The program retains all past coherences and compares the two diagonal blocks of the return bit. This illustrates that the rule can close a cyclic example even with quantum laboratory operations. The final classical enumeration alone would be insufficient.

## Context and sources

The two-slot comb result and the routed formalism are comparison points. I use the one-slot no-influence principle and derive an all-slot synthesis rule by intersecting influence commutants before choosing any new input wire. The cyclic example uses the known reversible process-function construction.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10980) · [arXiv 2003.05682](https://arxiv.org/abs/2003.05682) · [arXiv 2507.08781](https://arxiv.org/abs/2507.08781) · [arXiv 2206.10042](https://arxiv.org/abs/2206.10042) · [arXiv 2610.00579](https://arxiv.org/abs/2610.00579) · [arXiv 2508.11762](https://arxiv.org/abs/2508.11762)
