# A conditional hard product ensemble for second-order OTOCs at linear side depth

[PC-7338](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7338)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

Yes for the stated existential question under uniform-input average-case BQP hardness. Independent random input gates and a random complement gate suffice. We obtain order two on a square grid with the all-zero input, endpoint separation and depth proportional to side length, and constant variance. The gate laws are position dependent. This is not a hardness claim for Haar or homogeneous circuits.

## Argument

### Assumption and its scope

Assume there is a language L in BQP for which no polynomial-size classical circuit family is correct on at least 3/4 of uniformly random m-bit inputs at every length m. This is the uniform-input language version of average-case hardness for classical circuits, as used in complexity theory independently of echoes. For the general distributional promise formulation, see [Aaronson and Ben-David, paragraph before Theorem 6](https://arxiv.org/pdf/1512.04016#page=23). We require hardness on uniform strings. We do **not** infer that restriction from hardness on a general efficiently sampled distribution, since giving a classical estimator the sampling coins could leak information. Nor do we infer it from a worst-case separation alone. The assumption refers only to classical prediction of a decision bit on random strings, with no particular simulation primitive, circuit geometry or correlator.

The chosen ensemble is a product of independent local gate laws, including point masses at fixed computation and routing gates. A genuinely random two-point version of even the fixed gate laws is given below for bounded-support gates. We address the existence quantifier in PC-7338. This is distinct from the experimental random ensembles discussed in [the simplified OTOC problem](https://arxiv.org/abs/2510.19751) and from the [first-order infinite-temperature regime](https://arxiv.org/abs/2611.24640).

### A two-probe identity

Use the all-zero input. Reserve a left control c and a distant right target t, with $M=X_c$ and $B=Z_t$. On other qubits first apply independent I or X gates with fair probabilities to prepare x, then the uniform polynomial-size bounded-error quantum circuit for L, then a further fair I or X on its answer qubit. Call this circuit V and its last random bit h. With P the projector onto answer one, put $p_{x,h}=\langle0|V^\dagger P V|0\rangle$. Thus $p_{x,1}=1-p_{x,0}$ and $p_{x,0}$ is at least 2/3 on members and at most 1/3 on nonmembers. Use a standard unitary decision circuit with deferred measurements.

After V, apply $R=\exp(-i\pi Y_t/4)$ conditioned on answer one and control one. Denote this doubly controlled gate by D and put $U=DV$. Since V commutes with M, the fourth power defining $F_2$ is conjugate by V to $(D^\dagger B D M)^4$. Evaluate in the two answer sectors. On answer zero the fourth power is identity. On answer one $D^\dagger B D$ is block diagonal in the control with entries Z and $R^\dagger Z R=-X$. Multiplication by M exchanges the two blocks, so squaring gives the diagonal products $-ZX$ and $-XZ$. Both square to minus identity. Therefore exactly
$$
 F_2(U)=1-2p_{x,h}=(-1)^h(1-2p_{x,0}).
$$
The mean is zero and the variance is at least $1/9$ at every length. The random complement avoids any assumption about balance of L. The amplitude is read by a fixed local probe on a pure input, not by a normalized trace.

### Geometry and independent draws

Serialize the uniform circuit for length m and implement its gates on a line by adjacent swaps and bounded-size gates. Returning each wire to its place costs at most linear overhead per gate in the circuit width. Choose a fixed integer polynomial side length $\ell(m)$ strictly increasing and large enough to exceed twice this total depth plus twice the width and a constant. Use a square of $\ell^2$ sites. The computation may run on the top row between c and t at opposite ends. Move the control and the answer beside the right target with adjacent swaps, do D, and undo the permutation. This realizes the stated logical unitary and takes $\Theta(\ell)$ layers. D can be decomposed into a fixed sequence of one- and two-site gates, for example with a clean ancilla computing the conjunction, a controlled rotation and uncomputation. On the clean subspace the logical action and its inverse are exact, with both probes preserving that subspace. Alternatively three adjacent sites suffice as a bounded local support. Unused rows can carry independent gates on any disjoint subcircuit, which cancel from the observable. One may fill the gaps between the chosen side lengths with the circuit for the largest fitting m and route to the actual endpoint. This remains uniform and the hardness argument uses the original subsequence.

If non-point-mass laws at every gate are desired, reserve a neighboring row of zeros for the computational row. Replace each fixed local gate G there by an independent fair choice of two local unitaries acting as G when the adjacent reserved bit is zero and acting respectively as I or X on one of the gate wires when that bit is one, preserving the bit. These unitaries are distinct and of bounded geometric support. The invariant all-zero reserved sector gives exactly the same calculation, including inverse calls. The point-mass version already uses only one- and two-qubit elementary gates. Neither construction asserts independent identical gate laws.

### Reduction

Suppose a randomized polynomial-time estimator succeeds with high probability over gates and coins to error at most $1/n$, with $n=\ell^2$. Given a uniform input x, set just the input gates to its bits and draw h and all remaining randomness normally. This samples precisely the required product law when x is uniform. Correct the estimate by $(-1)^h$ and predict membership by a negative sign. For large lengths estimation success implies decision success. Even joint success at least 3/4 eventually suffices. All dimensions and run times are polynomial in m. Fixing the classical coins, including the extra gate draws, separately for each length gives a nonuniform family with success at least 3/4 on uniform x. Finitely many lengths may be hardwired. This contradicts the assumption. The proof gives no corresponding hardness for a prescribed chaotic ensemble.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
