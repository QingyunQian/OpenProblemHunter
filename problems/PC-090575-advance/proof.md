# A fourth-root robustness bound for connected excitation states and a square-root bound on thin fibers

[PC-90575](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90575)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For arbitrary positive amplitudes on a connected fixed-occupation support the vector-error exponent can be taken to be 1/4 independently of the number of parties and levels. It improves to 1/2 when each chosen transfer edge has only two strings in its spectator fiber, in particular for qubits. Constants can depend on the target. This is a robustness refinement for a subclass.

## Argument

[Han and Bu](https://arxiv.org/abs/2612.30464) address exact certification and [#5326](https://github.com/OpenRSI-Foundation/physics-commons/issues/5326) gives a general robustness claim. We use the conditional-pair strategy familiar from [Šupić et al.](https://arxiv.org/abs/1707.06534) and the robust tilted CHSH relations of [Bamps and Pironio](https://arxiv.org/abs/1504.06960). Qingyun Qian proposed [#4152](https://github.com/OpenRSI-Foundation/physics-commons/issues/4152).

Let the target be $\sum_{x\in S}c_x|x\rangle$ with positive real coefficients, unit norm, fixed total occupation and finite local alphabets starting at zero. Join strings differing by a unit transfer between two sites. Require a connected graph and fix a spanning tree. Intersect this family with the genuine entanglement promise in the question. It includes the full slice at any intermediate total with every alphabet nontrivial. Indeed across each cut more than one local total is possible, and the corresponding left and right sectors are orthogonal. Connectivity follows by transferring from a surplus coordinate to a deficit coordinate.

Use the full occupation measurement Z and, at each site for every adjacent level pair, one shared swap measurement X with the two eigenvalues on that pair and a separate inactive outcome on the complement. For each tree edge freeze all spectators to their common Z values. On the remaining two parties label the two specified pairs so the larger coefficient corresponds to 00 and the other to 11. Equal weights allow either order. In this fiber the two prescribed branches are the only ones active on either party, by fixed total. Add two edge-specific measurements on Bob, the Pauli directions $\cos\mu\, Z\pm\sin\mu\,X$ within his pair, with inactive outcome outside. Here $\tan\mu=\sin 2\theta$ and $\tan\theta$ is the smaller coefficient divided by the larger. Include the analogous measurements on Alice to test in reverse. The target table for these finitely many settings is the experiment. All X swaps used for extraction are shared across edges with the same local pair.

## Local relations with an inactive outcome

Work with an arbitrary purification and simultaneous local projective dilations, obtained using a fresh initialized register for each setting. Let every table entry have error at most e. All implicit constants below are independent of device dimensions. After conditioning on the spectator outputs we have a unit vector u. This conditioning only changes constants since the ideal probability is positive. Let v be the sum of its two joint Z branches 00 and 11, and $w=u-v$. The norm of v is bounded below. Every mismatch of active flags for settings on these two parties has probability $O(e)$, as does a joint Z outcome active on one side but not one of the two branches.

Extend any dichotomic measurement to a reflection by assigning +1 to its inactive sector. For Z allow either constant sign outside its pair. If Q is the active projection of any setting on either side, then
$$
 \|Qu-v\|=O(\sqrt e).
$$
Indeed compare it to the opposite Z-active projection on u, using commutation and the flag mismatch. The latter projection gives v up to bad Z branches. Thus each single or joint correlator of the extended reflections on normalized v has the ideal active-pair value up to $O(\sqrt e)$. For a joint correlator replace v by $Q_AQ_Bu$ using the same mismatch, evaluate the active table sum, and divide by $\|v\|^2$. The same argument works for marginals.

Write $h=e^{1/4}$. The tilted expression
$$
 \alpha Z_A+Z_A(B_++B_-)+X_A(B_+-B_-),\qquad
 \alpha=2\cos(2\theta)/\sqrt{1+\sin^2(2\theta)}
$$
is within $O(\sqrt e)$ of its maximum $\sqrt{8+2\alpha^2}$ on normalized v. The state-dependent anticommutator estimate in the tilted CHSH sum-of-squares argument gives $\|\{Z_A,X_A\}v\|=O(h)$, including ordinary CHSH at equal coefficients. This applies for both choices of the sign on the inactive Z sector. Repeat for Bob using the reverse test. Project onto a single branch using the other party's Z outcome. If $v_b$ is branch bb, on each side X sends it into the opposite local Z level with residual norm $O(h)$. Indeed the anticommutator bounds the projection onto the same eigenvalue and one sign choice includes the inactive sector there.

The two sides commute, hence $U=X_AX_B$ sends $v_b$ into the opposite joint branch subspace up to $O(h)$. Its diagonal matrix element on $v_b$ is $O(h^2)$, since it is the inner product of the two same-level compressions of the individual X reflections applied to $v_b$. The active X-X correlator is $\sin 2\theta+O(h^2)$ and the two branch probabilities have error $O(e)$. Subtracting the diagonal terms gives
$$
 \mathrm{Re}\langle v_1,Uv_0\rangle=\|v_0\|\|v_1\|+O(h^2).
$$
Consequently U matches the normalized branches with vector error $O(h)$.

If the spectator fiber in S has only two strings, redo the two tilted tests directly on u. Every correlator has error $O(e)$ without filtering, so the anticommutator error on u and then on v is $O(\sqrt e)$, since $\|w\|=O(\sqrt e)$. The X-X expectation on v differs from that on u by only $O(e)$ because Uv lies in the two-branch subspace up to $O(\sqrt e)$ and w is orthogonal to it. The preceding calculation thus gives $h=\sqrt e$ for such edges.

## No iterative loss of exponent

Locally copy the Z outcome to the output and apply to the junk, controlled by level j, the ordered unitary $W_j=X_{01}X_{12}\cdots X_{j-1,j}$ with $W_0=I$. This is an isometry. The two controlled products for neighboring strings differ by exactly the two rightmost swaps at the changing sites, including when the direction of the transfer is reversed, by $X^2=I$. Thus the resulting normalized junk vectors differ by $O(h)$ along every edge. Sum these norms along tree paths to a fixed root. The off-support mass is $O(e)$ and all positive branch amplitudes have error $O(e)$. Orthogonality of the output labels proves the claimed global vector bound, with one junk vector and zero conjugate branch. Edge constants can be large for small amplitudes. There is no uniform bound in the target. Thin fibers include every binary slice by the fixed-sum condition.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
