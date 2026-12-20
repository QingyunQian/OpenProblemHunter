# A nine-pulse lower bound and cut constraints for the six-spin DFS CNOT

Qingyun Qian and Huai-Ming Yu

## Setting

Delete identity pulses. Label sites $1,\ldots,6$ in chain order and bonds by their left endpoint. Drop overall phases, writing a pulse of angle $\theta$ as $cI-isS$ for swap $S$, $c=\cos\theta$, $s=\sin\theta\ne0$. All three-spin internal exchanges preserve the block spin and act on its logical multiplicity, trivially on its gauge spin. Rotation invariance of the complete word implies that the gauge unitary is a phase on each of the singlet and triplet sectors, hence a partial swap up to phase.

## Central bond

Use as logical basis for each block the spin of the two sites **away** from the central bond, singlet first. In the code the boundary Pauli vector compresses to
$$
M\otimes\boldsymbol\sigma_g,\qquad M=\mathrm{diag}(1,-1/3).
$$
The spectator-pair spin is conserved by that vector, so the off-diagonal logical matrix elements vanish. Its Z expectation for gauge up is 1 for the singlet pair and $(1-2)/3$ for the triplet pair by coupling spin one to a half. Rotation covariance gives the other components. Thus compression of the bridge swap in a gauge sector with $\boldsymbol\sigma_A\cdot\boldsymbol\sigma_B=\lambda$ is
$$
K_\lambda=(I+\lambda M\otimes M)/2.
$$
In logical order $00,01,10,11$, the spectra on the triplet and singlet are respectively $(1,1/3,1/3,5/9)$ and $(-1,1,1,1/3)$. Denote a compressed pulse by $F_\theta(K)=cI-isK$.

No central pulse would give a product. A single one loses norm in the triplet compression, which block-internal unitaries cannot repair. For two pulses at angles $\alpha,\beta$ strip off the initial and final internal rotations. The intervening internal word acts as $L=L_A\otimes L_B$ on the code and preserves the orthogonal complement. On each sector the stripped code action $W_\lambda$ satisfies
$$
L F_\alpha(K_\lambda) = F_\beta(K_\lambda)^\dagger W_\lambda .
$$
This follows by multiplying the leakage-free equality by the inverse last pulse before projecting. The two $W_\lambda$ are unitary and proportional to each other.

Multiply by the adjoint on the right in the triplet equation. Taking traces gives $\sin^2\alpha=\sin^2\beta$, since $\operatorname{Tr}(I-K_1^2)>0$. Thus $L$ commutes with $K_1^2$ and preserves its simple eigenline $00$. As a product, $L$ must be diagonal. Every listed eigenvalue is nonzero. Therefore $W_\lambda$ is $L$ times the diagonal function
$$
f(x)=(\cos\alpha-i x\sin\alpha)/(\cos\beta+i x\sin\beta).
$$
The singlet-to-triplet ratio at logical positions 01 and 11 must agree, so
$$f(1)/f(1/3)=f(1/3)/f(5/9).$$
Consequently the triplet diagonal has cross ratio one, hence factors into two one-qubit unitaries. Local pre- and post-rotations cannot turn it into CNOT. Bond 3 is needed at least three times.

## Inner bonds

For bond 2 take the pair 1,2. For bond 4 take the pair 5,6. Denote the pair-singlet projector by $P$. Every pulse except that bond commutes with $P$. If there is at most one pulse there, the probability of remaining singlet on an initially singlet pair is independent of the entire remaining state. Indeed $P S P=P/2$ for the swap of a singlet site and its outside neighbor, by the maximally mixed one-spin marginal. The survival probability is $c^2+s^2/4$ (or one if absent).

On either encoded block the singlet of the specified outer pair has a real logical state $|a\rangle$ with computational probabilities $1/4,3/4$. This follows by taking the overlap of the two distinct pair-singlets, of magnitude $1/2$, for gauge up. For control in this state and target in the logical X eigenstates, CNOT gives control singlet survival probabilities $1$ and $|\langle a|Z|a\rangle|^2=1/4$. For target in this state and control in 0 or 1 it gives target survival probabilities $1$ and $|\langle a|X|a\rangle|^2=3/4$. The gauge unitary does not affect either test. Thus each inner bond occurs at least twice.

## End bond and counting

Prepare the target in logical zero. Site 6 then carries the entire target gauge qubit, independent of the other sites. Take the control gauge maximally mixed and separately test logical controls 0 and 1. With at most one pulse on bond 5 the Bloch response at site 6 to its own input is multiplication by $c^2$ (one for no pulse). At the instant of that pulse the rest is independent of site 6 and rotation invariant, so the neighboring spin is maximally mixed. Later pulses on the rest leave the marginal unchanged.

The required gauge partial swap has response $b=\cos^2\phi$ at target gauge with control gauge maximally mixed. The output logical target is 0 or 1 respectively, so the required site-6 responses are $b$ and $-b/3$, using now the singlet or triplet of the defining target pair. Thus $c^2=b=-b/3$, forcing one full physical swap and a full gauge swap in the single-pulse case. Absence is impossible.

If there is exactly one such pulse, prepare both logical zeros with independent variable gauge states. Site 1 carries the control gauge, which must reach site 6. Its influence must traverse bond 1 before the sole pulse on bond 5. Apply the same argument to the inverse word, also an exact CNOT with swapped gauges. It requires bond 1 after that pulse in the original word. This causal test uses product inputs of the two gauges and the two fixed pair singlets, so no initial correlations with the sending spin are needed.

The counts with two or more end pulses sum to at least $0+2+3+2+2=9$. With one they sum to at least $2+2+3+2+1=10$. In particular nine pulses would require exactly the first count vector. No sufficiency is asserted.

## Sources

- [PC-90469](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90469)
- [Proposal #3689](https://github.com/OpenRSI-Foundation/physics-commons/issues/3689)
- [Fong and Wandzura, DFS convention and construction](https://arxiv.org/abs/1102.2909)
- [QArena exchange-only CNOT benchmark](https://qarena.ai/b/eocnot)
