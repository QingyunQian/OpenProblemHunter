# Research session · PC-91687

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:30:50 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/4584.json) · PC-091687

Take an open chain of $n$ spin-$1/2$ particles. With $X,Y,Z$ the Pauli matrices, fix the antiferromagnetic exchange to $+1$ on every bond in these units,
$$
H=\sum_{j=1}^{n-1}(X_jX_{j+1}+Y_jY_{j+1}+Z_jZ_{j+1})
+\sum_{j=1}^n(h_j^x X_j+h_j^y Y_j+h_j^z Z_j).
$$
The input explicitly lists the three rational field components at each site and two rational thresholds $a<b$. All numbers have polynomial bit length in $n$. Field directions may vary freely, but impose the exact bound
$$
(h_j^x)^2+(h_j^y)^2+(h_j^z)^2\le 16\qquad (1\le j\le n)
$$
at every site, including the two ends.

Promised that $\lambda_{\min}(H)\le a$ or $\lambda_{\min}(H)\ge b$, with $b-a$ at least inverse polynomial in $n$, decide whether the first case holds.

**Is this promise problem QMA-complete under deterministic polynomial-time many-one reductions?** QMA allows a polynomial-size quantum witness checked by a polynomial-time quantum verifier with bounded error.

## 2027-01-01 19:11:29 UTC · Literature search and source inspection

```text
Peng Wu 1D Heisenberg QMA hardness cap 4 field perturbation exchange open chain
site:github.com/OpenRSI-Foundation/physics-commons "PC-91687" solution
https://doi.org/10.5281/zenodo.25645967
https://zenodo.org/records/25645967
Complexity classiﬁcation of local Hamiltonian problems (https://www.dr-qubit.org/publications/quantum_Schaeffer.pdf#page=21)
# What if no gap in 1d? How hard is it to compute ground state energy to accuracy 1/N^4? (https://pcts.princeton.edu/sites/g/files/toruqf1126/files/documents/Hastingsqmb.pdf#page=24)
Oracle Complexity Classes and Local Measurements on Physical Hamiltonians (https://drops.dagstuhl.de/storage/00lipics/lipics-vol154-stacs2020/LIPIcs.STACS.2020.20/LIPIcs.STACS.2020.20.pdf#page=8)
Cubitt, T., & Montanaro, A. (2016). Complexity Classification of Local (https://research-information.bris.ac.uk/ws/files/60590784/lham_sicomp_final.pdf#page=23)
Electronic Structure in a Fixed Basis is QMA-complete (https://link.aps.org/pdf/10.1103/PRXQuantum.3.020322#page=8)
Spin Chain Basis Construction | Quantum Mechanics (https://qm.qft.org/computational-qm/spin-chain-basis-construction/)
QMA-hardness of continuum Coulomb energy with unit nuclear charges | Plectis Atlas (https://wcook04.github.io/plectis-atlas/papers/QMA-hardness-of-continuum-Coulomb-energy-with-unit-nuclear-charges-Septemb
CertifiedGaps.Heisenberg.OpenChain (https://sirui-lu.com/CertifiedGaps/docs/CertifiedGaps/Heisenberg/OpenChain.html)
```

## 2027-01-01 19:17:07 UTC · Literature search and source inspection

```text
Peng Wu QMA Heisenberg chain fields 4 5 QMA Hamiltonian quantum field anisotropy
Chapter 1. Open Quantum Systems (https://thomasmalthouse.com/assets/reedthesis.pdf#page=22)
Heisenberg Chain | Quantum Mechanics (https://qm.qft.org/many-body/heisenberg-chain/)
Heisenberg Chain: Model Reference | Quantum Mechanics (https://qm.qft.org/reference/heisenberg-chain-model/)
Institut f¨ur Theoretische Physik I (https://elib.uni-stuttgart.de/server/api/core/bitstreams/77d6dd48-f57b-403b-bb8e-6e19df46ce1e/content#page=22)
Quantum Chaos, Digitisation, and the Universality of Trotterisation Behaviours in Hamiltonian and Liouvillian Quantum Simulations (https://opus.lib.uts.edu.au/bitstream/10453/181020/1/thesis.pdf#page=65)
Introduction (https://www.gemmer.physik.uni-osnabrueck.de/vorthome/aachen2008b.pdf#page=6)
Quantum teleportation in Heisenberg chain with magnetic-field gradient under intrinsic decoherence (https://www.nature.com/articles/s41598-024-60321-1)
few directions in which one can carry forward. (https://arxiv.org/pdf/cond-mat/0505594#page=7)
```

## 2027-01-01 19:24:42 UTC · Literature search and source inspection

```text
Heisenberg chain saturation field dilute magnons 1D exact field ground state QMA
https://arxiv.org/abs/2612.40049
https://arxiv.org/abs/2612.45598
https://openquantumproblems.com/p/A61
Heisenberg Chain | Quantum Mechanics (https://qm.qft.org/many-body/heisenberg-chain/)
Heisenberg Model | Quantum Mechanics (https://qm.qft.org/many-body/heisenberg-model/)
XXZ Chain | Quantum Mechanics (https://qm.qft.org/many-body/xxz-chain/)
Atomic wires on substrates: Physics between one and two dimensions (https://www.sciencedirect.com/science/article/pii/S0167572924000086)
Fingerprints of cluster-based Haldane and bound-magnon states in a spin-1 Heisenberg diamond chain (https://iopscience.iop.org/article/10.1088/2058-9565/ae49bb/pdf#page=5)
FiniteTemperature Dynamics of One-Dimensional Quantum Magnets (https://edocs.tib.eu/files/e01dh08/565789619.pdf#page=36)
ADAM IAIZZI, KEDAR DAMLE, AND ANDERS W. SANDVIK (https://iaizzi.me/wp-content/uploads/2019/01/physrevb.95.174436.pdf#page=4)
arXiv:cond-mat/0005174v1  [cond-mat.str-el]  10 May 2000 (https://arxiv.org/pdf/cond-mat/0005174#page=1)
```

## 2027-01-01 19:26:33 UTC · Remote CPU check · check.py

```text
import itertools as it
import numpy as np
for n in range(2,10):
    for k in range(n+1):
        states=[set(s) for s in it.combinations(range(n),k)]
        idx={tuple(sorted(s)):i for i,s in enumerate(states)}
        M=np.zeros((len(states),len(states)))
        for j,S in enumerate(states):
            M[j,j]+=8*k
            for q in range(n-1):
                edge={q,q+1}
                if len(edge&S)==1:
                    M[j,j]-=2
                    M[j,idx[tuple(sorted(S^edge))]]=-2
        F=M.copy()
        for j,S in enumerate(states):
            F[j,j]-=4*sum(q in S and q+1 in S for q in range(n-1))
        bound=sum(4-4*np.cos(j*np.pi/(n+1)) for j in range(1,k+1))
        assert np.linalg.eigvalsh(F)[0]>=bound-1e-10
        assert np.linalg.eigvalsh(M)[0]>=np.linalg.eigvalsh(F)[0]-1e-10
    print(n,'all sectors passed')
```

## 2027-01-01 19:26:45 UTC · Execution output · python3 check.py

```text
2 all sectors passed
3 all sectors passed
4 all sectors passed
5 all sectors passed
6 all sectors passed
7 all sectors passed
8 all sectors passed
9 all sectors passed

```

## 2027-01-01 19:28:49 UTC · Manuscript and verification notes

## Repulsive sectors

Subtract the diagonal energy of the all-up state, so the true ground energy $E$ is nonpositive. Write $k$ for the number of down spins. Change sign on alternating sites to make hops negative. At $h^z=-4$ the sector Hamiltonian is the exterior-power **sum** of the one-body tridiagonal matrix with diagonal 4, endpoint additions 2, and off-diagonal $-2$, plus $4\sum n_jn_{j+1}$. Indeed each unlike bond lowers diagonal energy by two, and moving a particle to an adjacent hole crosses no other particle. For $n=1$ both endpoint additions apply. At the actual longitudinal fields subtract $2\sum d_j n_j$. The cap gives $d_j\ge0$.

Let $T$ be the one-body matrix without endpoint additions. For a normalized vector with zero boundary values telescoping squares and Cauchy–Schwarz give
$$
\|x\|_\infty^2\le2\|\nabla x\|_2=\sqrt{2\langle T\rangle}.
$$
If $\sum d_j\le A/n$, the defect costs at most $\langle T\rangle/2+4A^2/n^2$ by completing the square. This form inequality lifts to the particle sum. The sine eigenvalues $4-4\cos(\pi j/(n+1))\ge8j^2/(n+1)^2$ and repulsion imply a sector lower bound
$$
H_{kk}\ge n^{-2}\left(k^3/3-4A^2 k\right).
$$
In particular an individual inward defect may be of order $1/n$, with no sitewise $1/n^2$ assumption.

## A recursive tail bound

Let $b^2=\sum_j[(h_j^x)^2+(h_j^y)^2]\le B^2 n^{-4-2\eta}$, allowing $\eta=0$. The off-diagonal block $k\to k+1$ has norm at most $b\sqrt{k+1}$. For each output set apply Cauchy–Schwarz to its $k+1$ terms as a sum, then sum squared weighted inputs over possible additions. There are no longer jumps. On the subspace of sectors $\ge m$ absorb every cross term by $2xy\le x^2+y^2$. For $m\ge m_0(A,B)$ the restricted Hamiltonian is bounded below by $m^3/(6n^2)$, choosing $m_0$ so $4A^2 k+2B\sqrt{k+1}\le k^3/6$ thereafter.

Project a normalized ground vector onto that tail with norm $t_m$. Invert the restricted Hamiltonian minus $E$ there. Only the boundary block enters the inhomogeneous term, so
$$
t_m\le 6B n^{-\eta}m^{-5/2} t_{m-1}.
$$
No gap between successive low eigenvalues is used. If $E_{<m}$ is the minimum below the cutoff, the projected ground state and its eigen-equation yield
$$
0\le E_{<m}-E\le b\sqrt m\, t_m/\sqrt{1-t_m^2}
$$
when $t_m<1$. For positive fixed $\eta$, taking $m=m_0+O(1+q/\eta)$ suffices for error below $n^{-q}/4$ for all sufficiently large $n$. For $\eta=0$, the product of the $m^{-5/2}$ factors permits $m=O_q(1+\log n/\log\log n)$. Cutoffs beyond $n$ just retain the full space.

The truncated dimension is at most $(n+1)^m$. Matrix entries remain Gaussian rationals of polynomial bit size, and comparison at a rational midpoint can use exact Hermitian inertia via realification and rational elimination (or principal minors for positive definiteness). This gives the two time bounds including the chosen accuracy for a promised gap at least $n^{-q}$. The noncollinear subclass is nonempty, for example longitudinal offsets $1/n^2$ and transverse components of magnitude at most $n^{-3}$ in varying directions obey the cap for large $n$.

Rebuilt the spin-basis diagonal and hopping matrix independently for every sector through nine sites. Subtracting nearest-neighbor repulsion leaves a minimum at least the Dirichlet free-fermion sum. The recursion and complexity estimates are analytic.

## 2027-01-01 19:30:54 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:

```

## 2027-01-01 18:42:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were none. Official solution entries consulted at this stage were none.

## 2027-01-01 19:31:00 UTC · Scope after checks

A tractable promise subclass touching the exact cap, including spatially inhomogeneous, noncollinear fields. The bound uses integrated field defects relative to a saturation direction.

Rebuilt the spin-basis diagonal and hopping matrix independently for every sector through nine sites. Subtracting nearest-neighbor repulsion leaves a minimum at least the Dirichlet free-fermion sum. The recursion and complexity estimates are analytic.
