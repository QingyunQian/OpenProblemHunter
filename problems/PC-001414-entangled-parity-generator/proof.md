# Learning an entangled source's Bell-output law

Here is one class with an unconditional separation in total learning cost. The resource is coherent storage across source arrivals. Generation alone after training is easy. The construction adapts hidden-Pauli learning to a generative target.

## Same source interface

The source supplies independent $(n+2)$-qubit specimens, one per call. Both learners may choose their own readout. The classical deep learner has arbitrary classical memory, training and randomized generation and is even granted an arbitrary adaptive whole-specimen POVM per call, but carries no quantum memory between calls. The layered quantum learner can retain a specimen and couple it to the next one. Neither receives the state description, a simulator oracle or free target samples. The target is the fixed two-copy measurement law below. After training require, with probability at least $2/3$ for every source, a reusable generator within TV $1/5$ of that law with **no further source calls**.

Let $D=2^n$ and $P$ range over the $D^2-1$ nonidentity unsigned Hermitian Pauli words. Write $\Phi_s=(|00\rangle+s|11\rangle)/\sqrt2$ for $s=\pm1$. Give each specimen state
$$\rho_P=\tfrac12\sum_s |\Phi_s\rangle\langle\Phi_s|\otimes(I+sP)/D.$$
Each state is entangled across its first qubit versus the rest: measuring $P$ on the data on the second side and conditionally flipping the phase of the second flag qubit deterministically extracts a Bell pair. Preparation given the label takes linear gates by a product eigenbasis and one parity constraint.

## Target and training

On two specimens measure both flag signs in the Bell basis, and Bell-measure corresponding data qubits across the two specimens. Retain the two signs and $2n$ bits $y$ reporting the minus signs of local XX and ZZ outcomes. For each site $Y\otimes Y=-(X\otimes X)(Z\otimes Z)$. Thus the eigenvalue of $P\otimes P$ is $(-1)^{v\cdot y+c}$, where $v$ is the binary word of X and Z exponents and $c$ is the parity of Y factors. Every data Bell vector is maximally entangled across specimens, so the two terms linear in $P$ have zero diagonal. The exact target assigns
$$\Pr(s,t,y)=\frac{1+st(-1)^{v\cdot y+c}}{4D^2}.$$
In particular $y$ is uniform and $st$ labels an affine parity. Distinct targets are at TV $1/2$ because the affine labels disagree on half of all $y$.

Use $m=2n+4$ pairs. The Bell layers use $O(n)$ elementary gates per pair. Solve the binary linear equations for the affine label. For any wrong nonconstant difference the chance of agreement on all pairs is $2^{-m}$, and a constant nonzero difference never agrees. A union bound gives failure below $1/8$. Training takes $O(n^3)$ bit operations and $O(n^2)$ classical storage, plus $O(n)$ live qubits. Compile a layered generator using Hadamards to supply uniform bits for $s,y$ and CNOTs plus a fixed offset to supply $t$, then measure. The cost for $K$ new samples is $O(Kn)$ gates and zero additional copies. No variational optimization oracle is involved.

## Classical lower bound

Compare with a null source replacing $P$ by zero. For any POVM effect $E_z$, write $E_{zs}=\langle\Phi_s|E_z|\Phi_s\rangle$ on data, $B_z=E_{z+}+E_{z-}$ and $A_z=E_{z+}-E_{z-}$. The null probability is $\mathrm{tr}B_z/(2D)$ and the change is $\mathrm{tr}(A_z P)/(2D)$. For uniform hidden $P$, Pauli orthogonality and $\|A_z\|_2\le\mathrm{tr}B_z$ (Hilbert–Schmidt norm) give
$$\mathbb E_P|\mathrm{tr}(A_zP)|\le\sqrt{D/(D^2-1)}\,\mathrm{tr}B_z.$$
Summation bounds the average one-call TV by $\tfrac12\sqrt{D/(D^2-1)}$. The argument also integrates over POVM densities relative to the trace measure.

With $N$ adaptive calls replace calls by null ones starting at the beginning. In each comparison the common prefix is null and independent of $P$, so even its chosen POVM obeys the bound. The remaining adaptive suffix is a stochastic channel for fixed $P$. Hence average transcript TV is at most $N$ times the one-call bound. Include training randomness in the transcript. Each trained generator law can lie within $1/5$ of at most one target by the triangle inequality. Under the null transcript its mean success is therefore at most $1/(D^2-1)$. Consequently
$$N\ge 2\sqrt{(D^2-1)/D}\,[2/3-1/(D^2-1)].$$
For polynomial output batches this is exponential versus polynomial end-to-end cost, independent of classical network size. This argument would fail with joint two-copy readout supplied for free: the same parity training would then work classically. It is a memory/access separation, not a blanket advantage over classical sampling from a learned description.

## Finite check

Enumerate Bell labels and compare every pair of nonzero words at small sizes.
