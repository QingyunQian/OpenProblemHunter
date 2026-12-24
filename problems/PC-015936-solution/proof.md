# Odd-dimensional entangled-state analysis at minimum photon number

The success probability here is for entanglement swapping on two maximally entangled pairs, as in the question. Conclusive outcomes need not be members of one prescribed orthogonal Bell basis. Each is an explicitly known maximally entangled bra. Assume ideal indistinguishable photons, lossless mode transformations and detectors resolving the ports and time-bin occupations. The entangled auxiliary state is supplied, as in the even-dimensional protocol. Vacuum modes count as zero photons.

## A two-hole rule

Let $`A,B`$ be the single-photon inputs and $`C`$ a third spatial rail. For $`i<j`$ let

```math
|\widehat{ij}\rangle_C=\prod_{t\notin\{i,j\}}c_t^\dagger|{\rm vac}\rangle .
```

The time bins are orthogonal, so these are normalized orthogonal Fock states. Supply

```math
|\chi\rangle_C=\sum_{i<j} c_{ij}|\widehat{ij}\rangle_C,\qquad
 \sum_{i<j}|c_{ij}|^2=1 .
```

Use a balanced three-port at each time bin with transformation from input rails $`(C,A,B)`$ to output port $`k=0,1,2`$ given by the row $`(1,\omega^k,\omega^{2k})/\sqrt3`$, $`\omega=e^{2\pi i/3}`$. Detect all outputs, accepting one photon in every time bin, regardless of port. Denote the port list by $`k_t`$. Write $`D_k=\operatorname{diag}(\omega^{k_t})`$ and $`C_0`$ for the symmetric matrix with upper triangle $`c_{ij}`$ and zero diagonal.

The amplitude matrix on the two logical inputs is exactly

```math
M_k=3^{-d/2}D_k C_0 D_k^2. \tag{1}
```

Indeed the input basis ket $`|i\rangle_A|j\rangle_B`$ with distinct bins can only succeed with holes $`\{i,j\}`$. Each occupied bin then has one photon, and multiplication of the port amplitudes gives (1). Equal bins cannot succeed. There is no bunching factorial. Each unordered pair appears once in the state, and both orders occur in (1).

The key is that the holes may **overlap between terms**. If $`C_0=\sqrt{2/d}\,U`$ for a symmetric hollow unitary $`U`$, the auxiliary state is normalized since $`\sum_{i<j}|U_{ij}|^2=d/2`$. Every record in (1) has equal nonzero singular values, hence is maximally entangled after normalization. For an input which is the two local halves of maximally entangled pairs, the remote state has coefficient matrix $`M_k/d`$, up to the bra convention. A local inverse of the known unitary $`D_kUD_k^2`$ (with the corresponding complex conjugation if needed) corrects the normalized state. The probability of one record is

```math
\frac{\|M_k\|_F^2}{d^2}=\frac{2}{3^d d^2}.
```

The $`3^d`$ records are orthogonal detector outcomes, so their probabilities sum to $`2/d^2`$. This is an actual projection protocol, without using any favorable input ensemble to select a hidden subset of the records.

## One odd block is enough

For five bins in cyclic order choose

```math
U_5=\frac12\begin{pmatrix}
 0&1&\omega&\omega&1\\
 1&0&1&\omega&\omega\\
 \omega&1&0&1&\omega\\
 \omega&\omega&1&0&1\\
 1&\omega&\omega&1&0
 \end{pmatrix}.
```

The row norms are one. For either nonzero cyclic distance up to reversal the overlap is $`(1+\omega+\bar\omega)/4=0`$. Thus this is a complex symmetric zero-diagonal unitary. For every odd $`d\ge5`$ take

```math
U=U_5\oplus
 \bigoplus_{j=1}^{(d-5)/2}\begin{pmatrix}0&1\\1&0\end{pmatrix}.
```

This works also at odd primes. Each auxiliary superposition has only $`10+(d-5)/2`$ terms and exactly $`d-2`$ photons. The record normalization counts only one unordered pair per term. In particular the amplitude magnitudes on the ten terms of the first block are half those on the disjoint pairs.

There is no exponential-size auxiliary specification. Even if prepared sequentially with a controlled source, across every temporal cut its Schmidt rank is at most the number of displayed product terms. Successive Schmidt decompositions give isometries from this size of memory into a time-bin occupation and the next memory. Concretely take orthonormal suffix bases at consecutive cuts, expanding each old suffix basis vector in the local occupation basis times the next suffix basis. The columns are orthonormal, the initial and final bond dimensions are one, and this produces the desired state without a final which-term register. This observation is about supplying the resource. The analyzer itself uses only passive mixing and counting.

## The qutrit exception with one auxiliary photon

A symmetric hollow three-by-three unitary is impossible. Every two rows have just one possible common nonzero column, forcing at most one nonzero entry per column, inconsistent with a fixed-point-free symmetric permutation of odd size. Instead take the uniform one-photon auxiliary over three bins, so $`C_0=(J-I)/\sqrt3`$, with $`J`$ all ones. Apply a passive filter on B before the three-port, conditioning on vacuum in the loss output. Its single-photon transmitted matrix is

```math
V=(J-I)^{-1}=J/2-I .
```

This has eigenvalue $`1/2`$ along the uniform vector and $`-1`$ on its orthogonal space. Rotate to these modes, attenuate the uniform mode by a beam splitter of amplitude transmission $`1/2`$ with a vacuum input, phase flip the other two, and rotate back. This is a time-bin mode unitary dilation, realizable also by using parallel rails for the bins. The filter costs **no additional photons**.

Keep only one-count-per-bin records with all ports equal. For each of these three choices the phases cancel and the actual amplitude matrix **including** the vacuum filter is

```math
3^{-3/2}(J-I)V/\sqrt3=I/9 .
```

Each record therefore succeeds with probability $`(3/81)/9=1/243`$, for total $`1/81`$. It is unnecessary to renormalize the input after filtering. This is only a lower bound on what is possible at three.

All these protocols attain the photon-count minimum specified in the question. None requires enlarging the logical entanglement dimension or counting extra ancillary photons as free. The script expands the two-hole construction directly in integer pairs representing $`\mathbb Z[\omega]`$, checking every port pattern for $`d=3,5,7,9`$ and the exact probabilities.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
