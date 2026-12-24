# Exact fixed-pose Helstrom benchmark for low-dose classification of unregistered phase gratings

An explicit finite weak-phase library, unknown translation and orientation drawn once per specimen, same uniform single-pass probe for the three readouts.

For $`m`$ electrons the image-plane error is one half and the separate Fourier-plane error is $`\cos^{2m}(\delta)/2`$. I give the exact joint quantum minimum and a finite-dimensional receiver for it. Diffraction is optimal for one electron but there is an exponent gain for the collective measurement.

## Library

On a four by four cyclic pixel array write $`g=(1,1,-1,-1)`$. The equal-prior classes have phase $`\delta g(x)`$ and $`\delta g(x+y)`$ with $`\delta=0.20`$ radians. Take a uniform translation on the array and independently one of four uniform quarter turns. Keep both fixed during the $`m`$ exposures. Use distinct temporal modes for successive electrons. Each normalized outgoing wave is

```math
|\psi_f\rangle=c|0\rangle+i s|f\rangle,\qquad c=\cos\delta,\ s=\sin\delta,
```

where zero is the constant normalized wave and $`f`$ the normalized signed pattern. Both have components of modulus $`1/4`$. The incident state is uniform across the specimen.

The first pattern has Fourier support on the axial first orders and the second on diagonal first orders. Each orbit consists of two directions, each with two orthogonal translations and their negatives, all equiprobable. Indeed a unit translation along the pattern has zero sign autocorrelation, and two steps reverse sign. Directions have disjoint supports. Hence each orbit is four orthonormal vectors with both signs. All eight unsigned directions across the two classes are mutually orthogonal.

## Practical receiver

Direct specimen-plane intensities are uniform in all poses, so every decision has error $`1/2`$. Insert a Fourier lens and resolve the diffraction orders. One nonzero count suffices to report its class. After all zero counts use a fair coin. The exact error is $`C/2`$ with $`C=c^{2m}`$. For example 24 single encounters already reduce error below 0.20. Differences within a pose orbit cannot be identified as distinct classes under this prior. Axial versus diagonal modulation survives it.

## Matched quantum limit

For class $`i`$ define $`v_{if}=\psi_f^{\otimes m}`$ and $`a_i`$ the average of its eight $`v_{if}`$. The density matrix is the average of their projectors, not the tensor power of the one-copy average. Inner products in each row of the Gram matrix are one, $`(c^2-s^2)^m`$ and six copies of $`C`$. Therefore

```math
\langle v_{if},a_i\rangle=\|a_i\|^2=w=[1+(\cos 2\delta)^m+6C]/8.
```

Every cross-class inner product is $`C`$, including $`\langle a_1,a_2\rangle`$. Subtracting the two means, the residual spans are mutually orthogonal and orthogonal to both means. Each density matrix is $`|a_i\rangle\langle a_i|`$ plus its own residual block of trace $`1-w`$. A joint receiver resolves those orthogonal blocks and on the remaining span measures the sign of $`|a_1\rangle\langle a_1|-|a_2\rangle\langle a_2|`$. This only requires the span of at most 16 known vectors. The two nonzero signed eigenvalues there for independent means are $`\pm\sqrt{w^2-C^2}`$. Maximizing the success probability by retaining positive eigenvalues of the equiprior difference thus gives

```math
P_{\min}=(w-\sqrt{w^2-C^2})/2.
```

At $`m=1`$ this is $`C/2`$. For $`m\ge2`$ the means contain nonzero class-specific two-excitation components and $`w>C`$, giving strict improvement. At large dose $`P_{\min}\sim2C^2`$. No pose oracle or second passage was used.

## Context and sources

The cited TEM works motivate quantum-limited recognition. The contribution is a closed-form fixed-unknown-pose comparison using disjoint nonzero diffraction supports and two overlapping invariant vectors. No previous Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6808) · [arXiv 2201.09183](https://arxiv.org/abs/2201.09183) · [arXiv 2604.11303](https://arxiv.org/abs/2604.11303)
