# Work log for PC-6343

I started from the common Sylow subgroups in the nice basis bound. Treating them as normal would leave a gap. I used the symplectic commutator to show centrality of each normal prime-power core. For the vector problem, I checked that a projection with two missing diagonal components is diagonal in one of them by its off-diagonal idempotence equations. The four-dimensional factor then required a separate characteristic-two support argument.

* For $D=12$ the minimum full prime power is three. A class contains a four-group and a three-group. The union of the four four-groups has $1+4(4-1)=13$ elements. The translate overlap bound is $2\cdot13-16=10>8$.
* The centrality proof uses elements of coprime order. A unipotent difference squaring to zero would not suffice for an automorphism of the same characteristic.
* For the two missing bases in dimension five, a nonzero shift makes the idempotence equation $D_x+D_{x-h}=-1/5-(C^2)_h/C_h$. Stepping twice along the cycle gives all entries equal.
* In dimension four, two-entry vectors with a purely imaginary relative phase really can have flat Fourier magnitudes. The proof uses the orthonormal triple to force at least one singleton, avoiding any stronger false restriction.
* The complex conjugation in $V\bar E_i$ follows by contracting the first half of a maximally entangled vector. It preserves mutual unbiasedness between the qutrit triples.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10749#issuecomment-8138663848). The contribution is the reduction to product form. Sections 2–4 give an independent proof of existing non-extension results, covering arbitrary candidate vectors. Other dimensions are outside the claim.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
