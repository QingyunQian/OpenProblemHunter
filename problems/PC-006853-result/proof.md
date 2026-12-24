# Shifted cleaning grids force unbounded disjointness even for fracton stabilizer codes

Fixed-dimensional Euclidean lattices with bounded qubit density and bounded generator diameter, including open boxes and periodic tori. No mobility, translation symmetry or bound on the number of logical qubits is needed.

For distance $`d`$ in dimension $`D\ge2`$ the disjointness is $`\Omega(d^{1/(D-1)})`$. The same overlap cap $`c=D`$ suffices for every nonidentity logical Pauli at every size. The construction uses distinct representatives even if cleaning returns the same operator on several grids. The bounded-disjointness alternative is therefore empty in this class.

## Parameters and a direct cleaning proof

Use lattice cells of unit side with at most $`b`$ qubits each. Take an integer $`r\ge1`$ bounding generator diameter in the coordinate sup metric (cyclic for periodic directions). These constants absorb any fixed cell refinement. Use side length $`L`$ for simplicity. Assume a nontrivial encoded qubit. Work with Pauli vectors modulo phases and the binary symplectic pairing. Write $`S`$ for the stabilizer space, so logical representatives are in $`S^\perp`$ and equivalent modulo $`S`$.

Call $`U`$ cleanable if $`S^\perp`$ supported there is contained in $`S`$. Then every $`P\in S^\perp`$ agrees on $`U`$ with some stabilizer. Indeed the symplectic orthogonal of the restriction of $`S`$ to $`U`$ consists exactly of restrictions of $`S^\perp`$ vectors supported in $`U`$, hence pairs trivially with the restriction of $`P`$. Take the double orthogonal. Moreover one can use only generators meeting $`U`$, by dropping the others from the stabilizer product. A union of cleanable regions at pairwise distance greater than $`r`$ is cleanable: for a centralizer element on the union each piece commutes separately with all generators since each generator meets at most one piece. Each piece is thus a stabilizer.

## Boxes cost surface area

Every coordinate box of side lengths at most $`s`$ is cleanable if

```math
6 D b r (s+2r)^{D-1}<d.
```

For a periodic lattice take $`s+2r<L/2`$ to use ordinary box coordinates. Intersect with the sample when appropriate. Here is a proof to specify the constants. For a centralizer element supported in the box, clean its inner boundary layer of thickness $`2r`$ using the previous paragraph. This layer has fewer than $`d`$ qubits by the displayed bound. If it covers the box we are done. Otherwise the new representative splits into a deep interior and a piece outside the box within distance $`r`$ of it. The distance between them is greater than $`r`$. Both are therefore in the centralizer. The exterior shell has at most $`2Dbr(s+2r)^{D-1}`$ qubits by counting face slabs, hence its piece is trivial. What remains represents the original logical class in a strictly smaller box. Iterate. This uses the distance only on shells and applies to disconnected supports within the box.

For an open cube the same proof on the entire sample shows $`d=O(L^{D-1})`$. On a torus take a single grid with a fixed number, say eight, of width-$`r`$ walls per direction, separated as evenly as possible. If $`d`$ exceeded a sufficiently large constant times $`L^{D-1}`$, every complementary box would be cleanable by the preceding estimate. Their separated union could be cleaned and any logical supported on the walls, which have only $`O(L^{D-1})`$ qubits. Taking the constant also larger than this wall bound gives a contradiction. Thus the same distance estimate holds on the torus.

## Many grids with constant congestion

Choose an integer $`t`$ tending to infinity such that

```math
2tr+2r<L/2,\qquad 6Dbr(2tr+2r)^{D-1}<d.
```

One can take $`t=\lfloor c_0\min(L,d^{1/(D-1)})\rfloor`$ for a sufficiently small fixed positive $`c_0`$ and all sufficiently large sizes. By the distance estimate this is $`\Omega(d^{1/(D-1)})`$.

Partition each coordinate axis into consecutive intervals of lengths between $`tr`$ and $`2tr`$ by merging any final short remainder into the preceding interval. For offset $`j=0,\ldots,t-1`$ mark the $`r`$ consecutive layers beginning at zero-based position $`jr`$ in **each** interval, using the same $`j`$ in every direction. Let $`W_j`$ be the union of these walls. The open ends and the cyclic join cause no large gaps because the offset from each interval start is identical. Components of the complement lie in boxes of side at most $`2tr`$, separated by at least $`r`$ intervening layers. They are simultaneously cleanable. The construction also works for clipped lattices by using ambient boxes.

Fix any nontrivial logical Pauli $`P`$. For each $`j`$ clean the complement to obtain a representative $`P_j`$ supported in $`W_j`$. Each coordinate of any qubit can select at most one offset, so the qubit occurs in at most $`D`$ of the $`W_j`$. The resulting list has load at most $`D`$. Even if representatives must be distinct, a repeated vector occurs at most $`D`$ times: take any one qubit in its nonempty support. Deleting duplicates gives

```math
M_D(P)\ge\lceil t/D\rceil,\qquad
\Delta(L)\ge\min_{P\ne I} M_D(P)/D\ge t/D^2.
```

The quantifiers are uniform. Only the stabilizer products used in cleaning depend on the chosen logical. A harmless adjustment for finitely many small sizes is to use just one representative at cap $`D`$.

## Consequence and independent test

The argument includes the X-cube and cubic codes whenever the stated distance hypothesis holds. No motion of an isolated excitation has been inferred. Since there is no finite-disjointness family under the question's assumptions, its conditional universality alternative does not arise. In the framework of arXiv 2012.05260 the infinite-disjointness implication and Corollary 1 then give the obstruction to universal logical sets implemented entirely by local-noise-preserving channels.

The script tests all logical cosets at once on periodic X-cube instances, without using the sufficient asymptotic shell constant. For interior $`I`$ and complementary walls $`W`$ one has $`\dim \pi_I S^\perp=2|I|-\dim S+\dim\pi_W S`$ by symplectic orthogonality. Equality to $`\dim\pi_I S`$ certifies simultaneous cleanability for every logical. It also tests awkward interval remainders and overlap counts separately.

## Context and sources

I use the disjointness question of 2012.05260, the invariant of 1710.07256 and the local correctability ideas of 1011.3529 and 1206.1609. The additional step is to synchronize wall offsets in all directions so overlap stays bounded independently of distance, then control collisions uniformly across logical cosets. I found no prior submission for this question.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6853) · [arXiv 1710.07256](https://arxiv.org/abs/1710.07256) · [arXiv 1011.3529](https://arxiv.org/abs/1011.3529) · [arXiv 1206.1609](https://arxiv.org/abs/1206.1609) · [arXiv 2012.05260](https://arxiv.org/abs/2012.05260)
