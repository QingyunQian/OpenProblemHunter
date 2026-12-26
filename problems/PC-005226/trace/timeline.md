# Public research events for PC-5226

This selection records problem-specific events and mathematical drafts. Timestamps mark recording in UTC. Search snippets, account paths, unrelated work and private material are omitted. The submission includes an AI assistance disclosure.

## 2026-12-26 19:32:43 UTC · Literature and scope checkpoint

Compute the mixed response in the COM-resolved level-two sector. Contact projectors can be implemented as pair Taylor coefficients with a Bargmann inner product. Keep the conversion to a thermodynamic current coupling as a separate step.

Base papers include [the cited collection](https://arxiv.org/abs/2107.00437) and [nonlinear dynamics for trapped droplets](https://arxiv.org/abs/2203.02539). Compare the [translation constraints of Fern, Bondesan and Simon](https://arxiv.org/abs/1805.04108).

The [issue search row](search.txt) is from a GitHub GraphQL query for `repo:OpenRSI-Foundation/physics-commons is:issue "PC-5226"` across all states. Columns give the query alias, hit count and any abbreviated titles. The official accepted-solution index was also checked.

## 2026-12-26 19:34:39 UTC · Finite-sector construction

In degree N(N−1)+2 there are two contact zero modes. Use (sum z)²D and (N sum z² − (sum z)²)D, with D the squared Vandermonde. The first derivative is fixed by orthogonality to both zero modes. A weighted bordered system avoids any basis choice for positive-energy states. Cross-check the center-of-mass derivative by raising the ground derivative.

## 2026-12-26 19:36:43 UTC · Independent proof and a curvature kernel

A separate sign proof uses Jacobi coordinates. On each relative symmetric sector at N=3 the contact range has rank one. Projecting the third particle onto orbital six then forces both derivative contributions to have the same negative sign. For the large-radius reduction write the discrete second difference as an integral of a second derivative, keeping the polar correction −u′/r.

## 2026-12-26 19:37:29 UTC · Exact output and an unexpected zero

The first successful remote run gave a negative b_6 for N=3, consistent with the Jacobi proof. The N=3,4,5 vectors have zero at 5,7,9 respectively. Inspecting the power expansion in one coordinate suggests looking at the remaining particles' COM derivative. The computations are recorded in [check.txt](check.txt).

## 2026-12-26 19:38:13 UTC · All-size proof and second evaluation

At power 2N−1 the COM double excitation vanishes before perturbation. Its tangent is orthogonal to the residual pD′ in Q by acting once with the other particles' COM derivative. This proves equation (6). The second solver path now reconstructs every coefficient from the discrete second difference in (1). Exact equality to (2) passed at all four sizes.
