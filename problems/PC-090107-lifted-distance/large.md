# PC-90107. Connected Z supports occupying at least nine vertices on each side

This part of the exclusion concerns possible minimum nontrivial Z words of weight at most W (27 ≤ W ≤ 31) supported on at least nine left and at least nine right vertices of the bipartite check graph of H_X. Use the fixed construction and binary bases in instance.py. The new weight-31 witness is checked separately in confirm.py. A minimum representative is connected in this graph. Indeed, the syndrome is local to vertices, so each connected component has zero syndrome. If the sum is nontrivial modulo row(H_Z), then at least one component is nontrivial. The other components would increase the weight.

## Inputs and tags

The graph has 20 vertices on each side. Identify its 56 edge labels with l = 7i+j in zero-based order. The edge at left vertex u with label l ends at v = A_i^{-1}u B_j. Each label gives a bijection from left to right, so lies on exactly one edge at each vertex. Its two 12-bit local labels are a = H_A[:,i] ⊗ G_B[:,j] and b = H_A[:,i] ⊗ G_B[:,P(j)], using the low bit for the first tensor entry. The script large_input.py writes u,v,a,b in this order. It also verifies a particularly simple membership test. Extend row(H_X) by the four rows supported on j=0 with entries H_A[:,i] independent of u. The resulting rank is 484, equal to 1120 minus rank(H_Z), and every row is orthogonal to H_Z. Thus for zero X-check syndrome, Z nontriviality is precisely the nonzero XOR of H_A[:,i] over j=0 edges. The C++ code embeds these four bits in a 12-bit word using the hexadecimal mask 0x249 on a for j=0.

## Search space

All local labels are nonzero and distinct at either vertex type. Hence each occupied vertex has degree at least three. With at least nine active vertices on each side, the maximum degree D is at most W−3·8 = W−24 ≤ 7.

Enumerate maxima D from three to W−24 inclusive. The symmetry sends u to G[7]·u on the left and v to G[6]·v on the right, and sends i to i XOR 3, leaving j fixed. It preserves incidence and reverses the order of the four bits of H_A[:,i], hence preserves zero syndrome, weight and nontriviality. The input script verifies all identities on the entire finite graph and checks directly that the edge permutation preserves the row spaces of both H_X and H_Z by binary rank calculations. Each side has five orbits represented by 0,...,4. Interleave the two lists of representatives, assigning orbit indices 0 to 9, left before right at each index. Choose the earliest orbit containing a maximum-degree vertex and move such a vertex to the orbit representative. Seed every zero-syndrome local mask of size D there. All vertices of earlier orbits must have degree below D. Repetition within an orbit is harmless.

## Local tables and exhaustive recursion

The local minimum cost of each syndrome is the minimum number of incident edges needed to obtain it. Every syndrome is realized by at most four columns, using the four identity columns of H_A and all seven nonzero G_B columns. Four relaxation sweeps of all 4096 syndromes by each label are therefore sufficient. The code enumerates all zero-syndrome local subsets through size seven by increasing label order, pruning when the partial size plus this cost exceeds seven. Lookup lists are indexed by one, two or three included labels and ordered by size. Their counts per side for sizes three through seven are 56, 154, 1176, 9408 and 54272.

The search has a set of touched vertices, including the seed, and a set of completed vertices. Each touched but incomplete vertex stores its required edges from completed neighbors and their partial syndrome. A banned-edge mask records edges excluded at completed neighbors. Neighbor label sets for two distinct completed neighbors are disjoint at any fixed vertex because each label is a bijection. Thus undoing a ban from one vertex leaves the other bans unchanged.

If a touched vertex has k required edges with syndrome a, its final degree is at least max(3,k+cost(a)). This bound permits even the edges already used in the cost calculation and cannot overestimate the minimum. A completed vertex uses its actual degree for the bound. Maintain the sum S on each side of these degree lower bounds minus three per touched vertex. For n touched vertices on that side the final weight is at least 3 max(n,9)+S. Prune if this exceeds W, if 3n>W, or if a vertex degree bound violates D or the orbit restriction. The same inequality gives the largest affordable degree at each open vertex after accounting for the other bounds.

At each step choose an open vertex by a deterministic list-size heuristic. Its legal final masks must lie in the indexed list for its first up to three required labels, through its affordable degree. Scan the list, require every required bit, forbid each banned bit and commit the final selection of the vertex. Only newly selected edges are counted toward the tag. Each adds a required bit at its other endpoint, touching that vertex if necessary. On return undo all changes. Every possible connected solution extending the partial choice follows one of these branches. If no touched vertex is open, connectedness rules out any further edges. Check the tag of every resulting candidate meeting the two occupancy thresholds. A nonzero tag would abort. The code requires assertions enabled.

## Reproduction

Use the same W as in the small-side calculation. For example, set W=30 in the commands below.

~~~sh
W=30
python3 large_input.py > dat
g++ -O3 -march=native -std=c++20 large.cpp -o large
./large "$W" < dat > large.out
~~~

An optional second integer argument selects a single maximum degree for parallel reruns. Each output row gives the maximum degree, seed (0 through 19 on the left, 20 through 39 on the right), number of seed masks, recursive calls and completed qualifying candidates. Diagnostic counters and CPU times are emitted on stderr. For a full run the expected number of rows is 10·(W−26). Every qualifying leaf must have zero tag, or the code aborts. This calculation covers only the case with at least nine occupied vertices on both sides. Smaller-side regimes require the complementary proof supplied separately.
