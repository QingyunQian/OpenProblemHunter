# PC-90101 | Large supports through weight 36

Use the column order, graph and eight logical tests from the case 7 construction in the parent directory. The data file `../dat` contains both sectors. X uses the graph of $H_Z$ and Z that of $H_X$. Each selected physical column is one edge. At every vertex the selected 12-bit labels must XOR to zero. Edge labels have the same order $6i+j$ at every vertex since each of the 48 labels is a perfect matching between the two sides. They are distinct and nonzero locally, so every occupied vertex has degree at least three. The weight equals the sum of occupied degrees on either side. The tag of a word is the XOR of its eight-bit edge tags and is nonzero exactly for a nontrivial zero-syndrome word.

This part covers words with **both sides occupying at least eleven vertices**, and the following branches with **exactly ten on a designated side**. Write $h$ for the number of degrees above three among the ten. The budget $36-30=6$ gives $h\le6$. We cover $h\le4$ and $h=5$ here. The $h=6$ branch is separate. Both source orientations are run for each sector at size ten. The ten-source searches place no occupancy restriction on the target side. With the complementary smaller-side search and the separate $h=6$ test this is exhaustive.

## Ten sources

Translation of vertex labels and group indices by six modulo 18 preserves both check row spaces. A source set of size four or five cannot be fixed by this action since each orbit has size three. The least integer bit masks in these orbits number $\binom{18}4/3=1020$ and $\binom{18}5/3=2856$. The support may always be translated after choosing the distinguished positions.

At every source the programs enumerate all local zero sums of degree three. There are 32. Each uses a single value of $i$, checked directly for every enumerated mask. For degree four there are 108 words whose binary span has dimension 32. These facts are checked where used.

### At most four high degrees

[ten_regular.cpp](ten_regular.cpp) selects four unrestricted sources containing all high degrees, padding with occupied sources if necessary. After translation to the representative, order the 14 remaining labels increasingly. Six are occupied, each with degree three. Let the earliest of these be the fifth eliminated source, at zero-based position $f=0,\ldots,8$. Solve its local equation independently within each of its eight batches of six labels, resetting the local pivots at each batch. This permits every degree-three word there because each lies in one batch. The relaxation to arbitrary solutions within batches only enlarges the search.

The remaining five occupied sources lie among the $m=13-f$ later labels. Split these labels into consecutive halves of sizes $\lfloor m/2\rfloor$ and $\lceil m/2\rceil$. At least three of the five lie in one half. Insert all pairs of distinct labels in a table, probe with all increasing triples from either half, and reject overlaps. At each position use all 32 local words. Per four-set this gives

$$
32^2\sum_{m=5}^{13}\binom{m}{2}=362496
$$

insertions and

$$
32^3\sum_{m=5}^{13}\left(\binom{\lfloor m/2\rfloor}{3}+\binom{\lceil m/2\rceil}{3}\right)=5734400
$$

probes. The small schedule audit checks every placement.

### Exactly five high degrees

[ten_five.cpp](ten_five.cpp) translates the five high sources together. The five remaining sources all have degree three. Each high degree is four or five and at most one is five. In the increasing order of the five translated high labels, try two systems.

- Leave positions 0, 1, 2 unrestricted and use the span of degree-four words at positions 3, 4.
- Leave positions 3, 4 unrestricted and use the span of degree-four words at positions 0, 1, 2.

In one system every position restricted to the span has degree four in the desired support. The restriction uses a basis of the actual degree-four masks, so it cannot omit such a word. For the 13 other labels the same pair and triple rule uses halves of sizes 6 and 7. This gives $32^2\binom{13}{2}=79872$ inserts and $32^3(\binom{6}{3}+\binom{7}{3})=1802240$ probes for each of 5712 systems.

### Affine completion and exactness

Eliminate the local equations on the five distinguished sources, or use the specified subspace in place of a local kernel. Then eliminate their target syndromes using all 216 target bits, carrying physical masks and tags along. Each dependent column yields a kernel generator with a unique new dependent variable. Thus binary elimination gives a basis for the homogeneous solutions. Reducing each exterior word by the fixed pivots gives a linear residual map and associated corrections to the physical masks and tag. In the first search this is done first for four sources, then by adding the fifth to the same echelon system and reducing once more. A completion exists if and only if the pair and triple residuals agree. Their combined correction plus the homogeneous kernel is exactly the set of completions within the chosen linear spaces.

The table indexes residuals by a deterministic 64-bit linear fingerprint. An exact match must have the same fingerprint and must pass the bucket bit filter. All colliding entries are retained. A group with a common corrected tag can be skipped when the probe tag agrees and all homogeneous tags vanish. Mixed groups carry marker 256. The probe instead uses marker 257 when some homogeneous tag is nonzero. Physical tags range from 0 to 255. These skips therefore cannot discard a nontrivial completion. Every surviving candidate is checked against the full residual and tag.

The solver visits affine choices by adding or omitting each remaining null direction. A bit outside their union is fixed. In the first search a subtree is skipped if the 15 exterior bits plus all fixed ones exceed 37, preserving even the weight-37 diagnostic, and up to five directions are traversed in reflected Gray order. In the five-high search a subtree is skipped if any distinguished position already has more than five fixed ones. Both inequalities are necessary for the respective desired support. Every evaluated weight is the exterior cost plus the population counts of five disjoint physical masks.

Per-row fields are sector and orientation, zero-based system index, representative mask, maximum nullity, insertions, probes, matching affine families, count, hits through 36, hits at 37, and best weight capped at 37. In the first search the count sums full affine family cardinalities, including choices removed by the fixed-bit bound. In the five-high search it counts leaves after that bound. Neither is a count of distinct words.

## At least eleven on both sides

[frontier.cpp](frontier.cpp) only needs to exclude connected nontrivial words in this range. Indeed a minimum nontrivial word is connected. Otherwise its components have separate zero syndromes, and some strictly lighter component has nonzero tag. The smaller-side proof and ten-source searches cover minima outside this range.

On either side the maximum degree $D$ obeys $3\le D\le36-3\cdot10=6$. For each $D$ interleave the six vertex orbits of each side by residue modulo six, left first at each residue. Move a vertex of degree $D$ from the earliest such orbit to the representative with index in $0,\ldots,5$. Every earlier orbit must have degree strictly less than $D$. Enumerate every local degree-$D$ mask at the seed.

Local zero masks of degrees 3, 4, 5 and 6 number 32, 108, 672 and 3808. To construct them, the program obtains local syndrome costs by relaxing all possible one-label transitions from cost zero at the zero syndrome. After seven sweeps any path of length at most seven has been accounted for. Costs capped at eight thus suffice for all tests through degree six. The local recursion enumerates increasing subsets, cutting only when current size plus the minimum extra cost exceeds six. It indexes masks by up to three prescribed labels.

At a touched but incomplete vertex with $k$ required edges and current syndrome $a$, the eventual degree is at least $\max(3,k+\mathrm{cost}(a))$. Allowing the same labels again in the cost calculation is a relaxation. Use the actual degree at completed vertices. If $n$ vertices are touched on a side and $E$ is the sum of these lower bounds minus three per touched vertex, every desired extension has weight at least $3\max(n,11)+E$. This gives both a pruning condition and the degree budget of each open vertex. The rule is applied independently on both sides.

Choose an open vertex using a list-size score. Its final mask must contain the prescribed edges and avoid all edges rejected by completed neighbors. The indexed list includes every such mask through its affordable degree. Completing the vertex adds all newly selected edges to the opposite requirements and excludes its other incident edges. Labels from different completed neighbors at any given vertex are disjoint because each label gives a bijection. Undoing a neighbor's exclusions is therefore exact. Each new edge contributes its tag just once. When no touched vertex remains open, connectedness forbids further edges. The program reports the number of completed qualifying candidates and rejects a nonzero tag.

## Replay

Run `python3 -IS replay.py` in this directory after generating `../dat` from the case 7 construction. Use `--dat path` for another location, `--stage frontier`, `--stage ten` or `--stage five` for individual stages, and `--audit` to check recorded totals without running the C++ searches. A complete replay rebuilds all programs with GCC C++20 and OpenMP, compares all deterministic records and uses two threads by default. The audit alone cannot establish the lower bound.

The archive [audit.txt](audit.txt) records the totals from the data audit. As a separate positive test, run `python3 -B controls.py` in this directory. The script constructs a weight-34 stabilizer by adding three weight-12 stabilizers. Two intersect on one edge and the third is disjoint. It independently checks both syndromes and the original tag, then toggles exactly one edge tag in a temporary input. The resulting test word has source degrees 5, 4, 4 and seven 3s. It fits the first solver, and also the relaxation in mode zero of the second solver, with two degree-four words in the restricted positions. The script checks the returned support from each binary directly on the modified graph. In all eight tests the search returns an even lighter weight-24 stabilizer with the modified tag, as recorded in [controls.txt](controls.txt). The controls test hit detection and reconstruction, independent of the lower-bound runs on the original input.
