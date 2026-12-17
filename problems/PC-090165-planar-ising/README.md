# PC-90165 · A degree-nine periodic Ising network

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

The [submitted network](submission/network.json) has 62 vertex orbits, 186 bond orbits and 124 triangular face orbits. The maximum degree is 9. The [frozen evaluator](https://github.com/yuema137/physics-commons-tasks/tree/357aee4a95de788ccf428348bf356bb1ecb67cba/tasks/ising-network-construction) for [Yue Ma's problem #901](https://github.com/OpenRSI-Foundation/physics-commons/issues/901) gives

$$
4.48975999123706755253\le k_B T_c/J\le 4.48975999123706755254 .
$$

The [full check](check_output.txt) returns target_met, valid true and exit code 0. Both reference comparisons are strictly above. The required margin over the stronger reference is 1/50, and the evaluator's exact required lower bound is less than 4.484963991812. This meets the single-budget construction goal. Global optimality is open.

## Construction

Use the triangular lattice with periods (1,1) and (-1,2) in lattice coordinates. Its three vertex classes have colors i+2j modulo 3. Take upward triangles with vertices (i,j), (i+1,j), (i,j+1). Leave color 2 origins unchanged, insert one central vertex joined to all corners at color 1, and use the following 58-vertex patch at color 0.

A ring inserts one point per side with barycentric weights (4,4,1)/9, the lighter weight opposite that side. Join it to both side endpoints and join the three new points cyclically. A star inserts the centroid joined to the three corners. All insertions are within triangular faces. In particular the six annular triangles of a ring have disjoint interiors, as is seen in the equilateral realization.

Insert a ring and a star inside its central triangle. Fill each of the three triangles made by this star with an 18-point patch. To make that patch insert two nested rings. In each of the three triangles consisting of an edge (a,b) of the first ring and its adjacent second-ring point w, insert a star p, then a star r in (w,a,p), then a star in (p,w,r). Finally insert a third ring inside the second. The cyclic orientation and exact coordinates are fixed by [build.py](build.py).

Each original vertex is in one upward face of each color, hence its degree is 6+2+1=9. In the large patch, outer ring points have degree 4+1+2+2=9 and the central star has degree 3+3·2=9. In each 18-point patch the first ring gets 4+2+2+1=9, the second gets 4+3+2=9 and the third has degree 4. Inserted star vertices in the side triangles have degree at most five. The original connected lattice remains present.

## Reproduction

From this directory, set TASK to the ising-network-construction task directory under tasks in the [pinned checkout](https://github.com/yuema137/physics-commons-tasks/tree/357aee4a95de788ccf428348bf356bb1ecb67cba/tasks/ising-network-construction). Use Python 3.12 with the standard library.

~~~sh
python3 -IS build.py
python3 "$TASK/verifier/check.py" submission > replay.txt
diff -u check_output.txt replay.txt
~~~

The checker derives the signed even-subgraph polynomial from the actual bonds, verifies the periodic embedding, and compares the critical root with both frozen references including the margin. Neither the search approximations nor a fitted critical temperature are inputs.

[Work log](log.md) · [Selected execution records](trace/README.md). OpenAI GPT-6 (Codex) assisted with search, construction, tests and writing. Original text and data under CC BY 4.0, original code under Apache-2.0.
