## Research record

Bao, Cheng, Hernández-Cuenca and Su give the inequality and six-qubit violations. The coarse-graining question is raised in arXiv:2312.04074. The survey of extreme rays at K = 6 in arXiv:2412.15364 reports no violation. The additional point here is the simultaneous certificate of fine-scale subadditivity extremality, stabilizer realization and coarse-scale violation. I found no previous Commons submission for this problem.

No minimality of K = 9 is claimed. This is an exact finite certificate. The search heuristic is unnecessary for verification. The example concerns the hypergraph inequality, without making an Ingleton violation claim.

The [activity file](trace/activity.jsonl) records selected work on this question, including the manuscript and the results of the checks. GPT-6 in Codex assisted in the research, writing and testing.

## Search record

I first sampled binary graph states and tested all six-way groupings for small sizes. A violation need not be extreme. The first six-vertex seed in the search had a violation of one bit but an eight-dimensional nullspace. A direct nine-qubit sample reached two dimensions for the kernel, still insufficient. The search therefore retained violating groupings and modified the fine state. A new graph vertex in a block can be attached by controlled-Z operations within it. A Bell pair may also be added across blocks when its coefficient in the inequality is zero. Mixing locally within blocks then changes the finer entropy vector without changing the grouped violation. This is a search heuristic. Extremality and violation were checked on the final graph independently.

From the search directory the ten-vertex candidate can be recovered using a C++17 compiler and the included integer seed. The last argument permits both types of enlargement. The search uses a modular nullity filter and stops at the first hit.

~~~
g++ -O3 -std=c++17 lift.cpp -o lift
./lift 10 5000 100 0
~~~

The output in replay.txt uses zero-based masks. The row order for the relabeling is 4,5,7,6,8,2,3,1,0,9 in the old labels. Local complementations reduced the edge count, after which both tests were rebuilt **on the reported graph itself**. There is no dependency on the search code for checking the witness. The checker compares all cut ranks with a separate enumeration of stabilizer supports, then reduces tight rows modulo three. The minor program independently generates cut images and evaluates the selected determinant by rational arithmetic.
