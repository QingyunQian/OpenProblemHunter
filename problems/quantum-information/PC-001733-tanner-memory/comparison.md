# Two memory circuits at the same logical width and storage time

We compare the first allowed parameters of two specified families under
the [fixed protocol](benchmark.md). Each side stores 32 unknown logical
signs of the same basis, either X or Z. The failure event is at least one
wrong sign or a declared failure, over the whole register. The target is
$10^{-3}$ in **each** basis. The analysis includes noisy destructive readout.

## Which implementations are compared?

The [Tanner construction](tanner.md) gives a connected $[[128,32,4]]$
code at the first nontrivial quotient. That note proves asymptotic
goodness of its generating rule using a group expansion argument and
[Zhu et al., Lemma 3.3 and Proposition 3.4](https://arxiv.org/pdf/2612.26879v1#page=10).
It records the exploratory choices, the matrices, exact distance and
disjoint layers. The finite search for later parameters can be expensive.
No efficiency guarantee for constructing those levels is used.

The baseline is the hypergraph product of a length-$d$ cycle parity
check with itself, $d=3,5,\ldots$. Both factors retain the redundant
cyclic check. Index the two types of data edges by
$h(x,y)=dx+y$, $v(x,y)=d^2+h(x,y)$ with coordinates reduced modulo $d$.
The four simultaneous CNOT layers for each sector take one column
at a time in the following lists, one check for each vertex or face.

|Check|1|2|3|4|
|---|---|---|---|---|
|X star|$h(x,y)$|$v(x,y)$|$h(x-1,y)$|$v(x,y-1)$|
|Z face|$h(x,y)$|$v(x+1,y)$|$h(x,y+1)$|$v(x,y)$|

This is the square toric code. On the connected primal and dual graphs
the incidence ranks are $d^2-1$, hence $k=2$. The normalizer quotient
is the cycle space modulo face boundaries on each torus. A nontrivial
cycle winds in at least one coordinate, so needs at least $d$ edges,
and a straight row attains $d$. Thus distance is sublinear in $2d^2$.
At $d=3$ the verifier also tests both distances by enumeration. The two
tested blocks differ in size and dimension, so there is no shared block.

|Quantity|Tanner|Toric|
|---|---:|---:|
|Certified $(n,k,d_X,d_Z)$|128, 32, 4, 4|18, 2, 3, 3|
|Max check weight, combined data degree|12, 12|4, 4|
|Ancillas per block, reused between sectors|48|9|
|Copies|1|16|
|Physical qubits held|176|432|
|CNOT layers per sector|12|4|
|Ticks per complete X then Z extraction|28|12|
|Full periods in 84 ticks|3|7|
|One additional data readout tick|1|1|
|Total qubit-ticks|14,960|36,720|
|Locations per independent block|12,800|1,782|

All data and ancilla wires are charged for the full 85 ticks. A CNOT
occupies two wires but is one noise location. Unused ancillas in the
final readout tick are already discarded, so their state cannot affect
the record. They are included in space. There is unrestricted pair
connectivity, one tick per gate, preparation or measurement, and no
routing cost. All usable idle wires also have a location per idle tick.
Classical processing is offline and ideal. Physical faults occur
independently with the same probability $p$ per location. Preparations
and measurements flip their intended basis bit. An idle or CNOT fault
is uniform over the three or fifteen nonidentity Paulis after the ideal
operation. Initial encoded states are ideal. No perfect final syndrome
extraction is added.

## Decoder and counting

For Z readout track X components and the changes between consecutive Z
check records, beginning at zero and ending with the Z syndrome of the
measured data. This terminal value incorporates any readout flips. Track
the net terminal bit error modulo the X row space. Two errors of equal
detector record have the same terminal syndrome, so their difference is
in the Z kernel. They give identical logical signs exactly when this
difference is an X stabilizer. The dual statements hold for X readout.
This test is independent of the unknown initial logical signs. It
defines two separate memory experiments.

CNOT propagation, readout, differencing and reduction modulo a binary
row space are linear in the Pauli labels. The signature of several
faults is therefore the XOR of their individual signatures. A signature
stores both the observed changes and the terminal class. Only the
changes are visible to the decoder. Each location has fifteen equiprobable
conditional atoms. Repeat each one-qubit Pauli five times and repeat a
deterministic bit flip fifteen times. The two-qubit case has one atom
per nonidentity Pauli.

For the primary decoder make a table of individual fault effects by
observed changes, including the empty record. Both circuits have a
unique terminal class for each table key, and every nonempty key is
supported in at most two consecutive frames. Split a record into its
maximal runs of consecutive nonzero frames, retaining their time indices.
Apply the table separately to each run, failing on any unknown run.
XOR the corrections and read the logical signs. This corrects all
single faults. Applying a correction to a complete record in the table
agrees with the run rule since such a record has at most one run.

For $M$ locations let $B$ be the number of failing two-location atom
pairs. Accumulate multiplicities for individual signatures. Products
of multiplicities give the weight for unequal pairs. Equal signatures
cancel. Remove terms from the same location. Equivalently, such terms
can be ignored when counting failures, because their products have
an individual-fault or empty signature at that location. With
$P_{\ge3}=\Pr[\mathrm{Bin}(M,p)\ge3]$, the block error obeys
$$
 b=\frac{B}{225}p^2(1-p)^{M-2}\ \le\ P_{\rm block}\ \le\ b+P_{\ge3}.
$$
For $c$ copies apply the increasing function $x\mapsto1-(1-x)^c$
to both endpoints. Integer arithmetic rounds block probabilities out
to 18 decimals and displayed register probabilities out to 12.

[memory.py](memory.py) obtains single faults by backwards linear response.
[forward.py](forward.py) expands all fifteen trials per location in
parallel binary lanes, propagates both Pauli components forwards and
uses a different quotient reduction and run decoder. Their exact bad
pair counts coincide.

|Block and readout|Primary $B$|Follow-up $B$|
|---|---:|---:|
|Tanner Z|6,001,881,984|50,405,920|
|Tanner X|6,133,675,868|56,344,556|
|Toric Z|65,719,179|2,718,558|
|Toric X|65,946,789|2,759,598|

## Follow-up after observing the primary comparison

Most failures counted by the primary rule were unknown records. The
second decoder keeps every exact single-fault entry. For each other
whole record attainable with two faults, choose a terminal class with
maximum two-fault atom count. Break ties by the least binary representative
after the backwards quotient reduction. Reject any unlisted whole
record. This is a separate comparison on the same workload, chosen after
the first one. It is optimal to second order among whole-record tables
correcting all individual faults. Indeed, for each unpinned record its
total count less its largest class count is the smallest possible failure
mass. Ties do not affect that count. For pinned records the single-fault
rule must prevail. No statement of optimality at nonzero $p$ is needed.

[pairs.py](pairs.py) computes this quantity by grouping complete
signatures. Its forward option recomputes it by sorting independently
propagated pairs by record and terminal class. The new Tanner tables
require 1,780,284 extra keys for Z readout and 1,779,528 for X. Toric
requires 71,289 per basis, reusable across copies. These classical costs
are relevant even though the specified metric counts quantum space and
time only.

### Deterministic lower bound from triple faults

For the follow-up decoder a record not in the whole table is rejected.
The full table contains only zero, individual detector strings, and
XORs of two individual strings. Let $T$ be any binary linear map of
detector strings into 24 bits. Mark zero, all projected individual
strings, and every pairwise XOR of those projections in a bitmap.
Membership is only a necessary condition. If the projection of a triple
is unmarked, its observed record is definitely absent from the full
table. Collisions can only reduce the certified count.

Let $w_i$ be the atom multiplicity of the distinct nonzero individual
record $s_i$. Sum $w_iw_jw_k$ over $i<j<k$ with unmarked projected XOR.
No same-location terms are counted, since at one location the product of
two options is another available option or identity. Equal strings or a
zero string would also reduce to an already marked record. Consequently
the sum $A$ is a lower bound on the number of rejected triples of atoms
at distinct locations. For the Tanner block the stronger lower bound is
$$
 b+\frac{A}{15^3}p^3(1-p)^{M-3}.
$$
Its two terms refer to disjoint events. The bitmap has $2^{24}$ entries.
[triples.py](triples.py) supplies two fixed choices of linear map to
[misses.cc](misses.cc). Each result holds by itself. The sum is below
$200000^3$ and the native accumulator is 64-bit. No distributional
assumption about these maps or confidence level enters the bound. In Z
readout the first map alone certifies $A=276758575411341$. At 30 parts
per million the resulting failure probability is at least 0.001645538428.

## What the bounds imply

For each implementation the table gives outward bounds on the larger
of the X and Z failure probabilities, in units of $10^{-3}$. Thus the
target in this table is **1**. Bounds are rounded further out here.
The complete basis-by-basis data are in [memory.txt](memory.txt),
[pairs.txt](pairs.txt) and [triples.txt](triples.txt). The follow-up
Tanner column uses only the first Z projection for the improved lower
endpoint, together with the two-fault bounds.

|$p$ in ppm|Primary Tanner|Primary toric|Follow-up Tanner|Follow-up toric|
|---:|---:|---:|---:|---:|
|1|0.0269–0.0273|0.00468–0.00470|0.000247–0.000594|0.000195–0.000211|
|3|0.236–0.246|0.0419–0.0424|0.00216–0.0114|0.00175–0.00217|
|10|2.39–2.72|0.460–0.476|0.0918–0.340|0.0192–0.0342|
|30|16.7–23.9|3.99–4.39|1.64–7.25|0.167–0.559|
|100|75.8–215|38.5–51.2|23.4–139|1.64–14.8|

Whenever both pass, Tanner costs 14,960 versus 36,720 qubit-ticks.
In particular at 10 ppm the follow-up decoder permits the smaller
Tanner implementation to meet the target, although its error probability
is provably higher. The primary decoder misses the same target there.
At 30 ppm only the follow-up toric implementation passes. At 100 ppm
none pass. These are pointwise statements on the specified grid.

This establishes a finite-size spacetime saving for one matched memory
task with those two implementations. It does not address a universal
gate set, repeated online recovery, arbitrary-basis quantum outputs,
local routing, initialization, or optimal performance of an entire
family. In particular the baseline is the first odd square toric code,
with its redundant checks included. Other choices of geometry, block,
basis of checks, decoder or workload may change the comparison.
