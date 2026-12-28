# Allowing repeat visits in the seam argument

This strengthens [the chain bound](seams.md) by replacing assumption 2 with the two conditions below.

* At a $(2,2,0)$ site all rows from any one seam component use the same axis if present.
* At a $(3,2,0)$ site the three majority rows are outside the component of its two minority rows.

In particular both of these conditions, and the absence of three-label occurrences, are automatic for a pure CSS list. Thus for pure CSS with the allowed types and $(3,2,0)$, the only additional restriction is that each row is in the minority at most twice on these extra sites.

Use the preparation and path reduction from seams.md up to the classification of transitions, inclusive. Use an arbitrarily large cutoff $M$ for the trial path, with $K=200M$. We show paths of these lengths cannot exist for unbounded $M$, so a fixed absolute cutoff suffices. Every supplying site still has a fixed orientation relative to this path. Namely, all path vertices on it use the same label, and the opposite label is used by the two tokens it joins. For a supplying site originally of type $(3,2,0)$ this follows because an interior vertex already has both of its minority slots on the path. Its occurrence as a supplier must be in the majority, which belongs to a different component from the minority endpoints. This covers a site degraded to $(2,2,0)$ as well. The supplying site cannot be one of the path sites.

## The graph of each track

Use the three track words from seams.md, **without trimming**. Intermediate tokens again have length zero. Each step uses a supplying site, and any one physical site is used between the same two labels every time it is selected. Distinct tracks have disjoint labels by the short-pair test. A step site can now serve one, two or three times, always at different path vertices. In particular, both steps of an intermediate token use different sites. No two consecutive tokens are identical.

For each track form the connected multigraph of its token rows, with one edge for each **distinct** physical step site. The word is a walk using each edge with multiplicity one, two or three. For a vertex $x$ let $t$ be the number of token appearances, $f$ their total length, and $d$ the number of incident edges counted without the traversal multiplicities. Then $d+f\le4$. Call the first and last vertices of each walk exceptional, at most six vertices in total. At other vertices, let $s,b,c$ count the incident edges traversed once, twice and three times. Then
$$
 d=s+b+c,\qquad 2t=s+2b+3c.
$$

Assign each vertex the score $2f-3t$. If the path has $M$ edges, the three tracks have combined length $3M$ and at most $2(M-1)+3$ tokens. Thus their combined score is at least $-3$.

Call a nonexceptional vertex simple if $t=1,d=2$ and its length is one or two. Its incident edges are traversed once. All other vertices will be called junctions until the simplifications below. A nonexceptional vertex with $t=1,d=1$ is a leaf on an edge traversed twice, and has score at most three. A token of length zero cannot be such a leaf since it would use the same site twice at one path vertex.

Remove each hanging chain consisting of a nonexceptional leaf and all successive nonexceptional vertices of type $(s,b,c)=(0,2,0)$ leading back towards the rest of the graph. Such chains are disjoint because the connected graph contains an exceptional vertex, where the removal stops at latest. Their scores are charged to the remaining vertex at which they attach. A chain with $j$ internal vertices contributes at most $3-2j$, since each internal vertex has $t=2,d=2$ and $f\le2$. The attaching vertex is never simple. In the word, a hanging chain is a single excursion from that attaching vertex and back.

There is one further simplification. Suppose a nonexceptional junction of type $(2,1,0)$ has $f=1$ and its double edge leads directly to a leaf of length three. The walk locally has the form $x,u,x$ with $u$ this leaf. Replace those three tokens by one auxiliary token of length two, retaining the label $x$. It will be treated as simple. Its score before replacement including the leaf was $-4+3=-1$, whereas a simple token of length two would score $+1$. Save the difference of two as a deficit.

The two remaining simple-step edges at such an auxiliary token have identical auxiliary sets $H$. Indeed the twice-used site on $x,u$ has exactly the two path vertices that used it on the other axis. At $u$ the three path sites leave only this one slot, which must cancel exactly the two flanking path vertices. In the equation of $x$ the twice-used site thus contributes precisely the sum of its two focal vertices. At a length-zero appearance of $x$ the focal vertices of the two bounding steps coincide, and at its length-one appearance they are exactly the two endpoints of its path site. Canceling these terms proves the claim. The row $x$ has no unused site since its path site, the leaf site and the two single-use sites account for all four.

## Simple strings

Break the resulting words at the remaining junctions, keeping maximal nonempty strings of simple tokens. A string has a junction token at either end just outside it. All steps in or bounding the string are traversed once. Under the [surplus convention](seams.md), each 2 contributes one and each 1 contributes minus one. Auxiliary tokens are treated as 2, with the saved deficits counted separately. The properties needed in the real-block arguments of seams.md are as follows.

* All labels inside a string occur just once in the simplified words. The two step sets $H$ coincide at a 2. At a 1 with unequal sets there is one further site carrying their symmetric difference as the partner set. This follows as before, since a 1 is always an unchanged simple vertex.
* An element of a common $H$ on at least two steps cannot be any simple token. A simple token already occupies a path site and two distinct step sites as a token endpoint. In particular it cannot have two more incidences as an auxiliary row. The step sites in each string are all distinct.
* A flanking junction label occupies at least two sites. It has a bounding edge traversed once and must either have another incident site or be a walk endpoint with a positive length. The latter always has a path site.
* The fourth site required by a length-one token with differing adjacent groups on runs of 2 symbols is distinct from every step **of this string, including its bounding steps**. The token cannot be an endpoint on another step, and if acting as an auxiliary it would see a simple label, whereas its partners lie in groups containing no simple labels. It cannot be a path site since it has only its one path occurrence and no role as a seam vertex. Such fourth sites for different ones are distinct whenever the corresponding unions of neighboring groups differ, since the ones cannot be opposite partners at one another's fourth sites. Only local distinctness within a string is necessary.

Consequently the spacing rules and alternating obstruction from seams.md apply. For clarity, the two fourth sites used in spacing rule 2 are off all steps of the string. For an interior run 22 both flanking labels are real simple ones. An auxiliary member of its three steps has one remaining site seeing those two nonconsecutive flanking labels, which cannot be a step of the string. This site also cannot be a path site. An auxiliary row in the minority there sees three partners, and a majority row sees the two path vertices instead of the two simple labels. Their own fourth sites are forced to be that site. This also proves the same equality of the exterior step groups as before. Equal outer flanks in the special cases of the spacing rules can only be equal junction labels at the two ends of the entire string. Thus the interior surplus bound $3-k$ after trimming three tokens at each end, and the impossibility of an interior alternating string of length 17, hold without change.

A string between **different** junction labels has surplus at most two. For the only extra detail in transferring the complete-block proof, consider its last pattern $z,22,a_0,2,\ldots,a_s,22,z'$. As before the first fourth site $r_0$ must give the members of $H_0$ precisely the partners $z,a_0$. We need that $z$ cannot also be a member of one of the successive auxiliary groups. If it were, the two associated step sites, the first bounding step and $r_0$ would exhaust its weight. Yet it has at least one site other than the first bounding step where it is a token endpoint or acts on a path site. In fact it is either an exceptional endpoint with a real path occurrence or has another graph edge. This additional site cannot be either of the two auxiliary steps, and cannot be $r_0$ because if $r_0$ is an actual step site anywhere with $z$ as a token endpoint then $a_0$ must be the other endpoint since the auxiliary member sees $z,a_0$. But the simple token $a_0$ has no such other step. Thus propagation again forces $z=z'$, contrary to the distinct ends assumption. For a string between equal junction labels we allow surplus three, covering 222 and that last pattern without requiring any further exclusion.

## Accounting at the junctions

Charge one unit of the ordinary upper bound of two per string to each of its ends, plus one extra unit to a junction for a string returning to that same junction. Let $l$ count such returns at a given junction. The amount charged is at most $s+l$ with $l\le\lfloor s/2\rfloor$. For a nonexceptional junction with only single-use edges and hanging chains, equality $2l=s$ is impossible if $s>0$ since the whole connected graph would consist of that vertex, the returning strings and the hanging chains, with no exceptional vertex. In particular this also handles any nonexceptional vertex with one length-zero appearance and $s=2$.

Here are complete bounds for the score of a remaining nonexceptional junction, including its chains and the string charges. Let $a\le b$ be its number of attached chains. For $t\ge2$ the upper bound is
$$
 8-2(s+b+c)-3t+3a+s+l.
$$
If $a=d$ the vertex and its chains constitute the whole graph, impossible. For a vertex with $(s,b,c)=(0,2,0)$ we have $a=0$, since otherwise the vertex was removed as part of a chain. For $(2,1,0)$ with $a=1$, $l=0$ and the displayed bound is one. Unless the simplification already applied, subtract at least two since either $f<1$, the chain has an internal vertex, or the leaf has length below three.

All other cases give at most minus one. For a direct enumeration, the possible triples for $t\ge2$ with $s+b+c\le4$ having even $s+2b+3c$ and $s>0$ are
$$
 (1,0,1),(1,1,1),(1,2,1),(1,0,3),
 (2,1,0),(2,2,0),(2,0,2),(3,0,1),(4,0,0).
$$
For $s=0$ use $t=b+3c/2$ with $c$ even. If $c=0$ take $a\le b-1$ and the special chain rule at $b=2$. If $c\ge2$ take $a\le b$. The remaining $t=1$ case is a single length-zero token with $s=2,b=c=0$, score minus three and charge at most two.

Finally the at most six exceptional vertices contribute a bounded amount (each has $f\le4$ and at most four chains and four single-use edges). Hence the combined lower bound of minus three implies boundedly many junctions, boundedly many saved deficits, and bounded total difference between string surpluses and their allocated upper bounds. The chain lengths are bounded as well, since every internal chain vertex saves another two compared to the crude bound of three for its chain. More explicitly one may first bound the number of junctions, then use $3-2j$ at every chain to bound the sum of internal lengths. There are now boundedly many strings and each has surplus bounded below. The interior surplus bound and the alternating obstruction imply a bounded length for each, exactly as in seams.md. Since token rows each cover at most four path sites, the original path length is bounded, a contradiction.

The component argument in seams.md proves the claimed extension.
