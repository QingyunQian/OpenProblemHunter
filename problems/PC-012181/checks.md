# Independent checks and limitations

## Finite regression

Run `python3 small_plane.py` in this directory with the Python standard library. Two separate CPU hosts gave the same output.

```text
q=4 boundary model OK: 64 roots, 1280 rooted planes, 1920 root/fiber/axis tests
No search at q=72.
```

The regression uses the four evaluations $a+bt+ct^2$ for the four elements $t$ of the field of order four together with the two extra coordinates $b,c$ (six coordinates in total). It checks every three-column projection, every complementary pair of shell maps, incidence in every rooted plane, and transport of cyclic permutations from every axis of each rooted shortening. The last check tests the actual permutation on all 16 points. The example has $k=3$ and satisfies the power-of-two conclusion. It is outside the nonexistence argument. The graph-size estimates, the known divisibility input and the argument for large orders are proved on paper, not inferred from this case.

## Proof audit

* The colored blocks have size $p-1$, not $p$. Their ground set omits both label positions. Fixing a color and a $(p-2)$-set gives one block, whereas all colors together give $p$ blocks.
* The radial bijection on the line with direction $j$ uses the shell omitting $j$. In a plane on $Y\setminus\{j,l\}$ this shell has class index $l$, the other omitted label. Reversing the two maps only inverts the generator.
* The graph bound tolerates $v-4$ absent edges. On deleting two vertices the least number of deleted edges needed to disconnect is $v-3$. Thus agreement on one shared vertex determines the two transports on the whole overlap.
* A center permutation fixes each line through its center as a set. It need not fix the line pointwise. Its action on the punctured line is regular of order $q-1$, so two centers really do give a transitive action on their joining line.
* The number of order-$p$ planes referred to at a point is the number of direction pairs $\binom{q+1}2$. There is no claim of distinct isomorphism classes. For $q=72$, $p=71$, the coloring partitions the 70-subsets of 140 points into 71 Steiner systems.

The prime-order plane conjecture is not assumed as a theorem. No unconditional exclusion at q = 72 or construction is claimed. The numerical count is of indexed planes, which could be isomorphic.
