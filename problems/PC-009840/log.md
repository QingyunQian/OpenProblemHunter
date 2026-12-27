# Work log for PC-9840

I separated coherent record access from the number of gate blocks involved. I checked the oracle polynomial at reciprocal table sizes and used an interval derivative bound to avoid a dependence on the list length. I handled the reply maximum separately, before compression in one argument and by a uniform polynomial approximation in the other.

* For a monomial on two distinct indices the tied-address weight is $1/R$ and the distinct-address weight is $1-1/R$. Thus the value at zero uses independently drawn entries, even when their record values can themselves coincide.
* On $[0,1/L]$ the rescaling factor in Markov's inequality is $2L$. The nearest mesh point is at distance at most $1/L^2$, which closes the supremum bound without assuming boundedness off the mesh.
* The signed single-slot gap averages to the two endpoint scores divided by $R$. Using all no fillers on both sides would only detect the first hybrid.
* An untouched Haar layer erases even the incoming entanglement by the replacement formula. If the output is generated before classical rounding of gate descriptions, integrating the missing gates still gives an exact equality.
* Taking a maximum separately over all lists before sampling a challenge gives the wrong game. Both constructions keep the maximum inside the public-coin expectation.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
