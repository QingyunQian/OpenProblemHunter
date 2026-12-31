"""Record the obstruction for the entire equal-weight interval."""
print("Reference can be any unit vector flat on the two crossing cuts and singletons.")
print("For a term with middle AB, a,d are local support ranks of the leaves. On the other cut S<=r_A*r_D.")
print("Put w=(teleport cost/reference)^(1/(1+alpha)). Kill a term if one leaf uses less than w of the reference singleton rank.")
print("All discarded terms together lose <= sum w against the reference. The single-party orthogonal projections are simultaneous and preserve both flattening operator bounds.")
print("For the others, Holder gives w^((1+alpha)/(2alpha))*(S/ad)^((1-alpha)/(4alpha)) <= w.")
print("Refine via Frobenius interpolation, exponent 2(1-alpha). Include every tree by choosing nonadjacent leaves on a crossing cut.")
print("Possible extension to coherent LOCC branches: weight by norms of individual summands after product Kraus operation, then apply Minkowski.")
