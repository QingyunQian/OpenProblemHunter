# Verification notes

## Frame endpoints

For $K=1$ the certificate is binary entropy plus the unlisted mass times $\log_2(d-1)$. For $K=d$ there is no omitted mass and diagonalization realizes the exact entropy. A uniform spectrum makes any orthonormal frame attain its true entropy. A rank-one spectrum has a frame making $U=0$, whereas a badly chosen frame can only increase the answer.

## Completeness and spoofing

For a top frame every unlisted probability is at most $2^{-L}$. Aggregation lowers Shannon entropy by the tail mass times its conditional entropy. Replacing that conditional entropy by $\log_2(d-K)$ costs at most the amount in the theorem. Conversely, no independently selected frame can lower the entropy of the original density by measuring it. The unequal success ceilings in the three branches are essential. The parity branch has maximum one half even for honest orthogonal vectors, preventing any dishonest strategy from offsetting the loss in another branch.

## Scale of the hardness example

At $L=1$ and $\ell\le T$, the sufficient threshold is at most $T^{-3}(1+T)$. The proposed NO threshold is constant. A solution with low expected energy and low marginal entropy can be taken pure because rank two already admits signed perturbations preserving both energy and trace.
