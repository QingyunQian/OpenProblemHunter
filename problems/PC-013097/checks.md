# Verification notes

## Tetrahedral normalization

For distinct vertices $r_i\cdot r_j=-1/3$ and for equal vertices the dot product is one. This gives $\operatorname{tr}(F_iD_j)=(1+3r_i\cdot r_j)/4$ and fixes the factor three in the classical $Z$ variable. A zero probability conditioning event can be discarded before reconstructing a remote pair.

## First obstructed case

At $k=3$ a single occupation gives mean $1/3$ and pair moment $-1/3$. For a segment of eight sites in the aligned axes the hypothetical centered second moment at zero error is $24-56/3-64/9=-16/9$. This is impossible. The error bound is stable because each swap uses a positive three-site state, even when the spectator site is far away. At $k=2$ this proof would demand a three-site density outside the promise.

## What the crossing argument needs

Both sides of the optimum comparison follow from restriction and extension by tensor product. Bounding discarded terms requires positivity on their supports, which is available even when they straddle a cut. For a decision gap of order $1/\log n$ one sets the additive tolerance below half that gap and uses logarithmic block length.
