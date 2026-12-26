# Verification notes

1. For one pair the no-jump diagonal weights are $1-z$ and $z(1-g)$, equal at the chosen $z$. The off-diagonal is their geometric mean times $t$. A jump creates exactly one unit of count difference, so cancellations between multiple losses are impossible.
2. For a two-leaf tree the rate is $h^2 F_2$ since $F_1=0$. For four leaves it is $h^4 F_4+(h^2-h^4)F_2$. This independently checks that leaf multiplicity has been included per use.
3. If $t=0$ all pinched states are already diagonal and both rates vanish. For $g=0$ one must retain the root and then send its size to infinity. The infinite series is stated only for positive damping.
4. At $m=2,k=1$ the fixed-weight eigenvalues are $(1\pm t^2)/2$, giving $(1-g)[1-h_2((1-t^2)/2)]/2$. Its leading coefficient is $(1-g)/(4\ln2)$. For $k=1$ and arbitrary $m$ the unnormalized eigenvalues are $1+(m-1)x$ and $1-x$ repeated $m-1$ times, confirming the expansion and the importance of the order of limits.
