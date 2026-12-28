# Two-active-sheet strain test for LiFeAs with all other pairing channels decoupled

If the interblock pairing terms vanish, the first two rows of the gap system close and give exactly the displayed two-variable equations. Otherwise the hidden-band anomalous amplitude enters those rows as an extra endpoint-dependent source even at fixed coupling. An incipient band moving into the cutoff can then supply the missing change while the observed densities remain flat. No exclusion for multiband LiFeAs follows.

Use the [reported endpoint gaps](https://arxiv.org/abs/2111.03786), in meV, $(x,y)=(2.9,5.8)$ and $(X,Y)=(3.7,7.0)$ for the outer and inner sheets. The dimensionless diagnostic is the **decline** in $r=y/x$ from 2 to $R=Y/X=70/37$. No strain derivative can be inferred by treating the gaps themselves as a strain gauge.

## Fixed-matrix test

Take the real two-sheet weak-coupling equation $\Delta=V\,\mathrm{diag}(K_1,K_2)\Delta$, absorbing a fixed relative sign into the off-diagonal element of the symmetric pairing potential. Keep the DOS in $K$, not in $V$. Write $k_i$ for the initial and $l_i$ for the final pair susceptibilities, evaluated with the observed gaps. Then a single symmetric matrix producing both vectors exists iff
$$
 c=\frac{l_1-k_1}{R-r}=\frac{l_2-k_2}{1/R-1/r},\qquad
 A=\begin{pmatrix}k_1-cr & c\\ c & k_2-c/r\end{pmatrix}
 \quad\text{is invertible}.
$$
Here the equality and invertibility are both required. Proof: a singular $V$ could only produce parallel outputs. Apply $A=V^{-1}$ to both nonparallel vectors, divide each row by its own gap, and subtract. Conversely $V=A^{-1}$ then solves both. The leading positive channel requires $V_{12}>0$ in this sign convention for genuine coupling. Indeed the symmetrized kernel with positive off-diagonal has its positive eigenvector on the larger eigenvalue. Rank-one separable pairing with fixed form factor cannot work.

In particular $(l_1-k_1)+rR(l_2-k_2)=0$. Both weighted pairing integrals cannot decrease. In a positive-definite attractive model $c<0$ so the **outer** integral must rise. An interband-dominated potential with negative determinant instead needs an increase on the inner sheet. Omitting the latter case would give an unjustified exclusion. A measured mismatch of the equality even supplies a lower bound on changes of inverse interaction. Let $a=(1,r)^t,b=(1,R)^t$. By symmetry,
$$
 |l_1-k_1+rR(l_2-k_2)|=|a^t(A_{\rm final}-A_{\rm initial})b|
 \le\|a\|\|b\|\|\Delta A\|.
$$

## How shallow must a band be?

At zero temperature with a flat hole DOS $N_i$, fixed cutoff $W$ and band maximum $h>0$ above the chemical potential, use
$$
 K_i(d,h)=N_i[\mathrm{asinh}(W/d)+\mathrm{asinh}(\min(W,h)/d)]/2 .
$$
For an increase upon $d\to D>d$, the final clipped edge must exceed
$$
 D\sinh[\mathrm{asinh}(\min(W,h)/d)+\mathrm{asinh}(W/d)-\mathrm{asinh}(W/D)].
$$
For example at $W=20$ an outer edge initially at 10 requires over 16.35. One at 15 would need over 24.42, impossible within this cutoff. Within this closed two-sheet system, if both sheets are deep, mere rigid translations fail for either determinant sign.

## Two constructive checks

Use the same illustrative cutoff and $N_1=1$. [Program](verify.py) sets $N_2$ once by the scalar test and reconstructs the unique $V$, then verifies both original, uninverted gap equations and the other kernel eigenvalue. The [report](trace/check.txt) gives

|initial edges|common upward shift|$N_2/N_1$|$V_{11},V_{12},V_{22}$|
|---|---:|---:|---|
|1.5, 16|5|1.07154|0.20835, 0.17052, 0.43834|
|30, 1|9|0.15808|0.29240, 0.68877, 0.56307|

Both reproduce the increases with a constant interaction. The edges and DOS ratios here are existence witnesses, not fitted photoemission values. In particular the reported deformation of the outer contour makes a constant DOS a substantive restriction. To use actual dispersions, integrate $\tanh(E_{\bf k}/2T)/(2E_{\bf k})$ over each sheet's pairing window, $E_{\bf k}^2=\xi_{\bf k}^2+d_i^2$, in a common normalization. The linear test still applies. Independent endpoint dispersions, uncertainty in the peak assignments and changes in orbital weights are needed to decide the material question. The two gaps and the direction of the shift alone cannot establish a changed pairing force.
