# PC-11440 · How much Werner visibility is needed, and how robust is the model?

The [short proof](proof.md) settles the question for the printed state. Here are sharper, two-sided bounds on what that method can certify. In particular the local model is valid **throughout the trace-one Frobenius ball of radius 0.000315854643** about the input. One can use the same rotated Werner component throughout this ball, changing its weight and the separable remainder.

## What the two bounds mean

Write $`\rho`$ for the specified trace-normalized state. At source visibility $`v\in[0,1]`$ consider two nested compact convex sets of two-qubit states.

* $`\mathcal L_v`$ is the convex hull of the separable states and all local unitary rotations of the Werner state at $`v`$.
* $`\mathcal C_v`$ additionally allows an arbitrary qubit channel on either **one** side of the Werner source. The choice of side may be mixed. This includes a unitary on the other side, since on a maximally entangled vector that unitary can be transferred to the channel side by transposition in Bell coordinates.

Both sets grow with $`v`$, by adding white noise before the channel. Whenever the Werner source is local for all finite-outcome POVMs, so is every state in either set. A channel is absorbed into the measurement by its unital completely positive adjoint. Shared randomness implements mixtures. As in the main proof this gives one distribution independent of both settings for each state.

**Proposition.** For either family $`\mathcal A_v=\mathcal L_v`$ or $`\mathcal C_v`$ let

```math
v_*=\inf\{v:\rho\in\mathcal A_v\},\qquad
 r_*=\sup\{r:B_F(\rho,r)\subset\mathcal A_{0.6919}\},
```

where the ball is in the affine real space of Hermitian matrices of trace one. Then

```math
0.69114452347 < v_* < 0.69114452348,\qquad
 0.000315854643 < r_* < 0.000315854646 .
```

The visibility interval measures a requirement on an auxiliary source. The radius measures robustness within the stated convex family. Neither upper bound on robustness nor lower bound on visibility excludes other hidden-variable constructions. There is no statistical inference about the experiment.

Everything in these intervals can be checked with rational operations on matrices of order at most four. Run `python3 verify.py` with SymPy. It includes the short certificate first, then the two new pairs of certificates. All decimals in the code are read as exact rationals. Numerical optimization was used to find the entries and is unnecessary for verification.

## 1. Supporting inequalities for the larger family

Use $`\langle D,H\rangle=\operatorname{tr}(DH)`$ on Hermitian matrices, $`\Gamma`$ for partial transpose on the second qubit and $`J=I_4`$. Write $`\tau_i`$ for tracing out qubit $`i`$ and putting the maximally mixed qubit back in its place. It is self-adjoint. A Werner source with a channel on the other qubit has the form

```math
v Z+(1-v)\tau_i Z,\qquad Z\ge0,\quad \operatorname{tr}_{\bar i}Z=I_2/2 .
```

Indeed take $`Z`$ to be the output on the pure maximally entangled component. The marginal on the channel side is the image of $`I_2/2`$. This direction alone suffices.

Use operators $`D`$ of the form

```math
D=\lambda P+(1-\lambda)Q+\delta J,\qquad
 Q=(yy^\dagger/\|y\|^2)^\Gamma,\quad
 P=xx^\dagger/\|x\|^2,\quad 0\le\lambda\le1,\quad\delta\ge0 .
```

They have nonnegative pairing with every separable state by PPT. To prove the same on $`\mathcal C_v`$ it suffices, for **both** choices of $`i`$, to supply a traceless local Hermitian $`Y_i`$ satisfying

```math
vD+(1-v)\tau_i D-Y_i^{(i)}\succ0 ,
 \tag{1}
```

where the superscript means tensoring by the identity on the other side. Pair with $`Z`$ to see this, since the local subtraction pairs to zero.

The function `support` in the checker constructs the $`Y_i`$ by a rational recipe. For a quaternion matrix $`U`$ as in the main proof, apply $`vD+(1-v)\tau_i D`$ to the row-major vector of $`U`$ and reshape the result to $`V`$. Use $`M=VU^\dagger`$ for the first position and $`M=(U^\dagger V)^t`$ for the second. Take the traceless part of $`(M+M^\dagger)/\operatorname{tr}(UU^\dagger)`$. Only the verified inequalities (1) and tracelessness are needed.

## 2. Visibility

At $`v=0.69114452348`$ the checker supplies $`q`$ and a rotated Werner state $`A`$ by the scaled quaternion in the first call to `source`, and verifies

```math
0<q<1,\qquad \rho-qA\succ0,\qquad (\rho-qA)^\Gamma\succ0 .
```

The remainder is separable by the two-qubit PPT theorem. Strictness continues slightly below this visibility. At $`v=0.69114452347`$ take the first two rank-one data in the checker and $`\lambda=0.7118000081917,\ \delta=0`$. Then (1) holds, yet $`\langle D,\rho\rangle<0`$. With the same fixed $`Y_i`$ the inequalities persist slightly above this visibility. This proves both strict bounds, even if the upper test uses the smaller family and the lower test the larger.

## 3. An entire ball from two nearly singular tests

Set $`v=0.6919`$ and take the second `source` in the checker, giving weight $`q`$ and normalized rotated Werner state $`A`$. Use the second pair of vectors $`x,y`$ in the checker to form $`P,Q`$ as above. Set

```math
w=\langle P,A\rangle>0,\quad z=\langle Q,A\rangle<0,\quad
 \lambda=-z/(w-z),\quad D=\lambda P+(1-\lambda)Q,\quad D_0=D-J/4 .
```

Thus $`\langle D,A\rangle=0`$ and $`D_0`$ is traceless. Put $`k=0.00042974412`$. The exact finite checks for the inner bound are

```math
\begin{aligned}
 &0.8<q<0.9,\quad \|A\|_F<0.8,\quad \|P-Q\|_F<3(w-z),\\
 &0.000315854643 < k\|D_0\|_F <0.00032,\\
 &R=\rho-kD_0-qA\succ0.02(J-P),\\
 &R^\Gamma\succ0.02(J-Q^\Gamma).
 \end{aligned}
 \tag{2}
```

A fixed-weight estimate at the center alone would lose much of this radius. Instead let the state being tested be $`\rho+E`$ where $`E`$ is traceless Hermitian and $`\|E\|_F\le k\|D_0\|_F`$. Measure displacement from the point on the boundary in direction $`-D_0`$ by

```math
H=E+kD_0,\qquad h=\|H\|_F<0.00064 .
```

By squaring the ball condition,

```math
\langle D,H\rangle=\langle D_0,H\rangle\ge h^2/(2k).
```

Make the **linear weight adjustment**

```math
a=\frac{\langle P-Q,H\rangle}{w-z},\qquad L=H-a A .
```

Then $`|a|\le3h`$, $`0<q+a<1`$, and $`\|L\|_F\le3.4h`$. Crucially,

```math
\langle P,L\rangle=\langle Q,L\rangle=\langle D,H\rangle .
```

The first equality is the choice of $`a`$, and the second follows from the convex combination and $`\langle D,A\rangle=0`$.

The remainder at this state is $`R+L=\rho+E-(q+a)A`$. By (2) it suffices to test $`0.02(J-P)+L`$, and after partial transpose $`0.02(J-Q^\Gamma)+L^\Gamma`$. In each case split off the indicated rank-one line. The scalar on that line is at least $`h^2/(2k)`$, the norm of the coupling row is at most $`3.4h`$, and the complementary block dominates $`(0.02-3.4h)I`$. This uses the Frobenius isometry of partial transpose. Both Schur complements are nonnegative since

```math
\frac{0.02-3.4\cdot0.00064}{2k} > 3.4^2.
```

The case $`h=0`$ follows directly. This proves PPT and gives the whole ball in $`\mathcal L_v`$, with a single rotated source.

Finally put $`B=D+10^{-13}J`$. The checker verifies (1) for $`B`$ at this $`v`$ and

```math
0<\langle B,\rho\rangle<0.000315854646\,\|D_0\|_F .
```

Since $`D_0`$ is also the traceless part of $`B`$, motion in the unit direction $`-D_0/\|D_0\|_F`$ gives negative pairing at some distance strictly below the upper endpoint. Those neighboring matrices are still physical states since the checker also verifies $`\rho\succ0.01J`$. This proves the outer bound for $`\mathcal C_v`$.

The only general locality result needed to interpret the inner ball as a Bell-local ball is the Werner input from [the main proof](proof.md). The separating operators here test the capacity of a convex decomposition and are not Bell inequalities.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
