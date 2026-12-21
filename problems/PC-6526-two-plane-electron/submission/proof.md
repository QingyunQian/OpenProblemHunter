# Two-plane recovery of finite transverse electron modes with minimax phase separation

Conditional complex wavefront reconstruction given a pure-state rectangular mode cutoff and calibrated astigmatic propagation.

One image and one anisotropic fractional Fourier image uniquely determine every pure wavefront in a rectangular Hermite space. A mixed-radix choice of angles attains the largest possible worst pivot determinant $\sin(\pi/N)$ for $N$ modes. Heralding, mode validation and specimen-plane measurements are still needed.

## Choice and optimality of the second plane

For $0\le j<m,0\le k<n$ write $N=mn\ge2$. Use real Hermite functions and a calibrated optical transformation giving mode phase $e^{-i(j\alpha+k\beta)}$ (ignore common phase). Take $\alpha=n\pi/N,\ \beta=\pi/N$. The $N$ angles modulo $\pi$ are equally spaced. Thus for any two distinct labels $a,b$,

$$|\sin(\theta_a-\theta_b)|\ge\sin(\pi/N).$$

No other pair of propagation angles improves this minimum since two of $N$ circular points have gap at most $\pi/N$. This is a statement about the scalar phase pivots, independent of the conditioning of image interpolation.

## Triangular recovery including internal zeros

Divide intensities by the squared common Gaussian. Absorb known nonzero normalization factors into the coefficients $c_a$ so the remaining real product polynomials $H_a$ are monic in their leading monomial $X^{a_1}Y^{a_2}$. Their lower monomials decrease lexicographic order. Each image is a real polynomial of bidegree at most $(2m-2,2n-2)$, determined for instance on a rectangular grid of $(2m-1)(2n-1)$ distinct coordinate combinations.

The leading monomial of the first image gives twice the largest occupied index $a$ and coefficient $|c_a|^2$. Fix $c_a>0$. Descend through every label $b<a$. In each image subtract the intensity of the already recovered sum, and read the coefficient at $a+b$. Among terms involving any unrecovered index, the largest possible index sum is $a+b$, attained only by the pair $a,b$ in the two orders. This uses strict compatibility of lex order with addition, also for labels incomparable componentwise. Therefore the two residual coefficients divided by $2c_a$ give

$$\Re c_b,\qquad \Re(c_b e^{i(\theta_a-\theta_b)}).$$

The determinant bound proves recovery, including vanishing coefficients. Residual errors bounded by $\eta$ after that division cost at most $2\eta/\sin(\pi/N)$ in the new imaginary part. Small leading mass and propagated subtraction errors still require independent uncertainty analysis. An isotropic transformation can leave angular degeneracy unresolved.

Apply this per mask with identical herald and normalization rules. A difference up to global phase is a wavefront difference within the calibrated subspace. The pure-state hypothesis must be validated independently since mixed conditional states can have additional invisible parameters. This addresses the phase ambiguity in the prior challenge with a specified additional measurement.

## Sources

[Physics Commons PC-6526](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6526) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/4836638b38cae1f5a3b3a03133e96dcbc83e678f/data/commons/p/326.json)

Background abstract — Ghost Imaging with Free Electron-Photon Pairs (https://arxiv.org/abs/2509.14950)

[[Challenge] PC-6526: Even both proposed intensity planes can miss the heralded wavefront phase](https://github.com/OpenRSI-Foundation/physics-commons/issues/4729)
