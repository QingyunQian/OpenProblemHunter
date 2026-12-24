# A force-selective gap in a finite, free test object

This is a longitudinal harmonic design and contrast calculation, with no claim of a fabricated sample. A free object retains soft vibrations. The aim is to keep the **specified differential force** off them. Both objects below have identical pad masses, equilibrium spacing, free ends, static longitudinal compliance, acceleration protocol and material-coordinate force pattern.

## Design

Take $`2M=64`$ equal pads of mass $`m=10^{-18}`$ kg separated by 100 nm, modeled as rigid masses with longitudinal spring links. The force is axial, centered and uniform on each pad. Assume the one-dimensional elastic approximation of the question's chain example. In a symmetric slender implementation transverse and torsional modes must decouple to linear order by symmetry, and additional internal pad modes must be out of band or individually checked. No external pinning is used. The force coefficients can be specified by alternating the coupling of pads to a common drive. They travel with the pads. The assumed force has negligible displacement derivative.

Number the pads from zero. In units of $`m\omega_0^2`$ with $`\omega_0=10^{10}\ {\rm s}^{-1}`$, the uniform chain has every spring equal to one. In the engineered chain use $`K=16`$ on bonds $`(2j,2j+1)`$ and $`k=31/61`$ between dimers. Indeed $`M/K+(M-1)/k=63`$. Thus the enhancement is not obtained by raising the static stiffness of the whole bar.

## Exact modes and coupling

The dimensionless mass-normalized matrix $`D`$ is the weighted free path Laplacian. Besides translation and eigenvalue $`2K`$, its eigenvalues are


```math
K+k\ \pm\ \sqrt{K^2+k^2+2Kk\cos(\pi j/M)},\qquad j=1,\ldots,M-1.
```


For a derivation, let $`B`$ take nearest-neighbor differences, $`W`$ be the diagonal matrix of spring weights. The nonzero spectrum of $`B^TWB`$ is that of $`W^{1/2}BB^TW^{1/2}`$. Ordering its bond coordinates by parity gives diagonal blocks $`2K I_M,2k I_{M-1}`$ and off-diagonal block $`-\sqrt{Kk}\,H`$, where each column of $`H`$ has consecutive ones at rows $`j,j+1`$. The sine eigenvectors of $`H^TH`$ have eigenvalues $`2+2\cos(\pi j/M)`$. The remaining left null vector alternates. This proves the formula.

Write $`s_l=(-1)^{l+\lfloor l/2\rfloor}`$, i.e. $`+,-,-,+`$ repeated. This vector strains **no** weak link, and $`Ds=2Ks`$ including at the free ends. In the uniform comparison the same vector has eigenvalue two. Its frequency therefore moves from $`\sqrt2\,\omega_0`$ into the bottom of the high band at $`\sqrt{32}\,\omega_0`$. The interval between about $`1.00691`$ and $`5.65685`$ in units of $`\omega_0`$ is empty in the engineered finite spectrum. The first nonzero frequency is still only $`0.04870\,\omega_0`$.

The **difference** of arm accelerations on pad $`l`$ is


```math
a_l(t)=A g(t)(1+u_l),\qquad
u_l=0.01s_l+\eta\cos[\pi(l+1/2)/(2M)].
```


Both patterns have zero mean. Use $`\eta=0`$ for the exact design and $`0.001`$ to test leakage to long waves. Here $`g`$ is piecewise constant with four successive intervals of width $`\tau`$ and values $`+1,-1,-1,+1`$, zero otherwise. Starting together at rest, the arms have zero relative velocity at $`2\tau`$, separation $`X=A\tau^2`$ then, and recombine in position and momentum at $`4\tau`$. Take $`X=2\times10^{-12}`$ m, $`\tau=1.5/\omega_0`$ and $`T=0.10`$ K. These are model parameters. The 1% pattern is identical in both objects, and there is no retuning to a pulse zero.

## Thermal trace and all-mode result

Let $`e_j`$ be real Euclidean-unit internal eigenvectors, $`\omega_j=\omega_0\sqrt{\lambda_j}`$. The constant term drives translation only. For a mode initially thermal the arm difference gives a relative coherent displacement with squared modulus $`m|e_j^Tu|^2|F(\omega_j)|^2/(2\hbar\omega_j)`$. This follows by integrating the linear force against the oscillator raising coefficient in the interaction picture. The commutator at two times is scalar and contributes only a phase. Tracing the displacement against the thermal oscillator multiplies contrast by the exponential of minus half that squared modulus times the thermal coth factor. Consequently the Henkel–Folman product in this normalization reads


```math
-\log C=\sum_{j>0}\frac{m|(e_j)^Tu|^2}{4\hbar\omega_j}
\coth\!\left(\frac{\hbar\omega_j}{2k_BT}\right)|F(\omega_j)|^2,\qquad
|F(\omega)|=\left|A\int g(t)e^{i\omega t}dt\right|
=\frac{8A}{\omega}\sin^2(\omega\tau/2)|\sin(\omega\tau)|.
```


No extra factor of two for arm separation is needed. The acceleration already denotes a difference. With $`\eta=0`$ this is exactly one term of weight $`64(0.01)^2`$. In particular the high-mode exponent is bounded above by $`16m\|u\|^2 A^2\coth(\hbar\omega/(2k_BT))/(\hbar\omega^3)`$, so suppression for a sufficiently large gap does not require spectral zeros.

For $`\eta=0.001`$ the following numbers include the entire smooth residual, with the low group the 31 frequencies below the special mode and the upper group including that mode.

|Chain|Low exponent|Upper exponent|Contrast|
|---|---:|---:|---:|
|Uniform|0.00017182|2.3174929|0.0985034|
|Dimer|0.00016909|0.0179311|0.982063|

For the exact pattern the two contrasts are 0.0985203 and 0.982229. Varying $`\omega_0\tau`$ to 1.2 and 1.8 at fixed $`X`$ with residual error gives respectively 0.01516 and 0.49743 in the uniform object, versus 0.99979 and 0.99240 in the dimer object. The script reconstructs each eigenvector from one free boundary, checks the opposite boundary and all orthogonalities, checks Parseval for the force and integrates the four pulse intervals independently.

The low-band loss hardly changes. It would be incorrect to extend this improvement to arbitrary inhomogeneity, a smooth gradient dominated by acoustic motion, or to an isotropic gap down to zero. The mechanism is a matched spatial force spectrum and an enlarged optical frequency. The calculation concerns only phonon-induced contrast. A physical prototype would need a calibration of stiffness, force coupling, additional elastic modes and damping.

## Given force patterns and registration sensitivity

Keep $`\omega_0\tau=1.5`$ and the same temperature and split. First translate the period-four error by exactly one pad, cyclically, with no smooth residual. This gives the same rms and frequency of the pattern, but opposite registration with the stiff bonds. The uniform control has low-band weight 0.5495144 and contrast 0.091139836. The dimer has low-band weight 0.99998372 and contrast 0.011489411, with almost all loss now due to the lower band. The effect **reverses**.

For a given random error law let $`a_j`$ be the coefficient of the squared projection in the contrast exponent above. For independent mean-zero Gaussian pad errors of standard deviation $`\sigma=0.01`$, the internal projections are independent Gaussians of the same variance by orthonormality. Removing the sample mean changes only translation. Thus

```math
\mathbb E C=\prod_{j>0}(1+2\sigma^2 a_j)^{-1/2}.
```

This is an average of contrasts. Averaging the exponent before exponentiating would give a different statistic. We obtain 0.192153687 (uniform) and 0.228576954 (dimer). As a second distribution, take independent signs multiplying 0.01 on each pad before removal of the common component. For 16,384 paired draws, seed 20261225, the means are $`0.18429\pm0.00041`$ and $`0.22025\pm0.00058`$, with paired change $`0.03595\pm0.00046`$ (one Monte Carlo standard error). These tests specify the random law, with no per-sample rescaling after removing translation. Neither gives the large gain of the registered profile.

This is a partial construction for a co-designed force profile. It does not solve the inverse problem of engineering protection against an arbitrary specified spatial error or establish a bulk gap for a freely moving body.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
