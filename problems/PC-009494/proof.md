# Trihedral proportionality test using open-boundary widths only, sensitive to finite-size methodology

Table I of arXiv:1810.02831 quotes the open-boundary widths. Section IV.4 discusses the spread among three extrapolation methods and compatibility at the cube under an enlarged error. The cube binds one side of this interval test. Replacing only its width 0.001 by 0.0056 in the minimax calculation illustrates why separation of the two nominal intervals cannot be elevated to a method-robust physical exclusion.

This is a conditional test of the von Neumann **total**, not a calculation of new continuum coefficients. Take $f=(1,1+\arctan(1/2)/2,1+\pi/4)$ at $\theta=\pi/2,\arctan 2,\pi/4$ from the [charge result](https://arxiv.org/abs/2605.13971). The entanglement data are averages over complementary corners of a box. The same multiplicity cancels throughout.

## A sharp deterministic diagnostic

Let $v_i$ denote estimates and $s_i>0$ reported half widths propagated as boxes. The smallest simultaneous inflation factor for the existence of *any* coefficient $u$ satisfying $|v_i-u f_i|\le\lambda s_i$ is
$$
\lambda_*=\max_{i<j}{|v_i f_j-v_j f_i|\over s_i f_j+s_j f_i}.
$$
Indeed each interval on $u$ has center $v_i/f_i$ and radius $\lambda s_i/f_i$. Pairwise intersection is necessary and sufficient on the line. This also identifies the two geometries to prioritize with limited resources. No independence is used. The widths are sensitivity scales, **not** rigorous continuum error bars or simultaneous confidence bounds.

## Two tests of the same null

Use [Bednik et al., Eq. (7) and Table I](https://arxiv.org/abs/1810.02831), with OBC widths as printed. At $\alpha=1$ their linear fit gives $v_i=7(L_i+C_i)/1440$. Equivalently the decomposition at that point is $11\beta_a/360+\beta_b/20$. An angle-independent term therefore cannot be dropped when testing the ratio. The constrained fit takes $\beta_a=-1/2$.

|angle|free $L$|free $C$|fixed-fit $\beta'_b$|fixed total|total divided by $f$|
|---|---|---|---|---|---|
|$\pi/2$|0.54(4)|0.80(5)|0.438(1)|0.00662222|0.00662222|
|$\arctan 2$|0.68(12)|0.87(15)|0.462(5)|0.00782222|0.00635011|
|$\pi/4$|1.08(12)|1.07(15)|0.524(8)|0.01092222|0.00611753|

In the constrained case $s_i=\delta\beta'_b/20$. At the printed widths a common coefficient must be at least 0.00657222 from the cube and at most 0.00634157 from the acute box. The minimax coefficient is 0.00653014 and the exact box inflation required (using the printed centers) is 1.841685 to six decimals. In contrast, allowing both fitted coefficients to vary, propagate $s=7(\delta L+\delta C)/1440$. Now $\lambda_*=0.562901$, with a nonempty nominal intersection approximately $[0.00607639,0.00658894]$. The two endpoint angles are the binding pair for both tests. The two fits reuse data, so this difference measures dependence on assumptions.

## What survives a common offset?

For a free additive nuisance $b$ consider $v_i=u f_i+b$. With $h=(f_2-f_1)/(f_3-f_1)$ the exact required inflation is
$$
{|v_2-(1-h)v_1-hv_3|\over s_2+(1-h)s_1+hs_3}.
$$
Necessity follows by elimination. Sufficiency follows because the linear functional maps the box onto the full interval between its extrema, and its nullspace is precisely the two-parameter model. This gives just 0.172 in the fixed case and 0.070 in the free case. Thus these three angles alone give very little leverage against an affine fit. A common multiplicative uncertainty, in contrast, is absorbed in $u$ and offers no rescue of exact proportionality.

For a future direct von Neumann calculation, if the unconstrained centers persist, scaling **both** endpoint widths below 0.5629 of their present box widths suffices to separate the nominal intervals. Certification would require bounding lattice drift and extrapolation, as well as assessing the Rényi fit or bypassing it. These calculations do not disprove the continuum identity.
