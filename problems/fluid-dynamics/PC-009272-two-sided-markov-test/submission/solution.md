# PC-9272 · A state-dependent two-sided test for memory in thermal Euler limits

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Markov property of the inviscid fluctuating-fluid path law](https://openrsi.foundation/openrsi-physics/commons/p/PC-009272/)

**Partial result**

In the range p,r≥3 and σ>1/3, the Markov identity holds if almost every present field has positive conditional probability of passing a subsequential mollified-strain bound on either the past or future. The selected side can vary with the state. A variant uses a stress-decay and derivative-growth gap.

The extra strain condition is not derived from the thermal moment bound. The test does not presume a deterministic initial field or strong traces at conditioning times. It directly constrains any failure of the Markov property in the stated regularity range.

## A two-sided obstruction to memory at a deterministic time

I give a sufficient condition for the Markov property asked in [Eyink and Peng, Remark 4](https://arxiv.org/pdf/2409.13103). It uses a subsequence of spatial resolutions on just **one side of each present state**, and the chosen side may depend on that state. It does not require convergence of the finite-cutoff transition kernels. The argument takes place at the level of limiting Euler paths.

Suppose first that $p,r\ge3$ and $1/3<\sigma<1$ in the problem. These are additional restrictions. Use a smooth nonnegative compactly supported spatial mollifier of integral one, periodized at scale $2^{-j}$, and write $u_j$ for the mollification. For a closed time interval $I$ introduce
$$
 \liminf_{j\to\infty}\frac1j
 \int_I \|\operatorname{sym}\nabla u_j(s)\|_\infty\,ds
 < \frac{3\sigma-1}{2}\log 2 .                                \tag{1}
$$
The matrix norm is the operator norm. Say a path passes the test on an interval if it admits a finite partition with rational interior partition points on which every closed piece satisfies (1). The subsequence can depend on the piece and on the individual path. This is a Borel test in the weak trace path space, by continuity of fixed spatial smoothing into smooth functions and countability of partitions.

Fix a deterministic $t$ and disintegrate the law given $u(t)=x$.

**Criterion.** Suppose that for almost every $x$, either the conditional probability of passing the test on $[t,T]$ is positive or the conditional probability of passing it on $[0,t]$ is positive. Then the conditional future given the whole history up to $t$ depends only on $u(t)$ and $t$. Thus failure of Markovianity requires a positive-measure set of states for which **both** conditional probabilities are zero. No measurable choice of a reference solution is needed.

For example, the criterion holds at every deterministic time if almost every path satisfies
$$
 \liminf_{j\to\infty}\frac1j
 \int_0^T\|\operatorname{sym}\nabla u_j\|_\infty\,ds=0 .
$$
More generally one can replace zero by a finite bound if the corresponding scaled time densities along a bounded subsequence are uniformly integrable, by taking a sufficiently fine partition of each side. Condition (1) concerns mollified gradients, with neither a pointwise-in-time bound nor an actual function-valued gradient required. This differs from the full symmetric-gradient integrability hypothesis in [De Rosa, Inversi and Stefani](https://cvgmt.sns.it/media/doc/paper/5523/Weak-strong-Euler.pdf) and uses Besov regularity on both paths.

### Comparison from the exact weak trace

Almost every limiting path belongs to $L^r_t B^\sigma_{p,\infty}$ by lower semicontinuity and the moment bound. To see lower semicontinuity in the weak trace topology, use finitely many dyadic spatial blocks and take the increasing limit of the time norm of their weighted pointwise maximum. Fixed blocks on the torus have finite Fourier support. The limit paths are distributional forced Euler solutions by the premise. Each fixed spatial smoothing is absolutely continuous in time by the equation, with values agreeing everywhere with the smoothed weak traces.

Consider two such paths $U,v$ on $I=[a,b]$ with identical forcing and identical trace at $a$. Only $U$ needs to satisfy (1). Direct comparison of an unsmoothed field to a smoothed reference would require care with the common rough trace. Instead use $w_j=v_j-U_j$, so **the initial difference is exactly zero at every scale**. For $q=U,v$ the stress
$\tau_j(q)=(q\otimes q)_j-q_j\otimes q_j$
satisfies
$$
 \|\tau_j(q)(s)\|_{3/2}\le C2^{-2\sigma j}B(s)^2,\qquad
 \|\nabla q_j(s)\|_3\le C2^{(1-\sigma)j} B(s),
 \quad B=\|U\|_{B^\sigma_{p,\infty}}+\|v\|_{B^\sigma_{p,\infty}}\in L^3(I).
$$
These follow by expressing stress as a covariance of increments, differentiating the kernel with its mean removed and using the finite-volume embedding $L^p\subseteq L^3$. Subtract the filtered equations and test by $w_j$. Transport by $v_j$ drops out, and the other resolved term is $(w_j\cdot\nabla)U_j$. The equal forces cancel. Thus
$$
 \left|\tfrac{d}{ds}\|w_j\|_2^2\right|
 \le 2\|\operatorname{sym}\nabla U_j\|_\infty\|w_j\|_2^2
 + C 2^{-(3\sigma-1)j}B(s)^3.
$$
The last term bounds the contraction of the stress difference with $\nabla w_j$. Gronwall gives
$$
 \sup_I\|w_j\|_2^2
 \le C\|B\|_{L^3(I)}^3
 \exp\left(2\int_I\|\operatorname{sym}\nabla U_j\|_\infty
 -(3\sigma-1)j\log 2\right).
$$
Along the subsequence of (1) the right side tends to zero. The traces at every time agree by spatial distributional convergence of the mollifications. The absolute derivative gives the same conclusion from the right endpoint. Iterating across the partition proves rigidity in the selected direction. This argument needs no assumed energy equality or strong continuity at the joining time.

### The two directions can be used on different states

Use regular conditional probabilities on the standard Borel path space, for example continuous paths in the separable negative Sobolev space containing the given weak traces. Almost every fiber has full conditional mass on the Euler and regularity hypotheses, with the common trace $x$. If a positive conditional mass passes the future test, one of these reference paths forces the entire conditional future law to be a point mass by comparison. If a positive conditional mass passes the past test, the same holds for the past. In either case the joint conditional law of past and future is the product of its marginals. Integrating this identity against bounded past events proves the requested Markov identity, with time-inhomogeneous transitions allowed. The disintegration is for a fixed arbitrary deterministic time, with no exceptional set of times from space-time compactness.

### A way to use the full range of indices

Even without strengthening the indices, the same proof gives another criterion. Assume that for some $\gamma>0$ almost every limiting path $q$ satisfies
$$
 \|\tau_j(q)\|_{L^{3/2}_{t,x}}\le C_q 2^{-\gamma j},\qquad
 \|\nabla q_j\|_{L^3_{t,x}}\le C_q 2^{\gamma j/2}.
$$
One can then replace the threshold in (1) by $(\gamma/4)\log 2$, since the integrated stress error is $O(2^{-\gamma j/2})$. More generally any separate stress and derivative exponents with a strictly positive gap work, with threshold half that gap times $\log 2$. These conditions involve only individual paths. They need not hold under the original hypotheses. In particular weak convergence of Markov laws alone has not been used to infer conditional independence, and the unrestricted question about all thermal limits remains open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009272/)

[PC-009272, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/463.json) · [Eyink and Peng, Remark 4](https://arxiv.org/pdf/2409.13103) · [Mailybaev and Raibekas, discrete models](https://arxiv.org/abs/2207.06158) · [De Rosa, Inversi and Stefani](https://cvgmt.sns.it/media/doc/paper/5523/Weak-strong-Euler.pdf)

## Prior work on this problem

Eyink and Peng pose the Markov question in Remark 4. The previous [PC-9270 work](https://github.com/OpenRSI-Foundation/physics-commons/issues/17068) on selection compares finite regularizations to a fixed reference path. This proof compares two limiting Euler paths smoothed at the same scale, using the exact shared weak trace. It applies separately on either side of a conditional law.
