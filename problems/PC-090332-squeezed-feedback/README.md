# A local squeezing step improves two-copy heralding to 83.22000625%

For [Physics Commons PC-90332](https://github.com/OpenRSI-Foundation/physics-commons/issues/2940) we prove $P_G^{(2)}\ge0.8322000625$ at the stated tolerance. This improves the lower bound $1681/2025$ of [Zhang and Cui, #3240](https://github.com/OpenRSI-Foundation/physics-commons/issues/3240). We add equal local squeezers, change the tap and retune the feedback. We certify the full infinite-dimensional output, with a control showing that removing the squeezers at the new settings exceeds the tolerance. The exact optimum is open.

## Circuit and compression

We use the balanced splitters of [Browne et al.](https://arxiv.org/abs/quant-ph/0211173) and the partial tap, homodyne feedback and twirl of [#3240, §§2–3](https://github.com/DelicateNorman/pc-90332/blob/3b1adce9655ed6748fe6be2e3f6c65a7e3b20207/submission/proof.md). Use the conventions of that derivation. On each side mix the two inputs and keep the sum port. Transmit the difference port with amplitude $\sqrt b$, $b=7/20$, and project the reflected tap onto vacuum, stopping immediately on failure. In the vacuum-success vector, transmitted occupations $00,11,22,02,20$ have corresponding signal vectors

$$
0.8|00\rangle+0.4|11\rangle+0.1|22\rangle,\quad
0.4 b|00\rangle,\quad 0.1b^2|00\rangle,\quad -0.1 b|20\rangle,\quad -0.1b|02\rangle.
$$

Thus $p=(0.9+0.1b^2)^2$. Accept all following homodyne records. Use quadratures with vacuum-standardized outcomes $X,Y$ and number bras relative to vacuum $h_j(X),i^j h_j(Y)$, with $h_0=1,h_1(x)=x,h_2(x)=(x^2-1)/\sqrt2$. Rotate by $\beta XY/2\pm(\pi/2)\mathbf1_{Y^2<X^2}$, respectively, with $\beta=113/1000$. On each signal use

$$
U=D(a)\exp[r(c^{\dagger 2}-c^2)/2],\quad a=113/500,\quad t=\tanh r=-1/20,
$$

where $D(a)=\exp[a(c^\dagger-c)]$ and $c$ annihilates a photon. Apply shared opposite uniform phase rotations and forget the transcript. A vacuum heterodyne angle supplies the random phase.

The target has amplitudes $v_n=\sqrt3/2^{n+1}$ only in number difference zero. Other sectors are negative semidefinite in target minus output. In the zero sector the output is $TGT^T/p$ with $T_{n,:}=(U_{n0}^2,U_{n1}^2,U_{n2}^2,U_{n0}U_{n2})$. Equal local operations give identical columns for the last two occupations. This leaves **exactly** the four-component Gram matrix $G$ in Eq. (2) of the pinned proof, evaluated here at the new $b,\beta$. Indeed, relative to independent standard normals the coefficient vector is

$$
\left(0.8+0.4ibXY-b^2(X^2-1)(Y^2-1)/20,\ 0.4e^{i\beta XY},\
0.1e^{2i\beta XY},\ b|Y^2-X^2|e^{i\beta XY}/(10\sqrt2)\right).
$$

The checker uses the stated Gaussian integrals of #3240. Interchanging $X,Y$ gives equal correlations of the two unmerged columns with the first three. Their mutual entry vanishes by independence of the centered squares.

## Infinite-dimensional certificate

In the Bargmann convention $|n\rangle\leftrightarrow z^n/\sqrt{n!}$, put $l=\sqrt{1-t^2}$. The first three columns have generating functions

$$
F=\sqrt l\exp(tz^2/2+a(1-t)z-a^2(1-t)/2),\quad
l(z-a)F,\quad [l^2(z-a)^2-t]F/\sqrt2.
$$

The squeezed vacuum solves $(\partial_z-tz)F_0=0$ before displacement. The transformed creation operator there is $(z-t\partial_z)/l$. Applying it twice and then translating by $a$ gives the formulas. The checker computes all coefficients through level 22 using the first-order recurrence from $F'$.

Write $\Delta=vv^T-TGT^T/p$. It has at most one positive eigenvalue since the target is pure. The full difference has trace zero, so the trace distance equals this eigenvalue when positive. For $P$ keeping indices $0,\ldots,22$, the script certifies positive definiteness of $0.164906 I-P\Delta P$ on the retained space and a negative pivot at $0.164905$, using interval elimination without pivot swaps and with all preceding pivots positive.

For each input number column $j=0,1,2$, unitarity bounds the omitted probability by $1-\sum_{n<23}U_{nj}^2<10^{-20}$. For a general local state in those levels the omitted probability is bounded by the sum, by positivity. The two-mode union bound gives $6\cdot10^{-20}$. Projecting a density operator of discarded mass $w$ changes it in trace norm by at most $2\sqrt w$ by factoring the two difference terms through its square root. Compression to a number-difference block cannot increase this estimate. The target tail norm is $2^{-23}$. The full distance therefore lies strictly between $0.164905$ and

$$
0.164906+2\cdot2^{-23}+2\sqrt{6\cdot10^{-20}}<0.164907<\sqrt{47/1728}.
$$

At $t=0$ a negative pivot at $0.16511$ already excludes success for these other settings.

## Reproduction

Run **python3 -IB check.py** with python-flint 0.8.0. The [certificate output](checks.txt) uses 256-bit Arb balls. For a separate numerical check run **python3 -B diagnostic.py** with NumPy and SciPy and pass diagnostic.json to the [pinned proposal program](https://github.com/QingyunQian/OpenProblemHunter/blob/0bb166bb4312419223c05d2d06c7d1ff554c19b1/proposals/gaussian-processing-nongaussian-entanglement/verify.py) using its --check-json option. The matrix-exponential diagnostic uses an oscillator dimension of 40 and normalizes a compression to levels 0–9. The [two checks](verdict.txt) concern that diagnostic only. The physical protocol has no Fock cutoff. In [trace](trace), 01–03 explore radial controls and squeezing, 04 and 06 record missing dependencies in two Python environments, and 05 and 07 show the successful checks.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
