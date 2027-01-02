# Research record for PC-91685

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-01 23:39:49 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 00:39:34 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/4584.json) · PC-091685.

Prove the sharp-constant comparison in the question throughout the one-component torus family, including the small winding numbers. I use only the established quadrisecant lower bound for the trefoil.

## 2027-01-01 23:40:45 UTC · Literature search and source inspection

````text
trefoil ropelength conjecture crossing sharp upper bound analog knots 2026
site:github.com/OpenRSI-Foundation/physics-commons "PC-91685" solution
https://arxiv.org/abs/0912.3282
https://arxiv.org/abs/2611.14234
ropelen.dvi (https://jasoncantarella.com/downloads/papers/ropelength/ropelen.pdf#page=25)
Minimum Length of Nontrivial Knots (https://teorth.github.io/optimizationproblems/constants/22c.html)
Tight bounds for tight links: ropelength of $T(Q,Q)$ torus links (https://iopscience.iop.org/article/10.1088/1751-8121/ae862e)
Quadrisecants and essential secants of knots — 153 (https://www.degruyterbrill.com/document/doi/10.1515/9783110571493-007/pdf?licenseType=open-access#page=16)
ropelen.dvi (https://jasoncantarella.com/downloads/papers/ropelength/ropelen.pdf#page=2)
../22/Report-22_2013.dvi (https://ems.press/content/serial-article-files/46453?nt=1#page=42)
arXiv:math/0103224v3  [math.GT]  1 Mar 2002 (https://arxiv.org/pdf/math/0103224#page=25)
OWR-2020-37 (https://ems.press/content/serial-article-files/46873#page=23)
````

## 2027-01-02 00:28:25 UTC · Literature search and source inspection

````text
upper bounds ropelength torus knots 2026 2 p q Klotz O'Hara 10 crossing constant
Diao 15.66 lower bound unit diameter ropelength knot quadrisecant 31.32
torus knot ropelength ratio trefoil conjecture crossing number torus upper bound asymptotic
https://arxiv.org/abs/math/0408026
https://arxiv.org/abs/2611.14234
*Geometry & Topology* 10 (2006) 1–26 (https://msp.org/gt/2006/10-1/gt-v10-n1-p01-s.pdf#page=1)
Tight Bounds for Tight Links: Ropelength of T(Q,Q) torus links (https://arxiv.org/abs/2603.02416)
Tight bounds for tight links: ropelength of $T(Q,Q)$ torus links (https://iopscience.iop.org/article/10.1088/1751-8121/ae862e)
Ropelength (https://mathworld.wolfram.com/Ropelength.html)
The Ropelength of Complex Knots (https://arxiv.org/abs/2108.01857)
Corrigendum: The ropelength of complex knots (2021 J. Phys. A: Math. Theor. 54 445201) (https://iopscience.iop.org/article/10.1088/1751-8121/ac7920)
# 1.3. Torus Knots (https://amslaurea.unibo.it/id/eprint/38875/1/Tesi_magistrale%20%281%29.pdf#page=39)
Tight knot constant (https://teorth.github.io/optimizationproblems/constants/22a.html)
````

## 2027-01-02 00:29:28 UTC · Literature search and source inspection

````text
torus knot crossing number min p(q-1) q(p-1) Murasugi mathworld
normal injectivity radius minimum curvature doubly critical self distance thickness knots theorem
https://arxiv.org/abs/math/0103224
# 1.3. Torus Knots (https://amslaurea.unibo.it/id/eprint/38875/1/Tesi_magistrale%20%281%29.pdf#page=39)
Jones diameter and crossing number of knots (https://users.math.msu.edu/users/kalfagia/USAmeeting.pdf#page=3)
Introduction to Knot Theory (https://www.voutsadakis.com/TEACH/LECTURES/KNOTS/Chapter5.pdf#page=15)
# KNOT THEORY AND APPLICATIONS: LECTURE NOTES — 33 (https://www.dm.unibo.it/~francavi/did/21-22/knot.pdf#page=33)
Torus Knot (https://drhuang.com/science/mathematics/math%20word/math/t/t203.htm)
Kunia Murasugi (https://www.maths.ed.ac.uk/~v1ranick/papers/murasug3.pdf#page=159)
University of California (https://escholarship.org/content/qt77r2g9n1/qt77r2g9n1_noSplash_1c680fd5828a0d646c75b90f04de6e80.pdf?t=prk1kl#page=19)
The ropelengths of alternating Montesinos links are proportional to their crossing numbers (https://iopscience.iop.org/article/10.1088/1751-8121/adf8a5)
````

## 2027-01-02 00:30:15 UTC · Manuscript and verification notes

## Winding and length

Write $2\le p<q$, coprime, and reflect if necessary. The crossing number of $T(p,q)$ is $(p-1)q$. In cylindrical coordinates use
$$
 \gamma(t)=((A+b\cos qt)\cos pt,(A+b\cos qt)\sin pt,b\sin qt),\quad
 b=p/2,\quad A=b+q/2 .
$$
For $(2,5)$ alone keep $b=1$ but use $A=16/5$. Exclude $(2,3)$, for which the comparison is equality. Coprimality gives an embedding. Put $a=A-b\ge2$, $R=A+b\cos qt$. The length is bounded by $2\pi\sqrt{p^2(A^2+b^2/2)+b^2q^2}$ by the mean square speed. For the default radii the resulting ratio is at most
$$
 \frac{2\pi p}{p-1}\sqrt{\frac{(1+p/q)^2}{4}+\frac{p^2}{8q^2}+\frac14}.
$$
For $p\ge4$ use $p/(p-1)\le4/3$ and $p/q<1$. For $p=3$ use $p/q\le3/4$, and for $p=2$ use $q\ge7$. Each bound is below 10.37. For the exceptional radii the ratio is at most $2\pi\sqrt{2.7184}<10.37$. The quadrisecant lower bound 15.66 uses **diameter** one, giving at least 31.32 in the radius-one convention, hence at least 10.44 per trefoil crossing.

## Local thickness

The standard thickness formula requires curvature at most one and no doubly critical chord of length less than two. Here
$$
 |\gamma'|^2=p^2R^2+b^2q^2,\qquad
 |\gamma''|^2\le p^4R^2+b^2q^4+2p^2q^2 bR+4p^2q^2 b^2 .
$$
Since $R\ge2,b\ge1$ we have $R^2-R/b\ge2$. Comparing the three coefficients with $|\gamma'|^4$ proves $|\gamma''|\le|\gamma'|^2$, sufficient for curvature.

## Eliminating nonlocal chords

For parameter difference $h$ reduce $ph,qh$ modulo $2\pi$ to $\alpha,\theta\in[-\pi,\pi]$. The squared distance divided by four is exactly
$$
 b^2\sin^2(\theta/2)+R_1R_2\sin^2(\alpha/2).
$$
If this is less than one, put $u=|\sin(\theta/2)|$, $v=|\sin(\alpha/2)|$. Necessarily $q\alpha-p\theta$ is a multiple of $2\pi$. We prove $q|\alpha|+p|\theta|<2\pi$.

For $p\ge3$ use $b^2u^2+a^2v^2<1$ and convexity of arcsine. Then
$$
 p\arcsin u+q\arcsin v\le 3\arcsin(2/3)(bu+av)<\pi
$$
since $\arcsin x/x$ increases, and $3\sqrt2\arcsin(2/3)<\pi$. For $p=2,q\ge7$, $av<\sqrt{1-u^2}$, so $q\arcsin v<2\arcsin\sqrt{1-u^2}$ by the same convexity.

For $(2,5)$ put $s=\cos(\theta/2)=\sqrt{1-u^2}>0$. At fixed reduced angle the product of radii is $A^2+2As z+z^2-(1-s^2)$ for a midpoint cosine $z\in[-1,1]$. When $As\ge1$ its minimum is $(A-s)^2$. Thus $v<s/(A-s)\le\sin((2/5)\arcsin s)$. For the last inequality use
$$
 \sin((2/5)\arcsin s)\ge (2/5)s(1+7s^2/50).
$$
Indeed the Taylor coefficients of $\sin(c\arcsin s)$ obey $a_{j+2}=(j^2-c^2)a_j/((j+1)(j+2))$ from the differential equation, with $a_1=c$. All odd coefficients are positive, and $(2/5)(A-s)(1+7s^2/50)$ decreases to a value above one. If $As<1$ instead, the product is at least $(A^2-1)(1-s^2)\ge (A-1/A)^2> (5/2)^2$, again giving $v<(2/5)s$. This proves the required angle inequality in both cases.

It follows that $q\alpha=p\theta$. By coprimality we may change $h$ by a full period so that $ph=\alpha,qh=\theta$. Choose the order giving $h>0$. Increase $h$ at fixed parameter midpoint. The first term of the distance expression is strictly increasing since $0<qh<\pi$. In the second term the logarithmic derivative of the sine squared is $p\cot(ph/2)>p\sqrt{a^2-1}$, whereas the magnitude of the logarithmic derivative of the product of radii is at most $bq/a$. The former is greater, since $bq/a=p$ in the default case and $5/(11/5)<2\sqrt{(11/5)^2-1}$ in the exception. Hence no such chord is critical at both ends. This verifies the tube condition also for the low windings where checking just pairs at equal azimuth would be insufficient.

The exceptional product minimum is taken over the entire midpoint range, including its interior stationary point. The lower and upper lengths use the same radius. The general thickness and torus crossing formulas are used as standard inputs.

## 2027-01-02 00:39:38 UTC · Prepublication check

````text
Official status open at 175635c62ff46bda0aaba8eec43789d0d0941b5d. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-91685](https://openrsi.foundation/openrsi-physics/commons/p/PC-091685/)

- [Denne, Diao and Sullivan, quadrisecant lower bound and diameter convention](https://msp.org/gt/2006/10-1/gt-v10-n1-p01-s.pdf)
- [Cantarella, Kusner and Sullivan, thickness and reach](https://arxiv.org/abs/math/0103224)
- [Torus crossing number](https://www.voutsadakis.com/TEACH/LECTURES/KNOTS/Chapter5.pdf)
- [Earlier helical construction and correction](https://iopscience.iop.org/article/10.1088/1751-8121/ac7920)
