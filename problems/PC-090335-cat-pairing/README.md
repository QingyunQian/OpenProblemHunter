# PC-90335(b) · Re-pairing unequal cats raises the high-amplitude yield to at least 2/5

Write $x=\alpha^2$. For even cats of amplitude $\alpha$ converted to even cats of amplitude $\sqrt2\alpha$ by the passive operations in [Physics Commons #3033](https://github.com/OpenRSI-Foundation/physics-commons/issues/3033), we prove

$$
\liminf_{x\to\infty}R_{\rm LO}\ge 2/5.
$$

For example, $R_{\rm LO}\ge0.357581$ for **every** $x\ge100$. The exact rate and the existence of the limit remain open. Combining with [#3298](https://github.com/OpenRSI-Foundation/physics-commons/issues/3298) gives an asymptotic band from $2/5$ to $1/2$.

The starting point is the one-port test of [Ferrari et al.](https://arxiv.org/abs/2010.00044), extended with a tap and a recovery measurement as in [Titov, §3](https://github.com/DTitovAI/physics-commons-research/blob/8ad42b750acf8b2bf045ca875532c0deae22ebd3/pc-90335-optical-recycling/proof.md). [Zhang and Cui](https://github.com/DelicateNorman/pc-90335-cats/blob/ebdd30e0556c62d1ef86e6cd416271074991ee25/submission/proof.md) improved the finite-amplitude guarantee in [#3315](https://github.com/OpenRSI-Foundation/physics-commons/issues/3315). Their displayed lower bound tends to $1/3$. Here we save an oversized cat and give it a fresh partner. A new two-tap instrument keeps **both** residual cats on a designated failure. Crossing pairs between neighboring amplitude classes supplies the slack for another try.

## 1. First harvest

Use squared amplitudes as sizes. Put $s_z=e^{-2z}$, $B_z=|\sqrt z\rangle+|-\sqrt z\rangle$ and $C_z^e=(|\sqrt z\rangle+e|-\sqrt z\rangle)/\sqrt{2(1+e s_z)}$ for $e=\pm1$. Negative input amplitude gives the same projector. A balanced splitter on two $C_x^+$ gives

$$
(B_{2x}|0\rangle+|0\rangle B_{2x})/[2(1+s_x)].
$$

Split port two into tap $t=x/4$ and reserve $w=7x/4$ with vacuum. Measure the tap in $C_t^+,C_t^-$ and the normalized projection of vacuum off their span, completing the measurement arbitrarily. The third result leaves the exact target in port one. Odd gives a reserve $C_w^-$. On even, test port one for the complement of $C_{2x}^+$, keeping $C_w^+$ if it passes. Discard all other branches. Since $|\langle 0|C_z^+\rangle|^2=\operatorname{sech}z$, the probabilities of an immediate target and a reserve are

$$
p=\frac{(1+s_{2x})(1-\operatorname{sech}t)}{2(1+s_x)^2},\qquad
r=\frac{(1-s_t)(1-s_w)+(1+s_t)(1+s_w)(1-\operatorname{sech}(2x))}{4(1+s_x)^2}.
$$

Both tend to $1/2$. The two terms in $r$ follow by expanding the split bright sum in the two product parity vectors of equal parity.

## 2. A fusion with two reusable outputs on failure

Given independent cats of known parities, retain sizes $a,b>0$ satisfying $a+b=2x$ and tap positive sizes $t_1,t_2$ respectively. For one input $C_{a+t_1}^e$, apply on its tap the success contraction

$$
|\pm\sqrt{t_1}\rangle\longmapsto \sqrt{1-s_{t_1}}\,d_\pm|\pm_{\rm lab}\rangle,\quad d_+=1,\quad d_-=e,
$$

where the labels are orthonormal. This is possible because the smaller eigenvalue of the input Gram matrix is $1-s_{t_1}$. Set the map to zero on the orthogonal complement. The probability is $(1-s_{t_1})/(1+e s_{a+t_1})$. On success the kept mode and the label are in

$$
(|\sqrt a\rangle|+_{\rm lab}\rangle+|-\sqrt a\rangle|-_{\rm lab}\rangle)/\sqrt2.
$$

Do this for both taps. The labels only describe a joint destructive POVM on discarded modes. Pull back the following projectors through the product contraction and complete by the positive remainder, discarding both modes on that remainder. There is no coherent nonpassive operation on a retained mode.

In the Hadamard basis $0,1$ of the labels, measure in the four vectors

$$
(|00\rangle\pm |11\rangle)/\sqrt2,\qquad |01\rangle,\quad |10\rangle.
$$

The first two outcomes correlate equal or opposite coherent signs, with a **plus** between the two retained terms. A phase shift of $\pi$ on the second mode for opposite signs followed by the passive rotation aligning $(\sqrt a,\sqrt b)$ with the first axis gives $C_{2x}^+$ and vacuum. Total conditional probability is $(1+s_{2x})/2$. The last two outcomes give separate known parity cats of sizes $a,b$ with total conditional probability $(1-s_{2x})/2$. These are the reusable failures. In particular the measurement distinguishes the desired superpositions while retaining product states for the other two outcomes.

## 3. Routing and deterministic budgets

Fix an integer $L\ge2$. Use $M$ independent first pairs. Match each retained reserve, up to a quota, to one fresh input. Divide them equally among bins $i=0,\ldots,L-1$. The first fusion in bin $i$ retains sizes $x(1+d_i),x(1-d_i)$ with

$$
d_i=1/8+i/(2L).
$$

Both taps are positive. In the next round pair a failed large arm from bin $i+1$ with a failed small arm from bin $i$, taking the new offset $(d_i+d_{i+1})/2$. Each tap then costs $x/(4L)$. Continue with the new list of midpoints, dropping the two unpaired boundary pools and any surplus. There are $L-j$ bins in round $j=0,\ldots,L-1$. Product outputs conditional on the complete history permit arbitrary re-pairing.

Every tap and retained size in these rounds is at least $mx$, $m=\min(1/8,1/(4L))$. Independently of parities, both filters pass with probability at least

$$
h=\left(\frac{1-s_{mx}}{1+s_{mx}}\right)^2.
$$

Therefore a fusion gives a target with probability at least $h/2$ and a reusable pair with probability at least $z=h(1-s_{2x})/2$. We obtain

$$
R_{\rm LO}\ge \frac{p+rY_L}{2+r},\qquad
Y_L=\frac h2\sum_{j=0}^{L-1}(1-j/L)z^j .
$$

To see this at fixed $x,L$, take a small positive slack $\epsilon$ and budget $2M+\lfloor(r-\epsilon)M\rfloor$ inputs. Require at least $(p-\epsilon)M$ immediate successes and enough reserves for that fresh budget, with counts rounded down. Use equal integer bin quotas, keeping at each round a fraction $h/2-\epsilon$ as certified target quota and $z-\epsilon$ as the required reusable fraction in each bin. Every internal bin receives both needed arms from different predecessor pools. Each quota is linear in $M$ for fixed $L$ and sufficiently small fixed slack. Conditional on the past the trials within a round are independent with the indicated probability floors. Hoeffding and a finite union bound give exponentially small total shortage probability. On shortage output vacuum for the whole requested block, and otherwise discard excess targets. Trace norm error is at most twice the shortage probability. Unused inputs can be discarded for arbitrary block lengths. Letting slack go to zero proves the rate bound as a supremum.

First take $x\to\infty$ for fixed $L$. Then $h\to1$, $z\to1/2$ and $Y_L\to 1-1/L+2^{-L}/L$. Taking $L\to\infty$ gives $2/5$. No approximate cats are accumulated at a fixed amplitude.

## Checks

Run **python3 -IB check.py** for parity-vector and routing tests, then **python3 -IB finite.py** for exact rational lower bounds. The latter replaces $e^{-v}$ by the upper bound $2^{-\min(64,\lfloor v\rfloor)}$ and uses $\operatorname{sech}v\le2e^{-v}$. For the even reserve it drops both positive factors $1+s$ to one. All lower estimates used are nonnegative at the registered thresholds. Substitution of lower bounds for both $p,r$ is legitimate since $Y_L\ge p/2$ there (also follows directly from the first term and $p\le1/2$, $h\ge1/2$). For the small numerical check, $p\le 1/2$ follows from $1+s_{2x}\le(1+s_x)^2$. The [record](trace) includes early versions. Runs 02 and 03 were stopped during slow exact exponentiation. Run 03 corrected the even-reserve overlap, and 04 uses capped exponents and contains the reported certificates. Only the final files support the claims.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
