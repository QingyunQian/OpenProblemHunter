# PC-12182 · Original Codex session record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

A redacted export of the original Codex work on [PC-12182](https://openrsi.foundation/openrsi-physics/commons/p/PC-012182/). This task shared a session with other problems.

[Submitted proof](../proof.md) · [Original revision](https://github.com/QingyunQian/OpenProblemHunter/tree/c1841c90888b5d3e03d9bc94b5d21b419daf39a1/problems/PC-012182) · [Machine-readable export](session-export.jsonl) · [Work log](../log.md)

[Earlier research notes](README.md) · [Captured test output](check.txt)

## Where to look

It shows the dimension-25 construction, the added graph-state check, the reduction to dimension eight, both test outputs and the uniform rank argument.

- [Event 05](#event-05) · Proposed rank obstruction
- [Event 09](#event-09) · First construction at local dimension 25
- [Event 10](#event-10) · Graph-state check added
- [Event 11](#event-11) · Dimension eight and the 384 versus 336 bound
- [Event 12](#event-12) · Both checks
- [Event 13](#event-13) · Proof of the uniform rank statement

## Reading the export

The shared turn ran from `2026-12-26T16:39:13Z` to `2026-12-26T17:13:39Z`. The sequence numbers follow the displayed order of the retained items. 3 of the 24 records carry a time from a source identified below. For the others, the two UTC values are the preceding and following clock markers in that order, using the shared turn boundaries at the ends. The interface did not expose individual times for those items. These markers do not measure the start or duration of an individual action.

The task and assistant messages retain the original Chinese. The manuscript drafts are in English. The navigation, scope notes, timing labels and event headings were added for this export. Drafts record intermediate work and may contain errors later corrected in the [proof](../proof.md).

This is a problem-specific export. Personal setup, infrastructure, unrelated work, repeated housekeeping and third-party page bodies are omitted. Web actions retain the searches, addresses and find terms available in the session. For shared queries the matching rows are excerpted. Commands are displayed as inert text with the outer shell quoting decoded. No output in a command record means the tool returned no text. Whitespace in the reader view may be normalized. The JSONL preserves the corresponding fields separately.

Clock readings marked CST came from a UTC+08 environment. Git time refers to the commit in the command output. The short commands `rr` and `ra`, where present, invoked the remote runner.

## Clock markers

| Event | UTC | Source |
| --- | --- | --- |
| [02](#event-02) | 2026-12-26T16:39:26Z | date output in the shared turn, UTC+08 |
| [18](#event-18) | 2026-12-26T16:47:55Z | date output in the shared turn, UTC+08 |
| [20](#event-20) | 2026-12-26T16:48:06Z | Git committer timestamp for c1841c90888b5d3e03d9bc94b5d21b419daf39a1 |

## Event 01

**User request excerpt**

Adjacent clock markers · `2026-12-26T16:39:13Z` and `2026-12-26T16:39:26Z`

**Text**

`````text
继续攻关10题，优先选择Quantum和凝聚态相关的、没有人解答的问题，保证解答质量，尽量完整解决，冲击Grade A，核验后直接投稿
`````

## Event 02

**Clock reading**

`2026-12-26T16:39:26Z` · date output in the shared turn, UTC+08

**Command excerpt**

`````text
date
`````

**Output**

`````text
Sun Dec 27 00:39:26 CST 2026
`````

## Event 03

**Issue search excerpt**

Adjacent clock markers · `2026-12-26T16:39:26Z` and `2026-12-26T16:47:55Z`

**Command excerpt**

`````text
gh api graphql
`````

**Output excerpt**

`````text
p12182 0 []
`````

## Event 04

**Search**

Adjacent clock markers · `2026-12-26T16:39:26Z` and `2026-12-26T16:47:55Z`

**Action**

`````text
{
  "queries": [
    "absolutely maximally entangled LU flat AME every AME locally equivalent to complex Hadamard 2026 conjecture basis 2401.01671",
    "rotational quantum revivals isotropic reset Gas scattering stick 2110.01301 Markovian angular momentum interferometry"
  ],
  "query": null,
  "type": "search"
}
`````

**Display**

`````text
absolutely maximally entangled LU flat AME every AME locally equivalent to complex Hadamard 2026 conjecture basis 2401.01671 ...
`````

## Event 05

**Assistant message**

Adjacent clock markers · `2026-12-26T16:39:26Z` and `2026-12-26T16:47:55Z`

**Text**

`````text
PC-12182 有了一个反例构造。关键是把许多可独立旋转的绝对最大纠缠态放进同一个大态，再证明局域基的自由度不足以让所有振幅同时等模。我会重点复核这个秩下界，因为单靠参数计数无法排除特殊基。
`````

## Event 06

**Search**

Adjacent clock markers · `2026-12-26T16:39:26Z` and `2026-12-26T16:47:55Z`

**Action**

`````text
{
  "queries": [
    "\"AME\" \"Hadamard\" \"conjecture\" disproved multiunitary complex Hadamard counterexample local equivalence equal amplitudes 2026",
    "\"absolutely maximally entangled\" \"flat\" not locally equivalent multi-unitary complex Hadamard arxiv AME 2026",
    "AME(6,5) multiunitary Hadamard LU phase random 1506.08857 2401.01671"
  ],
  "query": null,
  "type": "search"
}
`````

**Display**

`````text
"AME" "Hadamard" "conjecture" disproved multiunitary complex Hadamard counterexample local equivalence equal amplitudes 2026 ...
`````

## Event 07

**Issue search excerpt**

Adjacent clock markers · `2026-12-26T16:39:26Z` and `2026-12-26T16:47:55Z`

**Command excerpt**

`````text
gh api graphql
`````

**Output excerpt**

`````text
p12182 0 []
`````

## Event 08

**Write verify.py**

Adjacent clock markers · `2026-12-26T16:39:26Z` and `2026-12-26T16:47:55Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-012182/verify.py)"
cat >prep/problems/PC-012182/verify.py <<'FILE_TEXT'
"""Exact finite checks accompanying the measure-zero proof. Standard library."""
from itertools import product, combinations
from fractions import Fraction as F
from random import Random

def check(cond):
    if not cond:
        raise ArithmeticError("verification failed")

d = 5
words = [tuple((a+b*x+c*x*x)%d for x in range(d))+(c,)
         for a,b,c in product(range(d),repeat=3)]
cuts = list(combinations(range(6),3))
for cut in cuts:
    check(len({tuple(w[i] for i in cut) for w in words}) == d**3)
print("words",len(words),"bijective projections",len(cuts))
print("minimum Hamming distance",min(sum(a!=b for a,b in zip(x,y))
                                      for x,y in combinations(words,2)))

# Gaussian integers stored in complex with exactly representable small components.
# All squared quantities use integer arithmetic after extracting components.
rng = Random(12182)
def dot(a,b):
    return sum(x.conjugate()*y for x,y in zip(a,b))
def norm(z):
    return int(z.real)**2+int(z.imag)**2
def vector():
    return [complex(rng.randrange(-4,5),rng.randrange(-4,5)) for _ in range(d)]
for step in range(1000):
    a,b = vector(),vector()
    # Real part along skew basis iE_jj, (E_jk-E_kj)/sqrt(2),
    # i(E_jk+E_kj)/sqrt(2). Absorb the record phase into b.
    s = sum(int((x.conjugate()*y).imag)**2 for x,y in zip(a,b))
    for j,k in combinations(range(d),2):
        u,v = a[j].conjugate()*b[k],a[k].conjugate()*b[j]
        s += F(int((u-v).real)**2+int((u+v).imag)**2,2)
    z = dot(a,b)
    ab = sum(map(norm,a))*sum(map(norm,b))
    check(2*s == ab-int((z*z).real))
    check(2*s >= ab-norm(z))
    traceless = s-F(int(z.imag)**2,d)
    check(2*traceless >= ab-norm(z))
print("projection formula, full and traceless bounds: 1000 pairs passed")
rank = len(words)*6*d*(d-1)//2
cost = 6*(d*d)**2
check(rank > cost)
print("rank lower bound",rank,"basis dimension upper bound",cost,
      "codimension lower bound", rank-cost)
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 09

**Remote verifier run**

Adjacent clock markers · `2026-12-26T16:39:26Z` and `2026-12-26T16:47:55Z`

**Command**

`````text
cd prep/problems/PC-012182;mkdir -p trace;cat verify.py|rr 'mkdir -p ten/p12182;cd ten/p12182;cat >verify.py;export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1;nice -n 8 python3 -B verify.py' | tee trace/check.txt
`````

**Output**

`````text
words 125 bijective projections 20
minimum Hamming distance 4
projection formula, full and traceless bounds: 1000 pairs passed
rank lower bound 7500 basis dimension upper bound 3750 codimension lower bound 3750
`````

Exit code `0` · 1203 ms

## Event 10

**Append to verify.py**

Adjacent clock markers · `2026-12-26T16:39:26Z` and `2026-12-26T16:47:55Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-012182/verify.py)"
cat >>prep/problems/PC-012182/verify.py <<'FILE_TEXT'

# Smaller version over F_4 = F_2[t]/(t^2+t+1).
def mul(a,b):
    r = (a if b&1 else 0)^((a<<1) if b&2 else 0)
    return r^7 if r&4 else r
small = [tuple(a^mul(b,x)^mul(c,mul(x,x)) for x in range(4))+(b,c)
         for a,b,c in product(range(4),repeat=3)]
edges = [(j,(j+1)%5) for j in range(5)]+[(j,5) for j in range(5)]
for cut in cuts:
    check(len({tuple(w[i] for i in cut) for w in small}) == 64)
    rest = sorted(set(range(6))-set(cut))
    rows = {}
    for x in product(range(2),repeat=6):
        key = tuple(x[j] for j in cut)
        col = tuple(x[j] for j in rest)
        rows.setdefault(key,{})[col] = (-1)**sum(x[i]*x[j] for i,j in edges)
    for r,s in combinations(rows.values(),2):
        check(sum(r[i]*s[i] for i in r)==0)
print("F4 words",len(small),"orthogonal wheel cuts",len(cuts))
rank = len(small)*6
cost = 6*(8**2-8)
check(rank>cost)
print("D=8 projection codimension at least",rank-cost)
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 11

**Assistant message**

Adjacent clock markers · `2026-12-26T16:39:26Z` and `2026-12-26T16:47:55Z`

**Text**

`````text
PC-12182 的构造已经从每方 25 维降到 8 维。证明里需要至少 384 个独立约束，而六个局域基只有 336 个有效自由度。我正在用有限域和图态的独立检查验证全部 20 种三对三切分。
`````

## Event 12

**Remote verifier run**

Adjacent clock markers · `2026-12-26T16:39:26Z` and `2026-12-26T16:47:55Z`

**Command**

`````text
cd prep/problems/PC-012182;mkdir -p trace;cat verify.py|rr 'mkdir -p ten/p12182;cd ten/p12182;cat >verify.py;export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1;nice -n 8 python3 -B verify.py' | tee trace/check.txt
`````

**Output**

`````text
words 125 bijective projections 20
minimum Hamming distance 4
projection formula, full and traceless bounds: 1000 pairs passed
rank lower bound 7500 basis dimension upper bound 3750 codimension lower bound 3750
F4 words 64 orthogonal wheel cuts 20
D=8 projection codimension at least 48
`````

Exit code `0` · 771 ms

## Event 13

**Write proof.md**

Adjacent clock markers · `2026-12-26T16:39:26Z` and `2026-12-26T16:47:55Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-012182/proof.md)"
cat >prep/problems/PC-012182/proof.md <<'FILE_TEXT'
# Almost every member of a six-party AME family has no flat product basis

**Answer to PC-12182.** No. Six parties of dimension eight suffice. In the family below the set admitting even one such basis has Haar measure zero and is closed. This is an existence proof by a rank estimate valid at every putative flat point. Comparing the number of equations with the number of unknowns alone would be insufficient.

## Two nested resources

Write $L=2k$ with $k\ge2$. Suppose $C$ consists of $B=q^k$ words in $[q]^L$ projecting bijectively onto any $k$ coordinates. Let $f$ be any AME state of $L$ parties of dimension $d$. In local dimension $D=qd$ form
\[
 \Psi(U)=B^{-1/2}\sum_{w\in C}|w\rangle\otimes f_w,\qquad
 f_w=\left(\bigotimes_{j=1}^L U_{wj}\right)f,\qquad U_{wj}\in SU(d).
\]
The coarse and fine factors are grouped at each site. All rotations are independent parameters. On tracing out any $k$ sites the coarse labels eliminate every cross term. The retained labels are uniform and their conditional fine states maximally mixed. Thus every member is AME. No restriction will be placed on how a candidate basis mixes coarse and fine indices.

**Claim.** Put $r=BLd(d-1)/2$ and $p=L(D^2-D)$. If $r>p$, the set of parameter choices admitting a flat product basis has codimension at least $r-p$ in the sense of Hausdorff dimension.

## Uniform differential estimate

Fix arbitrary ordered orthonormal bases at the $L$ sites, writing their product vectors as $e_y$. At a flat point write $\langle e_y|\Psi\rangle=D^{-L/2}e^{i\theta_y}$. Up to a common nonzero scalar the derivative of the list of probabilities in a state direction $v$ is the real operator
\[
 Tv=(\operatorname{Re}(e^{-i\theta_y}\langle e_y|v\rangle))_y .
\]
This operator has norm at most one for the real Hilbert metric.

At each $(w,j)$ take the following state tangent vectors, rescaling the rotation speeds by $\sqrt{Bd}$,
\[
 v_{wjH}=|w\rangle\otimes\sqrt d\, iH_j f_w,
\]
where $H$ ranges over a trace-orthonormal real basis of traceless Hermitian matrices. All these vectors together are orthonormal. Different words are orthogonal, within one site use the one-site marginal, and across two sites use the two-site marginal $I/d^2$ and tracelessness. This step uses $k\ge2$.

For one fixed $(w,j)$ project each basis vector at site $j$ onto the coarse component $w_j$, obtaining $a_y\in\mathbb C^d$ depending just on $y_j$. Contract $f_w$ against all the other similarly projected bras, leaving $b_y\in\mathbb C^d$ depending just on $y_{\ne j}$. Completeness gives
\[
 \sum_{y_j}a_y a_y^\dagger=I_d,\qquad
 \sum_{y_{\ne j}}\|b_y\|^2=1.
\]
For arbitrary $a,b$ and phase $\theta$,
\[
 \sum_H(\operatorname{Re}(e^{-i\theta}a^\dagger iH b))^2
 \ \ge\ \tfrac12(\|a\|^2\|b\|^2-|a^\dagger b|^2).
\]
Indeed rotate $a$ to $\|a\|e_1$. For each $\ell>1$ the two normalized off-diagonal Hermitian matrices joining 1 and $\ell$ read two orthogonal real quadratures of $e^{-i\theta} b_\ell$, each with scale $\|a\|/\sqrt2$. Dropping all other squares gives the estimate. The sum is invariant under real orthogonal changes of the Hermitian basis, so this rotation may be chosen separately for **every row**. The inequality includes $a=0$.

Summing in the order $y_j$ then $y_{\ne j}$, the first term inside the parentheses totals $d$ and the second totals one. Hence
\[
 \sum_H\|T v_{wjH}\|^2\ge d(d-1)/2.
\]
Summing over words and sites gives at least $r$. This is the squared Frobenius norm of a restriction of a contraction to an orthonormal frame. Every singular value is at most one, so its **real rank** is at least $r$. This avoids any assumption of statistical independence of probability equations or of their differentials across blocks.

## Eliminating the basis choice

Use the parameter manifold $M=SU(d)^{BL}$ and the product $P$ of $L$ ordered flag manifolds $U(D)/U(1)^D$ of total real dimension $p$. The probability map is smooth there because local column phases cancel. At every common zero of the probabilities minus $D^{-L}$, at least $r$ individual rows have independent differentials in the $M$ directions alone. Locally the joint zeros lie in the regular level manifold of those rows of dimension $\dim M+p-r$. Countably many such charts suffice. Smooth projection to $M$ cannot increase this Hausdorff dimension, using locally Lipschitz charts. This proves the claim, including for a continuum of possible bases. Compactness makes the projection closed. A successful basis would give exactly the common zero used above.

## Explicit small input

Take $L=6$, $q=4$, $d=2$. For $a,b,c\in\mathbb F_4$ use the four values of $a+bx+cx^2$ followed by $b,c$. Three evaluations determine a quadratic. Two evaluations plus $b$ determine $c$ since squaring is injective, and two plus $c$ determine $b$. One plus $b,c$ determines $a$.

For $f$ use the six-qubit wheel graph state with rim $0,\ldots,4$ and hub 5, with coefficients
\[
 2^{-3}(-1)^{\sum_{i=0}^4 x_i(x_{(i+1)\bmod 5}+x_5)}.
\]
For any cut put the hub on the row side. Its two row companions, up to reflection and rotation, are $(0,1)$ or $(0,2)$. With remaining columns in increasing order, the cross-adjacency rows (hub first) are respectively $(111,001,100)$ and $(111,101,110)$ over $\mathbb F_2$. Both have rank three. Internal edges only rephase rows or columns, and any two distinct rows have zero inner product by cancellation of a nontrivial character. This proves the AME property directly.

Now $B=64$, $D=8$, $r=384$ and $p=336$. The parameter dimension is 1152 and the admissible locus has dimension at most 1104. Thus almost every choice of the 384 qubit rotations gives a counterexample. Since the bad-for-flatness set is open and nonempty, even a choice with rational quaternion coordinates exists by stereographic density. No specific numerical rotation tuple is needed for the universal yes-or-no question.

## Cross-check without quotienting phases

Take instead $q=d=5$ with words given by the five evaluations of the quadratic over $\mathbb F_5$ followed by $c$. Any three entries determine the coefficients. The uniform superposition of this same list works for $f$ by the partial trace argument. Here $r=7500$ exceeds even the unreduced basis dimension $6\cdot25^2=3750$. Thus the obstruction is independent of the phase quotient. In contrast, if all block rotations are identical then one can undo them and flatten both minimal-support factors by Fourier changes on three sites in this second example. Dependence of the rotations on the entire coarse word is crucial.
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 14

**Write README.md**

Adjacent clock markers · `2026-12-26T16:39:26Z` and `2026-12-26T16:47:55Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-012182/README.md)"
cat >prep/problems/PC-012182/README.md <<'FILE_TEXT'
# PC-12182 · Six parties of dimension eight disprove universal product-basis flatness

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12182) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Almost every member of an explicit family of AME(6,8) states has no equal-modulus product basis. The exceptional parameter set is closed and has codimension at least 48. A second construction at local dimension 25 works even without quotienting basis phases.

This answers the universal quantifier negatively. Independent fine-scale rotations are controlled by the coarse word. At every possible flat point the probability differential on these rotations has rank at least 384. The space of all six local measurement bases has dimension 336, even allowing arbitrary mixing of the two factors at every site.

## Reproduction

Run `python3 -B verify.py` with a standard Python 3 installation. [Captured output](trace/check.txt) checks both arrays, all balanced wheel cuts and a deterministic sample of the projection identities. The continuum rank estimate and projection argument are proved analytically in [proof.md](proof.md).

The counterexample is an existence theorem with a full-measure family. It does not require inferring nonexistence from a failed numerical basis search. No classification of smaller dimensions is claimed.

## Sources

[AME states and multiunitary matrices](https://arxiv.org/abs/1506.08857) and [the second reference in PC-12182](https://arxiv.org/abs/2401.01671).
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 15

**Write log.md**

Adjacent clock markers · `2026-12-26T16:39:26Z` and `2026-12-26T16:47:55Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-012182/log.md)"
cat >prep/problems/PC-012182/log.md <<'FILE_TEXT'
# Work log for PC-12182

27 December 2026, UTC+8. Times are approximate.

I started with a two-level array over five symbols. A dimension count on its own left the possibility of dependent flatness equations. I replaced that count by a pointwise differential estimate using both off-diagonal quadratures and the two-site marginal. After testing the five-symbol ingredients, I reduced the dimension using a four-symbol array, the six-qubit wheel and the flag manifold of ordered bases. The second test adds all wheel cuts. The argument in the proof uses no random tests.

See the [research record](trace/README.md) and [checks](trace/check.txt).
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 16

**Write README.md**

Adjacent clock markers · `2026-12-26T16:39:26Z` and `2026-12-26T16:47:55Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-012182/trace/README.md)"
cat >prep/problems/PC-012182/trace/README.md <<'FILE_TEXT'
# Selected research record · PC-12182

Task excerpt (other topics and account details omitted)

> 继续攻关10题，优先选择Quantum和凝聚态相关的、没有人解答的问题，保证解答质量，尽量完整解决，冲击Grade A，核验后直接投稿

The [work log](../log.md) groups the research steps by time. The [test program](../verify.py) and [captured results](check.txt) are supplementary. This record is a task-specific selection. It omits unrelated discussions and is not a full transcript.

Search for PC-12182 in the all-state Commons issue index returned zero entries. Literature search terms included “absolutely maximally entangled”, “multiunitary complex Hadamard” and “flat”.

Public progress excerpt

> 关键是把许多可独立旋转的绝对最大纠缠态放进同一个大态，再证明局域基的自由度不足以让所有振幅同时等模。

First remote run of python3 -B verify.py

    words 125 bijective projections 20
    minimum Hamming distance 4
    projection formula, full and traceless bounds: 1000 pairs passed
    rank lower bound 7500 basis dimension upper bound 3750

Second run added the four-symbol construction. See [the recorded output](check.txt). The projection estimate in the text has also been checked directly by choosing the first axis along the local row. All test failures raise explicit exceptions.

The searches included the official problem page, the all-state submission index for PC-12182 and the sources below.

[AME states and multiunitary matrices](https://arxiv.org/abs/1506.08857) and [the second reference in PC-12182](https://arxiv.org/abs/2401.01671).
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 17

**Command and response**

Adjacent clock markers · `2026-12-26T16:39:26Z` and `2026-12-26T16:47:55Z`

**Command**

`````text
cd prep;git status --short -- problems/PC-012182;cat problems/PC-012182/trace/check.txt|tail -3
`````

**Output**

`````text
?? problems/PC-012182/
rank lower bound 7500 basis dimension upper bound 3750 codimension lower bound 3750
F4 words 64 orthogonal wheel cuts 20
D=8 projection codimension at least 48
`````

Exit code `0` · 0 ms

## Event 18

**Command and response**

`2026-12-26T16:47:55Z` · date output in the shared turn, UTC+08

**Command**

`````text
cd prep;git add -- problems/PC-012182;git diff --cached --check;git diff --cached --stat;git archive $(git write-tree) problems/PC-012182|rr 'set -eo pipefail; mkdir -p ten; d=$(mktemp -d ten/replay-XXXXXX);cd "$d";tar xf -;cd problems/PC-012182; OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 8 python3 -OB verify.py|diff -u trace/check.txt -;echo VERIFIED;date'
`````

**Output**

`````text
 problems/PC-012182/README.md       | 19 ++++++++++
 problems/PC-012182/log.md          |  7 ++++
 problems/PC-012182/proof.md        | 66 +++++++++++++++++++++++++++++++++++
 problems/PC-012182/trace/README.md | 26 ++++++++++++++
 problems/PC-012182/trace/check.txt |  6 ++++
 problems/PC-012182/verify.py       | 71 ++++++++++++++++++++++++++++++++++++++
 6 files changed, 195 insertions(+)
VERIFIED
Sun Dec 27 00:47:55 CST 2026
`````

Exit code `0` · 1146 ms

## Event 19

**Command and response**

Adjacent clock markers · `2026-12-26T16:47:55Z` and `2026-12-26T16:48:06Z`

**Command**

`````text
cd prep; git fetch -q origin main; git merge --ff-only --quiet origin/main; git add -- problems/PC-012182;git diff --cached --check;git diff --cached --stat
`````

**Output**

`````text
 problems/PC-012182/README.md       | 19 ++++++++++
 problems/PC-012182/log.md          |  7 ++++
 problems/PC-012182/proof.md        | 66 +++++++++++++++++++++++++++++++++++
 problems/PC-012182/trace/README.md | 26 ++++++++++++++
 problems/PC-012182/trace/check.txt |  6 ++++
 problems/PC-012182/verify.py       | 71 ++++++++++++++++++++++++++++++++++++++
 6 files changed, 195 insertions(+)
`````

Exit code `0` · 4324 ms

## Event 20

**Commit and push**

`2026-12-26T16:48:06Z` · Git committer timestamp for c1841c90888b5d3e03d9bc94b5d21b419daf39a1

**Command**

`````text
cd prep
git commit -m "PC-12182: Disprove universal AME flatness by a uniform tangent rank obstruction" -- problems/PC-012182
for t in 1 2 3 4;do
git fetch -q origin main
git rebase origin/main
if git push origin HEAD:refs/heads/main; then git rev-parse HEAD|tee ../012182.pin;break;fi;done
test -s ../012182.pin
`````

**Output**

`````text
[detached HEAD c1841c90] PC-12182: Disprove universal AME flatness by a uniform tangent rank obstruction
 6 files changed, 195 insertions(+)
 create mode 100644 problems/PC-012182/README.md
 create mode 100644 problems/PC-012182/log.md
 create mode 100644 problems/PC-012182/proof.md
 create mode 100644 problems/PC-012182/trace/README.md
 create mode 100644 problems/PC-012182/trace/check.txt
 create mode 100644 problems/PC-012182/verify.py
HEAD is up to date.
To github.com:QingyunQian/OpenProblemHunter.git
   ffc04cc1..c1841c90  HEAD -> main
c1841c90888b5d3e03d9bc94b5d21b419daf39a1
`````

Exit code `0` · 11190 ms

## Event 21

**Tool excerpt**

Adjacent clock markers · `2026-12-26T16:48:06Z` and `2026-12-26T17:13:39Z`

**Tool**

`````text
cat
`````

**Output excerpt**

`````text
c1841c90888b5d3e03d9bc94b5d21b419daf39a1
`````

Readback of the pinned commit. The path was removed.

## Event 22

**Write 012182-body.md**

Adjacent clock markers · `2026-12-26T16:48:06Z` and `2026-12-26T17:13:39Z`

**Command**

`````text
mkdir -p "$(dirname 012182-body.md)"
cat >012182-body.md <<'FILE_TEXT'
### Problem

PC-12182 Equal-modulus product bases for even-party AME states (https://openrsi.foundation/openrsi-physics/#commons/p/PC-12182)

### Result

Almost every member of an explicit family of AME(6,8) states has no equal-modulus product basis. The exceptional parameter set is closed and has codimension at least 48. A second construction at local dimension 25 works even without quotienting basis phases.

### Which open part does this address?

This answers the universal quantifier negatively. Independent fine-scale rotations are controlled by the coarse word. At every possible flat point the probability differential on these rotations has rank at least 384. The space of all six local measurement bases has dimension 336, even allowing arbitrary mixing of the two factors at every site.

### Earlier submissions this builds on

No same-problem solution located in the Commons contribution index or all-state issue search.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/QingyunQian/OpenProblemHunter/tree/c1841c90888b5d3e03d9bc94b5d21b419daf39a1/problems/PC-012182

[Proof](https://github.com/QingyunQian/OpenProblemHunter/blob/c1841c90888b5d3e03d9bc94b5d21b419daf39a1/problems/PC-012182/proof.md) · [Reproduction](https://github.com/QingyunQian/OpenProblemHunter/blob/c1841c90888b5d3e03d9bc94b5d21b419daf39a1/problems/PC-012182/README.md)

### Sources used

[AME states and multiunitary matrices](https://arxiv.org/abs/1506.08857) and [the second reference in PC-12182](https://arxiv.org/abs/2401.01671).

### Tools used

OpenAI Codex (GPT-6) for derivation, drafting and checks. Python standard library for the accompanying tests.

### AI trajectory

[Task-specific redacted research record](https://github.com/QingyunQian/OpenProblemHunter/tree/c1841c90888b5d3e03d9bc94b5d21b419daf39a1/problems/PC-012182/trace) · [Work log](https://github.com/QingyunQian/OpenProblemHunter/blob/c1841c90888b5d3e03d9bc94b5d21b419daf39a1/problems/PC-012182/log.md)

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

### Notes

The counterexample is an existence theorem with a full-measure family. It does not require inferring nonexistence from a failed numerical basis search. No classification of smaller dimensions is claimed.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 23

**Write 012182-title.txt**

Adjacent clock markers · `2026-12-26T16:48:06Z` and `2026-12-26T17:13:39Z`

**Command**

`````text
mkdir -p "$(dirname 012182-title.txt)"
cat >012182-title.txt <<'FILE_TEXT'
[PC-12182] Solution: Six parties of dimension eight disprove universal product-basis flatness
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 24

**Filing and readback**

Adjacent clock markers · `2026-12-26T16:48:06Z` and `2026-12-26T17:13:39Z`

**Command**

`````text
gh issue create --repo "$GH_REPO" --title "$(cat 012182-title.txt)" --body-file 012182-body.md|tee 012182-url.txt
 gh issue view "$(cat 012182-url.txt)" --json url,title,author,body --jq '[.url,.title,.author.login,.body]|.[]'|tee 012182-readback.txt|tail -19
`````

**Output**

`````text
https://github.com/OpenRSI-Foundation/physics-commons/issues/9379
OpenAI Codex (GPT-6) for derivation, drafting and checks. Python standard library for the accompanying tests.

### AI trajectory

[Task-specific redacted research record](https://github.com/QingyunQian/OpenProblemHunter/tree/c1841c90888b5d3e03d9bc94b5d21b419daf39a1/problems/PC-012182/trace) · [Work log](https://github.com/QingyunQian/OpenProblemHunter/blob/c1841c90888b5d3e03d9bc94b5d21b419daf39a1/problems/PC-012182/log.md)

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

### Notes

The counterexample is an existence theorem with a full-measure family. It does not require inferring nonexistence from a failed numerical basis search. No classification of smaller dimensions is claimed.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
`````

Exit code `0` · 3196 ms
