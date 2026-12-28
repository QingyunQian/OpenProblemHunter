# PC-14969 · Original Codex session record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

A redacted export of the original Codex work on [PC-14969](https://openrsi.foundation/openrsi-physics/commons/p/PC-014969/). This task shared a session with other problems.

[Submitted proof](../proof.md) · [Original revision](https://github.com/QingyunQian/OpenProblemHunter/tree/49fef59e9c067276d48b872ee7083a9cb579948b/problems/PC-014969) · [Machine-readable export](session-export.jsonl) · [Work log](../log.md)

[Earlier research notes](README.md) · [Captured test output](check.txt)

## Where to look

The export includes the observation about the two controlled vectors, the exact primal and dual test code, the 228-case output and the draft that eliminates the auxiliary letters.

- [Event 04](#event-04) · The two controlled vectors
- [Event 09](#event-09) · Exact primal and dual code
- [Event 10](#event-10) · 228 rational tests
- [Event 12](#event-12) · Proof with the limiting construction

## Reading the export

The shared turn ran from `2026-12-26T14:24:07Z` to `2026-12-26T15:35:25Z`. The sequence numbers follow the displayed order of the retained items. 3 of the 24 records carry a time from a source identified below. For the others, the two UTC values are the preceding and following clock markers in that order, using the shared turn boundaries at the ends. The interface did not expose individual times for those items. These markers do not measure the start or duration of an individual action.

The task and assistant messages retain the original Chinese. The manuscript drafts are in English. The navigation, scope notes, timing labels and event headings were added for this export. Drafts record intermediate work and may contain errors later corrected in the [proof](../proof.md).

This is a problem-specific export. Personal setup, infrastructure, unrelated work, repeated housekeeping and third-party page bodies are omitted. Web actions retain the searches, addresses and find terms available in the session. For shared queries the matching rows are excerpted. Commands are displayed as inert text with the outer shell quoting decoded. No output in a command record means the tool returned no text. Whitespace in the reader view may be normalized. The JSONL preserves the corresponding fields separately.

Clock readings marked CST came from a UTC+08 environment. Git time refers to the commit in the command output. The short commands `rr` and `ra`, where present, invoked the remote runner.

## Clock markers

| Event | UTC | Source |
| --- | --- | --- |
| [13](#event-13) | 2026-12-26T14:31:05Z | date output in the shared turn, UTC+08 |
| [19](#event-19) | 2026-12-26T14:32:03Z | date output in the shared turn, UTC+08 |
| [20](#event-20) | 2026-12-26T14:32:18Z | Git committer timestamp for 49fef59e9c067276d48b872ee7083a9cb579948b |

## Event 01

**User request excerpt**

Adjacent clock markers · `2026-12-26T14:24:07Z` and `2026-12-26T14:31:05Z`

**Text**

`````text
继续优先攻克无人解答的Quantum相关问题，保证质量，冲击Grade A，核验后直接投稿
`````

## Event 02

**Issue search excerpt**

Adjacent clock markers · `2026-12-26T14:24:07Z` and `2026-12-26T14:31:05Z`

**Command excerpt**

`````text
gh api graphql
`````

**Output excerpt**

`````text
p14969 0 []
`````

## Event 03

**Search**

Adjacent clock markers · `2026-12-26T14:24:07Z` and `2026-12-26T14:31:05Z`

**Action**

`````text
{
  "queries": [
    "convergence degree one Eve block NPA conditional entropy Gauss Radau commuting operator 2601.14373  convergence BFF entropy hierarchy 2026",
    "block NPA hierarchy convergence Eve degree 1 BFF 2026 Bell entropy commuting algebra Tomita eavesdropper dimension Brown Fawzi"
  ],
  "query": null,
  "type": "search"
}
`````

**Display**

`````text
convergence degree one Eve block NPA conditional entropy Gauss Radau commuting operator 2601.14373  convergence BFF entropy hierarchy 2026 ...
`````

## Event 04

**Assistant message**

Adjacent clock markers · `2026-12-26T14:24:07Z` and `2026-12-26T14:31:05Z`

**Text**

`````text
PC-14969 有一条很有希望的完整证明路线，可以只保留目标函数实际控制的两个向量，避开辅助算符范数可能发散的问题。
`````

## Event 05

**Find in source**

Adjacent clock markers · `2026-12-26T14:24:07Z` and `2026-12-26T14:31:05Z`

**Action**

`````text
{
  "pattern": "convergence",
  "type": "findInPage",
  "url": "https://arxiv.org/pdf/2601.14373"
}
`````

**Display**

`````text
'convergence' in https://arxiv.org/pdf/2601.14373
`````

## Event 06

**Search**

Adjacent clock markers · `2026-12-26T14:24:07Z` and `2026-12-26T14:31:05Z`

**Action**

`````text
{
  "queries": [
    "\"degree one\" block SDP hierarchy Brown Fawzi Fawzi conditional entropy convergence Eve 2026 operator degree one NPA arxiv",
    "\"block SDP\" hierarchy Eve convergence lower bounds on entropy Brown 2026 arxiv Eve operators level fixed",
    "arxiv Brown Fawzi Fawzi device independent lower bounds conditional entropy von Neumann algebras integral t Kosaki commuting infinite dimension"
  ],
  "query": null,
  "type": "search"
}
`````

**Display**

`````text
"degree one" block SDP hierarchy Brown Fawzi Fawzi conditional entropy convergence Eve 2026 operator degree one NPA arxiv ...
`````

## Event 07

**Find in source**

Adjacent clock markers · `2026-12-26T14:24:07Z` and `2026-12-26T14:31:05Z`

**Action**

`````text
{
  "pattern": "von Neumann algebras",
  "type": "findInPage",
  "url": "https://arxiv.org/pdf/2106.13692"
}
`````

**Display**

`````text
'von Neumann algebras' in https://arxiv.org/pdf/2106.13692
`````

## Event 08

**Search**

Adjacent clock markers · `2026-12-26T14:24:07Z` and `2026-12-26T14:31:05Z`

**Action**

`````text
{
  "queries": [
    "\"block hierarchy\" \"Eve\" device independent entropy \"convergence\" arXiv December 2026 first level quadrature without Eve operators",
    "\"Gauss-Radau\" \"Eve\" removal variables von Neumann entropy device independent \"commutant\" 2026 arxiv new NPA hierarchy two party",
    "\"Towards Device-Independent Quantum Key Distribution with Photonic Devices\" first level Eve convergence conjecture block hierarchy proof"
  ],
  "query": null,
  "type": "search"
}
`````

**Display**

`````text
"block hierarchy" "Eve" device independent entropy "convergence" arXiv December 2026 first level quadrature without Eve operators ...
`````

## Event 09

**Write verify.py**

Adjacent clock markers · `2026-12-26T14:24:07Z` and `2026-12-26T14:31:05Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-014969/verify.py)"
cat >prep/problems/PC-014969/verify.py <<'FILE_TEXT'
"""Rational regression tests for the pair elimination. Standard library only."""
from fractions import Fraction as F
from random import Random

def norm(v):
    return sum(x*x for x in v)

def dist2(v, columns):
    # Exact squared distance to the range. No invertibility hypothesis.
    q=[]
    def subtract(z):
        for u in q:
            a=sum(i*j for i,j in zip(u,z))/norm(u)
            z=[i-a*j for i,j in zip(z,u)]
        return z
    for c in columns:
        r=subtract(c)
        if norm(r):
            q.append(r)
    return norm(subtract(v))

def unit(n,i):
    return [F(j==i) for j in range(n)]

def check(x):
    if not x:
        raise ArithmeticError("primal/dual mismatch")

def run(d,e,v,s):
    # v is a vector on C^d tensor C^e with rational real coordinates.
    # The projection keeps the first s rows. Real data imply real optima.
    u=v[:s*e]+[F(0)]*((d-s)*e)
    p=norm(u)
    lhs=[]
    for j in range(e):
        for k in range(e):
            # (Zu,Z^*v) for a right factor matrix unit |j><k|.
            lhs.append(([u[i*e+k]*a for i in range(d) for a in unit(e,j)],
                        [v[i*e+j]*a for i in range(d) for a in unit(e,k)]))
    rhs=[]
    for i in range(d):
        for h in range(d):
            # (A^*v,Au) for a left factor matrix unit |i><h|.
            rhs.append(([a*v[i*e+j] for a in unit(d,h) for j in range(e)],
                        [a*u[h*e+j] for a in unit(d,i) for j in range(e)]))
    for b in [F(1,10),F(1,2),F(3,4),F(99,100)]:
        t=b*b/(1+b*b)
        z=[F(0)]*(d*e)
        a=dist2([-x/(1-t) for x in u]+z,[x+[b*w for w in y] for x,y in lhs])
        h=p-p/(1-t)+(1-t)*a
        g=p-dist2(u+z,[x+[w/b for w in y] for x,y in rhs])/(1-t)
        check(h==g and 0<=h<=t*(norm(v)-p))

if __name__=='__main__':
    rng=Random(14969)
    count=0
    for d,e in ((2,2),(2,3),(3,2),(3,3),(4,2)):
        for v in (unit(d*e,0),[F(1)]*(d*e),[F(rng.randrange(-4,5)) for _ in range(d*e)]):
            for s in range(d+1):
                run(d,e,v,s)
                count+=4
    print("exact primal and dual values agree:",count)
    print("zero, identity and intermediate projectors included")
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 10

**Remote verifier run**

Adjacent clock markers · `2026-12-26T14:24:07Z` and `2026-12-26T14:31:05Z`

**Command**

`````text
cd prep/problems/PC-014969;mkdir -p trace;cat verify.py|rr 'mkdir -p ten/p14969;cd ten/p14969;cat >verify.py;export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1;nice -n 16 python3 -B verify.py' | tee trace/check.txt
`````

**Output**

`````text
exact primal and dual values agree: 228
zero, identity and intermediate projectors included
`````

Exit code `0` · 2877 ms

## Event 11

**Assistant message**

Adjacent clock markers · `2026-12-26T14:24:07Z` and `2026-12-26T14:31:05Z`

**Text**

`````text
PC-14969 的证明已经覆盖题目要求的两个极限，还能证明两个层级同时增大时也收敛。228 组有理数测试中，原变分问题与消去辅助算符后的结果完全一致。接下来我会把无限维证明和有限维核验分开整理。
`````

## Event 12

**Write proof.md**

Adjacent clock markers · `2026-12-26T14:24:07Z` and `2026-12-26T14:31:05Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-014969/proof.md)"
cat >prep/problems/PC-014969/proof.md <<'FILE_TEXT'
# Degree one in the auxiliary letters suffices

Qingyun Qian · [PC-14969](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14969)

**Theorem.** For the commuting model, the block moment matrices and the objective in the question, the answer is yes. More strongly, $\gamma_{m,\ell}$ converges to the commuting conditional-entropy infimum along **every** sequence on which both indices go to infinity. At fixed $m$ the limit as $\ell\to\infty$ is exactly the commuting quadrature infimum with bounded auxiliary operators. No bound on the norms of a minimizing sequence of these operators is needed.

This treats the extra degree restriction conjectured after Proposition 1 of [arXiv:2601.14373, Appendix B](https://arxiv.org/pdf/2601.14373#page=17). Use the full word identities specified in the question, including shared Alice–Bob moments across blocks. Truncating the Alice–Bob words permanently or dropping their consistency is outside the theorem.

## 1. A single node

Inner products are linear in their second argument. Fix a commuting realization of Alice and Bob with unit vector $v$ and let $M$ be their generated von Neumann algebra. We may take Eve's algebra to be $M'$. Enlarging her algebra decreases the variational infimum at each node and can only decrease the conditional entropy. The latter also follows by taking the quadrature limit for a fixed representation. We may work on $\overline{Mv}$, where $v$ is cyclic for $M$. Indeed the projection onto this space commutes with $M$. Compressing Eve's operators to it preserves the linear terms and can only reduce the two positive squared norms below. Conversely, compressed commutant operators extend by zero. This explains why the cyclic restriction preserves the optimum even if the starting representation has multiplicity.

For a key projector $P$, put $u=Pv$, $p=\|u\|^2$, and for $0<t<1$ set
\[
 h_t=p+\inf_{Z\in M'}\{2\operatorname{Re}\langle v,Zu\rangle
             +(1-t)\|Zu\|^2+t\|Z^*v\|^2\}.
\]
The contribution per unit quadrature weight is $h_t/(t\ln 2)$, including the share $p$ of the constant. We prove the exact dual identity
\[
 h_t=\sup_{A\in\mathcal A}\left\{p-
    \frac{\|u-A^*v\|^2}{1-t}-\frac{\|Au\|^2}{t}\right\},                \tag{1}
\]
where $\mathcal A$ is the unital complex polynomial algebra of Alice and Bob. Coefficients in $\mathbb Q+i\mathbb Q$ already suffice by continuity.

### Two-vector lemma

In the real Hilbert space underlying $\mathcal H\oplus\mathcal H$ introduce the closed real subspace
\[
 D=\{(\xi,\eta):\langle v,A\xi\rangle=\langle\eta,Au\rangle
                               \text{ for every }A\in\mathcal A\}.
\]
The equalities extend to $M$ by weak operator density. Every pair $(Zu,Z^*v)$ belongs to $D$. Conversely, let $(\xi,\eta)\in D$, and let $e$ project onto $\overline{Mu}$. Then $(\xi,e\eta)$ is a norm limit of such pairs.

To prove this, start the operator $T$ on $Mu+(1-e)\mathcal H$ by $T(Au+w)=A\xi$ for $w\perp Mu$. If $Au=0$, then $\langle B^*v,A\xi\rangle=\langle\eta,BAu\rangle=0$ for every $B\in M$, so $A\xi=0$ by cyclicity of $v$. Also $T^*B^*v=eB^*\eta$ by the same calculation and $e\in M'$. Thus $T$ is densely defined and closable. Its domain is invariant under every unitary of $M$ and it intertwines each of them. Its closure $S$ therefore commutes with these unitaries on the invariant domain. The bounded operators $Z_n=S\mathbf1_{[0,n]}(|S|)$ belong to $M'$ by the polar decomposition and spectral calculus. Now $Z_n u\to Su=\xi$ and $Z_n^*v=\mathbf1_{[0,n]}(|S|)S^*v\to e\eta$. This proves the lemma. It also handles $u=0$.

On $D$, $\langle v,\xi\rangle=\langle\eta,u\rangle$ need not equal $\langle u,\xi\rangle$ for arbitrary pairs until the $P$ relation is used. Taking $A=I-P$ gives $\langle v-u,\xi\rangle=0$. Thus the linear term can be written using $u$. Replacing $\eta$ by $e\eta$ cannot increase the objective, so the lemma proves that minimizing over $D$ gives exactly $h_t$.

### Orthogonal projection

Add the real constraint multiplier
$-2\operatorname{Re}(\langle v,A\xi\rangle-\langle\eta,Au\rangle)$
to $p+2\operatorname{Re}\langle u,\xi\rangle+(1-t)\|\xi\|^2+t\|\eta\|^2$.
Unconstrained minimization by two squares gives the right side of (1) for that $A$. For equality, the real orthogonal complement of $D$ is the closed real span of $(A^*v,-Au)$. Indeed the real relations also give the imaginary ones by replacing $A$ with $iA$. These pairs already form a real linear space. In the weighted norm with weights $(1-t,t)$ the gradient at the constrained minimizer, written in the original inner product and divided by two, is
$(u+(1-t)\xi,t\eta)\in D^\perp$. Approximating it by the displayed pairs brings the two square errors to zero. This proves (1) without an infinite-dimensional SDP duality assumption.

The test $A=tP$ gives zero. The primal trial $Z=-I$ gives $h_t\le t(1-p)$. Hence $0\le h_t/t\le1-p$. In particular both ends of the quadrature interval are harmless.

## 2. Why the finite block already bounds each test

Realize a finite positive moment block as Gram vectors and denote a word's vector by brackets. Write $v=[1],\ u=[P],\ \xi=[PZ],\ \eta=[Z^*]$. These symbols refer only to vectors at this stage. The node objective including $p$ is exactly the quadratic expression in the preceding paragraph, since $P^2=P$ and $P$ commutes with $Z$. For any Alice–Bob polynomial of degree at most $\ell-1$, word consistency gives
\[
 \langle [A^*],\xi\rangle=\langle\eta,[AP]\rangle .
\]
Both represent the moment of $APZ$. The multiplier argument therefore works **at finite level**, giving the lower bound
\[
 d_t(A)=p-\frac{\|[P]-[A^*]\|^2}{1-t}-\frac{\|[AP]\|^2}{t}.
\]
Only the common Alice–Bob submatrix occurs on the right. For $\ell\ge2$ the zero lower bound also holds by $A=tP$. Each outcome and node may choose its own test. In particular no compactness of the moments containing $Z$ or $Z^*$ is being asserted.

## 3. Taking the limits

For any sequence of near-optimal feasible points with $\ell\to\infty$, extract a subsequence of the common Alice–Bob submatrices converging entrywise on every finite set of words. Their entries have modulus at most one since prefixing a word by a projector cannot increase its Gram norm, by the orthogonal resolution of the identity. In the limiting Gram space, prefixing defines bounded projections by this contraction estimate. The word identities give Alice–Bob commutation, completeness and the prescribed correlation $P(a,b|x,y)$, and the empty word is cyclic. The construction still works if the prescribed probabilities have zeros.

At fixed $m$, use this extraction along a liminf sequence. For each retained node and outcome, take any fixed polynomial test and pass the lower bound to the limit. Taking suprema separately and using (1) bounds the liminf below by the quadrature value of this limiting realization. In the other direction any commuting realization with its bounded auxiliaries gives feasible blocks by restriction. This proves the fixed-$m$ assertion, even when the auxiliary infimum is approached only in a limit.

For clarity about the entropy convention, for one realization let $\rho_a(Z)=\langle P_a v,ZP_a v\rangle$ and $\sigma(Z)=\langle v,Zv\rangle$ on $M'$. Then $\rho_a\le\sigma$, and the classical-quantum conditional entropy in bits is $-\sum_a D(\rho_a\Vert\sigma)$. The variational integral of [Brown, Fawzi and Fawzi, Proposition 3.5 and Eq. (39)](https://arxiv.org/pdf/2106.13692#page=15) gives
\[
 H(A_1|E)=\int_0^1\sum_a \frac{h_{t,a}}{t\ln 2}\,dt.                  \tag{2}
\]
In this formula each outcome uses its own $P_a$. The integral identity also follows by their homogeneous functional calculus integrating $y(x-y)/(y+t(x-y))$ from zero to one to obtain $y\log(x/y)$. Domination removes the singular support case, and the scalar integrand has constant sign in $t$ for a given pair $(x,y)$, with positive part bounded after integration by $x$. Zero functionals contribute zero.

The positive Gauss–Radau measures with the endpoint term omitted converge weakly to Lebesgue measure. This follows from increasing polynomial exactness, uniform approximation on $[0,1]$ and the omitted mass $1/m^2$ [Brown et al., Theorem 3.8](https://arxiv.org/pdf/2106.13692). For any fixed realization $h_t$ is concave as an infimum of affine functions, hence continuous in the interior. Its quotient by $t$ is bounded as above. The quadratures thus converge to (2) for that realization, by cutting off small endpoint neighborhoods. Restricting the realization to each SDP and then taking the infimum over realizations proves the joint limsup bound.

For the reverse bound, extract Alice–Bob moments along a joint liminf sequence as before. On a compact interior interval choose finitely many rational-coefficient polynomial tests per outcome. The maximum of zero and their $d_t(A)/(t\ln2)$ converges uniformly there as the common moments converge. Multiply by a continuous cutoff between zero and one supported on that interval. Section 2 makes this a lower bound on the corresponding integrand at **all** retained nodes, including those outside the interval where the test is set to zero. Weak convergence now gives the integral of this finite maximum with the cutoff as a lower bound on the liminf. Increase the test sets to exhaust the countable family and the cutoffs to one in the interior. Monotone convergence and (1) give (2) for the extracted realization, at least the true infimum. This proves joint convergence, as well as the requested iterated limit by choosing arbitrarily accurate inner levels for each $m$.

Only degree one in each auxiliary letter on the Gram-vector side was used. The proof does not imply a finite stopping level or a dimension bound for a realizing strategy.
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 13

**Clock reading**

`2026-12-26T14:31:05Z` · date output in the shared turn, UTC+08

**Command excerpt**

`````text
date
`````

**Output**

`````text
Sat Dec 26 22:31:05 CST 2026
`````

## Event 14

**Issue search excerpt**

Adjacent clock markers · `2026-12-26T14:31:05Z` and `2026-12-26T14:32:03Z`

**Command excerpt**

`````text
gh api graphql
`````

**Output excerpt**

`````text
p14969 0 []
`````

## Event 15

**Tool excerpt**

Adjacent clock markers · `2026-12-26T14:31:05Z` and `2026-12-26T14:32:03Z`

**Tool**

`````text
python3
`````

**Output excerpt**

`````text
Convergence of the device-independent entropy hierarchy at Eve word degree one
expert False open
`````

Official problem title and status read from the catalogue. Setup and file locations removed.

## Event 16

**Write README.md**

Adjacent clock markers · `2026-12-26T14:31:05Z` and `2026-12-26T14:32:03Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-014969/README.md)"
cat >prep/problems/PC-014969/README.md <<'FILE_TEXT'
# PC-14969 · Joint convergence of the block entropy hierarchy at Eve word degree one

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14969) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Yes. With the shared Alice–Bob moments and word identities in the question, degree one in Eve's letters on the Gram-vector side suffices. The hierarchy converges along every sequence with both $m,\ell\to\infty$. At each fixed $m$ I also obtain the exact commuting quadrature infimum as $\ell\to\infty$.

Whole question. The central step eliminates each auxiliary operator by a supremum over Alice–Bob polynomials. A densely defined operator and its bounded spectral truncations prove exactness in the cyclic representation. Finite moment blocks already majorize every fixed polynomial test. A compactness argument using only Alice–Bob moments then handles changing quadrature nodes.

## Reproduction

Run `python3 -B verify.py` with Python 3.9 or newer. The script compares exact weighted least-squares distances over left and right matrix units in 228 rational cases, including multiplicity, rank deficiency and zero subfunctionals. It also tests the node bounds. See [captured output](trace/check.txt). The general argument is analytic.

This proof concerns commuting realizations and the exact constraints in the statement. It gives neither a uniform finite stopping level nor a finite-dimensional realization theorem.

## Sources

- [Towards Device-Independent Quantum Key Distribution with Photonic Devices](https://arxiv.org/pdf/2601.14373#page=17), conjecture following Appendix B, Proposition 1.
- [Brown, Fawzi and Fawzi](https://arxiv.org/pdf/2106.13692), Proposition 3.5, Eq. (39), Theorems 3.8 and 3.11.
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 17

**Write log.md**

Adjacent clock markers · `2026-12-26T14:31:05Z` and `2026-12-26T14:32:03Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-014969/log.md)"
cat >prep/problems/PC-014969/log.md <<'FILE_TEXT'
# Work log for PC-14969

26 December 2026, UTC+8. Times are approximate.

- 22:26–22:27. Checked PC-14969 against the contribution index, issue search and the conjecture after Proposition 1. Distinguished the unrestricted sparse hierarchy from the degree-one question.
- 22:27–22:29. Developed a two-vector reconstruction. Bounding all auxiliary moments from the objective would leave the component outside the key projector uncontrolled. Used the projected vector and the adjoint on the cyclic vector instead.
- 22:29–22:31. Tested exact elimination, derived the polynomial lower bound at finite levels and added a compact-interval argument for joint limits. Consulted the von Neumann algebra variational formula to align the two weights and the entropy convention.
- 22:31–22:33. Rechecked the issue index and prepared a clean replay.

See the [research record](trace/README.md) and [checks](trace/check.txt).
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 18

**Write README.md**

Adjacent clock markers · `2026-12-26T14:31:05Z` and `2026-12-26T14:32:03Z`

**Command**

`````text
mkdir -p "$(dirname prep/problems/PC-014969/trace/README.md)"
cat >prep/problems/PC-014969/trace/README.md <<'FILE_TEXT'
# Selected research record · PC-14969

Task excerpt (other topics and account details omitted)

> 另外继续优先攻克无人解答的Quantum相关问题，保证质量，冲击Grade A，核验后直接投稿

The [work log](../log.md) groups the research steps by time. The [test program](../verify.py) and [captured results](check.txt) are supplementary. This record is a task-specific selection. It omits unrelated discussions and is not a full transcript.

The initial search covered “degree one Eve block NPA conditional entropy” and “Gauss-Radau commutant”. One useful diagnostic was that the objective controls only the projected auxiliary vector, leaving the orthogonal component unbounded. The [rational tests](../verify.py) use different column spaces for the two variational problems.

The searches included the official problem page, the all-state submission index for PC-14969 and the sources below.

- [Towards Device-Independent Quantum Key Distribution with Photonic Devices](https://arxiv.org/pdf/2601.14373#page=17), conjecture following Appendix B, Proposition 1.
- [Brown, Fawzi and Fawzi](https://arxiv.org/pdf/2106.13692), Proposition 3.5, Eq. (39), Theorems 3.8 and 3.11.
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 19

**Command and response**

`2026-12-26T14:32:03Z` · date output in the shared turn, UTC+08

**Command**

`````text
cd prep;git fetch -q origin main;git merge --ff-only --quiet origin/main;git add -- problems/PC-014969;git diff --cached --check;git diff --cached --stat;git archive $(git write-tree) problems/PC-014969|rr 'set -eo pipefail; mkdir -p ten; d=$(mktemp -d ten/replay-XXXXXX);cd "$d";tar xf -;cd problems/PC-014969; OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 nice -n 15 python3 -OB verify.py|diff -u trace/check.txt -;echo VERIFIED;date'
`````

**Output**

`````text
 problems/PC-014969/README.md       | 20 ++++++++++
 problems/PC-014969/log.md          | 10 +++++
 problems/PC-014969/proof.md        | 76 ++++++++++++++++++++++++++++++++++++++
 problems/PC-014969/trace/README.md | 14 +++++++
 problems/PC-014969/trace/check.txt |  2 +
 problems/PC-014969/verify.py       | 63 +++++++++++++++++++++++++++++++
 6 files changed, 185 insertions(+)
VERIFIED
Sat Dec 26 22:32:03 CST 2026
`````

Exit code `0` · 6729 ms

## Event 20

**Commit and push**

`2026-12-26T14:32:18Z` · Git committer timestamp for 49fef59e9c067276d48b872ee7083a9cb579948b

**Command**

`````text
cd prep
git commit -m "PC-14969: eliminate the auxiliary letters and prove joint convergence" -- problems/PC-014969
for t in 1 2 3 4;do
git fetch -q origin main
git rebase origin/main
if git push origin HEAD:refs/heads/main; then git rev-parse HEAD|tee ../014969.pin;break;fi;done
test -s ../014969.pin
`````

**Output**

`````text
[detached HEAD 49fef59e] PC-14969: eliminate the auxiliary letters and prove joint convergence
 6 files changed, 185 insertions(+)
 create mode 100644 problems/PC-014969/README.md
 create mode 100644 problems/PC-014969/log.md
 create mode 100644 problems/PC-014969/proof.md
 create mode 100644 problems/PC-014969/trace/README.md
 create mode 100644 problems/PC-014969/trace/check.txt
 create mode 100644 problems/PC-014969/verify.py
HEAD is up to date.
To github.com:QingyunQian/OpenProblemHunter.git
   3f370047..49fef59e  HEAD -> main
49fef59e9c067276d48b872ee7083a9cb579948b
`````

Exit code `0` · 7436 ms

## Event 21

**Tool excerpt**

Adjacent clock markers · `2026-12-26T14:32:18Z` and `2026-12-26T15:35:25Z`

**Tool**

`````text
cat
`````

**Output excerpt**

`````text
49fef59e9c067276d48b872ee7083a9cb579948b
`````

Readback of the pinned commit. The path was removed.

## Event 22

**Write 014969-body.md**

Adjacent clock markers · `2026-12-26T14:32:18Z` and `2026-12-26T15:35:25Z`

**Command**

`````text
mkdir -p "$(dirname 014969-body.md)"
cat >014969-body.md <<'FILE_TEXT'
### Problem

PC-14969 Convergence of the device-independent entropy hierarchy at Eve word degree one (https://openrsi.foundation/openrsi-physics/#commons/p/PC-14969)

### Result

Yes. With the shared Alice–Bob moments and word identities in the question, degree one in Eve's letters on the Gram-vector side suffices. The hierarchy converges along every sequence with both $m,\ell\to\infty$. At each fixed $m$ I also obtain the exact commuting quadrature infimum as $\ell\to\infty$.

### Which open part does this address?

Whole question. The central step eliminates each auxiliary operator by a supremum over Alice–Bob polynomials. A densely defined operator and its bounded spectral truncations prove exactness in the cyclic representation. Finite moment blocks already majorize every fixed polynomial test. A compactness argument using only Alice–Bob moments then handles changing quadrature nodes.

### Earlier submissions this builds on

No same-problem solution located in the Commons contribution index or all-state issue search.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/QingyunQian/OpenProblemHunter/tree/49fef59e9c067276d48b872ee7083a9cb579948b/problems/PC-014969

[Proof](https://github.com/QingyunQian/OpenProblemHunter/blob/49fef59e9c067276d48b872ee7083a9cb579948b/problems/PC-014969/proof.md) · [Reproduction](https://github.com/QingyunQian/OpenProblemHunter/blob/49fef59e9c067276d48b872ee7083a9cb579948b/problems/PC-014969/README.md)

### Sources used

- [Towards Device-Independent Quantum Key Distribution with Photonic Devices](https://arxiv.org/pdf/2601.14373#page=17), conjecture following Appendix B, Proposition 1.
- [Brown, Fawzi and Fawzi](https://arxiv.org/pdf/2106.13692), Proposition 3.5, Eq. (39), Theorems 3.8 and 3.11.

### Tools used

OpenAI Codex (GPT-6) for derivation, drafting and checks. Python standard library for the accompanying tests.

### AI trajectory

[Task-specific redacted research record](https://github.com/QingyunQian/OpenProblemHunter/tree/49fef59e9c067276d48b872ee7083a9cb579948b/problems/PC-014969/trace) · [Work log](https://github.com/QingyunQian/OpenProblemHunter/blob/49fef59e9c067276d48b872ee7083a9cb579948b/problems/PC-014969/log.md)

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

### Notes

This proof concerns commuting realizations and the exact constraints in the statement. It gives neither a uniform finite stopping level nor a finite-dimensional realization theorem.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 23

**Write 014969-title.txt**

Adjacent clock markers · `2026-12-26T14:32:18Z` and `2026-12-26T15:35:25Z`

**Command**

`````text
mkdir -p "$(dirname 014969-title.txt)"
cat >014969-title.txt <<'FILE_TEXT'
[PC-14969] Solution: Joint convergence of the block entropy hierarchy at Eve word degree one
FILE_TEXT
`````

**Output**

_No text returned._

Exit code `0` · 0 ms

## Event 24

**Filing and readback**

Adjacent clock markers · `2026-12-26T14:32:18Z` and `2026-12-26T15:35:25Z`

**Command**

`````text
gh issue create --repo "$GH_REPO" --title "$(cat 014969-title.txt)" --body-file 014969-body.md|tee 014969-url.txt
gh issue view "$(cat 014969-url.txt)" --json number,title,author,body,url,labels|rr 'cat >014969-published.json;python3 -B - <<'"'"'PY'"'"'
import json
z=json.load(open("014969-published.json"));print(z["url"],z["title"],z["author"]["login"],z["body"].split("### Contributors")[1].split("###")[0],z["labels"])
assert z["body"].strip()==open("014969-body.md").read().strip()
PY'
`````

**Output**

`````text
https://github.com/OpenRSI-Foundation/physics-commons/issues/9176
https://github.com/OpenRSI-Foundation/physics-commons/issues/9176 [PC-14969] Solution: Joint convergence of the block entropy hierarchy at Eve word degree one QingyunQian

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

 []
`````

Exit code `0` · 2448 ms
