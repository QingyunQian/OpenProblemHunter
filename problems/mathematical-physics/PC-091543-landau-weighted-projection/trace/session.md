# PC-91543 · Original Codex research session excerpts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/15587) · [Original submission at this stage](https://github.com/QingyunQian/OpenProblemHunter/blob/f0bcf14c56cb8b0fa0a6c645a7d23d35846cb254/problems/mathematical-physics/PC-091543-landau-weighted-projection/submission/solution.md) · [Current manuscript](../submission/solution.md) · [Event data](session.jsonl) · [Run markers](../trajectory/)

## What the record contains

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

The first message on the bound precedes the derivation script. The input to derive.py records the split of the Gaussian exponent, the transverse integral, the choice of entropy parameter and the two parts of the cost of returning to the constraints. The following projection search and verify.py record the mixed tensor computation with the trace subtraction and rational rounding. The full argument for an arbitrary transverse offset, projection in both variables, the cutoff at infinity and the return from G to g comes in the manuscript input. The first saved script already contains candidate parameters. There is no separate saved derivation for every intermediate choice. The original input predates the referee’s reference to Feng and Wang.

## Session events

### 01 · 2026-12-31T02:32:18.701Z · github.search_issues

~~~text
{"query":"\"PC-91543\" OR \"PC-091543\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T02:32:27.272Z · Web search

~~~text
{"type":"search","query":null,"queries":["Coulomb Landau equation Carrapatoso explicit constant entropy dissipation lower bound weighted Fisher anisotropy entropy determinant 2026","\"PC-91543\" Landau Coulomb entropy constant 10^-10 Physics Commons","Landau equation entropy dissipation improved inequality weighted Fisher Coulomb control covariance eigenvalues 2026"]}
~~~

### 03 · 2026-12-31T02:32:32.452Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/1510.08704","pattern":"Proposition 2"}
~~~

### 04 · 2026-12-31T02:32:38.770Z · Remote command

~~~text
python3 show.py 91543
~~~

Output

~~~text
91543 An explicit entropy-dissipation constant for the Coulomb Landau equation: from 10^(-42) at best to 10^(-10) ['PC-91543', 'free', 'open', 0, 0, 0, '', []] []
~~~

### 05 · 2026-12-31T02:35:02.494Z · Assistant message

~~~text
新增的 PC-91543 要求证明一个至少为 \(10^{-10}\) 的下界。我已经推到超过 \(10^{-6}\)，正在检查能否达到题目列出的第三档 \(10^{-3}\)，尤其是密度可取零时的证明。
~~~

### 06 · 2026-12-31T02:35:22.682Z · File input

[91543_derive.py](../trajectory/derive.py)

~~~python
import sympy as s
b=s.Rational(3,8)
a=s.Rational(1,6)
c=s.Rational(5,3)*b*(s.Rational(3,2)/b)**s.Rational(2,5)
J=s.Rational(5,2)*s.gamma(s.Rational(5,2))/c**s.Rational(5,2)
Z=s.simplify(s.pi*s.sqrt(s.pi/a)*s.exp(b)*J)
T=s.exp(-2-3*(a+b))/Z
print(c,J,Z,s.simplify(T),T.evalf())
p=(s.sqrt(2/(9*s.sqrt(3)))+s.sqrt(2/(27*s.sqrt(3))))**2
print(p,p.evalf(),(T/(p+s.Rational(1,32))).evalf())
~~~

### 07 · 2026-12-31T02:35:37.614Z · Web search

~~~text
{"type":"search","query":null,"queries":["Coulomb Landau entropy dissipation centered covariance weighted projection tensor Villani Ji Desvillettes explicit constant 2026","\"Landau\" \"entropy dissipation\" lower bound temperature anisotropy Fisher information Villani covariance entropy constant 2026 \"Coulomb\" site:arxiv.org","site:github.com/openrsi-foundation/physics-commons \"Landau\" \"entropy\" \"Coulomb\" 91543"]}
~~~

### 08 · 2026-12-31T02:36:00.177Z · Remote command

~~~text
python derive.py 2>&1 | tee derive.txt
~~~

Output

~~~text
5*2**(4/5)/8 12*sqrt(10)*sqrt(pi)/25 24*sqrt(15)*pi**2*exp(3/8)/25 5*sqrt(15)*exp(-4)/(72*pi**2) 0.000499120565219826
(sqrt(2)*3**(1/4)/9 + 3**(1/4)*sqrt(6)/9)**2 0.319214894574704 0.00142416707906085
~~~

### 09 · 2026-12-31T02:37:53.941Z · File input

[91543_verify.py](../trajectory/verify.py)

~~~python
"""Check the projected tensor, the transverse integral and the final rational margins."""
import sympy as s
from fractions import Fraction as F
from math import factorial

def sym(x, y):
    return x*y.T + y*x.T

q = s.symbols('q:3')
U = [s.eye(6)[:, i]*q[i] for i in range(3)]
G = [s.Matrix(s.symbols(f'g{i}_0:6')) for i in range(3)]
B = s.Matrix(3, 3, lambda i,j: U[i].dot(G[j]))
mixed = 0
for i in range(3):
    for j in range(i):
        A = sym(U[i],G[j]) - sym(U[j],G[i])
        mixed += (A.T*A).trace()/2
formula = sum((sum(t*t for t in q)-q[i]**2)*G[i].dot(G[i]) for i in range(3))
formula += (B.T*B).trace()-B.trace()**2
assert s.expand(mixed - formula) == 0
print('General mixed Gram identity: exact')

b = s.Rational(3, 8)
a = s.Rational(1, 6)
c = 5*b/3*(s.Rational(3,2)/b)**s.Rational(2,5)
J = s.Rational(5,2)*s.gamma(s.Rational(5,2))/c**s.Rational(5,2)
Z = s.pi*s.sqrt(s.pi/a)*s.exp(b)*J
T = s.simplify(s.exp(-2-3*(a+b))/Z)
assert s.simplify(T-5*s.sqrt(15)*s.exp(-4)/(72*s.pi**2)) == 0
print('Line dispersion bound:', T, T.evalf(12))

# e < 2.72 by summing 0 through 6 and a geometric majorant from 7 on.
assert sum(F(1,factorial(j)) for j in range(7))+F(8,7*factorial(7)) < F(272,100)
assert F(387,100)**2 < 15 and F(173,100)**2 < 3
lo = 5*F(387,100)/(72*F(22,7)**2*F(272,100)**4)
assert lo > F(48,100000)
assert 2/(9*F(173,100)) < F(36,100)**2
assert 2/(27*F(173,100)) < F(208,1000)**2
hi = (F(36,100)+F(208,1000))**2 + F(1,32)
assert hi < F(36,100)
assert F(48,100000)/F(36,100) == F(1,750)
print('Rational checks: T > 0.00048 and I / (M5 ||residual||^2) < 0.36 for nonzero residual. Target 1/750 passed.')
~~~

### 10 · 2026-12-31T02:38:00.519Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
General mixed Gram identity: exact
Line dispersion bound: 5*sqrt(15)*exp(-4)/(72*pi**2) 0.000499120565220
Rational checks: T > 0.00048 and I / (M5 ||residual||^2) < 0.36 for nonzero residual. Target 1/750 passed.
~~~

### 11 · 2026-12-31T02:38:13.525Z · Assistant message

~~~text
PC-91543 已推到 \(C_*\ge 1/750\)，超过第三档 \(10^{-3}\)。远端已用符号运算核对关键恒等式，并用有理数复验常数。我会把投影、熵估计和弱导数三个环节分别写清楚，方便独立审查。
~~~

### 12 · 2026-12-31T02:38:19.258Z · github.search_issues

~~~text
{"query":"\"PC-91543\" OR \"PC-091543\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 13 · 2026-12-31T02:38:28.074Z · Command

~~~text
gh api 'search/issues?q=repo:OpenRSI-Foundation/physics-commons+91543+in:title,body,comments' -q '.items[]|[.number,.title]'
~~~

Output

~~~text
[5038,"[New problem] An explicit entropy-dissipation constant for the Coulomb Landau equation: from 10^(-42) at best to 10^(-10)"]
~~~

### 14 · 2026-12-31T02:39:04.040Z · Manuscript input

[91543_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. A mixed projection of the angular form
The cross product removes the added $v$ in the score difference, and likewise any $a+bv$. The kernel in the question gives
~~~

~~~text
## 2. An entropy bound that allows an arbitrary line offset
Fix a line $\ell$, choose coordinates $v=(z,y)$ along and transverse to its direction with origin unchanged, and write $\rho=|y-y_0|$ for distance to the line. For $k>0$ use the trial partition function
~~~

~~~text
## 3. Returning to the mass, momentum and energy constraints
With the score convention of the question we have
~~~

### 15 · 2026-12-31T02:39:13.711Z · Remote command

~~~text
python3 pack.py 91543
~~~

Output

~~~text
91543 problems/mathematical-physics/PC-091543-landau-weighted-projection full solution 2026-12-31T02:39:12Z
~~~

### 16 · 2026-12-31T02:39:40.768Z · github.search_issues

~~~text
{"query":"\"PC-91543\" OR \"PC-091543\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~
