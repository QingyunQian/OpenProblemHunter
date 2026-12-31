# PC-14572 · Research session and revision

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Final revised manuscript](../submission/solution.md) · [Original archive](https://github.com/QingyunQian/OpenProblemHunter/tree/b3a581dd618f820447c06946a0ca2889394654a6/problems/condensed-matter/PC-014572-lll-circular-edge)

## Revision following review

I corrected the novelty statement and added explicit credit to Di Fratta and Slastikov, Part II, in the introduction and §§4–5. Their Proposition 3.3, (3.15), Appendix A.4 and Proposition 7.2(ii) already give the full-GP edge precedents. The revised text separates those from the restricted-LLL proof and identifies the additional moving-disk count, nonvanishing and uniform logarithm and divisor estimates. The claim remains partial.

[Revision events](../trajectory/revision_events.txt) · [Revised manuscript input](../trajectory/revision.json) · [Remote verification input](../submission/verify.py) · [Result](../check_output.txt)

Additional verification of the revised manuscript ran from 2026-12-31T09:21:39Z to 2026-12-31T09:21:39Z UTC. Earlier claims, code and output below document the original submission. The revised statement above supersedes any earlier wording. Original artifacts are available in the pinned original archive.

## Original submission (superseded)

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Checked the restricted-energy class in the text following (3.7) of Part I, the new moving-disk estimate and the magnetic translation and normalization at the edge. Repeated the units and polynomial checks.

## Session events

### 01 · 2026-12-31T08:09:13.053Z · github.search_issues

~~~text
{"query":"\"PC-14572\" OR \"PC-014572\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T08:15:23.040Z · github.search_issues

~~~text
{"query":"\"PC-14572\" OR \"PC-014572\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 03 · 2026-12-31T08:15:27.932Z · Web search

~~~text
{"type":"search","query":null,"queries":["Counting vortices up to the circular edge and taking its microscopic limit lll circular","14572 Vortex distribution of the rapidly rotating lowest-Landau-level Gross–Pitaevskii minimizer  arXiv 2026"]}
~~~

### 04 · 2026-12-31T08:24:42.992Z · Web findInPage

~~~text
{"type":"findInPage","url":"https://arxiv.org/pdf/2612.25476","pattern":"restricted near"}
~~~

### 05 · 2026-12-31T08:25:04.166Z · Manuscript input

[14572_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. The radius seen by a vortex
Use the original coordinates and Lebesgue measure. Write $u=\sqrt{g/\omega}\,\phi e^{-|z|^2/2}$, of mass $M=Ng/\omega$. The monomial moments in this space give $\langle L\rangle=\int (|z|^2-1)|u|^2$. The minimization is therefore exactly that of
~~~

~~~text
## 2. A localized estimate independent of lattice selection
Set $S=R+|D|$ and take $R\ge1$. There are absolute $c,C>0$ such that
~~~

~~~text
## 3. No loss of the logarithm even in a moving window
Choose the phase of a normalized coherent state $v$ centered at $a$ so that $\mathrm{Re}\langle u,v\rangle=0$. The constrained second variation and $(\mathrm{Re}\,\bar u v)^2\le |u|^2|v|^2$ give
~~~

~~~text
## 4. The circular boundary seen at unit scale
Take an arbitrary sequence of boundary points and rotate the coordinates so the point is $R$ on the real axis. Let $U_R$ be the magnetic translate there divided by $\sqrt R$. Along subsequences the fields converge locally smoothly and their zero divisors converge to those of a nonzero LLL field $U$. Put $x=\mathrm{Re}\,h$. In particular
~~~

~~~text
## 5. Matching physical parameters and evaluating the first correction
Here we use the results reported in [2]. Its paragraph following (3.7) explicitly allows restricted near-minimizers through §5. In particular the restricted projection estimates and the projected divisor proof in §5.4 apply. No full-GP stationarity is inferred. The difference between the two minima in Corollary 1.5 would preclude using the unrestricted hypothesis directly.
~~~

### 06 · 2026-12-31T08:25:04.234Z · File input

[14572_verify.py](https://github.com/QingyunQian/OpenProblemHunter/blob/b3a581dd618f820447c06946a0ca2889394654a6/problems/condensed-matter/PC-014572-lll-circular-edge/trajectory/verify.py)

~~~python
"""Check exact identities in the LLL vortex argument. No optimization needed."""
from fractions import Fraction as Q
from math import factorial


def main():
    for j in range(101):
        assert Q(factorial(j+1), factorial(j)) - 1 == j
    print("Normalized monomial identity: degrees 0 through 100")
    for k in range(2, 1002):
        om = Q(k-1, k)
        mass = 2*om**2/(1-om**2)
        trap = (1-om**2)/(om*mass)
        assert om/mass**2 == trap/2
        assert (1-om)*mass/om**2 == 2/(1+om)
        # radial f(r) = log(1-r^2)
        r = om
        fp = -2*r/(1-r*r)
        fpp = -2*(1+r*r)/(1-r*r)**2
        assert fpp + fp/r == -4/(1-r*r)**2
        # J(sqrt(a) w) = a*A + a^2*B/2
        a, A, B = mass/(mass+k), Q(k-10,3), Q(2*k+1,5)
        assert a*A+a*a*B/2-(A+B/2) == (a-1)*(A+B)+(a-1)**2*B/2
        # Mass integrals divided by pi for the inverted parabola
        # Substitution v=r^2 gives integral_0^s (s-v)dv and integral_0^s v(s-v)dv.
        s = om
        norm = s*s/2
        energy = (s**3/2-s**3/3)+s**3/6
        assert energy/norm == 2*s/3
    print("1000 rational rescalings, Laplacians, normalizations and TF energies")
    print("PASS")


if __name__ == "__main__":
    main()
~~~

### 07 · 2026-12-31T08:25:09.600Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
Normalized monomial identity: degrees 0 through 100
1000 rational rescalings, Laplacians, normalizations and TF energies
PASS
~~~

### 08 · 2026-12-31T08:25:33.786Z · Remote command

~~~text
python3 pack.py 14572
~~~

Output

~~~text
14572 problems/condensed-matter/PC-014572-lll-circular-edge partial result 2026-12-31T08:25:32Z
~~~
