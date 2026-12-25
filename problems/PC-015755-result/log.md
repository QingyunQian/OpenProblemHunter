# PC-15755 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T14:25:14.762937+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Free-flight tail of a periodic Lorentz gas whose maximal horizons are incipient but not principal",
  "number": 15755,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-15755",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T14:54:52.278174+00:00 · Literature search and source review

```text
{
  "query": "Maximal incipient horizons outside codimension one and the Lorentz flight tail",
  "opened": [
    "https://arxiv.org/abs/1402.7010",
    "https://arxiv.org/pdf/1210.2231"
  ],
  "finding": "Dettmann poses the question. Nandori, Szasz and Varju prove the principal case. Use an independent Fourier argument for finite reduction and prove the two-sided estimate using lattice bands."
}
```

### 2026-12-25T14:54:52.287718+00:00 · Research note

Let m be maximal dimension and p its codimension. A smooth bump on the swept segment detects a bounded dual vector unless the segment hits every fixed ball. Iterate only until m dimensions. The transverse endpoints at scale h cost t^(-p) h^(2p). A visible contact ball has scale h^(1/2), so the dyadic crossover is m-1 = 4p. Prove the matching band count by a second moment on primitive covectors. Check the failure of universality for zero curvature by building a periodic example with extra disjoint blockers away from the desired plane.

### 2026-12-25T14:55:01.787960+00:00 · Write exploratory program

```text
from fractions import Fraction as F
for p in [1,2,3]:
 for a in [2,4]:
  for m in [2,2*a*p+1,2*a*p+2]:
   z=m-1
   # use h=2^(-a*j), t=2^(z*k)
   for k in (2,6,18):
    costs=[F(1,2**(2*p*a*j+max(0,z*(k-j)))) for j in range(2*k+1)]
    pred=F(k if z==2*p*a else 1,2**(min(2*p*a,z)*k))
    assert 1<=sum(costs)/pred<=4
   print(p,a,m,float(sum(costs)/pred))
```

### 2026-12-25T14:55:01.850189+00:00 · python3 -IB (source in preceding entry)

```text
{
  "status": 0,
  "stdout": "1 2 2 1.1428571428571428\n1 2 5 1.0592592592592593\n1 2 6 2.0666628519694012\n1 4 2 1.0078740157480315\n1 4 9 1.0557734204793028\n1 4 10 2.0039177539301853\n2 2 2 1.0078740157480315\n2 2 9 1.0557734204793028\n2 2 10 2.0039177539301853\n2 4 2 1.000030518509476\n2 4 17 1.0555564032789944\n2 4 18 2.000011444324631\n3 2 2 1.0004885197850513\n3 2 13 1.0555691222357888\n3 2 14 2.0002403855469346\n3 4 2 1.0000001192093038\n3 4 25 1.055555558866925\n3 4 26 1.9999962449073827\n",
  "stderr": ""
}
```

### 2026-12-25T14:57:07.714650+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T14:57:07.904152+00:00 · python3 -IB check.py

```text
p,a,m 1 2 2 scaled sums 1.141667 1.142857 1.142857
p,a,m 1 2 4 scaled sums 1.766667 1.985417 1.999996
p,a,m 1 2 5 scaled sums 1.533333 1.177778 1.059259
p,a,m 1 2 6 scaled sums 1.816667 2.051042 2.066663
p,a,m 1 4 2 scaled sums 1.007874 1.007874 1.007874
p,a,m 1 4 8 scaled sums 1.75098 1.984436 1.999996
p,a,m 1 4 9 scaled sums 1.501961 1.16732 1.055773
p,a,m 1 4 10 scaled sums 1.753922 1.988297 2.003918
p,a,m 1 6 2 scaled sums 1.000489 1.000489 1.000489
p,a,m 1 6 12 scaled sums 1.750061 1.984379 1.999996
p,a,m 1 6 13 scaled sums 1.500122 1.166707 1.055569
p,a,m 1 6 14 scaled sums 1.750244 1.984619 2.00024
p,a,m 2 2 2 scaled sums 1.007874 1.007874 1.007874
p,a,m 2 2 8 scaled sums 1.75098 1.984436 1.999996
p,a,m 2 2 9 scaled sums 1.501961 1.16732 1.055773
p,a,m 2 2 10 scaled sums 1.753922 1.988297 2.003918
p,a,m 2 4 2 scaled sums 1.000031 1.000031 1.000031
p,a,m 2 4 16 scaled sums 1.750004 1.984375 1.999996
p,a,m 2 4 17 scaled sums 1.500008 1.166669 1.055556
p,a,m 2 4 18 scaled sums 1.750015 1.98439 2.000011
p,a,m 2 6 2 scaled sums 1.0 1.0 1.0
p,a,m 2 6 24 scaled sums 1.75 1.984375 1.999996
p,a,m 2 6 25 scaled sums 1.5 1.166667 1.055556
p,a,m 2 6 26 scaled sums 1.75 1.984375 1.999996
p,a,m 3 2 2 scaled sums 1.000489 1.000489 1.000489
p,a,m 3 2 12 scaled sums 1.750061 1.984379 1.999996
p,a,m 3 2 13 scaled sums 1.500122 1.166707 1.055569
p,a,m 3 2 14 scaled sums 1.750244 1.984619 2.00024
p,a,m 3 4 2 scaled sums 1.0 1.0 1.0
p,a,m 3 4 24 scaled sums 1.75 1.984375 1.999996
p,a,m 3 4 25 scaled sums 1.5 1.166667 1.055556
p,a,m 3 4 26 scaled sums 1.75 1.984375 1.999996
p,a,m 3 6 2 scaled sums 1.0 1.0 1.0
p,a,m 3 6 36 scaled sums 1.75 1.984375 1.999996
p,a,m 3 6 37 scaled sums 1.5 1.166667 1.055556
p,a,m 3 6 38 scaled sums 1.75 1.984375 1.999996
lattice shell 3 58
lattice shell 5
```

### 2026-12-25T14:57:08.193295+00:00 · python3 -IOB check.py

```text
p,a,m 1 2 2 scaled sums 1.141667 1.142857 1.142857
p,a,m 1 2 4 scaled sums 1.766667 1.985417 1.999996
p,a,m 1 2 5 scaled sums 1.533333 1.177778 1.059259
p,a,m 1 2 6 scaled sums 1.816667 2.051042 2.066663
p,a,m 1 4 2 scaled sums 1.007874 1.007874 1.007874
p,a,m 1 4 8 scaled sums 1.75098 1.984436 1.999996
p,a,m 1 4 9 scaled sums 1.501961 1.16732 1.055773
p,a,m 1 4 10 scaled sums 1.753922 1.988297 2.003918
p,a,m 1 6 2 scaled sums 1.000489 1.000489 1.000489
p,a,m 1 6 12 scaled sums 1.750061 1.984379 1.999996
p,a,m 1 6 13 scaled sums 1.500122 1.166707 1.055569
p,a,m 1 6 14 scaled sums 1.750244 1.984619 2.00024
p,a,m 2 2 2 scaled sums 1.007874 1.007874 1.007874
p,a,m 2 2 8 scaled sums 1.75098 1.984436 1.999996
p,a,m 2 2 9 scaled sums 1.501961 1.16732 1.055773
p,a,m 2 2 10 scaled sums 1.753922 1.988297 2.003918
p,a,m 2 4 2 scaled sums 1.000031 1.000031 1.000031
p,a,m 2 4 16 scaled sums 1.750004 1.984375 1.999996
p,a,m 2 4 17 scaled sums 1.500008 1.166669 1.055556
p,a,m 2 4 18 scaled sums 1.750015 1.98439 2.000011
p,a,m 2 6 2 scaled sums 1.0 1.0 1.0
p,a,m 2 6 24 scaled sums 1.75 1.984375 1.999996
p,a,m 2 6 25 scaled sums 1.5 1.166667 1.055556
p,a,m 2 6 26 scaled sums 1.75 1.984375 1.999996
p,a,m 3 2 2 scaled sums 1.000489 1.000489 1.000489
p,a,m 3 2 12 scaled sums 1.750061 1.984379 1.999996
p,a,m 3 2 13 scaled sums 1.500122 1.166707 1.055569
p,a,m 3 2 14 scaled sums 1.750244 1.984619 2.00024
p,a,m 3 4 2 scaled sums 1.0 1.0 1.0
p,a,m 3 4 24 scaled sums 1.75 1.984375 1.999996
p,a,m 3 4 25 scaled sums 1.5 1.166667 1.055556
p,a,m 3 4 26 scaled sums 1.75 1.984375 1.999996
p,a,m 3 6 2 scaled sums 1.0 1.0 1.0
p,a,m 3 6 36 scaled sums 1.75 1.984375 1.999996
p,a,m 3 6 37 scaled sums 1.5 1.166667 1.055556
p,a,m 3 6 38 scaled sums 1.75 1.984375 1.999996
lattice shell 3 58
lattice shell 5
```
