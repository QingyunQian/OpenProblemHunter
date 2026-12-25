# PC-10486 · Research record

The assignment was to prioritize complete solutions to open Physics Commons problems and to check prior work. This file records public research notes, experiments, sources and the submitted derivation. Times below are UTC record times. Source entries summarize the consultations, including searches made before the first saved note. This is a task-specific excerpt. Private and unrelated material is omitted.

[Machine-readable record with exploratory code and outputs](trace/activity.jsonl)

### 2026-12-25T05:54:55.210703+00:00 · Select an unsolved problem for a rigorous solution, verify it independently and record reproducible public materials.

```text
{
  "problem": "Sign of coherent information for three-component squeezed cat codes",
  "number": 10486,
  "source": "https://openrsi.foundation/openrsi-physics/#commons/p/PC-10486",
  "status": "open",
  "prior_search": {
    "issueCount": 0,
    "nodes": []
  }
}
```

### 2026-12-25T05:54:55.211125+00:00 · Literature search and source review

```text
{
  "query": "Squeezed three-component cat codes and analytic signs of Gaussian coherent information",
  "opened": [
    "https://arxiv.org/pdf/2612.04887"
  ],
  "finding": "The source proves positivity for truncated negative-r inputs. Its pairwise upper estimate (5) does not resolve the sign. We seek both signs including positive r, for the untruncated projected vectors."
}
```

### 2026-12-25T05:54:55.211193+00:00 · Research note

Use a qubit reference for both the output entropy difference and the continuity correction. Exact sign tests may use Sturm counts after an integer Givens reduction on residue blocks. Compute the attenuator and quantum-limited amplifier with successive Fock recurrences.

### 2026-12-25T06:00:06.425229+00:00 · Research note

The floating-point search suggests testing a single vertical slice at alpha = 17/4. Use tanh r in {-3/4,0,21/25}. For the vacuum at this displacement the negative signal has magnitude about 1e-8 bits. Require errors below this scale. Use integral fixed point and a backward-error bound for the inertia counts.

### 2026-12-25T06:00:06.425564+00:00 · NumPy exploratory run on second research server

```text
{
  "source": "import numpy as np\nfrom math import sqrt\nN=170\nr=np.arange(N)\nii=r[:,None]; jj=r[None,:]\ne=1/(1+1/np.e)\np=np.zeros((N,N))\np[0,0]=1.\nfor i in range(1,N):p[i]=p[i-1]*e+np.roll(p[i-1],1)*(1-e)\nL=np.sqrt(p)\ndef fit(a,t):\n b=a*(1+t)\n c=np.empty(N)\n c[:2]=[1,b]\n for i in range(1,N-1):c[i+1]=(b*c[i]-sqrt(i)*t*c[i-1])/sqrt(i+1)\n k=np.array([c*(r%3==j) for j in range(2)])\n k/=np.linalg.norm(k,axis=1)[:,None]*sqrt(2)\n o=L.T*np.where(ii+jj<N,1,0)\n T=np.array([L[(ii+jj)%N,jj]*v[(ii+jj)%N]*(ii+jj<N) for v in k])\n h=T.reshape(2*N,N)\n s=(h@h.T).reshape(2,N,2,N)\n W=np.zeros(s.shape)\n for j in range(N):\n  w=L[j:,j]\n  W[:,j:,:,j:]+=e*w[None,:,None,None]*w[None,None,None,:]*s[:,:N-j,:,:N-j]\n def ent(M,labels):\n  eig=np.concatenate([np.linalg.eigvalsh(M[np.ix_(labels%3==j,labels%3==j)]) for j in range(3)])\n  eig=eig[eig>0]\n  return -sum(eig*np.log2(eig))\n return ent(W[0,:,0,:]+W[1,:,1,:],r)-ent(W.reshape(2*N,2*N),np.r_[r,r-1])\nfor a in (3,3.5,4,4.25,4.5,5,5.5,6):\n print(a,' '.join('%.4g'%fit(a,t) for t in [0,.5,.6,.7,.75,.8,.84,.86,.88]),flush=True)",
  "slice": "4.25 -1.057e-08 -9.917e-09 -3.508e-08 -1.378e-07 -1.856e-07 2.783e-07 1.654e-06 9.349e-07 -8.023e-06",
  "scope": "candidate selection only"
}
```

### 2026-12-25T06:00:06.425636+00:00 · Research note

For the projected output we only need lost probability, not an energy-dependent entropy bound. Conditional entropy has a two-dimensional conditioned system. Each Sturm pivot rounded upwards corresponds to a perturbation of one diagonal entry by at most two integer units.

### 2026-12-25T06:01:07.461742+00:00 · Literature search and source review

```text
{
  "query": "Continuity with finite conditioned system and pure loss followed by amplification",
  "opened": [
    "https://arxiv.org/pdf/1507.07775",
    "https://arxiv.org/pdf/2612.04887"
  ],
  "finding": "Winter Lemma 2 controls S(R|B). Supplement to 2612.04887 uses the loss and amplification factorization."
}
```

### 2026-12-25T06:01:07.462269+00:00 · Research note

In the low displacement wedge |tanh r| <= alpha^2/10 the Fock recurrence gives |u_n| <= (1.2 alpha)^n. Projection eliminates the first two potential errors in either vector. Compare both to the single-rail qubit. At the other three anchors the estimates in bits were -1.05688e-8, +4.11267e-4, +1.65367e-6. Widen the boxes according to the verified error.

### 2026-12-25T06:02:53.608121+00:00 · Write manuscript and finite checks (source before Markdown formatting)

See [manuscript](proof.md) and [reproducible test](check.py). The original submitted text is included in the JSONL.

### 2026-12-25T06:03:28.817134+00:00 · python3 -IB check.py

```text
1 0 2 68 0 bits -4.54861337106e-2 error <= 1.4420e-11
17/4 0 105 130 1e-12 bits -1.05688256494e-8 error <= 1.1817e-9
17/4 -3/4 280 280 1e-8 bits 4.11266656135e-4 error <= 7.7184e-6
17/4 21/25 320 320 1e-10 bits 1.65366960142e-6 error <= 9.7269e-8

```

### 2026-12-25T06:04:27.503987+00:00 · python3 -IOB check.py

```text
1 0 2 68 0 bits -4.54861337106e-2 error <= 1.4420e-11
17/4 0 105 130 1e-12 bits -1.05688256494e-8 error <= 1.1817e-9
17/4 -3/4 280 280 1e-8 bits 4.11266656135e-4 error <= 7.7184e-6
17/4 21/25 320 320 1e-10 bits 1.65366960142e-6 error <= 9.7269e-8

```

## Revision 2026-12-25T12:30:24+00:00

[Reviewer request](https://github.com/OpenRSI-Foundation/physics-commons/issues/7267#issuecomment-8064674700)

Restricted the claim to the certified regions and corrected the prior work for both squeezing signs. The numerical witnesses and cutoffs have not changed.

The original export describes the submitted version. The changes above were developed with Codex (GPT-6). The current proof and check supersede the corresponding files in that export. See the [earlier files](https://github.com/QingyunQian/OpenProblemHunter/tree/11d7b21165f953d6f61a832b0329cd588c1d140e/problems/PC-010486-result).
