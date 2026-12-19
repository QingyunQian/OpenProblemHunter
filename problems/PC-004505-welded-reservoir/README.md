# PC-4505 · Storage under local spin reservoirs with memory

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

We answer the existence question in [Physics Commons PC-4505](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4505). Both examples use a full Gibbs distribution over realizable syndromes, a separate thermal bath, fixed positive temperature, fixed weak contact strengths and a single final readout.

* [A. Resonant spin contacts](submission/proof.md) allow all single-qubit Pauli moves on every syndrome. Their system operators generate the full matrix algebra. Conservation of the bare energy makes a thermal commutator estimate valid throughout the exact joint evolution. With $M=O(L^3)$ contacts of maximum strength $g$ and unsafe Gibbs weight $p$, the decoded entanglement infidelity is at most $3Mg^2t^2p$. The resulting lifetime is superpolynomial. Free bath correlations persist.
* [B. Independent spin chains](submission/decaying.md) give exact preservation through a local rule that allows the addition and removal of isolated defect components. Bounded chains have integrable contact correlations. An alternative with unbounded internal chain coefficients has exponentially decaying contact correlations and bounded system–bath coupling.

The two sets of assumptions are separate. Both admit physical-spin trace-distance revivals in a size-independent time window. The bounds concern the asymptotic family. They give no practical size threshold or robustness to generic detuning.

## Inputs and reproduction

The [problem record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/95f58999b1ead74c479e5d8ab19e7bd1d5e588a0/data/commons/p/225.json) specifies expert verification. The primary mathematical input is P. Hayden, [Robust Passive Quantum Memory in Three Dimensions, Part I](https://arxiv.org/pdf/2611.21749v1#page=48), Proposition 5.7. See the two proofs for the argument and [log.md](log.md) for the checks and provenance.

From this directory on a compute host, using Python 3.10 or newer with assertions enabled, run

```sh
python3 -I submission/check.py > replay.txt
diff -u check_output.txt replay.txt
```

The [diagnostic](submission/check.py) uses standard-library arithmetic on a nine-qubit Shor code, an isolated swap and finite chain modes. The [recorded output](check_output.txt) is from CPython 3.12.3. These checks exercise the algebra on small examples. The asymptotic estimate is analytic and the diagnostic has no official checker status.
