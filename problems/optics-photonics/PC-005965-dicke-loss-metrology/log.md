# Work log for PC-5965

I compared the initial stochastic buildup in trace norm and the later regression by local commutators. After taking the first-order kernel limit, I used conditional binomial counts and the observable {Jz,Jx} to avoid replacing a mixed input by a pure state.

Run `python3 verify.py`. Two triangular Gramians give finite ideal overlaps at eight sizes up to 24. The 120 count tests include 40 direct single-mode QFI comparisons. These finite checks test the identities, not the infinite-device limit.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
