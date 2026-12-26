# PC-7759 · Research log

I checked how the discrete factorization orders the digits. Directly allowing the input digits to depend on earlier digits there would lose the prefix before applying the required restriction. The proof below instead extracts a stationary law from a random scale with little change of norm. The second moment bound transports almost-sure properties to each nonzero lattice entry. I checked the separate cases of full columns, vertical fibers at endpoints, and a whole square. The script enumerates all proper pairs for bases 3 and 2 subject to the hypothesis, tests forced digit positions and the gap polynomial, and evaluates the full-square packet. The proof is independent of these finite checks.

[Verification code](check.py) · [Output](output.txt) · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/77ffc6fa139d125d71e3e07259803b351093d6a1/data) · [Dated research events](trace/activity.jsonl)

The accompanying record covers this problem within a shared Codex session. Timestamps are in UTC and the manifest lists omissions.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
