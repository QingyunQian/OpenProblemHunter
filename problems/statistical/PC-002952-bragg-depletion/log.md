# Research log for PC-2952

## Verification record

2026-12-28 10:37–10:39 UTC. Checked the high-density-ratio endpoint geometry and the reported difficulty resolving FCC versus BCC by finite-system entropy. A comparison confined to neighborhoods with one particle per site would miss multiple occupancies and defects. The proof replaces that assumption by a band-limited interpolation estimate. Exact commensuration of the unstrained crystals at fixed density would also be problematic. Slight strain and then a subextensive number of uniform particles remove that restriction.

2026-12-28 10:39:34–10:39:35 UTC. Single-thread remote CPU check with python3 verify.py returned

~~~
commensuration 198450 250047 250000 31261751104500000
soft fraction lower 108/1953125 rank defect upper 4/1685159
rate gap 1/200000
grid 8 explicit full-rank representatives (boundary duplicates allowed) 2064
grid 16 explicit full-rank representatives (boundary duplicates allowed) 16416
grid 32 explicit full-rank representatives (boundary duplicates allowed) 131136
~~~

The first line checks a rational cell identity only. It is not a many-particle simulation. The grid counts are geometry diagnostics and play no role in the limiting estimates. The constants controlling the size of the peak deficit are existential.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The event is near saturation. This leaves weaker crystalline order and the full phase diagram open.
