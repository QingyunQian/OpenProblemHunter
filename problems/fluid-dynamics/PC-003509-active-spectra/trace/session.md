# PC-3509 · Selected research record

UTC, 2027-01-02. Public-source queries and remote calculation outputs, with account details, machine paths and unrelated results omitted.

- 11:07:26. Read PC-003509 from the public Commons data. The requested quantities concern both geometries.
- 11:08:14. No matching GitHub issue titles for PC-3509, all states.
- 11:08:44–11:10:41. Looked up the two experimental papers and the related continuum literature. Read the two disjoint cell wavenumber ranges and the imaging-window warning. Checked the normalized swimmer range against Table I, Fig. 8 and the individual-scale discussion. Sources are linked in the manuscript.
- 11:13:34. Ran spectra.py. Excerpts follow.

```text
0 2 0.041423 0.165692 3.84629 0.0135611 3.84178 3.97486 0.000364667 3.97472
1 2 0.0547597 0.219039 4.48172 0.0192236 4.47258 4.54236 0.00104051 4.54204
100 126 10 0 0 2.92052 0.21619 2.85846
30 126 10 0 0 1.93703 0.901734 1.82837
```

- 11:14:22. Ran mesh.py to check the continuum limits using different discretizations.

```text
rms check 0.05475973842399037 0.07957747154590115 0.07957747154594767
grid 256 2.000001979471355 4.4761245262047815 4.538371792672955
wall 256 1.5331336544743834e-05 2.9205141242496464
grid 512 2.0000014340256325 4.483239864469223 4.53774586652943
wall 512 3.8329189970820465e-06 2.920519441114603
grid 1024 2.000000475203841 4.482029215400644 4.541718137787961
wall 1024 9.582400330998553e-07 2.92052077035654
```

- 11:14:27–11:15:15. All-state body and title queries, card and template refresh, and a further search for spectral explanations. The body hits were unrelated issues 3967 and 13587. No earlier solution of this problem located.
