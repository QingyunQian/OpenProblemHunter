# Checks

Run `python3 ribbon.py` for an exact three-line cut with 576 trace pairs. The script applies completeness by index wiring and checks every order of the sewing and each choice of independent momenta. The first run exposed a sign error in the linear conservation solve for the external dotted spinors. The fixed script checks both vertices explicitly. The test concerns the sewn two-loop cut, not performance of the general linear inverse. See [partial record](trace/session.jsonl) for the runs and [proof](proof.md) for that inverse.
