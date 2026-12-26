# Public research events for PC-15958

This selection records problem-specific events and mathematical drafts. Timestamps mark recording in UTC. Search snippets, account paths, unrelated work and private material are omitted. The submission includes an AI assistance disclosure.

## 2026-12-26 17:32:49 UTC · Literature and scope checkpoint

Consider time packets on d squared grid slots and spectral modes separated by exact roots of the overlap. Avoid assuming perfect time and band limitation simultaneously. Certify a six-party path by measurements in two local settings on the successful pair.

Checked the official statement and searched for deterministic energy-time cluster gates, frequency-bin multiplexing, and previous six-party constructions. The statement asks for control and verification on two photons and flags a need for data.

The [issue search row](search.txt) is from a GitHub GraphQL query for `repo:OpenRSI-Foundation/physics-commons is:issue "PC-15958"` across all states. Columns give the query alias, hit count and any abbreviated titles. The official accepted-solution index was also checked.

## 2026-12-26 17:35:34 UTC · Choice of a third coordinate

Use a common time envelope that tiles the pulse train, but choose the internal modes by their phase within the slot and each frequency band. A train of equally spaced subpulses and its discrete Fourier modes give an exact orthogonal transform. An optical mode sorter must also have an inverse that erases the path tags.

## 2026-12-26 17:50:28 UTC · Full finite-mode verification

Executed python3 -B verify.py. All six stabilizers passed on the constructed amplitudes at d=2,3,4,5 and the 31 cross-map image sizes ranged from d through d³. With one mask missing the fidelity was 1/d². These are computations on ideal modes only. See [captured output](check.txt).
