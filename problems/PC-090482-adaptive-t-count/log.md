# Development notes

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3701) is by Qingyun Qian. Its one-projector argument motivated testing the spectrum on the entire postselected Pauli code. At nine inputs and four generators even the unordered-column search was too large to run naively. We used canonical triples to discard nonminimal prefixes, then checked the total orbit weight against direct symplectic counting. The direct Pauli multiplication run uses no divisibility prefilter. We checked the known six-input positive case before including the six-qubit target. The earlier proposal bounds are replaced only for these finite cases.

The linked [tool records](trace/events.jsonl) are selected redacted excerpts, with times in UTC.
