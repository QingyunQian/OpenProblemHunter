# PC-3993 · Active memory research record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## 2026-12-31

OpenAI Codex (GPT-6) assisted with the follow-up. This is a redacted work record with executable inputs and observed outputs. It omits private session content. The earlier [benchmark research record](../../trace/session.md) covers the shared input states and relay measurement.

1. Read the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15703#issuecomment-8246984586) and the fixed-delay and no-delay versions. A trigger selecting already-recorded clicks cannot improve the chance of idler overlap. Removed the two endpoint memories. Put the variable delay before the Bell measurement, triggered by a separate availability flag.
2. Looked up fibre-loop storage and temporal multiplexing. See [sources](../submission/solution.md#6-synthetic-demonstration). Chose four possible arrivals at one common station. Accounted for switching on each return. Compared with the best single scheduled opportunity.
3. Derived a new paired statistic to reject a common unknown delay. Added the paired-rate cost, phase-lift check and local delay metrology tolerance. The Fourier magnitude now has two factors. A single-record noise calculation would be too optimistic.
4. Remote CPU run of [the Python input](../submission/verify.py). The first run stopped on a percent sign in a format string. After fixing that, a trial used an illustrative 50 ps sinusoid whose slew exceeded the stated limit. Reduced the angular step to 0.00016 per 100 ms block and added an assertion on the slew. The final run is the one reported.
5. Command in the active directory after packaging is `python3 -B submission/verify.py`. The same source ran as `python3 -B -u verify.py` before moving into submission/. Recorded remote start and finish are Thu Dec 31 07:54:09 UTC 2026 and Thu Dec 31 07:54:34 UTC 2026. [Full output](../check_output.txt).

~~~text
16 controller histories, two-colour amplitudes, causal release and path signs pass
turn 1 survival 0.75509223 fourfold 0.004479673 paired/s/frequency 33.05151
turn 2 survival 0.68391165 fourfold 0.003043039 paired/s/frequency 20.81168
turn 3 survival 0.61944108 fourfold 0.002067135 paired/s/frequency 12.82613
turn 4 survival 0.56104798 fourfold 0.001404204 paired/s/frequency 7.68578
nominal fourfold/s 439.762056 best fixed slot/s 179.186925 gain 2.454208
paired/s/frequency 74.375089 nominal seconds 2151.258
branchwise spoilage bound 0.0002351
GHz 0.1 pilot per-reading rad 0.0000125664 residual pair ps 0.150
GHz 8.0 pilot per-reading rad 0.0010053096 residual pair ps 0.150
GHz 40.0 pilot per-reading rad 0.0050265482 residual pair ps 0.150
99% sampling radius 0.01331360
GHz 0.1 paired magnitude floor 0.95130518 sampling+outlier ps 25.621013 absolute twice-offset error ps 36.621013
GHz 8 paired magnitude floor 0.21591310 sampling+outlier ps 1.412190 absolute twice-offset error ps 2.112190
GHz 40 paired magnitude floor 0.13095167 sampling+outlier ps 0.466360 absolute twice-offset error ps 1.166360
offset error <= 0.5831800 ps
GHz 8.0 blocks 21603 paired counts [71099, 44809, 27741, 16351]
GHz 40.0 blocks 21585 paired counts [71031, 44514, 27850, 16605]
GHz 0.1 magnitude 0.9525192 lifted pair ps 2441.9542063
GHz 8 magnitude 0.2177853 lifted pair ps 2436.9961108
GHz 40 magnitude 0.1328239 lifted pair ps 2436.9767177
synthetic offset 1218.4883589 true 1218.2000000 error 0.2883589 ps
PASS
~~~

## Tool timeline from the session export

UTC on 2026-12-31. Entries refer to the recorded task-specific calls or results. Commands are abbreviated to omit machine details. Unrelated calls, private data and third-party text have been omitted.

| UTC | Action and evidence |
|---|---|
| 07:26:43.802 | Read the review of #15703. It asked for controlled release and a calibration of the unequal spools. |
| 07:30:22.756 | Read the original manuscript and phase-estimation program. The Bell projection used the two endpoint spools only for fixed timing. |
| 07:32:30.973 | Web search for “optical fiber switch quantum memory on demand storage releasing entangled photons fiber loop heralding broadband delay phase frequency bin active switch”. [Loop buffer](https://doi.org/10.1088/1367-2630/ad6703) and [active loop memory](https://doi.org/10.1103/PhysRevA.108.L050601). |
| 07:40:20.749 | Read the revised zero-storage law, simulated time tags and comparison rate at the [earlier pin](https://github.com/QingyunQian/OpenProblemHunter/tree/40301f4a9e384fa246c44e001de56182592ba4fe/problems/quantum-information/PC-003993-two-frequency-swap-buffer). |
| 07:46:25.223 | Web search for “active synchronization photon heralded source temporal multiplex fiber loop storage two sources entanglement swapping repeat until success memory independent sources on-demand synchronized single photons”. [Temporal multiplexing](https://doi.org/10.1088/2040-8986/aa979e) and [relative multiplexing](https://doi.org/10.1088/1367-2630/aa7095). |
| 07:47:49.554 | First controller, amplitude, rate, pilot and paired timing program. Initial shell directory pattern was ambiguous. Input differences from the current program are recorded below. |
| 07:49:59.840 | Retried in the explicit directory. |
| 07:50:33.362 | The 16 flag histories passed. The fourfold rate was 439.762056/s. A percent formatting error stopped the run after the pilot calculation. |
| 07:50:42.585 | Escaped the literal percent sign and reran. |
| 07:51:23.993 | First synthetic result 1218.4892521 ps. The common delay in this version changed too rapidly for the pilot slew specification. |
| 07:52:38.138 | Drafted the optical channel and scheduled-release comparison. |
| 07:53:25.002 | Added error propagation, calibration, finite-sample proof and synthetic test. |
| 07:53:51.674 | Tightened the common-delay profile and added the direct slew and ideal fixed-slot checks. |
| 07:54:44.195 | Read the [final result](../check_output.txt). All checks passed, including the corrected profile. |
| 07:57:15.082 | Packaged the inputs and launched another execution for comparison with the stored output. |

The original Python input is recoverable from [verify.py](../submission/verify.py) by reverting the following changes. The first percent correction precedes the slew correction.

~~~diff
-    print('99% sampling radius %.8f'%radius)
+    print('99%% sampling radius %.8f'%radius)
-                common=845.3+201.6*n+50*sin(.03*blocks)
+                common=845.3+201.6*n+50*sin(.00016*blocks)
-    for f in (.008,.040):
+    assert 50*.00016/T<=.1
+    assert 40000*p*q*a**4/4 < rate*prob
+    for f in (.0001,.008,.040):
         d=.10+2*.02+.10*.10
-        print('GHz',1000*f,'pilot per-reading rad %.7f residual pair ps %.3f'%(2*pi*f*.02,d))
+        print('GHz',1000*f,'pilot per-reading rad %.10f residual pair ps %.3f'%(2*pi*f*.02,d))
~~~
