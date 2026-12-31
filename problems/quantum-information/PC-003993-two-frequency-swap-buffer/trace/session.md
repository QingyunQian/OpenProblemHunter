# PC-3993 · Research session and revision

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Final revised manuscript](../submission/solution.md) · [Original archive](https://github.com/QingyunQian/OpenProblemHunter/tree/fcc8c31655db08d11bf4947e3b311990fefd428d/problems/quantum-information/PC-003993-two-frequency-swap-buffer)

## Revision following review

Thank you for identifying the timing and scope problems. I withdraw the full-solution claim and the characterization of the spools as a useful heralded buffer.

1. Section 2 removes all four delay spools. The original postselection only needs digital time tags, so the correlations survive without optical storage. The endpoints now detect at nominal times 0 and 10 microseconds. The relay flag reaches them at 11 microseconds. It selects records retrospectively and controls no release. The nominal path combination is now +10 microseconds. Removing 4.6 km of aggregate fibre raises the nominal fourfold rate by a factor of 1.236 at fixed component efficiencies. I leave the memory or conversion interface, including its storage and retrieval performance, open.

2. Reciprocity cannot cancel the difference of two distinct 3 km local delays. I have no calibration evidence for the original 0.40 ps assumption about that apparatus. Both spools are absent from the revised protocol. Sections 3–4 specify separate conditional budgets for the remaining fixed path and port asymmetry, time-dependent drift and residual spectral phase. They include the reduction in averaged Fourier amplitude due to event-dependent errors. The revised verifier checks the spool-free timing, loss, rate and simultaneous confidence budget and simulates the two-way data. The 0.744 ps figure assumes these tolerances throughout acquisition. No thermal or calibration performance of an installed link is asserted.

[Revision events](../trajectory/revision_events.txt) · [Revised manuscript input](../trajectory/revision.json) · [Remote verification input](../submission/verify.py) · [Result](../check_output.txt)

Additional verification of the revised manuscript ran from 2026-12-31T07:23:54Z to 2026-12-31T07:28:48Z UTC. Earlier claims, code and output below document the original submission. Its full-solution claim is withdrawn. Original artifacts are available in the pinned original archive.

## Original submission (superseded)

These are extracts from the session that produced the solution. UTC timestamps are the recorded event times in the session export, including tool completion events. The independent remote clock readings in the run files can differ slightly. No timestamp has been estimated. Search actions show the queries and navigation available in the export. File writes link to the input texts, with quoting and JSON escapes decoded. Messages retain their original Chinese. The guide, labels, formatting and links were added on export.

Unrelated tasks, private material, account and machine details, transport commands, and third-party content are omitted. Command snippets omit setup and wrappers. Outputs include the research calculations and selected lookup and packaging results. Some outputs are excerpted. An absent output means it was omitted or there was no text. The time of an input records its appearance in the session. There is no verbatim record of each intermediate mathematical step.

## Reading guide

[Original research timeline](../trajectory/events.txt) · [First draft](../trajectory/first.md) · [Initial checks](../trajectory/initial.txt)

The links above document the contributing research session. The excerpts below are from the subsequent review and verification in the coordinating session.

Review covered the signs of both link delays, the contamination model, the detector jitter characteristic function and the three lift margins. The result is conditional on stated component specifications and uses synthetic data.

## Session events

### 01 · 2026-12-31T06:15:58.688Z · github.search_issues

~~~text
{"query":"\"PC-3993\" OR \"PC-003993\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}
~~~

### 02 · 2026-12-31T06:17:07.959Z · Web search

~~~text
{"type":"search","query":"frequency bin swapping quantum time synchronization two-way delay line entangled pairs timing uncertainty heralded repeater 2026","queries":null}
~~~

### 03 · 2026-12-31T06:17:44.904Z · Manuscript input

[3993_record.json · solution field](input.md)

Excerpt from the saved input, one passage per section

~~~text
## 1. Scope of the construction
Here is an existence result under an explicit optical channel model. The memory is a pair of matched optical delay lines with herald-controlled routing. The point is to preserve the **separation** of two narrow colour modes rather than store every frequency in a continuous broadband pair. Detection is local at the endpoints and only events selected by the middle station enter the clock estimate. This is a short-link design, not a long-distance rate comparison or a report of an experiment. The numbers below are component specifications, not performance inferred by combining published best records.
~~~

~~~text
## 2. Relay, storage and phase transport
For the forward direction take two consecutive 1 km segments, each with 5 microseconds propagation time and 0.2 dB loss. Delay spools have the same nominal characteristics. The following timing is in microseconds from a sending launch, **used for operation only**.
~~~

~~~text
## 3. Endpoint time tags and the phase estimator
For one direction let $d$ be the receiving minus local time tag with the nominal $-1$ microsecond path combination subtracted. Write $x$ for the residual group-delay combination plus the signed clock offset, including calibrated fixed delays. Write $s$ for the envelope arrival mismatch, $|s|\le5$ ps. Let $\xi_f$ denote residual timing-equivalent phase error at each separation with $|\xi_f|\le0.10$ ps. Conditional on true events, before detector jitter the joint distribution for the endpoint envelope coordinates $a,b$ is
~~~

~~~text
## 4. Rate and finite-sample confidence
Take a total 10 MHz trial rate divided equally among directions and separations. Require an independent single-pair probability $p=0.10$ per source per trial and net transmission times detection $a=0.60$ **per photon before the explicit fibre loss**, including memory insertion and readout optics. The clean coincidence probability is
~~~

~~~text
## 5. End-to-end synthetic experiment and limitations
The verification code first projects the two independent pairs in complex amplitudes, including four unequal delays, and checks the phase and success probability. It then samples the postselected endpoint times. In $u=2Bt$ coordinates their single-packet density is $\tfrac12[\cos(\pi u)/(\pi(1/4-u^2))]^2$. The sampler uses a Cauchy proposal of scale one with envelope factor six. For $|u|\le1$ the Fourier integral is bounded by its value $4/\pi$ at zero, and outside that interval the rational envelope suffices. Accepting with probability $(1-V\cos(2\pi f(b-a)))/2$ implements the relay interference for matched arrival. Independent jitter, tagged outliers, a common path residual, and opposite calibration shifts are added. The code estimates the unknown offset using only the time differences. The true offset is used for generation and final scoring. The seeded synthetic run recovers 1618.367 ps for an imposed 1618.200 ps offset, with 0.167 ps absolute error to the displayed precision. The run illustrates one case. The confidence bound in §4 covers the stated ranges.
~~~

### 04 · 2026-12-31T06:17:44.974Z · File input

[3993_verify.py](https://github.com/QingyunQian/OpenProblemHunter/blob/fcc8c31655db08d11bf4947e3b311990fefd428d/problems/quantum-information/PC-003993-two-frequency-swap-buffer/trajectory/verify.py)

~~~python
"""Two-way error budget under the specified component model. SI except ps."""
from math import pi, sin, cos, exp, log, sqrt, asin
from random import Random
from cmath import exp as cis


def bell_check():
    # A, R1 form a pair, R2, B form another. Bin 0 is low and 1 high.
    delay = (15000, 7000, 2000, 9000)  # ns
    assert delay[1] == 5000 + delay[2]
    assert min(delay[0], 5000+delay[3]) > delay[1]+1000+5000
    f = .04
    tau = (17.4, 9.2, 2.3, 21.8)  # arbitrary perturbation in ps
    v = {}
    for a in (0,1):
        for c in (0,1):
            b,d = 1-a,1-c
            if b == c:
                continue
            sign = 1 if (b,c)==(1,0) else -1
            phase = sum((bit-.5)*t for bit,t in zip((a,b,c,d),tau))
            v[a,d] = sign*cis(2j*pi*f*phase)/(2*sqrt(2))
    assert abs(sum(abs(z)**2 for z in v.values())-.25)<1e-12
    dt = tau[1]+tau[3]-tau[0]-tau[2]
    assert abs(-v[0,1]/v[1,0]-cis(2j*pi*f*dt))<1e-12
    print('Antisymmetric relay projection: probability 1/4. Phase and herald times verified.')


def envelope(f, B=.001):
    # f and B in inverse picoseconds. Autocorrelation of normalized cosine.
    s = abs(f)/(2*B)
    return ((1-s)*cos(pi*s)+sin(pi*s)/pi) if s<1 else 0.


def budget():
    N = 400000
    trials = 1e7
    q, a = .10, .6
    single = q*q*.25*a**4*10**(-.2*6.6/10)
    false = 2e-6+6e-6*q*q+15e-12
    eps = .01
    assert false/single < eps
    print('Clean success %.9g, conservative flagged contamination %.6f'%(
          single,false/single))
    print('Clean coincidences/s total %.4f, per mode %.4f, nominal seconds %.3f'%(
          single*trials, single*trials/4, 4*N/(trials*single)))
    rad = sqrt(4*log(24/.01)/N)
    print('Simultaneous sampling radius %.8f'%rad)
    errors = []
    for f in (.0001,.008,.040):
        damp = exp(-(2*pi*f*4)**2)
        contrast = envelope(f)**2 if f<.001 else .94*.5
        mu = (1-eps)*contrast*damp
        bound = asin((eps+rad)/mu)/(2*pi*f)
        errors.append(bound)
        print('GHz %g min Fourier amplitude %.7f 99pct phase-time bound %.5f ps'%(
              1000*f,mu,bound))
    assert 3000+errors[0]+10<5000
    assert errors[0]+10+errors[1]<62.5
    assert errors[1]+errors[2]+1<12.5
    assert errors[2]+.30<1
    print('Unwrapping passes. Two-way total bound %.5f ps'%(errors[2]+.30))
    print('Bell fidelity floor %.5f'%((1-eps)*(1+.94)/2))
    return errors


if __name__ == '__main__':
    bell_check()
    budget()
def simulate():
    """Synthetic time tags sampled from the relayed coherent density.
    Uses low-rate errors, time smearing and a nonzero unknown path delay.
    """
    from math import tan
    from cmath import phase
    rng = Random(3993)
    B = .001
    def draw():
        while True:
            s = tan(pi*(rng.random()-.5))
            if abs(abs(s)-.5) < 1e-12:
                v = 1.
            else:
                v = cos(pi*s)/(pi*(.25-s*s))
            if rng.random()*12 <= pi*(1+s*s)*v*v:
                return s/(2*B)
    def direction(sigma):
        # No nominal delay or true offset enters the estimator or its lift.
        rel = 873.7 + sigma*1618.2
        # effective branch-dependent calibration offset, in ps
        rel += sigma*.17
        out = {}
        for f in (.008,.040):
            z,w = 0j,0j
            n = 400000
            for _ in range(n):
                if rng.random() < .009:
                    d = 55.3
                else:
                    while True:
                        dt = draw()-draw()
                        if 2*rng.random() < 1-.94*cos(2*pi*f*dt):
                            break
                    d = rel+dt+rng.gauss(0,sqrt(2)*4)
                z -= cis(2*pi*1j*f*d)
                if f==.008:
                    w += cis(2*pi*1j*.0001*d)
            out[f] = z/n
            if f==.008:
                out[.0001] = w/n
        estimate = 0
        for f in (.0001,.008,.040):
            principal = phase(out[f])/(2*pi*f)
            estimate = principal + round(f*(estimate-principal))/f
            print('direction',sigma,'GHz',1000*f,'magnitude %.5f'%abs(out[f]),
                  'lifted delay ps %.5f'%estimate)
        return estimate
    inferred = .5*(direction(1)-direction(-1))
    print('Simulated offset ps %.5f error ps %.5f'%(inferred,inferred-1618.2))
    assert abs(inferred-1618.2)<1
    print('PASS synthetic test')


if __name__ == '__main__':
    simulate()
~~~

### 05 · 2026-12-31T06:18:13.839Z · Remote command

~~~text
python verify.py 2>&1 | tee verify.txt
~~~

Output

~~~text
Antisymmetric relay projection: probability 1/4. Phase and herald times verified.
Clean success 0.000239080971, conservative flagged contamination 0.008616
Clean coincidences/s total 2390.8097, per mode 597.7024, nominal seconds 669.229
Simultaneous sampling radius 0.00882226
GHz 0.1 min Fourier amplitude 0.9665693 99pct phase-time bound 30.99462 ps
GHz 8 min Fourier amplitude 0.4468650 99pct phase-time bound 0.83821 ps
GHz 40 min Fourier amplitude 0.1693614 99pct phase-time bound 0.44311 ps
Unwrapping passes. Two-way total bound 0.74311 ps
Bell fidelity floor 0.96030
direction 1 GHz 0.1 magnitude 0.96809 lifted delay ps 2477.22302
direction 1 GHz 8.0 magnitude 0.45667 lifted delay ps 2492.07308
direction 1 GHz 40.0 magnitude 0.17755 lifted delay ps 2492.12601
direction -1 GHz 0.1 magnitude 0.97535 lifted delay ps -737.33807
direction -1 GHz 8.0 magnitude 0.45470 lifted delay ps -744.97344
direction -1 GHz 40.0 magnitude 0.16122 lifted delay ps -744.60823
Simulated offset ps 1618.36712 error ps 0.16712
PASS synthetic test
~~~

### 06 · 2026-12-31T06:18:29.186Z · Remote command

~~~text
python3 pack.py 3993
~~~

Output

~~~text
3993 problems/quantum-information/PC-003993-two-frequency-swap-buffer full solution 2026-12-31T06:18:27Z
~~~
