# SPDX-License-Identifier: Apache-2.0
"""PC-11575 numerical checks. Figure coordinates refer to Poppler -scale-to sizes."""
from math import sqrt
from statistics import mean
import sys
from pathlib import Path
from hashlib import sha256

# Optional source integrity check. The calculations require no downloads.
if len(sys.argv) > 1:
    for name, digest in [
        ("compare.pdf", "617aa01645e42c50519f53e4f52972a77544de52e839b25ee6779881bf3153e9"),
        ("nov.pdf", "25eece66e0063bc3d31ceb14643817f399aa7ba1367830f7518050b733a017e6"),
        ("voy.pdf", "e4b6efd3242249b5750c67bc235b3ed6de1afa4f2ef8dc501c58d09565af7562"),
        ("hong.pdf", "9b0395d497113bb3f78c021dc257c5255c2fe670cb1523ba640c87aa70ce2de7"),
    ]:
        got = sha256((Path(sys.argv[1])/name).read_bytes()).hexdigest()
        if got != digest:
            raise ValueError(name + " has changed")


def interpolate(p, data):
    for (x, y), (x2, y2) in zip(data, data[1:]):
        if x <= p <= x2:
            return y + (p-x)*(y2-y)/(x2-x)
    raise ValueError("outside the digitized range")


def X(p):
    return 1 + (p-260)/825


def Y(p):
    return 1 + (244.5-p)/375


# Fragiadakis et al., Fig. 3, PDF p.10, 1330 px tall.
# Open markers, then filled markers. Skip crowded points at Tg.
gly = [(277.5,269.5),(286,283),(299,299.5),(313,312.5),(330,330.5),
       (343.5,342),(381.5,369.5),(403,382),(422,391.5),(446.5,402)]
gly_bp = [(277.5,245.5),(300,245.5),(322,247),(344,246.5),(366.5,247),
          (389,245.5),(411,245.5),(433,244.5),(455,247.5)]
otp = [(271.5,277.5),(279,290),(284,302),(290,312),(299,324.5),
       (310,333),(321,341.5),(332,351.5),(344.5,364),(352,380)]
otp_bp = [(260,244.5),(277,233.5),(293.5,236),(310,226),(327,226)]


def evaluate(name, H, W, p, T0, Tg, cold, hot, err0, err1):
    print(name)
    print("T/Tg   H     W     S    VFT  broadening ratio required")
    mse = []
    points = [(q, y) for q, y in H if q < p] + [(p, interpolate(p, H))]
    for q, y in points:
        h = Y(y)
        w = Y(interpolate(q, W))
        x = X(q)
        z = T0/Tg
        vft = (x*((1-z)/(x-z))**2)**(2/3)
        mse.append((h-vft)**2)
        print(" ".join("%.4f" % f for f in (x, h, w, h/w, vft, 1/h)))
    print("RMS VFT", "%.5f" % sqrt(mean(mse)))
    # End of common coverage. Use the last H for glycerol and last W for OTP.
    x = X(p)
    h = Y(interpolate(p, H))
    w = Y(interpolate(p, W))
    # Conservative rounded error allowance, not a confidence interval.
    smax = (h+.02)/.88
    print("S, S stress max, Rayleigh variance ratio, stressed minimum")
    print("%.5f %.5f %.5f %.5f" % (h/w, smax, (w/h)**3, smax**-3))
    # The elastic correlation radius is proportional to 1/diffraction FWHM.
    # Conservative monotonicity bound, then a separate linear interpolation.
    qmax = (hot+err1)/(cold-err0)
    qlin = 1 + (hot/cold-1)*(x-1)/.3
    qlin_hi = 1 + (qmax-1)*(x-1)/.3
    print("width ratio needed; at 1.3; extreme at 1.3; linear; extreme linear")
    print("%.5f %.5f %.5f %.5f %.5f" % (1/h, hot/cold, qmax, qlin, qlin_hi))
    print("elastic length floors central, stress; linear S; variance from linear radius")
    print("%.5f %.5f %.5f %.5f" % (cold/hot, 1/qmax, 1/(qlin*w), (qlin*w)**3))
    assert h+.02 < 1/qlin_hi
    # W and all calibration constants cancel in the ratio.
    assert abs((1/(qlin*w))/(h/w) - 1/(h*qlin)) < 1e-10
    if name == "OTP":
        print("OTP last H-only x, H, stress max, width ratio needed")
        final = Y(H[-1][1])
        print("%.5f %.5f %.5f %.5f" % (X(H[-1][0]), final, final+.02, 1/final))
        assert final+.02 < 1/qmax
    else:
        assert h+.02 < 1/qmax
    ag=(x*(1-z)/(x-z))**(1/3)
    print('AG length ratio and required variance',ag,(w/ag)**3)
    return h/w


# Hong Table 6.1 for T0 and Tg. Voylov Table 1 for widths.
# Glycerol .480 reconstructed from .53 and 10.4%, cross-checked with Fig. 2.
sg = evaluate("glycerol", gly, gly_bp, 446.5, 111, 191, .480, .53, .015, .01)
so = evaluate("OTP", otp, otp_bp, 327, 169, 246, .41, .52, .03, .02)

# Novikov, Dobrynina and Zaitseva, Fig. 1, PDF p.80, 1670 px tall.
# y=615 at 0, y=345.5 at .12, x=468 at 200 K, x=651.5 at 300 K.
print("glycerol T, relative variance")
v = []
for q, y in [(449.5,388),(468,380),(486,385.5),(504.5,382),(523,388.5),(541.5,393)]:
    v.append((615-y)*.12/(615-345.5))
    print("%.1f %.5f" % (200+(q-468)*100/183.5, v[-1]))
vmax = (max(v)+.002)/(min(v)-.002)
print("largest stressed variance ratio; minimum Rayleigh S; V needed if Vg=.10")
print("%.5f %.5f %.5f" % (vmax, vmax**(-1/3), .1/sg**3))
print("glycerol minimum extra peak factor, central S and stressed S")
print("%.5f %.5f" % (sg**-3/vmax, (.88/(Y(402)+.02))**3/vmax))
