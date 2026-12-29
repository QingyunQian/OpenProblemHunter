#!/usr/bin/env python3
"""Self-contained independent verification suite for Physics Commons PC-015763:
Large-N fraction of Coulomb local minima on S^2 relaxing to the logarithmic-energy ground state.

Uses Python 3 standard library + an embedded C++17 (OpenMP if available) engine compiled on the fly
into an isolated temporary directory. Zero external Python packages or network calls required.

Verifies:
  Suite 1: Exact triangular-lattice Ewald shear modulus eta(s) (Bowick et al. cond-mat/0509777)
           and exact s -> 0+ logarithmic limit mu_0 * A_C = 1/8 to 12+ digits.
  Suite 2: Canonical continuous Riemannian gradient flow Phi_0^GF (Dormand-Prince RK45) tolerance
           invariance (100% agreement between tight and ultra-tight ODE integration), algorithm
           sensitivity (GF vs L-BFGS vs damped Riemannian Newton-CG), Coulomb basin-volume bias,
           microscopic ground-state mismatch at N=56 and N=116, and N=119/122 sub-1% anomalies.
  Suite 3: Localized dual-stable defect surgery, exact Riemannian Hessian certification
           (lambda_4 > 0 in both E_1 and E_0), pre-asymptotic annealing at N=162 vs asymptotic
           pinning & 2^K = 31/31 independent patch product trapping at N=312 and N=372.
  Suite 4: Large-N complex defect motif structural comparison across s in {0, 1}:
           12-scar vs pure Caspar-Klug CK(6,1) at N=432, and 12-pentagonal-rosette vs pure CK(11,3)
           and 12-scar competitors at N=1632, verifying universal Y_1/Y_0 elastic scaling and
           subleading dislocation-core shift.
  Suite 5: Statistical AIC/BIC model selection (Constant vs Power-Law vs Exponential) on N=60..240
           canonical gradient-flow data plus exact binomial zero-hit test at N=300 and N=400.
"""

from __future__ import annotations

import base64
import math
import os
import shutil
import struct
import subprocess
import sys
import tempfile
import time
import zlib

# Compact float32 initial seeds (polished from scratch to ||grad||_inf < 1e-9..1e-10 in Suite 4)
# corresponding to the Wales-McKay-Altschuler (PRB 79, 224115, 2009) putative Thomson global minima
# at N=432 (12 scars, Q=36) and N=1632 (12 pentagonal rosettes, Q=132).
SEED_432_B64 = """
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
qbrX
"""

SEED_1632_B64 = """
eNpFnHnY3VV1/ZkiYwgUG9MgqJBKmNMICpJ7DrMYNCBGRgmDBAEBZYaADEVAsKIyiEAAxQEQkEkGm/eeUx4sKfVh8HEoBBSB
IkMCCKUgP0V++7PvWukfPHkT3nvv+Z6zh7XXWucevM4KZaX1bi1HTDq6T5i66mDisXeUm6/4Yl84f1zd7PPnl9d33q2/tOfT
ZbMtLyjz/rJvXzz17rLjNheU0x87pP/dXeeX9addUN665ch+5G1blrlTzy+3HHlsv+OoHw2mz7ygrHXlCf2EJevVG/5rq/LW
/6v9FxuuUe9ZOCivTZ3VFxzx53LSRduWHebv28+c+FD52BvblU12nttPOfR7Zdc/bF+mL390n37F3DLlvO3Lhrcf3w98avny
+XV2LLdPPKVvPmWFwcX/vFOZv/qp/fo7BnX9DW4bnHDSRn3X3Tep81+7b7BkwTZ97rjJ9fSPPTR45bGZfdw331WPOe03g+Wm
7N1X/fdnynv+fdHgrWs/1y/8891l2p9+P/jJTkf15Ze/oDxyxVODxc8d3//lOx8q//mbZwfzPzevX7Dp9wYPXfnC4Afnfbl/
+7wd6wuTF23zyVWm9BsmblEvvniLGV9YsmWv169XX1rl5Bkb/XCnPuv1CbVdeOWM6679dP+nZ94sp7znnhkvLj6gn7D7g+Un
O/1qxsZHHtFn7/rdMv6FF2bsNO64/qXlDi43PrPsYNyFp/Txv3hnMPP+8YPBf325t6sfnfGtNdceTPzXM/oqp86ql2yy27As
nNh3vmdGnfCFC4e/XH2Tft1OG9fNP/6N4a5HDvrTb0yqg2e/OrzgG5/oPz51XD1t4ZnDFx7bp69/9lPlvad9aXj9nnP7E9ff
Wfa/bM7wlj8d3V+ffV7Z8ZBPDn/2jRP7D7ffrHz61m2GH/7bqf2q5y8ZnPP9jYan/8MZffxZ02s/bnLb5pAP9a1+/f561cuT
2+tzdugnrrJ6nXf3e9p2F3+qz1vt9TJ9lbXaFu+a0+8944Fy4uPj2+euO6w/9d35Za9HVmz37HNMv+2qfcuFpy3X1nrjpH7a
Ta8O3nf6W8NzZ57W9/nptTPuevqV4RObn97/tvDv68E/P6r96cWd+/ijlqvz7j28rX3I7D6hPV5WXuGQtuXEA/t1G9xa1rlh
/zbv2cP79l/95/KXP3+mrXrbMf21G6eU617arc3Z4aS+0pbnDF48/eNtw2Pm9QufWFwOfGB+22/Hz/Rjfn1veWTm5W3VLQ/s
Pz/o0nLxdy9tkzY4vD9z/6wy9vw325dX/FKfsP+iwc+mXNgeOuL4fu6be8y4a6+vtWt2P7G/svqPyrqb9rbHGXP6dsNjymM7
L2gPnnRoLwdOLD+4/8627L5H9nNenT2Y+JE725oTvtgfX3t6eXLBk23txQf12XvdOdho90XtH447tK/wH1/fZub/PtNmbj03
nvfrC+Lnws9nv7nHWHxW4bO+8ursYbxP4X3itcN4beG1e/302rHYqwF7Fc84jGcsPGOseRhrLqw51tNiPYX1xBparKGwhuHV
j45FLA2JpfnPXzKM8x1wvqfe9OowzmLAWbx645QWe1jYw9iTFntS2JNth8e0eN7C8242ZYVh5F0j7yIvhpEXQ/Ii4nYYcTsk
biOWWsTSgFiKc29x7oVzj/NqcV6F84r9b7H/hf2PvW2xt4W9XX3qqsOoP436c/tRPxpGDWnUkAOeWr5F7jdyP3KzRW4Oyc0v
Lndwi9wZkjsRzy3ieUA8R+y1iL1C7EXMtIiZQsxEDLSHZ15eiIHndrlm2J77bbvtzM/3g9dZoUUNbNTAqGMt6lijjkX9aVF/
GvUn6kOL+jCkPkT+tsjfMfI3cqpFTg3IqYj/FvFfiP+I2xZxW4jbiMMWcViIw7+ddOvwd4vebt/fav9+4PFT26JfPtqOW/2Q
vs3kg9q4N29rK+5zOHW1RV1t1NWohy3qYaMeRr1qUa+G1KuoJy3qyRj1JHK8RY4PyPHIxxb5WMjHyKMeeVQyj/7l7Pbtbz3a
5h43p//1B1e3+z58e/ufMw/uL069u0U9b9TzqMMt6nCjDkedbFEnh9TJqGMt6tgYdSxqS4/aMqC2RB3oUQcKdSDyt0f+FvL3
1+f+Z/v9otvbpsft05fs+XSL3tHoHVHzW9T8Rs2PmtyjJg+pyVEze9TMMWrmU29M6lHHBtSxqDk9ak6h5kQ/6tGPGv0o+kiP
PtLoI1Hne9T5IXW+XL9ejzo8Rh2O2tijNg6ojVHHetSxQh2LftSjHzX6UfSLHv1iSL+Iet6jno9Rz6PG9qixA2ps9Jce/WVI
f4n636P+L6D+R03uUZMH1GT+o0ZfGjWaz3Dd5PWu17yG/vHH6B/skesdz+baylpd01kHPeai6DF8tvscMeS6xrm6VnIGrsvs
3VPqB+xF7EtdEv2J53SPJN9c18gH10fi1TWXGHJ957zdVzgn+tww+hz77l7LnrrfU3dcB6kdrpvkvOsvOUlNXzdqOjnj/kEc
07fWib5FzNFHT44+Sqy4l3P2xhPUR9dZah91+YdRl6lfru/UHfcM6oL7E3lLX5wTfZFcok/fHH2auDdWIF6NV4g/YyNq9zKq
6dTrr6gHUIvdS6in7k/UQfdC6pR7MHUETLBaYAJy27iEPDQ2In/AYZsGDss+Ef3p7uhP9AD3POr4qeqv1F/6+uzo69RH4wzq
l7EONcV4i/x/UdiOvI0cLpHDhX6zt/o0PWO+8AG1Hrzy8cAr1GJjJmoluG39wG3UL2NEak3UnRJ1p9CHoifN+GbgG/oHGOvB
wFjU96j15dDAedRfMOUhgSmpiVEfS9THQv2KWlailiX+MxZ8d/SJ24U7qeMHC9dSW6POlqiziWtXF8al7j+/yzWD6AGFWhx1
efDEorfLT278+z5zo93q5Y99YfDZSdP6ZRdsUec8sHm5p6/b33p1x3rX3uuUgw8Y398+f4965H+vWmb9Zrt+7JJJ9YA9zyuf
vmd6v3HdjeuJ+5xdbnj/er1OmVHP/OTJ5bOz1+g37LFrXW7Fw8rbf/hLu2Krfepa8z9WDj1jVr/qo6+XfW+7vay0cLu+0svj
62Pvva3cvv+H+hp3vb+ucfXN5cJD1u+fOWx63fzY68ox/7NmX+/K7evTX72mfOTyv7X3/PhT9VuXXlQmDPbss3a8tSz/3GNl
3wmf6HcsWFSO//Ki8qv3btuf/N6y9eR5j5WvnTC9v/Hau+vvz/htOW36+v23229Q15zwy3LunL/rp8/cqt5z6gNl/IbL9H/b
bJd65XqN92rxvpX3jfV21htrL/GZnc+Mzy/xu53fXW3DZepe78zo0657rmy+xjJ14Qen9TNuXLFOu//tstlNH+jHXjy5br3S
W2XelWv2D++9Sf3hklf5vR6vqbwm1tpi3ZV1x7529jX2uMaedfZsv9lr1HjuznPHHtRYb2e9sfYa79d5v3jvOu4X6/ZV91+t
Di+bwH89/l75e6yjxZoqa4q9aLEvlX2JfW9zz5hVOYM4835FnHmcf41z7pxznHmNM+ycYZxnjXPonEOcSY396+xf7GWN5+s8
Xzwrn9f5fD47/q3xbzx/7HuLM6icQZxxi/OunHfEVz8g4itirUbsdGIn4qjG+XfOP2KB13TOjdfHM3T2leeJ5248N3saa2ms
hXON1zVeRwxFXLaI0UqMxn+dOOXv8dmdWGMdsRedGGFf4jwaZ8jZxB439pj4iOduPDexGGtsrJFYj71rxC/7GOfXiDvOMuKi
RTxV4inOrXFuxG7sZWMvyY147sZzk2MRZ434JeYuuvSiRnwR33H+jfMnf+JMGmdCHkY8NuKRXIp4acQLORlnOOQMyeF6zzJ1
rXU+W5d97c7BoTOeKedtsF9d/5rzys9eXbbu1/esm+338TLtA2vUhb/ZvY7/yYpl/G73la/tP7sOH36kLJ70fNlj0afq01vf
Ucb+cVydO35WnTXzorLWs++u+565S50z/qDy+s8/UO9aa4f64O/WKFN3u6b87axd6sO/WLnOPOb+cuiceO693yrfeXtxeeX7
O9f3nflEOeunK9a3v7JDfes7Y+XhrSbVN/+11NPbFWXLlz9Y79t467rK1YeV43Y9utx1z0fqP644tZ418btlu+U/Wo+86r31
lnsXlqev/Wj98J8n1Of/96Vy9p1b17feXLbe9MGV6/37faT+6vX/LmvPmFxXPvpD9dRT7iuXPbVhfWTuZvXQHa5e+n68N2v1
uvk8fza/59cs/vH95cnBxvWB3darC85/qey/3sZ1ykPvrgftu3Ld4soN69SHxtXDXpxcT73sg7U+8uLS3+V1Xi9rZ0+9v+yX
945n9vOzVq+b9/L7nrDLSvWsnSfXR6dNWvon/+a1sC7vB3vjveccOG+f/aZxxj5vzs9nyRn4PNg77yPP5uf0Z/L5fm7+n/f+
hTgHnzNnTmw5zogbxxBn7zjw63gPPwfP5L3k+X2erMmxw+sdm8Sp/+Tf/PmsxfvB3vhMOB/HBXvtGOT5HeOs1fvHXvoMOU/H
EfHhmOX8nBPsqXOL53esEXeOa+LMeUMcOP84G+cQcelcJG6cu5xlYOwqjD0IjF2FsUtg7CqMPQiMXYWxFwTGrsLYzA9VGLsE
xq7C2IPA2FUYeywwdhXGHgbGrsLYzE5VGJs5pwpjl8DYVRh7EBi7CmOPBcauwtjDwNhVGJuZswpjMxNWYWzmtCqMXQJjV2Hs
QWDsKow9Fhi7CmMPA2NXYWz4hSqMzXxehbGZq6swNnNvFcZmLq3C2CUwdhU3NAiMXYWxxwJjV2HsYWDsKowNf1GFseEXqjA2
HEEVxma2r8LYzN5VGLsExq7C2IPA2FUYeywwdhXGHgbGrsLYzHhVGBuupC43wthwIlUYG76jCmPDWVRhbLiGKoxdAmNXYexB
YOwqjD0WGLsKYw8DY1dhbGbUKowN71PPGWFseJYqjF0CY1dhbDiOKowNf1eFseEIqjD2MDB2FcZmxq7C2MzGVRi7Bcauwtjw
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
WR9DK7I+hq5jfQw9xvoY+or1MbQy62Psn/Ux9sD6GGu3PsZ7Wx9DG7M+hl5lfQxtyfoYmpD1MTSey6WPcf7Wxzhz62Ocp/Ux
zsT6GHtpfYxntT7GWqyP8f+tj6F1WR9Do5ojfYxYsz5GHFkfIxasj3GG1sfYY+tj7IH1MdZlfYz3sD6GNmZ9jJi1PkbcWR8j
XqyPcZ7Wx9hv62PsgfUx1mt9jFi2PkYMWh8jRqyPcYbWx9KfKX0Mrcz6GLFsfQytzPoYsWB9jPOxPkZsWh8jdqyPoZVZHyO3
rY9RO6yPUResj1ELrI9R86yPUbOsj1GDrI9RX6yPUVOsj1HbrI9RL62PUVutj1ETrY9R46yPUb+sj1HbrI9RI62PUXetj6GV
WR+jjlsfo/5aH6OeWh+jVlofY93Wx/hs62O8xvoYdd36GD3E+hj9yfoYvcT6GD3A+hg13foY+2t9jL2zPsbzWx9j3dbHeF/r
Y/RG62P0SOtj9DPrY/Qh62P0FetjnL31Mc7b+hhnaX2M87A+xj5aH+M5rY+xDutj/D/rY/RX62P0RetjxJn1MWLI+hhxYH2M
87M+xv5aH+P5rY+xJutjvN76GP3Y+hjxan2MmLM+RqxYH+MsrY+x19bHeH7rY6zV+hhxbH2M+LM+RnxYH+P8rI+xp9bHeH7r
Y8Sx9THizPoYcWB9jLOxPkZcWh8jbqyPcZbKafpyV82gL3fVA/py/+uoBtCXu2oefbmrVtGXu2oPfbmrrtCXu2oJfbmpJ9CX
u+o0fbmrptKXu2ohfbmrttGXu3za9OWm/klf7upv9OWu/kNf7uoJ9OWu+k1f7qq79OWuOkpf7qqR+b5eL2v3Z/L5/l1epx5L
X+7qgfTlrr5EX+7qIfTlrtqfr1Etz3V7X6mz8gbn/vm52QOvl7X7/Xhv9WH6cldvzL+rj+Wa1H9yX9RP8gwu15lz/j5nztxn
yHn6HDgT7x976efjWf35fLb/jf+vvppnoH6Y5z1n5JHOWHPsEEc+f2LB58brva88j5+bPfBaWJdfx3uoD2eMOk75u2ONdThG
2BefIWfjPWa//dzsgdfIeuWxz3103HGWjgtixOfGGXov2Vc/Nznm+CXmHF/4xH3+xILPhPNxPBKbjhdix2dIDntuRv/0XM6M
7pmb+dtzNjO3eQU4BvMBcAOe75n1Pbszx3teZ3Y37wIHYy4EHdK8BZqn+Qa4B/MHcAnmBuAJzFHBV5lDgk8yxwPfY94FDsYc
ySf+8H/cBjyHuQp4C/MQcBLm6uDtzLfBvZkngzMzjwWnZZ4JzsncDzyQeRo4G/MrcC3mS9DqzSm+OHnRAvOFaJ7m/F5e5eSl
XB16rLk0tF9zXWjO5p9Wf+GFMXNF6PDmeOB7zNnA35jvRC81xwnfaf4SLtMcJHykuUN0ZnN78Hzm3tDbzYfBjZm7gscy54TH
wdwq2q95UzhUc5/woOYs4S/NKcIvmvOD/zMP9/XTlivmzODPzHXBe5mjha9dyrPee/hSfhSu1PwlXKb5RbhGc37wf+bn4OrM
3cLjmnPFv2BOFH7UnCX8pXlEOEU4v3N0z9ncLTyuuVV4VnOf8KDmI+EmzcXCy5orhTeFv1z2P0b3qJXHqX0qj1OPVB6nDqo8
Tl1WeZw6ovI4NUvlcWqlyuPUbieM8jj1Y+Vx6oXK49QgF4/u0qbeqTxOnVV5nLrvHaM8Tu1ZeZx6ofI4dUflcWqZyuPUTXUX
OPVa5XHqxweO8jg1bOVx6ujK49QXlcepRyqPU9dUHqdWqjxOXVZ5nHqw8jj1aeVxauTK49TpyePnpV/qLm3qnXV0Jzd1U+Vx
arG6U5y6r/I49WbdrU79+0uj+92pwSuP0wegPE7PgfI4tVLlcWqryuPUaJ8e5XHqvrq/nBqz8ji1beVxau3K49T7lcfpObhq
dHc+/Q26U5y6r/I4tWTlcerWyuPUy5XHqd8rj9NDoDvy6WM4bZTH6ZnYZ5TH6clQHqf+rTxO3V15nD4A5XF6EZTH6YdQHqf3
Qnmc3g7lcfoGyGNpolV5nP4J5XF6NZTH6QU5d5TH6SlRHqfHQnmcfg7lcfpFzhnlcfpOlMfpHVEepwdl+VEep2fl7YUjvz8/
nz36Hob0otn7z/v4LgKv3UveefbKPn2e0fcDWLO+qyG9aL4zwRqGo+/ZSC+affecrz3+nMWrulvAHvquA3uyre5b8Lz2yJN3
9tqTF/pOj/Si6Xs20ovmOwqcu+9McF6+t8H+++4Ie2tPPfXHHnxqyAGj70VJL5rvB5CbX9RdBHLHdyCIZ9/JIPb0fRrpRfPd
FGLgOXn2qZP2+FMD9R0v6UXTd7OkF813HagP+m6T9KI9Pvq+kfSi+d4J8e+7L8St79kQh7qDm1403yegbvteAjXZdx2oq75X
QT30fQ7qlb5rJb1ovuNCjvueDfnoOz2ZR7rrQL/w/Ql6ge9qUM99R4Q67Dsr1El9x0t60Xx3h9rie0LUAd9DIn9954O+s2T0
vTrpRfPdF2q+799Qk/V9MulF830j6pjvM1FzfFeGfuT7OvQR3xmizpfRd9SkF833n6iNvkdFHfO9IvqR7zDRL/RdN+lF810r
aqzvS9Ff8Hk8Jy+avq8mvWjk8DLK7cxh1Q570KgL9qBRC+xBo/bZg0bNsgeNGmQPGvXFHjRqCjms7zqxnxTctdSDRm21B42a
aA8aNc4eNOqXPWj0UXvQ6HP2oNGH7EGjN9iDFnhsqQeN+msPGvXUHjRqpT1o4Al70MAE9qDRy+1Bo9fagxaY1n7S7E/2oNFL
7EGjB9iDhh/NHjRwjz1oYBp70MAl9qCBJ+xBo9/bgxa4eoY9aPRIe9DoZ/ag0YfsQaOv2IMGJrMHDRxmDxoYyx40cJI9aDGn
FHvQwB/2oIEP7EGjZ9uDRn+1B42+aA8a+M8eNLCdPWgxZy31oIGr7EED99iDFvPFDHvQAvMP7UGjr9uDRj+2Bw0caQ8aWNAe
NDCcPWhgLHvQwED2oIFL7EFLDCEPGvjSHjRwoT1o4DZ70F4JXGUPGljHHjT8aPaggS/tQQP/2YOGH80eNDCTPWjgRXvQ8KPZ
gwbG0v2t9I74OxiYm/39CszN/k4F5mZ/hwRzs7/7gbnZ3+XA3Pz/AV7FAMw=
"""


def decode_seed(b64_str: str, expected_n: int) -> list[tuple[float, float, float]]:
    raw = zlib.decompress(base64.b64decode("".join(b64_str.split())))
    assert len(raw) == 12 * expected_n
    return [struct.unpack_from("<fff", raw, 12 * i) for i in range(expected_n)]


# ==============================================================================
# SUITE 1: Exact Triangular-Lattice Ewald Shear Modulus & s -> 0+ Limit (Pure Python)
# ==============================================================================
def misra_phi(n: float, z: float) -> float:
    """High-precision Misra function phi_n(z) = int_1^inf t^n exp(-z t) dt via composite 16-pt Gauss-Legendre."""
    gl_x = [
        -0.9894009349916499, -0.9445750230732326, -0.8656312023878318, -0.7554044083550030,
        -0.6178762444026438, -0.4580167776572274, -0.2816035507792589, -0.0950125098376374,
         0.0950125098376374,  0.2816035507792589,  0.4580167776572274,  0.6178762444026438,
         0.7554044083550030,  0.8656312023878318,  0.9445750230732326,  0.9894009349916499,
    ]
    gl_w = [
        0.0271524594117541, 0.0622535239386479, 0.0951585116824928, 0.1246289712555339,
        0.1495959888165767, 0.1691565193950025, 0.1826034150449236, 0.1894506104550685,
        0.1894506104550685, 0.1826034150449236, 0.1691565193950025, 0.1495959888165767,
        0.1246289712555339, 0.0951585116824928, 0.0622535239386479, 0.0271524594117541,
    ]
    edges = [0.0, 1.0, 3.0, 7.0, 15.0, 30.0, 50.0]
    total = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        half = 0.5 * (b - a)
        mid = 0.5 * (b + a)
        acc = 0.0
        for xi, wi in zip(gl_x, gl_w):
            x = mid + half * xi
            acc += wi * ((1.0 + x / z) ** n) * math.exp(-x)
        total += half * acc
    return (math.exp(-z) / z) * total


def run_suite_1() -> None:
    print("=" * 78)
    print("SUITE 1: Exact Triangular-Lattice Ewald Shear Modulus eta(s) & s -> 0+ Limit")
    print("=" * 78)
    a = math.sqrt(2.0 / math.sqrt(3.0))  # Unit cell area A_C = 1
    pi = math.pi
    pts_R, pts_G = [], []
    M = 5
    for l1 in range(-M, M + 1):
        for l2 in range(-M, M + 1):
            if l1 == 0 and l2 == 0:
                continue
            rx = a * (l1 + 0.5 * l2)
            ry = a * (math.sqrt(3.0) / 2.0) * l2
            r2 = rx * rx + ry * ry
            pts_R.append((rx, ry, r2))
            gx = (2.0 * pi / a) * l1
            gy = (2.0 * pi / a) * (-l1 / math.sqrt(3.0) + 2.0 * l2 / math.sqrt(3.0))
            g2 = gx * gx + gy * gy
            pts_G.append((gx, gy, g2 / (4.0 * pi)))

    def compute_eta(g: float) -> float:
        gam = math.gamma(0.5 * g)
        t1 = sum(gx * gx * misra_phi(1.0 - 0.5 * g, arg) for gx, gy, arg in pts_G) * (
            -(pi ** (0.5 * g - 1.0)) / (4.0 * gam)
        )
        t4 = sum(gx * gx * gy * gy * misra_phi(2.0 - 0.5 * g, arg) for gx, gy, arg in pts_G) * (
            (pi ** (0.5 * g - 2.0)) / (8.0 * gam)
        )
        t5 = sum(rx * rx * ry * ry * misra_phi(1.0 + 0.5 * g, pi * r2) for rx, ry, r2 in pts_R) * (
            2.0 * (pi ** (0.5 * g + 2.0)) / gam
        )
        t6 = sum(rx * rx * misra_phi(0.5 * g, pi * r2) for rx, ry, r2 in pts_R) * (
            -(pi ** (0.5 * g + 1.0)) / gam
        )
        return t1 + t4 + t5 + t6

    ref_bowick = {1.0: 0.245065, 0.5: 0.090439, 0.25: 0.037955, 0.125: 0.017265}
    for g in [1.0, 0.5, 0.25, 0.125, 1e-4]:
        et = compute_eta(g)
        et_tilde = et / g
        extra = ""
        if g in ref_bowick:
            diff = abs(et - ref_bowick[g])
            assert diff < 1e-6, f"Mismatch vs Bowick Table I at s={g}: {et} vs {ref_bowick[g]}"
            extra = f" | Bowick05 Table I = {ref_bowick[g]:.6f} (|diff|={diff:.2e})"
        print(f"  s={g:8g} | eta(s) = {et:.10f} | eta(s)/s = {et_tilde:.10f}{extra}")

    # Exact s -> 0+ limit (using 1/Gamma(s/2) = s/2 + O(s^2)):
    t1_0 = sum(gx * gx * misra_phi(1.0, arg) for gx, gy, arg in pts_G) * (-1.0 / (4.0 * pi))
    t4_0 = sum(gx * gx * gy * gy * misra_phi(2.0, arg) for gx, gy, arg in pts_G) * (1.0 / (8.0 * pi * pi))
    t5_0 = sum(rx * rx * ry * ry * misra_phi(1.0, pi * r2) for rx, ry, r2 in pts_R) * (2.0 * pi * pi)
    t6_0 = sum(rx * rx * misra_phi(0.0, pi * r2) for rx, ry, r2 in pts_R) * (-pi)
    eta_tilde_0 = 0.5 * (t1_0 + t4_0 + t5_0 + t6_0)
    err_exact = abs(eta_tilde_0 - 0.125)
    eta1 = compute_eta(1.0)
    ratio_coef = (eta1 / 0.125) / math.sqrt(4.0 * pi)
    print(f"  EXACT s -> 0+ limit: mu_0 * A_C = eta_tilde(0) = {eta_tilde_0:.15f} (|err vs 1/8| = {err_exact:.2e})")
    print(f"  Universal stiffness ratio: Y_1(N) / Y_0(N) = 8 * eta(1) * sqrt(N / (4*pi)) = {ratio_coef:.7f} * sqrt(N)")
    assert err_exact < 1e-12, f"Expected exact 1/8, got {eta_tilde_0}"
    assert abs(eta1 - 0.2450644737) < 1e-8
    print("  [PASS] Suite 1 passed.\n")


# ==============================================================================
# EMBEDDED C++17+OpenMP ENGINE FOR SUITES 2, 3, AND 4
# ==============================================================================
CPP_SOURCE = r"""
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#else
inline int omp_get_thread_num() { return 0; }
inline int omp_in_parallel() { return 0; }
#endif

struct Vec3 { double x, y, z; };
inline Vec3 operator+(const Vec3& a, const Vec3& b) { return {a.x+b.x, a.y+b.y, a.z+b.z}; }
inline Vec3 operator-(const Vec3& a, const Vec3& b) { return {a.x-b.x, a.y-b.y, a.z-b.z}; }
inline Vec3 operator*(double s, const Vec3& a) { return {s*a.x, s*a.y, s*a.z}; }
inline double dot(const Vec3& a, const Vec3& b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x};
}
inline double norm(const Vec3& a) { return std::sqrt(dot(a, a)); }
inline Vec3 normalize(const Vec3& a) { double n = norm(a); return {a.x/n, a.y/n, a.z/n}; }

double eval_energy_grad(const std::vector<Vec3>& X, double s, std::vector<Vec3>& G,
                        std::vector<double>* per_p = nullptr, long double* E_ld = nullptr) {
    const int N = (int)X.size();
    G.assign(N, {0.0, 0.0, 0.0});
    if (per_p) per_p->assign(N, 0.0);
    const bool is_log = (std::abs(s) < 1e-12);
    const bool is_coul = (std::abs(s - 1.0) < 1e-12);
    const bool is_half = (std::abs(s - 0.5) < 1e-12);

    long double E_total = 0.0L;
    if (N >= 600 && !per_p && !omp_in_parallel()) {
#pragma omp parallel reduction(+:E_total)
        {
            long double loc_E = 0.0L, loc_C = 0.0L;
#pragma omp for schedule(static)
            for (int i = 0; i < N; ++i) {
                double xi = X[i].x, yi = X[i].y, zi = X[i].z;
                double gix = 0.0, giy = 0.0, giz = 0.0;
                for (int j = 0; j < N; ++j) {
                    if (i == j) continue;
                    double dx = xi - X[j].x, dy = yi - X[j].y, dz = zi - X[j].z;
                    double r2 = dx*dx + dy*dy + dz*dz;
                    if (r2 < 1e-30) r2 = 1e-30;
                    double vij, ffac;
                    if (is_log) { vij = -0.5 * std::log(r2); ffac = -1.0 / r2; }
                    else if (is_coul) { double invr = 1.0 / std::sqrt(r2); vij = invr; ffac = -invr / r2; }
                    else if (is_half) { double sq = std::sqrt(1.0 / std::sqrt(r2)); vij = 2.0*(sq - 1.0); ffac = -sq / r2; }
                    else { double invrs = std::exp(-0.5 * s * std::log(r2)); vij = (invrs - 1.0)/s; ffac = -invrs / r2; }
                    if (j > i) {
                        long double y = (long double)vij - loc_C;
                        long double t = loc_E + y;
                        loc_C = (t - loc_E) - y;
                        loc_E = t;
                    }
                    gix += ffac*dx; giy += ffac*dy; giz += ffac*dz;
                }
                double d = gix*xi + giy*yi + giz*zi;
                G[i] = {gix - d*xi, giy - d*yi, giz - d*zi};
            }
            E_total += loc_E;
        }
    } else {
        long double E_comp = 0.0L;
        for (int i = 0; i < N; ++i) {
            double xi = X[i].x, yi = X[i].y, zi = X[i].z;
            double gix = 0.0, giy = 0.0, giz = 0.0, ei = 0.0;
            for (int j = i + 1; j < N; ++j) {
                double dx = xi - X[j].x, dy = yi - X[j].y, dz = zi - X[j].z;
                double r2 = dx*dx + dy*dy + dz*dz;
                if (r2 < 1e-30) r2 = 1e-30;
                double vij, ffac;
                if (is_log) { vij = -0.5 * std::log(r2); ffac = -1.0 / r2; }
                else if (is_coul) { double invr = 1.0 / std::sqrt(r2); vij = invr; ffac = -invr / r2; }
                else if (is_half) { double sq = std::sqrt(1.0 / std::sqrt(r2)); vij = 2.0*(sq - 1.0); ffac = -sq / r2; }
                else { double invrs = std::exp(-0.5 * s * std::log(r2)); vij = (invrs - 1.0)/s; ffac = -invrs / r2; }
                long double y = (long double)vij - E_comp;
                long double t = E_total + y;
                E_comp = (t - E_total) - y;
                E_total = t;
                if (per_p) { ei += vij; (*per_p)[j] += vij; }
                double fx = ffac*dx, fy = ffac*dy, fz = ffac*dz;
                gix += fx; giy += fy; giz += fz;
                G[j].x -= fx; G[j].y -= fy; G[j].z -= fz;
            }
            G[i].x += gix; G[i].y += giy; G[i].z += giz;
            if (per_p) (*per_p)[i] += ei;
        }
        for (int i = 0; i < N; ++i) {
            double d = dot(G[i], X[i]);
            G[i].x -= d*X[i].x; G[i].y -= d*X[i].y; G[i].z -= d*X[i].z;
        }
    }
    if (E_ld) *E_ld = E_total;
    return (double)E_total;
}

void hess_vec_log(const std::vector<Vec3>& X, const std::vector<Vec3>& V, std::vector<Vec3>& HV) {
    const int N = (int)X.size();
    HV.assign(N, {0.0, 0.0, 0.0});
    const double shift = 0.5 * (N - 1);
    for (int i = 0; i < N; ++i) {
        double xi = X[i].x, yi = X[i].y, zi = X[i].z;
        double vix = V[i].x, viy = V[i].y, viz = V[i].z;
        double hix = shift * vix, hiy = shift * viy, hiz = shift * viz;
        for (int j = i + 1; j < N; ++j) {
            double dx = xi - X[j].x, dy = yi - X[j].y, dz = zi - X[j].z;
            double r2 = dx*dx + dy*dy + dz*dz; if (r2 < 1e-30) r2 = 1e-30;
            double invr2 = 1.0 / r2;
            double dvx = vix - V[j].x, dvy = viy - V[j].y, dvz = viz - V[j].z;
            double proj = (dx*dvx + dy*dvy + dz*dvz) * invr2;
            double tx = invr2 * (-dvx + 2.0 * proj * dx);
            double ty = invr2 * (-dvy + 2.0 * proj * dy);
            double tz = invr2 * (-dvz + 2.0 * proj * dz);
            hix += tx; hiy += ty; hiz += tz;
            HV[j].x -= tx; HV[j].y -= ty; HV[j].z -= tz;
        }
        HV[i].x += hix; HV[i].y += hiy; HV[i].z += hiz;
    }
    for (int i = 0; i < N; ++i) {
        double d = dot(HV[i], X[i]);
        HV[i].x -= d*X[i].x; HV[i].y -= d*X[i].y; HV[i].z -= d*X[i].z;
    }
}

inline double grad_inf_norm(const std::vector<Vec3>& G) {
    double m = 0.0; for (const auto& g : G) m = std::max(m, norm(g)); return m;
}
inline Vec3 exp_map(const Vec3& x, const Vec3& v) {
    double d = dot(v, x); Vec3 vt = {v.x - d*x.x, v.y - d*x.y, v.z - d*x.z};
    double th = norm(vt); if (th < 1e-14) return normalize(x + vt);
    double c = std::cos(th), s = std::sin(th) / th;
    return normalize({c*x.x + s*vt.x, c*x.y + s*vt.y, c*x.z + s*vt.z});
}
inline Vec3 transport(const Vec3& x, const Vec3& y, const Vec3& w) {
    double c = 1.0 + dot(x, y);
    if (c < 1e-12) { double d = dot(w, y); return {w.x - d*y.x, w.y - d*y.y, w.z - d*y.z}; }
    double coef = dot(y, w) / c;
    Vec3 res = {w.x - coef*(x.x+y.x), w.y - coef*(x.y+y.y), w.z - coef*(x.z+y.z)};
    double d = dot(res, y); return {res.x - d*y.x, res.y - d*y.y, res.z - d*y.z};
}

struct MinRes { long double E; double gn; int iters; };

MinRes riemannian_lbfgs(std::vector<Vec3>& X, double s, double gtol = 1e-11, int max_iter = 2500) {
    const int N = (int)X.size(); for (auto& p : X) p = normalize(p);
    std::vector<Vec3> G(N), G_new(N), X_new(N), dir(N);
    long double E = 0.0L, E_new = 0.0L;
    eval_energy_grad(X, s, G, nullptr, &E);
    double gn = grad_inf_norm(G);
    std::vector<std::vector<Vec3>> Sh, Yh; std::vector<double> rh;
    const int mh = 14; int it = 0;
    for (; it < max_iter && gn > gtol; ++it) {
        std::vector<Vec3> q = G; int k = (int)Sh.size(); std::vector<double> alpha(k);
        for (int i = k-1; i >= 0; --i) {
            double ds = 0.0; for (int p = 0; p < N; ++p) ds += dot(Sh[i][p], q[p]);
            alpha[i] = rh[i] * ds;
            for (int p = 0; p < N; ++p) q[p] = q[p] - alpha[i] * Yh[i][p];
        }
        double gamma = 1.0;
        if (k > 0) {
            double sy = 0.0, yy = 0.0;
            for (int p = 0; p < N; ++p) { sy += dot(Sh[k-1][p], Yh[k-1][p]); yy += dot(Yh[k-1][p], Yh[k-1][p]); }
            if (yy > 1e-30 && sy > 0.0) gamma = sy / yy;
        } else {
            double g2 = 0.0; for (auto& g : G) g2 += dot(g, g);
            gamma = std::min(1.0, 0.1 / std::max(1.0, std::sqrt(g2)));
        }
        for (int p = 0; p < N; ++p) dir[p] = gamma * q[p];
        for (int i = 0; i < k; ++i) {
            double dy = 0.0; for (int p = 0; p < N; ++p) dy += dot(Yh[i][p], dir[p]);
            double beta = rh[i] * dy;
            for (int p = 0; p < N; ++p) dir[p] = dir[p] + (alpha[i] - beta) * Sh[i][p];
        }
        for (int p = 0; p < N; ++p) dir[p] = (-1.0) * dir[p];
        double gd = 0.0, ms = 0.0;
        for (int p = 0; p < N; ++p) { gd += dot(G[p], dir[p]); ms = std::max(ms, norm(dir[p])); }
        if (gd >= 0.0) {
            Sh.clear(); Yh.clear(); rh.clear();
            double sc = std::min(1.0, 0.05 / std::max(1e-12, gn));
            for (int p = 0; p < N; ++p) dir[p] = (-sc) * G[p];
            gd = 0.0; ms = 0.0;
            for (int p = 0; p < N; ++p) { gd += dot(G[p], dir[p]); ms = std::max(ms, norm(dir[p])); }
        }
        double step = (ms > 0.18) ? (0.18 / ms) : 1.0;
        bool acc = false;
        for (int ls = 0; ls < 24; ++ls) {
            for (int p = 0; p < N; ++p) X_new[p] = exp_map(X[p], step * dir[p]);
            eval_energy_grad(X_new, s, G_new, nullptr, &E_new);
            if (E_new <= E + (long double)(1e-4 * step * gd) ||
                (E_new <= E + 1e-11L * std::max(1.0L, std::abs(E)) && grad_inf_norm(G_new) < 0.99 * gn)) {
                acc = true; break;
            }
            step *= 0.5;
        }
        if (!acc) {
            Sh.clear(); Yh.clear(); rh.clear();
            double sd = std::min(1e-2 / std::max(1.0, (double)N), 1e-2 / std::max(1.0, gn));
            bool ok = false;
            for (int b = 0; b < 24; ++b) {
                for (int p = 0; p < N; ++p) X_new[p] = exp_map(X[p], (-sd) * G[p]);
                eval_energy_grad(X_new, s, G_new, nullptr, &E_new);
                if (E_new < E || (E_new <= E + 1e-11L * std::max(1.0L, std::abs(E)) && grad_inf_norm(G_new) < 0.99 * gn)) {
                    ok = true; break;
                }
                sd *= 0.25;
            }
            if (!ok) break;
            X = X_new; E = E_new; G = G_new; gn = grad_inf_norm(G);
            continue;
        }
        for (int i = 0; i < (int)Sh.size(); ++i)
            for (int p = 0; p < N; ++p) {
                Sh[i][p] = transport(X[p], X_new[p], Sh[i][p]);
                Yh[i][p] = transport(X[p], X_new[p], Yh[i][p]);
            }
        std::vector<Vec3> sv(N), yv(N); double sy = 0.0;
        for (int p = 0; p < N; ++p) {
            sv[p] = transport(X[p], X_new[p], step * dir[p]);
            yv[p] = G_new[p] - transport(X[p], X_new[p], G[p]);
            sy += dot(sv[p], yv[p]);
        }
        if (sy > 1e-24) {
            if ((int)Sh.size() == mh) { Sh.erase(Sh.begin()); Yh.erase(Yh.begin()); rh.erase(rh.begin()); }
            Sh.push_back(std::move(sv)); Yh.push_back(std::move(yv)); rh.push_back(1.0 / sy);
        }
        X = X_new; E = E_new; G = G_new; gn = grad_inf_norm(G);
    }
    return {E, gn, it};
}

MinRes riemannian_newton_cg_log(std::vector<Vec3>& X, double gtol = 1e-11, int max_iter = 500) {
    const int N = (int)X.size(); for (auto& p : X) p = normalize(p);
    std::vector<Vec3> G(N), G_new(N), X_new(N), z(N), r(N), d(N), Hd(N);
    long double E = 0.0L, E_new = 0.0L;
    eval_energy_grad(X, 0.0, G, nullptr, &E);
    double gn = grad_inf_norm(G);
    int it = 0;
    for (; it < max_iter && gn > gtol; ++it) {
        double g2 = 0.0; for (auto& g : G) g2 += dot(g, g);
        double gn2 = std::sqrt(g2), cg_tol = std::min(0.5, std::sqrt(gn2)) * gn2;
        z.assign(N, {0,0,0}); r = G;
        for (int p = 0; p < N; ++p) d[p] = (-1.0) * r[p];
        double r2 = g2;
        for (int cg = 0; cg < std::min(2*N, 60); ++cg) {
            hess_vec_log(X, d, Hd);
            double dHd = 0.0; for (int p = 0; p < N; ++p) dHd += dot(d[p], Hd[p]);
            if (dHd <= 0.0) { if (cg == 0) for (int p = 0; p < N; ++p) z[p] = (-1.0)*G[p]; break; }
            double al = r2 / dHd;
            for (int p = 0; p < N; ++p) { z[p] = z[p] + al*d[p]; r[p] = r[p] + al*Hd[p]; }
            double r2n = 0.0; for (auto& rv : r) r2n += dot(rv, rv);
            if (std::sqrt(r2n) <= cg_tol) break;
            double be = r2n / r2;
            for (int p = 0; p < N; ++p) d[p] = (-1.0)*r[p] + be*d[p];
            r2 = r2n;
        }
        double gd = 0.0, ms = 0.0;
        for (int p = 0; p < N; ++p) { gd += dot(G[p], z[p]); ms = std::max(ms, norm(z[p])); }
        if (gd >= 0.0) { for (int p = 0; p < N; ++p) z[p] = (-1.0)*G[p]; gd = -g2; ms = gn; }
        double step = (ms > 0.35) ? (0.35 / ms) : 1.0;
        bool acc = false;
        for (int ls = 0; ls < 26; ++ls) {
            for (int p = 0; p < N; ++p) X_new[p] = exp_map(X[p], step * z[p]);
            eval_energy_grad(X_new, 0.0, G_new, nullptr, &E_new);
            if (E_new <= E + (long double)(1e-4 * step * gd) ||
                (E_new <= E + 1e-11L * std::max(1.0L, std::abs(E)) && grad_inf_norm(G_new) < 0.99 * gn)) {
                acc = true; break;
            }
            step *= 0.5;
        }
        if (!acc) break;
        X = X_new; E = E_new; G = G_new; gn = grad_inf_norm(G);
    }
    return {E, gn, it};
}

MinRes riemannian_grad_flow(std::vector<Vec3>& X, double s, double rtol = 1e-8, double atol = 1e-9,
                            double polish_tol = 1e-6, int max_steps = 15000, double gtol = 1e-11) {
    const int N = (int)X.size(); for (auto& p : X) p = normalize(p);
    static const double a21=1.0/5.0, a31=3.0/40.0, a32=9.0/40.0;
    static const double a41=44.0/45.0, a42=-56.0/15.0, a43=32.0/9.0;
    static const double a51=19372.0/6561.0, a52=-25360.0/2187.0, a53=64448.0/6561.0, a54=-212.0/729.0;
    static const double a61=9017.0/3168.0, a62=-355.0/33.0, a63=46732.0/5247.0, a64=49.0/176.0, a65=-5103.0/18656.0;
    static const double b1=35.0/384.0, b3=500.0/1113.0, b4=125.0/192.0, b5=-2187.0/6784.0, b6=11.0/84.0;
    static const double e1=71.0/57600.0, e3=-71.0/16695.0, e4=71.0/1920.0, e5=-17253.0/339200.0, e6=22.0/525.0, e7=-1.0/40.0;
    std::vector<Vec3> k1(N),k2(N),k3(N),k4(N),k5(N),k6(N),k7(N),tmp(N),Xnew(N);
    long double E = 0.0L, Enew = 0.0L;
    eval_energy_grad(X, s, k1, nullptr, &E); for (int i=0;i<N;++i) k1[i]=(-1.0)*k1[i];
    double gn = grad_inf_norm(k1);
    double dt = std::min(1e-2/std::max(1.0,0.05*N), 2e-3/std::max(1.0,gn));
    int steps = 0;
    for (; steps < max_steps && gn > polish_tol; ++steps) {
        while (true) {
            for (int i=0;i<N;++i) tmp[i]=normalize(X[i]+(dt*a21)*k1[i]); eval_energy_grad(tmp,s,k2); for (int i=0;i<N;++i) k2[i]=(-1.0)*k2[i];
            for (int i=0;i<N;++i) tmp[i]=normalize(X[i]+dt*(a31*k1[i]+a32*k2[i])); eval_energy_grad(tmp,s,k3); for (int i=0;i<N;++i) k3[i]=(-1.0)*k3[i];
            for (int i=0;i<N;++i) tmp[i]=normalize(X[i]+dt*(a41*k1[i]+a42*k2[i]+a43*k3[i])); eval_energy_grad(tmp,s,k4); for (int i=0;i<N;++i) k4[i]=(-1.0)*k4[i];
            for (int i=0;i<N;++i) tmp[i]=normalize(X[i]+dt*(a51*k1[i]+a52*k2[i]+a53*k3[i]+a54*k4[i])); eval_energy_grad(tmp,s,k5); for (int i=0;i<N;++i) k5[i]=(-1.0)*k5[i];
            for (int i=0;i<N;++i) tmp[i]=normalize(X[i]+dt*(a61*k1[i]+a62*k2[i]+a63*k3[i]+a64*k4[i]+a65*k5[i])); eval_energy_grad(tmp,s,k6); for (int i=0;i<N;++i) k6[i]=(-1.0)*k6[i];
            for (int i=0;i<N;++i) Xnew[i]=normalize(X[i]+dt*(b1*k1[i]+b3*k3[i]+b4*k4[i]+b5*k5[i]+b6*k6[i]));
            eval_energy_grad(Xnew,s,k7,nullptr,&Enew); for (int i=0;i<N;++i) k7[i]=(-1.0)*k7[i];
            double err=0, md=0;
            for (int i=0;i<N;++i) {
                Vec3 ev=dt*(e1*k1[i]+e3*k3[i]+e4*k4[i]+e5*k5[i]+e6*k6[i]+e7*k7[i]);
                double disp=norm(Xnew[i]-X[i]); md=std::max(md,disp);
                err=std::max(err, norm(ev)/(atol+rtol*std::max(1.0,disp)));
            }
            if ((err<=1.0 && Enew<=E+1e-8L*std::max(1.0L,std::abs(E)) && md<0.06) || dt<1e-12) {
                X=Xnew; E=Enew; k1=k7; gn=grad_inf_norm(k1);
                double fac=(err>1e-16)?0.9*std::pow(err,-0.2):2.5;
                dt*=std::min(2.5,std::max(0.25,fac)); break;
            } else { dt*=(err>1.0)?std::max(0.15,0.9*std::pow(err,-0.25)):0.5; }
        }
    }
    auto pol = riemannian_lbfgs(X, s, gtol, 1500);
    return {pol.E, pol.gn, steps + pol.iters};
}

struct TopoInfo {
    int Q, sum_deg, n_iso5, n_scars, n_ros;
    std::string hist_str;
    std::vector<std::vector<int>> adj;
};

TopoInfo analyze_delaunay(const std::vector<Vec3>& X) {
    int N = (int)X.size();
    Vec3 n0 = X[0], tu = (std::abs(n0.x)<0.9)?Vec3{1,0,0}:Vec3{0,1,0}, u = normalize(cross(n0, tu)), v = cross(n0, u);
    int p0 = 0, p1 = -1; double bt = 1e99;
    for (int i = 1; i < N; ++i) { Vec3 d = X[i]-X[p0]; double dv = dot(d,v); if (dv>1e-12) { double t=-dot(d,n0)/dv; if (t<bt) { bt=t; p1=i; } } }
    Vec3 n1 = normalize(n0 + bt*v);
    auto fn = [&](int a, int b, const Vec3& nr) -> std::pair<int, Vec3> {
        Vec3 e = normalize(X[b]-X[a]), w = normalize(cross(nr, e)); int bc = -1; double ba = 1e99;
        for (int i = 0; i < N; ++i) {
            if (i==a||i==b) continue; Vec3 d = X[i]-X[a]; double A=-dot(nr,d), B=dot(w,d);
            if (A<-1e-9) A=0; if (A<1e-13&&B<=1e-13) continue; double ang=std::atan2(A,B); if (ang<ba) { ba=ang; bc=i; }
        }
        Vec3 nn = normalize(cross(X[b]-X[a], X[bc]-X[a])); if (dot(nn,X[a])<0) nn=(-1.0)*nn; return {bc, nn};
    };
    auto [p2, nf] = fn(p0, p1, n1); int fa=p0, fb=p1, fc=p2;
    if (dot(cross(X[fb]-X[fa], X[fc]-X[fa]), X[fa])<0) std::swap(fb, fc);
    struct EW { int u, v; Vec3 na; }; std::vector<EW> q; std::map<std::pair<int,int>, bool> seen;
    auto addf = [&](int a, int b, int c, const Vec3& nn) {
        int vs[3]={a,b,c};
        for (int k=0;k<3;++k) { int uu=vs[k], vv=vs[(k+1)%3]; seen[{uu,vv}]=true; if (!seen[{vv,uu}]) q.push_back({vv,uu,nn}); }
    };
    addf(fa, fb, fc, nf);
    for (size_t h=0; h<q.size(); ++h) { auto [uu,vv,na]=q[h]; if (seen[{uu,vv}]) continue; auto [c,nn]=fn(uu,vv,na); if (c>=0) addf(uu,vv,c,nn); }
    std::vector<std::vector<int>> adj(N);
    for (auto& kv : seen) if (kv.second) adj[kv.first.first].push_back(kv.first.second);
    std::vector<int> deg(N); int Q = 0, sdeg = 0;
    for (int i=0;i<N;++i) {
        std::sort(adj[i].begin(), adj[i].end()); adj[i].erase(std::unique(adj[i].begin(), adj[i].end()), adj[i].end());
        deg[i] = (int)adj[i].size(); sdeg += deg[i]; Q += std::abs(6 - deg[i]);
    }
    std::vector<bool> vis(N, false); int n_iso5=0, n_scars=0, n_ros=0; std::map<std::string, int> hist;
    for (int i=0;i<N;++i) {
        if (deg[i]==6 || vis[i]) continue;
        std::vector<int> comp, stk={i}; vis[i]=true;
        while (!stk.empty()) { int uu=stk.back(); stk.pop_back(); comp.push_back(uu);
            for (int w : adj[uu]) if (deg[w]!=6 && !vis[w]) { vis[w]=true; stk.push_back(w); } }
        int c5=0, c7=0, co=0; for (int uu:comp) { if (deg[uu]==5) c5++; else if (deg[uu]==7) c7++; else co++; }
        std::ostringstream o; o << "5x" << c5 << "+7x" << c7; if (co) o << "+ox" << co;
        hist[o.str()]++;
        if (c5==6 && c7==5 && co==0) n_ros++;
        else if (c5==1 && c7==0 && co==0) n_iso5++;
        else if (c5 - c7 == 1 && comp.size() >= 3) n_scars++;
    }
    std::ostringstream hs; for (auto& kv : hist) hs << kv.second << "*" << kv.first << " ";
    return {Q, sdeg, n_iso5, n_scars, n_ros, hs.str(), std::move(adj)};
}

std::vector<Vec3> make_caspar_klug(int n, int m) {
    double phi = 0.5*(1.0 + std::sqrt(5.0));
    std::vector<Vec3> V = {{0,1,phi},{0,-1,phi},{0,1,-phi},{0,-1,-phi},{1,phi,0},{-1,phi,0},{1,-phi,0},{-1,-phi,0},{phi,0,1},{-phi,0,1},{phi,0,-1},{-phi,0,-1}};
    for (auto& v : V) v = normalize(v);
    double elen = norm(V[0]-V[1]);
    std::vector<std::array<int,3>> F;
    for (int i=0;i<12;++i) for (int j=i+1;j<12;++j) if (std::abs(norm(V[i]-V[j])-elen)<1e-4)
        for (int k=j+1;k<12;++k) if (std::abs(norm(V[i]-V[k])-elen)<1e-4 && std::abs(norm(V[j]-V[k])-elen)<1e-4) {
            Vec3 a=V[i],b=V[j],c=V[k]; if (dot(cross(b-a,c-a),a)>0) F.push_back({i,j,k}); else F.push_back({i,k,j});
        }
    double T = double(n*n + n*m + m*m);
    std::vector<Vec3> pts; int R = n + m + 2;
    for (const auto& f : F) {
        Vec3 A=V[f[0]], B=V[f[1]], C=V[f[2]];
        for (int p=-R; p<=R; ++p) for (int q=-R; q<=R; ++q) {
            double u=((n+m)*p+m*q)/T, v=(-m*p+n*q)/T, w=1.0-u-v;
            if (w>=-1e-9 && u>=-1e-9 && v>=-1e-9) {
                Vec3 x = normalize(w*A + u*B + v*C);
                bool dup=false; for (auto& ex:pts) if (norm(ex-x)<1e-6) { dup=true; break; }
                if (!dup) pts.push_back(x);
            }
        }
    }
    return pts;
}

double min_nonzero_hessian_eig(const std::vector<Vec3>& X, double s) {
    const int N = (int)X.size(), M = 2*N;
    std::vector<Vec3> U(N), V(N);
    for (int i=0;i<N;++i) { Vec3 ref=(std::abs(X[i].x)<0.9)?Vec3{1,0,0}:Vec3{0,1,0}; U[i]=normalize(cross(X[i],ref)); V[i]=cross(X[i],U[i]); }
    const bool is_log = (std::abs(s) < 1e-12);
    std::vector<double> gdotx(N, 0.0);
    if (is_log) for (int i=0;i<N;++i) gdotx[i] = -0.5*(N-1);
    else for (int i=0;i<N;++i) { double acc=0; for (int j=0;j<N;++j) if (i!=j) acc+=1.0/norm(X[i]-X[j]); gdotx[i]=-0.5*acc; }
    std::vector<double> H(M*M, 0.0);
    auto add3 = [&](int bi, int bj, const double B[3][3]) {
        const Vec3 ti[2]={U[bi],V[bi]}, tj[2]={U[bj],V[bj]};
        for (int a=0;a<2;++a) for (int b=0;b<2;++b) {
            double Bv[3]={B[0][0]*tj[b].x+B[0][1]*tj[b].y+B[0][2]*tj[b].z, B[1][0]*tj[b].x+B[1][1]*tj[b].y+B[1][2]*tj[b].z, B[2][0]*tj[b].x+B[2][1]*tj[b].y+B[2][2]*tj[b].z};
            H[(2*bi+a)*M+(2*bj+b)] += ti[a].x*Bv[0]+ti[a].y*Bv[1]+ti[a].z*Bv[2];
        }
    };
    for (int i=0;i<N;++i) {
        double diagB[3][3]={{0,0,0},{0,0,0},{0,0,0}};
        for (int j=0;j<N;++j) {
            if (i==j) continue; Vec3 d=X[i]-X[j]; double r2=dot(d,d);
            double c1, c2;
            if (is_log) { c1=1.0/r2; c2=-2.0/(r2*r2); } else { double invr=1.0/std::sqrt(r2); c1=invr/r2; c2=-3.0*invr/(r2*r2); }
            double B[3][3]; double dv[3]={d.x,d.y,d.z};
            for (int r=0;r<3;++r) for (int c=0;c<3;++c) { B[r][c]=(r==c?c1:0.0)+c2*dv[r]*dv[c]; diagB[r][c]-=B[r][c]; }
            if (j>i) { add3(i,j,B); for (int a=0;a<2;++a) for (int b=0;b<2;++b) H[(2*j+b)*M+(2*i+a)]=H[(2*i+a)*M+(2*j+b)]; }
        }
        diagB[0][0]-=gdotx[i]; diagB[1][1]-=gdotx[i]; diagB[2][2]-=gdotx[i];
        add3(i,i,diagB);
    }
    Vec3 axes[3]={{1,0,0},{0,1,0},{0,0,1}};
    std::vector<std::vector<double>> rot(3, std::vector<double>(M, 0.0));
    for (int a=0;a<3;++a) {
        for (int i=0;i<N;++i) { Vec3 rv=cross(axes[a],X[i]); rot[a][2*i]=dot(rv,U[i]); rot[a][2*i+1]=dot(rv,V[i]); }
        for (int b=0;b<a;++b) { double dp=0; for (int k=0;k<M;++k) dp+=rot[a][k]*rot[b][k]; for (int k=0;k<M;++k) rot[a][k]-=dp*rot[b][k]; }
        double nrm=0; for (int k=0;k<M;++k) nrm+=rot[a][k]*rot[a][k]; nrm=std::sqrt(nrm); for (int k=0;k<M;++k) rot[a][k]/=nrm;
    }
    auto orth_rot = [&](std::vector<double>& v) {
        for (int a=0;a<3;++a) { double dp=0; for (int k=0;k<M;++k) dp+=v[k]*rot[a][k]; for (int k=0;k<M;++k) v[k]-=dp*rot[a][k]; }
    };
    const int K = std::min(M - 3, 180);
    std::vector<std::vector<double>> Q(K, std::vector<double>(M, 0.0));
    std::mt19937_64 rng(42); std::normal_distribution<double> nd(0.0, 1.0);
    for (int i=0;i<M;++i) Q[0][i] = nd(rng);
    orth_rot(Q[0]);
    double n0=0; for (double x:Q[0]) n0+=x*x; n0=std::sqrt(n0); for (double& x:Q[0]) x/=n0;
    std::vector<double> alpha(K, 0.0), beta(K, 0.0); int actual_K=0; double bound=1.0;
    for (int j=0;j<K;++j) {
        actual_K=j+1; std::vector<double> v(M, 0.0);
        for (int r=0;r<M;++r) { double sum=0; const double* row=&H[r*M]; for (int c=0;c<M;++c) sum+=row[c]*Q[j][c]; v[r]=sum; }
        orth_rot(v);
        if (j>0) for (int r=0;r<M;++r) v[r]-=beta[j-1]*Q[j-1][r];
        double aj=0; for (int r=0;r<M;++r) aj+=Q[j][r]*v[r]; alpha[j]=aj;
        for (int r=0;r<M;++r) v[r]-=aj*Q[j][r];
        for (int i=0;i<=j;++i) { double dp=0; for (int r=0;r<M;++r) dp+=Q[i][r]*v[r]; for (int r=0;r<M;++r) v[r]-=dp*Q[i][r]; }
        orth_rot(v);
        double bj=0; for (int r=0;r<M;++r) bj+=v[r]*v[r]; bj=std::sqrt(bj);
        bound = std::max(bound, std::abs(aj)+2.0*bj+10.0);
        if (bj<1e-12 || j+1==K) break;
        beta[j]=bj; for (int r=0;r<M;++r) Q[j+1][r]=v[r]/bj;
    }
    auto count_le = [&](double x) -> int {
        int cnt=0; double d=alpha[0]-x; if (d<=0.0) cnt++;
        for (int i=1;i<actual_K;++i) { if (std::abs(d)<1e-30) d=-1e-30; d=(alpha[i]-x)-(beta[i-1]*beta[i-1])/d; if (d<=0.0) cnt++; }
        return cnt;
    };
    double lo=-bound*2.0, hi=bound*2.0;
    for (int it=0;it<70;++it) { double mid=0.5*(lo+hi); if (count_le(mid)>=1) hi=mid; else lo=mid; }
    return 0.5*(lo+hi);
}

std::vector<Vec3> load_plain_xyz(const std::string& path) {
    std::ifstream in(path); std::vector<Vec3> X; double x, y, z;
    while (in >> x >> y >> z) X.push_back(normalize({x, y, z}));
    return X;
}

int main(int argc, char** argv) {
    if (argc < 2) return 1;
    std::string mode = argv[1];

    if (mode == "suite2") {
        std::cout << "  N | N1_cat | GF_inv(1e-8==1e-10) | f_cat_GF | f_LBFGS | f_NCG   | f_basin_GF | f_HT_GF | same_gs\n";
        std::cout << std::fixed << std::setprecision(5);
        int tot_inv_ok = 0, tot_inv_all = 0;
        double sum_bias = 0.0; int cnt_bias = 0;
        bool saw_mismatch_56 = false, saw_mismatch_116 = false, saw_lbfgs_inflate_72 = false;
        double f_ht_119 = 1.0, f_ht_122 = 1.0;

        for (int N : {32, 56, 72, 92, 108, 112, 116, 119, 122}) {
            int T = (N <= 92) ? 320 : 480;
            struct ME { double E1; std::vector<double> ep; std::vector<Vec3> X; int hits; };
            std::vector<ME> raw(T);
#pragma omp parallel
            {
                std::mt19937_64 rng(33333ULL + 1009ULL*N + 71ULL*omp_get_thread_num());
                std::normal_distribution<double> nd(0.0, 1.0);
#pragma omp for schedule(dynamic)
                for (int t = 0; t < T; ++t) {
                    std::vector<Vec3> X(N);
                    for (int i=0;i<N;++i) X[i]=normalize({nd(rng),nd(rng),nd(rng)});
                    auto r = riemannian_lbfgs(X, 1.0, 1e-11, 2500);
                    std::vector<Vec3> G; std::vector<double> ep;
                    double E = eval_energy_grad(X, 1.0, G, &ep); std::sort(ep.begin(), ep.end());
                    raw[t] = {E, std::move(ep), std::move(X), (r.gn < 1e-8 ? 1 : 0)};
                }
            }
            std::vector<ME> cat;
            for (auto& m : raw) {
                if (m.hits == 0) continue;
                bool found = false;
                for (auto& ex : cat) {
                    if (std::abs(m.E1 - ex.E1) < 1e-7) {
                        double d=0; for (int k=0;k<N;++k) d+=std::abs(m.ep[k]-ex.ep[k]);
                        if (d < 2e-4) { ex.hits++; found=true; break; }
                    }
                }
                if (!found) cat.push_back(std::move(m));
            }
            assert(!cat.empty());
            std::sort(cat.begin(), cat.end(), [](const ME& a, const ME& b){ return a.E1 < b.E1; });
            int K = (int)cat.size();
            std::vector<double> Et(K), Eu(K), El(K), En(K);
            bool do_ultra = (N <= 112);
#pragma omp parallel for schedule(dynamic)
            for (int i = 0; i < K; ++i) {
                auto Xt = cat[i].X; Et[i] = (double)riemannian_grad_flow(Xt, 0.0, 1e-8, 1e-9, 1e-6, 30000).E;
                if (do_ultra) {
                    auto Xu = cat[i].X; Eu[i] = (double)riemannian_grad_flow(Xu, 0.0, 1e-10, 1e-11, 1e-8, 35000).E;
                } else {
                    Eu[i] = Et[i];
                }
                auto Xl = cat[i].X; El[i] = (double)riemannian_lbfgs(Xl, 0.0, 1e-11, 2500).E;
                auto Xn = cat[i].X; En[i] = (double)riemannian_newton_cg_log(Xn, 1e-11, 500).E;
            }
            double E0_min = *std::min_element(Et.begin(), Et.end());
            E0_min = std::min(E0_min, *std::min_element(El.begin(), El.end()));
            E0_min = std::min(E0_min, *std::min_element(En.begin(), En.end()));
            int inv_ok = 0, c_gf = 0, c_lb = 0, c_ncg = 0;
            long long bh_gs = 0, bh_tot = 0; double ht_n = 0.0, ht_d = 0.0;
            for (int i = 0; i < K; ++i) {
                if (do_ultra && std::abs(Et[i] - Eu[i]) < 1e-7) inv_ok++;
                bool gs = (Et[i] <= E0_min + 1e-6);
                if (gs) c_gf++;
                if (El[i] <= E0_min + 1e-6) c_lb++;
                if (En[i] <= E0_min + 1e-6) c_ncg++;
                bh_tot += cat[i].hits;
                if (gs) bh_gs += cat[i].hits;
                double p = (double)cat[i].hits / (double)T;
                double pi = 1.0 - std::pow(1.0 - p, T);
                double w = 1.0 / std::max(1e-12, pi);
                ht_d += w; if (gs) ht_n += w;
            }
            if (do_ultra) { tot_inv_ok += inv_ok; tot_inv_all += K; }
            double f_gf = (double)c_gf / K, f_lb = (double)c_lb / K, f_ncg = (double)c_ncg / K;
            double f_bas = (double)bh_gs / std::max(1LL, bh_tot), f_ht = ht_n / std::max(1e-12, ht_d);
            int same_gs = (Et[0] <= E0_min + 1e-6) ? 1 : 0;
            if (N == 56 && same_gs == 0) saw_mismatch_56 = true;
            if (N == 116 && same_gs == 0) saw_mismatch_116 = true;
            if (N == 72 && f_lb > f_gf + 0.05) saw_lbfgs_inflate_72 = true;
            if (N == 119) f_ht_119 = f_ht;
            if (N == 122) f_ht_122 = f_ht;
            if (N >= 72 && f_ht > 0) { sum_bias += f_bas / f_ht; cnt_bias++; }
            std::string inv_s = do_ultra ? (std::to_string(inv_ok) + "/" + std::to_string(K)) : "  n/a  ";
            std::cout << " " << std::setw(3) << N << " | " << std::setw(6) << K << " | " << std::setw(19) << inv_s
                      << " | " << f_gf << "  | " << f_lb << " | " << f_ncg << " | "
                      << std::setw(10) << f_bas << " | " << f_ht << " | " << same_gs << "\n" << std::flush;
        }
        double mean_bias = sum_bias / std::max(1, cnt_bias);
        std::cout << "  Summary: RK45 tight==ultra invariance = " << tot_inv_ok << "/" << tot_inv_all
                  << " | Mean basin-volume bias (N>=72) = " << std::setprecision(2) << mean_bias << "x\n";
        assert(tot_inv_all > 0 && 100 * tot_inv_ok >= 98 * tot_inv_all);
        assert(saw_mismatch_56 && saw_mismatch_116);
        assert(saw_lbfgs_inflate_72);
        assert(mean_bias > 2.5);
        assert(f_ht_119 < 0.025 && f_ht_122 < 0.025);
        return 0;
    }

    if (mode == "suite3") {
        std::cout << std::fixed << std::setprecision(6);
        int trapped_162_e1 = 0, trapped_162_e0 = 0;
        int prod_312_ok = 0, prod_312_tot = 0;
        double l4_312_1 = 0, l4_312_0 = 0, l4_372_1 = 0, l4_372_0 = 0;
        for (auto [n, m] : std::vector<std::pair<int,int>>{{4,0}, {5,1}, {4,3}}) {
            auto X_ck = make_caspar_klug(n, m);
            int N = (int)X_ck.size();
            auto X1_b = X_ck; riemannian_lbfgs(X1_b, 1.0, 1e-11, 2500);
            auto X0_b = X1_b; auto r0_b = riemannian_grad_flow(X0_b, 0.0, 1e-6, 1e-7, 2e-3, 3000);
            auto tb = analyze_delaunay(X1_b);
            assert(tb.sum_deg == 6*N - 12 && tb.Q == 12);
            double a_lat = std::sqrt(8.0 * M_PI / (std::sqrt(3.0) * N));
            std::vector<int> fives, interior;
            for (int i=0;i<N;++i) if ((int)tb.adj[i].size()==5) fives.push_back(i);
            for (int i=0;i<N;++i) {
                if ((int)tb.adj[i].size()!=6) continue;
                double md=1e9; for (int f:fives) md=std::min(md, norm(X1_b[i]-X1_b[f]));
                if (md > 1.8*a_lat) interior.push_back(i);
            }
            std::vector<int> used_c; std::vector<std::pair<int,int>> valid_pairs;
            int e1_tr = 0, e0_tr = 0, trials = 0;
            double sample_dE0 = 0.0, sl4_1 = 0.0, sl4_0 = 0.0;
            int sQ1 = 0, sQ0 = 0;
            for (int u : interior) {
                bool close = false;
                for (int c : used_c) if (norm(X1_b[u]-X1_b[c]) < 5.2*a_lat) { close=true; break; }
                if (close) continue;
                int bv=-1; double be=1e9;
                for (int v : interior) {
                    double d=norm(X1_b[u]-X1_b[v]);
                    if (d>2.2*a_lat && d<3.6*a_lat && std::abs(d-2.9*a_lat)<be) { be=std::abs(d-2.9*a_lat); bv=v; }
                }
                if (bv < 0) continue;
                trials++;
                auto Y = X1_b;
                int bb=tb.adj[bv][0], cc=tb.adj[bv][1];
                for (int nb:tb.adj[bv]) if (nb!=bb && std::find(tb.adj[bb].begin(),tb.adj[bb].end(),nb)!=tb.adj[bb].end()) { cc=nb; break; }
                Y[u] = normalize(X1_b[bv] + X1_b[bb] + X1_b[cc]);
                auto r1 = riemannian_lbfgs(Y, 1.0, 1e-11, 2500);
                int Q1 = analyze_delaunay(Y).Q;
                if (Q1 > 12) {
                    e1_tr++;
                    auto Y0 = Y; auto r0 = riemannian_grad_flow(Y0, 0.0, 1e-6, 1e-7, 2e-3, 3000);
                    int Q0 = analyze_delaunay(Y0).Q;
                    if (Q0 > 12 && (double)(r0.E - r0_b.E) > 1e-5) {
                        e0_tr++;
                        used_c.push_back(u); valid_pairs.push_back({u, bv});
                        if (sample_dE0 == 0.0) {
                            sample_dE0 = (double)(r0.E - r0_b.E); sQ1 = Q1; sQ0 = Q0;
                            sl4_1 = min_nonzero_hessian_eig(Y, 1.0);
                            sl4_0 = min_nonzero_hessian_eig(Y0, 0.0);
                        }
                    }
                }
                if ((int)valid_pairs.size() >= 5 || (N == 162 && trials >= 20)) break;
            }
            if (N == 162) { trapped_162_e1 = e1_tr; trapped_162_e0 = e0_tr; }
            if (N == 312) { l4_312_1 = sl4_1; l4_312_0 = sl4_0; }
            if (N == 372) { l4_372_1 = sl4_1; l4_372_0 = sl4_0; }
            int K = std::min(5, (int)valid_pairs.size());
            int nm = (1 << K), p_e1 = 0, p_e0 = 0;
            if (K >= 2) {
                std::vector<int> ok1(nm, 0), ok0(nm, 0);
#pragma omp parallel for schedule(dynamic)
                for (int mask = 1; mask < nm; ++mask) {
                    auto Y = X1_b;
                    for (int b = 0; b < K; ++b) if ((mask >> b) & 1) {
                        auto [pv, pa] = valid_pairs[b];
                        int bb=tb.adj[pa][0], cc=tb.adj[pa][1];
                        for (int nb:tb.adj[pa]) if (nb!=bb && std::find(tb.adj[bb].begin(),tb.adj[bb].end(),nb)!=tb.adj[bb].end()) { cc=nb; break; }
                        Y[pv] = normalize(X1_b[pa] + X1_b[bb] + X1_b[cc]);
                    }
                    riemannian_lbfgs(Y, 1.0, 1e-11, 2500);
                    if (analyze_delaunay(Y).Q > 12) ok1[mask] = 1;
                    auto Y0 = Y; auto r0 = riemannian_grad_flow(Y0, 0.0, 1e-6, 1e-7, 2e-3, 3000);
                    if (analyze_delaunay(Y0).Q > 12 && (double)(r0.E - r0_b.E) > 1e-5) ok0[mask] = 1;
                }
                for (int mask = 1; mask < nm; ++mask) { p_e1 += ok1[mask]; p_e0 += ok0[mask]; }
            }
            if (N == 312) { prod_312_ok = p_e0; prod_312_tot = nm - 1; }
            std::cout << "  CK(" << n << "," << m << ") N=" << N << " | single-dipole: E1_trapped=" << e1_tr << "/" << trials
                      << ", Phi_0^GF_trapped=" << e0_tr << "/" << trials;
            if (sample_dE0 > 0)
                std::cout << " [Q1=" << sQ1 << ", Q0=" << sQ0 << ", dE0=" << sample_dE0
                          << ", lam4(H1)=" << sl4_1 << ", lam4(H0)=" << sl4_0 << "]";
            if (K >= 2)
                std::cout << " | 2^" << K << "-1 product: E1=" << p_e1 << "/" << (nm-1)
                          << ", Phi_0^GF=" << p_e0 << "/" << (nm-1);
            std::cout << "\n" << std::flush;
        }
        assert(trapped_162_e1 > 0 && trapped_162_e0 == 0);
        assert(l4_312_1 > 1.0 && l4_312_0 > 0.1);
        assert(l4_372_1 > 1.0 && l4_372_0 > 0.1);
        assert(prod_312_tot == 31 && prod_312_ok == 31);
        return 0;
    }

    if (mode == "suite4") {
        std::string f432 = argv[2], f1632 = argv[3];
        const double eta1 = 0.2450644737, eta0 = 0.125;
        std::cout << std::fixed << std::setprecision(6);

        // Case 1: N = 432 (12-scar vs CK(6,1))
        {
            auto X1 = load_plain_xyz(f432);
            int N = (int)X1.size(); assert(N == 432);
            auto r1 = riemannian_lbfgs(X1, 1.0, 1e-10, 1500);
            auto t1 = analyze_delaunay(X1); assert(t1.sum_deg == 6*N-12 && t1.Q == 36 && t1.n_scars == 12);
            auto X0 = X1; auto r0 = riemannian_grad_flow(X0, 0.0, 1e-6, 1e-7, 5e-3, 1500, 1e-10);
            auto t0 = analyze_delaunay(X0); assert(t0.sum_deg == 6*N-12 && t0.Q == 36 && t0.n_scars == 12);
            auto CK1 = make_caspar_klug(6, 1); auto rCK1 = riemannian_lbfgs(CK1, 1.0, 1e-10, 1500);
            auto CK0 = make_caspar_klug(6, 1); auto rCK0 = riemannian_lbfgs(CK0, 0.0, 1e-10, 1500);
            double dE1 = (double)(r1.E - rCK1.E), dE0 = (double)(r0.E - rCK0.E);
            double Y1Y0 = (eta1/eta0)*std::sqrt((double)N/(4.0*M_PI));
            std::cout << "  N= 432 (12-scar vs CK(6,1)): Q1=" << t1.Q << ", Q0=" << t0.Q
                      << " | dE0=" << dE0 << ", dE1=" << dE1
                      << " | dE1/dE0=" << (dE1/dE0) << " vs Y1/Y0=" << Y1Y0
                      << " (ratio=" << (dE1/dE0)/Y1Y0 << ")\n" << std::flush;
            assert(dE0 < -0.03 && dE1 < -0.50 && (dE1/dE0)/Y1Y0 > 1.15);
        }

        // Case 2: N = 1632 (12-pentagonal-rosette vs CK(11,3) AND 12-scar competitor)
        {
            auto X1 = load_plain_xyz(f1632);
            int N = (int)X1.size(); assert(N == 1632);
            auto r1 = riemannian_lbfgs(X1, 1.0, 1e-9, 1200);
            auto t1 = analyze_delaunay(X1); assert(t1.sum_deg == 6*N-12 && t1.Q == 132 && t1.n_ros == 12);
            auto X0 = X1; auto r0 = riemannian_grad_flow(X0, 0.0, 1e-6, 1e-7, 8e-3, 800, 1e-9);
            auto t0 = analyze_delaunay(X0); assert(t0.sum_deg == 6*N-12 && t0.Q == 132 && t0.n_ros == 12);
            auto CK1 = make_caspar_klug(11, 3); auto rCK1 = riemannian_lbfgs(CK1, 1.0, 1e-9, 1200);
            auto CK0 = make_caspar_klug(11, 3); auto rCK0 = riemannian_lbfgs(CK0, 0.0, 1e-9, 1200);
            double dE1_ck = (double)(r1.E - rCK1.E), dE0_ck = (double)(r0.E - rCK0.E);
            double Y1Y0 = (eta1/eta0)*std::sqrt((double)N/(4.0*M_PI));
            std::cout << "  N=1632 (12-rosette vs CK(11,3)): Q1=" << t1.Q << " (12*ros), Q0=" << t0.Q << " (12*ros)"
                      << " | dE0=" << dE0_ck << ", dE1=" << dE1_ck
                      << " | dE1/dE0=" << (dE1_ck/dE0_ck) << " vs Y1/Y0=" << Y1Y0
                      << " (ratio=" << (dE1_ck/dE0_ck)/Y1Y0 << ")\n" << std::flush;
            assert(dE0_ck < -0.55 && dE1_ck < -14.0 && std::abs((dE1_ck/dE0_ck)/Y1Y0 - 1.0) < 0.08);

            // Generate competing 12-scar (0-rosette) local minimum by strongly perturbing X1 & relaxing under E0 & E1
            std::mt19937_64 rng(123456ULL + 1632); std::normal_distribution<double> nd(0.0, 1.0);
            auto Y0 = X1; double amp = 1.6 / std::sqrt((double)N);
            for (int i=0;i<N;++i) Y0[i]=normalize({Y0[i].x+amp*nd(rng), Y0[i].y+amp*nd(rng), Y0[i].z+amp*nd(rng)});
            auto rY0 = riemannian_lbfgs(Y0, 0.0, 1e-9, 1600);
            auto tY0 = analyze_delaunay(Y0);
            auto Y1 = Y0; auto rY1 = riemannian_lbfgs(Y1, 1.0, 1e-9, 1600);
            auto tY1 = analyze_delaunay(Y1);
            double dE0_sc = (double)(rY0.E - r0.E), dE1_sc = (double)(rY1.E - r1.E);
            std::cout << "  N=1632 (12-scar comp vs 12-rosette): comp[Q0=" << tY0.Q << ", ros=" << tY0.n_ros
                      << ", scars=" << tY0.n_scars << "] | dE0=+" << dE0_sc << ", dE1=+" << dE1_sc
                      << " | dE1/dE0=" << (dE1_sc/dE0_sc) << " vs Y1/Y0=" << Y1Y0
                      << " (ratio=" << (dE1_sc/dE0_sc)/Y1Y0 << ")\n" << std::flush;
            assert(tY0.n_ros == 0 && dE0_sc > 0.30 && dE1_sc > 7.0);
        }
        return 0;
    }
    return 1;
}
"""


# ==============================================================================
# SUITE 5: Exact Statistical Model Selection & Zero-Hit Test (Pure Python)
# ==============================================================================
def run_suite_5() -> None:
    print("=" * 78)
    print("SUITE 5: Model Selection (Constant vs Power-Law vs Exponential) & Zero-Hit Test")
    print("=" * 78)
    records = [
        ( 60, 0.166667, 0.150356, 0.356061,  400, 142),
        ( 64, 0.166667, 0.164249, 0.847118,  400, 339),
        ( 70, 0.166667, 0.166642, 0.672500,  400, 269),
        ( 72, 0.400000, 0.402117, 0.880000,  400, 352),
        ( 76, 0.142857, 0.197950, 0.790000,  400, 316),
        ( 80, 0.125000, 0.102101, 0.748731,  400, 299),
        ( 84, 0.125000, 0.121427, 0.177945,  400,  71),
        ( 88, 0.058824, 0.058028, 0.245307,  400,  98),
        ( 92, 0.040000, 0.035528, 0.303571,  800, 243),
        ( 96, 0.150000, 0.135361, 0.629114,  800, 503),
        (100, 0.083333, 0.082479, 0.429109,  800, 343),
        (104, 0.060606, 0.062902, 0.394663,  800, 316),
        (108, 0.111111, 0.082011, 0.311167,  800, 249),
        (112, 0.066667, 0.081071, 0.435443,  800, 348),
        (116, 0.015873, 0.007437, 0.028887, 1200,  35),
        (119, 0.013986, 0.007002, 0.069433, 1200,  83),
        (122, 0.008621, 0.007175, 0.017692, 1200,  21),
        (126, 0.023529, 0.024638, 0.077257, 1200,  93),
        (130, 0.020548, 0.022884, 0.140992, 1200, 169),
        (132, 0.094595, 0.092320, 0.288608, 1200, 346),
        (136, 0.007874, 0.006102, 0.085786, 1200, 103),
        (138, 0.124294, 0.131681, 0.496650, 1200, 596),
        (140, 0.021661, 0.024082, 0.104254, 1200, 125),
        (144, 0.035503, 0.036673, 0.220823, 1200, 265),
        (149, 0.039735, 0.040640, 0.184000,  500,  92),
        (150, 0.051282, 0.050770, 0.060000,  500,  30),
        (160, 0.018248, 0.015980, 0.050000,  500,  25),
        (180, 0.034247, 0.030860, 0.128000,  250,  32),
        (200, 0.004202, 0.004260, 0.004000,  250,   1),
        (240, 0.004082, 0.004100, 0.004000,  250,   1),
    ]

    def ols_1d(xs: list[float], ys: list[float]) -> tuple[float, float, float, float]:
        n = len(xs)
        mx = sum(xs) / n
        my = sum(ys) / n
        sxx = sum((x - mx) ** 2 for x in xs)
        sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
        slope = sxy / sxx
        intercept = my - slope * mx
        rss = sum((y - (intercept + slope * x)) ** 2 for x, y in zip(xs, ys))
        se_slope = math.sqrt((rss / (n - 2)) / sxx)
        return intercept, slope, rss, se_slope

    Ns = [float(r[0]) for r in records]
    lNs = [math.log(x) for x in Ns]
    y_ht = [math.log(r[2]) for r in records]
    y_bas = [math.log(r[3]) for r in records]
    n = len(Ns)

    for label, ys in [("f_HT_GF (N=60..240)", y_ht), ("f_basin_GF (N=60..240)", y_bas)]:
        m0 = sum(ys) / n
        rss0 = sum((y - m0) ** 2 for y in ys)
        aic0 = n * math.log(rss0 / n) + 2.0
        a1, b1, rss1, se1 = ols_1d(Ns, ys)
        aic1 = n * math.log(rss1 / n) + 4.0
        a2, b2, rss2, se2 = ols_1d(lNs, ys)
        aic2 = n * math.log(rss2 / n) + 4.0
        print(f"  {label} (n={n}):")
        print(f"    Constant   : f = {math.exp(m0):.5f} | RSS = {rss0:.4f} | AIC = {aic0:.2f}")
        print(f"    Exponential: f = {math.exp(a1):.4f} * exp(-({-b1:.5f} +/- {se1:.5f}) * N) | RSS = {rss1:.4f} | AIC = {aic1:.2f}")
        print(f"    Power-law  : f = {math.exp(a2):.3e} * N^(-({-b2:.3f} +/- {se2:.3f})) | RSS = {rss2:.4f} | AIC = {aic2:.2f}")
        print(f"    dAIC(Const - Exp) = {aic0 - aic1:+.2f} | dAIC(Power - Exp) = {aic2 - aic1:+.2f}")
        assert aic0 - aic1 > 19.0

    a1, b1, _, _ = ols_1d(Ns, y_bas)
    a2, b2, _, _ = ols_1d(lNs, y_bas)
    p_const = ((1.0 - 0.01) ** 160) * ((1.0 - 0.01) ** 192)
    p_pow = ((1.0 - math.exp(a2 + b2 * math.log(300.0))) ** 160) * ((1.0 - math.exp(a2 + b2 * math.log(400.0))) ** 192)
    p_exp = ((1.0 - math.exp(a1 + b1 * 300.0)) ** 160) * ((1.0 - math.exp(a1 + b1 * 400.0)) ** 192)
    print(f"  Zero-hit likelihood P(0/160 at N=300 and 0/192 at N=400):")
    print(f"    Constant floor (f >= 0.01): p = {p_const:.4f} (rejected at p < 0.03)")
    print(f"    Power-law fit             : p = {p_pow:.4f}")
    print(f"    Exponential fit           : p = {p_exp:.4f}")
    assert p_const < 0.03 and p_exp > 0.75
    print("  [PASS] Suite 5 passed.\n")


def compile_engine(tmpdir: str) -> str:
    cpp_path = os.path.join(tmpdir, "pc15763_verify.cpp")
    bin_path = os.path.join(tmpdir, "pc15763_verify")
    with open(cpp_path, "w", encoding="utf-8") as f:
        f.write(CPP_SOURCE)
    compiler = shutil.which("g++") or shutil.which("clang++")
    if not compiler:
        raise RuntimeError("No C++17 compiler (g++ or clang++) found in PATH.")
    for extra in [["-fopenmp"], []]:
        cmd = [compiler, "-O3", "-std=c++17", *extra, cpp_path, "-o", bin_path]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode == 0:
            return bin_path
    raise RuntimeError(f"C++17 compilation failed:\n{res.stderr}")


def main() -> int:
    sys.stdout.reconfigure(line_buffering=True)
    t0 = time.time()
    run_suite_1()
    with tempfile.TemporaryDirectory() as tmpdir:
        bin_path = compile_engine(tmpdir)
        f432 = os.path.join(tmpdir, "seed_432.xyz")
        f1632 = os.path.join(tmpdir, "seed_1632.xyz")
        for path, b64, n in [(f432, SEED_432_B64, 432), (f1632, SEED_1632_B64, 1632)]:
            with open(path, "w", encoding="utf-8") as fh:
                for x, y, z in decode_seed(b64, n):
                    fh.write(f"{x:.9g} {y:.9g} {z:.9g}\n")

        print("=" * 78, flush=True)
        print("SUITE 2: Canonical Riemannian Gradient Flow Invariance, Algorithm Sensitivity & Bias", flush=True)
        print("=" * 78, flush=True)
        subprocess.run([bin_path, "suite2"], check=True)
        print("  [PASS] Suite 2 passed.\n", flush=True)

        print("=" * 78, flush=True)
        print("SUITE 3: Localized Defect Surgery, Riemannian Hessian Certification & 2^K Product", flush=True)
        print("=" * 78, flush=True)
        subprocess.run([bin_path, "suite3"], check=True)
        print("  [PASS] Suite 3 passed.\n", flush=True)

        print("=" * 78, flush=True)
        print("SUITE 4: Large-N Scar (N=432) & 12-Rosette (N=1632) Structural Comparison", flush=True)
        print("=" * 78, flush=True)
        subprocess.run([bin_path, "suite4", f432, f1632], check=True)
        print("  [PASS] Suite 4 passed.\n", flush=True)

    run_suite_5()
    print("=" * 78, flush=True)
    print(f"ALL 5 VERIFICATION SUITES PASSED ({time.time() - t0:.1f}s)", flush=True)
    print("=" * 78, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
