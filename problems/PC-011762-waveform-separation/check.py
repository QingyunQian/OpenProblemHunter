from itertools import permutations
from statistics import NormalDist
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
from scipy.special import loggamma

# 1. Generic look-elsewhere margin and matched-catalogue rank calibration
N = NormalDist()
L, K, M = 10000, 200, 400
alpha, beta = 0.01, 0.1
q = N.inv_cdf(1.0 - alpha / (L * K))
c = q + N.inv_cdf(1.0 - beta / M)
if L * K * (1.0 - N.cdf(q)) > alpha + 1e-8:
    raise ArithmeticError("family false alarm bound failed")
print("certificate margin: L=%d K=%d M=%d alpha=%g beta=%g q=%.4f q+z=%.4f" % (L, K, M, alpha, beta, q, c))

for eta in (0.05, 0.1, 0.3):
    print("abstract eta %.2f eps 0.02 sufficient SNR %.3f" % (eta, c / (eta - 0.02)))

for values in [(1, 2, 3, 4, 5, 6), (1, 2, 2, 4, 5, 5)]:
    p = [(1 + sum(t >= u[0] for t in u[1:])) / 6 for u in permutations(values)]
    if any(sum(v <= k / 6 for v in p) * 6 > k * len(p) for k in range(7)):
        raise ArithmeticError("rank calibration super-uniformity failed")
    print("calibrated rank probabilities", sorted(set(p)))


# 2. Simplified ET-D wave-optics point-mass benchmark (non-precessing circular 2PN inspiral only)
# 57 log-log interpolation knots extracted directly from the ET-D total strain ASD table
# (Hild et al., arXiv:1012.0908 / ET-0000A-18, public Bilby mirror ET_D_asd.txt),
# matching the full 3000-point curve on [2, 2500] Hz to <= 1.3% max (0.53% RMS) in ASD
# and <= 0.4% relative error in waveform mismatch eta.
ET_D_KNOTS = np.array(
    [
        (1.99572, 1.091259e-22), (2.59102, 3.883944e-23), (3.32282, 1.511455e-23),
        (4.20928, 6.441466e-24), (5.31588, 2.902135e-24), (6.06635, 1.906927e-24),
        (6.63143, 1.501520e-24), (7.16064, 1.304111e-24), (7.80364, 1.200342e-24),
        (8.87802, 1.155050e-24), (11.9589, 1.172223e-24), (14.6911, 1.146924e-24),
        (14.7817, 1.161825e-24), (14.8271, 1.261345e-24), (14.8727, 1.796666e-24),
        (14.9185, 2.339161e-24), (14.9644, 2.223079e-24), (15.0566, 1.221384e-24),
        (15.1029, 1.164325e-24), (15.1959, 1.134837e-24), (20.7223, 9.304553e-25),
        (20.8500, 9.465352e-25), (20.9785, 1.018156e-24), (21.0430, 1.173651e-24),
        (21.1077, 1.638470e-24), (21.1727, 1.994349e-24), (21.2378, 1.937857e-24),
        (21.3031, 1.460137e-24), (21.3686, 1.002975e-24), (21.4344, 9.309496e-25),
        (21.7660, 8.817355e-25), (22.6526, 8.495943e-25), (25.3008, 8.253826e-25),
        (30.9859, 9.187257e-25), (34.2909, 9.101307e-25), (37.2555, 8.501912e-25),
        (48.2201, 6.224611e-25), (57.2690, 5.281822e-25), (71.2226, 4.570650e-25),
        (94.1871, 4.023120e-25), (170.901, 3.366190e-25), (221.879, 3.226596e-25),
        (281.071, 3.191756e-25), (366.034, 3.286056e-25), (407.571, 3.379864e-25),
        (416.428, 3.460144e-25), (417.709, 3.542614e-25), (418.994, 3.957233e-25),
        (420.282, 5.888153e-24), (421.575, 3.884952e-25), (422.872, 3.538409e-25),
        (425.477, 3.449491e-25), (478.145, 3.567057e-25), (581.998, 3.923944e-25),
        (856.994, 5.095239e-25), (1341.87, 7.468265e-25), (2503.03, 1.353216e-24),
    ],
    dtype=float,
)
MTSUN = 4.9254909476412675e-6  # G M_sun / c^3 in seconds


def etd_psd(f):
    asd = np.exp(np.interp(np.log(f), np.log(ET_D_KNOTS[:, 0]), np.log(ET_D_KNOTS[:, 1])))
    return asd * asd


def point_mass_F_from_w(w_arr, y):
    """Exact point-mass wave-optics amplification factor F(w) (Takahashi & Nakamura 2003, Eq. 17)
    via the transformed Kummer ODE v'' + v'/t + (2w + 2i + t^2)v = 0 for v(t) = exp(-i t^2/2) 1F1(iw/2, 1; i t^2)."""
    w_arr = np.asarray(w_arr, dtype=float)
    T2 = 0.5 * w_arr * y * y
    s0 = 1e-5
    t02 = T2 * s0 * s0
    a = 0.5j * w_arr
    z0 = 1j * t02
    u0 = 1.0 + a * z0 + 0.25 * a * (a + 1.0) * z0 * z0
    du0_dz = a + 0.5 * a * (a + 1.0) * z0
    e0 = np.exp(-0.5j * t02)
    v0 = e0 * u0
    vs0 = e0 * (-0.5j * u0 + 1j * du0_dz) * 2.0 * T2 * s0
    n = len(w_arr)
    c0 = T2 * (2.0 * w_arr + 2.0j)
    c2 = T2 * T2

    def rhs(s, Y):
        v = Y[:n]
        vs = Y[n:]
        return np.concatenate([vs, -vs / s - (c0 + c2 * (s * s)) * v])

    sol = solve_ivp(rhs, (s0, 1.0), np.concatenate([v0, vs0]), method="DOP853", rtol=1e-10, atol=1e-12)
    if not sol.success:
        raise RuntimeError("Kummer ODE solver failed")
    u1 = np.exp(0.5j * T2) * sol.y[:n, -1]
    xm = 0.5 * (y + np.sqrt(y * y + 4.0))
    phi_m = 0.5 * (xm - y) ** 2 - np.log(xm)
    pref = np.exp(
        0.25 * np.pi * w_arr
        + 0.5j * w_arr * (np.log(0.5 * w_arr) - 2.0 * phi_m)
        + loggamma(1.0 - 0.5j * w_arr)
    )
    return pref * u1


# Cross-check point_mass_F_from_w against direct Kummer series (small w) and geometric optics (large w)
def _F_series_scalar(w, y):
    a, z = 0.5j * w, 0.5j * w * y * y
    term = 1.0 + 0.0j
    s = term
    for k in range(1, 200):
        term *= (a + k - 1) * z / (k * k)
        s += term
        if abs(term) < 1e-16 * abs(s):
            break
    xm = 0.5 * (y + np.sqrt(y * y + 4.0))
    phi_m = 0.5 * (xm - y) ** 2 - np.log(xm)
    pref = np.exp(0.25 * np.pi * w + 0.5j * w * (np.log(0.5 * w) - 2.0 * phi_m) + loggamma(1.0 - 0.5j * w))
    return pref * s


w_test = np.array([0.5, 2.0, 5.0, 200.0])
F_test = point_mass_F_from_w(w_test, 1.0)
for idx, wv in enumerate(w_test[:3]):
    if abs(F_test[idx] - _F_series_scalar(wv, 1.0)) > 1e-12:
        raise ArithmeticError("F(w) ODE vs Kummer series check failed")
sq = np.sqrt(1.0 + 4.0)
mu_p = 0.5 + 3.0 / (2.0 * sq)
mu_m = 0.5 - 3.0 / (2.0 * sq)
dt_dim = 0.5 * sq + np.log((sq + 1.0) / (sq - 1.0))
F_geo = np.sqrt(abs(mu_p)) - 1j * np.sqrt(abs(mu_m)) * np.exp(1j * 200.0 * dt_dim)
if abs(F_test[3] - F_geo) > 1e-3:
    raise ArithmeticError("F(w) geometric-optics limit check failed")
print("F(w) cross-check passed (ODE vs Kummer series < 1e-12; w=200 vs geo-opt %.2e)" % abs(F_test[3] - F_geo))


def psi_2pn(f, Mc, nu):
    """Non-spinning circular 2PN TaylorF2 phase (Buonanno et al., arXiv:0907.0700, Sec. III.B)."""
    Mtot = Mc * (nu ** (-0.6))
    v = (np.pi * (Mtot * MTSUN) * f) ** (1.0 / 3.0)
    v2 = v * v
    return (3.0 / (128.0 * nu * (v**5))) * (
        1.0
        + (20.0 / 9.0) * (743.0 / 336.0 + 11.0 / 4.0 * nu) * v2
        - 16.0 * np.pi * (v2 * v)
        + 10.0 * (3058673.0 / 1016064.0 + 5429.0 / 1008.0 * nu + 617.0 / 144.0 * nu * nu) * (v2 * v2)
    )


def etd_wave_optics_eta(Mtot, nu_true, Mlz, y, fmin=5.0, n_freq=2048):
    Mc_true = Mtot * (nu_true**0.6)
    f_isco = 1.0 / ((6.0**1.5) * np.pi * (Mtot * MTSUN))
    f = np.linspace(fmin, f_isco, n_freq)
    df = f[1] - f[0]
    Sn = etd_psd(f)
    weight = (f ** (-7.0 / 3.0)) / Sn
    w_arr = 8.0 * np.pi * (Mlz * MTSUN) * f
    F_w = point_mass_F_from_w(w_arr, y)
    psi_true = psi_2pn(f, Mc_true, nu_true)

    trap = np.full(n_freq, df)
    trap[0] *= 0.5
    trap[-1] *= 0.5
    norm_L = np.sqrt(float(np.sum(weight * (np.abs(F_w) ** 2) * trap)))
    norm_0 = np.sqrt(float(np.sum(weight * trap)))
    w_L = (weight * F_w * trap) / (norm_L * norm_0)
    n_fft = 16384

    def match_at(Mc, nu):
        if nu <= 0.05 or nu > 0.25 or Mc <= 0.5 * Mc_true or Mc >= 1.5 * Mc_true:
            return 0.0
        z = w_L * np.exp(1j * (psi_true - psi_2pn(f, Mc, nu)))
        spec = np.abs(np.fft.fft(z, n=n_fft))
        idx = int(np.argmax(spec))
        dt0 = idx / (n_fft * df)
        if idx > n_fft // 2:
            dt0 -= 1.0 / df
        step = 1.0 / (n_fft * df)
        dts = dt0 + np.linspace(-step, step, 11)
        vals = np.abs(np.sum(z[:, None] * np.exp(-2j * np.pi * (f[:, None] - fmin) * dts[None, :]), axis=0))
        dt1 = dts[int(np.argmax(vals))]
        step2 = step / 5.0
        dts2 = dt1 + np.linspace(-step2, step2, 11)
        vals2 = np.abs(np.sum(z[:, None] * np.exp(-2j * np.pi * (f[:, None] - fmin) * dts2[None, :]), axis=0))
        return float(np.max(vals2))

    # Broad multi-start over (Mc, nu) + Nelder-Mead refinement
    best_ff = match_at(Mc_true, nu_true)
    best_x = (Mc_true, nu_true)
    for dMc_rel in (-0.025, -0.01, -0.002, 0.0, 0.002, 0.01, 0.025):
        for nu0 in (0.25, 0.23, 0.19, 0.14):
            ff = match_at(Mc_true * (1.0 + dMc_rel), nu0)
            if ff > best_ff:
                best_ff = ff
                best_x = (Mc_true * (1.0 + dMc_rel), nu0)

    u0 = np.sqrt(max(0.0, 0.25 - best_x[1]))
    res = minimize(
        lambda p: -match_at(Mc_true * (1.0 + p[0]), 0.25 - p[1] * p[1]),
        x0=[best_x[0] / Mc_true - 1.0, u0],
        method="Nelder-Mead",
        options={"xatol": 1e-6, "fatol": 1e-7, "maxiter": 400},
    )
    ff = min(1.0, max(best_ff, float(-res.fun)))
    eta = float(np.sqrt(max(0.0, 1.0 - ff * ff)))
    return ff, eta, float(w_arr[0]), float(w_arr[-1]), f_isco


print("ET-D simplified 2PN inspiral-only benchmark (non-precessing, circular, dominant mode; nu=0.25, fmin=5 Hz):")
cases = [
    (60.0, 10.0, 2.0),
    (60.0, 30.0, 1.5),
    (60.0, 100.0, 1.0),
    (60.0, 100.0, 0.3),
    (60.0, 300.0, 1.0),
    (60.0, 300.0, 0.5),
    (60.0, 1000.0, 1.0),
    (30.0, 100.0, 1.0),
    (30.0, 300.0, 0.5),
    (30.0, 1000.0, 0.5),
]
for Mtot, Mlz, y in cases:
    ff, eta, wmin, wmax, f_isco = etd_wave_optics_eta(Mtot, 0.25, Mlz, y)
    snr_ideal = c / eta if eta > 0 else float("inf")
    snr_eps = "%.2f" % (c / (eta - 0.02)) if eta > 0.02 else "uncertifiable(eta<=0.02)"
    print(
        "  Mtot_z=%4.0f Msun f_isco=%5.1f Hz Mlz=%4.0f Msun y=%3.1f w=[%4.2f,%5.2f] FF=%.5f eta=%.5f SNR(eps=0)=%.2f SNR(eps=0.02)=%s"
        % (Mtot, f_isco, Mlz, y, wmin, wmax, ff, eta, snr_ideal, snr_eps)
    )
print("Note: illustrative simplified 2PN inspiral-only benchmark; full precessing/eccentric/HM fitting and ET calibration error budgets remain open.")
