from verify_all import *
def crystal_bloch_hopf(phi: float, alpha: float, corner) -> Tuple[float, float, float, float]:
    """Return (Mc_cryst, omega_Hopf, Mc_drift, Mc_K_3star)."""
    Gs, a0, A1, b1, b2 = build_recip(phi)
    h0 = 0.0
    sum_drift = 0.0
    for gx, gy in Gs:
        g2 = gx * gx + gy * gy
        e = math.exp(-g2)
        h0 += g2 * e / (g2 + alpha)
        sum_drift += g2 * e / ((g2 + alpha) ** 2)
    h0 /= (2.0 * A1)
    sum_drift /= (2.0 * A1)
    Mc_drift = 1.0 / sum_drift
    K2 = (8.0 * PI / (3.0 * math.sqrt(3.0))) * phi
    Mc_K_3star = (K2 + alpha) / h0

    M_pt = (0.5 * b1[0], 0.5 * b1[1])
    K_pt = ((2.0 * b1[0] + b2[0]) / 3.0, (2.0 * b1[1] + b2[1]) / 3.0)
    q_list = []
    for k in range(1, 17):
        t = k / 16.0
        q_list.append((t * M_pt[0], t * M_pt[1]))
        q_list.append((t * K_pt[0], t * K_pt[1]))
        q_list.append(((1.0 - t) * M_pt[0] + t * K_pt[0], (1.0 - t) * M_pt[1] + t * K_pt[1]))

    best_Mc = float("inf")
    q_list=[K_pt if corner else M_pt]
    best_w = 0.0
    for qx, qy in q_list:
        xx = yy = xy = 0.0
        terms = []
        for gx, gy in Gs:
            px, py = qx + gx, qy + gy
            p2 = px * px + py * py
            gam = p2 + alpha
            ex = math.exp(-p2) / A1
            xx += px * px * ex / gam
            yy += py * py * ex / gam
            xy += px * py * ex / gam
            terms.append((px, py, gam, ex))
        xx -= h0
        yy -= h0
        evals, evecs = sym2x2_eigh(xx, xy, yy)
        for br in range(2):
            kappa = evals[br]
            if kappa <= 1e-12:
                continue
            ux, uy = evecs[br]
            wG = []
            w_sum = 0.0
            for px, py, gam, ex in terms:
                proj = px * ux + py * uy
                w = (proj * proj) * ex / gam
                wG.append((w, gam))
                w_sum += w
            if w_sum <= kappa:
                continue
            def f_re(w2: float) -> float:
                return sum(w * w2 / (g * g + w2) for w, g in wG) - kappa
            w2_hi = 1.0
            while f_re(w2_hi) < 0.0:
                w2_hi *= 4.0
            w2 = bisect_root(f_re, 0.0, w2_hi, tol=1e-11)
            AR = sum(w * g / (g * g + w2) for w, g in wG)
            Mc_h = 1.0 / AR
            if Mc_h < best_Mc:
                best_Mc = Mc_h
                best_w = math.sqrt(w2)
    return best_Mc, best_w, Mc_drift, Mc_K_3star



for alpha,phi,m in [(.1,.1068,31),(.1,.1357,41.33),(.1,.1714,62),(.1,.2123,103.33),(.1,.2645,206.67),(.02,.1246,30.27),(.5,.2255,196.16),(2,.2700,897.75),(.02,.1829,62),(.5,.1643,103.33)]:
    a,w,_,approx=crystal_bloch_hopf(phi,alpha,False)
    b,z,_,_=crystal_bloch_hopf(phi,alpha,True)
    print('alpha phi drive edge corner omega_edge omega_corner excess approximation',alpha,phi,m,*(round(x,5) for x in [a,b,w,z,b/a-1,approx]))
    assert a<b and abs(a/m-1)<.002
