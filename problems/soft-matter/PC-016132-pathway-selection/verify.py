"""SPDX-License-Identifier: Apache-2.0
Synthetic equilibrium network. Units k_B = tau_0 = 1.
"""
import numpy as np

rng = np.random.default_rng(16132)
edges = [(0,1),(1,3),(0,2),(2,3),(1,2)]
B = np.array([np.eye(4)[i]-np.eye(4)[j] for i,j in edges]).T
v = np.array([.30,.41,1.15,1.20,.63])
g = np.array([1.,0.,0.,-1.])*np.sqrt(2)
b = g/4
r0 = np.array([.15,.15,1.,1.,.3])


def analyze(x, r):
    rates = r*np.exp(-x*v)
    lap = (B*rates)@B.T
    phi = np.linalg.solve(lap/4+np.ones((4,4)),b)
    current = rates*(B.T@phi)/4
    resistance = 4/rates
    assert np.max(abs(B@current-b)) < 1e-10
    tau = current@(resistance*current)
    w = current**2*resistance/tau
    mean = w@v
    variance = w@((v-mean)**2)
    q = v*current
    proj = q-(rates/4)*(B.T@np.linalg.solve(lap/4+np.ones((4,4)),B@q))
    shift = (resistance*proj)@proj/tau
    return tau, mean, variance, shift, lap


r0 *= analyze(0,r0)[0]
assert abs(analyze(0,r0)[0]-1)<1e-12
vc = analyze(0,r0)[1]
print("Hot-limit reference volume %.6f" % vc)
print("x tau weighted_mean variance twice_rerouting curvature")
for x in (0,1,2,3,4):
    tau,m,var,z,L = analyze(x,r0)
    curv = var-2*z
    h = 1e-3
    h2 = np.log([analyze(x+j*h,r0)[0] for j in (-1,0,1)])
    assert abs((h2[2]-h2[0])/(2*h)-m)<1e-6
    assert abs((h2[2]+h2[0]-2*h2[1])/(h*h)-curv)<1e-6
    print(x," ".join("%.6f" % t for t in (tau,m,var,2*z,curv)))

# Independent short holding records. Dwell times and outgoing edge
# counts identify rates at two calibration points, not at test points.
def observe(x):
    out = np.zeros(len(v))
    rate = r0*np.exp(-x*v)
    trials = 500000
    for i in range(4):
        ids = np.flatnonzero(B[i])
        total = rate[ids].sum()
        dwell = rng.gamma(trials, 1/total)
        out[ids] += rng.multinomial(trials,rate[ids]/total)/(2*dwell)
    return out


r1, r2 = observe(.5), observe(1.5)
vest = np.log(r1/r2)
print("estimated local volumes",*[round(u,4) for u in vest])
print("T measured_G predicted_E heldout_E shoving_E")
for T,G in [(0.8,1.6),(0.65,1.95),(0.55,2.2)]:
    # A harmonic fast strain coordinate with unit volume.
    meas = G*2000000/rng.chisquare(2000000)
    pred = r1*np.exp(-vest*(meas/T-.5))
    tp = b@np.linalg.solve((B*pred)@B.T/4+np.ones((4,4)),b)
    # Independent two-time equilibrium observations on a log-spaced grid.
    tau,_,_,_,L = analyze(G/T,r0)
    lam,U = np.linalg.eigh(L)
    lam[0] = 0.
    times = np.r_[0.,np.geomspace(1e-5,24/lam[1],700)]
    sampled = []
    exact = []
    for t in times:
        J = ((U*np.exp(-lam*t))@U.T)/4
        p = np.maximum(J.ravel(),0)
        p /= p.sum()
        obs = rng.multinomial(200000,p).reshape(4,4)/200000
        sampled.append(g@obs@g)
        exact.append(g@J@g)
    def integrate(a):
        return np.diff(times)@((np.array(a[:-1])+np.array(a[1:]))/2)
    assert abs(integrate(exact)/tau-1)<.0002
    predicted = T*np.log(tp)
    heldout = T*np.log(integrate(sampled))
    assert abs(predicted-heldout)<.03
    print(T, *("%.6f" % u for u in [meas,predicted,heldout,meas*vc]))
print("Synthetic checks passed.")
