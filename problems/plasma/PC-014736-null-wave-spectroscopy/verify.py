import hashlib, os, subprocess, tempfile, urllib.request
from pathlib import Path
import numpy as np


def data():
    if 'WAVE_DATA_DIR' in os.environ:
        pdf = (Path(os.environ['WAVE_DATA_DIR']) / 'wavecor.pdf').read_bytes()
    else:
        url = 'https://arxiv.org/pdf/2601.21520'
        with urllib.request.urlopen(url, timeout=180) as u:
            pdf = u.read()
    assert hashlib.sha256(pdf).hexdigest() == '2251b48a580acf7542eed575a7adb36510b46f68e9b671ae0ef2f9ac74b8e4f9'
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / 'wave.pdf').write_bytes(pdf)
        subprocess.run(['pdfimages', '-f', '8', '-l', '8', 'wave.pdf', 'map'], cwd=d, check=True)
        with (Path(d) / 'map-000.ppm').open('rb') as f:
            assert f.readline().strip() == b'P6'
            assert f.readline().split() == [b'2328', b'870']
            assert f.readline().strip() == b'255'
            return np.frombuffer(f.read(), np.uint8).reshape(870, 2328, 3)


a = data()
cs = np.sqrt(.005 * 5 / 3)


def analyze(zgrid, P=7.1, start=14., reg=0):
    mod = []
    for z in zgrid:
        i = np.arange(round(136 + start * 683 / 30), 815)
        t = (i - 136) * 30. / 683
        r = a[round(477 - 152.5 * z), i].astype(float)
        p = a[round(475 - 152.5 * z) + reg, i + 742 + reg].astype(float)
        ok = (r.max(axis=1) > 245) & (p.max(axis=1) > 245)
        rho = 1 + .5 * (r[:, 0] - r[:, 2]) / 255
        pre = 1 + (p[:, 0] - p[:, 2]) / 255
        assert np.all(rho[ok] > .1) and np.all(pre[ok] > .1)
        signals = np.array([
            rho, pre, rho ** 2, rho * pre,
            rho ** 3 / np.maximum(pre, .01), (pre - 1) * .005 / cs,
        ]).T
        phase = 2 * np.pi * t / P
        B = np.array([
            np.ones_like(t), t - t.mean(),
            np.cos(phase), np.sin(phase),
            np.cos(2 * phase), np.sin(2 * phase),
        ]).T
        fit = np.linalg.lstsq(B[ok], signals[ok], rcond=None)[0]
        mod.append([fit[2] - 1j * fit[3], fit[4] - 1j * fit[5]])
    return np.array(mod)


def phase_speed(m, zgrid, P, q=1):
    ph = np.unwrap(np.angle(m[:, q - 1]), axis=0)
    co = np.polyfit(zgrid, ph, 1)
    return -2 * np.pi * q / P / co[0], np.sqrt(np.mean((ph - np.outer(zgrid, co[0]) - co[1]) ** 2, axis=0))


np.set_printoptions(precision=5)

# 1. Full height profile across both near-null cavity (z<=0.65) and exterior spine (z>=0.70).
z_prof = np.arange(.20, 1.001, .05)
m_prof = analyze(z_prof, 7.1, 14., 0)
print('=== Height profile z=0.20..1.00 (P=7.1, t>=14): rho, p, I0, I+1, I-1, acoustic ===')
for j, z in enumerate(z_prof):
    print(f'z={z:4.2f} P={np.round(abs(m_prof[j, 0]), 5)} P/2={np.round(abs(m_prof[j, 1]), 5)}')

# 2. Inner trapped-cavity band (z=0.20..0.65, step 0.025).
z_in = np.arange(.20, .651, .025)
print('\n=== Inner cavity zone z=0.20..0.65 (trapped P/2 near |z|~0.5) ===')
for P, t, r in [(7.1, 14, 0), (7.1, 14, -1), (7.1, 14, 1), (8.1, 14, 0), (7.1, 16, 0)]:
    m = analyze(z_in, P, t, r)
    print('inner P, t_start, shift', P, t, r, 'P/2 apparent speeds & RMS:', phase_speed(m, z_in, P, 2))
    print('inner median amplitudes [P; P/2]:', np.median(abs(m), axis=0))
m_in = analyze(z_in, 7.1, 14., 0)
speed_in, rms_in = phase_speed(m_in, z_in, 7.1, 2)
assert np.all((speed_in > .13) & (speed_in < .16)) and max(rms_in) < .2
assert abs(np.median(abs(m_in[:, 0, 2])) - 0.01412) < 1e-4
assert abs(np.median(abs(m_in[:, 1, 2])) - 0.06192) < 1e-4

# 3. Outer escaping-wave zone above z=0.65 (z=0.70..1.00, step 0.025).
z_out = np.arange(.70, 1.001, .025)
print('\n=== Outer escaping-wave zone z=0.70..1.00 (waves leaving the null) ===')
for P, t, r in [
    (7.1, 14, 0), (7.1, 14, -1), (7.1, 14, 1), (8.1, 14, 0),
    (7.1, 15, 0), (7.1, 16, 0), (7.1, 17, 0), (7.1, 18, 0), (7.1, 20, 0),
]:
    m = analyze(z_out, P, t, r)
    sp1, rms1 = phase_speed(m, z_out, P, 1)
    med = np.median(abs(m), axis=0)
    print(f'outer P={P} t>={t:2d} shift={r:+d} | I0: P={med[0,2]:.5f} P/2={med[1,2]:.5f} | '
          f'I+1: P={med[0,3]:.5f} P/2={med[1,3]:.5f} | I-1: P={med[0,4]:.5f} P/2={med[1,4]:.5f} | '
          f'vac(P)={med[0,5]:.5f} | v1(I0)={sp1[2]:.5f} (rms={rms1[2]:.4f})')
    assert med[1, 2] <= 0.04, f'Expected outer P/2 <= 0.04, got {med[1,2]}'

m_out = analyze(z_out, 7.1, 14., 0)
sp1_out, rms1_out = phase_speed(m_out, z_out, 7.1, 1)
assert 0.070 < np.median(abs(m_out[:, 0, 2])) < 0.077
assert 0.030 < np.median(abs(m_out[:, 1, 2])) < 0.036
assert np.all(abs(m_out[:, 1, 2]) <= 0.04)
assert 0.07 < sp1_out[2] < 0.10 and rms1_out[2] < 0.2

# 4. Acoustic Doppler projections vs viewing angle (both zones).
print('\n=== Equilibrium slow speed & acoustic Doppler vs viewing angle ===')
for theta in [0, 30, 60, 90]:
    ang = np.radians(theta)
    print('view', theta, 'c_s*sin(theta)', round(cs * np.sin(ang), 6),
          'outer P acoustic Doppler', round(np.median(abs(m_out[:, 0, -1])) * np.cos(ang), 6),
          'inner P/2 acoustic Doppler', round(np.median(abs(m_in[:, 1, -1])) * np.cos(ang), 6))

# 5. Finite-chord momentum-equation projections (cylinder radius 0.05).
print('\n=== Finite-chord projections: outer escaping P wave (z=0.85) & inner cavity P/2 (z=0.425) ===')
z_ext = np.arange(.65, 1.051, .025)
m_ext = analyze(z_ext, 7.1, 14., 0)
u_out_P = -.005 * np.gradient(m_ext[:, 0, 1], z_ext) / (1j * 2 * np.pi / 7.1)
for theta in (15, 30, 60, 90):
    ang = np.radians(theta)
    z = .85 + .05 / np.tan(ang) * np.linspace(-1, 1, 201)
    mean = lambda y: np.trapezoid(np.interp(z, z_ext, y), dx=1 / 200)
    v = np.cos(ang) * mean(u_out_P)
    q = mean(m_ext[:, 0, 2])
    print('outer_chord(z=0.85, P)', theta, 'I0, v_mom, cos(dphi):',
          round(abs(q), 6), round(abs(v), 6),
          round(float((v * q.conjugate()).real / abs(v * q)), 4) if theta < 90 else 'null')

u_in_P2 = -.005 * np.gradient(m_in[:, 1, 1], z_in) / (1j * 4 * np.pi / 7.1)
for theta in (15, 30, 60, 90):
    ang = np.radians(theta)
    z = .425 + .05 / np.tan(ang) * np.linspace(-1, 1, 201)
    mean = lambda y: np.trapezoid(np.interp(z, z_in, y), dx=1 / 200)
    v = np.cos(ang) * mean(u_in_P2)
    q = mean(m_in[:, 1, 2])
    print('inner_chord(z=0.425, P/2)', theta, 'I0, v_mom, cos(dphi):',
          round(abs(q), 6), round(abs(v), 6),
          round(float((v * q.conjugate()).real / abs(v * q)), 4) if theta < 90 else 'null')

assert np.cos(np.pi / 2) < 1.e-14
print('\nALL CHECKS PASSED')
