#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double PI = 3.1415926535897932384626433832795;

struct FFT1D {
    int n = 0, logn = 0;
    std::vector<int> rev;
    std::vector<double> wr_fwd, wi_fwd, wr_inv, wi_inv;

    void init(int N) {
        n = N;
        logn = 0;
        while ((1 << logn) < n) ++logn;
        rev.resize(n);
        for (int i = 0; i < n; ++i) {
            int r = 0;
            for (int b = 0; b < logn; ++b)
                if (i & (1 << b)) r |= (1 << (logn - 1 - b));
            rev[i] = r;
        }
        wr_fwd.resize(n / 2);
        wi_fwd.resize(n / 2);
        wr_inv.resize(n / 2);
        wi_inv.resize(n / 2);
        for (int k = 0; k < n / 2; ++k) {
            double ang = -2.0 * PI * k / n;
            wr_fwd[k] = std::cos(ang);
            wi_fwd[k] = std::sin(ang);
            wr_inv[k] = wr_fwd[k];
            wi_inv[k] = -wi_fwd[k];
        }
    }

    inline void transform(double* __restrict__ re, double* __restrict__ im, bool inverse) const {
        for (int i = 0; i < n; ++i) {
            int j = rev[i];
            if (i < j) {
                std::swap(re[i], re[j]);
                std::swap(im[i], im[j]);
            }
        }
        const double* __restrict__ wr = inverse ? wr_inv.data() : wr_fwd.data();
        const double* __restrict__ wi = inverse ? wi_inv.data() : wi_fwd.data();
        for (int len = 2; len <= n; len <<= 1) {
            int half = len >> 1;
            int step = n / len;
            for (int i = 0; i < n; i += len) {
                int tw = 0;
                for (int j = 0; j < half; ++j) {
                    double r2 = re[i + j + half], i2 = im[i + j + half];
                    double w_r = wr[tw], w_i = wi[tw];
                    double tr = w_r * r2 - w_i * i2;
                    double ti = w_r * i2 + w_i * r2;
                    re[i + j + half] = re[i + j] - tr;
                    im[i + j + half] = im[i + j] - ti;
                    re[i + j] += tr;
                    im[i + j] += ti;
                    tw += step;
                }
            }
        }
        if (inverse) {
            double inv_n = 1.0 / n;
            for (int i = 0; i < n; ++i) {
                re[i] *= inv_n;
                im[i] *= inv_n;
            }
        }
    }
};

// Optimized 2D real <-> half-complex (Nx/2+1 x Ny) FFT!
// Uses 2-row packing for real transforms -> 2x faster than full complex 2D FFT!
struct RealFFT2D {
    int nx = 0, ny = 0, nxh = 0;
    FFT1D fx, fy;
    std::vector<double> buf_re, buf_im, col_re, col_im;

    void init(int Nx, int Ny) {
        nx = Nx;
        ny = Ny;
        nxh = Nx / 2 + 1;
        fx.init(Nx);
        fy.init(Ny);
        buf_re.resize(static_cast<size_t>(Nx) * Ny);
        buf_im.resize(static_cast<size_t>(Nx) * Ny);
        col_re.resize(static_cast<size_t>(nxh) * Ny);
        col_im.resize(static_cast<size_t>(nxh) * Ny);
    }

    // Forward: real[ny * nx] -> spec_re, spec_im of size [ny * nxh] (stored column-major [kx * ny + ky]!)
    void forward(const double* __restrict__ real_in,
                 double* __restrict__ spec_re,
                 double* __restrict__ spec_im) {
        // Pack pairs of real rows (2r, 2r+1) into complex row -> ny/2 row FFTs
        #pragma omp parallel for schedule(static) if(ny >= 256)
        for (int r = 0; r < ny / 2; ++r) {
            int y0 = 2 * r, y1 = 2 * r + 1;
            double* rre = buf_re.data() + static_cast<size_t>(r) * nx;
            double* rim = buf_im.data() + static_cast<size_t>(r) * nx;
            const double* in0 = real_in + static_cast<size_t>(y0) * nx;
            const double* in1 = real_in + static_cast<size_t>(y1) * nx;
            std::memcpy(rre, in0, sizeof(double) * nx);
            std::memcpy(rim, in1, sizeof(double) * nx);
            fx.transform(rre, rim, false);
            // Unpack Z[k] = X0[k] + i X1[k] -> X0[k], X1[k] for k=0..nx/2
            spec_re[0 * ny + y0] = rre[0];
            spec_im[0 * ny + y0] = 0.0;
            spec_re[0 * ny + y1] = rim[0];
            spec_im[0 * ny + y1] = 0.0;
            spec_re[(nx / 2) * ny + y0] = rre[nx / 2];
            spec_im[(nx / 2) * ny + y0] = 0.0;
            spec_re[(nx / 2) * ny + y1] = rim[nx / 2];
            spec_im[(nx / 2) * ny + y1] = 0.0;
            for (int k = 1; k < nx / 2; ++k) {
                int mk = nx - k;
                double zr = rre[k], zi = rim[k];
                double cr = rre[mk], ci = -rim[mk];
                spec_re[static_cast<size_t>(k) * ny + y0] = 0.5 * (zr + cr);
                spec_im[static_cast<size_t>(k) * ny + y0] = 0.5 * (zi + ci);
                spec_re[static_cast<size_t>(k) * ny + y1] = 0.5 * (zi - ci);
                spec_im[static_cast<size_t>(k) * ny + y1] = 0.5 * (cr - zr);
            }
        }
        // Column FFTs along y for kx = 0 .. nxh-1
        #pragma omp parallel for schedule(static) if(nxh >= 128)
        for (int kx = 0; kx < nxh; ++kx) {
            fy.transform(spec_re + static_cast<size_t>(kx) * ny,
                         spec_im + static_cast<size_t>(kx) * ny, false);
        }
    }

    // Inverse: spec_re, spec_im [nxh * ny] (destroyed/copied) -> real_out[ny * nx]
    void inverse(const double* __restrict__ spec_re_in,
                 const double* __restrict__ spec_im_in,
                 double* __restrict__ real_out) {
        size_t sz = static_cast<size_t>(nxh) * ny;
        std::memcpy(col_re.data(), spec_re_in, sizeof(double) * sz);
        std::memcpy(col_im.data(), spec_im_in, sizeof(double) * sz);

        // Inverse column FFTs along y
        #pragma omp parallel for schedule(static) if(nxh >= 128)
        for (int kx = 0; kx < nxh; ++kx) {
            fy.transform(col_re.data() + static_cast<size_t>(kx) * ny,
                         col_im.data() + static_cast<size_t>(kx) * ny, true);
        }

        // Pack pairs of Hermitian rows (2r, 2r+1) into complex row Z[k] = X0[k] + i X1[k]
        #pragma omp parallel for schedule(static) if(ny >= 256)
        for (int r = 0; r < ny / 2; ++r) {
            int y0 = 2 * r, y1 = 2 * r + 1;
            double* rre = buf_re.data() + static_cast<size_t>(r) * nx;
            double* rim = buf_im.data() + static_cast<size_t>(r) * nx;
            rre[0] = col_re[0 * ny + y0];
            rim[0] = col_re[0 * ny + y1];
            rre[nx / 2] = col_re[(nx / 2) * ny + y0];
            rim[nx / 2] = col_re[(nx / 2) * ny + y1];
            for (int k = 1; k < nx / 2; ++k) {
                double a0 = col_re[static_cast<size_t>(k) * ny + y0];
                double b0 = col_im[static_cast<size_t>(k) * ny + y0];
                double a1 = col_re[static_cast<size_t>(k) * ny + y1];
                double b1 = col_im[static_cast<size_t>(k) * ny + y1];
                // Z[k] = (a0 - b1) + i(b0 + a1)
                rre[k] = a0 - b1;
                rim[k] = b0 + a1;
                // Z[nx-k] = X0*[k] + i X1*[k] = (a0 + b1) + i(-b0 + a1)
                rre[nx - k] = a0 + b1;
                rim[nx - k] = a1 - b0;
            }
            fx.transform(rre, rim, true);
            std::memcpy(real_out + static_cast<size_t>(y0) * nx, rre, sizeof(double) * nx);
            std::memcpy(real_out + static_cast<size_t>(y1) * nx, rim, sizeof(double) * nx);
        }
    }
};

struct Config {
    std::string mode = "active";
    int N = 256;
    double Lx = 0.0, Ly = 0.0;
    double phi = 0.15;
    double M = 40.0;
    double alpha = 0.1;
    double Teff = 0.0;
    int Nx = 128, Ny = 128;
    double dt = 0.04;
    int steps = 5000;
    int eq_steps = 1000;
    int snap_every = 50;
    double rcut = 5.0;
    uint64_t seed = 42;
    std::string init_type = "random";
    double init_amp = 0.05;
    int hex_nx = 0, hex_ny = 0;
    std::string out_prefix = "";
    int verbose = 1;
};

static inline double wrap_pos(double x, double L) {
    x = std::fmod(x, L);
    if (x < 0.0) x += L;
    return x;
}

class MarangoniSolver {
public:
    Config cfg;
    double Lx, Ly, hx, hy, cell_area;
    int Nx, Ny, Nxh, mcx, mcy;
    RealFFT2D fft;

    // Spectral arrays of size [Nxh * Ny]
    std::vector<double> E_fac, c1_fac, c2_fac, inv_gam;
    std::vector<double> phi_re, phi_im;
    std::vector<double> S_re, S_im, Sprev_re, Sprev_im;
    std::vector<double> tmp_re, tmp_im;
    std::vector<double> real_grid; // [Ny * Nx]

    // Particle arrays
    std::vector<double> px, py, ux, uy, vx, vy, vpx, vpy;

    MarangoniSolver(const Config& c) : cfg(c) {
        if (cfg.hex_nx > 0 && cfg.hex_ny > 0) {
            cfg.N = cfg.hex_nx * cfg.hex_ny;
            double a0 = std::sqrt(2.0 * PI / (std::sqrt(3.0) * cfg.phi));
            Lx = cfg.hex_nx * a0;
            Ly = cfg.hex_ny * a0 * std::sqrt(3.0) * 0.5;
        } else if (cfg.Lx > 0.0 && cfg.Ly > 0.0) {
            Lx = cfg.Lx;
            Ly = cfg.Ly;
        } else {
            Lx = std::sqrt(cfg.N * PI / cfg.phi);
            Ly = Lx;
        }
        Nx = cfg.Nx;
        Ny = cfg.Ny;
        Nxh = Nx / 2 + 1;
        hx = Lx / Nx;
        hy = Ly / Ny;
        cell_area = hx * hy;
        mcx = static_cast<int>(std::ceil(cfg.rcut / hx));
        mcy = static_cast<int>(std::ceil(cfg.rcut / hy));
        if (2 * mcx + 2 >= Nx) mcx = Nx / 2 - 2;
        if (2 * mcy + 2 >= Ny) mcy = Ny / 2 - 2;

        fft.init(Nx, Ny);
        size_t Gs = static_cast<size_t>(Nxh) * Ny;
        E_fac.resize(Gs);
        c1_fac.resize(Gs);
        c2_fac.resize(Gs);
        inv_gam.resize(Gs);
        phi_re.assign(Gs, 0.0);
        phi_im.assign(Gs, 0.0);
        S_re.assign(Gs, 0.0);
        S_im.assign(Gs, 0.0);
        Sprev_re.assign(Gs, 0.0);
        Sprev_im.assign(Gs, 0.0);
        tmp_re.assign(Gs, 0.0);
        tmp_im.assign(Gs, 0.0);
        real_grid.assign(static_cast<size_t>(Nx) * Ny, 0.0);

        for (int kx_i = 0; kx_i < Nxh; ++kx_i) {
            double kx = 2.0 * PI * kx_i / Lx;
            for (int iy = 0; iy < Ny; ++iy) {
                int ky_i = (iy <= Ny / 2) ? iy : (iy - Ny);
                double ky = 2.0 * PI * ky_i / Ly;
                double gam = kx * kx + ky * ky + cfg.alpha;
                double z = gam * cfg.dt;
                size_t idx = static_cast<size_t>(kx_i) * Ny + iy;
                inv_gam[idx] = 1.0 / gam;
                E_fac[idx] = std::exp(-z);
                if (z < 1e-5) {
                    c1_fac[idx] = cfg.dt * (1.0 - 0.5 * z + z * z / 6.0 - z * z * z / 24.0);
                    c2_fac[idx] = cfg.dt * (0.5 - z / 6.0 + z * z / 24.0 - z * z * z / 120.0);
                } else {
                    double e = E_fac[idx];
                    c1_fac[idx] = (1.0 - e) / gam;
                    c2_fac[idx] = (z - 1.0 + e) / (gam * z);
                }
            }
        }

        px.resize(cfg.N); py.resize(cfg.N);
        ux.resize(cfg.N); uy.resize(cfg.N);
        vx.assign(cfg.N, 0.0); vy.assign(cfg.N, 0.0);
        vpx.assign(cfg.N, 0.0); vpy.assign(cfg.N, 0.0);
    }

    // Fast Gaussian recurrence: w(d0 + m*h) = w0 * r0^m * q^(m(m-1)/2) -> 2 exp() calls per particle!
    void deposit_source_to_grid() {
        std::fill(real_grid.begin(), real_grid.end(), 0.0);
        const double norm1d = 1.0 / std::sqrt(2.0 * PI);
        const int sx = 2 * mcx + 2;
        const int sy = 2 * mcy + 2;
        const double qx = std::exp(-hx * hx);
        const double qy = std::exp(-hy * hy);
        const double half_hx2 = 0.5 * hx * hx;
        const double half_hy2 = 0.5 * hy * hy;

        std::vector<double> wx(sx), wy(sy);
        std::vector<int> ix_arr(sx), iy_arr(sy);

        for (int p = 0; p < cfg.N; ++p) {
            double x = px[p], y = py[p];
            int ix0 = static_cast<int>(std::floor(x / hx));
            int iy0 = static_cast<int>(std::floor(y / hy));

            double dx0 = (ix0 - mcx) * hx - x;
            double w = norm1d * std::exp(-0.5 * dx0 * dx0);
            double step_x = std::exp(-hx * dx0 - half_hx2);
            for (int m = 0; m < sx; ++m) {
                wx[m] = w;
                w *= step_x;
                step_x *= qx;
                int gxw = (ix0 - mcx + m) % Nx;
                if (gxw < 0) gxw += Nx;
                ix_arr[m] = gxw;
            }

            double dy0 = (iy0 - mcy) * hy - y;
            w = norm1d * std::exp(-0.5 * dy0 * dy0);
            double step_y = std::exp(-hy * dy0 - half_hy2);
            for (int n = 0; n < sy; ++n) {
                wy[n] = w;
                w *= step_y;
                step_y *= qy;
                int gyw = (iy0 - mcy + n) % Ny;
                if (gyw < 0) gyw += Ny;
                iy_arr[n] = gyw;
            }

            for (int n = 0; n < sy; ++n) {
                double wyn = wy[n];
                double* __restrict__ row = real_grid.data() + static_cast<size_t>(iy_arr[n]) * Nx;
                for (int m = 0; m < sx; ++m) {
                    row[ix_arr[m]] += wyn * wx[m];
                }
            }
        }
    }

    void gather_velocity(const std::vector<double>& phi_real,
                         std::vector<double>& out_vx,
                         std::vector<double>& out_vy) {
        const double norm1d = 1.0 / std::sqrt(2.0 * PI);
        const double pref = -cfg.M * cell_area;
        const int sx = 2 * mcx + 2;
        const int sy = 2 * mcy + 2;
        const double qx = std::exp(-hx * hx);
        const double qy = std::exp(-hy * hy);
        const double half_hx2 = 0.5 * hx * hx;
        const double half_hy2 = 0.5 * hy * hy;

        #pragma omp parallel if(cfg.N >= 512)
        {
            std::vector<double> wx(sx), dwx(sx), wy(sy), dwy(sy);
            std::vector<int> ix_arr(sx), iy_arr(sy);
            #pragma omp for schedule(static)
            for (int p = 0; p < cfg.N; ++p) {
                double x = px[p], y = py[p];
                int ix0 = static_cast<int>(std::floor(x / hx));
                int iy0 = static_cast<int>(std::floor(y / hy));

                double dx = (ix0 - mcx) * hx - x;
                double w = norm1d * std::exp(-0.5 * dx * dx);
                double step_x = std::exp(-hx * dx - half_hx2);
                for (int m = 0; m < sx; ++m) {
                    wx[m] = w;
                    dwx[m] = dx * w;
                    dx += hx;
                    w *= step_x;
                    step_x *= qx;
                    int gxw = (ix0 - mcx + m) % Nx;
                    if (gxw < 0) gxw += Nx;
                    ix_arr[m] = gxw;
                }

                double dy = (iy0 - mcy) * hy - y;
                w = norm1d * std::exp(-0.5 * dy * dy);
                double step_y = std::exp(-hy * dy - half_hy2);
                for (int n = 0; n < sy; ++n) {
                    wy[n] = w;
                    dwy[n] = dy * w;
                    dy += hy;
                    w *= step_y;
                    step_y *= qy;
                    int gyw = (iy0 - mcy + n) % Ny;
                    if (gyw < 0) gyw += Ny;
                    iy_arr[n] = gyw;
                }

                double sum_x = 0.0, sum_y = 0.0;
                for (int n = 0; n < sy; ++n) {
                    const double* __restrict__ row = phi_real.data() + static_cast<size_t>(iy_arr[n]) * Nx;
                    double r0 = 0.0, rx = 0.0;
                    for (int m = 0; m < sx; ++m) {
                        double pv = row[ix_arr[m]];
                        r0 += wx[m] * pv;
                        rx += dwx[m] * pv;
                    }
                    sum_x += wy[n] * rx;
                    sum_y += dwy[n] * r0;
                }
                out_vx[p] = pref * sum_x;
                out_vy[p] = pref * sum_y;
            }
        }
    }

    void init_particles() {
        std::mt19937_64 rng(cfg.seed);
        std::uniform_real_distribution<double> uni(0.0, 1.0);
        std::normal_distribution<double> gauss(0.0, 1.0);

        if (cfg.init_type == "hex" || cfg.init_type == "perturbed_hex") {
            int nx_lat, ny_lat;
            if (cfg.hex_nx > 0 && cfg.hex_ny > 0) {
                nx_lat = cfg.hex_nx;
                ny_lat = cfg.hex_ny;
            } else {
                double a0 = std::sqrt(2.0 * PI / (std::sqrt(3.0) * cfg.phi));
                nx_lat = std::max(1, static_cast<int>(std::round(Lx / a0)));
                ny_lat = std::max(1, (cfg.N + nx_lat - 1) / nx_lat);
            }
            double dx_lat = Lx / nx_lat;
            double dy_lat = Ly / ny_lat;
            int idx = 0;
            for (int j = 0; j < ny_lat && idx < cfg.N; ++j) {
                for (int i = 0; i < nx_lat && idx < cfg.N; ++i) {
                    double x = (i + 0.5 * (j & 1)) * dx_lat;
                    double y = (j + 0.25) * dy_lat;
                    if (cfg.init_type == "perturbed_hex") {
                        x += cfg.init_amp * gauss(rng);
                        y += cfg.init_amp * gauss(rng);
                    }
                    px[idx] = wrap_pos(x, Lx);
                    py[idx] = wrap_pos(y, Ly);
                    ux[idx] = x;
                    uy[idx] = y;
                    ++idx;
                }
            }
        } else {
            double min_d = std::min(0.4 * std::sqrt(Lx * Ly / cfg.N), 0.5);
            for (int i = 0; i < cfg.N; ++i) {
                double x = 0.0, y = 0.0;
                for (int tr = 0; tr < 200; ++tr) {
                    x = uni(rng) * Lx;
                    y = uni(rng) * Ly;
                    bool ok = true;
                    for (int j = 0; j < i; ++j) {
                        double dx = x - px[j], dy = y - py[j];
                        if (dx > 0.5 * Lx) dx -= Lx;
                        if (dx < -0.5 * Lx) dx += Lx;
                        if (dy > 0.5 * Ly) dy -= Ly;
                        if (dy < -0.5 * Ly) dy += Ly;
                        if (dx * dx + dy * dy < min_d * min_d) { ok = false; break; }
                    }
                    if (ok) break;
                }
                px[i] = x; py[i] = y;
                ux[i] = x; uy[i] = y;
            }
        }

        deposit_source_to_grid();
        fft.forward(real_grid.data(), S_re.data(), S_im.data());
        size_t Gs = static_cast<size_t>(Nxh) * Ny;
        for (size_t i = 0; i < Gs; ++i) {
            phi_re[i] = S_re[i] * inv_gam[i];
            phi_im[i] = S_im[i] * inv_gam[i];
        }
        fft.inverse(phi_re.data(), phi_im.data(), real_grid.data());
        gather_velocity(real_grid, vx, vy);
    }

    void step_rk2() {
        size_t Gs = static_cast<size_t>(Nxh) * Ny;
        std::vector<double> px0 = px, py0 = py, ux0 = ux, uy0 = uy;
        std::vector<double> vx0 = vx, vy0 = vy;
        std::vector<double> S0_re = S_re, S0_im = S_im;

        for (int i = 0; i < cfg.N; ++i) {
            px[i] = wrap_pos(px0[i] + cfg.dt * vx0[i], Lx);
            py[i] = wrap_pos(py0[i] + cfg.dt * vy0[i], Ly);
        }
        for (size_t i = 0; i < Gs; ++i) {
            tmp_re[i] = E_fac[i] * phi_re[i] + c1_fac[i] * S0_re[i];
            tmp_im[i] = E_fac[i] * phi_im[i] + c1_fac[i] * S0_im[i];
        }
        fft.inverse(tmp_re.data(), tmp_im.data(), real_grid.data());
        std::vector<double> vx1(cfg.N), vy1(cfg.N);
        gather_velocity(real_grid, vx1, vy1);

        deposit_source_to_grid();
        fft.forward(real_grid.data(), S_re.data(), S_im.data());

        for (int i = 0; i < cfg.N; ++i) {
            double dx = 0.5 * cfg.dt * (vx0[i] + vx1[i]);
            double dy = 0.5 * cfg.dt * (vy0[i] + vy1[i]);
            ux[i] = ux0[i] + dx;
            uy[i] = uy0[i] + dy;
            px[i] = wrap_pos(px0[i] + dx, Lx);
            py[i] = wrap_pos(py0[i] + dy, Ly);
        }
        for (size_t i = 0; i < Gs; ++i) {
            double a1 = c1_fac[i] - c2_fac[i];
            double a2 = c2_fac[i];
            phi_re[i] = E_fac[i] * phi_re[i] + a1 * S0_re[i] + a2 * S_re[i];
            phi_im[i] = E_fac[i] * phi_im[i] + a1 * S0_im[i] + a2 * S_im[i];
        }
        Sprev_re = S0_re;
        Sprev_im = S0_im;
        vpx = vx0;
        vpy = vy0;

        deposit_source_to_grid();
        fft.forward(real_grid.data(), S_re.data(), S_im.data());
        fft.inverse(phi_re.data(), phi_im.data(), real_grid.data());
        gather_velocity(real_grid, vx, vy);
    }

    void step_ab2() {
        size_t Gs = static_cast<size_t>(Nxh) * Ny;
        for (int i = 0; i < cfg.N; ++i) {
            double dx = cfg.dt * (1.5 * vx[i] - 0.5 * vpx[i]);
            double dy = cfg.dt * (1.5 * vy[i] - 0.5 * vpy[i]);
            ux[i] += dx;
            uy[i] += dy;
            px[i] = wrap_pos(px[i] + dx, Lx);
            py[i] = wrap_pos(py[i] + dy, Ly);
        }
        for (size_t i = 0; i < Gs; ++i) {
            double a1 = c1_fac[i] + c2_fac[i];
            double a2 = -c2_fac[i];
            phi_re[i] = E_fac[i] * phi_re[i] + a1 * S_re[i] + a2 * Sprev_re[i];
            phi_im[i] = E_fac[i] * phi_im[i] + a1 * S_im[i] + a2 * Sprev_im[i];
        }
        Sprev_re.swap(S_re);
        Sprev_im.swap(S_im);
        vpx.swap(vx);
        vpy.swap(vy);

        deposit_source_to_grid();
        fft.forward(real_grid.data(), S_re.data(), S_im.data());
        fft.inverse(phi_re.data(), phi_im.data(), real_grid.data());
        gather_velocity(real_grid, vx, vy);
    }

    void step_eq(std::mt19937_64& rng) {
        size_t Gs = static_cast<size_t>(Nxh) * Ny;
        std::normal_distribution<double> gauss(0.0, 1.0);
        double noise_amp = std::sqrt(2.0 * cfg.Teff * cfg.dt);
        for (int i = 0; i < cfg.N; ++i) {
            double dx = cfg.dt * vx[i] + noise_amp * gauss(rng);
            double dy = cfg.dt * vy[i] + noise_amp * gauss(rng);
            ux[i] += dx;
            uy[i] += dy;
            px[i] = wrap_pos(px[i] + dx, Lx);
            py[i] = wrap_pos(py[i] + dy, Ly);
        }
        deposit_source_to_grid();
        fft.forward(real_grid.data(), S_re.data(), S_im.data());
        for (size_t i = 0; i < Gs; ++i) {
            tmp_re[i] = S_re[i] * inv_gam[i];
            tmp_im[i] = S_im[i] * inv_gam[i];
        }
        fft.inverse(tmp_re.data(), tmp_im.data(), real_grid.data());
        gather_velocity(real_grid, vx, vy);
    }

    double vrms() const {
        double s = 0.0;
        for (int i = 0; i < cfg.N; ++i) s += vx[i] * vx[i] + vy[i] * vy[i];
        return std::sqrt(s / cfg.N);
    }

    // Fast O(N) cell-list 6-NN psi6 telemetry
    void quick_psi6(double& mean_abs_psi6, double& global_Psi6) const {
        double a0 = std::sqrt(2.0 * PI / (std::sqrt(3.0) * cfg.phi));
        int cx = std::max(3, static_cast<int>(Lx / (2.5 * a0)));
        int cy = std::max(3, static_cast<int>(Ly / (2.5 * a0)));
        std::vector<std::vector<int>> cells(cx * cy);
        for (int i = 0; i < cfg.N; ++i) {
            int ix = std::min(cx - 1, std::max(0, static_cast<int>(px[i] / Lx * cx)));
            int iy = std::min(cy - 1, std::max(0, static_cast<int>(py[i] / Ly * cy)));
            cells[iy * cx + ix].push_back(i);
        }
        double sum_re = 0.0, sum_im = 0.0, sum_abs = 0.0;
        std::vector<std::pair<double, int>> cand;
        cand.reserve(64);
        for (int i = 0; i < cfg.N; ++i) {
            int ix = std::min(cx - 1, std::max(0, static_cast<int>(px[i] / Lx * cx)));
            int iy = std::min(cy - 1, std::max(0, static_cast<int>(py[i] / Ly * cy)));
            cand.clear();
            for (int dy = -1; dy <= 1; ++dy) {
                int ny_c = (iy + dy + cy) % cy;
                for (int dx = -1; dx <= 1; ++dx) {
                    int nx_c = (ix + dx + cx) % cx;
                    for (int j : cells[ny_c * cx + nx_c]) {
                        if (j == i) continue;
                        double rx = px[j] - px[i], ry = py[j] - py[i];
                        if (rx > 0.5 * Lx) rx -= Lx;
                        if (rx < -0.5 * Lx) rx += Lx;
                        if (ry > 0.5 * Ly) ry -= Ly;
                        if (ry < -0.5 * Ly) ry += Ly;
                        cand.push_back({rx * rx + ry * ry, j});
                    }
                }
            }
            if (static_cast<int>(cand.size()) < 6) {
                cand.clear();
                for (int j = 0; j < cfg.N; ++j) {
                    if (j == i) continue;
                    double rx = px[j] - px[i], ry = py[j] - py[i];
                    if (rx > 0.5 * Lx) rx -= Lx;
                    if (rx < -0.5 * Lx) rx += Lx;
                    if (ry > 0.5 * Ly) ry -= Ly;
                    if (ry < -0.5 * Ly) ry += Ly;
                    cand.push_back({rx * rx + ry * ry, j});
                }
            }
            int kmax = std::min(6, static_cast<int>(cand.size()));
            std::nth_element(cand.begin(), cand.begin() + kmax, cand.end());
            double lr = 0.0, li = 0.0;
            for (int k = 0; k < kmax; ++k) {
                int j = cand[k].second;
                double rx = px[j] - px[i], ry = py[j] - py[i];
                if (rx > 0.5 * Lx) rx -= Lx;
                if (rx < -0.5 * Lx) rx += Lx;
                if (ry > 0.5 * Ly) ry -= Ly;
                if (ry < -0.5 * Ly) ry += Ly;
                double ang = 6.0 * std::atan2(ry, rx);
                lr += std::cos(ang);
                li += std::sin(ang);
            }
            lr /= kmax; li /= kmax;
            sum_abs += std::hypot(lr, li);
            sum_re += lr; sum_im += li;
        }
        mean_abs_psi6 = sum_abs / cfg.N;
        global_Psi6 = std::hypot(sum_re, sum_im) / cfg.N;
    }
};

int main(int argc, char** argv) {
    Config cfg;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next_d = [&]() { return std::stod(argv[++i]); };
        auto next_i = [&]() { return std::stoi(argv[++i]); };
        auto next_s = [&]() { return std::string(argv[++i]); };
        if (a == "--mode") cfg.mode = next_s();
        else if (a == "--N") cfg.N = next_i();
        else if (a == "--Lx") cfg.Lx = next_d();
        else if (a == "--Ly") cfg.Ly = next_d();
        else if (a == "--phi") cfg.phi = next_d();
        else if (a == "--M") cfg.M = next_d();
        else if (a == "--alpha") cfg.alpha = next_d();
        else if (a == "--Teff") cfg.Teff = next_d();
        else if (a == "--Nx") cfg.Nx = next_i();
        else if (a == "--Ny") cfg.Ny = next_i();
        else if (a == "--dt") cfg.dt = next_d();
        else if (a == "--steps") cfg.steps = next_i();
        else if (a == "--eq_steps") cfg.eq_steps = next_i();
        else if (a == "--snap_every") cfg.snap_every = next_i();
        else if (a == "--rcut") cfg.rcut = next_d();
        else if (a == "--seed") cfg.seed = std::stoull(next_s());
        else if (a == "--init") cfg.init_type = next_s();
        else if (a == "--init_amp") cfg.init_amp = next_d();
        else if (a == "--hex_nx") cfg.hex_nx = next_i();
        else if (a == "--hex_ny") cfg.hex_ny = next_i();
        else if (a == "--out") cfg.out_prefix = next_s();
        else if (a == "--verbose") cfg.verbose = next_i();
    }

    if (cfg.mode == "single") {
        cfg.N = 1;
        MarangoniSolver sim(cfg);
        sim.px[0] = 0.5 * sim.Lx; sim.py[0] = 0.5 * sim.Ly;
        sim.ux[0] = sim.px[0]; sim.uy[0] = sim.py[0];
        sim.deposit_source_to_grid();
        sim.fft.forward(sim.real_grid.data(), sim.S_re.data(), sim.S_im.data());
        size_t Gs = static_cast<size_t>(sim.Nxh) * sim.Ny;
        for (size_t i = 0; i < Gs; ++i) {
            sim.phi_re[i] = sim.S_re[i] * sim.inv_gam[i];
            sim.phi_im[i] = sim.S_im[i] * sim.inv_gam[i];
        }
        sim.px[0] += 0.05; sim.ux[0] += 0.05;
        sim.deposit_source_to_grid();
        sim.fft.forward(sim.real_grid.data(), sim.S_re.data(), sim.S_im.data());
        sim.fft.inverse(sim.phi_re.data(), sim.phi_im.data(), sim.real_grid.data());
        sim.gather_velocity(sim.real_grid, sim.vx, sim.vy);
        sim.step_rk2();
        for (int s = 1; s < cfg.steps; ++s) sim.step_ab2();
        std::printf("SINGLE alpha=%.6f M=%.6f L=%.2f Nx=%d dt=%.4f v_final=%.8f\n",
                    cfg.alpha, cfg.M, sim.Lx, sim.Nx, cfg.dt, sim.vrms());
        return 0;
    }

    if (cfg.mode == "pair") {
        cfg.N = 2;
        MarangoniSolver sim(cfg);
        double r = cfg.init_amp;
        sim.px[0] = 0.5 * sim.Lx - 0.5 * r; sim.py[0] = 0.5 * sim.Ly;
        sim.px[1] = 0.5 * sim.Lx + 0.5 * r; sim.py[1] = 0.5 * sim.Ly;
        sim.deposit_source_to_grid();
        sim.fft.forward(sim.real_grid.data(), sim.S_re.data(), sim.S_im.data());
        size_t Gs = static_cast<size_t>(sim.Nxh) * sim.Ny;
        for (size_t i = 0; i < Gs; ++i) {
            sim.tmp_re[i] = sim.S_re[i] * sim.inv_gam[i];
            sim.tmp_im[i] = sim.S_im[i] * sim.inv_gam[i];
        }
        sim.fft.inverse(sim.tmp_re.data(), sim.tmp_im.data(), sim.real_grid.data());
        sim.gather_velocity(sim.real_grid, sim.vx, sim.vy);
        std::printf("PAIR r=%.6f alpha=%.6f M=%.6f vx0=%.10e vx1=%.10e sum=%.3e\n",
                    r, cfg.alpha, cfg.M, sim.vx[0], sim.vx[1], sim.vx[0] + sim.vx[1]);
        return 0;
    }

    MarangoniSolver sim(cfg);
    sim.init_particles();

    std::mt19937_64 rng(cfg.seed + 1337);
    if (cfg.mode == "active") {
        std::normal_distribution<double> g(0.0, 1e-4);
        for (int i = 0; i < sim.cfg.N; ++i) {
            sim.px[i] = wrap_pos(sim.px[i] + g(rng), sim.Lx);
            sim.py[i] = wrap_pos(sim.py[i] + g(rng), sim.Ly);
        }
        sim.deposit_source_to_grid();
        sim.fft.forward(sim.real_grid.data(), sim.S_re.data(), sim.S_im.data());
        sim.fft.inverse(sim.phi_re.data(), sim.phi_im.data(), sim.real_grid.data());
        sim.gather_velocity(sim.real_grid, sim.vx, sim.vy);
    }

    std::ofstream snap_bin, log_csv;
    if (!cfg.out_prefix.empty()) {
        snap_bin.open(cfg.out_prefix + "_traj.bin", std::ios::binary);
        int32_t n32 = sim.cfg.N;
        double dt_snap = cfg.dt * cfg.snap_every;
        int32_t nf0 = 0;
        snap_bin.write(reinterpret_cast<const char*>(&n32), sizeof(int32_t));
        snap_bin.write(reinterpret_cast<const char*>(&sim.Lx), sizeof(double));
        snap_bin.write(reinterpret_cast<const char*>(&sim.Ly), sizeof(double));
        snap_bin.write(reinterpret_cast<const char*>(&dt_snap), sizeof(double));
        snap_bin.write(reinterpret_cast<const char*>(&nf0), sizeof(int32_t));

        log_csv.open(cfg.out_prefix + "_log.csv");
        log_csv << "step,t,vrms,mean_psi6_6nn,global_Psi6_6nn\n";
    }

    int32_t nframes = 0;
    double sum_vrms = 0.0, sum_p6 = 0.0, sum_P6 = 0.0;
    int n_avg = 0;

    for (int s = 0; s < cfg.steps; ++s) {
        if (cfg.mode == "active") {
            if (s == 0) sim.step_rk2();
            else sim.step_ab2();
        } else {
            sim.step_eq(rng);
        }
        if (s >= cfg.eq_steps && ((s - cfg.eq_steps) % cfg.snap_every == 0)) {
            double t = (s + 1) * cfg.dt;
            double vr = sim.vrms();
            double mp6 = 0.0, gP6 = 0.0;
            sim.quick_psi6(mp6, gP6);
            sum_p6 += mp6; sum_P6 += gP6; ++n_avg;
            sum_vrms += vr;
            if (log_csv.is_open()) {
                log_csv << (s + 1) << "," << t << "," << vr << "," << mp6 << "," << gP6 << "\n";
            }
            if (snap_bin.is_open()) {
                snap_bin.write(reinterpret_cast<const char*>(&t), sizeof(double));
                snap_bin.write(reinterpret_cast<const char*>(sim.px.data()), sizeof(double) * sim.cfg.N);
                snap_bin.write(reinterpret_cast<const char*>(sim.py.data()), sizeof(double) * sim.cfg.N);
                snap_bin.write(reinterpret_cast<const char*>(sim.ux.data()), sizeof(double) * sim.cfg.N);
                snap_bin.write(reinterpret_cast<const char*>(sim.uy.data()), sizeof(double) * sim.cfg.N);
                snap_bin.write(reinterpret_cast<const char*>(sim.vx.data()), sizeof(double) * sim.cfg.N);
                snap_bin.write(reinterpret_cast<const char*>(sim.vy.data()), sizeof(double) * sim.cfg.N);
            }
            ++nframes;
        }
    }

    if (snap_bin.is_open()) {
        snap_bin.seekp(sizeof(int32_t) + 3 * sizeof(double), std::ios::beg);
        snap_bin.write(reinterpret_cast<const char*>(&nframes), sizeof(int32_t));
        snap_bin.close();
    }
    if (log_csv.is_open()) log_csv.close();

    if (cfg.verbose) {
        std::printf("DONE mode=%s N=%d phi=%.4f M=%.3f alpha=%.4f L=(%.2f,%.2f) h=(%.3f,%.3f) frames=%d vrms=%.6f mp6=%.4f gP6=%.4f\n",
                    cfg.mode.c_str(), sim.cfg.N, cfg.phi, cfg.M, cfg.alpha,
                    sim.Lx, sim.Ly, sim.hx, sim.hy, nframes,
                    nframes ? sum_vrms / nframes : sim.vrms(),
                    n_avg ? sum_p6 / n_avg : 0.0,
                    n_avg ? sum_P6 / n_avg : 0.0);
    }
    return 0;
}
