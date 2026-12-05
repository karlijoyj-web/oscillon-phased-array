/*
 * Unified 2D 4-Oscillon Phased-Array PDE Solver & Azimuthal Mode-Comb Analyzer
 * Single real phi^6 scalar field:
 *   u_tt - (u_xx + u_yy) + 3.24 u - 0.30 u^3 + 0.03 u^5 + gam(r) u_t = 0
 *
 * Uses the E = 259.8 T0/8 relaxed 2D radial oscillon (osc2d_eighth.bin),
 * on the grids of the first four-oscillon run (L = 92, dx = 0.25/dt = 0.04 and
 * dx = 0.16/dt = 0.025, R_det = 32, R_sponge = 36), and records:
 *   - Early [75, 175] window (cross-check against the first run's table)
 *   - Late [400, 600] steady window (after the start-up transient)
 *   - Exact disk recoil torque tau_disk = dL_disk/dt and bicubic N=512 ring flux -Phi_L
 *   - Full 3*w0 demodulated signed azimuthal spectrum Phi_L(m), P_E(m) for m in [-128, +128]
 *   - Optional native-resolution float32 wavefield movie dump over 2 oscillon periods
 *
 * Gemini 4 Neon (Google) · Dec 1, 2026
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define M2  3.24
#define LAM 0.30
#define MU  0.03

static inline double force_v(double c) {
    double c2 = c * c;
    return c * (M2 - LAM * c2 + MU * c2 * c2);
}

static inline double pot_v(double c) {
    double c2 = c * c;
    return 0.5 * M2 * c2 - 0.25 * LAM * c2 * c2 + (MU / 6.0) * c2 * c2 * c2;
}

static inline double quintic_taper(double r, double r1, double r2) {
    if (r <= r1) return 1.0;
    if (r >= r2) return 0.0;
    double s = (r - r1) / (r2 - r1);
    return 1.0 - s * s * s * (10.0 - 15.0 * s + 6.0 * s * s);
}

typedef struct {
    int N;
    double dr, w0, T0;
    double *u, *v;
} RadLump;

static RadLump load_rad(const char *path) {
    FILE *f = fopen(path, "rb");
    if (!f) { fprintf(stderr, "Cannot open %s\n", path); exit(1); }
    RadLump lp;
    if (fread(&lp.N, sizeof(int), 1, f) != 1 ||
        fread(&lp.dr, sizeof(double), 1, f) != 1 ||
        fread(&lp.w0, sizeof(double), 1, f) != 1 ||
        fread(&lp.T0, sizeof(double), 1, f) != 1) {
        fprintf(stderr, "Bad header in %s\n", path); exit(1);
    }
    lp.u = malloc((size_t)lp.N * sizeof(double));
    lp.v = malloc((size_t)lp.N * sizeof(double));
    if (fread(lp.u, sizeof(double), lp.N, f) != (size_t)lp.N ||
        fread(lp.v, sizeof(double), lp.N, f) != (size_t)lp.N) {
        fprintf(stderr, "Bad payload in %s\n", path); exit(1);
    }
    fclose(f);
    return lp;
}

/* Catmull-Rom radial interpolation, as in the first four-oscillon run */
static inline double interp_rad(const double *arr, int N, double dr, double r) {
    double x = r / dr;
    int i0 = (int)floor(x);
    if (i0 >= N - 3) return 0.0;
    double f = x - i0;
    double y0, y1, y2, y3;
    if (i0 < 1) {
        y0 = arr[1]; y1 = arr[0]; y2 = arr[1]; y3 = arr[2];
    } else {
        y0 = arr[i0-1]; y1 = arr[i0]; y2 = arr[i0+1]; y3 = arr[i0+2];
    }
    double a0 = -0.5*y0 + 1.5*y1 - 1.5*y2 + 0.5*y3;
    double a1 = y0 - 2.5*y1 + 2.0*y2 - 0.5*y3;
    double a2 = -0.5*y0 + 0.5*y2;
    return ((a0*f + a1)*f + a2)*f + y1;
}

/* 1D Catmull-Rom cubic interpolation for high-order 2D ring sampling */
static inline double catmull(double p0, double p1, double p2, double p3, double t) {
    return p1 + 0.5 * t * (p2 - p0 + t * (2.0*p0 - 5.0*p1 + 4.0*p2 - p3 + t * (3.0*(p1 - p2) + p3 - p0)));
}

static inline double bicubic_eval(const double *F, int N, double L, double dx, double x, double y) {
    double gx = (x + 0.5 * L) / dx - 0.5;
    double gy = (y + 0.5 * L) / dx - 0.5;
    int ix = (int)floor(gx);
    int iy = (int)floor(gy);
    double tx = gx - ix;
    double ty = gy - iy;
    if (ix < 2 || ix >= N - 3 || iy < 2 || iy >= N - 3) return 0.0;
    double row[4];
    for (int dy = -1; dy <= 2; dy++) {
        int r = (iy + dy) * N;
        row[dy + 1] = catmull(F[r + ix - 1], F[r + ix], F[r + ix + 1], F[r + ix + 2], tx);
    }
    return catmull(row[0], row[1], row[2], row[3], ty);
}

int main(int argc, char **argv) {
    if (argc < 6) {
        fprintf(stderr,
            "Usage: %s <profile.bin> <d> <dx> <dt> <mode:chiral|mirror|instep|checker> [T_end=600] [out_prefix=run] [dump_movie=0] [corner_slide_degrees=0] [rotation_degrees=0]\n",
            argv[0]);
        return 1;
    }
    const char *prof_path = argv[1];
    double d_side = atof(argv[2]);
    double dx     = atof(argv[3]);
    double dt     = atof(argv[4]);
    const char *mode = argv[5];
    double T_end  = (argc >= 7) ? atof(argv[6]) : 600.0;
    const char *prefix = (argc >= 8) ? argv[7] : "run";
    int dump_movie = (argc >= 9) ? atoi(argv[8]) : 0;

    double L = 92.0;
    int N = (int)llround(L / dx);
    double rsponge = 0.5 * L - 10.0; /* 36.0 */
    double R_det   = rsponge - 4.0;  /* 32.0 */

    RadLump lp = load_rad(prof_path);

    size_t N2 = (size_t)N * (size_t)N;
    double *u   = calloc(N2, sizeof(double));
    double *v   = calloc(N2, sizeof(double));
    double *a   = calloc(N2, sizeof(double));
    double *gam = calloc(N2, sizeof(double));
    double *inv_dmp = malloc(N2 * sizeof(double));
    double *mul_dmp = malloc(N2 * sizeof(double));

    for (int j = 0; j < N; j++) {
        double y = -0.5 * L + (j + 0.5) * dx;
        for (int i = 0; i < N; i++) {
            double x = -0.5 * L + (i + 0.5) * dx;
            double r = hypot(x, y);
            double g = 0.0;
            if (r > rsponge) {
                double s = (r - rsponge) / (0.5 * L - rsponge);
                if (s > 1.0) s = 1.0;
                g = 0.8 * s * s * s;
            }
            gam[j * N + i] = g;
            inv_dmp[j * N + i] = 1.0 / (1.0 + 0.5 * dt * g);
            mul_dmp[j * N + i] = (1.0 - 0.5 * dt * g) * inv_dmp[j * N + i];
        }
    }

    /* Four corners in the first run's convention:
     * 0=(+h,+h), 1=(+h,-h), 2=(-h,-h), 3=(-h,+h)
     * chiral: 1*w0 beat walks CCW, 3*w0 comb is m == -1 (mod 4)
     * mirror: 1*w0 beat walks CW,  3*w0 comb is m == +1 (mod 4)
     */
    double h = 0.5 * d_side;
    /* A fixed-radius rectangle. Opposite corners remain antipodal.
     * A positive slide narrows the horizontal side and widens the vertical side.
     * Rotation changes the orientation relative to the Cartesian mesh. */
    double slide = (argc >= 10 ? atof(argv[9]) : 0.0) * M_PI / 180.0;
    double rotation = (argc >= 11 ? atof(argv[10]) : 0.0) * M_PI / 180.0;
    double half_width  = h * (cos(slide) - sin(slide));
    double half_height = h * (cos(slide) + sin(slide));
    double cx[4] = { half_width, half_width, -half_width, -half_width };
    double cy[4] = { half_height, -half_height, -half_height, half_height };
    for (int corner = 0; corner < 4; ++corner) {
        double x = cx[corner], y = cy[corner];
        cx[corner] = cos(rotation) * x - sin(rotation) * y;
        cy[corner] = sin(rotation) * x + cos(rotation) * y;
    }
    double su[4], sv[4];
    int allowed_mod = 3; /* m == -1 (mod 4) -> ((m%4)+4)%4 == 3 */
    if (strcmp(mode, "chiral") == 0) {
        su[0]= 1; sv[0]= 1; su[1]=-1; sv[1]= 1; su[2]=-1; sv[2]=-1; su[3]= 1; sv[3]=-1;
        allowed_mod = 3;
    } else if (strcmp(mode, "mirror") == 0) {
        su[0]= 1; sv[0]= 1; su[1]= 1; sv[1]=-1; su[2]=-1; sv[2]=-1; su[3]=-1; sv[3]= 1;
        allowed_mod = 1;
    } else if (strcmp(mode, "instep") == 0) {
        su[0]= 1; sv[0]= 1; su[1]= 1; sv[1]= 1; su[2]= 1; sv[2]= 1; su[3]= 1; sv[3]= 1;
        allowed_mod = 0;
    } else if (strcmp(mode, "checker") == 0) {
        su[0]= 1; sv[0]= 1; su[1]=-1; sv[1]=-1; su[2]= 1; sv[2]= 1; su[3]=-1; sv[3]=-1;
        allowed_mod = 2;
    } else {
        fprintf(stderr, "Unknown mode: %s\n", mode);
        return 1;
    }

    double r_cut1 = 0.36 * d_side, r_cut2 = 0.46 * d_side;
    for (int k = 0; k < 4; k++) {
        for (int j = 0; j < N; j++) {
            double y = -0.5 * L + (j + 0.5) * dx;
            double dy = y - cy[k];
            if (fabs(dy) >= r_cut2) continue;
            for (int i = 0; i < N; i++) {
                double x = -0.5 * L + (i + 0.5) * dx;
                double dxk = x - cx[k];
                double r = hypot(dxk, dy);
                if (r < r_cut2) {
                    double w = quintic_taper(r, r_cut1, r_cut2);
                    u[j * N + i] += su[k] * w * interp_rad(lp.u, lp.N, lp.dr, r);
                    v[j * N + i] += sv[k] * w * interp_rad(lp.v, lp.N, lp.dr, r);
                }
            }
        }
    }

    double inv12dx2 = 1.0 / (12.0 * dx * dx);
    double inv12dx  = 1.0 / (12.0 * dx);
    double half_dt  = 0.5 * dt;
    double dA       = dx * dx;
    double R_det2   = R_det * R_det;

    /* Initial energy of corner 0 (r < 9) and L_init inside R_det */
    double E0_bub = 0.0, L_init = 0.0;
    for (int j = 2; j < N - 2; j++) {
        double y = -0.5 * L + (j + 0.5) * dx;
        int row = j * N;
        for (int i = 2; i < N - 2; i++) {
            double x = -0.5 * L + (i + 0.5) * dx;
            int idx = row + i;
            double ux = (u[idx-2] - 8.0*u[idx-1] + 8.0*u[idx+1] - u[idx+2]) * inv12dx;
            double uy = (u[idx-2*N] - 8.0*u[idx-N] + 8.0*u[idx+N] - u[idx+2*N]) * inv12dx;
            if (x*x + y*y <= R_det2) {
                L_init += -v[idx] * (x * uy - y * ux) * dA;
            }
            if (hypot(x - cx[0], y - cy[0]) < 9.0) {
                E0_bub += (0.5*v[idx]*v[idx] + 0.5*(ux*ux + uy*uy) + pot_v(u[idx])) * dA;
            }
        }
    }

    /* Initial acceleration */
    for (int j = 2; j < N - 2; j++) {
        int row = j * N;
        for (int i = 2; i < N - 2; i++) {
            int idx = row + i;
            double u0 = u[idx];
            double lap = (-u[idx-2] + 16.0*u[idx-1] - 60.0*u0 + 16.0*u[idx+1] - u[idx+2]
                          -u[idx-2*N] + 16.0*u[idx-N] + 16.0*u[idx+N] - u[idx+2*N]) * inv12dx2;
            a[idx] = lap - force_v(u0);
        }
    }

    /* Ring detector: N_TH = 512 angles with bicubic sampling + 4th-order d/dtheta */
    enum { N_TH = 512 };
    double th_cos[N_TH], th_sin[N_TH];
    for (int q = 0; q < N_TH; q++) {
        double th = (2.0 * M_PI * q) / N_TH;
        th_cos[q] = cos(th);
        th_sin[q] = sin(th);
    }
    const double dth = 2.0 * M_PI / N_TH;
    const double inv12dth = 1.0 / (12.0 * dth);
    const double dr_fd = 0.5 * dx;

    int steps = (int)llround(T_end / dt);
    int samp_ring = (int)llround(0.20 / dt); /* 0.20 physical time on BOTH grids (5 @ 0.04, 8 @ 0.025) */
    int samp_disk = 4 * samp_ring;           /* 0.80 physical time on BOTH grids (20 @ 0.04, 32 @ 0.025) */
    if (samp_ring < 1) samp_ring = 1;

    /* Corner-0 cell for exact live 2D oscillon period measurement in T in [200, 390] */
    int c0_i = (int)llround((cx[0] + 0.5 * L) / dx - 0.5);
    int c0_j = (int)llround((cy[0] + 0.5 * L) / dx - 0.5);
    double prev_c0 = u[c0_j * N + c0_i];
    double z_first = -1.0, z_last = -1.0;
    int z_count = 0;

    double w0_live = lp.w0;
    double T0_live = lp.T0;
    double T_spec_start = 400.0;
    double T_spec_end   = T_end;
    int w0_locked = 0;

    /* Window stats: early [75, 175] and late [400, 600] */
    double e_phi_sum = 0.0; int e_phi_cnt = 0;
    double e_n = 0, e_t = 0, e_t2 = 0, e_L = 0, e_tL = 0;
    double l_phi_sum = 0.0; int l_phi_cnt = 0;
    double l_n = 0, l_t = 0, l_t2 = 0, l_L = 0, l_tL = 0;
    /* One-period (1*T0 ~ 3.7) endpoint averages near t=400 and t=600 for exact FTC conservation */
    double L_beg_sum = 0.0, t_beg_sum = 0.0; int L_beg_cnt = 0;
    double L_end_sum = 0.0, t_end_sum = 0.0; int L_end_cnt = 0;

    /* Exact 3*w0 Hann-windowed demodulation over integer cycles in [400, T_spec_end] */
    double *u_re  = calloc(N_TH, sizeof(double));
    double *u_im  = calloc(N_TH, sizeof(double));
    double *ur_re = calloc(N_TH, sizeof(double));
    double *ur_im = calloc(N_TH, sizeof(double));
    double w_sum  = 0.0;

    double *u_ring  = malloc(N_TH * sizeof(double));
    double *ur_ring = malloc(N_TH * sizeof(double));

    /* Optional trace CSV (only when dump_movie or prefix != "none") */
    FILE *ftrace = NULL;
    if (strcmp(prefix, "none") != 0) {
        char tpath[512];
        snprintf(tpath, sizeof(tpath), "%s_trace.csv", prefix);
        ftrace = fopen(tpath, "w");
        fprintf(ftrace, "t,L_disk,Phi_L,c_corner0\n");
    }

    FILE *fpower = NULL;
    if (strcmp(prefix, "none") != 0) {
        char path[512];
        snprintf(path, sizeof(path), "%s_power.csv", prefix);
        fpower = fopen(path, "w");
        if (!fpower) return 3;
        fprintf(fpower, "t,outward_power\n");
    }

    /* Optional native-resolution movie dump over 2 full periods starting at T = 480 */
    FILE *fmov = NULL;
    int mov_frames = 0;
    int mov_target = 72;
    int mov_step0  = (int)llround(480.0 / dt);
    int mov_every  = 1;
    if (dump_movie && strcmp(prefix, "none") != 0) {
        char mpath[512];
        snprintf(mpath, sizeof(mpath), "%s_movie.bin", prefix);
        fmov = fopen(mpath, "wb");
        int hdr[2] = { N, 0 };
        float fhdr[3] = { (float)L, (float)d_side, (float)dx };
        fwrite(hdr, sizeof(int), 2, fmov);
        fwrite(fhdr, sizeof(float), 3, fmov);
    }

    for (int s = 1; s <= steps; s++) {
        for (size_t idx = 0; idx < N2; idx++) {
            double vh = v[idx] * mul_dmp[idx] + half_dt * a[idx] * inv_dmp[idx];
            v[idx] = vh;
            u[idx] += dt * vh;
        }
        for (int j = 2; j < N - 2; j++) {
            int row = j * N;
            for (int i = 2; i < N - 2; i++) {
                int idx = row + i;
                double u0 = u[idx];
                double lap = (-u[idx-2] + 16.0*u[idx-1] - 60.0*u0 + 16.0*u[idx+1] - u[idx+2]
                              -u[idx-2*N] + 16.0*u[idx-N] + 16.0*u[idx+N] - u[idx+2*N]) * inv12dx2;
                a[idx] = lap - force_v(u0);
            }
        }
        for (size_t idx = 0; idx < N2; idx++) {
            v[idx] = (v[idx] + half_dt * a[idx]) * inv_dmp[idx];
        }

        double t = s * dt;
        double c0_now = u[c0_j * N + c0_i];
        if (t >= 200.0 && t < 395.0) {
            if (prev_c0 <= 0.0 && c0_now > 0.0) {
                double frac = -prev_c0 / (c0_now - prev_c0);
                double tz = (s - 1 + frac) * dt;
                if (z_count == 0) z_first = tz;
                z_last = tz;
                z_count++;
            }
        }
        prev_c0 = c0_now;

        if (!w0_locked && t >= 395.0) {
            if (z_count >= 10) {
                T0_live = (z_last - z_first) / (z_count - 1);
                w0_live = 2.0 * M_PI / T0_live;
                int ncyc = (int)floor((T_end - T_spec_start) / T0_live);
                T_spec_end = T_spec_start + ncyc * T0_live;
            }
            mov_every = (int)llround((2.0 * T0_live / mov_target) / dt);
            if (mov_every < 1) mov_every = 1;
            w0_locked = 1;
        }

        int in_early = (t >= 75.0 && t <= 175.0);
        int in_late  = (t >= 400.0 && t <= T_end);
        int want_trace = (ftrace != NULL && (s % samp_disk == 0));

        if (((in_early || in_late) && (s % samp_ring == 0)) || want_trace) {
            for (int q = 0; q < N_TH; q++) {
                double ct = th_cos[q], st = th_sin[q];
                u_ring[q] = bicubic_eval(u, N, L, dx, R_det * ct, R_det * st);
                double up = bicubic_eval(u, N, L, dx, (R_det + dr_fd) * ct, (R_det + dr_fd) * st);
                double um = bicubic_eval(u, N, L, dx, (R_det - dr_fd) * ct, (R_det - dr_fd) * st);
                ur_ring[q] = (up - um) / (2.0 * dr_fd);
            }
            /* Continuum energy flux at the existing detector, sampled on the
             * evolved lattice: integrate -u_t * u_r on the ring. */
            if (fpower && in_late && s % samp_ring == 0) {
                double radial_power = 0.0;
                for (int q = 0; q < N_TH; ++q) {
                    double velocity = bicubic_eval(v, N, L, dx, R_det * th_cos[q], R_det * th_sin[q]);
                    radial_power -= velocity * ur_ring[q];
                }
                fprintf(fpower, "%.6f,%.15e\n", t, radial_power * R_det * dth);
            }
            double phi_L = 0.0;
            for (int q = 0; q < N_TH; q++) {
                int qm2 = (q - 2 + N_TH) % N_TH;
                int qm1 = (q - 1 + N_TH) % N_TH;
                int qp1 = (q + 1) % N_TH;
                int qp2 = (q + 2) % N_TH;
                double uth = (u_ring[qm2] - 8.0*u_ring[qm1] + 8.0*u_ring[qp1] - u_ring[qp2]) * inv12dth;
                phi_L += ur_ring[q] * uth;
            }
            phi_L *= R_det * dth;

            double L_disk = 0.0;
            int do_disk = (s % samp_disk == 0);
            if (do_disk) {
                for (int j = 2; j < N - 2; j++) {
                    double y = -0.5 * L + (j + 0.5) * dx;
                    if (y * y >= R_det2) continue;
                    int row = j * N;
                    for (int i = 2; i < N - 2; i++) {
                        double x = -0.5 * L + (i + 0.5) * dx;
                        if (x*x + y*y > R_det2) continue;
                        int idx = row + i;
                        double ux = (u[idx-2] - 8.0*u[idx-1] + 8.0*u[idx+1] - u[idx+2]) * inv12dx;
                        double uy = (u[idx-2*N] - 8.0*u[idx-N] + 8.0*u[idx+N] - u[idx+2*N]) * inv12dx;
                        L_disk += -v[idx] * (x * uy - y * ux);
                    }
                }
                L_disk *= dA;
                if (ftrace) fprintf(ftrace, "%.4f,%.10e,%.10e,%.8e\n", t, L_disk, phi_L, c0_now);
            }

            if (in_early && (s % samp_ring == 0)) {
                e_phi_sum += phi_L; e_phi_cnt++;
                if (do_disk) { e_n += 1; e_t += t; e_t2 += t*t; e_L += L_disk; e_tL += t*L_disk; }
            }
            if (in_late && (s % samp_ring == 0)) {
                l_phi_sum += phi_L; l_phi_cnt++;
                if (do_disk) {
                    l_n += 1; l_t += t; l_t2 += t*t; l_L += L_disk; l_tL += t*L_disk;
                    if (t <= 400.0 + 2.0 * T0_live) { L_beg_sum += L_disk; t_beg_sum += t; L_beg_cnt++; }
                    if (t >= T_end - 2.0 * T0_live) { L_end_sum += L_disk; t_end_sum += t; L_end_cnt++; }
                }
                if (t >= T_spec_start && t <= T_spec_end) {
                    double frac = (t - T_spec_start) / (T_spec_end - T_spec_start);
                    double wh = 0.5 * (1.0 - cos(2.0 * M_PI * frac));
                    double ph3 = 3.0 * w0_live * (t - T_spec_start);
                    double c3 = cos(ph3) * wh, s3 = sin(ph3) * wh;
                    w_sum += wh;
                    for (int q = 0; q < N_TH; q++) {
                        u_re[q]  += u_ring[q]  * c3;
                        u_im[q]  += u_ring[q]  * s3;
                        ur_re[q] += ur_ring[q] * c3;
                        ur_im[q] += ur_ring[q] * s3;
                    }
                }
            }
        }

        if (fmov && w0_locked && s >= mov_step0 && mov_frames < mov_target) {
            if ((s - mov_step0) % mov_every == 0) {
                float *frame = malloc(N2 * sizeof(float));
                for (size_t idx = 0; idx < N2; idx++) frame[idx] = (float)u[idx];
                fwrite(frame, sizeof(float), N2, fmov);
                free(frame);
                mov_frames++;
            }
        }
    }

    if (ftrace) fclose(ftrace);
    if (fpower) fclose(fpower);
    if (fmov) {
        fseek(fmov, sizeof(int), SEEK_SET);
        fwrite(&mov_frames, sizeof(int), 1, fmov);
        fclose(fmov);
    }

    /* Final corner-0 energy & centroid check */
    double E1_bub = 0.0, qX = 0.0, qY = 0.0;
    for (int j = 2; j < N - 2; j++) {
        double y = -0.5 * L + (j + 0.5) * dx;
        if (fabs(y - cy[0]) >= 9.0) continue;
        int row = j * N;
        for (int i = 2; i < N - 2; i++) {
            double x = -0.5 * L + (i + 0.5) * dx;
            if (fabs(x - cx[0]) >= 9.0) continue;
            if (hypot(x - cx[0], y - cy[0]) >= 9.0) continue;
            int idx = row + i;
            double ux = (u[idx-2] - 8.0*u[idx-1] + 8.0*u[idx+1] - u[idx+2]) * inv12dx;
            double uy = (u[idx-2*N] - 8.0*u[idx-N] + 8.0*u[idx+N] - u[idx+2*N]) * inv12dx;
            double ed = (0.5*v[idx]*v[idx] + 0.5*(ux*ux + uy*uy) + pot_v(u[idx])) * dA;
            E1_bub += ed; qX += x * ed; qY += y * ed;
        }
    }

    double tau_early  = (e_n * e_tL - e_t * e_L) / (e_n * e_t2 - e_t * e_t);
    double phiL_early = e_phi_sum / e_phi_cnt;
    double tau_late   = (l_n * l_tL - l_t * l_L) / (l_n * l_t2 - l_t * l_t);
    double tau_net    = (L_end_sum / L_end_cnt - L_beg_sum / L_beg_cnt) / (t_end_sum / L_end_cnt - t_beg_sum / L_beg_cnt);
    double phiL_late  = l_phi_sum / l_phi_cnt;

    /* Normalize demodulated 3*w0 ring field & compute full azimuthal spectrum m in [-128, +128] */
    double norm = 2.0 / w_sum;
    for (int q = 0; q < N_TH; q++) {
        u_re[q]  *= norm; u_im[q]  *= norm;
        ur_re[q] *= norm; ur_im[q] *= norm;
    }

    FILE *fspec = NULL;
    if (strcmp(prefix, "none") != 0) {
        char spath[512];
        snprintf(spath, sizeof(spath), "%s_spectrum.csv", prefix);
        fspec = fopen(spath, "w");
        fprintf(fspec, "m,Phi_L_m,P_E_m,amp_u_m\n");
    }

    double sum_phiL_m = 0.0, sum_abs_phiL = 0.0;
    double sum_pos_L = 0.0, sum_neg_L = 0.0;
    double sum_allowed_abs = 0.0;
    double phiL_p1 = 0.0, phiL_m1 = 0.0, E_p1 = 0.0, E_m1 = 0.0, E_tot = 0.0;

    for (int m = -128; m <= 128; m++) {
        double cm_re = 0.0, cm_im = 0.0, bm_re = 0.0, bm_im = 0.0;
        for (int q = 0; q < N_TH; q++) {
            double ang = (2.0 * M_PI * m * q) / N_TH;
            double ca = cos(ang), sa = sin(ang);
            cm_re += u_re[q]  * ca + u_im[q]  * sa;
            cm_im += u_im[q]  * ca - u_re[q]  * sa;
            bm_re += ur_re[q] * ca + ur_im[q] * sa;
            bm_im += ur_im[q] * ca - ur_re[q] * sa;
        }
        cm_re /= N_TH; cm_im /= N_TH;
        bm_re /= N_TH; bm_im /= N_TH;

        double cross = bm_im * cm_re - bm_re * cm_im;
        double phi_m = M_PI * R_det * m * cross;
        double pe_m  = M_PI * R_det * (3.0 * w0_live) * cross;
        double amp   = hypot(cm_re, cm_im);
        if (fspec) fprintf(fspec, "%d,%.10e,%.10e,%.10e\n", m, phi_m, pe_m, amp);

        sum_phiL_m += phi_m;
        sum_abs_phiL += fabs(phi_m);
        if (m > 0) sum_pos_L += phi_m;
        if (m < 0) sum_neg_L += phi_m;
        if (((m % 4) + 4) % 4 == allowed_mod) sum_allowed_abs += fabs(phi_m);
        if (m == +1) { phiL_p1 = phi_m; E_p1 = pe_m; }
        if (m == -1) { phiL_m1 = phi_m; E_m1 = pe_m; }
        E_tot += pe_m;
    }
    if (fspec) fclose(fspec);

    double m1_asym = (E_p1 - E_m1) / (fabs(E_p1) + fabs(E_m1) + 1e-30);
    double m1_share = fmax(fabs(phiL_p1), fabs(phiL_m1)) / (sum_abs_phiL + 1e-30);
    double net_hand = fabs(sum_phiL_m) / (fabs(sum_pos_L) + fabs(sum_neg_L) + 1e-30);
    double c4_frac  = sum_allowed_abs / (sum_abs_phiL + 1e-30);
    double k3_cont  = sqrt(fmax(0.0, 9.0 * w0_live * w0_live - M2));

    printf("ROW,%.2f,%.2f,%.3f,%s,%d,%.6f,%.6f,%.6f,%.6f,%.4f,%.4f,%+.6e,%+.6e,%+.6e,%+.6e,%+.6e,%+.6e,%+.6e,%+.6e,%.5f,%.6f,%+.6f,%.8f,%.4e\n",
           d_side, dx, dt, mode, N, w0_live, T0_live, k3_cont, E0_bub, E1_bub,
           hypot(qX/E1_bub - cx[0], qY/E1_bub - cy[0]),
           tau_early, -phiL_early, tau_late, tau_net, -phiL_late, -sum_phiL_m,
           -sum_pos_L, -sum_neg_L, net_hand, m1_share, m1_asym, c4_frac, E_tot);

    free(u); free(v); free(a); free(gam); free(inv_dmp); free(mul_dmp);
    free(u_re); free(u_im); free(ur_re); free(ur_im); free(u_ring); free(ur_ring);
    free(lp.u); free(lp.v);
    return 0;
}
