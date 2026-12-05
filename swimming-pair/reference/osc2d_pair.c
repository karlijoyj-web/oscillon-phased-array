/*
 * osc2d_pair.c — High-precision threaded 2D two-oscillon optical-binding,
 *                third-harmonic rocket & swimming-molecule PDE solver.
 *
 * PDE (exact Repo 2 phi^6 model):
 *   u_tt = (u_xx + u_yy) - 3.24 u + 0.30 u^3 - 0.03 u^5 - gam(r) u_t
 *
 * Exact Noether identities measured simultaneously on:
 *   - Egg 1 disk (center (-d/2, 0), radius r_egg = 10.0)
 *   - Egg 2 disk (center (+d/2, 0), radius r_egg = 10.0)
 *   - Global pair disk (center (0, 0), radius R_pair = L/2 - 16.0)
 *
 *   dE/dt   = -Phi_E   = -oint (-u_t * d_n u) ds
 *   dP_x/dt = -Phi_Px  = -oint [ (0.5*(u_t^2 + u_x^2 - u_y^2) - V(u))*n_x + (u_x*u_y)*n_y ] ds
 *
 * Plus exact 3*w0 complex Fourier demodulation of power and recoil on all 3 rings,
 * exact energy-weighted core centroids X1(t), X2(t), and exact zero-crossing phase
 * tracking alpha1(t), alpha2(t) of both eggs!
 *
 * Zero-overlap startup: each egg is smoothly quintic-tapered on r in [13, 18]
 * (18 + 18 = 36 < d ~ 40) from the exact 720-phase nonlinear table osc2d_cycle.bin.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <pthread.h>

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
    int M, N;
    double dr, w0, T0;
    double *u_tab, *v_tab;
} CycleTab;

static CycleTab load_cycle(const char *path) {
    FILE *f = fopen(path, "rb");
    if (!f) { fprintf(stderr, "Cannot open %s\n", path); exit(1); }
    CycleTab ct;
    if (fread(&ct.M, sizeof(int), 1, f) != 1 ||
        fread(&ct.N, sizeof(int), 1, f) != 1 ||
        fread(&ct.dr, sizeof(double), 1, f) != 1 ||
        fread(&ct.w0, sizeof(double), 1, f) != 1 ||
        fread(&ct.T0, sizeof(double), 1, f) != 1) {
        fprintf(stderr, "Bad header in %s\n", path); exit(1);
    }
    size_t sz = (size_t)ct.M * ct.N;
    ct.u_tab = malloc(sz * sizeof(double));
    ct.v_tab = malloc(sz * sizeof(double));
    if (fread(ct.u_tab, sizeof(double), sz, f) != sz ||
        fread(ct.v_tab, sizeof(double), sz, f) != sz) {
        fprintf(stderr, "Bad payload in %s\n", path); exit(1);
    }
    fclose(f);
    return ct;
}

static inline double catmull(double p0, double p1, double p2, double p3, double t) {
    return p1 + 0.5 * t * (p2 - p0 + t * (2.0*p0 - 5.0*p1 + 4.0*p2 - p3 + t * (3.0*(p1 - p2) + p3 - p0)));
}

static inline double interp_rad(const double *arr, int N, double dr, double r) {
    double x = r / dr;
    int i0 = (int)floor(x);
    if (i0 >= N - 3) return 0.0;
    double f = x - i0;
    double y0 = (i0 < 1) ? arr[1] : arr[i0 - 1];
    double y1 = arr[i0], y2 = arr[i0 + 1], y3 = arr[i0 + 2];
    return catmull(y0, y1, y2, y3, f);
}

static void sample_cycle(const CycleTab *ct, double phase_deg, double r, double *u_out, double *v_out) {
    double p = fmod(phase_deg, 360.0);
    if (p < 0.0) p += 360.0;
    double mp = (p / 360.0) * ct->M;
    int m0 = (int)floor(mp) % ct->M;
    double tm = mp - floor(mp);
    int mm1 = (m0 - 1 + ct->M) % ct->M;
    int mp1 = (m0 + 1) % ct->M;
    int mp2 = (m0 + 2) % ct->M;
    double u_m[4], v_m[4];
    int ms[4] = {mm1, m0, mp1, mp2};
    for (int k = 0; k < 4; k++) {
        u_m[k] = interp_rad(ct->u_tab + (size_t)ms[k] * ct->N, ct->N, ct->dr, r);
        v_m[k] = interp_rad(ct->v_tab + (size_t)ms[k] * ct->N, ct->N, ct->dr, r);
    }
    *u_out = catmull(u_m[0], u_m[1], u_m[2], u_m[3], tm);
    *v_out = catmull(v_m[0], v_m[1], v_m[2], v_m[3], tm);
}

static inline double bicubic_eval(const double *F, int N, double L, double dx, double x, double y) {
    double gx = (x + 0.5 * L) / dx - 0.5;
    double gy = (y + 0.5 * L) / dx - 0.5;
    int ix = (int)floor(gx), iy = (int)floor(gy);
    double tx = gx - ix, ty = gy - iy;
    if (ix < 2 || ix >= N - 3 || iy < 2 || iy >= N - 3) return 0.0;
    double row[4];
    for (int dy = -1; dy <= 2; dy++) {
        int r = (iy + dy) * N;
        row[dy + 1] = catmull(F[r + ix - 1], F[r + ix], F[r + ix + 1], F[r + ix + 2], tx);
    }
    return catmull(row[0], row[1], row[2], row[3], ty);
}

/* Bicubic value + analytic spatial gradient (ux, uy) */
static inline void cubic_w(double t, double w[4], double dw[4]) {
    double t2 = t * t, t3 = t2 * t;
    w[0]  = -0.5*t + t2 - 0.5*t3;
    w[1]  = 1.0 - 2.5*t2 + 1.5*t3;
    w[2]  = 0.5*t + 2.0*t2 - 1.5*t3;
    w[3]  = -0.5*t2 + 0.5*t3;
    dw[0] = -0.5 + 2.0*t - 1.5*t2;
    dw[1] = -5.0*t + 4.5*t2;
    dw[2] = 0.5 + 4.0*t - 4.5*t2;
    dw[3] = -t + 1.5*t2;
}

static inline void bicubic_grad(const double *F, int N, double L, double dx, double x, double y,
                                double *val, double *fx, double *fy) {
    double inv_dx = 1.0 / dx;
    double gx = (x + 0.5 * L) * inv_dx - 0.5;
    double gy = (y + 0.5 * L) * inv_dx - 0.5;
    int ix = (int)floor(gx), iy = (int)floor(gy);
    double tx = gx - ix, ty = gy - iy;
    if (ix < 2 || ix >= N - 3 || iy < 2 || iy >= N - 3) { *val = *fx = *fy = 0.0; return; }
    double wx[4], dwx[4], wy[4], dwy[4];
    cubic_w(tx, wx, dwx);
    cubic_w(ty, wy, dwy);
    double v0 = 0, vx = 0, vy = 0;
    for (int jy = 0; jy < 4; jy++) {
        int r = (iy - 1 + jy) * N + (ix - 1);
        double sx = wx[0]*F[r] + wx[1]*F[r+1] + wx[2]*F[r+2] + wx[3]*F[r+3];
        double sdx = dwx[0]*F[r] + dwx[1]*F[r+1] + dwx[2]*F[r+2] + dwx[3]*F[r+3];
        v0 += wy[jy] * sx;
        vx += wy[jy] * sdx;
        vy += dwy[jy] * sx;
    }
    *val = v0;
    *fx = vx * inv_dx;
    *fy = vy * inv_dx;
}

typedef struct {
    int N, n_threads;
    double L, dx, dt;
    double *u, *v, *a, *inv_dmp, *mul_dmp;
    double cx1, cx2, r_egg, R_pair;
} Sim2D;

typedef struct {
    Sim2D *s;
    int j0, j1, phase;
    /* Volume diagnostics */
    double E1, E2, P1x, P2x, X1_num, X2_num, E1_c, E2_c, E_pair, P_pair;
} Work2D;

static void *worker_2d(void *arg) {
    Work2D *w = (Work2D *)arg;
    Sim2D *s = w->s;
    const int N = s->N;
    const double dx = s->dx, dt = s->dt, hdt = 0.5 * dt;
    const double inv12dx2 = 1.0 / (12.0 * dx * dx);
    double *u = s->u, *v = s->v, *a = s->a;
    const double *inv_d = s->inv_dmp, *mul_d = s->mul_dmp;

    if (w->phase == 0) {
        /* Half-kick + drift */
        for (int j = w->j0; j < w->j1; j++) {
            int row = j * N;
            for (int i = 2; i < N - 2; i++) {
                int id = row + i;
                double vn = v[id] * mul_d[id] + hdt * a[id] * inv_d[id];
                v[id] = vn;
                u[id] += dt * vn;
            }
        }
    } else if (w->phase == 1) {
        /* Compute acceleration + second half-kick */
        for (int j = w->j0; j < w->j1; j++) {
            int row = j * N;
            for (int i = 2; i < N - 2; i++) {
                int id = row + i;
                double u0 = u[id];
                double lap = (-u[id-2] + 16.0*u[id-1] - 60.0*u0 + 16.0*u[id+1] - u[id+2]
                              -u[id-2*N] + 16.0*u[id-N] + 16.0*u[id+N] - u[id+2*N]) * inv12dx2;
                double an = lap - force_v(u0);
                a[id] = an;
                v[id] = (v[id] + hdt * an) * inv_d[id];
            }
        }
    } else {
        /* Volume diagnostics */
        const double inv12dx = 1.0 / (12.0 * dx), dA = dx * dx, halfL = 0.5 * s->L;
        const double r_e2 = s->r_egg * s->r_egg;
        const double r_c2 = 9.0 * 9.0;
        const double R_p2 = s->R_pair * s->R_pair;
        double E1 = 0, E2 = 0, P1x = 0, P2x = 0, X1n = 0, X2n = 0, E1c = 0, E2c = 0, Ep = 0, Pp = 0;
        for (int j = w->j0; j < w->j1; j++) {
            double y = -halfL + (j + 0.5) * dx;
            double y2 = y * y;
            if (y2 > R_p2) continue;
            int row = j * N;
            for (int i = 2; i < N - 2; i++) {
                double x = -halfL + (i + 0.5) * dx;
                double r2 = x * x + y2;
                if (r2 > R_p2) continue;
                int id = row + i;
                double uc = u[id], vc = v[id];
                double ux = (u[id-2] - 8.0*u[id-1] + 8.0*u[id+1] - u[id+2]) * inv12dx;
                double uy = (u[id-2*N] - 8.0*u[id-N] + 8.0*u[id+N] - u[id+2*N]) * inv12dx;
                double ed = (0.5 * (vc * vc + ux * ux + uy * uy) + pot_v(uc)) * dA;
                double px = (-vc * ux) * dA;
                Ep += ed; Pp += px;
                double dx1 = x - s->cx1, d1_2 = dx1 * dx1 + y2;
                if (d1_2 <= r_e2) {
                    E1 += ed; P1x += px;
                    if (d1_2 <= r_c2) { X1n += x * ed; E1c += ed; }
                }
                double dx2 = x - s->cx2, d2_2 = dx2 * dx2 + y2;
                if (d2_2 <= r_e2) {
                    E2 += ed; P2x += px;
                    if (d2_2 <= r_c2) { X2n += x * ed; E2c += ed; }
                }
            }
        }
        w->E1 = E1; w->E2 = E2; w->P1x = P1x; w->P2x = P2x;
        w->X1_num = X1n; w->X2_num = X2n; w->E1_c = E1c; w->E2_c = E2c;
        w->E_pair = Ep; w->P_pair = Pp;
    }
    return NULL;
}

static void dispatch(Sim2D *s, int phase, Work2D *wa) {
    pthread_t th[32];
    int nt = s->n_threads;
    int j_start = 2, j_end = s->N - 2, total = j_end - j_start;
    int base = total / nt, rem = total % nt, cur = j_start;
    for (int t = 0; t < nt; t++) {
        int len = base + (t < rem ? 1 : 0);
        wa[t].s = s; wa[t].j0 = cur; wa[t].j1 = cur + len; wa[t].phase = phase;
        cur += len;
        if (t > 0) pthread_create(&th[t], NULL, worker_2d, &wa[t]);
    }
    worker_2d(&wa[0]);
    for (int t = 1; t < nt; t++) pthread_join(th[t], NULL);
}

/* Measure exact Noether energy & x-momentum flux crossing circle (cx, 0, R) */
typedef struct {
    double Phi_E;
    double Phi_Px;
} RingFlux;

typedef struct {
    int Nth;
    double R;
    double *u_re, *u_im, *ux_re, *ux_im, *uy_re, *uy_im, *vt_re, *vt_im;
    int n_samp;
} DemodRing;

static DemodRing alloc_demod(int Nth, double R) {
    DemodRing d;
    d.Nth = Nth; d.R = R; d.n_samp = 0;
    d.u_re  = calloc(Nth, sizeof(double)); d.u_im  = calloc(Nth, sizeof(double));
    d.ux_re = calloc(Nth, sizeof(double)); d.ux_im = calloc(Nth, sizeof(double));
    d.uy_re = calloc(Nth, sizeof(double)); d.uy_im = calloc(Nth, sizeof(double));
    d.vt_re = calloc(Nth, sizeof(double)); d.vt_im = calloc(Nth, sizeof(double));
    return d;
}

static void free_demod(DemodRing *d) {
    free(d->u_re); free(d->u_im); free(d->ux_re); free(d->ux_im);
    free(d->uy_re); free(d->uy_im); free(d->vt_re); free(d->vt_im);
}

static RingFlux eval_demod_flux(const DemodRing *d, const double *c_th, const double *s_th) {
    double ds = (2.0 * M_PI * d->R) / d->Nth;
    double sc = 2.0 / d->n_samp;
    double pe = 0.0, px = 0.0;
    for (int q = 0; q < d->Nth; q++) {
        double nx = c_th[q], ny = s_th[q];
        double uc = d->u_re[q]*sc,  us = d->u_im[q]*sc;
        double uxc = d->ux_re[q]*sc, uxs = d->ux_im[q]*sc;
        double uyc = d->uy_re[q]*sc, uys = d->uy_im[q]*sc;
        double vtc = d->vt_re[q]*sc, vts = d->vt_im[q]*sc;
        double urc = uxc*nx + uyc*ny, urs = uxs*nx + uys*ny;
        /* Exact cycle-averaged quadratic Noether fluxes for harmonic component */
        pe += -0.5 * (vtc*urc + vts*urs) * ds;
        double Txx = 0.25 * ((vtc*vtc + vts*vts) + (uxc*uxc + uxs*uxs) - (uyc*uyc + uys*uys) - M2*(uc*uc + us*us));
        double Txy = 0.5  * (uxc*uyc + uxs*uys);
        px += (Txx * nx + Txy * ny) * ds;
    }
    RingFlux rf = {pe, px};
    return rf;
}

static RingFlux measure_ring(const Sim2D *s, double cx, double R, int Nth,
                             const double *c_th, const double *s_th,
                             DemodRing *dm, double c_dem, double s_dem) {
    double ds = (2.0 * M_PI * R) / Nth;
    double pe = 0.0, px = 0.0;
    for (int q = 0; q < Nth; q++) {
        double nx = c_th[q], ny = s_th[q];
        double x = cx + R * nx, y = R * ny;
        double uv, ux, uy;
        bicubic_grad(s->u, s->N, s->L, s->dx, x, y, &uv, &ux, &uy);
        double vt = bicubic_eval(s->v, s->N, s->L, s->dx, x, y);
        double ur = ux * nx + uy * ny;
        pe += (-vt * ur) * ds;
        double Txx = 0.5 * (vt * vt + ux * ux - uy * uy) - pot_v(uv);
        double Txy = ux * uy;
        px += (Txx * nx + Txy * ny) * ds;
        if (dm) {
            dm->u_re[q]  += uv * c_dem; dm->u_im[q]  += uv * s_dem;
            dm->ux_re[q] += ux * c_dem; dm->ux_im[q] += ux * s_dem;
            dm->uy_re[q] += uy * c_dem; dm->uy_im[q] += uy * s_dem;
            dm->vt_re[q] += vt * c_dem; dm->vt_im[q] += vt * s_dem;
        }
    }
    if (dm) dm->n_samp++;
    RingFlux rf = {pe, px};
    return rf;
}

int main(int argc, char **argv) {
    if (argc < 10) {
        fprintf(stderr,
            "Usage: %s <cycle.bin> <d> <phase_left_deg> <L> <dx> <dt> <T_start> <T_end> <out_csv> [n_threads=12] [single_egg=0]\n",
            argv[0]);
        return 1;
    }
    const char *cyc_path = argv[1];
    double d_gap   = atof(argv[2]);
    double ph_left = atof(argv[3]); /* Left egg leads by ph_left degrees */
    double L       = atof(argv[4]);
    double dx      = atof(argv[5]);
    double dt      = atof(argv[6]);
    double T_start = atof(argv[7]);
    double T_end   = atof(argv[8]);
    const char *csv_path = argv[9];
    int n_threads  = (argc >= 11) ? atoi(argv[10]) : 12;
    int single_egg = (argc >= 12) ? atoi(argv[11]) : 0;

    CycleTab ct = load_cycle(cyc_path);
    Sim2D sim;
    sim.L = L; sim.dx = dx; sim.dt = dt;
    sim.N = (int)llround(L / dx);
    sim.n_threads = n_threads;
    sim.cx1 = -0.5 * d_gap;
    sim.cx2 = +0.5 * d_gap;
    sim.r_egg  = 10.0;
    sim.R_pair = 0.5 * L - 16.0;
    double R_sp = 0.5 * L - 12.0;

    size_t N2 = (size_t)sim.N * (size_t)sim.N;
    sim.u = calloc(N2, sizeof(double));
    sim.v = calloc(N2, sizeof(double));
    sim.a = calloc(N2, sizeof(double));
    sim.inv_dmp = malloc(N2 * sizeof(double));
    sim.mul_dmp = malloc(N2 * sizeof(double));

    double halfL = 0.5 * L;
    for (int j = 0; j < sim.N; j++) {
        double y = -halfL + (j + 0.5) * dx;
        for (int i = 0; i < sim.N; i++) {
            double x = -halfL + (i + 0.5) * dx;
            double r = hypot(x, y);
            double g = 0.0;
            if (r > R_sp) {
                double s = (r - R_sp) / (halfL - R_sp);
                if (s > 1.0) s = 1.0;
                g = 0.8 * s * s * s;
            }
            int id = j * sim.N + i;
            sim.inv_dmp[id] = 1.0 / (1.0 + 0.5 * dt * g);
            sim.mul_dmp[id] = (1.0 - 0.5 * dt * g) * sim.inv_dmp[id];
        }
    }

    /* Place Egg 1 (Left, phase +ph_left/2) and Egg 2 (Right, phase -ph_left/2) so Left leads by ph_left
     * AND both eggs have bit-for-bit identical initial energy by time-reversal symmetry around u_peak! */
    double r_cut1 = 13.0, r_cut2 = 18.0;
    if (0.5 * d_gap < r_cut2) { r_cut2 = 0.46 * d_gap; r_cut1 = 0.34 * d_gap; }
    for (int k = 0; k < (single_egg ? 1 : 2); k++) {
        double cx = (k == 0) ? sim.cx1 : sim.cx2;
        double ph = (k == 0) ? (+0.5 * ph_left) : (-0.5 * ph_left);
        for (int j = 0; j < sim.N; j++) {
            double y = -halfL + (j + 0.5) * dx;
            if (fabs(y) >= r_cut2) continue;
            for (int i = 0; i < sim.N; i++) {
                double x = -halfL + (i + 0.5) * dx;
                double r = hypot(x - cx, y);
                if (r < r_cut2) {
                    double w = quintic_taper(r, r_cut1, r_cut2);
                    double uv, vv;
                    sample_cycle(&ct, ph, r, &uv, &vv);
                    sim.u[j * sim.N + i] += w * uv;
                    sim.v[j * sim.N + i] += w * vv;
                }
            }
        }
    }

    /* Initial acceleration */
    double inv12dx2 = 1.0 / (12.0 * dx * dx);
    for (int j = 2; j < sim.N - 2; j++) {
        int row = j * sim.N;
        for (int i = 2; i < sim.N - 2; i++) {
            int id = row + i;
            double u0 = sim.u[id];
            double lap = (-sim.u[id-2] + 16.0*sim.u[id-1] - 60.0*u0 + 16.0*sim.u[id+1] - sim.u[id+2]
                          -sim.u[id-2*sim.N] + 16.0*sim.u[id-sim.N] + 16.0*sim.u[id+sim.N] - sim.u[id+2*sim.N]) * inv12dx2;
            sim.a[id] = lap - force_v(u0);
        }
    }

    /* Precompute ring angles */
    const int N_E = 256, N_P = 512;
    double ce[N_E], se[N_E], cp[N_P], sp[N_P];
    for (int q = 0; q < N_E; q++) { double a = 2.0*M_PI*q/N_E; ce[q]=cos(a); se[q]=sin(a); }
    for (int q = 0; q < N_P; q++) { double a = 2.0*M_PI*q/N_P; cp[q]=cos(a); sp[q]=sin(a); }

    /* Exact finite-radius complex 3*w0 stress-tensor demodulators on all 3 rings */
    DemodRing dm1 = alloc_demod(N_E, sim.r_egg);
    DemodRing dm2 = alloc_demod(N_E, sim.r_egg);
    DemodRing dmp = alloc_demod(N_P, sim.R_pair);
    double w3 = 3.0 * ct.w0;

    /* Window averages over [T_start, T_end] */
    double sum_PE1 = 0, sum_PE2 = 0, sum_Px1 = 0, sum_Px2 = 0, sum_PEp = 0, sum_Pxp = 0;
    int n_win = 0;

    /* Zero-crossing phase & live frequency trackers at Egg 1 and Egg 2 centers */
    double prev_u1 = bicubic_eval(sim.u, sim.N, L, dx, sim.cx1, 0.0);
    double prev_u2 = bicubic_eval(sim.u, sim.N, L, dx, sim.cx2, 0.0);
    double last_zc1 = -1.0, last_zc2 = -1.0;
    double zc1_cal_first = -1.0, zc1_cal_last = -1.0; int n_cal = 0;
    int w3_locked = 0;
    double dalpha_deg = ph_left, da_beg = 0.0, da_end = 0.0; int n_da_beg = 0, n_da_end = 0;

    FILE *csv = fopen(csv_path, "w");
    fprintf(csv, "t,E1,E2,P1x,P2x,X1,X2,E_pair,P_pair,PhiE1,PhiE2,PhiPx1,PhiPx2,PhiEp,PhiPxp,dalpha_deg\n");

    Work2D wa[32];
    long steps = (long)llround(T_end / dt);
    long diag_ring = (long)llround(0.20 / dt);
    long diag_csv  = (long)llround(2.00 / dt);
    if (diag_ring < 1) diag_ring = 1;
    if (diag_csv < 1) diag_csv = 1;

    /* Track P1x, P2x, P_pair, X1, X2 over a 60-unit window (~1 slow wobble cycle) at start and end */
    double avg_half = fmin(30.0, 0.15 * (T_end - T_start));
    double P1_beg = 0, P2_beg = 0, Pp_beg = 0, E1_beg = 0, E2_beg = 0, X1_beg = 0, X2_beg = 0, t_beg_sum = 0; int nbeg = 0;
    double P1_end = 0, P2_end = 0, Pp_end = 0, E1_end = 0, E2_end = 0, X1_end = 0, X2_end = 0, t_end_sum = 0; int nend = 0;

    for (long s = 0; s <= steps; s++) {
        double t = s * dt;

        double cur_u1 = bicubic_eval(sim.u, sim.N, L, dx, sim.cx1, 0.0);
        double cur_u2 = bicubic_eval(sim.u, sim.N, L, dx, sim.cx2, 0.0);
        if (s > 0) {
            if (prev_u1 <= 0.0 && cur_u1 > 0.0) {
                last_zc1 = t - dt * cur_u1 / (cur_u1 - prev_u1);
                if (t >= 120.0 && t < T_start - 1.0) {
                    if (zc1_cal_first < 0.0) zc1_cal_first = last_zc1;
                    zc1_cal_last = last_zc1; n_cal++;
                }
            }
            if (prev_u2 <= 0.0 && cur_u2 > 0.0) last_zc2 = t - dt * cur_u2 / (cur_u2 - prev_u2);
            if (last_zc1 > 0.0 && last_zc2 > 0.0) {
                double T_use = (w3_locked) ? (6.0 * M_PI / w3) : ct.T0;
                double raw_da = ((last_zc2 - last_zc1) / T_use) * 360.0;
                while (raw_da < -180.0) raw_da += 360.0;
                while (raw_da >  180.0) raw_da -= 360.0;
                dalpha_deg = raw_da;
            }
        }
        prev_u1 = cur_u1; prev_u2 = cur_u2;

        if (!w3_locked && t >= T_start - 1e-9) {
            if (n_cal >= 10) {
                double T_live = (zc1_cal_last - zc1_cal_first) / (n_cal - 1);
                w3 = 3.0 * (2.0 * M_PI / T_live);
            }
            w3_locked = 1;
        }

        if (s % diag_ring == 0) {
            int in_win = (t >= T_start - 1e-9 && t <= T_end + 1e-9);
            int do_csv = (s % diag_csv == 0);
            if (in_win || do_csv) {
                double c3 = cos(w3 * t), s3 = sin(w3 * t);
                RingFlux r1 = measure_ring(&sim, sim.cx1, sim.r_egg, N_E, ce, se, in_win ? &dm1 : NULL, c3, s3);
                RingFlux r2 = measure_ring(&sim, sim.cx2, sim.r_egg, N_E, ce, se, in_win ? &dm2 : NULL, c3, s3);
                RingFlux rp = measure_ring(&sim, 0.0, sim.R_pair, N_P, cp, sp, in_win ? &dmp : NULL, c3, s3);
                if (in_win) {
                    sum_PE1 += r1.Phi_E; sum_PE2 += r2.Phi_E;
                    sum_Px1 += r1.Phi_Px; sum_Px2 += r2.Phi_Px;
                    sum_PEp += rp.Phi_E; sum_Pxp += rp.Phi_Px;
                    n_win++;
                    if (t <= T_start + 2.0*avg_half) { da_beg += dalpha_deg; n_da_beg++; }
                    if (t >= T_end   - 2.0*avg_half) { da_end += dalpha_deg; n_da_end++; }
                }
                if (do_csv) {
                    dispatch(&sim, 2, wa);
                    double E1=0,E2=0,P1x=0,P2x=0,X1n=0,X2n=0,E1c=0,E2c=0,Ep=0,Pp=0;
                    for (int k = 0; k < sim.n_threads; k++) {
                        E1 += wa[k].E1; E2 += wa[k].E2; P1x += wa[k].P1x; P2x += wa[k].P2x;
                        X1n += wa[k].X1_num; X2n += wa[k].X2_num; E1c += wa[k].E1_c; E2c += wa[k].E2_c;
                        Ep += wa[k].E_pair; Pp += wa[k].P_pair;
                    }
                    double X1 = (E1c > 1e-9) ? X1n / E1c : sim.cx1;
                    double X2 = (E2c > 1e-9) ? X2n / E2c : sim.cx2;
                    if (t >= T_start - 1e-9 && t <= T_start + 2.0*avg_half + 1e-9) {
                        P1_beg += P1x; P2_beg += P2x; Pp_beg += Pp; E1_beg += E1; E2_beg += E2;
                        X1_beg += X1; X2_beg += X2; t_beg_sum += t; nbeg++;
                    }
                    if (t >= T_end - 2.0*avg_half - 1e-9 && t <= T_end + 1e-9) {
                        P1_end += P1x; P2_end += P2x; Pp_end += Pp; E1_end += E1; E2_end += E2;
                        X1_end += X1; X2_end += X2; t_end_sum += t; nend++;
                    }
                    fprintf(csv, "%.3f,%.6f,%.6f,%.8e,%.8e,%.8f,%.8f,%.6f,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.4f\n",
                            t, E1, E2, P1x, P2x, X1, X2, Ep, Pp,
                            r1.Phi_E, r2.Phi_E, r1.Phi_Px, r2.Phi_Px, rp.Phi_E, rp.Phi_Px, dalpha_deg);
                }
            }
        }
        if (s < steps) {
            dispatch(&sim, 0, wa);
            dispatch(&sim, 1, wa);
        }
    }
    fclose(csv);

    /* Exact finite-radius 3*w0 Noether fluxes on all 3 rings */
    RingFlux d1 = eval_demod_flux(&dm1, ce, se);
    RingFlux d2 = eval_demod_flux(&dm2, ce, se);
    RingFlux dp = eval_demod_flux(&dmp, cp, sp);

    double dt_span = (t_end_sum/nend) - (t_beg_sum/nbeg);
    double dP1_dt = (P1_end/nend - P1_beg/nbeg) / dt_span;
    double dP2_dt = (P2_end/nend - P2_beg/nbeg) / dt_span;
    double dPp_dt = (Pp_end/nend - Pp_beg/nbeg) / dt_span;
    double F1_3 = -d1.Phi_Px, F2_3 = -d2.Phi_Px, Fcm_3 = -dp.Phi_Px;
    double F1_b = -sum_Px1 / n_win, F2_b = -sum_Px2 / n_win, Fcm_b = -sum_Pxp / n_win;
    double dX1 = X1_end/nend - X1_beg/nbeg, dX2 = X2_end/nend - X2_beg/nbeg;

    printf("SUM d=%.3f ph=%6.2f L=%.0f dx=%.2f w0=%.6f | "
           "Fcm3=%+.5e Fcm12_3=%+.5e Fcm_bb=%+.5e dPp/dt=%+.5e | "
           "Fbind3=%+.5e Fbind_bb=%+.5e dPrel/dt=%+.5e | "
           "P3=%.5e P1_3=%.5e P2_3=%.5e (P2-P1)_3=%+.5e | "
           "dXcm=%+.4e dd=%+.4e da=%.3f->%.3f\n",
           d_gap, ph_left, L, dx, w3/3.0,
           Fcm_3, F1_3 + F2_3, Fcm_b, dPp_dt,
           0.5*(F2_3 - F1_3), 0.5*(F2_b - F1_b), 0.5*(dP2_dt - dP1_dt),
           dp.Phi_E, d1.Phi_E, d2.Phi_E, d2.Phi_E - d1.Phi_E,
           0.5*(dX1 + dX2), dX2 - dX1, da_beg/n_da_beg, da_end/n_da_end);

    free(sim.u); free(sim.v); free(sim.a); free(sim.inv_dmp); free(sim.mul_dmp);
    free(ct.u_tab); free(ct.v_tab);
    free_demod(&dm1); free_demod(&dm2); free_demod(&dmp);
    return 0;
}
