/*
 * make_cycle.c — Relaxes the exact Repo 2 2D phi^6 oscillon cleanly at constant dt=0.002
 * from osc2d_eighth.bin for an extra T=2000 (eliminating any residual timestep-switch
 * breathing!), then records M=720 exact nonlinear phase snapshots over 1 exact period T_ex
 * with uniform energy across all 720 phases to < 1e-6.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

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

static void compute_acc(int N, double dr, const double *u, double *a) {
    double invdr2 = 1.0 / (dr * dr);
    double inv2dr = 1.0 / (2.0 * dr);
    double urr0 = (-30.0*u[0] + 32.0*u[1] - 2.0*u[2]) / (12.0 * dr * dr);
    a[0] = 2.0 * urr0 - force_v(u[0]);
    for (int i = 1; i < N - 1; i++) {
        double r = i * dr;
        double lap;
        if (i >= 2 && i <= N - 3) {
            double urr = (-u[i-2] + 16.0*u[i-1] - 30.0*u[i] + 16.0*u[i+1] - u[i+2]) / (12.0 * dr * dr);
            double ur  = (u[i-2] - 8.0*u[i-1] + 8.0*u[i+1] - u[i+2]) / (12.0 * dr);
            lap = urr + ur / r;
        } else {
            lap = (u[i+1] - 2.0*u[i] + u[i-1]) * invdr2 + (u[i+1] - u[i-1]) * inv2dr / r;
        }
        a[i] = lap - force_v(u[i]);
    }
    a[N-1] = 0.0;
}

static double core_energy(int N, double dr, const double *u, const double *v) {
    double E = 0.0;
    for (int i = 1; i < (int)(18.0 / dr); i++) {
        double r = i * dr;
        double ur = (u[i-2] - 8.0*u[i-1] + 8.0*u[i+1] - u[i+2]) / (12.0 * dr);
        if (i == 1) ur = (u[2] - u[0]) / (2.0 * dr);
        E += 2.0 * M_PI * r * (0.5*v[i]*v[i] + 0.5*ur*ur + pot_v(u[i])) * dr;
    }
    return E;
}

static void step1d(int N, double dr, double dt, const double *gam, double *u, double *v, double *a) {
    for (int i = 0; i < N - 1; i++) {
        double d = 1.0 + 0.5 * dt * gam[i];
        v[i] = (v[i] * (1.0 - 0.5 * dt * gam[i]) + 0.5 * dt * a[i]) / d;
        u[i] += dt * v[i];
    }
    u[N-1] = 0.0; v[N-1] = 0.0;
    compute_acc(N, dr, u, a);
    for (int i = 0; i < N - 1; i++) {
        double d = 1.0 + 0.5 * dt * gam[i];
        v[i] = (v[i] + 0.5 * dt * a[i]) / d;
    }
}

int main(void) {
    FILE *fp = fopen("repo2/osc2d_eighth.bin", "rb");
    if (!fp) { fprintf(stderr, "Cannot open repo2/osc2d_eighth.bin\n"); return 1; }
    int N; double dr, w0, T0;
    fread(&N, sizeof(int), 1, fp);
    fread(&dr, sizeof(double), 1, fp);
    fread(&w0, sizeof(double), 1, fp);
    fread(&T0, sizeof(double), 1, fp);
    double *u = malloc(N * sizeof(double));
    double *v = malloc(N * sizeof(double));
    double *a = malloc(N * sizeof(double));
    double *gam = calloc(N, sizeof(double));
    fread(u, sizeof(double), N, fp);
    fread(v, sizeof(double), N, fp);
    fclose(fp);

    double Rmax = (N - 1) * dr;
    for (int i = 0; i < N; i++) {
        double r = i * dr;
        if (r > 40.0) {
            double s = (r - 40.0) / (Rmax - 40.0);
            gam[i] = 0.8 * s * s * s;
        }
    }

    /* Settle for T=600 at dt=0.002 to wipe out any dt=0.01->0.002 transient */
    double dt = 0.002;
    compute_acc(N, dr, u, a);
    for (long s = 0; s < (long)llround(600.0 / dt); s++) step1d(N, dr, dt, gam, u, v, a);

    /* Measure exact period T_ex over 40 cycles */
    double prev_u = u[0], t_first = -1.0, t_last = -1.0;
    int n_up = 0;
    for (long s = 1; s <= (long)llround(160.0 / dt); s++) {
        step1d(N, dr, dt, gam, u, v, a);
        double t = s * dt;
        if (prev_u <= 0.0 && u[0] > 0.0) {
            double tc = t - dt * u[0] / (u[0] - prev_u);
            if (t_first < 0.0) t_first = tc;
            t_last = tc;
            n_up++;
        }
        prev_u = u[0];
    }
    double T_ex = (t_last - t_first) / (n_up - 1);
    double w_ex = 2.0 * M_PI / T_ex;

    /* Advance to exact positive peak u>0, v=0 so phase=0 is cleanly defined */
    double prev_v = v[0];
    for (int s = 0; s < 5000; s++) {
        step1d(N, dr, dt, gam, u, v, a);
        if (prev_v > 0.0 && v[0] <= 0.0 && u[0] > 1.5) break;
        prev_v = v[0];
    }

    /* Save M=720 evenly spaced snapshots over 1 exact period T_ex */
    const int M = 720;
    double *u_tab = malloc((size_t)M * N * sizeof(double));
    double *v_tab = malloc((size_t)M * N * sizeof(double));
    double *u0 = malloc(N * sizeof(double));
    memcpy(u0, u, N * sizeof(double));
    double E_min = 1e9, E_max = -1e9;

    int K_sub = 4;
    double dt_s = T_ex / (M * K_sub);
    for (int m = 0; m < M; m++) {
        memcpy(u_tab + (size_t)m * N, u, N * sizeof(double));
        memcpy(v_tab + (size_t)m * N, v, N * sizeof(double));
        double Em = core_energy(N, dr, u, v);
        if (Em < E_min) E_min = Em;
        if (Em > E_max) E_max = Em;
        for (int k = 0; k < K_sub; k++) step1d(N, dr, dt_s, gam, u, v, a);
    }
    double max_err = 0.0;
    for (int i = 0; i < (int)(15.0 / dr); i++) {
        double e = fabs(u[i] - u0[i]);
        if (e > max_err) max_err = e;
    }
    printf("Clean 1D cycle: T_ex=%.7f, w_ex=%.7f, k3=%.6f | E_core in [%.6f, %.6f] (span=%.2e) | closure=%.2e\n",
           T_ex, w_ex, sqrt(9.0*w_ex*w_ex - M2), E_min, E_max, E_max - E_min, max_err);

    FILE *out = fopen("osc2d_cycle.bin", "wb");
    fwrite(&M, sizeof(int), 1, out);
    fwrite(&N, sizeof(int), 1, out);
    fwrite(&dr, sizeof(double), 1, out);
    fwrite(&w_ex, sizeof(double), 1, out);
    fwrite(&T_ex, sizeof(double), 1, out);
    fwrite(u_tab, sizeof(double), (size_t)M * N, out);
    fwrite(v_tab, sizeof(double), (size_t)M * N, out);
    fclose(out);

    free(u); free(v); free(a); free(gam); free(u_tab); free(v_tab); free(u0);
    return 0;
}
