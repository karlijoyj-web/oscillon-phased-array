/*
 * Self-contained 1D radial relaxation for the 2D axisymmetric phi^6 oscillon
 * PDE: u_tt = u_rr + (1/r) u_r - (3.24 u - 0.30 u^3 + 0.03 u^5) - gam(r) u_t
 * Reproduces the first run's E = 259.8 T0/8 (pi/4) oscillon snapshot byte for byte.
 */
#include <stdio.h>
#include <stdlib.h>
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

int main(int argc, char **argv) {
    const char *out_peak   = (argc >= 2) ? argv[1] : "osc2d_peak.bin";
    const char *out_eighth = (argc >= 3) ? argv[2] : "osc2d_eighth.bin";

    double Rmax = 60.0, dr = 0.05, dt = 0.01;
    int N = (int)round(Rmax / dr) + 1;
    double *u = calloc(N, sizeof(double));
    double *v = calloc(N, sizeof(double));
    double *a = calloc(N, sizeof(double));
    double *gam = calloc(N, sizeof(double));

    for (int i = 0; i < N; i++) {
        double r = i * dr;
        u[i] = 3.10 * exp(-(r * r) / (2.0 * 2.4 * 2.4));
        if (r > 40.0) {
            double s = (r - 40.0) / (Rmax - 40.0);
            gam[i] = 0.8 * s * s * s;
        }
    }

    double invdr2 = 1.0 / (dr * dr);
    double inv2dr = 1.0 / (2.0 * dr);

    int steps = (int)round(5000.0 / dt);
    double prev_v0 = 0.0, last_t = -1.0, prev_t = -1.0;
    double T0 = 0.0;
    int peak_saved = 0, eighth_step = -1;

    a[0] = 2.0 * 2.0 * (u[1] - u[0]) * invdr2 - force_v(u[0]);
    for (int i = 1; i < N - 1; i++) {
        double r = i * dr;
        double lap = (u[i+1] - 2.0*u[i] + u[i-1]) * invdr2 + (u[i+1] - u[i-1]) * inv2dr / r;
        a[i] = lap - force_v(u[i]);
    }
    a[N-1] = 0.0;

    for (int s = 1; s <= steps + 1000; s++) {
        for (int i = 0; i < N - 1; i++) {
            double d = 1.0 + 0.5 * dt * gam[i];
            v[i] = (v[i] * (1.0 - 0.5 * dt * gam[i]) + 0.5 * dt * a[i]) / d;
            u[i] += dt * v[i];
        }
        u[N-1] = 0.0; v[N-1] = 0.0;

        double urr0 = (-30.0*u[0] + 32.0*u[1] - 2.0*u[2]) / (12.0 * dr * dr);
        a[0] = 2.0 * urr0 - force_v(u[0]);
        for (int i = 1; i < N - 1; i++) {
            double r = i * dr;
            double lap;
            if (i >= 2 && i <= N - 3) {
                double urr = (-u[i-2] + 16.0*u[i-1] - 30.0*u[i] + 16.0*u[i+1] - u[i+2]) / (12.0 * dr * dr);
                double ur = (u[i-2] - 8.0*u[i-1] + 8.0*u[i+1] - u[i+2]) / (12.0 * dr);
                lap = urr + ur / r;
            } else {
                lap = (u[i+1] - 2.0*u[i] + u[i-1]) * invdr2 + (u[i+1] - u[i-1]) * inv2dr / r;
            }
            a[i] = lap - force_v(u[i]);
        }
        for (int i = 0; i < N - 1; i++) {
            double d = 1.0 + 0.5 * dt * gam[i];
            v[i] = (v[i] + 0.5 * dt * a[i]) / d;
        }

        double t = s * dt;
        if (!peak_saved && s > steps - 2000 && prev_v0 > 0.0 && v[0] <= 0.0 && u[0] > 1.5) {
            prev_t = last_t;
            last_t = t;
            if (s >= steps) {
                T0 = last_t - prev_t;
                double w0 = 2.0 * M_PI / T0;
                double k3 = sqrt(9.0 * w0 * w0 - M2);
                double E = 0.0;
                for (int i = 1; i < (int)(20.0 / dr); i++) {
                    double r = i * dr;
                    double ur = (u[i+1] - u[i-1]) * inv2dr;
                    E += 2.0 * M_PI * r * (0.5*v[i]*v[i] + 0.5*ur*ur + pot_v(u[i])) * dr;
                }
                double r_half = 0.0;
                for (int i = 0; i < N; i++) if (u[i] >= 0.5 * u[0]) r_half = i * dr;
                printf("Relaxed 2D radial oscillon (T=%.2f): u0=%.5f, r50=%.3f, E=%.3f, T0=%.5f, w0=%.5f, k3=%.6f, lam3=%.5f, u(10)=%.3e\n",
                       t, u[0], r_half, E, T0, w0, k3, 2.0*M_PI/k3, u[(int)(10.0/dr)]);
                FILE *f = fopen(out_peak, "wb");
                fwrite(&N, sizeof(int), 1, f);
                fwrite(&dr, sizeof(double), 1, f);
                fwrite(&w0, sizeof(double), 1, f);
                fwrite(&T0, sizeof(double), 1, f);
                fwrite(u, sizeof(double), N, f);
                fwrite(v, sizeof(double), N, f);
                fclose(f);
                peak_saved = 1;
                eighth_step = s + (int)round((T0 / 8.0) / dt);
            }
        }
        if (peak_saved && s == eighth_step) {
            printf("Saved T0/8 (pi/4) snapshot at step %d: u0=%.6f, v0=%.6f\n", s, u[0], v[0]);
            FILE *f = fopen(out_eighth, "wb");
            fwrite(&N, sizeof(int), 1, f);
            fwrite(&dr, sizeof(double), 1, f);
            double w0 = 2.0 * M_PI / T0;
            fwrite(&w0, sizeof(double), 1, f);
            fwrite(&T0, sizeof(double), 1, f);
            fwrite(u, sizeof(double), N, f);
            fwrite(v, sizeof(double), N, f);
            fclose(f);
            break;
        }
        prev_v0 = v[0];
    }
    free(u); free(v); free(a); free(gam);
    return 0;
}
