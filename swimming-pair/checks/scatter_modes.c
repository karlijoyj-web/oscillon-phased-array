/* Elastic partial-wave scattering on the saved phi^6 oscillon.
 * Adapted from Gemini 4 Neon's reference/scatter_3w0.c. The probe uses
 * angular order 0 or 1 and an adjustable incident phase. A free run sets
 * the phase reference for the same drive and grid. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#define M2  3.24
#define LAM 0.30
#define MU  0.03

static int angular_order;
static double drive_phase;
enum { MAX_RADIAL_SAMPLES = 1300 };

static inline double force_v(double c) { double c2=c*c; return c*(M2 - LAM*c2 + MU*c2*c2); }
static inline double Vpp(double c)     { double c2=c*c; return M2 - 3.0*LAM*c2 + 5.0*MU*c2*c2; }

static void compute_acc(int N, double dr, const double *u, double *a,
                        const double *du, double *da, int with_osc, double src_val, int i_src) {
    double invdr2 = 1.0/(dr*dr), inv2dr = 1.0/(2.0*dr);
    double urr0 = (-30*u[0]+32*u[1]-2*u[2])/(12*dr*dr);
    a[0] = 2.0*urr0 - force_v(u[0]);
    double durr0 = (-30*du[0]+32*du[1]-2*du[2])/(12*dr*dr);
    da[0] = angular_order ? 0.0 : 2.0*durr0 - (with_osc ? Vpp(u[0]) : M2)*du[0];
    for (int i = 1; i < N - 1; i++) {
        double r = i * dr, lap, dlap;
        if (i >= 2 && i <= N - 3) {
            lap  = (-u[i-2]+16*u[i-1]-30*u[i]+16*u[i+1]-u[i+2])/(12*dr*dr)
                 + (u[i-2]-8*u[i-1]+8*u[i+1]-u[i+2])/(12*dr*r);
            dlap = (-du[i-2]+16*du[i-1]-30*du[i]+16*du[i+1]-du[i+2])/(12*dr*dr)
                 + (du[i-2]-8*du[i-1]+8*du[i+1]-du[i+2])/(12*dr*r);
        } else {
            lap  = (u[i+1]-2*u[i]+u[i-1])*invdr2 + (u[i+1]-u[i-1])*inv2dr/r;
            dlap = (du[i+1]-2*du[i]+du[i-1])*invdr2 + (du[i+1]-du[i-1])*inv2dr/r;
        }
        a[i]  = lap - force_v(u[i]);
        da[i] = dlap - (angular_order*angular_order/(r*r) + (with_osc ? Vpp(u[i]) : M2))*du[i];
    }
    /* Gaussian ring source at r_src */
    for (int i = i_src - 20; i <= i_src + 20; i++) {
        if (i > 0 && i < N - 1) {
            double d = (i - i_src) * dr;
            da[i] += src_val * exp(-d * d / 0.16);
        }
    }
    a[N-1] = 0.0; da[N-1] = 0.0;
}

static void run_scatter(int with_osc, double *re_out, double *im_out, int *N_out, double *dr_out, double *w3_out) {
    FILE *fp = fopen("repo2/osc2d_eighth.bin", "rb");
    int N; double dr, w0, T0;
    if (!fp || fread(&N, sizeof N, 1, fp) != 1 || fread(&dr, sizeof dr, 1, fp) != 1 ||
        fread(&w0, sizeof w0, 1, fp) != 1 || fread(&T0, sizeof T0, 1, fp) != 1 ||
        N < 4 || N > MAX_RADIAL_SAMPLES || !isfinite(dr) || dr <= 0 || (N-1)*dr <= 42) {
        fprintf(stderr, "Expected the archived radial seed in repo2/osc2d_eighth.bin\n");
        exit(EXIT_FAILURE);
    }
    double *u = calloc(N, 8), *v = calloc(N, 8), *a = calloc(N, 8);
    if (fread(u, sizeof *u, N, fp) != (size_t)N || fread(v, sizeof *v, N, fp) != (size_t)N) {
        fprintf(stderr, "Incomplete radial field or velocity\n");
        exit(EXIT_FAILURE);
    }
    fclose(fp);

    double *du = calloc(N, 8), *dv = calloc(N, 8), *da = calloc(N, 8), *gam = calloc(N, 8);
    double Rmax = (N - 1) * dr;
    for (int i = 0; i < N; i++) {
        double r = i * dr;
        if (r > 42.0) { double s = (r - 42.0)/(Rmax - 42.0); gam[i] = 0.8*s*s*s; }
    }
    double w3 = 3.0 * 1.7017735;
    double dt = 0.005;
    int i_src = (int)llround(36.0 / dr);
    long steps = (long)llround(350.0 / dt);
    long s_dem = (long)llround(180.0 / dt);

    memset(re_out, 0, N * sizeof(double));
    memset(im_out, 0, N * sizeof(double));
    int nd = 0;

    compute_acc(N, dr, u, a, du, da, with_osc, 0.0, i_src);
    for (long s = 1; s <= steps; s++) {
        double t = s * dt;
        double ramp = (t < 20.0) ? (0.5*(1.0 - cos(M_PI*t/20.0))) : 1.0;
        double src = ramp * cos(w3 * t + drive_phase);
        for (int i = 0; i < N - 1; i++) {
            double d = 1.0 + 0.5*dt*gam[i], m = (1.0 - 0.5*dt*gam[i])/d;
            v[i]  = v[i]*m + 0.5*dt*a[i]/d;   u[i]  += dt*v[i];
            dv[i] = dv[i]*m + 0.5*dt*da[i]/d; du[i] += dt*dv[i];
        }
        u[N-1]=v[N-1]=du[N-1]=dv[N-1]=0.0;
        compute_acc(N, dr, u, a, du, da, with_osc, src, i_src);
        for (int i = 0; i < N - 1; i++) {
            double d = 1.0 + 0.5*dt*gam[i];
            v[i]  = (v[i] + 0.5*dt*a[i])/d;
            dv[i] = (dv[i] + 0.5*dt*da[i])/d;
        }
        if (s >= s_dem && s % 4 == 0) {
            double c = cos(w3 * t), sn = sin(w3 * t);
            for (int i = 0; i < N; i++) {
                re_out[i] += du[i] * c;
                im_out[i] += du[i] * sn;
            }
            nd++;
        }
    }
    for (int i = 0; i < N; i++) { re_out[i] *= 2.0/nd; im_out[i] *= 2.0/nd; }
    *N_out = N; *dr_out = dr; *w3_out = w3;
    free(u); free(v); free(a); free(du); free(dv); free(da); free(gam);
}

int main(int argc, char **argv) {
    if (argc != 3) {
        fprintf(stderr, "Usage: %s angular_order_0_or_1 drive_phase_radians\n", argv[0]);
        return 1;
    }
    angular_order = atoi(argv[1]);
    drive_phase = atof(argv[2]);
    if (angular_order < 0 || angular_order > 1) return 1;
    double f_re[MAX_RADIAL_SAMPLES], f_im[MAX_RADIAL_SAMPLES];
    double s_re[MAX_RADIAL_SAMPLES], s_im[MAX_RADIAL_SAMPLES];
    int N; double dr, w3;
    run_scatter(0, f_re, f_im, &N, &dr, &w3);
    run_scatter(1, s_re, s_im, &N, &dr, &w3);
    double k3 = sqrt(w3*w3 - M2);

    /* Fit the complex profile on [14,30] to a*H_m^(2) + b*H_m^(1). */
    double res[2][4]; /* 0=free, 1=scat: a_re, a_im, b_re, b_im */
    for (int mode = 0; mode < 2; mode++) {
        const double *yr = (mode==0) ? f_re : s_re;
        const double *yi = (mode==0) ? f_im : s_im;
        /* Least squares fit of y(r) = c1*J_m(kr) + c2*Y_m(kr). */
        double A11=0, A12=0, A22=0, B1r=0, B1i=0, B2r=0, B2i=0;
        for (int i = (int)(14.0/dr); i <= (int)(30.0/dr); i++) {
            double r = i * dr;
            double j0v = jn(angular_order, k3*r), y0v = yn(angular_order, k3*r);
            A11 += j0v*j0v; A12 += j0v*y0v; A22 += y0v*y0v;
            B1r += j0v*yr[i]; B1i += j0v*yi[i];
            B2r += y0v*yr[i]; B2i += y0v*yi[i];
        }
        double det = A11*A22 - A12*A12;
        double c1r = (A22*B1r - A12*B2r)/det, c1i = (A22*B1i - A12*B2i)/det;
        double c2r = (-A12*B1r + A11*B2r)/det, c2i = (-A12*B1i + A11*B2i)/det;
        /* With exp(-i*w*t), H_m^(1) is outgoing. Its coefficient is
         * (c1-i*c2)/2. The incoming coefficient is (c1+i*c2)/2. */
        double br = 0.5*(c1r + c2i), bi = 0.5*(c1i - c2r);
        double ar = 0.5*(c1r - c2i), ai = 0.5*(c1i + c2r);
        res[mode][0]=ar; res[mode][1]=ai; res[mode][2]=br; res[mode][3]=bi;
        double mag_a = hypot(ar,ai), mag_b = hypot(br,bi);
        /* S_mode = b / a */
        double Sr = (br*ar + bi*ai)/(mag_a*mag_a), Si = (bi*ar - br*ai)/(mag_a*mag_a);
        double ang = atan2(Si, Sr);
        printf("mode=%s |a|=%.5e |b|=%.5e |b/a|=%.5f arg(b/a)=%+.5f rad\n",
               mode==0?"FREE":"SCAT", mag_a, mag_b, hypot(Sr,Si), ang);
    }
    /* Compute ratio S = S_scat / S_free */
    double a0r=res[0][0],a0i=res[0][1],b0r=res[0][2],b0i=res[0][3];
    double a1r=res[1][0],a1i=res[1][1],b1r=res[1][2],b1i=res[1][3];
    double s0r=(b0r*a0r+b0i*a0i)/(a0r*a0r+a0i*a0i), s0i=(b0i*a0r-b0r*a0i)/(a0r*a0r+a0i*a0i);
    double s1r=(b1r*a1r+b1i*a1i)/(a1r*a1r+a1i*a1i), s1i=(b1i*a1r-b1r*a1i)/(a1r*a1r+a1i*a1i);
    double Sr=(s1r*s0r+s1i*s0i)/(s0r*s0r+s0i*s0i), Si=(s1i*s0r-s1r*s0i)/(s0r*s0r+s0i*s0i);
    double d0 = 0.5 * atan2(Si, Sr);
    printf("m=%d phase=%.9f |S|=%.8f delta=%.8f argS=%.8f\n",
           angular_order, drive_phase, hypot(Sr,Si), d0, 2.0*d0);
    return 0;
}
