"""Add a time-resolved, all-frequency energy detector to the same evolution."""
from pathlib import Path

from prepare_solver import replace_once

HERE = Path(__file__).resolve().parent


def main():
    code = (HERE / "rectangle.c").read_text(encoding="utf-8")
    code = replace_once(code, "    /* Optional native-resolution movie dump", """    FILE *fpower = NULL;
    if (strcmp(prefix, "none") != 0) {
        char path[512];
        snprintf(path, sizeof(path), "%s_power.csv", prefix);
        fpower = fopen(path, "w");
        if (!fpower) return 3;
        fprintf(fpower, "t,outward_power\\n");
    }

    /* Optional native-resolution movie dump""")
    code = replace_once(code, "            double phi_L = 0.0;", """            /* Continuum energy flux at the existing detector, sampled on the
             * evolved lattice: integrate -u_t * u_r on the ring. */
            if (fpower && in_late && s % samp_ring == 0) {
                double radial_power = 0.0;
                for (int q = 0; q < N_TH; ++q) {
                    double velocity = bicubic_eval(v, N, L, dx, R_det * th_cos[q], R_det * th_sin[q]);
                    radial_power -= velocity * ur_ring[q];
                }
                fprintf(fpower, "%.6f,%.15e\\n", t, radial_power * R_det * dth);
            }
            double phi_L = 0.0;""")
    code = replace_once(code, "    if (ftrace) fclose(ftrace);", "    if (ftrace) fclose(ftrace);\n    if (fpower) fclose(fpower);")
    target = HERE / "rectangle_power.c"
    if target.exists():
        assert target.read_bytes() == code.encode()
    else:
        target.write_bytes(code.encode())


if __name__ == "__main__":
    main()
