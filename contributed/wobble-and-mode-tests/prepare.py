"""Set geometry and noninvasive diagnostics in the published oscillon solver."""
from hashlib import sha1
from pathlib import Path

BASE = Path(__file__).resolve().parent


def once(source, old, new):
    if source.count(old) != 1:
        raise ValueError(old)
    return source.replace(old, new)


def main():
    data = (BASE / 'upstream/phased_array_2d.c').read_bytes()
    assert sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest() == 'bb3cc4a31a1e0cc874f8fcaab5434fd458745b3f'
    src = data.decode()
    src = once(src, '    const int N_TH = 512;', '    enum { N_TH = 512 };')
    src = once(src, '    double L = 92.0;', '''    /* Supplemental arguments after the original eight. */
    double angle = (argc > 9 ? atof(argv[9]) : 80.0) * M_PI / 180.0;
    double spin = (argc > 10 ? atof(argv[10]) : 0.0) * M_PI / 180.0;
    double L = argc > 11 ? atof(argv[11]) : 92.0;''')
    src = once(src, 'double R_det   = rsponge - 4.0;', 'double R_det   = argc > 12 ? atof(argv[12]) : 32.0;')
    src = once(src, '''    double h = 0.5 * d_side;
    double cx[4] = { +h, +h, -h, -h };
    double cy[4] = { +h, -h, -h, +h };''', '''    double ra = argc > 13 ? atof(argv[13]) : 14.0;
    double rb = argc > 14 ? atof(argv[14]) : 21.5;
    double cx[4] = {ra*cos(spin), rb*cos(spin+angle), -ra*cos(spin), -rb*cos(spin+angle)};
    double cy[4] = {ra*sin(spin), rb*sin(spin+angle), -ra*sin(spin), -rb*sin(spin+angle)};''')
    src = once(src, 'if (y <= 0.0 || y > R_det) continue;', 'if (fabs(y - cy[0]) >= 9.0) continue;')
    src = once(src, 'if (x <= 0.0 || x > R_det) continue;', 'if (fabs(x - cx[0]) >= 9.0) continue;')
    src = once(src, '    /* Optional native-resolution movie', '''    char trackname[512];
    snprintf(trackname, sizeof(trackname), "%s_cores.csv", prefix);
    FILE *fcores = fopen(trackname,"w");
    if (!fcores) return 3;
    fprintf(fcores,"t,inner,outer,opposite_inner,opposite_outer\\n");
    fprintf(fcores,"0,%.15e,%.15e,%.15e,%.15e\\n",
        bicubic_eval(u,N,L,dx,cx[0],cy[0]),bicubic_eval(u,N,L,dx,cx[1],cy[1]),
        bicubic_eval(u,N,L,dx,cx[2],cy[2]),bicubic_eval(u,N,L,dx,cx[3],cy[3]));
    char initname[512];
    snprintf(initname, sizeof(initname), "%s_initial.csv", prefix);
    FILE *finit = fopen(initname,"w");
    if (!finit) return 3;
    fprintf(finit,"L_init,inner_x,inner_y,outer_x,outer_y\\n%.15e,%.15e,%.15e,%.15e,%.15e\\n",L_init,cx[0],cy[0],cx[1],cy[1]);
    fclose(finit);
    /* Optional native-resolution movie''')
    src = once(src, '        int in_early =', '''        if (s % samp_ring == 0)
            fprintf(fcores,"%.4f,%.15e,%.15e,%.15e,%.15e\\n",t,
                bicubic_eval(u,N,L,dx,cx[0],cy[0]),bicubic_eval(u,N,L,dx,cx[1],cy[1]),
                bicubic_eval(u,N,L,dx,cx[2],cy[2]),bicubic_eval(u,N,L,dx,cx[3],cy[3]));
        int in_early =''')
    src = once(src, '    if (ftrace) fclose(ftrace);','    fclose(fcores);\n    if (ftrace) fclose(ftrace);')
    target = BASE / 'inphase.c'
    if target.exists():
        assert target.read_bytes() == src.encode()
    else:
        target.write_bytes(src.encode())


if __name__ == '__main__':
    main()
