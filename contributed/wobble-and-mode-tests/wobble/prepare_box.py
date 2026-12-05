"""Instrument Karli's original chiral square and vary its absorbing boundary."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from prepare import once


def main():
    src=(HERE.parent/'upstream/phased_array_2d.c').read_bytes().decode()
    src=once(src,'    const int N_TH = 512;', '    enum { N_TH = 512, LOW = 4 };')
    src=once(src,'    double L = 92.0;', '    double L = argc > 9 ? atof(argv[9]) : 92.0;')
    src=once(src,'double R_det   = rsponge - 4.0;', 'double R_det   = 32.0;')
    src=once(src,'floor((T_end - T_spec_start)', 'floor((600.0 - T_spec_start)')
    src=once(src,'    /* Optional native-resolution movie', '''    char lowpath[512];
    snprintf(lowpath,sizeof(lowpath),"%s_low.csv",prefix);
    FILE *flow=fopen(lowpath,"w");
    if (!flow) return 3;
    fprintf(flow,"t,recoil");
    double cs_low[LOW][N_TH], sn_low[LOW][N_TH];
    for (int j=0;j<LOW;j++) {
        int m=2*j+1;
        fprintf(flow,",u%d_re,u%d_im,ur%d_re,ur%d_im",m,m,m,m);
        for (int q=0;q<N_TH;q++) {
            cs_low[j][q]=cos(m*dth*q); sn_low[j][q]=-sin(m*dth*q);
        }
    }
    fputc('\\n',flow);
    /* Optional native-resolution movie''')
    src=once(src,'            phi_L *= R_det * dth;', '''            phi_L *= R_det * dth;
            if (in_late && s % samp_ring == 0) {
                fprintf(flow,"%.4f,%.15e",t,-phi_L);
                for (int j=0;j<LOW;j++) {
                    double ur=0,ui=0,vr=0,vi=0;
                    for (int q=0;q<N_TH;q++) {
                        ur+=u_ring[q]*cs_low[j][q]; ui+=u_ring[q]*sn_low[j][q];
                        vr+=ur_ring[q]*cs_low[j][q]; vi+=ur_ring[q]*sn_low[j][q];
                    }
                    fprintf(flow,",%.12e,%.12e,%.12e,%.12e",ur/N_TH,ui/N_TH,vr/N_TH,vi/N_TH);
                }
                fputc('\\n',flow);
            }''')
    src=once(src,'    if (ftrace) fclose(ftrace);','    fclose(flow);\n    if (ftrace) fclose(ftrace);')
    path=HERE/'square_box.c'
    if path.exists():
        assert path.read_bytes()==src.encode()
    else:
        path.write_bytes(src.encode())


if __name__=='__main__':
    main()
