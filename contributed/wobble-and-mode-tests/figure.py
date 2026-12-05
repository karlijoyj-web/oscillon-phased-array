"""Draw the measured and reconstructed slow torque with the domain controls."""
import argparse
import json
from pathlib import Path

import numpy as np
import pypdfium2 as pdfium
from reportlab.graphics import renderPDF
from reportlab.graphics.shapes import Drawing, Line, PolyLine, Rect, String
from reportlab.lib.colors import HexColor

BASE=Path(__file__).resolve().parent
INK, MUTED, RULE, MEASURED, BEAT = [HexColor(x) for x in
    ("#162f3d","#465e68","#d8e2e5","#15617c","#d17532")]


def draw(base,out):
    wave=np.genfromtxt(base/"wobble/waveform.csv",names=True,delimiter=",")
    records=json.loads((base/"wobble/box_results.json").read_text())
    checks=json.loads((base/"wobble/waveform_results.json").read_text())
    boxes={r["box"]:r for r in records if r["grid"]=="fine"}
    error={r["box"]:r["relative_rms_error"] for r in checks if r["grid"]=="fine"}
    d=Drawing(760,457)
    d.add(Rect(0,0,760,457,strokeColor=None,fillColor=HexColor("#ffffff")))
    def label(x,y,s,sz=11,col=INK,bold=False,anchor="start"):
        d.add(String(x,y,s,fontName="Helvetica-Bold" if bold else "Helvetica",
                     fontSize=sz,textAnchor=anchor,fillColor=col))
    def rule(x1,y1,x2,y2,col=RULE,width=.65,dash=None):
        d.add(Line(x1,y1,x2,y2,strokeColor=col,strokeWidth=width,strokeDashArray=dash))
    label(28,421,"Two frequency bands reproduce the slow recoil",23,bold=True)
    label(29,398,"Four-oscillon square, side 24.80. Measured and reconstructed recoil on the finer grid.",12,MUTED)
    label(29,358,"Slow recoil torque × 100,000",12,bold=True)
    rule(361,362,386,362,MEASURED,2.8); label(392,358,"Measured",10.5)
    rule(477,362,502,362,BEAT,1.5,[4,2]); label(508,358,"Rebuilt from two bands",10.5)
    x0,x1=59,725
    y0,y1=170,340
    scale_x=lambda t:x0+(np.asarray(t)-550)/500*(x1-x0)
    scale_y=lambda y:y0+(np.asarray(y)+8)/16*(y1-y0)
    for tick in (-8,-4,0,4,8):
        yy=float(scale_y(tick));rule(x0,yy,x1,yy,MUTED if tick==0 else RULE,.8 if tick==0 else .55)
        label(x0-10,yy-3,str(tick),9.5,MUTED,anchor="end")
    for tick in range(550,1051,100):
        xx=float(scale_x(tick));label(xx,152,str(tick),10,MUTED,anchor="middle")
    for key,col,width,dash in (("measured_slow_recoil",MEASURED,2.8,None),("reconstructed_slow_recoil",BEAT,1.45,[4,2])):
        x=scale_x(wave["t"][::3]); y=scale_y(1e5*wave[key][::3])
        pts=np.column_stack((x,y)).ravel().tolist()
        d.add(PolyLine(pts,strokeColor=col,strokeWidth=width,strokeDashArray=dash,fillColor=None))
    label(391,132,"Simulation time",10,MUTED,anchor="middle")
    rule(28,118,732,118)
    label(28,100,"Size of simulation box",11,MUTED)
    label(247,100,"Wobble period",11,MUTED,anchor="middle")
    label(446,100,"Wobble amplitude¹",11,MUTED,anchor="middle")
    label(635,100,"Waveform error²",11,MUTED,anchor="middle")
    ref=boxes[92]["windows"][0]["slow_amplitude"]
    for box,yy in zip((92,116,140),(80,62,44)):
        rec=boxes[box]["windows"][0]
        label(28,yy,f"{box} × {box}"+("  (original)" if box==92 else ""),11,bold=box==92)
        label(247,yy,f"{rec['period']:.2f}",11,anchor="middle")
        label(446,yy,f"{100*rec['slow_amplitude']/ref:.0f}%",11,anchor="middle")
        label(635,yy,f"{100*error[box]:.1f}%",11,anchor="middle")
    label(28,23,"¹ Period and amplitude use T = 400–600. Amplitude is relative to the original box.",9,MUTED)
    label(28,9,"² Relative root-mean-square error over T = 550–1050 for periods of 35–100 units. All detectors have radius 32.",9,MUTED)
    pdf=pdfium.PdfDocument(renderPDF.drawToString(d))
    page=pdf[0]
    bmp=page.render(scale=1.8)
    bmp.to_pil().save(out,format="PNG")
    bmp.close(); page.close(); pdf.close()


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--base",type=Path,default=BASE)
    cli.add_argument("--out",type=Path,required=True)
    a=cli.parse_args()
    draw(a.base,a.out)
