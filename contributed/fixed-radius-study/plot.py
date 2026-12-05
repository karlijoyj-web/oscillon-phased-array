"""Draw the measured geometry, disk recoil and outgoing power in one figure."""
import argparse
import json
import math
from pathlib import Path

import pypdfium2 as pdfium
from reportlab.graphics import renderPDF
from reportlab.graphics.shapes import Circle, Drawing, Line, Polygon, Rect, String
from reportlab.lib.colors import HexColor

HERE = Path(__file__).resolve().parent
PAPER, INK, MUTED, GRID = [HexColor(x) for x in ("#ffffff","#16303d","#46606a","#d3e1e2")]
FINE, COARSE, DOT = [HexColor(x) for x in ("#225484","#7fb5ae","#bd542e")]
ANGLES=(0,.75,1.5,3)
COLS=(249,391,533,675)


def render(report, output):
    d=Drawing(760,534)
    d.add(Rect(0,0,760,534,fillColor=PAPER,strokeColor=None))
    def label(x,y,s,size=11,color=INK,bold=False,anchor="start"):
        d.add(String(x,y,s,fontName="Helvetica-Bold" if bold else "Helvetica",
                     fontSize=size,textAnchor=anchor,fillColor=color))
    def rule(x1,y1,x2,y2,color=GRID,width=.7):
        d.add(Line(x1,y1,x2,y2,strokeColor=color,strokeWidth=width))
    indexed={(r["grid"],r["slide"]):r for r in report["cases"] if r["rotation"]==0}
    label(27,499,"A small change of shape reverses the recoil",23,bold=True)
    label(28,476,"Each release starts on the same circle. The four oscillons keep the same order of pulses.",12.5,MUTED)
    label(28,431,"Initial geometry",13,bold=True)
    label(28,411,"Radius 17.89",11,MUTED)
    label(28,377,"Corner shift",11.5,MUTED)
    label(28,358,"Width by height",11.5,MUTED)
    cy,rr=425,31
    for x,angle in zip(COLS,ANGLES):
        record=indexed["fine",angle]
        hx=rr*record["width"]/(2*record["radius"])
        hy=rr*record["height"]/(2*record["radius"])
        d.add(Circle(x,cy,rr,fillColor=None,strokeColor=GRID,strokeWidth=1.2))
        pts=[(x+hx,cy+hy),(x+hx,cy-hy),(x-hx,cy-hy),(x-hx,cy+hy)]
        d.add(Polygon([v for pt in pts for v in pt],fillColor=None,strokeColor=MUTED,strokeWidth=1))
        for px,py in pts:
            d.add(Circle(px,py,2.75,strokeColor=None,fillColor=DOT))
        label(x,377,"0° (square)" if angle==0 else f"{angle:g}°",12,bold=True,anchor="middle")
        label(x,358,f"{record['width']:.2f} × {record['height']:.2f}",10.5,MUTED,anchor="middle")
    rule(28,341,732,341)
    label(28,319,"Recoil inside the measuring circle",15,bold=True)
    label(28,301,"Torque in simulation units, multiplied by 100,000. Positive is counterclockwise.",10.5,MUTED)
    for x,col,s in ((491,COARSE,"0.25 grid"),(602,FINE,"0.16 grid")):
        d.add(Rect(x,319,11,7,fillColor=col,strokeColor=None))
        label(x+16,318,s,10.5,MUTED)
    y0,step=210,27
    for tick in (-2,-1,0,1,2):
        y=y0+tick*step
        rule(176,y,725,y,MUTED if tick==0 else GRID,1.2 if tick==0 else .6)
        label(162,y-4,f"{tick:+d}" if tick else "0",10.5,MUTED,anchor="end")
    for x,angle in zip(COLS,ANGLES):
        for grid,col,offset in (("coarse",COARSE,-12),("fine",FINE,12)):
            v=1e5*indexed[grid,angle]["disk_torque"]
            y=y0+step*v
            d.add(Rect(x+offset-9,min(y0,y),18,abs(y-y0),fillColor=col,strokeColor=None))
            if grid=="fine":
                label(x+offset,y+(4 if v>=0 else -12),f"{v:+.2f}",10,FINE,bold=True,anchor="middle")
    rule(28,119,732,119)
    label(28,97,"Power crossing the circle",14.5,bold=True)
    label(28,80,"Finer grid, as a percentage of the square's power",10.5,MUTED)
    label(28,55,"At 3× the pulse frequency",11)
    label(28,34,"All frequencies",11)
    for x,angle in zip(COLS,ANGLES):
        r=indexed["fine",angle]
        label(x,55,f"{100+r['harmonic_power_change_pct']:.2f}%",11.5,bold=True,anchor="middle")
        q=r.get("outward_power_change_pct",{}).get("hann_400_600")
        label(x,34,"unsampled" if q is None else f"{100+q:.2f}%",10.5,MUTED,anchor="middle")
    label(28,11,"Each run evolved freely to T = 600. Power and recoil were evaluated over the late window from T = 400 to 600.",9,MUTED)
    doc=pdfium.PdfDocument(renderPDF.drawToString(d))
    page=doc[0]
    bmp=page.render(scale=1.75)
    bmp.to_pil().save(output,format="PNG")
    bmp.close()
    page.close()
    doc.close()


if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--report",type=Path,default=HERE/"results.json")
    cli.add_argument("--out",type=Path,required=True)
    opt=cli.parse_args()
    render(json.loads(opt.report.read_text()),opt.out)
