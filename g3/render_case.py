"""Render a fixed competition case with ReportLab scientific line plots and real reconstruction pixels."""
import argparse
import json
from pathlib import Path

import numpy as np
import PIL
from PIL import Image as PILImage
import pypdfium2 as pdfium
import reportlab
from reportlab.graphics import renderPDF
from reportlab.graphics.charts.lineplots import LinePlot
from reportlab.graphics.shapes import Drawing, Image, Line, Rect, String
from reportlab.lib.colors import HexColor, white
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

INK = HexColor("#152c3b")
MUTED = HexColor("#465c67")
BLUE = HexColor("#126883")
ORANGE = HexColor("#b95017")
RULE = HexColor("#bccbd0")


def render(folder, font_path):
    if not font_path.is_file():
        raise ValueError("set --font to a Chinese TrueType font")
    pdfmetrics.registerFont(TTFont("FigureHan", str(font_path)))
    meta=json.loads((folder/"case.json").read_text(encoding="utf-8"))
    with np.load(folder/"case.npz") as file:
        a={k:file[k] for k in file.files}
    drawing=Drawing(1000,740)
    drawing.add(Rect(0,0,1000,740,fillColor=white,strokeColor=None))
    def text(x,y,value,size=12,color=INK,anchor="start",font="FigureHan"):
        drawing.add(String(x,y,value,fontName=font,fontSize=size,fillColor=color,textAnchor=anchor))
    def line(x1,y1,x2,y2,color=RULE,width=.7):
        drawing.add(Line(x1,y1,x2,y2,strokeColor=color,strokeWidth=width))
    def legend(x,y,color,words):
        line(x,y+3,x+16,y+3,color,1.8)
        text(x+21,y,words,10,MUTED)
    def chart(x,y,w,h,series,xrange,yrange,xticks,yticks,precision):
        plot=LinePlot()
        plot.x,plot.y,plot.width,plot.height=x,y,w,h
        plot.data=[list(zip(xs.tolist(),ys.tolist())) for xs,ys,_ in series]
        for i,(_,_,color) in enumerate(series):
            plot.lines[i].strokeColor=color
            plot.lines[i].strokeWidth=1.15
        for axis,span,ticks in [(plot.xValueAxis,xrange,xticks),(plot.yValueAxis,yrange,yticks)]:
            axis.valueMin,axis.valueMax=map(float,span)
            axis.valueSteps=[float(v) for v in ticks]
            axis.strokeColor=RULE
            axis.strokeWidth=.65
            axis.labels.fontName="Helvetica"
            axis.labels.fillColor=MUTED
            axis.labels.fontSize=8.8
        plot.yValueAxis.labelTextFormat="%."+str(precision)+"f"
        plot.yValueAxis.visibleGrid=1
        plot.yValueAxis.gridStrokeColor=HexColor("#e2e9eb")
        plot.yValueAxis.gridStrokeWidth=.5
        drawing.add(plot)
    text(40,697,f"竞赛盘 {meta['disc']} 的一次补拍",25)
    text(40,669,f"固定疑点 {meta['candidate']}     初始观测 {meta['start']}° 至 {meta['start']+meta['initial_span']}°     名义定位     多位置法预选 {meta['angle']:.0f}°",13,MUTED)
    line(40,649,960,649)
    image=a["image"]
    core=a["fixed_core"]
    yy,xx=np.nonzero(core)
    center_y,center_x=int(np.round(yy.mean())),int(np.round(xx.mean()))
    half=32
    y0=int(np.clip(center_y-half,0,image.shape[0]-2*half))
    x0=int(np.clip(center_x-half,0,image.shape[1]-2*half))
    crop=np.s_[y0:y0+2*half,x0:x0+2*half]
    interior=core.copy()
    for dy,dx in [(1,0),(-1,0),(0,1),(0,-1)]:
        interior &= np.roll(core,(dy,dx),axis=(0,1))
    outline=core & ~interior
    def panel(array,window,x,size):
        data=np.uint8(np.clip(array/(1.45*meta["mu_per_mm"]),0,1)*255)
        rgb=np.repeat(data[:,:,None],3,axis=2)
        rgb[outline]=[255,160,60]
        if window:
            rgb=rgb[crop]
        raster=PILImage.fromarray(rgb)
        if window:
            raster=raster.resize((256,256),resample=PILImage.Resampling.NEAREST)
        drawing.add(Image(x,417,size,size,raster))
    panel_w=190
    for x,title in [(78,"初始重建"),(402,"有孔解释"),(726,"实材解释")]:
        text(x,620,title,15)
    panel(image,False,78,panel_w)
    panel(a["explanations"][0],True,402,panel_w)
    panel(a["explanations"][1],True,726,panel_w)
    scale=panel_w/image.shape[0]
    drawing.add(Rect(78+x0*scale,417+(image.shape[0]-y0-2*half)*scale,
                     2*half*scale,2*half*scale,strokeColor=HexColor("#a6dceb"),
                     strokeWidth=1,fillColor=None))
    text(78,398,"方框标出两幅解释的同一局部。",10.5,MUTED)
    text(402,398,f"旧投影 RMS  {meta['old_rms_plus_minus'][0]:.5f}",10.5,MUTED)
    text(726,398,f"旧投影 RMS  {meta['old_rms_plus_minus'][1]:.5f}",10.5,MUTED)
    text(40,370,f"橙线为固定核心。局部宽 {2*half*meta['pixel_mm']:.1f} mm。三图灰度共用 0 至 {1.45*meta['mu_per_mm']:.3f} /mm。旧投影 RMS 容差 {meta['old_tolerance']:.5f}。",11,MUTED)
    line(40,353,960,353)
    grid=a["grid_deg"]
    xdet=a["detector_mm"]
    plus,minus=a["closest_plus_minus"]
    obs=a["new_measurement"]
    text(40,324,"候选角的预测差",15)
    text(365,324,f"{meta['angle']:.0f}° 整行实测投影",15)
    text(688,324,"两类解释的局部残差",15)
    text(40,305,"噪声归一化距离",10,MUTED)
    text(365,305,"线积分",10,MUTED)
    text(688,305,"实测减去最近可行投影",10,MUTED)
    ymax=float(np.ceil(max(a["single_curve"].max(),a["multi_curve"].max())))
    chart(66,165,233,123,[(grid,a["single_curve"],BLUE),(grid,a["multi_curve"],ORANGE)],
          (grid.min(),grid.max()),(0,ymax),np.arange(75,271,45),np.linspace(0,ymax,4),1)
    top=float(np.ceil(obs.max()*2)/2)
    chart(392,165,230,123,[(xdet,obs,INK)],(xdet.min(),xdet.max()),(-.1,top),
          [-50,-25,0,25,50],np.linspace(0,top,4),1)
    active=np.flatnonzero(abs(plus-minus)>.04*abs(plus-minus).max())
    left=max(0,int(active[0])-5)
    right=min(len(xdet),int(active[-1])+6)
    zoom=slice(left,right)
    residuals=[(obs-plus)[zoom],(obs-minus)[zoom]]
    extent=max(.025,float(np.ceil(max(abs(y).max() for y in residuals)*20)/20))
    chart(720,165,224,123,[(xdet[zoom],y,c) for y,c in zip(residuals,[BLUE,ORANGE])],
          (xdet[left],xdet[right-1]),(-extent,extent),
          np.round(np.linspace(xdet[left],xdet[right-1],4),1),[-extent,0,extent],2)
    text(182,136,"补拍角度（°）",10,MUTED,anchor="middle")
    text(508,136,"探测器位置（mm）",10,MUTED,anchor="middle")
    text(832,136,"探测器位置（mm）",10,MUTED,anchor="middle")
    legend(59,113,BLUE,"单位置")
    legend(170,113,ORANGE,"多位置")
    legend(390,113,INK,"实测（560 通道）")
    legend(720,113,BLUE,"有孔")
    legend(814,113,ORANGE,"实材")
    line(40,93,960,93)
    labels={"material":"实材","hole":"有孔","uncertain":"不确定"}
    text(40,65,f"该核心判为{labels[meta['top_prediction']]}，全角参考为{labels[meta['top_truth']]}。归一化残差分别为有孔 {meta['rho_plus']:.3f}、实材 {meta['rho_minus']:.3f}。",14)
    text(40,40,f"判别差 {meta['difference']:.3f}，教学盘冻结阈值 {meta['threshold']:.3f}，不确定半宽 {meta['halfwidth']:.3f}。案例按预先登记的顺序选取。",11,MUTED)
    # PDFium rasterizes the vector axes, text and original image panels in memory.
    doc=pdfium.PdfDocument(renderPDF.drawToString(drawing))
    page=doc[0]
    bitmap=page.render(scale=2.)
    bitmap.to_pil().save(folder/"case.png")
    bitmap.close()
    page.close()
    doc.close()
    print(f"2000 x 1480 PNG; ReportLab {reportlab.Version}; Pillow {PIL.__version__}; font {font_path.name}")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("folder",type=Path)
    parser.add_argument("--font",type=Path,default=Path("C:/Windows/Fonts/msyh.ttc"))
    args=parser.parse_args()
    render(args.folder,args.font)
