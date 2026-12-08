"""Summarize the sealed evaluation without reopening references or adding comparisons to the scorer."""
import argparse
import csv
from pathlib import Path

from g2.common import CFG, put_bytes, read
from .replay import ROOT, DISCS

NAMES={"gap":"最大空档","tangent":"切线","single":"单位置","multi":"多位置","zero":"零补拍"}


def pct(value):
    return "NA" if value is None else f"{100*value:.2f}%"


def number(value):
    return "NA" if value is None else f"{value:.2f}"


def render(destination):
    ev=ROOT/"evaluation"
    stats=read(ev/"summary.json")
    close=read(ROOT/"closeout.json")
    replay=read(ROOT/"replay-audit.json")
    rows=read(ev/"cases.json")
    nom=stats["nominal"]
    top=nom[0]
    metrics=list(csv.DictReader((ev/"metrics.tsv").read_text().splitlines(),delimiter="\t"))
    classes=close["nominal_top1_references"]
    n_holes=sum(close["holes"].values())
    lines=[
        "# G3-001 · 21 个工业 CT 竞赛盘单次盲评",
        "",
        "第 9 步以五个教学盘冻结的配置完成。每盘分别取 0°、90° 和 180° 起始的 60° 实测弧，各有 121 张旧投影。"
        "在可达范围 0° 至 270° 的实测角中，按 15° 网格去掉初始弧，每组余下 14 个备选角。"
        "每个初始弧独立执行 9 个定位条件、4 种补拍策略和零补拍对照。",
        "",
        f"共 {len(rows):,} 次独立回放，其中 {close['extra_rows']:,} 次各新增一张实测，"
        f"{replay['zero_exposure']:,} 次新增读取为零。21 份全角分割在判决封存后一次开放，共辨认 {n_holes:,} 个封闭参考孔。"
        "各次回放的全盘统计都用自己的观测，未提议或未匹配的孔保留在分母。[原始曝光记录](exposures.tsv) · [全盘明细](evaluation/whole-disc.tsv)",
        "",
        "## 名义定位",
        "",
        f"63 个固定盘与起点中有 {top['no_candidate']} 组无候选。固定 top-1 的参考有孔 {classes.get('hole',0)} 组、"
        f"实材 {classes.get('material',0)} 组、不确定 {classes.get('uncertain',0)} 组。"
        f"满足共同歧义且参考明确的有 {top['eligible']} 组，五种策略均可判的有 {top['common_decided']} 组，"
        f"其中有孔 {top['common_positive_n']} 组、实材 {top['common_negative_n']} 组。"
        "每类先在盘内计算错率，再对有分母的盘等权平均。两类均有分母时报告平衡错误率 BER，缺分母记为 NA。",
        "",
        "| 策略 | 原生可判数 | 共同覆盖漏判率 | 共同覆盖阴性错率 | 共同覆盖 BER | 未判计错 BER | 全盘平均召回 | 每盘误报 |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in nom:
        lines.append(f"| {NAMES[r['strategy']]} | {r['native_decided']} | {pct(r['common_fnr'])} | {pct(r['common_fpr'])} | "
                     f"{pct(r['common_ber'])} | {pct(r['abstain_error_ber'])} | {pct(r['disc_mean_recall'])} | {number(r['disc_mean_fp'])} |")
    lines.extend(["","每盘的召回在该盘三个起点上平均，随后在有孔盘间等权平均。误报数对所有盘等权。"
        "每组仅最高分疑点决定补拍角，全盘所有疑点共享这一次观测。[所有条件及分母](evaluation/metrics.tsv) · [共同歧义样本](evaluation/eligible-top1.tsv)",
        "","## 定位改变了多少次选角","",
        "沿长轴和垂直方向分别施加正负 D/4、D/2 偏移。同一盘、同一起点、同一策略与名义位置配对。下表的漏孔和误报变化只计改选角度的配对。",
        "","| 策略 | 改角 / 可配对 | 漏孔变少 / 变多 | 误报变少 / 变多 | 不可行等原因回退 / 实拍 |",
        "|---|---:|---:|---:|---:|"])
    for method in NAMES:
        if method=="zero":
            continue
        group=[r for r in stats["offsets"] if r["strategy"]==method]
        total=lambda key:sum(r[key] for r in group)
        same=[r for r in rows if r["strategy"]==method]
        lines.append(f"| {NAMES[method]} | {total('changed_angles')} / {total('angle_pairs')} | "
                     f"{total('changed_lower_fn')} / {total('changed_higher_fn')} | "
                     f"{total('changed_lower_fp')} / {total('changed_higher_fp')} | "
                     f"{sum(r['fallback'] is not None for r in same)} / {sum(r['exposures'] for r in same)} |")
    lines.extend(["","改角的比较重复使用同一批盘。配对区间以整盘为单位重采样 2,000 次。"
        "初始投影重叠分层使用等效半径的投影足迹，仅刻画观测方向上的重叠。[偏移逐对结果](evaluation/offset-pairs.tsv) · "
        "[偏移区间](evaluation/offset-effects.tsv) · [按边缘、细长与投影重叠分层](evaluation/strata.tsv)",
        "","## 策略相对最大空档的配对差","",
        "| 策略 | 全盘平均召回差（百分点）与 95% 区间 | 每盘误报差（个）与 95% 区间 |",
        "|---|---:|---:|"])
    for method in ("tangent","single","multi","zero"):
        cells=[]
        for metric,scale in [("disc_mean_recall",100),("disc_mean_fp",1)]:
            r=next(t for t in stats["nominal_pairs"] if t["method"]==method and t["baseline"]=="gap" and t["metric"]==metric)
            fmt=lambda v:"NA" if v is None else f"{v*scale:+.2f}"
            cells.append(f"{fmt(r['delta'])} [{fmt(r['q025'])}, {fmt(r['q975'])}]")
        lines.append(f"| {NAMES[method]} | {cells[0]} | {cells[1]} |")
    lines.extend(["","[全部配对差、区间及有效抽样次数](evaluation/paired-bootstrap.tsv)",
        "","## 评分边界与复核","",
        "实拍使用教学盘冻结阈值 0.05019914、半宽 0.04032167；零补拍为 −0.01104645、半宽 0.00540778。"
        "候选面积上限为 550 mm²。教学标定的实材阴性仅来自 ta、tc 靠后排名的候选，实拍 7 条、零补拍 2 条；"
        "教学集自身缺少 top-1 阴性分母。正负类旧投影可行集合共享支撑和边界扰动。"
        "多位置模型限于枚举的离散位置与一个环带自由度，保守下界为 0。外推范围限于所测样件与几何。",
        "","竞赛数据取自官方发行 ZIP 的历史快照，整包 109,762,897 字节，核对官方 MD5 "
        "d3ec3cac33ee3872329a466b19ae8146。可信导入只解码全角实测，文件目录中的全角参考以 recon_fbp_seg.mat 结尾。"
        "从教学命名约定改为这个官方成员名的修订已在额外曝光前另行封存。"
        "[获取与导入证据](logs/ingest-provenance.json) · [官方记录](https://zenodo.org/records/8041800) · [评分源码锁](scoring-source-lock.json)",
        "","初始弧、全部选角、实际测量、阈值判决依次封存。运行器按单调账本序号记录选择与单行读取。"
        "独立审计比较系统调用中的文件偏移、逐行摘要及两类残差。"
        "[选角封存](choice-seal.json) · [实测审计](replay-audit.json) · [判决封存](prediction-seal.json) · [一次评分封存](score-seal.json)",
        "",f"已核对全部 {close['independently_checked_match_cardinalities']:,} 次全盘一对一匹配的最大匹配数及召回、误报分母。"
        f"63 组初始条件和所有偏移档的评分共有 {len(metrics)} 行。[收尾核对](closeout.json) · [候选真孔覆盖](evaluation/proposal-coverage.tsv)"])
    if close["example"]:
        info=read(ROOT/"example"/"case.json")
        labels={"hole":"有孔","material":"实材","uncertain":"不确定"}
        lines.extend(["","按预登记顺序取得的首个固定歧义疑点来自 "+info["disc"]+
            f" 的 {info['start']}° 起点。名义多位置法选择 {info['angle']:.0f}°，固定核心判为{labels[info['top_prediction']]}，"
            f"全角参考为{labels[info['top_truth']]}。[案例数值](example/case.json) · [两类解释、候选投影差和实测](example/case.npz)"])
    put_bytes(destination,("\n".join(lines)+"\n").encode())


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--output",type=Path,default=ROOT/"RESULTS.md")
    render(parser.parse_args().output)
