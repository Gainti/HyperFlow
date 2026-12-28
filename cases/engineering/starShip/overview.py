"""Render an offline index of the merged CSVs and field plots for one run."""
from pathlib import Path
import json
import sys
import numpy as np


def overview(d):
    data=json.loads((d/'summary.json').read_text())
    step=data['step']
    history,monitor=[np.genfromtxt(d/(name+'.csv'),names=True,delimiter=',',ndmin=1)
                     for name in ('history','monitor')]
    assert history['step'][-1]==monitor['step'][-1]==step
    rows=''
    for group,keys,labels in [(history,['rho','mx','my','mz','E'],['总质量','X 动量','Y 动量','Z 动量','总能量']),
                              (monitor,['extra_R'+str(j) for j in [0,1,2,3,4,10]],
                               ['N','O','NO','N₂','O₂','振动电子能'])]:
        for key,label in zip(keys,labels):
            r=group[key]
            ratio=r[-1]/r.max() if r.max()>0 else 0
            rows+=f'<tr><th>{label}</th><td>{r[0]:.4e}</td><td>{r[-1]:.4e}</td><td>{ratio:.4g}</td></tr>'
    startup=step<=200
    stage='一阶启动' if startup else '二阶续算'
    note='第 201 步切换二阶。当前仅用于检查启动和续算条件。' if startup else '请结合残差、守恒和载荷变化判断收敛。'
    page=f"""<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>星舰再入 · 第 {step} 步</title>
<style>
body{{margin:auto;padding:3vw;max-width:1100px;background:#f6f8fa;color:#142f42;font:16px/1.7 system-ui,sans-serif}}
b,a{{color:#075d73}}h2{{margin-top:2em}}img,table{{width:100%;background:white}}
th,td{{text-align:right;padding:.5em;border-bottom:1px solid #d8e3ec;font-variant-numeric:tabular-nums}}
th:first-child{{text-align:left}}section{{display:flex;flex-wrap:wrap;gap:12px}}
section div{{padding:14px;background:white;border-left:4px solid #087583;flex:1;min-width:150px}}strong{{display:block;font-size:22px}}
</style>
<b>HyperFlow　/　Air-5 双温　/　{stage}</b>
<h1>星舰再入　70 km · 60°</h1>
<p>第 {step} 步　·　547,036 单元　·　7,000 m/s　·　非催化等温壁 1,000 K</p>
<p>{note} 局部峰值和气动力不能直接用作飞行预测。五组分模型不含电离。</p>
<section><div>平动温度峰值<strong>{data['peak_T_K']:,.0f} K</strong></div>
<div>振动温度峰值<strong>{data['peak_Tv_K']:,.0f} K</strong></div>
<div>最后一步 CFL<strong>{data['cfl']:.4g}</strong></div>
<div>整步重试合计<strong>{data['retries']}</strong></div></section>
<p><a href="#fields">流场</a>　<a href="#wall">壁面</a>　<a href="#history">残差</a>　<a href="summary.json">原始汇总</a></p>"""
    for stem,title,desc in [
        ('fields','网格与流场','X = 0 m 截面，船头朝右，来流从右下方吹向左上方。灰色为船体。'),
        ('windward','迎风面局部放大','船身中段 Y = 22 至 23 m。注意近壁梯度和网格分辨率。'),
        ('species','组分和速度投影','五组分质量分数分别着色。截面流线仅用于观察投影速度。'),
        ('wall','壁面投影',f'左为 +Z 侧，右为 −Z 侧。取第 {step-1} 步状态的相邻单元压力和壁面热流。热流图采用幂次 0.35 色标。'),
        ('history','迭代历史','L1 残差按本段各方程峰值归一化。横轴为迭代步。')]:
        page+=f'<h2 id="{stem}">{title}</h2><p>{desc}</p><a href="{stem}.png"><img src="{stem}.png" alt="{title}"></a>'
    page+=f"""<table><tr><th>方程</th><th>段初 L1</th><th>段末 L1</th><th>段末 / 峰值</th></tr>{rows}</table>
<p>全段最低密度 {monitor['min_rho'].min():.4g} kg/m³，最低压力 {monitor['min_pressure'].min():.4g} Pa。
末步局部块回退 {int(history['block_fallback_cells'][-1])} 个单元。
全场最大质量分数和偏差 {data['max_species_sum_error']:.3g}。</p>
<p>末次壁面通量积分得到阻力 {data['drag_N']/1000:.3f} kN、升力 {data['lift_N']/1000:.3f} kN，
总热流 {data['heat_W']/1e6:.3f} MW，热流绝对峰值 {data['peak_abs_heat_W_m2']/1e6:.3f} MW/m²。
参考面积为 π × 4.5² m²。尚无网格收敛或实验符合性证明。</p>
<p><a href="history.csv">流动残差 CSV</a>　<a href="monitor.csv">热化学与监控 CSV</a></p></html>"""
    (d/'index.html').write_text(page,encoding='utf8')


if __name__=='__main__':
    overview(Path(sys.argv[1]))
