# Nonaka 球头激波与近壁网格

[工况与来源](reference/conditions.yaml) · [16×16 输入](b/case.yaml) · [24×24 输入](d/case.yaml) · [参考点](reference/shock.csv) · [网格研究](../../checks/regression/README.md#本地加密网格研究)

两套输入均指定显式推进，与历史计算一致。原始工况 d 使用当时的显式默认值。

[网格、云图及曲线](results/nonaka.png) · [结果汇总](results/refine.csv) · [逐点数据](results/nonaka-points.csv)

## 条件和对照方法

依据 [GDTk Eilmer §8.1](https://gdtk.uqcloud.net/docs/eilmer/gallery-of-examples-v4/) 的 Nonaka 等 2000 年图 10 工况。半径 7 mm，速度 3490 m/s，压力 4850 Pa，氮氧质量比 0.767/0.233。293 K 是 GDTk 复现假设。这里另假定两温壁温均为 300 K，非催化。使用 Air-5 双温、Park93-GDTk、Mutation++ 输运、显式 CFL 0.25。外半径 12 mm。阶数表示对流空间重构阶数。

[公开对照图](https://gdtk.uqcloud.net/docs/eilmer/gallery-of-examples-v4/gallery/nonaka-2T-model-shock-shape.png) SHA256 为 67f8b3518ebfe28fc55e0326842001b33e98e703d9f75424fbd3e560c230af8b。手工读取上下两侧实验符号的近似中点，未采用 Eilmer 计算实线。横轴像素 166–523 对应 0–90°，纵轴像素 425–68 对应 0–0.6。按 5° 间隔读数，原始纵坐标在 [实验读图表](reference/shock.csv)。纵向 ±2 像素相当于 Δ/R 约 ±0.0034，仅为读图尺度，未包含上下侧差异、测量不确定度或图像转绘误差。

沿每一排径向单元寻找最大压力梯度，取相邻中心中点，按距球心距离除以半径再减一得到 Δ/R。图中白虚线标注提取位置。首排有非零极角，不能等同 0°。逐点沿角度线性插值，仅对五案共同覆盖且梯度峰不在边缘的实验角度计算误差，空值表示缺少有效区间。half_spacing_R 是近轴峰所在两中心半间距除以半径，仅表示定位分辨率。MAE、RMSE 和 max_abs 均为 Δ/R 的绝对量。实验验收阈值尚未冻结。

## 复现

在仓库根目录配置好依赖后运行。每个算例需新目录，已有五案可直接执行最后一条。

```bash
source scripts/env.sh
bash scripts/refine.sh runs/refine/a 16 16 1 12000 --wall-um 100
bash scripts/refine.sh runs/refine/b 16 16 2 12000 --wall-um 100
bash scripts/refine.sh runs/refine/c 16 16 2 12000
bash scripts/refine.sh runs/refine/d 24 24 2 20000 --wall-um 75
bash scripts/refine.sh runs/refine/e 16 16 2 18000 --wall-um 50
python3 scripts/nonaka.py
```

16×16 的首层 50 μm 算例使用 256 个单元。若在整个 5 mm 径向区间保持 50 μm 均匀间距，同样 16 个角向单元需 1600 个单元。局部加密节省 84% 单元，仅比较相同首层厚度，外层与激波区精度需另行确认。调整首层厚度也会改变激波区的间距。

## 本轮结果

五案均通过稳态调试判据。5° 至 85° 共 17 点，24×24 二阶首层 75 μm 的 Δ/R 平均绝对偏差 0.01038，均方根偏差 0.01180，最大绝对偏差 0.02103。近轴首排 2.50° 处 Δ/R 为 0.11381，半间距为 0.00954R。图上零度约 0.113，未纳入误差。

同一 16×16 首层 100 μm 网格，一阶与二阶 MAE 分别为 0.01187 与 0.01181，差异小于读图尺度。未证明激波位置显著改善。固定二阶与单元数，首层从 100 降至 50 μm，峰值热流从 13.52 增至 19.76 MW/m²，变化约 46%。近轴热流出现低谷。应分别检查轴线边界、径向与角向分辨率，保持激波带间距固定再加密近壁，并独立对照热流实验。该图只验证激波轮廓趋势。

## 近轴温度与质量分数

![两组网格的近轴剖面](results/nonaka-profiles.png)

[工况 b 数据](results/nonaka-b.csv)与[工况 d 数据](results/nonaka-d.csv)取自上述历史计算的 result/stagnation.csv。用 python/stagnation.py 提取邻接轴边界的首排单元中心，分别位于 3.75° 和 2.50°。横轴为距球面距离，按球心距减 7 mm 计算，图放大前 2 mm，CSV 保留全段，坐标单位 m，压力 Pa。温度实线为 T，虚线为 Tv，竖点线为压力梯度峰定位的激波。五组分质量分数为各分密度除以总密度。

两案同时改变了采样角度、网格数和首层高度。该图仅比较数值解，未插值到 0°，无独立驻点线温度或组分参考数据，不能判定这两项的实验误差或网格收敛。使用 `python3 scripts/case_profiles.py nonaka` 从归档 CSV 重绘。
