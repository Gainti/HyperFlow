# Nonaka 迎风半球 · 双温空气隐式稳态试验

从均匀来流重新计算，不读旧流场。本页区分短程试验与达到稳态的结果。原 BDF2 结果已撤下。

## 48×48 稳态结果

以 [grid48](grid48/case.yaml) 的 10,000 → 1 为主对照，前 500 步由 0.5 升至 10,000，第 501–1250 步保持目标，随后回到 1。只对 LU-SGS 隐式修正使用这一参数。共 2218 步，最大归一化残差 9.97e-7（NO）、收支 2.91e-8、末段漂移 3.62e-7。累计 558 次整步减半，平均阻尼 0.876，44.0% 单元更新局部回退。不能据此称固定 10,000 能收敛。总热流 4345.54 W，峰值 29.978 MW/m²，仅作辅助诊断。

![图 8 与图 9 对照](results/steady48/comparison.png)

| 对照量 | HyperFlow | Eilmer |
|---|---:|---:|
| 近轴 Δ/R | 0.10606（1.25°） | 0.10296（0°） |
| 近轴最高 T / K | 5553 | 6022 |
| 近轴最高 Tv / K | 4605 | 4865 |

激波定位半间距约 0.00463 R。对 116 个 Eilmer 共同角度的 Δ/R 平均绝对误差为 0.00397，最大 0.01496。实验上下两侧各 17 点，平均绝对误差分别为 0.01250、0.01038。近轴温度在共同位置的平均绝对误差分别为 251 K 和 390 K，按激波对齐后为 197 K 和 446 K。N 和 NO 的 log10 质量分数平均绝对误差分别为 0.547 和 0.401 个数量级。温度及痕量组分差异仍明显，尚未完成网格或实验验收。

[激波逐点数据](results/steady48/shock-points.csv) · [误差统计](results/steady48/shock-errors.csv) · [驻点线](results/steady48/stagnation.csv) · [双温与五组分误差](results/steady48/profile-errors.csv) · [壁面](results/steady48/wall.csv) · [全方程诊断](results/steady48/diagnostic.json)

![网格和流场](results/steady48/fields.png)
![迭代历史](results/steady48/convergence.png)

## 工况与参考量

[Eilmer 2024-07-03 教程 §3.4](https://gdtk.uqcloud.net/pdfs/eilmer-tutorial-guide-2024-07-03.pdf#page=19) 和 [GDTk 2T 输入](https://github.com/gdtk-uq/gdtk/blob/master/examples/lmr/2D/sphere-nonaka/2T/job.lua) 给出半径 7 mm、速度 3490 m/s、压力 4850 Pa、T = Tv = 293 K 的轴对称来流，氮气和氧气质量分数分别为 0.767、0.233。由混合气体状态方程取密度 0.0574374 kg/m³。教程用 Gupta 双温反应、激波拟合和两阶段移动网格，公开输入用滑移壁。HyperFlow 保留 Park93-GDTk、Mutation++ 输运与能量交换、无滑移非催化 300 K 冷壁。模型、壁面及激波处理差异共同影响结果，单次比较不能分离各自贡献。

[工况](reference/conditions.yaml) · [图 8 和图 9 曲线坐标](reference/tutorial.csv)。脚本从 PDF 第 23 页读取矢量折线和实验标记中心。图 8 的角度单位为度，纵坐标为径向脱体距离 Δ/R，upper 和 lower 为实验两侧，Eilmer 为计算曲线。图 9 使用距球面距离除以半径，T 与 Tv 单位 K，五组分质量分数按对数轴还原。折线顶点并非原始采样表，实验不确定度和矢量简化误差未知。

## 网格与判据

[48²](grid48/case.yaml)、[72²](grid72/case.yaml)、[96²](grid96/case.yaml)、[144²](grid144/case.yaml) 分别含 2304、5184、9216、20736 个单元，首层厚度分别为 37.5、25、18.75、12.5 μm。用 python/sphere.py 生成贴体同心网格，等角度覆盖 0–90°，法向几何拉伸至半径 12 mm，轴线对称、赤道外推、外边界远场。采用二阶重构、HLLE、固定网格和 Block LU-SGS 伪时间。每案单进程、单线程。主线按网格线数同比延长渐增与切换步数。下表中固定指升阶后目标固定，仍会对非法更新整步减半。局部回退单元使用至多 1 的显式 CFL。

所有方程空间残差取绝对值之和，按各自历史峰值归一化（峰值不超过 1e-14 时保留绝对值），最大值须 ≤ 1e-6。质量、能量净流出除以相应绝对通量和的一半，取绝对值须 ≤ 1e-5。末 200 步总热流、峰值热流、轴向力及峰值电子数密度的极差相对窗口最大绝对值须 ≤ 1e-4。达到步数上限单独标记。只对通过上述检查的同组运行计算加速比。

近轴取第一排单元中心。沿每条径向线在正压力梯度最大处取相邻单元中心中点，以半间距表示定位尺度。激波位置在支撑角度内线性插值到参考点，拒绝边缘标记，无轴上外推。温度及组分在激波层内共同坐标比较，温度误差用 K，组分比较 log10 质量分数的绝对差。aligned 同时平移激波位置用于观察松弛，保留原始坐标结果。

## 原面耦合的 48² 扫描

[全部 10 组统计](results/summary.csv) · [实际 CFL、密度残差与重试](results/scan.png)。固定目标 2、5、10、20、50、100 在源项 Jacobian 扰动时失败。固定目标 1 到 2000 步仍有 249 次重试，全方程最大归一化残差 0.0812。自适应目标 5、20、100 在 2000 步分别为 0.0253、0.0317、0.0248，均未稳态。目标 100 最高实际 CFL 1.462，末步 0.840，46.3% 的单元更新使用局部显式回退，其中约 99.1% 涉及低于 1e-12 的痕量组分负预测。此比例不能直接解释为整步拒绝率。

[未收敛对照示意](results/g48-c100-adaptive/unconverged/comparison.png) · [网格和流场](results/g48-c100-adaptive/unconverged/fields.png) · [收敛历史](results/g48-c100-adaptive/unconverged/convergence.png) · [逐项残差](results/g48-c100-adaptive/unconverged/diagnostic.json)。以上均为过程诊断，不能用于正式验收。

## 复现

从仓库根目录使用启用 AIR_PROBE 的 Release 构建。依赖及速率来源见[项目说明](../../../README.md)。配置 FLOW、GDTK_RATES、MPP_DATA_DIRECTORY 和 PYTHONPATH 后执行。参考提取需 Poppler 的 pdftocairo。脚本只接受指定版本 PDF。每个批次使用新目录，求解失败时保留日志并返回非零，仍可单独生成汇总。

```bash
bash scripts/nonaka.sh runs/primary48 --flux --cfl 10000 --finish 1250 1 --steps 6000
python3 scripts/nonaka.py runs/primary48 --output runs/report48
python3 scripts/nonaka_reference.py /tmp/nonaka-ref.pdf /tmp/tutorial.csv
bash scripts/nonaka.sh runs/test-fixed --steps 2000 --cfl 1 2 5 10 20 50 100
bash scripts/nonaka.sh runs/test-adaptive --adaptive --steps 2000 --cfl 5 20 100
bash scripts/nonaka.sh runs/test-flux --flux --steps 3000 --cfl 1 2 5 10 20 50 100 200 500
python3 scripts/nonaka.py runs/test-flux --output runs/test-flux-report
```

计时仅覆盖求解器进程。扫描时独立算例共享 CPU，耗时受并发影响。运行目录保留输入、全量历史、末步及上个检查点。短程试验需保留 steps 配置，续算时只增加 steps 并运行 python3 python/hf.py resume 修改后的配置 --source 原输出目录 -o 新目录。续算重置收敛窗口，正式计时从头开始。

## 邻块通量线性化与大 CFL

[3000 步扫描](results/flux-summary.csv) · [收敛对照](results/flux-scan.png)。sgs_flux_jacobian 在上下扫掠中加入无黏通量导数。各项开关、局部与全局 CFL 定义见[技术说明](../../../docs/model.md#lu-sgs-稳态-cfl-试验)。

| 目标 | 控制 | 最大归一化残差 | 最大相对收支误差 | 末 200 步最大漂移 | 整步减半次数 |
|---|---|---:|---:|---:|---:|
| 1 | 固定 | 0.000219 | 2.13e-05 | 0.000158 | 4 |
| 2 | 固定 | 0.0107 | 1.52e-06 | 3.64e-06 | 213 |
| 5 | 固定 | 0.00594 | 6.76e-07 | 5.36e-06 | 975 |
| 10 | 固定 | 0.00554 | 9.13e-08 | 9.88e-06 | 1135 |
| 20 | 固定 | 0.00843 | 6.81e-08 | 9.2e-06 | 1166 |
| 200 | 固定 | 0.00843 | 8.77e-07 | 1.26e-05 | 1164 |
| 500 | 固定 | 0.00813 | 1.3e-06 | 1.08e-05 | 1203 |
| 5 | 自适应 | 0.000123 | 8.77e-07 | 5.32e-06 | 31 |
| 100 | 自适应 | 0.000277 | 3.42e-07 | 8.44e-06 | 32 |

这些试验均未收敛。固定目标 20 时即使收支和漂移通过，模式能残差仍超限。固定目标 50、100 的首轮会话退出 143，未取得完整终态，不纳入表格。测试时不同进程同时争用本机 CPU，耗时仅供排查。

用 python3 scripts/nonaka_status.py runs/nc-flux runs/nc-grid 读取运行中或已结束的完整记录。partial 表示仅有部分历史，进程是否仍在运行要另行核查。后处理可用 --output 将结果写入独立目录。--mode 启用模式热扩散谱半径，--relax 0.4 设定修正量系数，--cold 0.5 使局部 CFL 随比热变化。--finish 1250 1 从第 1251 步使用 CFL 1。

冷区控制只供定位问题。C∞ 为 0.25、0.8 的试验在个别单元 Tv 达到反演下界 100 K 后无法计算源项扰动。未放宽物性范围，不建议将 --cold 作为生产设置。

## 四类监控复核（2026-12-28）

本次以 `4f390ca` 加本次监控改动为基线，采用 [48×48 网格](grid48/sphere.msh)，2304 单元，首层 37.5 μm。Air-5 双温 Park93-GDTk、解析化学 Jacobian、Mutation++ 输运、二阶 HLLE、LU-SGS，均匀来流 3490 m/s，外边界远场、轴线对称、出口外推、300 K 非催化壁。单进程单线程，最大 10000 步，残差 1e-4，窗口 200 步。复现时从仓库根目录执行，需完整反应构建及 Matplotlib。

```bash
export OMP_NUM_THREADS=1 FLOW="$PWD/build-release/flow"
mkdir runs/monitor-repro
python3 - <<'PY'
from pathlib import Path
import yaml
p=Path('cases/engineering/nonaka/grid48/case.yaml')
c=yaml.safe_load(p.read_text())
c.update(mesh=str((p.parent/'sphere.msh').resolve()), steps=10000,
         cfl=10000., cfl_start=.5, cfl_ramp_steps=500, cfl_finish_step=1250,
         cfl_finish=1., cfl_adaptive=False, cfl_backoff=False, steady_window=200,
         sgs_flux_jacobian=True, sgs_mode_diffusion=False, sgs_relaxation=1.,
         chemistry_jacobian='analytic', residual_tolerance=1e-4)
Path('runs/monitor-repro/input.yaml').write_text(yaml.safe_dump(c))
PY
python3 python/hf.py solve runs/monitor-repro/input.yaml -o runs/monitor-repro/steady
python3 scripts/plot_monitor.py runs/monitor-repro/steady runs/monitor-repro/monitor.png
```

第 1523 步触发稳态停机。[诊断摘要](results/monitor48.json)列出全部方程和窗口漂移。最大残差 NO 为 9.980e-5，质量、能量、N、O 收支分别为 1.304e-6、6.961e-7、1.308e-6、1.288e-6。总热流 4345.55 W，近轴驻点热流 29.559 MW/m²，轴向力 49.857 N，轴向脱体距离约 0.7425 mm。末 200 步总热流相对极差 4.00e-6。Air-5 无电子方程。

![48×48 逐方程残差、守恒误差、热流、轴向力、限幅与回退比例、累计回退分布和末步温度](results/monitor48.png)

各残差按截至当步的峰值归一化，近零分量遵循[监控定义](../../../docs/model.md#工程监控)，对数图省略零值。累计 1,732,239 次单元回退，占 49.37%，其中 96.06% 同时涉及痕量组分负预测。整步减半 544 次，最小阻尼 0.25。不能据此断定痕量组分是唯一原因。停止阈值及统计区间与历史 1e-6 试验不同，回退比例不能直接比较。

同配置 30 步串行与双进程首步 N、O 相对收支差小于 1e-15。第 30 步总热流分别为 11428.81、11428.35 W，累计回退分别为 37093、29514 次。分区隐式扫描路径不同，短跑均未收敛。此处仅验证单网格监控和统计归并，未验证网格无关性或实验符合程度。
