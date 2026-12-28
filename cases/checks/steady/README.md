# 稳态隐式求解

定比热与 Air-5 在没有正 end_time 时默认采用 Block LU-SGS。物理时段自动选择 explicit，Air-11 保留原默认。用 scheme 明确指定 explicit、local 或 lu-sgs。对按步数积分的物理瞬态，请显式选 explicit。续算省略 scheme 时读取原 input.h5 中的格式。伪时间的 history.csv 中 dt 是更新阻尼，time 不增加。

以下为可选稳态配置。

```yaml
scheme: lu-sgs
cfl: 2.0
cfl_ramp_steps: 200
cfl_backoff: true
steady_window: 200
```

- LU-SGS 的 CFL 输入上限为 10000，不能据此推断稳定性。显式与 local 上限为 1。渐增默认关闭，开启后首步默认从目标的 10% 开始，可用 cfl_start 指定，每步按固定比例增大，第 201 步达到上述目标。发生显式局部回退的单元使用至多 1 的 CFL。
- cfl_backoff 默认关闭。开启后全局正性重试导致后续 CFL 上限下降至当步 CFL 乘以接受的阻尼，最低限制为目标的万分之一。检查点保存 cfl_cap。未启用 cfl_adaptive 时该值只降不升，可能过于保守。未触发正性重试的残差振荡仍需另调参数。
- steady_window 默认关闭。设置后，达到渐增末端且满足 python/diagnose.py 的调试条件才提前结束。各方程残差对历史峰值 ≤ 1e-6（峰值 ≤ 1e-14 时用绝对值），边界质量与能量不平衡 ≤ 1e-5，窗口内总热流、峰值热流、轴向力与电子密度峰值相对变化 ≤ 1e-4。MPI 每步额外两次全局归约。续算从新窗口重新统计峰值和漂移。达到 steps 上限本身不能证明收敛。
- Air-5 源项线性化以当前温度为扰动温度反演初值。固定组分密度和模式能量时，动量通过内能影响反应源项，故动量列直接采用总能量列乘以对应负速度。双温每单元每步源项扰动从 10 次降至 7 次。

## 同一停止判据的实测

在仓库根目录下加载环境并设置 FLOW 指向含 AIR_PROBE 的 Release 可执行文件，运行以下命令。

```bash
source scripts/setup/env.sh
FLOW=$PWD/build-release/flow python3 cases/checks/steady/scripts/steady_compare.py runs/steady-new
```

测例为一阶 6×8 轴对称球头，Air-5 双温，Park93-GDTk，Mutation++ 输运。单线程，取三次求解器内部计时中值，不含网格生成、后处理和预搜索。对固定 CFL，先离线定位首次满足上述 200 步调试判据的步数，再从初始状态重算该步数。渐增算例在线自动停止。原始汇总见 [steady.csv](results/steady.csv)。

| 方案 | 步数 | 秒 | 相对显式壁面热流向量 L2 差 |
|---|---:|---:|---:|
| explicit CFL 0.25 | 1723 | 1.478 | 0 |
| lu-sgs CFL 1 | 411 | 1.056 | 1.67e-8 |
| lu-sgs CFL 4 渐增 100 步 | 323 | 0.833 | 4.03e-8 |

三组均无重试，峰值热流约 2.431 MW/m²。此小网格计时早于加入可选 CFL 回退，不能用于推断细网格物理精度、通用加速比或稳定上限。同一网格显式 CFL 0.85 在 3000 步内发生 1591 次重试，未通过调试判据。
