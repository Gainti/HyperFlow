# 本地验证记录

2026-12-26，Linux x86_64，Release 双精度。复现见 [README](../../../README.md)。已开展本地回归、网格加密和短时计时，**整体验收未完成**。原始材料与试次状态见 [Nonaka 工况和来源](../../engineering/nonaka/reference/conditions.yaml)，实验阈值未冻结。

## 代码验证

|项目|实测结果|范围|
|---|---|---|
|构建|完整 Release 的 CTest 4/4，pytest 57 项通过|含物性、CVODE、扩散和集成。基础版额外跑了 ASan/UBSan，未覆盖第三方库内部。沙箱内 LSan 因 ptrace 失败，外部重跑通过。|
|网格|两单元均匀流、共享面交换、翻面和错误编号拒绝、CFF 子集逐面等价、圆柱、立方体、棱柱与六面体混合扇区通过|VTK 读回含 ID、守恒场与分片。未用真实 Fluent 工程核对。|
|Sod|200 单元，t=0.2，密度 L1 为 0.00279650，域积分符合解析收支|HLLC、二阶重构、全局显式一步法。含静止接触测试。|
|光滑熵波|40、80、160 单元三种几何内域 L1 为 0.0106454、0.00260742、0.000645954，观测阶 2.02953、2.01312|沿 x 单向波，两端各去掉两个单元，空间残差测试。尚缺多维黏性制造解与非零径向速度。|
|Couette|十层，8000 伪步，速度最大绝对误差 1.06e-13|另测壁面热流为正及单步热流积分与总能损失一致。|
|空气状态|16 组物性点，温度往返相对误差低于 1e-9|含零电离和弱电离。三几何 × 定比热及四种单温/双温空气组合已做短测。冻结和反应分开测试。|
|反应与积分|[机理核对](../../../references/MECHANISMS.md)，[零维数据](results/reactor-park.log)|Air-5 定容，6000 K，双温初始 Tv=3500 K，0.1 kg/m³，积分到 1e-7 s。32 子步 RK4 对 CVODE 的密度向量差范数/初始密度加模式能量绝对差/总内能绝对值，单温 1.27e-11、双温 9.38e-11。检查元素、质量和能量。未独立验证机理。|
|双极扩散|合成二元阻力矩阵测试的净质量通量绝对值最大 8.48e-22，电荷摩尔通量差为零，交换方向反号|另跑三组电离度下的两单元短测。未对照实验。|
|并行与恢复|640 单元 25 步，串行、4 线程、2/4 MPI 的 U 最大绝对差为 0。2 进程第 20 步重分区为 4 进程至第 25 步，U 和时间逐位一致|显式定比热。测试配置不匹配、SIGTERM 和最新文件损坏回退，尚未覆盖写盘中途掉电、跨节点及隐式 MPI。|

## 球头计算

[Nonaka 隐式双温复算](../../engineering/nonaka/README.md)单独记录激波对照和收敛诊断。

## 归档说明

历史日志和 [source.sha256](results/source.sha256) 保留生成时的目录结构与命令。当前版本运行 `bash scripts/package.sh` 会在 runs 下生成源码包与新的 source.sha256，解包后从包根目录运行 `sha256sum -c source.sha256` 核对源码和输入。原始流场不打包。

## 2026-12-28 模块重构对照

基线 e893bdf，C++ 重构 fc01578，Python 与目录整理 7ab627a。Linux x86_64，GCC 13.3，Release，单线程。运行命令与环境记录在 [STATUS](../../../STATUS.md)。此次检查软件行为，M4 和 M5 的物理及服务器验收状态保持不变。

| 检查 | 实测 |
| --- | --- |
| 完整 Release | AIR_PROBE、DISTRIBUTED、REACTOR 开启，CTest 5/5，pytest 113 通过，无跳过 |
| 基础 Release 与 Sanitize | 分别 CTest 3/3，各 64 通过、49 项可选依赖测试跳过。Sanitize 在沙箱外保留 LSan |
| MPI | 完全气体 2/4 进程与重分区重启、Air-5、Nonaka 重启、可视化对照通过。600 步 Air-5 通道的 1/2/4 进程稳态判据均通过，守恒场相对串行的最大绝对差分别为 0、3.10e-7、3.19e-7，按现有相对和绝对容差检查 |
| 模块与发布 | 23 个头文件分别编译检查通过。解包校验 180 项，解包后基础 Release 回归通过 |

### 数值一致性

使用同一批旧测试输入对比 e893bdf 和 fc01578 的可执行文件。包含 Sod、稳态、BDF2、Air-5、Air-11 和 50 步球头。109 份可读取的 latest.h5 数据集逐值一致（不比较输入摘要），history、monitor 和 wall 各 110 份、inner 9 份 CSV 逐字节一致。定时中断的停机步数不固定，单独检查恢复测试。故意破坏的检查点只验证回退行为。

另以原主工作区未提交的 Nonaka 48×48 配置各从头计算一次。[复现输入](results/layout/input.yaml) 仅调整网格相对路径，网格、边界和物理背景见 [球头算例](../../engineering/nonaka/README.md)。Air-5 双温，Park93，Mutation++ 输运，300 K 壁面，二阶 LU-SGS，前 500 步 CFL 从 0.5 升至 10000，第 1251 步降至 1。上限 6000 步，稳态窗口 200，沿用[原停止判据](../../../docs/numerics.md)。

两版均在第 **2218 步**满足停止判据。latest.h5 全部 8 个数据集逐值一致，历史、监控、壁面、激波、驻点线及两份诊断文件逐字节一致。最大归一化残差 9.9711e-7（NO），近轴 Δ/R 为 0.106064，总热流 4345.544 W，峰值 29.9782 MW/m²。[全方程残差和收支](results/layout/diagnostic.json) · [激波及热流](results/layout/summary.json)。单网格对照未评估网格收敛或实验符合程度。

在配置好反应空气依赖后，将 FLOW 分别指向两版构建，给每次执行选择新的输出目录。

```bash
export OMP_NUM_THREADS=1
out=runs/layout-48
python3 python/hf.py solve cases/checks/regression/results/layout/input.yaml -o "$out"
python3 python/stagnation.py "$out"
python3 python/diagnose.py "$out"
```
