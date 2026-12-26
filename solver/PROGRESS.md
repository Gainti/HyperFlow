# HyperFlow 完成情况与剩余工作

更新于 2026-12-26。首版框架已贯通网格、流场、热化学、后处理和部分并行计算。**目前可用于研究与回归，球头热流和飞行电子密度均未通过实验验收。** 下表按首版稳态目标跟踪。物理瞬态另行规划。

## 当前回归与优先级

1. 先核对扩散限制后的通量方向判据。导入提交 `1b73625` 的 `tests/diffusion.cpp` 单独链接 Release 的 ambipolar 对象返回 5。工作区将第 9 号分量的正号检查改为绝对值下限后，Release CTest 4/4，含 pytest 70 项。该改动未随本文提交。需确认质量补偿是否允许反向，补充针对性测试，再从干净提交复测。
2. 可并行推进 M0 数据审计、M2 边界测试和 M5 分区重启。涉及扩散的 M3/M4 新结论须绑定已验证的代码版本。
3. 先做网格误差和停止阈值敏感性研究，再冻结正式验收标准并独立复算。当前 [acceptance.yaml](references/acceptance.yaml) 因实验不确定度缺失尚未冻结。

本次复测从 solver 目录执行 `source scripts/env.sh && cmake --build build-release -j2 && ctest --test-dir build-release --output-on-failure`，退出 0。使用本机既有依赖和构建树。以下算例及性能数字引用已有报告，本次未重跑。

## 首版里程碑

|阶段|已有能力与证据|完成前还需验证或实现|
|---|---|---|
|M0 环境和数据|CMake 预设、测试、[依赖清单](dependencies.yaml)、打包脚本和历史 sanitizer 记录|补实验原表、误差与许可，验证仓库根目录 CI 和分层任务，重新打包并独立构建|
|M1 网格与输出|[两单元样例](cases/two.yaml)、ASCII 和自制 CFF 子集、三种几何、VTK 读回|真实 Fluent 变体、混合及一般多面体、非法拓扑拒绝、逐面等价与输出字段覆盖|
|M2 流动|定比热 HLLE/HLLC、光滑熵波、Sod、Couette 和轴对称基础检查，见[验证报告](reports/VALIDATION.md)|特征边界、强激波与奇偶解耦、三几何黏性制造解三档 L1 阶 ≥1.8、圆锥、平板和三维扇区对照|
|M3 热化学|Air-5/11 单双温、Mutation++、[Park 速率核对](references/MECHANISMS.md)、0D 对照、双极扩散、有限中性复合试验|核实原始机理与能量交换、详细平衡、激波后弛豫、弱电离与完全催化极限，独立验证源项 Jacobian|
|M4 耦合与实验|串行 Block LU-SGS、局部伪时间、离线诊断、[Nonaka](reports/NONAKA.md) 和 [RAM-C II](reports/RAMC.md) 初算|自动 CFL 与稳态停止、15 项组合逐项核销、启动路径独立性、Kn 指标、Wieting 圆柱与三维双锥验证，完成下述网格研究|
|M5 并行与交付|OpenMP、定比热显式 MPI、跨进程数续算及[本地计时](reports/PERFORMANCE.md)|混合物隐式 MPI、分布式重启和故障恢复、同精度强弱扩展与内存测量，获授权后在目标服务器实测|

## 两项关键实验

- [球头加密记录](reports/dense.csv)中最大通过调试判据的网格为 48×96。96×96 和 192×192 只有计时。下一组固定周向 96，独立改变法向分辨率和首层厚度，同角比较轴线附近热流、峰值和激波位置。Nonaka 激波图不能验证壁面热流。
- RAM-C II 已有三高度轨迹修正及探针对照。[后续计算](reports/ram2/summary.csv)与原报告网格不同，分开引用。固定探针物理坐标，独立加密法向和沿壁网格，记录测点插值、扩散限制、壁温与复合影响，按测点比较 log10(ne)。另查阈值厚度对插值和截断的敏感性。

## 更新约定

阶段、阻塞或验收结论变化时同步本文和 [tasks.json](tasks.json)。逐次命令、退出码与恢复位置写入 [STATUS.md](STATUS.md)。历史 PID 及 runs 路径只供追溯。旧包的 [source.sha256](reports/source.sha256) 与导入版本有 9 项校验不符，且未覆盖新增文件。新结果记录 Git 提交、工作区差异、输入和依赖版本。保留旧报告，重新打包时在独立工作树生成新摘要。
