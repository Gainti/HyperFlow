# HyperFlow 开发进度

更新于 2026-12-28。首版目标是独立求解高超声速热化学非平衡稳态流动，验证壁面气动热、宏观等离子体鞘套和电子数密度，并完成可复现的并行交付。串行 BDF2 已完成基础时间加密测试。

**当前处于 M4 的 Air-5 耦合验证阶段，M5 已开展本地并行测试。** 从网格输入到流场、壁面输出和重启的流程已贯通。当前可用于研究和回归。壁面热流和电子密度仍缺网格收敛证据，实验不确定度缺失，[实验验收标准](references/acceptance.yaml)尚未冻结。

最近一次根目录迁移后的 Release 记录为 CTest 5/5 通过，含 pytest 99 项。依据为本机 `build-release/Testing/Temporary/LastTest.log` 和 [开发日志](STATUS.md)。该结果对应迁移工作区，仍需在干净提交上独立复现。

## 一、完成首版需要的阶段

沿用 [任务清单](tasks.json) 的验收依赖。主线为 M0 → M1 → M2 → M3 → M4，M5 从 M2 分出。各阶段可提前开发，六个阶段目前均为部分完成。最终交付同时要求物理验证和并行性能达标。

| 阶段 | 当前进展 | 完成条件 |
| --- | --- | --- |
| M0 环境与数据 | 本机构建、回归可用，实验数据审计受阻 | 核清机理与实验来源、许可、测点和不确定度，冻结验收标准，独立复现构建与 CI |
| M1 网格与输出 | 小网格输入、推进、读回已贯通 | 真实网格变体逐面核对，混合单元和异常拓扑测试通过，输出字段完整 |
| M2 流动内核 | 基础无黏、黏性回归通过 | 补齐边界、强激波和三种几何的黏性制造解验证，三档网格 L1 阶达到 1.8 |
| M3 热化学与电离 | Air-5 正在核验，Air-11 暂缓 | 独立验证反应、能量交换、输运、源项导数和电离极限 |
| M4 耦合与工程验证 | Nonaka 已重置，正在验证隐式稳态推进 | 核销模型组合，验证启动路径、迭代和网格误差，按冻结标准完成实验对照 |
| M5 并行与交付 | 已通过部分本地 MPI 与重启测试 | 完成故障恢复、同精度强弱扩展、内存测量、目标服务器多节点测试和独立打包复算 |

## 二、程序功能

2026-12-28 串行和 MPI 已统一为每步一个全域 VTU，支持独立输出间隔、壁面 VTP、PVD 序列和 Markdown 索引。见[字段定义](docs/model.md#可视化输出)、[串并行对照](tests/mpi/mpi_visualization.py)。全域汇合仍受单机内存限制，M1、M5 保持部分完成。

2026-12-28 增加连续编号单区 CFF 多面体、分阶段空间精度和可选 Air-5 平动反演区间。真实网格几何检查、翘曲单元均匀流和重启测试通过。本机 Release CTest 5/5，含 pytest 110 项。尚未覆盖一般非凸、自交或多区域网格。

2026-12-27 新增 LU-SGS 伪时间 CFL 控制、可选 Air-5 邻块通量线性化、模式扩散谱半径及松弛试验，见[方法](docs/model.md#lu-sgs-稳态-cfl-试验)。build-nc 回归 4/4、pytest 108 通过，缺 REACTOR 跳过 1 项，双进程重启与 1/2/4 进程标准通道通过。仍须检验工程网格上的稳定性与迭代成本。

串行定比热及 Air-5 双温已实现[固定步长 BDF2](docs/model.md#隐式二阶物理时间)。[时间加密测试](tests/integration/test_bdf2.py)观测阶约 2。未支持该格式的 MPI 及双层重启。本轮 Air-5 构建 CTest 4/4，pytest 89 项通过，1 项因未启用 REACTOR 跳过。

[目录回归](tests/integration/test_case_archive.py)检查配置引用的网格、文档链接和任务证据路径。算例迁移未修改离散方法和停止判据。

| 模块 | 已实现及证据 | 待完成或复核 |
| --- | --- | --- |
| M0 构建 | [依赖清单](dependencies.yaml)、[构建与测试脚本](scripts/verify.sh)、历史 sanitizer 记录 | 根目录布局下重测可选模块与 sanitizer，生成与交付版本匹配的源码摘要 |
| M1 前后处理 | [两单元输入](cases/basic/two/case.yaml)、Fluent ASCII 和自制 CFF 子集，平面、轴对称、三维几何，HDF5 与 VTK 读回 | 补真实 Fluent CFF、一般多面体、错误编号与翻面拒绝测试 |
| M2 空间离散 | [定比热流动和输运](cases/checks/regression/README.md)含 HLLE/HLLC、二阶重构、黏性通量 | 核验特征边界、强激波奇偶解耦、平板及三维扇区 |
| M3 物性与化学 | [模型](docs/model.md)支持 Air-5/11 单双温、Mutation++、[Park 速率核对](references/MECHANISMS.md)、零维反应与双极扩散 | 补激波后弛豫、弱电离及完全催化极限。复核 [Air-11 扩散测试](tests/unit/diffusion.cpp)中质量补偿后的通量符号，解释旧测试退出 5 的原因 |
| M4 稳态与壁面 | [稳态求解](cases/checks/steady/README.md)支持定比热及 Air-5 默认 LU-SGS、可选 CFL 渐增与回退、联合停止；已修正非正交壁面梯度与中性扩散限制 | 对比不同启动与停止设置下的目标量，补局部稀薄效应诊断及模型适用性检查 |
| M5 并行与续算 | [MPI 报告](cases/checks/mpi/README.md)覆盖定比热及 Air-5 显式、局部伪时间与 LU-SGS，已测 1/2/4 进程及汇合后变进程数续算 | Air-11 仍走串行路径。验证分区文件异常恢复，处理集中汇合的内存限制，用最新算子重测性能 |

## 三、算例验证

2026-12-28 星舰既有第 200 步检查点已单独转换并读回，547036 个单元的速度、编号和 5169 个壁面热流与源数据相符。仅验证文件转换，原算例收敛结论不变。

[星舰 70 km / 60°](cases/engineering/starShip/README.md) 采用 547036 个三维单元与 16 进程，已完成 200 步一阶启动并按要求停止，16 进程检查点重分为 32 份后数据核对通过。质量和总能量残差仍在本段峰值。待检查服务器二阶续算、收敛、尾流边界和近壁网格敏感性，未作气动热验收。

已将输入、参考值、精简结果和报告合并到[算例库](cases/README.md)。二维和三维均匀流及 Sod 已在新路径复算。已恢复 Mutation++ 和 Park93-GDTk，Nonaka 已转为固定网格 LU-SGS 稳态试验。表中“稳态通过”仅指残差、收支和末段漂移满足调试判据。不同算子版本的结果分开比较。

| 算例 | 已完成的检查 | 尚未解决的问题 |
| --- | --- | --- |
| [基础回归](cases/checks/regression/README.md) | [Sod 复算](cases/verification/sod/README.md)、Couette、光滑熵波等已有对照，熵波内域两次加密测得约 2.03、2.01 阶 | 补三种几何的黏性精度试验，独立检查强激波稳定性 |
| [Nonaka](cases/engineering/nonaka/README.md) | 已提取 Eilmer 图 8、9 的激波、双温及五组分参考曲线，启动全新 CFL 扫描 | 先验证全方程稳态，再核对网格与实验误差 |
| [三维整球](cases/engineering/sphere3d/README.md) | 24576 个三维体单元，8 进程 1600 步，VTK 回读一致 | 质量收支和方程残差未达标，需续算、加密周向并扩大出口距离 |
| [轴对称整球](cases/engineering/full-sphere/README.md) | 8 进程完成 4000 步和后处理，收支与目标量漂移通过 | NO 残差 2.37e-4，继续迭代并检查网格和出口敏感性，复核计时 |

## 四、后续工作顺序

1. 确认 Nonaka 的有效 CFL 和限制因素，再检查激波及驻点线网格敏感性。
2. **完成本地和服务器验收。** 数据审计、基础回归补缺与并行恢复可提前并行推进。冻结判据后从干净版本独立复算，交付输入、版本、网格图、云图、残差曲线、误差表及性能报告，分别列出物理和性能结论。

逐次命令、失败原因、修正过程及恢复位置见 [STATUS.md](STATUS.md)。阶段或验收结论变化时更新本页。

- 2026-12-28 · P1 分离 apps、cmake 和测试注册。e893bdf 的 AIR_PROBE + MPI 基线 CTest 3/4，pytest 108 通过、1 跳过、1 失败，见 runs/base.log。采用原工作区已有的两份 checks 索引修正过期链接，pytest tests/integration/test_case_archive.py 3/3。cmake --build build-p1 -j3 成功。

- 2026-12-28 · P2 拆分网格、面通量、重构、并行通信和输出，入口仅调用 run。补齐 runs/sun 内 SUNDIALS 6.4.1，cmake --build build-full -j5 退出 0，见 runs/p2.log。

- 2026-12-28 · P3 独立热力学、反应与扩散，拆分 AirFlow。cmake --build build-full -j6 与 ctest --test-dir build-full --output-on-failure 退出 0，5/5，见 runs/p3.log。

- 2026-12-28 · P4 分离空间残差、边界、推进、CFL 与物理时间层。cmake --build build-full -j6 与 CTest 5/5 通过，见 runs/p4.log。

- 2026-12-28 · P5 提取 hyperflow 包，保留旧入口，分层测试。build-full CTest 5/5，MPI 启动在沙箱受限后外部复跑通过，见 runs/p5.log、runs/mpi2.log。

- 2026-12-28 · P6 按用途迁移脚本并保留兼容入口，新增架构文档、导入与路径回归。完整构建 5/5，基础 Release 和 Sanitize 各 3/3，见 runs/final.log、runs/sanitize-final.log。
