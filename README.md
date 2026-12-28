# HyperFlow

HyperFlow 是面向高超声速热化学非平衡流动的 C++20 单元中心有限体积求解器，目前用于研究与回归测试。Nonaka 双温球头正在重新验证。

[算例库](cases/README.md) · [Sod 激波管](cases/verification/sod/README.md) · [Nonaka 球头](cases/engineering/nonaka/README.md) · [轴对称整球](cases/engineering/full-sphere/README.md) · [三维整球 MPI](cases/engineering/sphere3d/README.md) · [项目进度](PROGRESS.md)

| 目录 | 内容 |
| --- | --- |
| [cases](cases/README.md) | 按算例归档输入、网格、参考数据、计算结果和报告 |
| [apps](apps/) · [src](src/) · [python](python/hyperflow/) | C++ 入口与计算库、Python 运行入口与前后处理 |
| [physics](src/physics/) · [air](src/flow/air/) | 物性、反应与扩散模型及其流动耦合 |
| [flow](src/flow/driver/) · [numerics](src/numerics/) · [time](src/time/) | 求解调度、空间离散、时间推进 |
| [tests](tests/) · [scripts](scripts/) | 自动化测试、构建、批量计算及绘图 |
| [docs](docs/model.md) · [references](references/MECHANISMS.md) | 模型说明、机理来源与通用验收标准 |
| `runs/` · `build-*/` | 本地原始计算和构建产物，不纳入版本控制 |

[架构与数据流](docs/architecture.md) · [输入配置](docs/configuration.md) · [数值方法](docs/numerics.md) · [开发指南](docs/development.md)

## 构建

### 1. 获取源码并创建 Python 环境

以下命令适用于 Ubuntu 24.04 x86_64 和 WSL2 的 Ubuntu 24.04，使用 Bash 和 Python 3.12。WSL 下建议在 Linux 主目录中克隆，以保留符号链接。已有源码可跳过克隆，进入仓库根目录即可。

```bash
sudo apt update
sudo apt install -y git curl build-essential cmake pkg-config libeigen3-dev libhdf5-dev python3-venv
git clone https://github.com/Gainti/HyperFlow.git
cd HyperFlow
python3 -m venv .venv
source scripts/setup/env.sh
python -m pip install --only-binary=:all: -r requirements.txt
python -m pip check
python -c 'import sys, h5py, pytest, vtk, yaml, numpy, scipy, matplotlib; print(sys.executable)'
```

最后一行应显示项目下的 `.venv/bin/python`。以后**每次打开新终端**，在仓库根目录运行 `source scripts/setup/env.sh`。在 VS Code 中执行 “Python: Select Interpreter”，选择 `.venv/bin/python`。CTest 通过当前终端的 PATH 调用 python3，也需要先激活环境。

[requirements.txt](requirements.txt) 固定直接依赖版本，含后处理和测试工具。升级代码后若清单有变化，重新执行安装与检查。不要复制其他机器的虚拟环境或构建缓存。原来手动设置过 PYTHONPATH 的用户，请先移除指向旧 Python 包的路径。
GitHub Actions 在 Ubuntu 24.04 使用同一清单，分别运行 Release 和 Sanitize 基础回归。

### 2. 编译基础版并运行第一个算例

```bash
bash scripts/verify.sh release -DAIR_PROBE=OFF -DREACTOR=OFF -DDISTRIBUTED=OFF
python3 python/hf.py solve cases/basic/two/case.yaml -o runs/two
```

基础版使用 C++20、OpenMP 和串行 HDF5。预期通过 3 项 CTest，pytest 会跳过需要可选模块的测试。示例运行 10 步，可用 ParaView 打开 `runs/two/field.vtu`，并查看 `runs/two/history.csv`。重复计算请换新输出目录。已有完整版的用户可跳过本节，避免重新配置 `build-release`。

### 3. 可选安装反应流和 MPI 模块

Air-5 需要 Mutation++ 和 GDTk 速率文件，反应器测试使用 SUNDIALS 6.x，分区并行需要 MPI 和 METIS。以下下载、编译步骤只需在首次部署时执行，确保 `runs/deps` 为新目录。版本记录见 [dependencies.yaml](dependencies.yaml)。

```bash
sudo apt install -y mpich libmpich-dev libmetis-dev libsundials-dev
bash scripts/setup/mutation.sh runs/deps
bash scripts/setup/get_rates.sh runs/rates
source scripts/setup/env.sh
bash scripts/verify.sh release -DAIR_PROBE=ON -DREACTOR=ON -DDISTRIBUTED=ON \
  -DMPI_CXX_COMPILER="$(command -v mpicxx.mpich)"
mpirun --version
```

确认 `mpirun` 也来自 MPICH 再执行 `bash scripts/hpc/mpi.sh runs/parallel`。若机器同时安装 Open MPI 和 MPICH，先用集群模块或系统配置统一编译器与启动器。集群使用其他 MPI 时，把上面的编译器路径改为对应的包装器。

本机已有的 Mutation++ 数据也可放在 `runs/mutation-data` 作为备用。环境脚本自动识别 `runs/deps/install`、`runs/deps/source/data` 和 `runs/rates`。使用外部安装时可自行设置 CMAKE_PREFIX_PATH、MPP_DATA_DIRECTORY、GDTK_RATES。清理 runs 前请保留依赖、原始结果和续算检查点。迁移续算需额外传输原算例输入和检查点，Git 不包含本地 runs 目录。

### 4. 日常测试与后处理

默认程序为 `build-release/flow`，可用 FLOW 指向其他构建。基础版可另运行 `bash scripts/verify.sh sanitize`。以下为独立示例，涉及反应的算例请先完成第 3 步。

```bash
source scripts/setup/env.sh
ctest --test-dir build-release --output-on-failure
python3 python/hf.py verify
python3 python/hf.py solve cases/basic/ion/case.yaml -o runs/ion-example
python3 python/profiles.py runs/ion-example --origin 0 0.5 0 --normal 1 0 0 --length 1.99
bash cases/engineering/nonaka/scripts/study.sh runs/reproduction
python3 cases/engineering/nonaka/scripts/report.py runs/reproduction runs/reproduction/summary
python3 scripts/benchmark/bench.py runs/timing
```

## 输入与输出

Air-5 双温 Park93-GDTk 稳态 LU-SGS 可启用[解析化学 Jacobian](docs/model.md#air-5-双温解析化学-jacobian)。串行和 MPI 均支持。省略时沿用 `finite-difference`，切换算法需新建算例，不能跨算法续算。见[导数验证与计时](cases/checks/performance/README.md#解析化学-jacobian)。

```yaml
model: air5-2T
chemistry: park93-gdtk
scheme: lu-sgs
chemistry_jacobian: analytic
```

稳态算例可以在 YAML 中指定以下控制项。

```yaml
steps: 10000
steady_window: 200
residual_tolerance: 1.0e-4
```

`steps` 是目标总步数，省略时为 10000，允许覆盖。LU-SGS 和 local 的残差阈值默认 1e-4，历史配置若要沿用原阈值请显式写 1e-6。仅设置阈值时自动启用 200 步窗口。两个稳态选项都省略时保持固定步数，显式关闭可只设 `steady_window: 0`。自动停机还需满足守恒、漂移及 CFL 渐增条件，详见[模型说明](docs/model.md#稳态停机)。壁面输出与对应体场使用同一接受状态。

命令形式为 python3 python/hf.py 操作 配置 -o 目录。mesh 仅转换，check 加 C++ 闭合检查，solve 推进并写出，resume 加 --source 旧目录继续到配置的目标总步数，post 只从已存在的目录重建可视化，verify 运行 pytest，bench 在同一输入下重复三次内核。--ranks 支持完全气体及 Air-5 的显式、局部伪时间和分区 LU-SGS，需编译 DISTRIBUTED，Air-5 另需 AIR_PROBE。详见 [MPI 验证](cases/checks/mpi/README.md)。离线分区，进程只读局部场和尾部 ghost，接口由 owner 计算，状态、梯度和通量传输分别与本地物性、非接口面计算和可用单元残差组装重叠，rank 目录的 halo.csv 记录等待秒数。分区文件分别写盘，结束后 Python 按全局 ID 汇合，每个输出步生成一个全域 VTU。中途退出若未汇合可调用 python/distributed.py 的 join，需所有分区检查点步数一致。各分区记录局部历史，正常结束后在输出根目录汇合全局历史和壁面数据。

- YAML 的必填键和可选键在 [prepare](python/hyperflow/config/prepare.py) 中校验。mesh 相对于 YAML。geometry 为 planar、axisymmetric 或 3d，scale 是原坐标转米的乘数。initial 为 [kg/m³, m/s, m/s, m/s, Pa]，右状态 right 和切分坐标 split 成对使用。边界分区逐一映射 farfield、inlet、outlet、slip、axis、wall 或 adiabatic。wall 需要 wall_T，单位 K。lid 为上壁 x 速度。完美气体 mu、k 默认零。
- model 选 perfect、air5-1T、air5-2T、air11-1T、air11-2T。空气需 chemistry 和 heavy_mass_fractions，可选 Tv_T 及 transport=mutation。Air-11 必填 ne_threshold，单位 m⁻³。配置 cases/basic/ion/case.yaml 是合成的两单元算例。指定测线的输出按单元常值采样，相邻采样点间线性插值，超阈值区间只计测线覆盖部分，端点标志表示仍高于阈值。
- steps 为步数上限，稳态定比热与 Air-5 默认 lu-sgs，正 end_time 与 Air-11 默认 explicit。lu-sgs 的试验输入上限为 10000，bdf2 上限为 10，其他格式上限为 1。渐增、回退和自动停止见 [隐式测试](cases/checks/steady/README.md)，interval 为检查点间隔，end_time 适用于 explicit 和 bdf2。scheme 可选 explicit、local、lu-sgs 或 bdf2，flux 默认 hlle，定比热可选 hllc。定比热、Air-5 与 Air-11 均可选 order=2，空气模型使用 HLLE。隐式二阶物理时间格式 bdf2 使用固定步长 end_time/steps，限串行定比热与 Air-5 双温，暂不支持断点续算。
- [星舰 70 km / 60° 三维 Air-5](cases/engineering/starShip/README.md) 使用可选的 `cff_polyhedra` 读取真实 Fluent 翘曲多边形网格。限单流体区连续编号，默认关闭。二阶 LU-SGS 可通过 `first_order_steps` 设置一阶启动步数。见[服务器续算说明](cases/engineering/starShip/SERVER.md)。
- Fluent ASCII 支持十六进制 ID 和面分块，CFF 只实现 meshes/1 下 nodes/coords、faces/nodes、faces/c0、faces/c1 与 zoneTopology 的特定布局。默认路径仅测试自制样本。输入要求 c0 在面环右手法向一侧，平面边按右法向，内部反转至外法向。仅处理可正体积分解的闭合单元及平面多边形面。非共形、周期、悬挂、传统二进制及 cas.h5 请先转换为共形 Fluent ASCII。未验证全部导出器、非凸与自交情形。
- input.h5 schema=1 存网格、ID、单位映射、输入摘要和参数。latest.h5 和 previous.h5 存守恒场、步数和时间，恢复要求网格与物理输入摘要一致。历史单独保存，恢复不会拼接旧记录。`interval` 只控制重启检查点。可视化默认只写末步，在 YAML 中设置 `output_interval: 100` 可每 100 步加写一帧。两项独立，改变输出间隔无需重建初场。

### 在 ParaView 查看结果

串行和 MPI 使用同一目录结构。打开 `volume/field.pvd` 浏览全部输出步，或直接打开 `volume/field_000200.vtu` 查看第 200 步。每步只有一个全域体场，无需加载分区。根目录 `field.vtu` 是指向末帧的兼容链接。速度可直接用于流线，默认着色为压力。[变量、单位和时间定义](docs/model.md#可视化输出)。

| 路径 | 内容 |
|---|---|
| `volume/field_*.vtu` | 密度、速度矢量、速度大小、压力、温度、声速、马赫数、比内能、比焓及模型相关变量 |
| `surface/wall.pvd`、`surface/wall_*.vtp` | 有壁面时输出热流、动量通量和邻壁压力等 |
| `surface/boundary.vtp` | 静态边界及分区编号 |
| `history/`、`checkpoints/` | 原始 CSV、HDF5 的相对链接，根目录保留原文件供续算和脚本使用 |
| `report/README.md` | 结果索引及末步物理量范围 |

`python3 python/hf.py post -o runs/two` 可重新转换已有全域检查点。旧检查点缺少的声速或输运字段会省略。多帧模式在求解期间暂存快照，正常求解结束后逐帧转换并清理，需预留磁盘空间。后处理仍在单机内存中组装全域网格。
- scripts/hpc/smoke.slurm 仅为单任务模板，未提交服务器。没有上传、发布或选择自研代码许可证。复制源码时排除 build*、runs、缓存和外部资料。

### Nonaka 球头

[算例脚本](cases/engineering/nonaka/scripts/) 维护批处理与绘图。下面的旧入口通过相对符号链接调用同一实现。

[输入、结果和复现说明](cases/engineering/nonaka/README.md)。采用二阶 LU-SGS 稳态推进，固定网格捕捉激波。教程图 8 和图 9 用于对照。输入上限不代表稳定上限。批处理单案使用单线程，求解器要启用 AIR_PROBE 并配置 GDTK_RATES、MPP_DATA_DIRECTORY。失败案保留日志，批处理返回非零。

```bash
bash scripts/nonaka.sh runs/nonaka-new --grid 48 --flux --cfl 10000 --finish 1250 1 --steps 6000
python3 scripts/nonaka.py runs/nonaka-new --output runs/nonaka-new-report
```

[时间离散说明](docs/model.md#隐式二阶物理时间) · [时间加密测试](tests/integration/test_bdf2.py)

### 工程监控

`python3 python/hf.py solve` 和 `resume` 在有新步时自动生成 `report/README.md`、`diagnostic.json` 和 `convergence.csv`。在 ParaView 打开 Air 末步 `field.vtu`，按 `fallback_count` 或 `trace_count` 着色可定位回退。二维隐式 Air 可用 `python3 scripts/plot_monitor.py 运行目录 monitor.png` 绘图，另需 Matplotlib。见[指标定义与适用范围](docs/model.md#工程监控)和 [Nonaka 复核](cases/engineering/nonaka/README.md#四类监控复核2026-12-28)。原稳态判据不变，新增诊断独立列出异常。
