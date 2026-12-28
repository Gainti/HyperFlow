# HyperFlow

HyperFlow 是面向高超声速热化学非平衡流动的 C++20 单元中心有限体积求解器，目前用于研究与回归测试。Nonaka 双温球头正在重新验证。

[算例库](cases/README.md) · [Sod 激波管](cases/verification/sod/README.md) · [Nonaka 球头](cases/engineering/nonaka/README.md) · [轴对称整球](cases/engineering/full-sphere/README.md) · [三维整球 MPI](cases/engineering/sphere3d/README.md) · [项目进度](PROGRESS.md)

| 目录 | 内容 |
| --- | --- |
| [cases](cases/README.md) | 按算例归档输入、网格、参考数据、计算结果和报告 |
| [src](src/) · [python](python/) | C++ 求解器、Python 运行入口与前后处理 |
| [tests](tests/) · [scripts](scripts/) | 自动化测试、构建、批量计算及绘图 |
| [docs](docs/model.md) · [references](references/MECHANISMS.md) | 模型说明、机理来源与通用验收标准 |
| `runs/` · `build-*/` | 本地原始计算和构建产物，不纳入版本控制 |

## 构建

从本目录运行。基础版面向 Ubuntu 24.04，使用系统 HDF5 serial C++，避免混用不同 HDF5 ABI。基础测试默认跳过可选模型。依赖清单见 dependencies.yaml。

```bash
sudo apt install cmake g++ pkg-config libeigen3-dev libhdf5-dev python3-yaml python3-numpy python3-h5py python3-vtk9 python3-pytest python3-matplotlib
bash scripts/verify.sh release
python3 python/hf.py solve cases/basic/two/case.yaml -o runs/two
```

完整本地测试另需 git、curl、MPICH、libmetis-dev、libsundials-dev 6.x 和 Mutation++。脚本将外部库和参数保存在 runs 下，不需要系统安装 Mutation++。已有 Eigen 源码可将 EIGEN_SOURCE 指向源码根目录。MPI 包装器和运行器须属于同一实现。

```bash
bash scripts/mutation.sh runs/deps
bash scripts/get_rates.sh runs/rates
export MPP_DATA_DIRECTORY="$PWD/runs/deps/source/data"
export GDTK_RATES="$PWD/runs/rates"
export CMAKE_PREFIX_PATH="$PWD/runs/deps/install:${CMAKE_PREFIX_PATH:-}"
export OMP_NUM_THREADS=1
bash scripts/verify.sh release -DAIR_PROBE=ON -DREACTOR=ON -DDISTRIBUTED=ON
bash scripts/mpi.sh runs/parallel
bash scripts/verify.sh sanitize
```

完整构建依赖 Mutation++ 和反应速率数据。临时依赖清理后需按上节重建。脚本默认使用 build-release/flow，FLOW 可覆盖。每次求解指定新目录，避免覆盖有效算例。

```bash
source scripts/env.sh
ctest --test-dir build-release --output-on-failure
python3 python/hf.py verify
python3 python/hf.py solve cases/basic/ion/case.yaml -o runs/ion-example
python3 python/profiles.py runs/ion-example --origin 0 0.5 0 --normal 1 0 0 --length 1.99
bash scripts/study.sh runs/reproduction
python3 scripts/report.py runs/reproduction runs/reproduction/summary
python3 scripts/bench.py runs/timing
```

## 输入与输出

命令形式为 python3 python/hf.py 操作 配置 -o 目录。mesh 仅转换，check 加 C++ 闭合检查，solve 推进并写出，resume 加 --source 旧目录继续到配置的目标总步数，post 只从已存在的目录重建可视化，verify 运行 pytest，bench 在同一输入下重复三次内核。--ranks 支持完全气体及 Air-5 的显式、局部伪时间和分区 LU-SGS，需编译 DISTRIBUTED，Air-5 另需 AIR_PROBE。详见 [MPI 验证](cases/checks/mpi/README.md)。离线分区，进程只读局部场和尾部 ghost，接口由 owner 计算，点对点非阻塞传输后立即等待。分区文件分别写盘，结束后 Python 按全局 ID 汇合并生成 PVTU。中途退出若未汇合可调用 python/distributed.py 的 join，需所有分区检查点步数一致。各分区记录局部历史，正常结束后在输出根目录汇合全局历史和壁面数据。

- YAML 的必填键和可选键在 python/hf.py 的 prepare 中校验。mesh 相对于 YAML。geometry 为 planar、axisymmetric 或 3d，scale 是原坐标转米的乘数。initial 为 [kg/m³, m/s, m/s, m/s, Pa]，右状态 right 和切分坐标 split 成对使用。边界分区逐一映射 farfield、inlet、outlet、slip、axis、wall 或 adiabatic。wall 需要 wall_T，单位 K。lid 为上壁 x 速度。完美气体 mu、k 默认零。
- model 选 perfect、air5-1T、air5-2T、air11-1T、air11-2T。空气需 chemistry 和 heavy_mass_fractions，可选 Tv_T 及 transport=mutation。Air-11 必填 ne_threshold，单位 m⁻³。配置 cases/basic/ion/case.yaml 是合成的两单元算例。指定测线的输出按单元常值采样，相邻采样点间线性插值，超阈值区间只计测线覆盖部分，端点标志表示仍高于阈值。
- steps 为步数上限，稳态定比热与 Air-5 默认 lu-sgs，正 end_time 与 Air-11 默认 explicit。lu-sgs 的试验输入上限为 10000，bdf2 上限为 10，其他格式上限为 1。渐增、回退和自动停止见 [隐式测试](cases/checks/steady/README.md)，interval 为检查点间隔，end_time 适用于 explicit 和 bdf2。scheme 可选 explicit、local、lu-sgs 或 bdf2，flux 默认 hlle，定比热可选 hllc。定比热、Air-5 与 Air-11 均可选 order=2，空气模型使用 HLLE。隐式二阶物理时间格式 bdf2 使用固定步长 end_time/steps，限串行定比热与 Air-5 双温，暂不支持断点续算。
- [星舰 70 km / 60° 三维 Air-5](cases/engineering/starShip/README.md) 使用可选的 `cff_polyhedra` 读取真实 Fluent 翘曲多边形网格。限单流体区连续编号，默认关闭。二阶 LU-SGS 可通过 `first_order_steps` 设置一阶启动步数。见[服务器续算说明](cases/engineering/starShip/SERVER.md)。
- Fluent ASCII 支持十六进制 ID 和面分块，CFF 只实现 meshes/1 下 nodes/coords、faces/nodes、faces/c0、faces/c1 与 zoneTopology 的特定布局。默认路径仅测试自制样本。输入要求 c0 在面环右手法向一侧，平面边按右法向，内部反转至外法向。仅处理可正体积分解的闭合单元及平面多边形面。非共形、周期、悬挂、传统二进制及 cas.h5 请先转换为共形 Fluent ASCII。未验证全部导出器、非凸与自交情形。
- input.h5 schema=1 存网格、ID、单位映射、输入摘要和参数。latest.h5 和 previous.h5 存守恒场、步数和时间，恢复要求网格与物理输入摘要一致。历史单独保存，恢复不会拼接旧记录。field.vtu 为单元值，boundary.vtp 为边界几何和分区，field.pvd 索引末步。history.csv、monitor.csv 与 wall.csv 详细定义见模型文档。
- scripts/smoke.slurm 仅为单任务模板，未提交服务器。没有上传、发布或选择自研代码许可证。复制源码时排除 build*、runs、缓存和外部资料。

### Nonaka 球头

[输入、结果和复现说明](cases/engineering/nonaka/README.md)。采用二阶 LU-SGS 稳态推进，固定网格捕捉激波。教程图 8 和图 9 用于对照。输入上限不代表稳定上限。批处理单案使用单线程，求解器要启用 AIR_PROBE 并配置 GDTK_RATES、MPP_DATA_DIRECTORY。失败案保留日志，批处理返回非零。

```bash
bash scripts/nonaka.sh runs/nonaka-new --grid 48 --cfl 1 2 5 --steps 2000
python3 scripts/nonaka.py runs/nonaka-new --output runs/nonaka-new-report
```

[时间离散说明](docs/model.md#隐式二阶物理时间) · [时间加密测试](tests/test_bdf2.py)
