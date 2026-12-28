# 开发与扩展

## 构建与测试

从仓库根目录运行。依赖见 [构建说明](../README.md#构建)。源码移动后使用新构建目录，核对 FLOW 和 CMakeCache.txt。
先运行 `source scripts/setup/env.sh`。脚本在当前 Bash 中激活仓库的 .venv，并从 runs 下查找外部模型数据。若 CTest 提示缺包，先用 `python3 -m pip check` 和 `python3 -c "import pytest,h5py"` 检查当前解释器。

```bash
bash scripts/verify.sh release
bash scripts/verify.sh sanitize
cmake -S . -B build-full -DCMAKE_BUILD_TYPE=Release -DAIR_PROBE=ON -DDISTRIBUTED=ON -DREACTOR=ON
cmake --build build-full -j2
ctest --test-dir build-full --output-on-failure
export FLOW="$PWD/build-full/flow" PYTHONPATH="$PWD/python:${PYTHONPATH:-}" OMP_NUM_THREADS=1
bash scripts/hpc/mpi.sh runs/mpi-check
python3 tests/mpi/mpi_air5.py runs/mpi-air
python3 tests/mpi/mpi_steady.py runs/mpi-steady
```

MPI 脚本独立执行。每次给出新输出目录。反应空气测试还需 GDTK_RATES 和 MPP_DATA_DIRECTORY。scripts/setup/env.sh 是本地环境示例，使用前核对依赖路径。

## 如何增加功能

- **物理模型**。先在 physics 中实现独立物性或反应计算，注明单位、组分顺序和有效范围，添加 C++ 单元测试。涉及守恒变量时同步修改 flow、输入序列化、重启、MPI 传输与后处理，核对质量、电荷和能量守恒。
- **空间或时间格式**。在 numerics 或 time 实现独立运算，由 flow/driver 调度。保留原格式和默认值。使用同一输入对照逐步残差与物理量，另做网格或时间步加密。
- **算例**。按 [索引](../cases/README.md) 选择类别，输入和相对网格一起归档。专用脚本放在算例的 scripts，原始计算留在 runs。报告用相对链接嵌入图，分别列出迭代、网格和实验对照结论。
- **发布检查**。执行 bash scripts/package.sh，在新目录解包并运行 sha256sum -c source.sha256。维护 [进度](../PROGRESS.md) 和 [开发记录](../STATUS.md)。
