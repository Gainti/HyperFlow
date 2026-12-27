# Sod 激波管解析解对照

![密度、速度和压力](sod.png)

[逐点数据](sod.csv) · [输入](../cases/verification/sod/case.yaml) · [网格](../cases/verification/sod/tube.msh)

2026-12-27，710cd7b 加根目录迁移工作区。单进程单线程，完全气体 Euler 方程，γ = 1.4。长 1 m 的管道沿 x 均分 200 格，左右出口，上下滑移。初始间断位于 0.5 m，两侧静止，左侧密度和压力为 1 kg/m³ 和 1 Pa，右侧为 0.125 kg/m³ 和 0.1 Pa。二阶重构，HLLC 通量，显式 CFL 0.8。222 步到达 0.2 s，步数上限 1000。

按 tests/test_flow.py 的波速和星区状态，在单元中心取自相似解析解，L1 为 200 个绝对差的算术均值。密度 0.00279650 kg/m³，速度 0.00471337 m/s，压力 0.00233704 Pa。密度满足已有阈值 0.012，质量、轴向动量和总能量的空间均值通过原测试判据。瞬态解按物理时间停止，单网格不判断收敛阶。

## 复现

从仓库根目录运行，输出目录须未占用。最后一条同时重绘 Nonaka，需已有 [b、d 两案](NONAKA.md) 的近轴与激波 CSV。

```bash
cmake -S . -B build-sod -DCMAKE_BUILD_TYPE=Release
cmake --build build-sod --target flow -j2
export FLOW="$PWD/build-sod/flow" OMP_NUM_THREADS=1
python3 python/hf.py solve cases/verification/sod/case.yaml -o runs/sod-view
python3 scripts/case_profiles.py runs/sod-view
```
