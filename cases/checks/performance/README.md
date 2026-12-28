# 本机计时

Intel Core i7-10700K，Linux x86_64，GCC 13.3，C++20，Release -O3 -DNDEBUG，未开启 fast-math，双精度。单进程单 OpenMP 线程，未绑核，运行时有其他小算例。命令为 python3 scripts/benchmark/bench.py runs/perf-final。[原始 CSV](results/times.csv) 每组重新启动进程 3 次，包含首次，无缓存清理。计时含推进、监测与末步写盘，process_s 还含启动和读入，不含 Python 网格与 VTK 转换。

|负载|单元数|100 步中位秒|秒范围|中位单元步/s|
|---|---:|---:|---:|---:|
|定比热均匀流 HLLC 二阶|256|0.01238|0.01215–0.01249|2.07e6|
|定比热均匀流 HLLC 二阶|9216|0.4168|0.4109–0.4294|2.21e6|
|Air-5 双温 GDTk 速率，含输运|192|0.2456|0.2420–0.2484|7.82e4|

各组重复运行末态 U 最大差为零。子进程累计峰值 RSS 为 78364 KiB，包含进程启动开销，不能用作每单元内存预算。第二组不足以证明达到内存带宽极限。MPI 小网格只做一致性检查，未测强弱扩展、通信等待、热点分项或专用硬件同误差收敛效率。未提交 Slurm 作业。

## 解析化学 Jacobian

2026-12-28，基于 c786d33 加本节同提交改动。Intel i7-10700K，Release，OMP_NUM_THREADS=1，未绑核。对照仅切换 chemistry_jacobian。使用求解器内计时，包含最后一次壁面重算和检查点写出，排除初始化、建表、分区、Python 汇合和可视化。各模式三次交替顺序为解析先、差分先、解析先，MPI 取最长 rank。中位数之比用于比较同一进程数下的算法耗时。部分三维计时与本机编译或回归重叠，具体倍数仍需独占机器复测。

|任务|前向差分各次秒数|解析各次秒数|加速比|
|---|---|---|---:|
|单进程反应通道，341 步收敛|2.80276、2.81461、2.91157|1.02378、1.06906、1.05545|2.67|
|4 进程三维整球，固定 15 步|5.59716、6.10708、5.85471|2.60109、2.77593、2.73328|2.14|

[导数检查](../../../tests/unit/park_jacobian.cpp)对 (T,Tv) 为 (7800,3600)、(5100,7500)、(6300,2800)、(10500,10500)、(300,300) K 的 5 组状态检查 7 行 × 10 列。含零反应物、零分子浓度及非零三维速度。各组最大[尺度化误差](../../../docs/model.md#air-5-双温解析化学-jacobian)分别为 1.13e-7、9.30e-8、1.29e-7、9.26e-9、6.12e-6，均低于 1e-5。质量与元素导数守恒通过。

**通道稳态对照**采用 24×8 均匀轴对称通道，长 2.4 mm、半径 0.8 mm、首层 0.1 mm。入口 0.1 kg/m³、3200 m/s、130 kPa，出口外推，1500 K 非催化壁，初始下游半段为 0.09 kg/m³、3100 m/s、110 kPa。Air-5 双温 Park93-GDTk、Mutation++ 输运、二阶 LU-SGS、sgs_flux_jacobian 开启、CFL 1、上限 10000 步、残差 1e-6、窗口 100。两版均 341 步通过，全部残差和目标量见[差分](results/park-finite-difference.json)与[解析](results/park-analytic.json)。两版更新后积分热流均约 186.927970 W，轴向力 0.09515383 N。各列差值 L1 除以差分版对应列 L1（分母下限 1e-30），取列最大值，U 为 2.27e-12，partial 为 3.25e-13，properties 为 2.23e-13。壁面热流差值的无穷范数除以差分版热流无穷范数为 1.99e-12。

**三维整球启动**沿用[整球输入](../../engineering/sphere3d/case.yaml)及其网格和壁面，24576 单元，残差 1e-6，窗口 200，15 步达上限。首轮差分和解析的末步积分热流分别为 9790.60 和 9781.73 W，局部热流相对无穷范数差 2.98%。两版分别累计 58392、59073 次痕量组分单元回退，均无全局重试。不同隐式方向会改变启动轨迹。未验证三维收敛解等价性。以上属于实现与性能检查，未做网格收敛和实验对照，不重复生成云图。

复现时按 README 配置完整构建和 GDTk。输出目录须为新路径。

```bash
source scripts/setup/env.sh
export FLOW=$PWD/build-release/flow
python3 scripts/benchmark/park_jacobian.py runs/park-steady-repeat
build-release/park_jacobian_check runs/park-steady-repeat/analytic-0/input.h5
python3 - <<'PY'
from pathlib import Path
import yaml
from hyperflow.runtime.runner import run
src=Path('cases/engineering/sphere3d').resolve()
base=Path('runs/park-sphere-repeat')
base.mkdir()
cfg=yaml.safe_load((src/'case.yaml').read_text())
cfg.update(mesh=str(src/'sphere.msh'),steps=15,residual_tolerance=1e-6)
for i in range(3):
    modes=['analytic','finite-difference']
    for mode in (modes[::-1] if i==1 else modes):
        d=base/f'{mode}-{i}'
        f=d.with_suffix('.yaml')
        f.write_text(yaml.safe_dump(dict(cfg,chemistry_jacobian=mode)))
        run('solve',f,d,ranks=4)
PY
```
