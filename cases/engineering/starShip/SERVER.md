# 星舰服务器续算

从解压后的目录根执行，所有节点需共享该路径。打包的是本次实际工作区源码、网格和全局检查点。外部依赖需要另行安装，不能直接沿用本机的 /tmp 路径。目标为 Linux x86-64、Python 3.10+ 和 C++20。Ubuntu 24.04 可安装以下依赖。集群已提供 MPI 时优先使用集群编译和运行模块，避免混用 MPI 实现。

```bash
sha256sum -c SHA256SUMS
sudo apt install cmake g++ pkg-config git curl libeigen3-dev libhdf5-dev libmetis-dev mpich libmpich-dev python3-yaml python3-numpy python3-h5py python3-matplotlib python3-scipy
bash scripts/mutation.sh runs/deps
bash scripts/get_rates.sh runs/rates
export CMAKE_PREFIX_PATH="$PWD/runs/deps/install:${CMAKE_PREFIX_PATH:-}"
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release -DAIR_PROBE=ON -DDISTRIBUTED=ON -DREACTOR=OFF
cmake --build build-release -j4 --target flow flow_mpi partition
```

两个依赖脚本需联网。已有兼容 Mutation++ 时可直接设置 CMAKE_PREFIX_PATH 和 MPP_DATA_DIRECTORY。速率文件由 python/park.py 校验。CVODE 和 VTK 不参与下面的续算与绘图。

## 作业环境

每次作业都要设置环境。以下以 32 进程为例，按分配的 CPU 数更改。Python 入口仅启动一次，在入口内部启动 MPI。预处理会在单个进程读入整个网格，建议为它预留至少 8 GiB 内存，并为每次计算预留数 GiB 磁盘空间。

```bash
export MPP_DATA_DIRECTORY="$PWD/runs/deps/source/data"
export GDTK_RATES="$PWD/runs/rates"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export FLOW="$PWD/build-release/flow"
case_dir=cases/engineering/starShip
n=32
python3 "$case_dir/server.py" runs/step400 --source checkpoint-200 --ranks "$n" --stop 400
```

在 Slurm 资源分配内，如果站点支持匹配的 MPI 插件，可把 n 设为 SLURM_NTASKS 并添加 `--launcher srun`。默认使用 mpirun。进程数可以改变，入口重新做 METIS 分区，分区 LU-SGS 的迭代轨迹可能变化。去掉 --source 会从均匀来流重新启动。--stop 为绝对步数。输出目录必须为新目录。

## 检查与继续

第 201 步切换二阶。先检查 runs/step400 的 exit.code、mpi.log、history.csv、monitor.csv 和 results-400/summary.json。检查是否存在持续重试、CFL 被压低、非有限量、密度或压力异常以及残差增长。短程稳定后再续算。默认上限是总计 12000 步，不能把达到上限当成收敛。

```bash
python3 "$case_dir/server.py" runs/production --source runs/step400 --ranks "$n"
```

进程运行时查看 rank0/history.csv 的步数和 CFL。局部残差不能代表全域。需要中间图时在另一终端用相同环境运行以下命令。

```bash
python3 "$case_dir/snapshot.py" runs/production --ranks "$n" --watch
```

作业中断后，先确认 MPI 已退出。如果所有 rank 的 latest.h5 步数一致，可以汇合再从新目录恢复。缺少一致检查点时回到最后一个完整全局文件，不能混拼不同步数。绘图失败时可以单独重跑 report.py。

```bash
python3 "$case_dir/server.py" runs/production --ranks "$n" --merge-only
python3 "$case_dir/server.py" runs/recovered --source runs/production --ranks "$n"
python3 "$case_dir/report.py" runs/step400
```
