# HyperFlow 架构

从 [Python 命令行](../python/hf.py) 启动算例，从 [C++ 驱动](../src/flow/driver/run.cpp) 阅读迭代过程。目录划分参考 [SU2 的公共模块与 Python 工具](https://github.com/su2code/SU2) 和 [OpenFOAM 的应用、库、测试与算例](https://github.com/OpenFOAM/OpenFOAM-dev)。

## 请求经过哪些模块

1. [配置](../python/hyperflow/config/) 校验 YAML、计算输入摘要，调用 [网格](../python/hyperflow/mesh/) 与 [物性数据](../python/hyperflow/physics/) 模块写入 input.h5。网格相对路径从 YAML 所在目录解析。
2. [运行工具](../python/hyperflow/runtime/) 选择串行程序或分区、启动 MPI。恢复时优先读取最新的有效检查点。每次运行使用独立目录。
3. [应用入口](../apps/flow/main.cpp) 调用 run 并将异常转为退出码。驱动在打开输入前初始化 MPI，使每个进程先进入自己的工作目录。网格检查、状态初始化或恢复完成后进入迭代。
4. [空间离散流程](../src/flow/driver/spatial.cpp) 依次交换状态、准备物性、重构、交换梯度、计算面通量、交换通量、组装单元残差。串行构建省去通信。
5. [时间推进](../src/time/) 提供步长控制、显式更新、完全气体隐式扫掠与 BDF2 时间层。[耦合更新](../src/flow/driver/advance.cpp) 负责选择修正量、试算、检查正性和全局减步。接受更新后驱动交换新旧场。
6. [输出](../src/io/) 负责 HDF5、监控与壁面文件。并行计算由 Python 汇合后，[后处理](../python/hyperflow/post/) 生成全域可视化及报告。

## C++ 模块边界

| 目录 | 维护内容 |
| --- | --- |
| [core](../src/core/) | Eigen 类型、完全气体常量、错误检查 |
| [mesh](../src/mesh/) | 有向面、邻接表、几何闭合。面上同时缓存通量和壁面量 |
| [physics](../src/physics/) | 可独立调用的温度反演、Park 反应和扩散计算 |
| [flow/perfect](../src/flow/perfect/) | 完全气体原始量与守恒量转换 |
| [flow/air](../src/flow/air/) | 空气附加变量、线程私有物性对象、输运与源项耦合、隐式块和重启 |
| [numerics](../src/numerics/) | 重构、边界外侧状态、共享通量运算和完全气体黏性通量 |
| [parallel](../src/parallel/) | MPI 生命周期、分区通信与全局最小值。传输字段由流动模型决定 |
| [flow/driver](../src/flow/driver/) | 拥有计算用数组并控制执行顺序。FlowSystem 以引用访问本次运行的数组 |

头文件从 src 根目录引用。hf_flow 和 hf_flow_mpi 分别编译驱动，只有后者定义 DISTRIBUTED。两者在 AIR_PROBE 开启时共享不依赖 MPI 的 hf_air。构建入口及输出位置见 [开发指南](development.md)。

## 文件归属

- 可复用计算逻辑放在 src 或 python/hyperflow。根级 Python 文件保留旧导入与命令行。
- [项目脚本](../scripts/) 按 setup、hpc、benchmark 分类。verify.sh 与 package.sh 是通用入口。旧命令通过相对符号链接兼容，复制源码时保留链接。
- 专用脚本与 [Nonaka](../cases/engineering/nonaka/scripts/)、[Sod](../cases/verification/sod/scripts/)、[稳态对照](../cases/checks/steady/scripts/) 算例放在一起。共享机理出处放在 references，算例原始数据放在各自的 reference。
- 测试按 [单元](../tests/unit/)、[集成](../tests/integration/) 和 [MPI](../tests/mpi/) 分类。构建目录和 runs 只放本地生成物。
