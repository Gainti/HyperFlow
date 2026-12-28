# 从残差到更新

公式、模型适用条件和限制见 [离散方法](model.md#离散)、[物理时间](model.md#隐式二阶物理时间) 与 [CFL 控制](model.md#lu-sgs-稳态-cfl-试验)。

| 计算环节 | 实现及检查重点 |
| --- | --- |
| 几何 | [拓扑](../src/mesh/topology.hpp) 按面法向从 i 指向 j，轴对称闭合检查扣除径向几何项 |
| 二阶状态 | [梯度](../src/numerics/reconstruction/gradient.hpp) 构造最小二乘模板并限制斜率。空气附加量还需 [组分和温度重构](../src/flow/air/residual.cpp) |
| 面通量 | [完全气体](../src/numerics/flux/) 使用 HLLE 或 HLLC。空气使用混合物声速与 HLLE，[输运](../src/flow/air/transport.cpp) 叠加黏性、导热和组分扩散。壁面热流正向入固体 |
| 残差 | [空间组装](../src/flow/driver/spatial.cpp) 对相邻单元用相反符号累加面积加权通量，再计入源项。全局显式更新乘以负的时间步长并除以体积 |
| LU-SGS | [完全气体](../src/time/implicit/sweep.hpp) 与 [空气块](../src/flow/air/implicit.cpp) 分别形成修正。跨分区采用块 Jacobi，改变分区可以改变迭代轨迹 |
| BDF2 | [时间层](../src/time/control/bdf2.hpp) 固定前两层并进行内迭代。接受后恢复用于监控的空间残差。仅串行支持，启动使用后向 Euler |

[在线稳态检查](../src/io/monitor.hpp) 需要显式配置 steady_window。它联合检查各方程残差、质量与能量收支及窗口内目标量漂移。原有阈值分别为 1e-6、1e-5 和 1e-4。网格敏感性与实验误差需另行报告。
