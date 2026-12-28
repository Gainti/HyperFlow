# 算例输入与运行

从 [基础输入](../cases/basic/two/case.yaml) 或 [算例目录](../cases/README.md) 选取模板。完整字段由 [prepare](../python/hyperflow/config/prepare.py) 校验，未知键会报错。

| 输入 | 语义 |
| --- | --- |
| model、geometry | perfect、air5-1T、air5-2T、air11-1T、air11-2T。几何可选 planar、axisymmetric、3d |
| mesh、scale | 网格相对于 YAML，坐标乘 scale 后单位为 m |
| boundaries、initial | 网格区域名映射至边界类型。初态顺序为密度、三个速度、绝对压力，单位为 kg/m³、m/s、Pa |
| steps、cfl、scheme | 步数上限及 CFL 必填。无正 end_time 时完全气体与 Air-5 默认 lu-sgs，Air-11 默认 explicit。物理时间显式指定 bdf2 或使用 explicit |
| order、flux | 默认一阶和 hlle。二阶可选，hllc 限完全气体 |
| interval、output_interval | 分别控制重启和可视化快照，恢复运行需要兼容的输入摘要 |
| chemistry、heavy_mass_fractions | 空气模型的反应选项和重粒子质量分数。电子由电中性关系恢复，见 [模型](model.md) |

运行前指定 FLOW 指向串行可执行文件。默认位置为 build-release/flow。MPI 使用同一构建目录内的 flow_mpi 与 partition。命令行示例见 [输入与输出](../README.md#输入与输出)，稳态选项见 [稳态对照](../cases/checks/steady/README.md)。
