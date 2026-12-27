# HyperFlow 算例库

每个算例的 README 说明工况、复现方法和验证结论。输入文件名为 `case.yaml`，网格相对配置文件定位。`reference/` 存放参考值和来源，`results/` 保存可复核的精简结果。新计算写入仓库根目录下独立的 `runs/` 子目录，保留原始流场和检查点。

## 数值验证与工程算例

| 算例报告 | 输入 | 参考数据 | 计算结果 |
| --- | --- | --- | --- |
| [Sod 激波管](verification/sod/README.md) | [200 单元](verification/sod/case.yaml) | [解析解](verification/sod/reference/exact.csv) | [对照图](verification/sod/results/sod.png) · [逐点值](verification/sod/results/sod.csv) |
| [Nonaka 球头](engineering/nonaka/README.md) | [16×16](engineering/nonaka/b/case.yaml) · [24×24](engineering/nonaka/d/case.yaml) | [工况](engineering/nonaka/reference/conditions.yaml) · [激波读图](engineering/nonaka/reference/shock.csv) | [激波对比](engineering/nonaka/results/nonaka.png) · [近轴剖面](engineering/nonaka/results/nonaka-profiles.png) · [网格误差](engineering/nonaka/results/refine.csv) |

Nonaka 的温度与组分图只比较两组网格的近轴解。只有激波轮廓有实验读图对照。

## 基础测试

| 说明与结果 | 模型 | 输入 |
| --- | --- | --- |
| [二维均匀流](basic/two/README.md) | 完全气体，默认算例 | [配置](basic/two/case.yaml) |
| [三维均匀流](basic/cube/README.md) | 完全气体 | [配置](basic/cube/case.yaml) |
| [均匀反应气体](basic/air/README.md) | Air-5 双温 | [配置](basic/air/case.yaml) |
| [压力跳变与电子密度](basic/ion/README.md) | Air-11 双温 | [配置](basic/ion/case.yaml) |

四个基础测试共用[网格](basic/meshes/)。接触间断、热传导、光滑流场和楔形等测试由 [test_flow.py](../tests/test_flow.py) 动态生成。

## 运行

按[构建说明](../README.md#构建)准备依赖，从仓库根目录执行。Nonaka 需要 Mutation++ 与 Park93-GDTk 速率数据。

```bash
python3 python/hf.py solve cases/verification/sod/case.yaml -o runs/sod
python3 -m pytest -q tests/test_flow.py::test_sod
python3 python/hf.py solve cases/engineering/nonaka/b/case.yaml -o runs/nonaka-b
```

## 跨算例验证

[回归记录](checks/regression/README.md) · [稳态求解](checks/steady/README.md) · [MPI 一致性](checks/mpi/README.md) · [本机性能](checks/performance/README.md)
