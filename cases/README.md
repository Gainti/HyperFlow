# HyperFlow 算例库

每个算例的 README 说明工况、复现方法和验证结论。输入文件名为 `case.yaml`，网格相对配置文件定位。`reference/` 存放参考值和来源，`results/` 保存可复核的精简结果。新计算写入仓库根目录下独立的 `runs/` 子目录，保留原始流场和检查点。

## 数值验证与工程算例

| 算例报告 | 输入 | 参考数据 | 计算结果 |
| --- | --- | --- | --- |
| [星舰 70 km / 60°](engineering/starShip/README.md) | [Air-5 双温](engineering/starShip/70km-aoa60-air5/case.yaml) | 用户提供的来流与 Fluent 网格 | [服务器续算](engineering/starShip/SERVER.md) |
| [三维整球 MPI](engineering/sphere3d/README.md) | [32×48×16](engineering/sphere3d/case.yaml) | [Nonaka 来流](engineering/nonaka/reference/conditions.yaml) | [球面与截面](engineering/sphere3d/results/fields.png) · [收敛与壁面](engineering/sphere3d/results/history.png) |
| [轴对称整球](engineering/full-sphere/README.md) | [48×96](engineering/full-sphere/case.yaml) | [Nonaka 来流](engineering/nonaka/reference/conditions.yaml) | [流场](engineering/full-sphere/results/fields.png) · [历史与壁面](engineering/full-sphere/results/history.png) |
| [Sod 激波管](verification/sod/README.md) | [200 单元](verification/sod/case.yaml) | [解析解](verification/sod/reference/exact.csv) | [对照图](verification/sod/results/sod.png) · [逐点值](verification/sod/results/sod.csv) |
| [Nonaka 球头](engineering/nonaka/README.md) | [48×48](engineering/nonaka/grid48/case.yaml) · [72×72](engineering/nonaka/grid72/case.yaml) · [96×96](engineering/nonaka/grid96/case.yaml) · [144×144](engineering/nonaka/grid144/case.yaml) | [工况](engineering/nonaka/reference/conditions.yaml) · [图 8、9](engineering/nonaka/reference/tutorial.csv) | [图 8、9](engineering/nonaka/results/steady48/comparison.png) · [CFL 扫描](engineering/nonaka/results/summary.csv) |

## 基础测试

| 说明与结果 | 模型 | 输入 |
| --- | --- | --- |
| [二维均匀流](basic/two/README.md) | 完全气体，默认算例 | [配置](basic/two/case.yaml) |
| [三维均匀流](basic/cube/README.md) | 完全气体 | [配置](basic/cube/case.yaml) |
| [均匀反应气体](basic/air/README.md) | Air-5 双温 | [配置](basic/air/case.yaml) |
| [压力跳变与电子密度](basic/ion/README.md) | Air-11 双温 | [配置](basic/ion/case.yaml) |

四个基础测试共用[网格](basic/meshes/)。接触间断、热传导、光滑流场和楔形等测试由 [test_flow.py](../tests/integration/test_flow.py) 动态生成。

## 运行

按[构建说明](../README.md#构建)准备依赖，从仓库根目录执行。Nonaka 需要 Mutation++ 与 Park93-GDTk 速率数据。

```bash
python3 python/hf.py solve cases/verification/sod/case.yaml -o runs/sod
python3 -m pytest -q tests/integration/test_flow.py::test_sod
python3 python/hf.py solve cases/engineering/nonaka/grid48/case.yaml -o runs/nonaka-grid48
```

## 跨算例验证

[回归记录](checks/regression/README.md) · [稳态求解](checks/steady/README.md) · [MPI 一致性](checks/mpi/README.md) · [本机性能](checks/performance/README.md)
