# HyperFlow 算例目录

以下路径和命令以仓库根目录 为工作目录。首次使用请按 [构建说明](../README.md) 准备环境。每次运行使用新的输出目录，计算结果保存在 `runs/` 下。

## 基础测试 · basic

| 配置 | 模型 | 用途 |
|---|---|---|
| [two.yaml](basic/perfect/two.yaml) | 完全气体 | 二维均匀流，命令行默认算例 |
| [cube.yaml](basic/perfect/cube.yaml) | 完全气体 | 三维均匀流 |
| [air.yaml](basic/air/air.yaml) | Air-5 双温 | 均匀混合气反应 |
| [ion.yaml](basic/air/ion.yaml) | Air-11 双温 | 两单元压力跳变与电子密度测线 |

四份配置共用 [网格目录](basic/meshes/)。从旧路径迁移时，按上表更新命令中的 YAML 路径。配置里的 mesh 相对于 YAML 文件解析，复制配置时需保留相对目录结构或更新 mesh。

## 数值验证 · verification

查看 [Sod 解析解对照](../reports/SOD.md)与[逐点数据](../reports/sod.csv)。

[Sod 激波管](verification/sod/case.yaml) 使用 [200 单元网格](verification/sod/tube.msh)、二阶重构和 HLLC 通量。下方第一条命令输出流场，第二条运行同一配置并与解析解比较。

```bash
python3 python/hf.py solve cases/verification/sod/case.yaml -o runs/sod
python3 -m pytest -q tests/test_flow.py::test_sod
```

接触间断、热传导、光滑流场和楔形等测试仍由 [test_flow.py](../tests/test_flow.py) 生成。另见 [扩散测试](../tests/diffusion.cpp) 和 [验证记录](../reports/VALIDATION.md)。

## 工程算例 · engineering

| 代表工况 | 参数 | 批量生成与结果 |
|---|---|---|
| [Nonaka 球头 b](engineering/nonaka/b/case.yaml) | Air-5 双温，16×16，首层 100 μm，二阶，12000 步 | [单案脚本](../scripts/refine.sh) · [激波对比](../reports/NONAKA.md) |

需要 Mutation++ 和 Park93-GDTk 速率数据。使用[球头生成器](../python/sphere.py)修改网格时，按报告使用 refine.sh 启用反应。

```bash
python3 python/hf.py solve cases/engineering/nonaka/b/case.yaml -o runs/nonaka-b
```
