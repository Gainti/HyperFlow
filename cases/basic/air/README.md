# 均匀反应气体

[输入](case.yaml) · [回归判据](../../../tests/integration/test_air.py) · [机理说明](../../../references/MECHANISMS.md)

Air-5 双温，Mutation++ 参考反应模型，出口边界。以 20 步为上限，目标物理时间为 10⁻⁷ s。test_air_source 的回归基准为 T = 5838.60964476 K、Tv = 3820.14069363 K，相对容差 0.005。该基准用于检查程序变化，不能替代实验验证。此次整理未复算，未找到可独立归档的对应原始流场。

```bash
python3 python/hf.py solve cases/basic/air/case.yaml -o runs/air
python3 -m pytest -q tests/integration/test_air.py::test_air_source
```
