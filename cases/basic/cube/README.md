# 三维均匀流

[输入](case.yaml) · [最终守恒量](results/state.csv)

2026-12-27，8468bc3 加算例目录迁移，完全气体，远场边界，单进程单线程，CFL 0.4，默认 LU-SGS。运行 10 步，1 个单元的守恒量均与初始均匀场一致（相对容差 1e-12，绝对容差 1e-10）。参考值由输入按 γ = 1.4 换算，总能量密度为 p/(γ−1) + ρ|u|²/2。该检查只验证均匀场保持性。

```bash
python3 python/hf.py solve cases/basic/cube/case.yaml -o runs/cube
```
