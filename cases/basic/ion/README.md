# 两单元压力跳变

[输入](case.yaml) · [电子密度测线](results/profile.csv) · [阈值统计](results/profile.json)

Air-11 双温、Park93-GDTk、出口边界。归档自 runs/ion-final，30 步，CFL 1e-6。历史输入与现配置的物理参数一致。测线沿 x 方向，以单元常值采样。峰值约 1.41×10¹¹ m⁻³，低于 10¹² m⁻³ 阈值。属于合成测试，无实验对照。历史构建版本和线程数未核实。

```bash
python3 python/hf.py solve cases/basic/ion/case.yaml -o runs/ion
python3 python/profiles.py runs/ion --origin 0 0.5 0 --normal 1 0 0 --length 1.99
```
