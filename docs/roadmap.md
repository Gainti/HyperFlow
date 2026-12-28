# HyperFlow 开发待办

**近期先查清 Air-5 双温计算为什么慢、壁面热流是否可靠。** 只用预先生成的固定网格，暂不做自适应网格、自动重网格或激波拟合。

每项末尾列出借鉴的方法或提出任务的项目依据。外部软件的做法仅供参考，具体改法还需在 HyperFlow 中验证。

## 收敛与计算速度

- [x] **工程收敛监控与自动诊断。** 已实现[方程残差、守恒误差、工程目标和数值健康](model.md#工程监控)，末步 VTU 区分单元回退与痕量组分触发。整步减半单独统计。见 [Nonaka 复核](../cases/engineering/nonaka/README.md#四类监控复核2026-12-28)。后续扩展三维驻点和激波提取。
- [x] **Air-5 双温 Park93 解析源项 Jacobian。** `4dfddb1` 已实现守恒变量导数并通过差分回归，保留差分默认值。见[验证记录](../cases/checks/performance/README.md#解析化学-jacobian)。
- [ ] **验证已有加速方法。** 对比 Park93 解析和差分 Jacobian 在高 CFL、三维并行下的耗时与最终结果。延续[已有计时试验](../cases/checks/performance/README.md)。
- [ ] **分阶段启动。** 借鉴 [Fluent 对双温方程的开关控制][fluent]，测试先求简单流场，再逐步开启反应、双温和二阶计算。
- [ ] **评估新的稳态算法。** 借鉴 [Eilmer 的 Newton-Krylov 方法][eilmer]，尝试用 PETSc 接入，并保留现有 LU-SGS 作对照。

## 壁面热流与激波

- [ ] **拆开看热流。** 分别输出平动导热、振动电子导热和组分扩散携带的热量，检查总和。依据是 HyperFlow 的[输运模型](model.md)。
- [ ] **检查壁面温度梯度。** 用有已知解的简单算例检查误差，再比较不同近壁算法。问题来自[现有限制器可能压平温度梯度](model.md#近壁限制器)。
- [ ] **检查激波异常。** 参考 [STAR-CCM+ 的钝体案例][star]，先看球头两侧热流是否对称、激波后是否异常振荡。若有异常，再用同一固定网格对比 HLLE、AUSM 和 HLLC/HLLE 混合格式。

## 化学反应与输运

- [ ] **单独验证反应和能量交换。** 参考 [hy2Foam 分别配置温度与松弛模型的做法][hy]，用恒容反应器和激波后松弛算例分别检查组分、温度和能量守恒。
- [ ] **查清与 Eilmer 的差异。** 对照 [Nonaka 公开输入][nonaka]，先统一壁面条件，再按[机理来源](../references/MECHANISMS.md)核对 Gupta 与 Park93。每次只改一项，记录温度和组分变化。
- [ ] **比较扩散模型。** 参考[项目已有的 Air-11 多组分扩散](model.md)，在 Air-5 上比较 Stefan–Maxwell 与现有混合平均模型对热流的影响。

## 算例验证

- [ ] **固定网格收敛。** 按 [Nonaka 算例](../cases/engineering/nonaka/README.md)分别计算 48²、72²、96²、144² 网格，再单独改变首层高度。比较激波位置、峰值热流和总热流。
- [ ] **实验对照。** 按[项目验收要求](../references/acceptance.yaml)核对测点和实验误差。用双锥、HEG 检查气动热，用 RAM-C II 检查 Air-11 电子密度。分别报告迭代收敛、网格收敛和实验偏差。

## 并行与自动化

- [ ] **并行与重启。** 延续[三维整球 MPI 测试](../cases/checks/mpi/README.md)，在大网格上比较相同收敛标准下的耗时，补非定常并行和中断续算对照。
- [ ] **自动生成报告。** 沿用[算例库](../cases/README.md)的组织方式，批量汇总各方程残差、守恒误差、热流、阻力和停止原因，生成 Markdown 报告。

## 后续物理模型

- [ ] **壁面与湍流。** 参考 [SU2-NEMO 的催化壁、辐射平衡壁和湍流模型][su2]，先补 Air-5 壁面反应与壁温计算，再用平板验证 SA、SST 湍流模型。
- [ ] **电离与稀薄效应。** 从[项目的电子密度验证目标](../PROGRESS.md)出发，评估独立电子温度，标出连续介质模型可能失效的区域，选取典型位置与 DSMC 结果对照。
- [ ] **热防护。** 参考 [Eilmer 的流固传热方法][eilmer]，先核对气体和固体交界面的热量收支，再按算例需要评估气体辐射和烧蚀。

[fluent]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/flu_ug/section_tlc_5st_1nb.html
[eilmer]: https://gdtk.uqcloud.net/docs/eilmer/about/
[star]: https://blogs.sw.siemens.com/simcenter/mitigating-the-carbuncle-effect-for-hypersonic-cfd-simulations/
[hy]: https://hystrath.github.io/guides/dev/cfd/nonequilibrium/
[nonaka]: https://github.com/gdtk-uq/gdtk/blob/master/examples/lmr/2D/sphere-nonaka/2T/job.lua
[su2]: https://su2foundation.org/wp-content/uploads/2022/10/SU2-Nemo-overview.pdf
