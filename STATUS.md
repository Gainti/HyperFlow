初检 2026-12-26。空仓库，仅三份需求，无运行任务、日志、检查点。可用磁盘 904G。下一步构建两单元闭环。
M0 Mutation++ 40267651f7057609f8b1e9fb9de9b0764befc9a1。构建目录 /tmp/hf-build，PID runs/build.pid，日志 runs/mutation.log，无检查点。续跑 cmake --build /tmp/hf-build -j4
M0 依赖安装完成，日志 runs/mutation.log。外部资料入口可访问，尚未核对测点。M1 已实现 ASCII 几何转换，待联调。
M1 cmake --build build && ctest --test-dir build --output-on-failure 退出 0，4 项。首次 post 因摘要向量维度不同失败，修正后 python3 python/hf.py post 成功，产物 runs/example。下一步 HDF5、三维与轴对称。
M1 python3 -m pytest -q tests 退出 0，7 项。自制 CFF 子集逐面等价，单位圆柱、立方体测试通过。下一步 M2。
M2 Release cmake --build build && python3 -m pytest -q -s tests 退出 0，10 项，runs/m2test.log。下一步物性单测、光滑阶验证。
M3 独立物性 MPP_DATA_DIRECTORY=/tmp/hf-mutation/data build/air_probe 退出 0。16 点 runs/probe.log；Park93 参数未锁定。
M2 光滑熵波内域 python3 -m pytest -q -s tests -k smooth 退出 0。40/80/160 阶 2.0295、2.0131。M5 下一步分区测试。
M5 runs/mpi1 测试 640 单元 25 步，沙箱中 HYDU_sock_listen 失败，外部 mpirun -np 2/4 成功。python3 tests/mpi_check.py runs/mpi1 check 退出 0，4 线程和 2/4 MPI 最大差 0。
M5 2→4 进程从 20 至 25 步，python3 tests/mpi_check.py runs/mpi1 compare 退出 0，U 和时间逐位相同。
M2 python3 -m pytest -q -s tests/test_transport.py 退出 0，Couette 速度最大绝对误差 1.08e-13，单步热流积分与能量损失一致。
M3 零维共享右端项试验 MPP_DATA_DIRECTORY=/tmp/hf-mutation/data build/reactor；runs/reactor.log。单温及双温质量、元素和能量检查通过，未验证 Park93 参数。
M4 MPP_DATA_DIRECTORY=/tmp/hf-mutation/data python3 -m pytest -q -s tests/test_air.py 退出 0，14 项，runs/airtest.log。12 项为冻结均匀流，另有共用库短时参考与合成阈值测试。
M4 runs/sphere1 冻结 48 单元 30 步 0.019 s，退出 0。192 单元 3000 步估算约 8–20 秒，目录 runs/sphere2，日志 runs/sphere2.log，PID runs/sphere2.pid，检查点 runs/sphere2/latest.h5。续算 python3 python/hf.py resume runs/forebody2/case.yaml --source runs/sphere2 -o runs/sphere3。
M4 runs/sphere2 退出 1。runs/diag.log 第三步痕量组分负值，修正共享面的扩散梯度与质量补偿，重跑 runs/sphere3，PID runs/sphere3.pid，日志 runs/sphere3.log，检查点 runs/sphere3/latest.h5，下一步检查 history.csv。
M4 runs/sphere3 3000 步成功 7.2s，尚未收敛。增加 monitor.csv 后复测 6000 步，runs/sweep.pid，日志 runs/sweep.log，目录 runs/sweep，按子目录 latest.h5 重启。下一条 python3 python/diagnose.py runs/sweep/base。
干净 sanitizer，目录 build-sanitize，PID runs/san.pid，日志 runs/san.log，下一条 ctest --test-dir build-sanitize --output-on-failure。
M4 scripts/forebody.sh 退出 0，四组 6000 步均过调试收支判据。M3 tests/test_rates.py 退出 0，共 27 个反应、81 个前向系数检查。开放机理复核缓存 /tmp/hf-audit。
M4 scripts/coarse.sh 48/768 单元粗网格诊断。由 192 单元 6000 步 14s 估计最大约 120s，磁盘 <25MB。PID runs/coarse.pid，日志 runs/coarse.log，检查点 runs/sweep/{6,24}/latest.h5，下一步 python3 python/diagnose.py runs/sweep/24。
M0 初次 sanitizer 在沙箱内因 LeakSanitizer ptrace 限制失败，runs/san.log。外部重跑 ctest --test-dir build-sanitize --output-on-failure 成功，runs/san2.log。M4 runs/coarse.log 完成，峰值热流无网格收敛。
M3 固定 GDTk 65ea885bc0a24fb8bc962b739329caa87f5dd922，GDTK_RATES=/tmp/hf-audit，python3 -m pytest -q tests/test_park.py 退出 0，13 项，runs/park-tests.log。Park 同网格对照准备，PID runs/gdtk.pid，日志 runs/gdtk.log，检查点 runs/gdtk/base/latest.h5，下一步 python3 python/diagnose.py runs/gdtk/base。
M4 runs/gdtk.log 退出 1，第 2664 步 160 号单元密度正常仍回退。检查内能接近参考零点时 Newton 停机，增加相邻浮点数区间判据。重跑 runs/park2，PID runs/park2.pid，日志 runs/park2.log，检查点 runs/park2/base/latest.h5。
runs/park2.log 首次因头文件顺序失败，补全 park.hpp 直接依赖；重试日志 runs/park2-retry.log。Park 独立源项零维对照 runs/bdf-park.log 退出 0。
M4 runs/park2/base 6000 步 11.68s 无回退，调试收支通过。追加 GDTk 48 和 768 单元等比粗网格，估计 110s。PID runs/park-grid.pid，日志 runs/park-grid.log，检查点 runs/park2/{6,24}/latest.h5。下一步 python3 python/diagnose.py runs/park2/24。
M4 runs/park2 基线及温度对照成功，加入局部源 Jacobian 和双向块扫。runs/block.log 编译，runs/block-tests.log 测试。
M4 runs/park-grid.log 完成，热流不收敛。隐式 runs/implicit.log 退出 1，痕量组分牛顿方向指向负值，改用单元局部残差方向并记录 block_fallback_cells。干净构建目录 build-release，PID runs/release.pid，日志 runs/release.log。下一步 ctest --test-dir build-release --output-on-failure。
M0 clean build-release 4/4 退出 0。M4 48 单元隐式短测 runs/block2 100 步 0.39s；3000 步约12s，PID runs/sgs.pid，日志 runs/sgs.log，检查点 runs/sgs/latest.h5。下一步 python3 python/diagnose.py runs/sgs。
均匀轴对称单层径向网格在光滑熵波试验退阶，runs/smooth-first.log。改用法矩阵截断伪逆。build-release 重测，PID runs/rerun.pid，日志 runs/rerun.log。
M2 三几何重测阶均 2.02953、2.01312，runs/rerun.log，退出 0。M4 最终代码重新验证 Park 6 个工况和隐式对照，PID runs/final.pid，日志 runs/final.log，检查点 runs/final/{6,base,24,cold,warm,wall,sgs}/latest.h5。预计 3 分钟，40MB。下一步 python3 python/diagnose.py runs/final/24。
M5 scripts/mpi.sh runs/mpi-final 与基础 sanitizer 再测成功，reports/mpi-final.log、reports/sanitizer.log。M5 scripts/bench.py runs/perf-final 退出 0，reports/times.csv。M3 cases/basic/air/ion.yaml 与 profiles.py 合成测线读回成功，runs/ion-final。M4 旧版失败证据与最终测试分类见 reports/。实验阈值未冻结。未启动服务器任务或外部自动唤起。
M4 最终版 bash scripts/study.sh 退出 0，runs/final.log，七案均通过离线调试阈值。python3 scripts/report.py runs/final reports 退出 0，reports/sphere.csv、sphere.png、implicit.json。显隐式 U 相对范数差 2.4013e-12。无需重复启动。下一步独立包验证，PID runs/package.pid，日志 runs/package.log，目录 runs/unpacked，命令 bash scripts/verify.sh release -DAIR_PROBE=ON -DREACTOR=ON -DDISTRIBUTED=ON。代码验收仍有缺项，未完成清单见 tasks.json。
独立包 runs/hyperflow-source.tar.gz 校验通过，SHA-256 35a64069a45584647257bec0db12c609526e7edaaa6e3efe0ea2e59c6369b81d。解压后源码摘要一致、从零构建、完整 CTest 4/4、Air-11 30 步退出 0，见 runs/package.log。所有本地进程结束。后续优先近壁网格独立加密与实验数据审计；不得将现有结果当作热流或 ne 实验验收。
M4 分向加密 bash scripts/directional.sh，PID 2，runs/directional.log，runs/directional/{24x16,12x32}/latest.h5。下一步核查 diagnostic.json。
Release ctest --test-dir build-release --output-on-failure 退出 0，4/4，runs/directional-ctest.log。24x16 完成，诊断通过，12x32 运行中。
M4 bash scripts/directional.sh 退出 0，两案 12000 步通过调试阈值。source scripts/env.sh 后 python3 scripts/contours.py 退出 0，reports/forebody.png、directional.csv、directional.sha256。下一步近壁拉伸、轴线热流同角比较。
M4 build-release 编译成功。PID 2，runs/refine/{a,b,c,d}.log，各目录 result/latest.h5，下一步检查 diagnostic.json。a/b 16x16 100um 一二阶，c 16x16 均匀二阶，d 24x24 75um 二阶。
M4 CTest 4/4 退出 0，runs/refine/ctest.log，熵波、Sod 和 Couette 见 runs/refine/tests.log。PID 2 追加 e 16x16 50um 二阶，runs/refine/e.log 和 e/result/latest.h5。
M4 a、b、c、e 完成并通过调试阈值。新版 CTest 4/4，pytest 61，runs/refine/ctest2.log。d 仍在计算。
M4 五案完成，复现命令 reports/NONAKA.md，版本 reports/refine.sha256。python3 scripts/nonaka.py 退出 0，reports/nonaka.png、refine.csv、nonaka-points.csv。五案均通过调试判据，实验图仅初步核对。下一步固定激波带、加密近壁并核查轴线热流。
M4 开放本地大网格，PID 2，runs/dense/NxM.log，检查点 NxM/result/latest.h5。先检查计时和稳定性。
补齐固定周向/径向对照，PID 2，24x24、24x48、48x24，日志与检查点同 runs/dense 约定。复现命令见 scripts/dense.sh。
M4 192x192 100步计时62.6637s，仅短测。24x24 CFL 0.85 基准完成。后续 python3 scripts/dense_report.py runs/dense。
48x24 CFL 0.85 退步1373次，模式能量残差未过。PID 2 重跑 48x24-low，CFL 0.45 17000 步，runs/dense/48x24-low.log 和 48x24-low/result/latest.h5。
M4 CTest 4/4、24x24、24x48、48x48 与 48x24-low 已通过。96x96 和 192x192 场文件通过 VTU 读回，仅计时；48x96 在运行。
M4 本轮结束。python3 scripts/dense_report.py runs/dense 退出 0，reports/dense.csv、dense.png、dense.sha256、VALIDATION.md。八案五个稳态通过，最大稳态 48x96，192x192 仅短测。下一步固定周向96做径向收敛和轴线核查。
RAM-C II 三高度及网格对照完成，见 reports/RAMC.md。Release CTest 4/4、pytest 64 项。实验读图和网格收敛尚未验收。

2026-12-26 Git 导入 1b73625。当前里程碑与后续任务见 [PROGRESS.md](PROGRESS.md)。在仓库根目录下执行 source scripts/env.sh && cmake --build build-release -j2 && ctest --test-dir build-release --output-on-failure 退出 0，4/4，含 70 项 pytest，见 build-release/Testing/Temporary/LastTest.log。工作区 tests/diffusion.cpp 有未提交改动。用 git show 1b73625:solver/tests/diffusion.cpp 提取旧测试，按 build-release/CMakeFiles/diffusion_check.dir/flags.make 编译并链接同一 src/ambipolar.cpp.o，退出 5。下一步核对质量补偿后的符号预期并在干净提交重测。

2026-12-27 Air-5 并行开发。Release CTest 4/4，pytest 93。定比热及 Air-5 默认稳态 LU-SGS，加入可选 CFL 渐增、回退和稳态停止。MPI 1/2/4 进程与重分区检查及运行命令见 reports/MPI_AIR5.md。隐式对照见 reports/STEADY.md。Lobb、HEG、单锥原始目录 runs/lobb、runs/heg、runs/cone-1，复查 runs/check5。双锥 runs/dc/{a,b,frozen12,axial}，四进程沿壁加密 9000 步退出 0，未达残差阈值。数值对照见 reports/AIR5.md 和 reports/doublecone/README.md。Air-11 暂缓。

2026-12-27 续。修正 Air-5 非正交壁面梯度和中性扩散通量限制。Release CTest 5/5，含 pytest 99 项，MPI 复查 runs/flux-mpi.log 和 runs/flux-steady.log 通过。详细平衡、非平衡生成率及网格试验说明见 reports/AIR5_NUMERICS.md。HEG III 三档首层通过，热流未达网格无关。独立钝锥见 reports/CHEN_CONE.md。双锥四进程 runs/final-dc 使用新算子从头计算。首批三案汇总后因运行时更新脚本导致外层 bash 退出 2，已检查输入和日志并独立运行联合加密，统一由 report 模式重建。
四网格 report 模式退出 0，见 reports/doublecone/final/summary.csv，前三组通过，联合加密未通过。所有本轮算例已结束。

2026-12-27 求解器整体迁至仓库根目录，保留已有工作区修改、构建目录及 runs 数据。五个构建目录均重新配置。根目录执行 source scripts/env.sh && cmake --build build-release -j3 && ctest --test-dir build-release --output-on-failure，退出 0，5/5 通过。日志见 build-release/Testing/Temporary/LastTest.log。

2026-12-27 文档整理（M0–M5）。根目录缺少 PROGRESS.md，依据 tasks.json、历史里程碑、迁移后 Release 日志和算例报告重建阶段表，分列程序功能与算例验证。AGENTS.md 增加开发日志维护规则。本次仅复核已有记录，未重跑求解器。下一步优先定位双锥联合加密的高残差区域，见 [进度与验收条件](PROGRESS.md)。


## 2026-12-27 M4 工程算例清理

按要求仅保留 Nonaka，删除其他工程输入、专用脚本、结果和报告。历史条目中的旧路径已失效。Air-11 线程一致性改用合成压力跳变，原工程启动测试随算例移除。未改求解器，空气模块待恢复依赖后复测。

### M2 / M4 剖面复查

710cd7b 加既有根目录迁移。初次系统 Python 缺 h5py，退出 1，原 Release 缺 libmutation++.so。改用 ~/venvs/pyfr/bin/python，PYTHONPATH=$PWD/python:/usr/lib/python3/dist-packages。按 reports/SOD.md 的 cmake、求解与绘图命令执行，均退出 0。构建日志 /tmp/sodbuild.log，求解日志 /tmp/hfsod.log，原始结果 runs/sod-view。222 步到 0.2 s，密度 L1 0.00279650，守恒检查通过。复用 runs/refine/{b,d}/result 的近轴数据，五组分和逐点误差小于 1e-12，见 reports/nonaka-profiles.png。未复算反应流，无独立驻点线温度或组分参考。未运行 pytest 全套。

## 2026-12-27 M1 / M2 / M4 算例归档

基于 8468bc3 和既有根目录迁移。将 reports 并入 cases，按算例保存报告、输入、参考与精简输出。原始计算和独立 worktree 留在 runs。删除主工作区重复的 build、build-implicit-dev 和 build-mpi-dev，保留预设 build-release、build-sanitize 以及无 Mutation++ 依赖的 build-sod。Nonaka d 的旧 input.h5 中 params[7] 为 0，归档 YAML 显式指定 explicit 以保持旧推进方式。未调整模型、容差和验收状态。

使用 ~/venvs/pyfr/bin/python，PYTHONPATH=$PWD/python:/usr/lib/python3/dist-packages，FLOW=$PWD/build-sod/flow，OMP_NUM_THREADS=1。以下命令均退出 0，求解记录见 runs/archive-check 各子目录 history.csv。

```bash
cmake --build build-sod --target flow -j2
python python/hf.py solve -o runs/archive-check/two
python python/hf.py solve cases/basic/cube/case.yaml -o runs/archive-check/cube
python python/hf.py solve cases/verification/sod/case.yaml -o runs/archive-check/sod
```

均匀流各 10 步保持初始守恒量，Sod 222 步到 0.2 s，密度 L1 0.00279650。隔离副本 /tmp/hf-case-test-NWyy 执行 python scripts/case_profiles.py sod、python scripts/case_profiles.py nonaka、python scripts/nonaka.py，首条传入主工作区 runs/archive-check/sod 的绝对路径。均退出 0。Sod 逐点、Nonaka 激波与网格汇总和原表一致。Air-11 旧测线来自 runs/ion-final，已核对网格哈希与配置。未复算空气算例，当前缺 libmutation++.so 和外部速率数据。未运行全套 pytest。

用 python3 的 runpy.run_path 直接执行 tests/test_case_archive.py 三项检查，均通过。python3 -m compileall -q tests scripts python、scripts 下各 shell 脚本的 bash -n 均退出 0。隔离副本运行 bash scripts/package.sh，解包后 sha256sum -c source.sha256 退出 0，92 项通过，日志 /tmp/hf-case-test-NWyy/package-check.log。

## 2026-12-27 M2 / M4 Nonaka 隐式二阶复算

基于 b3512f5 加已有根目录迁移工作区。原 b、d 分别命名为 grid16x16-wall100um、grid24x24-wall75um。原始实验读图表保留。清除主工作区旧 Nonaka 图表和历史网格研究输出，本轮未从旧结果续算。独立分支及 Git 历史不重写。

脚本首次下载在沙箱内连接失败，git 128、curl 7。外部运行 EIGEN_SOURCE=$HOME/software/src/eigen-3.4.0 JOBS=4 bash scripts/mutation.sh runs/nonaka-deps 构建固定版本 4026765，安装成功。bash scripts/get_rates.sh runs/nonaka-rates 下载成功，系统 Python 缺 h5py 导致校验退出 1。使用 ~/venvs/pyfr/bin/python、PYTHONPATH=$PWD/python:/usr/lib/python3/dist-packages 单独调用 park.load(5)、park.load(11)，两份哈希通过。pytest 在 /tmp/hf-bdf-testlib，单进程单线程，构建命令见算例 README，最终 cmake --build build-nonaka --target flow -j2 返回 0，见 runs/nonaka-implicit/build.log。

旧 LU-SGS 为稳态伪时间，新增固定步长 BDF2、后向 Euler 启动及逐步缺陷记录。直接从来流开始，runs/bdf-test1、2 在首步 400 次修正后未收敛；test6 痕量分密度失败。分别用 python /tmp/hfsteady.py 进行 CFL 2、0.7、0.35 启动试验，前两组残差振荡，0.35 达到调试判据。对应 runs/nonaka-start*、nonaka-warm*、nonaka-safe*。初次两网格物理推进 runs/nonaka-bdf2 均因来流区域近零分密度失败，退出 1。改为限制整个单元修正，保留物理残差和停止条件。16×16 初始化 4200 步后物理推进完成，但最大归一化残差 1.195e-6 高于 1e-6，记录在 runs/nonaka-implicit/check4200。增加到 4600 步重新从头运行。以相同初值和终止时间将 250 步改为 500 步做时间敏感性检查，见 runs/nonaka-implicit/time-check。

最终复算采用 build-nonaka/flow，OMP_NUM_THREADS=1，分别运行 python python/hf.py solve cases/engineering/nonaka/<grid>/case.yaml -o runs/nonaka-implicit/<grid>，grid 为 grid16x16-wall100um、grid24x24-wall75um。两案均退出 0，日志为输出目录同名 .log。共 4850、6750 步（含初始化），内核计时分别 64.908、195.146 s，非同网格性能对照。每案 python python/stagnation.py 和 python python/diagnose.py 传入输出目录，随后 python scripts/nonaka.py runs/nonaka-implicit，均返回 0。两案最大归一化空间残差 3.25e-7、1.93e-7，17 点 Δ/R 平均绝对偏差 0.01187、0.01038。峰值热流仍差 23.7%。归档见 cases/engineering/nonaka/results，物理步检查点仅供后处理，若中断须在新目录从头运行。

针对最终构建，python -m pytest -qs tests/test_bdf2.py tests/test_steady.py tests/test_flow.py::test_sod 通过 19 项。python -m pytest -q -rs tests 通过 89 项，跳过 1 项（未启用 REACTOR）。ctest --test-dir build-nonaka --output-on-failure 通过 4/4。日志在 runs/nonaka-implicit 下的 targeted.log、full.log 和 ctest.log。未启用 MPI。结果对应已存在的根目录迁移工作区及本次改动，不能视为干净提交的独立回归。

## 2026-12-27 M2/M4 Nonaka 重新建案、稳态推进与 CFL

在 b3512f5 和现有未提交的根目录迁移、BDF2 工作区上开发。上节的双网格报告已撤下，不再作为 M4 验收依据。旧目录移出案例树，未读入任何旧场。从 python/sphere.py 重新生成 48、72、96、144 平方网格，首层 1800/n μm。Poppler 提取 2024-07-03 教程第 23 页图 8、9，参考表与脚本见[报告](cases/engineering/nonaka/README.md)。

原 build-release 指向仓库根目录，依赖已丢失。下载初次沙箱 curl 7，恢复锁定的 Mutation++ 40267651 源码后使用系统 Eigen3 替代其 FetchContent，在 /tmp/mpp-build 编译安装到 /tmp/hf-lib，退出 0。scripts/get_rates.sh 下载的 Air-5 表通过 python/park.py 摘要校验。h5py 3.11.0 临时安装于 /tmp/npy。source /tmp/ne 加载 scripts/env.sh，设 FLOW=$PWD/build-nc/flow、PYTHONPATH 另含 /tmp/npy 和 /tmp/hf-bdf-testlib。cmake -S . -B build-nc -DCMAKE_BUILD_TYPE=Release -DAIR_PROBE=ON -DDISTRIBUTED=ON 和 cmake --build build-nc -j2 成功，日志 /tmp/nc-build、/tmp/nc-all，后续增量构建 /tmp/nc-build2 至 /tmp/nc-build5、/tmp/nc-mpi-build。未启用 REACTOR。

bash scripts/nonaka.sh runs/nc-probe --cfl 1 5 20 --steps 800 先复现高 CFL 失稳。加入独立起始 CFL、自适应回退恢复、痕量负预测计数及冻结声速输出。按报告命令逐目标单独运行 runs/nc-scan/{f目标,a目标}，各案单线程。固定 2、5、10、20、50、100 退出 1，源项扰动状态反演失败，之前已多次减半。固定 1 与自适应 5、20、100 退出 0，2000 步未稳态。python3 scripts/nonaka.py runs/nc-scan 退出 0。对应原始日志在各批次 .log 和各案 solve.log。

新增可选无黏通量邻块 Jacobian，保持旧对照。runs/nc-flux 以 --flux --steps 3000 逐目标从头运行，固定 1、2、5、10、20、50、100、200、500 及自适应 5、100。50、100 所在会话退出 143，无正常终态。部分大 CFL 收支小而模式能残差振荡。追加 runs/nc-damped（--flux --relax 0.25/0.4/0.55 --steps 4500 --cfl 100）、runs/nc-mode（--flux --mode --steps 3500 --cfl 20/100）及 runs/nc-upper（--flux --mode --relax 0.4 --steps 4200 --cfl 1000/2000/5000/10000）。runs/nc-grid 按 --grid 72/96/144 --flux --steps 50000 --cfl 10 测试跨网格表现。每 200 步写 latest.h5 和 previous.h5。恢复方法见报告。每批次含每案独立输入、监视器、退出码和计时，不以短程最大值推断稳定上限。

首次 CTest 在生成新报告前因两处旧链接失败。修订后 ctest --test-dir build-nc --output-on-failure 4/4 通过（runs/nc-ctest2.log），python3 -m pytest -q -rs tests 102 通过、1 项 REACTOR 跳过（runs/nc-pytest.log）。沙箱内 HYDU_sock_listen 失败，外部 python3 tests/mpi_nonaka.py runs/nc-mode-mpi 及 python3 tests/mpi_steady.py runs/nc-mpi3 均退出 0，日志同名 .log。2 进程新选项重启结果与连续运行逐项相同，标准反应通道 1、2、4 进程通过原比较。

### 2026-12-27 M4 冷区局部 CFL 与末段收尾

固定 20 的第 3000 步收支误差 6.81e-8，但振动能归一化残差约 8.43e-3。CFL 1 的振动能残差持续下降。基于该证据在 runs/nc-base 重新测试 --flux --cfl 0.5/1 --steps 14000，runs/nc-cold 使用 --flux --mode --cold 0.25/0.5/0.8 --cfl 100 --ramp 250 --steps 6000，runs/nc-finish 使用 --flux --cfl 10/100/500/10000 --finish 1250 1 --steps 6000。每个目标独立从均匀来流开始。局部 CFL 按模式比热缩放，另保留不限制局部 CFL 的全局收尾阶段作为独立对照。首次 3000 步试验统计见案例结果 flux-summary.csv。

cmake --build build-nc --target flow 及 flow_mpi 分别增量编译，见 /tmp/nc-build6、/tmp/nc-build7、/tmp/nc-mpi6、/tmp/nc-mpi7。ctest --test-dir build-nc --output-on-failure 4/4（runs/nc-ctest4.log）；python3 -m pytest -q -rs tests 108 通过，REACTOR 跳过 1（runs/nc-pytest4.log）。python3 tests/mpi_nonaka.py runs/nc-phase-mpi 及 python3 tests/mpi_steady.py runs/nc-phase-main 退出 0，日志同名 .log。双进程重启差值为零，标准通道 1/2/4 进程对比通过。新功能均为显式选项，未放宽验收判据。

### 2026-12-27 M4 阶段切换回归和局部控制失败

build-nc 增量构建见 /tmp/nc-build7 和 /tmp/nc-mpi7。相同 CTest 和 pytest 命令在 runs/nc-ctest4.log、runs/nc-pytest4.log 记录 4/4、108 通过和 1 项 REACTOR 跳过。python3 tests/mpi_nonaka.py runs/nc-phase-mpi 和 python3 tests/mpi_steady.py runs/nc-phase-main 退出 0，日志同名。runs/nc-cold/f.25 和 f.8 退出 1，局部 Tv 降至反演下界 100 K，源项扰动不能恢复状态。保留诊断，未放宽温度边界。runs/nc-upper 已达 CFL 10000，仍须检查全部残差。阶段命令和检查点见前节。初次暂存被沙箱的只读 Git 索引阻止，切换至获准的索引操作。仅纳入涉及本次修改的文件，根目录构建仍依赖先前迁移工作区。

## 2026-12-28 M4 / M5 Nonaka 来流整球

99c1737 加未提交根目录迁移及稳态改动，未修改求解器。runs/full-sphere/ 保存 source.tar.gz、source.sha256 和 build.log。source scripts/env.sh，PYTHONPATH 追加 /tmp/npy（初次缺 h5py），FLOW 指向 build-release/flow。cmake --build build-release -j4 --target flow_mpi flow partition 退出 0。先运行 python3 cases/engineering/full-sphere/generate.py，再用 hf.prepare 和 distributed.split 准备 8 分区。沙箱内 MPICH 监听失败退出 255，沙箱外在 runs/full-sphere/mesh 执行 /usr/bin/time -o timing.txt -f '%e real %U user %S sys' mpirun -np 8 ../../../build-release/flow_mpi input.h5 >solver.log 2>&1 退出 0。迭代计时最大 206.995 s，外层 196.00 s 异常偏短，需复测。

python3 cases/engineering/full-sphere/post.py runs/full-sphere/mesh 退出 0，见该目录 post.log、field.pvtu、latest.h5 和[报告](cases/engineering/full-sphere/README.md)。每 200 步检查点，4000 步达到上限，NO 残差 2.37e-4。后续可仅增加 steps 后用 python3 python/hf.py resume 新配置 --source runs/full-sphere/mesh -o 新目录 --ranks 8 续算，收敛窗口重置。需检查网格与出口位置。M4、M5 状态不变。重复生成输入校验一致，脚本语法检查通过。环境无 pytest，runpy 直接执行 tests/test_case_archive.py 三项均通过。未跑完整回归。

## 2026-12-28 M4 / M5 更正为全周三维整球

上一轮为轴对称。本次用 44ccba2 加原有迁移及稳态工作区改动，校验 Release 二进制和源码与上一轮一致，未改求解器。source scripts/env.sh，PYTHONPATH 追加 /tmp/npy，FLOW 指向 build-release/flow，OMP_NUM_THREADS 和 OPENBLAS_NUM_THREADS 均为 1。d=cases/engineering/sphere3d，r=runs/nonaka-sphere3d/main，依次执行 python3 $d/generate.py、python3 $d/prepare.py $r、python3 $d/solve.py $r、python3 $d/post.py $r，均退出 0。源码快照和校验值见 runs/nonaka-sphere3d/source.tar.gz 和 source.sha256。

8 个 MPI 进程总耗时 431.397 s，1600 步达到上限。见运行目录 solver.log、timing.txt、post.log 和[算例报告](cases/engineering/sphere3d/README.md)。首次 VTK 默认追加格式的球面和分区文件回读 XML 失败，改为本算例内联二进制输出。回读 field.vtu 和 field.pvtu 各 24576 单元，按单元号核对 U、T、Tv、压力完全一致，body.vtp 的 768 个热流值与 CSV 一致。重复生成输入哈希一致。每 200 步检查点，增加 steps 后可用 python3 python/hf.py resume 新配置 --source runs/nonaka-sphere3d/main -o 新目录 --ranks 8 续算，窗口重置。质量不平衡和方程残差超限，需继续迭代和检查网格敏感性。M4/M5 状态不变。

## 2026-12-28 M1 / M4 / M5 星舰 70 km 三维 Air-5

基于 42f3df9 加原有根目录迁移等工作区改动。输出均在 runs/star70-01 下，见 workspace.txt、source.sha256。原始 External90.msh.h5 的远场面 11166/11166、船体面 3633/5169 未通过原有共面判据。增加可选 CFF 多面体路径。第一次转换遇到面 2011660 的凹角，见 mesh.log，改用带符号投影积分。全网格中仅一个三角形投影为负，其带符号面积与对应面矢量模之比 −0.000943。补查边拓扑后重跑 python3 python/hf.py check cases/engineering/starShip/70km-aoa60-air5/case.yaml -o runs/star70-01/checked 退出 0，见 checked.log。核对 checked、main、server-stage 的几何数组和输入摘要相同。

本地 source scripts/env.sh 后 PYTHONPATH 前置 /tmp/npy 和 /tmp/hf-bdf-testlib，OMP_NUM_THREADS=1。用 python3 python/hf.py mesh 和 distributed.split 生成 16 分区，在 pilot、start、main 内执行 mpirun -np 16 ../../../build-release/flow_mpi input.h5。沙箱内 HYDU_sock_listen 被拒，改在外部执行。pilot 10 步、约 57 s，8 次整步重试，接近平动反演上界。cmake --build build-release -j2 --target flow_mpi flow 退出 0，见 build2.log。start 使用扩大平动反演区间及一阶启动开关，10 步约 50 s，无整步重试，两次均退出 0。输入分别见 pilot.yaml 和 start.yaml。main 从均匀来流启动，按用户要求准备第 200 步结束并移交服务器。现场见 main/timing.log、main/mpi.log、main/rank*/history.csv。

python3 -m pytest -q tests/test_cff_poly.py tests/test_steady.py tests/test_flow.py 31 项通过，python3 tests/mpi_air5.py runs/star70-01/mpi-regression 退出 0，见 tests.log 和 regression.log。CVODE 缺失，下载 Ubuntu libsundials-cvode6 到 deps 并临时使用其动态库。ctest --test-dir build-release --output-on-failure 首轮因缺星舰报告失败，补齐后 5/5 通过，含 pytest 110 项，见 ctest.log、ctest2.log。工作区存在其他未提交改动，未以干净 Git 提交复现。M4 与 M5 验收状态不变。

## 2026-12-28 M4 / M5 星舰第 200 步移交

按用户要求在第 200 步日志刷出时通知 rank0 正常停止，16 进程在写完当前检查点后退出 0，未执行第 201 步。求解器对应 f6b9c93 和既有工作区差异。见 runs/star70-01/main 的 mpi.log、timing.log、latest.h5、report.log、snapshots.log，归并和绘图退出 0。进程计时约 1030 s，日期戳约 954 s，不作为扩展性数据。报告补充热流幂色标并重绘，详见[星舰报告](cases/engineering/starShip/README.md)。

从工作区打包本次所需源码，独立配置 Release，AIR_PROBE、DISTRIBUTED 打开，REACTOR 关闭，构建 flow、flow_mpi、partition 退出 0，见 runs/star70-01/bundle-build.log。包内 python3 cases/engineering/starShip/server.py ../redistribute --source checkpoint-200 --ranks 32 --stop 400 --prepare-only 成功。runs/star70-01/verify_handoff.py 验证 16 份结果和 32 份续算输入，退出 0，见 handoff.log。检查点有限且组分非负，末步局部修正回退 61596 单元，质量及总能量残差在本段峰值。未收敛，服务器二阶切换待验证。恢复命令见[部署说明](cases/engineering/starShip/SERVER.md)。本机任务已结束。

服务器移交包 runs/star70-01/HyperFlow-StarShip-70km-60deg-step200.tar.gz 已解压复核，57 项 SHA-256 均通过，见 archive-check.log。重绘后 python3 -m pytest -q tests/test_case_archive.py 通过 3 项。

## 2026-12-28 M1/M5 全域可视化和多步输出

基于 cd34a78 加工作区原有根目录迁移、测试与稳态改动。取消汇合后再次拆分的 PVTU 路径，用独立 output_interval 暂存并逐步转换体场与壁面。HDF5 保留守恒量，按已接受状态额外计算启用的输运系数。见[字段说明](docs/model.md#可视化输出)。任务清单 M1/M5 保持 partial。

- source scripts/env.sh 后追加 PYTHONPATH=/tmp/npy:/tmp/hf-bdf-testlib:$PYTHONPATH，默认 FLOW 指向 build-release/flow。首次缺 pytest、h5py，补路径后 python3 -m pytest -q tests/test_flow.py tests/test_air.py 退出 0，38 通过。cmake --build build-release -j2 因缺 cvode/cvode.h 退出 2，日志 /tmp/hf-visual-build.log。cmake --build build-release --target flow flow_mpi -j2 退出 0，日志 /tmp/hf-vis-release-flow.log。
- cmake --build build-nc -j2 和 ctest --test-dir build-nc --output-on-failure 均退出 0，4/4 通过，pytest 109 通过，REACTOR 未启用跳过 1。日志 /tmp/hf-vis-nc-build.log、/tmp/hf-vis-ctest.log 和 build-nc/Testing/Temporary/LastTest.log。
- 首次 MPI 受沙箱套接字限制，启动器退出 255，测试脚本退出 1。沙箱外 FLOW=$PWD/build-nc/flow python3 tests/mpi_visualization.py runs/vis-global-final 退出 0。Air-5 双温轴对称 24×8，1 和 2 进程，第 2、4、6 步每帧 26 个体场和 14 个壁面数组逐值相同，见 runs/vis-global-final/2/report/README.md。
- 复制 runs/star70-01/main 的全域 input.h5、latest.h5、wall.csv、history.csv、monitor.csv 至新目录。python3 python/hf.py post -o runs/vis-star200 及 VTK 读回退出 0，日志 /tmp/hf-vis-star.log，索引 runs/vis-star200/report/README.md。第 200 步 547036 个单元编号和速度、5169 个壁面热流逐值一致。原 16 进程旧检查点缺输运系数。未重跑星舰或重新判定收敛，下一步测量更大网格汇合内存和临时磁盘开销。

## 2026-12-28 M4/M5 · refactor: organize build and applications

P1 分离 apps、cmake 和测试注册。e893bdf 的 AIR_PROBE + MPI 基线 CTest 3/4，pytest 108 通过、1 跳过、1 失败，见 runs/base.log。采用原工作区已有的两份 checks 索引修正过期链接，pytest tests/test_case_archive.py 3/3。cmake --build build-p1 -j3 成功。

## 2026-12-28 M4/M5 · refactor: extract core infrastructure and finite-volume primitives

P2 拆分网格、面通量、重构、并行通信和输出，入口仅调用 run。补齐 runs/sun 内 SUNDIALS 6.4.1，cmake --build build-full -j5 退出 0，见 runs/p2.log。

## 2026-12-28 M4/M5 · refactor: separate air physics and equation coupling

P3 独立热力学、反应与扩散，拆分 AirFlow。cmake --build build-full -j6 与 ctest --test-dir build-full --output-on-failure 退出 0，5/5，见 runs/p3.log。

## 2026-12-28 M4/M5 · refactor: modularize flow solver

P4 分离空间残差、边界、推进、CFL 与物理时间层。cmake --build build-full -j6 与 CTest 5/5 通过，见 runs/p4.log。

## 2026-12-28 M4/M5 · refactor: organize Python package and test suites

P5 提取 hyperflow 包，保留旧入口，分层测试。build-full CTest 5/5，MPI 启动在沙箱受限后外部复跑通过，见 runs/p5.log、runs/mpi2.log。

## 2026-12-28 M4/M5 · 目录重构的验证环境与复现路径

以下路径相对独立工作区 runs/wt-layout。原主工作区的 AGENTS、历史文档删除、Nonaka YAML 和结果保留。原有比较脚本和 checks 索引补入 8b7227a，合并后迁移。未修改 M4、M5 判据或物理验收状态。

- 使用 source scripts/env.sh，PYTHONPATH 前置 /tmp/npy:/tmp/hf-bdf-testlib，OMP_NUM_THREADS=1。旧 /tmp/hfsun 缺失。沙箱 apt-get download 因 socket 受限失败，外部下载 Ubuntu SUNDIALS 6.4.1 的 dev、cvode6、nvecserial6、sunlinsol3、sunmatrix4 包，dpkg-deb -x 解到 runs/sun，见 runs/sun/fetch.log。CMAKE_PREFIX_PATH 前置 $PWD/runs/sun/usr，LD_LIBRARY_PATH 前置其 lib/x86_64-linux-gnu。
- e893bdf 使用 cmake -S . -B build-base -DCMAKE_BUILD_TYPE=Release -DAIR_PROBE=ON -DDISTRIBUTED=ON，构建成功，首次 CTest 因文档链接失败，修正后用 FLOW=$PWD/build-base/flow python3 -m pytest -q tests --basetemp=runs/old，退出 0，109 通过，未启用反应器跳过 1。build-full 另加 -DREACTOR=ON。fc01578 替换 FLOW 和 basetemp 为 build-full 与 runs/new 复跑，110 通过。python3 runs/compare.py 见 runs/compare.log。
- bash scripts/mpi.sh runs/mpi-check 在沙箱内 HYDU_sock_listen 失败，退出 1。外部重新设置 FLOW=$PWD/build-full/flow，换新目录 mpi-check2 后复跑，再执行 python3 tests/mpi/ 下的 mpi_air5.py、mpi_nonaka.py、mpi_visualization.py，输出依次为 runs/mpi-air、runs/mpi-nonaka、runs/mpi-viz，退出 0，见 runs/mpi2.log。迁移后 bash scripts/hpc/mpi.sh runs/mpi-final 与 python3 tests/mpi/mpi_steady.py runs/mpi-steady 退出 0，见 runs/mpi-final.log。
- bash scripts/verify.sh sanitize 首次因 LSan ptrace 失败，CTest 退出 8，见 runs/sanitize.log。外部同命令退出 0，见 runs/sanitize2.log。未关闭泄漏检查。python3 runs/headers.py 使用完整 MPI 编译标志逐头文件执行 c++ -fsyntax-only，23 个头文件通过，见 runs/headers.log。
- bash scripts/package.sh 后在 runs/unpacked 解包，sha256sum -c source.sha256 核对 180 项，bash scripts/verify.sh release 退出 0，见 runs/hash.log、runs/pack.log。

## 2026-12-28 M4/M5 · refactor: organize case workflows, packaging and architecture guides

P6 按用途迁移脚本并保留兼容入口，新增架构文档、导入与路径回归。完整构建 5/5，基础 Release 和 Sanitize 各 3/3，见 runs/final.log、runs/sanitize-final.log。

## 2026-12-28 M4/M5 · 模块重构最终对照

7ab627a 的完整与基础 Release 运行 ctest --test-dir build-full --output-on-failure 及相应 build-release 命令，退出 0，分别 5/5、3/3，见 runs/final.log。沙箱外 ctest --test-dir build-sanitize --output-on-failure 退出 0，3/3，见 runs/sanitize-final.log。pytest 总量比 P4 增加 3 项导入、外部目录 CLI 和脚本链接回归，未放宽检查。

独立工作区取原主工作区 grid48 输入及网格复制至 runs/steady48，原 YAML SHA256 为 9b4951aecb1ed8a5376c53d493cac73b3197be81919478d0d62362dc4117d63b。分别设置 FLOW=$PWD/build-base/flow 和 $PWD/build-full/flow，单线程同时运行 python3 python/hf.py solve runs/steady48/case.yaml -o runs/steady48/<版>，随后 python3 python/stagnation.py 和 python3 python/diagnose.py 传入各自结果目录，版名为 base、full。两版均于 2218 步自动停止，退出 0，见 runs/steady48/{base,full}.log。python3 runs/steady-check.py 对比全部检查点字段和 CSV、JSON，退出 0，见 runs/steady48/compare.log。两次并发计时不用于性能结论。对照及限制见[报告](cases/checks/regression/README.md)。核对 tasks.json，M4、M5 阶段依赖与状态不变。

### 2026-12-28 M2/M4/M5 停机控制、输出一致性和 MPI 等待

基于 00cbee5，保留工作区已有 Nonaka、根文档等未提交修改。原 grid96 启动因 h5py 缺失中止，后改用已有三维整球 HDF5。资料与候选算法见 docs/model.md，本轮没有修改限制器、壁面离散或化学源项公式。新稳态输入默认残差 1e-4，旧 HDF5 沿用 1e-6。两单元静止接触间断分别设 1e-3 和 1e-7，在 37 和 92 步停止。修正壁面输出后 test_conduction 曾失败，旧测试取初始热流 8，实际更新后约 7.999997。改用检查点压力和温度独立核算，显式能量平衡用 monitor 的推进通量，未放宽容差。

本地 source runs/control-1228/env.sh，FLOW 指向 build-release/flow，OMP_NUM_THREADS=1，PYTHONPATH 增加 /tmp/npy、/tmp/hftest1228。初次完整构建缺 /tmp/hfsun 退出 2，恢复 Ubuntu SUNDIALS 6.4.1 软件包后 cmake --build build-release -j2、ctest --test-dir build-release --output-on-failure、python3 -m pytest -q tests 退出 0，5/5 和 122 项通过，见 runs/control-1228/final{build,ctest,pytest}.log。沙箱内 MPICH 创建套接字失败退出 255，沙箱外依次运行 python3 tests/mpi/$t.py runs/control-1228/retest-$t（t 为 mpi_visualization、mpi_air5、mpi_steady），均退出 0，日志同路径加 .log。新增逐面压力断言后用 wall-sync 目录再跑 mpi_visualization，退出 0。

三轮交换与本地计算重叠，初版 bash runs/control-1228/bench.sh 对照无稳定提速，进一步复用每个单元 LU 存储并统计等待。最终版固定分区 mpirun -np 1、4、8 的命令与数据见[短测](cases/checks/mpi/README.md)，均退出 0。runs/control-1228 下 times、finaltimes、old-*、final-* 保留各次结果，python3 check.py 退出 0，见 compare.log。tasks.json 依赖、验收阶段未变化。后续分解源项、物性和归约开销，另行验证边界模板和反应导数。

### 2026-12-28 M3/M4/M5 Air-5 双温解析化学 Jacobian

基于 c786d33，保留现有未提交 Nonaka 算例及根文档改动。仅对稳态 Park93-GDTk Air-5 双温开放 chemistry_jacobian=analytic，保留 finite-difference 基线。初版直接用连续热容与 Gibbs–Helmholtz 关系，逐列测试首项误差 1.61e-4，退出 1。核对本地 Mutation++ 的 RrhoDB.cpp、MillikanWhite.cpp 和 OmegaVT.cpp，改用分段插值实际导数和相同弛豫参数。零浓度二阶单侧差分取总密度的 1e-5 时截断误差 1.29e-5，退出 1。将该扰动减至 1e-6 后误差 1.29e-7，保持判定阈值不变。另加 300 K 冷态和氮氧守恒检查。日志均在 runs/analytic-1228/，见 unit.log、unit2.log、unit4.log。

source runs/control-1228/env.sh 后 FLOW=$PWD/build-release/flow、OMP_NUM_THREADS=1。cmake --build build-release -j2、ctest --test-dir build-release --output-on-failure、python3 -m pytest -q tests 均退出 0，5/5 与 125 项通过，无跳过，见 finalbuild.log、ctest.log、pytest.log。python3 scripts/benchmark/park_jacobian.py runs/analytic-1228/steady、沙箱外 python3 runs/analytic-1228/sphere.py 与 python3 runs/analytic-1228/compare.py 均退出 0，见 steady.log、sphere.log、compare.log。compare.log 的通道为初次单轮，正式三轮采用 steady.log。结果及命令见[报告](cases/checks/performance/README.md#解析化学-jacobian)。核对 tasks.json，未改变阶段和依赖。下一步验证三维收敛解及痕量回退影响。

### 2026-12-28 M4/M5 工程收敛监控与自动诊断

- 以 4f390ca 工作区开发，保留已有 Nonaka 配置、文档和路线图改写。对照 4dfddb1 及解析导数测试修正路线图。分离方程、收支、目标与数值健康，MPI 在求解后合并。未改变数值更新与停机门槛。tasks.json 阶段依赖与状态不变。
- 根目录 source runs/control-1228/env.sh，FLOW=build-release/flow，OMP_NUM_THREADS=1，启用 AIR_PROBE、反应、MPI。产物均在 runs/engineering-monitor/。cmake --build build-release -j2 退出 0（build2.log）。python3 -m pytest -q tests/integration/test_{steady,park,air,bdf2}.py 初测 76 通过（target.log）。首次 ctest --test-dir build-release --output-on-failure 遇既有路线图相对路径错误，124 通过 1 失败（ctest.log），修正后 5/5（ctest2.log）。新增异常与缺行测试后 python3 -m pytest -q tests 退出 0，127 通过（pytest.log）。
- 令 d=runs/engineering-monitor，输入 full.yaml 按算例报告生成，smoke.yaml 仅将步数改为 30。python3 python/hf.py solve $d/full.yaml -o $d/verified 退出 0，verified.log，末版运行与前一版 full 均在 1523 步停止。python3 python/hf.py post -o $d/verified 更新 Markdown。python3 scripts/plot_monitor.py $d/verified cases/engineering/nonaka/results/monitor48.png 退出 0。结果见[算例](cases/engineering/nonaka/README.md#四类监控复核2026-12-28)。
- python3 python/hf.py solve $d/smoke.yaml -o $d/serial-final 与追加 --ranks 2（另用 mpi-final）均退出 0，同名 .log。初次沙箱 MPI 无法打开 socket（mpi.log，mpirun 255），外部运行通过。逐单元累计与 history 总计相符，2304 个唯一 ID。python3 tests/mpi/mpi_steady.py $d/channel 外部运行退出 0（channel.log），1/2/4 进程 600 步通道热流均 47.3436878624 W。下一步检查三维定位及网格敏感性，未开展实验验收。

### 2026-12-28 · M5 部署与仓库整理

基于 41a8abc，随本次发布同步工作区已有 Nonaka 四套输入、报告、精简数据、开发指南、路线图和旧文档删除。未修改求解器。将 Python 包迁至 .venv，去掉环境脚本中的临时路径，忽略本地环境、缓存、凭据和计算输出。核对 tasks.json，M5 仍为 partial。

- `python3 -m venv .venv`、`.venv/bin/python -m pip install --only-binary=:all: -r requirements.txt`、pip check 通过，安装日志 runs/venv-install.log。
- 激活 .venv 后执行 `cmake -S . -B build-deploy -DCMAKE_BUILD_TYPE=Release && cmake --build build-deploy -j4 && ctest --test-dir build-deploy --output-on-failure`，退出 0，3/3，pytest 77 通过、50 跳过。日志 build-deploy/Testing/Temporary/LastTest.log。执行 `FLOW=$PWD/build-deploy/flow python python/hf.py solve cases/basic/two/case.yaml -o runs/venv-two`，退出 0，运行 10 步。
- 现有完整版先使用 /tmp/hf-mutation/data 和 /tmp/hf-audit，随后将两者复制至 runs/mutation-data 和 runs/rates 并核对两份速率文件哈希。重新执行 `source scripts/setup/env.sh && ctest --test-dir build-release --output-on-failure`，两次退出 0，5/5，pytest 127 通过，14 条警告。日志 runs/venv-full.log、runs/venv-full-local.log。现有 C++ 构建仍引用临时外部库，跨机从零部署与 MPI 算例待验。

### 2026-12-28 · M5 自动部署检查

f8bcda8 推送后 [Actions](https://github.com/Gainti/HyperFlow/actions/runs/52323652283) 失败。原工作流单独维护系统包列表，未使用本地验证的 requirements.txt。改为先创建 .venv、检查依赖，再按 README 加载环境并执行 Release 和 Sanitize。两个任务独立运行以保留失败证据，未改变数值判据。尚未确认上次失败根因，复验以新工作流为准。
