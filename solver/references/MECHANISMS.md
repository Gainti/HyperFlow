# 空气机理审阅

**有公开的 Park 1993 参数文件。** 本地采用可明确追溯到该文的 GDTk 版本。下述各版本单独标识。未将外部源文件或转换后的系数表放入发布目录。

|来源|核对内容|结论|
|---|---|---|
|[GDTk Air-11](https://github.com/gdtk-uq/gdtk/blob/65ea885bc0a24fb8bc962b739329caa87f5dd922/examples/eilmer/2D/fireII/park1993/rr-park-air11-2T.inp) 和 [Air-5](https://github.com/gdtk-uq/gdtk/blob/65ea885bc0a24fb8bc962b739329caa87f5dd922/examples/lmr/3D/cylinder-larc/rm-park-5sp-2T.inp)|Nick Gibbons 移植，源自 Daniel Potter，Kyle Damm 简化为五组分。文件明确引用 Park 1993, JTHT 7(3)。[COPYING](https://github.com/gdtk-uq/gdtk/blob/65ea885bc0a24fb8bc962b739329caa87f5dd922/COPYING) 列 GPL-3.0-or-later。|5 与 21 条活动反应。前五条在中性子集一致。NO 解离按文件勘误和原子效率 20。忽略已注释的辐射复合。|
|[SU2 CSU2TCLib.cpp](https://github.com/su2code/SU2/blob/f2ebfbeda3a0a95a0ea42bb530d495ff732b698c/SU2_CFD/src/fluid/CSU2TCLib.cpp#L508-L580)|LGPL-2.1-or-later，核对 Air-5 碰撞伙伴展开后的 17 行系数和解离温度指数。|NO 解离原子伙伴为 1.1e17 / 5e15 = 22；N₂ 的原子效率为 3e22 / 7e21，GDTk 写为 4.2857。交换反应按反应式对齐。未运行 SU2。|
|[Mutation++](https://github.com/mutationpp/Mutationpp/tree/40267651f7057609f8b1e9fb9de9b0764befc9a1/data/mechanisms)|air5_Park.xml、air11_Park.xml 标有 1993 和 2001。另见[维护者讨论](https://github.com/mutationpp/Mutationpp/issues/141)。|单独提供 mutation-reference。O₂ 解离活化温度为 59360 K，GDTk 为 59500 K。N₂+O 交换温度幂次与活化温度均不同。Air-11 将 N₂ 电子碰撞单列。禁止混填。|
|[Fluent Aero](https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/pdf/Fluent_Workspaces_Users_Guide.pdf#page=113)|公开搜索索引能核对选项名称，未获得逐反应材料导出。|不能确认逐项相同。|
|[hyStrath](https://github.com/hystrath/hyStrath/tree/984e3000a5f8d2e47cee555ec466d58ea9a6315d)|只查目录，发现 MillikanWhitePark 弛豫实现。|未用作速率来源。|

## 实现选择

scripts/get_rates.sh 仅下载固定输入与许可。python/park.py 核对两个 SHA-256 后读取数据，不执行 Lua，检查 N、O、电荷和第三体覆盖。所有正向均按二级速率把 cm³/(mol s) 乘 1e-6 换至 m³/(mol s)。M 的有效浓度单独求和，电子也是 N₂ 解离的潜在伙伴。控制温度为 T^s Tv^(1−s)，解离 s=0.5，普通交换与缔合电离 s=1，电子碰撞电离 s=0。反应源项在 C++ 独立组装。以产物减反应物定义 ν，标准态来自 Mutation++ RRHO，ln Kc = −Σνg°/(RTb) + Σν ln[p°/(RTb)]。逆速率使用 kf(Tb)/Kc(Tb)。电子碰撞取 Tb=Tv，其余取 Tb=T。这是本程序的闭合，尚未逐项核对 Eilmer 与 Fluent 的逆向温度和热力学。GDTk Air-11 输入指定 300–30000 K，293 K、273 K 来流的低温速率由本程序直接外推，无温度裁剪。结果仅供调试。

测试中导入系数，校验反应守恒、两个文件的中性子集和一个独立 Arrhenius 数值点。Mutation++ 默认表另外在三种温度下核对前向系数。零维 CVODE 与 RK4 共用源函数，无法验证参数本身。尚需来自原文和独立求解器的逆速率、碰撞伙伴和逐反应详细平衡核验。
