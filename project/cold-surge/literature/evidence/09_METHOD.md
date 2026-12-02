# Cold Surge 已验证方法与工作基石

本项目采用已经完成真实读入、积分和观测对照的 WRF REAL8 方法。研究链路为真实三维 PV 对象、小幅度增量编辑、背景保持的重建、CTRL／SHAM／EDIT 配对积分、冷空气输运和温度响应诊断。事件复现基底与干预结果分别评价。

截至 2026 年 10 月 11 日，两个结果可以直接继承：Jan17–18 的最小 24 小时三臂链在声明范围内闭环；由其中真实 CTRL 的 Jan18 重启续算至 Jan28 的全事件基底已完成实测比较。初始 PV 请求实现成功，但本次持续局部 PV 控制和区域显著额外降温没有成立。后续工作从这些实际结果出发。

## 1 方法来源与最终版本

来源是置顶对话 [Cold Surge](codex://threads/01a11191-0720-73f1-a120-1fd1e2fdaa06)，尤其是最终 24 小时解释、10 月 9 日全事件交付，以及用户确认后生成的历史气温对照视频。具体结果以保存的代码、实际运行配置和完成报告为准。

当前事件目录是 `execution/wrf/baseline_event_2016_real8_20261008`。实际成功入口为 `baseline_event_ctrl_recovery01.py`，它调用 `baseline_event_ctrl.py` 的运行逻辑，并修复启动器身份检查；原入口的零步失败没有产生有效事件轨迹。运行路径为：

```text
WSL distribution: cold-surge-ubuntu-24.04
BASE: /home/research/wrf-stack/real_sham_20261006
source restart: BASE/real8_restart_clock01_ctrl_17to24/wrfrst_d01_2016-01-18_00:00:00
event run: BASE/baseline_event_2016_real8_ctrl_18to28_20261008_launch_recovery01
binary: BASE/native_real8_restart_clock01/wrf.exe
paired result: BASE/real8_restart_clock_exit_recovered01_response_24h
```

Jan17–18 前缀来自已接受的三臂链；新段只算 Jan18–28 的 240 小时，14,400 个真实 60 秒步。前缀与续段含明确的数值分支接合，并非用同一个最终二进制从 Jan17 重新积分。不得把较早的普通精度或时间步候选轨迹当成本次最终 CTRL。

## 2 资料和冻结的模式配置

| 项目 | 实际采用 |
|---|---|
| 动力模式 | WRF–ARW 4.7.1，REAL8；官方来源锁见 `workspace/research/linux/source_pins.json` |
| 模式域 | 单层 Lambert，质量网格 220×180×60；namelist 为 e_we=221、e_sn=181、e_vert=61 |
| 分辨率与顶界 | DX=DY=30,000 m；p_top_requested=5,000 Pa |
| 时间与输出 | DT=60 s；每小时 history 与真实 restart；强迫每 21,600 s |
| 云微物理 | Thompson，mp_physics=8 |
| 辐射 | RRTMG 长短波，ra_lw_physics=ra_sw_physics=4，radt=10 min |
| 地表与陆面 | Revised MM5，sf_sfclay_physics=1；Noah，sf_surface_physics=2，4 层土壤 |
| 边界层 | YSU，bl_pbl_physics=1；iz0tlnd=1；icloud_bl=0 |
| 对流 | Grell–Freitas，cu_physics=3 |
| 地理输入 | 原生地形、海陆和 MODIS 土地利用，以及土壤、植被、积雪等状态 |
| 海温与海冰 | sst_update=1，每 6 小时原生 wrflowinp 更新；fractional_seaice=1 |
| 边界 | specified=true，spec_bdy_width=5、spec_zone=1、relax_zone=4 |
| 执行 | 1 个积分槽、8 MPI ranks、OMP_NUM_THREADS=1；WRF 积分在 CPU |

ERA5 提供初始、侧边界和随时间变化的海面资料，并通过谱 FDDA 约束大尺度环流。实际配置是 grid_fdda=2，xwavenum=ywavenum=3，guv=gt=1/21600 s⁻¹，gq=gph=0；uv 与温度动态排除 PBL。if_zfac=0，因此 k_zfac=10 不代表保护底部十层。边界层高度随演化改变，实际约束掩膜也随之改变。

以符号表示，其额外趋势约为 `G × vertical_mask × low_mode(analysis − model)`；实际实现包含原生模式时钟、谱变换和插值，必须使用当前已修复 REAL8 FFT 接口及重启时钟。PV 编辑需要另检验信号保持，不能因三臂 FDDA 参数相同而认为历史约束不影响响应。

ISD 地面与 IGRA 探空是观测比较依据。地面八站为哈尔滨、北京首都机场、郑州、武汉、南京、上海、杭州、广州；探空七站不含广州。原始站号、各自坐标和 QC 缺测状态直接复用；同城市机场和探空位置不能互换。

## 3 三维 PV 编辑与背景保持重建

### 3.1 对象和请求

在官方 NCAR 源 PV≥2 PVU、总压 250–500 hPa、35–65°N／90–130°E、离侧边至少 12 格的候选中选择按格数最大的六连通三维对象，未按物理格体积排序。实际冻结支持为 38,513 格。请求为对象内 PV 减弱，最大幅度 −0.001 PVU；源 PV强度乘以 sin² taper 后归一到这一峰值。taper使用支持内原生索引距离，衰减尺度为3，不是物理米数。

```text
eligible = (q_source >= 2 PVU) AND pressure/location/boundary conditions
support = selected largest six-connected object
distance = distance_transform_edt(support)
taper = sin²(pi/2 × min(distance/3, 1))
weight = taper × where(support, q_source, 0)
dq = −0.001 PVU × weight/max(weight)
```

连接、排序和距离的实际定义见 `freeze_incremental_request.py` 与 `incremental_request01/request.json`。PVU=10⁻⁶ K m² kg⁻¹ s⁻¹，压强使用 Pa。支持局部不等于裁掉反演域：全部 60 层和全域泄漏继续进入检验。

### 3.2 求解目标

源态本身含真实不平衡。当前方法保持源背景残差，只要求：

```text
PV(S_source + δS) − PV(S_source) = dq
B(S_source + δS) − B(S_source) = 0
```

`B` 是包含原生压力梯度、传统科氏、水平平流和 Lambert 度量曲率的近似水平平衡量；计算总风保留背景与增量交叉项。它省略时间散度、eta 垂直输运、W 和非传统科氏项，不能称完整 WRF 倾向平衡，也不把源态投影为绝对 B=0。

未知量为位温增量及原生 eta 干质量通量流函数。角点流函数生成通量增量：`δru=−D_y δψ`、`δrv=D_x δψ`，再以干面质量和地图因子转为交错 U/V。热力解码保留源 EOS、湿位温、层厚和写入压力残差，重建 theta／THM／AL／Phi；端层物理热力约束由硬消元实现，真实底／侧边界保持，顶位势可变。

GPU Torch 双精度 L-BFGS 使用原生 PV／压力梯度前向算子及自动微分，history_size=32。基本损失为归一化 PV 增量误差均方加 B 增量误差均方。层权重、实际初始化基态和端层修复以最终代码与候选保存的系数为准；低平均损失必须同时满足局部实现和全域峰值门。

原非零实现门为投影 0.9–1.1、支持内相对 RMS 误差≤0.1、全域请求误差峰≤0.0002 PVU、原 q+B 均值≤10⁻⁸，温度与风增量上限等继续保留。不能通过扩大请求或放宽门来解决表示误差。

### 3.3 写回和实际读入

最终输入包为 `native_real8_endpoint01/top_packfix01`。六个目标记录 T／THM／PH／AL／U／V 使用 NF_DOUBLE，其余 179 字段按源的值、类型与属性保留。这是必要的公开 I/O 精度例外，不是源文件逐字节身份，也不增加原始资料的信息精度。

必须比较请求、写入后官方 PV、新 WRF 实际 Time0 PV和随后积分的 PV。WRF 会重建 P／PB／PHB 等基态，直接验证磁盘输入不够；用实际 CTRL 初始化基态作为候选参照。最终初始实现投影约 0.982825，支持相对 RMS 误差约 0.026076，全域请求误差峰约 0.000126063 PVU。

零请求执行同一重建和写回流程生成 SHAM；CTRL、SHAM、EDIT 各自从自己的真实状态积分，续接只用同臂已写完的 restart，不以 history 拼造 restart。

## 4 REAL8 数值分支为什么是方法的一部分

官方 REAL8 编译解决实际初始化中的单精度表示障碍；谱 FDDA 的 FFT 调用参数必须与 kind8 匹配。后续正定平流和 RK 链保留原生物理、时间步、网格和质量定义，针对极微小凝结水数值相消使用实际操作数的精确表示与舍入处理。

核心质量更新形式为：

```text
N = M_old*q_old + dt*LIVE_tendency − actual_advective_impulse
q_new = N/M_new
```

预算与共享面限制使用完整实际 low-order 分子、真实六面操作数和 LIVE 上下文，不从已经分次舍入的趋势逆推精确冲量。最终 operand-RN 回退仅在原指定失败代码进入，使用完整操作数判断商的正确最近舍入，正浮点位二分不超过 64 次并处理 ties-to-even；正常原路径结果保持原位值。不存在统一添加 ULP 裕度或输出后裁为零的办法。

最终凝结水作用域处理、原生 restart auxinput4／10 时钟修复以及启动器身份／退出竞态处理必须一并继承。数值表示修复不等于更改物理参数。QV 保留原生 PD／RK 和已有微物理负 QV→10⁻⁷ 分支；该分支不作温度补偿。QNICE／QNRAIN 是数浓度，未混入六种水质量门。

关键实现包括 `pdguard.c`、`cs_pdguard.f90`、`module_advect_em.F`、`module_em.F`、`solve_em.F` 和 `input_wrf.F` 的当前分支；代码快照提供相应脚本、补丁及最终源文件。完整模型仍需官方 WRF 源树、编译配置与现有库，快照不是脱离环境的一键安装包。

## 5 积分完成和状态合法性

每个已写完小时检查六种水 QVAPOR／QCLOUD／QRAIN／QICE／QSNOW／QGRAUP finite 且逐格≥0，总压有限、正且随高度严格递减，干／湿位温、层厚和干质量合法。先确认写完日志与实际 Times，再消费文件。真实 SST 与 FDDA acceptable／processed 日志证明实际读取，不以强迫文件末端时刻替代。

全事件真实完成为 Jan28 SUCCESS、观测到退出码 0、14,400 连续步、自有进程退出、真实 REAL8 Jan28 restart 与 241 个闭合小时原门通过。最后一次强迫在 Jan27 18 UTC，随后有 360 个真实步到 Jan28；不虚构终端新增 FDDA 读取。

运行期间每 30 秒记录实际资源：Windows RAM≤62 GiB、全局 GPU≤31 GiB、WSL 可用 RAM≥4 GiB。对进程操作必须核实 boot、raw starttime、父子／session、cwd、exe 等身份。首个硬异常保存最新已核真实 checkpoint 后停止自有任务。长任务监视按 AGENTS.md，计算与必要解释完成后删除。

全事件新积分实耗 79,991.301845 秒，即 22 小时 13 分 11 秒；小时检查和首 60 步局地 trace 不等于全域每一步正定证明。全域边界、地表、微物理水与潜热源汇的完整时间积分未评估，预算闭合仍为未评估／null。

## 6 观测与过程诊断算法

### 6.1 原生状态和插值

压强 `p=P+PB`，干位温 `theta=T+300`；U/V 先去交错，再用实际 COSALPHA／SINALPHA 转为地球东／北分量。T2 直接使用模式 2 m 诊断温度。

代码存在必须原样说明的温度约定：本次成熟探空 `validate_profiles.column` 使用指数 2/7；24 小时配对响应报告使用 287/1004.5；大域场使用保存的成熟 FP64 backend。两种 CP 常数定义不得在论文或复现时悄然互换，改变需作为新的实现比较。

站点投影到实际 Lambert 坐标，恢复连续网格坐标，以四角双线性权重取 T2。探空和等压面先在每个角点对 log(p) 作垂直插值，再水平插值；四角须在地面以上且真实压力括号存在。地下、超出层顶底和缺测均不外推。IGRA 使用记录的名义 UTC，不猜上升轨迹。

### 6.2 评价支持与误差

主窗固定 `Jan18 00≤t<Jan28 00 UTC`，核心固定 `Jan20 00≤t<Jan26 00 UTC`，Jan28 00 端点单列。地面以同站同 UTC 的 CTRL／ISD／ERA5 共同有效样本比较，缺测不补；哈尔滨和上海每 3 小时，其余六站每小时。高频站不会替代站等权结果。

```text
e_i = model_i − observation_i
bias = mean(e_i)
MAE = mean(abs(e_i))
RMSE = sqrt(mean(e_i²))
equal_station_RMSE = sqrt(mean_s(mean_i_in_s(e_i²)))
ΔT24(t) = T(t) − T(t−24h)
```

24 小时变化要求真实相隔 24 小时的两端均有效。最低温和最大降温只在共同观测时刻寻找，极值并列保留全部 UTC；展示相位以最早 UTC，模型减观测正值为更晚。温度矢量风评分分别使用自己的有效支持；风矢量 RMSE 为 `sqrt(mean((u_m−u_o)²+(v_m−v_o)²))`，不是风速 RMSE。

大域每格面积为 DX×DY／MAPFAC_M²。在各时刻共同有限、地面以上格点内归一权重，各六小时场等时权，汇总 RMSE 为 sqrt(平均逐时加权 MSE)。FP64 CuPy 只加速场恢复与等压面插值；不声称 WRF 积分 GPU 加速。最后 40 个新增帧验证实耗 37.49 秒，首日 5 帧缓存复用。

### 6.3 冷空气输运

冻结近 35°N、105–125°E 的原生柱折线截面，纳入当前地面以上 700–1000 hPa、dry theta≤300 K 的原生层。地理南向风为 max(0,−v_geo)，实际线段长度为 L。

```text
dry_layer_mass_per_area = −(C1H*(MU+MUB)+C2H)*DNW/g
F_cold = sum(dry_layer_mass_per_area × max(0,−v_geo) × L × selected_layer)
```

单位 kg/s；这是模式近似截面过程量，无实测通量或闭合预算资格。当前选层、阈值和权重可变，不把扣初值量称纯动力归因。

## 7 已验证的结果与适用范围

| 全事件主窗量 | 当前结果 |
|---|---:|
| 八站共同温度样本 | 1,600 |
| CTRL T2 bias／MAE／RMSE | −0.472／1.612／2.055 K |
| CTRL 站等权 T2 RMSE | 2.177 K |
| 同样本 ERA5 T2 RMSE | 1.213 K |
| CTRL exact24h 变化 RMSE | 2.129 K |
| IGRA 500–1000 hPa 温度 | 1,299 层，RMSE 1.410 K |
| IGRA 500–1000 hPa 风矢量 | 1,421 层，RMSE 7.027 m/s |
| 区域 CTRL−ERA5 T2／T850／Z500 RMSE | 2.258 K／1.178 K／6.280 位势米 |

整体降温和回暖趋势得到再现，仍保留郑州最低温晚 27 小时、广州晚 28 小时且偏冷 5.29 K等明显误差。八站与七探空站只支持中国东部走廊；ERA5 是驱动与约束，观测也可能参与上游同化，不声称严格留出独立自由预报能力或整个亚洲准确复现。

24 小时配对链的 SHAM−CTRL 在已评价的 19 个核心字段、官方 PV、输运与温度上为零。EDIT 的初始请求实现合格，但固定 Eulerian 支持域投影到 24 小时为 −0.0754417；支持外 PV 最大差 12.8558 PVU。区域 T2 的额外 24 小时变化为 −0.000288962 K，低层实际 T 为 +0.000130029 K；输运扣初始差为 −2.06836×10⁶ kg/s，逐时多次变号。

三个分支共同约 3.91 K 的区域降温是天气演变，不是编辑效应。平均接近零仍有局地差异。本次成立的是真实非零初始编辑与可复现配对链，未成立持续局部控制或区域实质额外降温。PV 使用标准干静力 NCAR 诊断，不是完整非静力 Ertel PV。

## 8 对照视频的算法和代码

有效交付是 `outputs/baseline_event_2016_temperature_comparison/Temperature_2016_CTRL_ERA5_ISD.mp4`：1920×1080、24 fps、961 帧、40.041667 秒。左为 CTRL，中央为 ERA5，右为 CTRL−ERA5；表格为同 UTC 的 ISD 实测与模式误差，下方为区域时序和误差时序。

模式／ERA5 温度地图缓存间隔 6 小时。展示时刻间隔 15 分钟，两个温度标量场先用相同时间权重插值，再各自映射颜色并逐帧绘制：

```text
alpha = (t−t0)/(t1−t0)
CTRL_T2(t) = (1−alpha)*CTRL_T2(t0) + alpha*CTRL_T2(t1)
ERA5_T2(t) = (1−alpha)*ERA5_T2(t0) + alpha*ERA5_T2(t1)
difference(t) = CTRL_T2(t) − ERA5_T2(t)
render_fresh_frame(t, values)
```

插值仅为展示假设，不生成新观测或新积分状态。ISD 每 3 小时实际快照持续显示至下一快照，并独立标报告 UTC，缺测不补、实测不插值。地图统计取原六小时结果，统计 UTC 与展示 UTC分别注明。全事件 1,600 样本统计来自完整评价，不能由视频的三小时快照重新定义。

`render_temperature_comparison_preview.py` 负责标量场插值与布局；`render_temperature_comparison_movie.py` 用 4 个进程逐帧绘制，再用 h264_nvenc 编码，失败时仅编码回退 libx264。FFprobe 核对帧数／像素／帧率，FFmpeg 完整解码。现有完成记录 full_decode_pass=true，实耗 204.21 秒。禁止 RGB 混合、交叉淡化、叠帧和时间图像滤波。当前视频是数据图逐帧绘制，不是 Houdini 机制示意渲染。

Houdini 写实场景是单独展示支线：真实地形与天气数据、几何夸张及机制图符分别标注；圆锥漏斗不代表该事件实测龙卷风。它不能代替模式基底或观测对照。未来改布局或三维动画仍先审核参考帧。

## 9 后续工作的继承规则

当前方法／代码入口以本文件和 `CODE_MAP.md` 为准。复用已有输入、原始观测、实际状态、完成结果与缓存，不为整齐形式重复已通过的反演、模式积分和资格检查。

下一科学任务首先处理本次非局部 PV 调整及信号保持的解释，只在具体阻塞证据支持时作小范围修复；不自动扩成位移／旋转矩阵、AI 比较、多事件或 PGW。若修改对象、反演、数值分支、物理配置、FDDA或评价支持，就生成清楚标识的新比较，不能继承旧同一性结论。

用户已于本次工作明确要求删除旧方法、旧代码和未用试错结果。清理保留最终链的实际依赖；早期文件即便名称含旧候选，只要最终入口调用或复现需要，就属于当前依赖。删除不改变既有计算的成功／失败性质。具体删除路径见清理记录，不把失效旧路径作为今后入口。
