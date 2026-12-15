# 2016寒潮基底计算与实际匹配结果

真实CTRL已完成2016-01-18 00至01-28 00 UTC的240小时积分。中国东部走廊的整体降温与随后回暖趋势得到再现，但逐站最低温和最大24小时降温的幅度、时间仍有明显误差，不能认定整个亚洲寒潮准确再现。主事件地面T2 RMSE为2.055 K，站等权为2.177 K；同样本ERA5 RMSE为1.213 K。ERA5同时提供边界、SST和谱FDDA，场的一致性不构成独立自由预报技巧。

实际模型于北京时间2026-10-09 19:10:55.269结束，实耗79991.301845秒（22小时13分11.302秒）。加此前唯一零步启动失败1.738119秒，累计79993.039965秒，仍在原129600秒预算内。14,400个实际60秒步连续至Jan28，8 rank的16个out/error日志均有SUCCESS，未发现fatal，实际观察退出码0，自有MPI及8个WRF进程均已退出。真实Jan28重启为980,980,909字节，Times/DT60/完整60×180×220/REAL8元数据正确；241个闭合hour24..264原门全部通过，六水均finite、负格数0。

实际40次六小时SST与谱FDDA acceptable/processed记录全部匹配。最后Jan27 18 UTC处理后确有360个连续实际步至Jan28 00；没有虚造Jan28终端额外FDDA读取。末资源样本北京时间19:10:44：Windows RAM 41.118 GiB、GPU 1.041 GiB、WSL可用18.335 GiB，原62/31/4 GiB三门通过。结束后的新WSL内核boot不同，历史rank身份快捷读取因而报告boot changed；不以旧PID发送信号，终态依据已保存实际退出和自有进程消失证据。

本段保持30 km、完整60层、DT60、YSU/z0t1、Thompson、原强迫、SST和谱FDDA配置。Jan17–18旧CTRL真实前缀直接复用，并非用新binary从Jan17重跑。Jan18真实19 core、9 maps及C1H/C2H/DNW接缝exact；T2接缝finite且max_abs差0 K，保留旧hour24诊断。原启动失败仍为failed，唯一启动器纠正及其684.436秒工程用时、之后127.896秒清理收尾各自保留，不冒预算内工程完成。未新增SHAM/EDIT、PV/B或模式资格计算。

评价窗口固定为主窗Jan18≤t<Jan28、核心Jan20≤t<Jan26，所有时刻为UTC；Jan28 00端点另列。地面用8个ISD站的成熟QC、实际Lambert双线性采样与同站同UTC共同样本，不填缺测、插值观测或临时订正站高。哈尔滨和上海保持3小时观测间隔，主窗各80/240小时、核心各48/144小时；其余6站完整240/144小时。探空用7个IGRA站，名义UTC时刻与四角log-p采样，不推断未记录的上升时间或漂移。地面机场与同城市探空坐标各自使用，不能互换。

| 地面窗口 | 共同样本 | CTRL bias K | CTRL MAE K | CTRL RMSE K | ERA5 RMSE K | CTRL站等权RMSE K | 平均逐站时间r |
|---|---:|---:|---:|---:|---:|---:|---:|
| 主窗 | 1600 | -0.472 | 1.612 | 2.055 | 1.213 | 2.177 | 0.910 |
| 核心 | 960 | -0.783 | 1.632 | 2.054 | 1.164 | 2.182 | 0.925 |
| Jan28 00端点 | 8 | -0.283 | 1.163 | 1.685 | 1.972 | 1.685 | null：各站只有1点 |

站等权RMSE为sqrt(平均逐站MSE)，bias和MAE为逐站算术平均，相关为各站时间r的算术平均，不把各站RMSE直接平均称整体RMSE。主窗站等权bias=-0.531 K、MAE=1.670 K；核心为-0.835 K、1.704 K。主窗混合站时r=0.967含地理温差，不可代替时间相位准确度。Jan17前期至Jan28端点的累计1768样本RMSE=2.029 K，仅作完整缓存范围记录，不替代固定主窗统计。

| 主窗地面站 | 共同小时/240 | CTRL bias K | MAE K | RMSE K | 时间r | ERA5 RMSE K |
|---|---:|---:|---:|---:|---:|---:|
| 哈尔滨 | 80 | -1.972 | 2.983 | 3.576 | 0.842 | 2.266 |
| 北京首都机场 | 240 | +0.461 | 1.672 | 2.152 | 0.901 | 1.796 |
| 郑州机场 | 240 | +0.032 | 1.283 | 1.641 | 0.923 | 1.383 |
| 武汉机场 | 240 | -0.710 | 1.527 | 1.924 | 0.901 | 1.044 |
| 南京机场 | 240 | -0.333 | 1.297 | 1.586 | 0.926 | 0.861 |
| 上海 | 80 | +0.316 | 0.939 | 1.366 | 0.942 | 0.583 |
| 杭州机场 | 240 | -0.811 | 1.485 | 1.761 | 0.924 | 0.703 |
| 广州机场 | 240 | -1.232 | 2.174 | 2.572 | 0.923 | 0.728 |

exact24h变化定义T(t)-T(t−24h)，负值表示降温，只用实际相隔24小时的观测端点，按结束时刻归入窗口。主窗1600对CTRL bias=-0.033 K、MAE=1.651 K、RMSE=2.129 K，ERA5 RMSE=1.337 K；核心960对CTRL bias=-0.357 K、MAE=1.513 K、RMSE=1.938 K，ERA5=1.204 K。站等权RMSE分别2.137、2.002 K，近零总体变化bias不能代替幅度误差。

| 核心站 | 实测最低℃ | CTRL最低℃ | 最低幅度误差K | 最低时差h | 实测最大24h变化K | CTRL最大24h变化K | 降温结束时差h |
|---|---:|---:|---:|---:|---:|---:|---:|
| 哈尔滨 | -30.70 | -33.32 | -2.62 | -3 | -5.80 | -8.42 | +15 |
| 北京 | -16.00 | -17.88 | -1.88 | +2 | -9.00 | -9.11 | -4 |
| 郑州 | -13.00 | -11.25 | +1.75 | +27 | -10.00 | -7.50 | +3 |
| 武汉 | -7.50 | -7.52 | -0.02 | -21 | -6.00 | -5.74 | -7 |
| 南京 | -9.20 | -10.14 | -0.94 | 0 | -7.00 | -7.77 | -14 |
| 上海 | -7.50 | -9.20 | -1.70 | 0 | -7.40 | -8.52 | +15 |
| 杭州 | -8.00 | -10.02 | -2.02 | +1 | -6.80 | -7.36 | -14 |
| 广州 | +2.00 | -3.29 | -5.29 | +28 | -5.00 | -6.13 | -44 |

最低与最大降温均仅在共同真实观测时刻比较；正时差为CTRL更晚，同值极端的全部UTC保存在event_peak_metrics.csv，表采用最早UTC。最低幅度接近不意味着时间相同：武汉幅度误差仅-0.02 K，却早21小时。郑州在实测最低时刻暖6.29 K，在实测最大降温的同一对端点少降4.39 K；随后模型自身最低温晚27小时。广州模型最低比实测低5.29 K、晚28小时。北京、南京、上海、杭州最低相位较接近，仍有冷偏差。主窗最大24h降温可能来自Jan18前期或Jan26后期，相关主窗表与核心表分别保留，不能选较小相位误差或把端点时差当冷锋传播速度。

![地面实测、CTRL与驱动ERA5](C:/Users/ASUS/Desktop/cold_surge/execution/wrf/baseline_event_2016_real8_20261008/event_validation/station_temperatures.png)

![逐站误差与核心峰值相位](C:/Users/ASUS/Desktop/cold_surge/execution/wrf/baseline_event_2016_real8_20261008/event_validation/event_skill_overview.png)

探空194个报告、5079个选定层记录中，4481条为新段抽取、598条首日缓存直接复用。44条因地下或低于最低质量层拒绝外推；温度、风各自有效样本计数，18 UTC的仅风报告不冒温度覆盖。主窗170报告，每站20个温度探空；核心102报告，每站12个温度探空。郑州、武汉、杭州风报告各为主窗30/核心18，其余站20/12。

| IGRA 500–1000 hPa窗口 | 温度有效层对 | 温度RMSE K | 风有效层对 | 风矢量RMSE m/s | 站等权温度/风RMSE |
|---|---:|---:|---:|---:|---|
| 主窗 | 1299 | 1.410 | 1421 | 7.027 | 1.391 K / 6.807 m/s |
| 核心 | 767 | 1.486 | 874 | 6.549 | 1.475 K / 6.301 m/s |
| Jan28端点 | 68 | 1.368 | 75 | 4.217 | 端点单列 |

主窗100–1000 hPa温度2960对RMSE1.404 K、风3115对矢量RMSE6.598 m/s。低层主窗逐站温度/风矢量RMSE为：哈尔滨1.217 K/3.584 m/s、北京1.359/5.805、郑州1.334/9.635、武汉1.521/7.845、南京1.275/4.314、上海1.565/4.910、杭州1.431/8.981。风误差和实际离群点保留，不以温度散点靠近对角线认定输运准确。

![实际IGRA配对层散点](C:/Users/ASUS/Desktop/cold_surge/execution/wrf/baseline_event_2016_real8_20261008/event_profiles/sounding_comparison.png)

大域使用成熟FP64 CuPy、完整60层、每角aboveground后双线性、log-p且不外推。仅40个新六小时帧，首日5帧复用；区域25–40N、105–125E预先冻结。各帧按实际格面积在共同有效格内归一，六小时帧等时权，汇总RMSE=sqrt(平均各帧MSE)。主窗40帧、核心24帧、Jan28单独1帧。

| CTRL−驱动ERA5区域RMSE | T2 K | T850 K | U850 m/s | V850 m/s | Z500位势米 |
|---|---:|---:|---:|---:|---:|
| 主窗 | 2.258 | 1.178 | 2.239 | 2.687 | 6.280 |
| 核心 | 2.407 | 1.206 | 2.349 | 2.867 | 6.393 |
| Jan28端点 | 2.184 | 1.243 | 2.526 | 2.830 | 5.598 |

主窗全域RMSE依次3.412 K、1.148 K、2.363 m/s、2.298 m/s、6.661位势米。区域850 hPa平均可配格比例主窗95.30%、核心95.86%，低地层地下格保持缺失；全域约83.34%。主窗区域T2 bias=-0.971 K、核心=-1.257 K。区域温度、V850时间变化与驱动ERA5相近，但这受谱FDDA和边界约束，不能用高空间相关证明独立模式技巧。

35N、105–125E截面在aboveground700–1000 hPa、干位温≤300 K条件下计算原生干质量南向输运。六小时样本主窗平均2.647×10^10 kg/s、核心3.212×10^10 kg/s，样本峰7.108×10^10 kg/s出现在Jan23 18 UTC。它是冻结模式过程诊断，没有独立实测通量，亦未积分为闭合质量或能量预算；六小时样本峰不当逐步连续峰。峰时地图与Jan28终端图分别保存，不能以终点图代替寒潮主体。

![区域过程与模式冷质量输运](C:/Users/ASUS/Desktop/cold_surge/execution/wrf/baseline_event_2016_real8_20261008/event_fields/event_process.png)

![实际模式输运样本峰场](C:/Users/ASUS/Desktop/cold_surge/execution/wrf/baseline_event_2016_real8_20261008/event_fields/transport_peak_maps.png)

必要水账唯一解析已完成，耗时0.551872秒，11项终态绑定全真，0新增history/PV/B/WRF读取。它消费241个已核小时库存，并只解析首60步rank2自有27点QCLOUD窗口；其后14340步未trace。保存1080个匹配实际full face/LIVE/q上下文的精确表示单元，1620个缺少实际rounded Mnew的上下文不能补造为零。661个retained operand RN token是(-slot−1,generation,−0)句柄，不是旧U、冲量或N上界；没有token与全部exact单元交叉匹配计数，不声称全token精确N。

六水Jan18→Jan28库存差分别QV +3.23286×10^13 kg、QCLOUD +4.24615×10^11、QRAIN +1.58914×10^11、QICE +2.99776×10^9、QSNOW -6.04083×10^11、QGRAUP -4.75673×10^9。相邻小时差与总差是同一演化的两种视图，不能叠加；RAINC/RAINNC/RAINSH/SNOWNC/HAILNC/GRAUPELNC独立计数器也不能无依据相加为总降水。未积分全域边界/overwrite、地表蒸发降水、六水微物理沉降及潜能源汇，因此closure_evaluated=false、pass=null，既未证明闭合，也未证明不守恒。

QV保留原生PD/RK及已有Thompson底层负QV→1e−7分支，该分支不补T；5凝结水保持已接受准确RN，无新增clip、floor或容差。QNICE/QNRAIN微负属于number/kg而非六水mass。每小时完整场合法门与首60步局地trace不证明全域逐步非负，也不把工程终态通过当寒潮准确度通过。固定时窗的匹配指标与相位已经评估，未引入事后effect门，cold_surge_peak_match_pass仍为null。

实际后处理耗时：最后24小时T2 1.581763秒（24新帧、241缓存小时）、探空3.407915秒（4481新层记录、598缓存）、FP64 GPU40新帧37.492939秒、水账0.551872秒。地面站等权/端点汇总只读已提交CSV；场过程汇总只读二维缓存。必要实现未重资格，验证算法、原结果与failed状态未改。

成熟探空接口原来要求整段回执，而每日增量清单引用单小时回执。首次拒绝耗时0.634秒、0字段；另外保存event_profiles_actualhours.json及event_profiles_terminal_authority.json，逐条绑定真实result.hours并把实际顶层success_marker原值映射到成熟progress.success_marker，不改变任何资格值、字段路径、时间或原result。T2和GPU仍使用原event_actualhours.json。场raw计数reused_source_cache_records=45源于records=prior列表共用的既有计数问题；actual reused record_origin只有5条、其余40条为新帧，校正事实记在event_field_summary.json，raw结果与源代码保留。

本地资料支持8个ISD及7个IGRA中国东部走廊评价，不能覆盖整个亚洲。观测可能已参与上游ERA5同化，未建立严格留出独立性；30 km格点与站点代表性、站高差、观测时间采样限制保留。此次已经完成真实计算、必要验证和解释；旧0..24 PV配对链直接复用，不扩展新矩阵、调参、视频或资格审计。原30分钟监视2016已于北京时间2026-10-09 19:28实际删除，app返回deleteStatus=deleted，无剩余待跑任务。

可复用数据与图表：

- [地面主窗/核心逐站指标CSV](C:/Users/ASUS/Desktop/cold_surge/execution/wrf/baseline_event_2016_real8_20261008/event_validation/evaluation_window_metrics.csv)、[全部并列极端及UTC](C:/Users/ASUS/Desktop/cold_surge/execution/wrf/baseline_event_2016_real8_20261008/event_validation/event_peak_metrics.csv)、[站等权与端点JSON](C:/Users/ASUS/Desktop/cold_surge/execution/wrf/baseline_event_2016_real8_20261008/event_validation/cache_window_summary.json)。
- [探空逐站逐层统计JSON](C:/Users/ASUS/Desktop/cold_surge/execution/wrf/baseline_event_2016_real8_20261008/event_profiles/sounding_summary.json)、[探空覆盖及等站统计](C:/Users/ASUS/Desktop/cold_surge/execution/wrf/baseline_event_2016_real8_20261008/event_profiles/window_observation_coverage.json)。
- [大域窗口与输运JSON](C:/Users/ASUS/Desktop/cold_surge/execution/wrf/baseline_event_2016_real8_20261008/event_fields/event_field_summary.json)、[所有六小时场指标CSV](C:/Users/ASUS/Desktop/cold_surge/execution/wrf/baseline_event_2016_real8_20261008/event_fields/field_metrics.csv)、[输运CSV](C:/Users/ASUS/Desktop/cold_surge/execution/wrf/baseline_event_2016_real8_20261008/event_fields/cold_transport.csv)。
- 原生终态与唯一水账位于WSL `/home/research/wrf-stack/real_sham_20261006/baseline_event_2016_real8_ctrl_18to28_20261008_launch_recovery01/{result.json,repair_water_accounting01.json}`；全部history、RST、配置及日志保留。
