# Cold Surge 当前代码入口

路径相对于项目根 `F:/cold_surge`。原始代码原位保留，冻结快照按同样路径结构组织。脚本含 WSL、源资料和既有完成回执的明确路径；不要在仅有源码 ZIP 的环境里直接启动历史单次运行器。

## 科学算法

| 功能 | 当前实现 |
|---|---|
| 冻结对象／请求 | `execution/pv/real_sham_20261006/native_variational_2312/freeze_incremental_request.py` |
| 热力增量解码／端层约束 | 同目录 `incremental_column.py`、`thermal_boundary.py`、`column_torch.py` |
| 流函数→原生风 | 同目录 `native_flux_balance.py` |
| 水平总风 B与地图曲率 | 同目录 `native_total_balance.py`、`native_metric_curvature.py` |
| 原生 PV和压力梯度 | 同目录 `pv_torch.py`、`pg_torch.py`；官方独立 PV库在 WSL `verification_2215` |
| 有效增量求解与修复 | 同目录 `incremental_probe.py`、`incremental_leakage_refine.py`、`finish_incremental_solve.py`、`real8_endpoint_refine.py`；最终候选继承 endpoint 的块修复与 top_packfix |
| 最终写入表示 | `execution/pv/real_sham_20261006/native_real8_endpoint01/top_packfix01/repack.py` |
| 独立官方资格 | `execution/pv/real_sham_20261006/native_real8_endpoint01/qualify_compiled.py` |
| SHAM写回 | `execution/pv/real_sham_20261006/native_real8_readin/write_sham_real8.py` |
| EDIT写回 | 同目录 `write_edit_fftfix01.py`；公共 `native_io.py` |
| 成熟24小时续接 | 同目录 `continuation_restart_clock_exit_recovered_24h.py` 及其当前依赖 |
| 最终24小时诊断 | 同目录 `diagnose_restart_clock_exit_recovered_24h.py` |

早期求解代码仍提供当前算法或初值时保留为依赖，不作为新的绝对 B=0试验入口。已完成的最终候选、对象、解码系数和实际初始化缓存应优先复用。

## 全事件基底和评价

公共路径前缀为 `execution/wrf/baseline_event_2016_real8_20261008/`。

| 功能 | 文件与主要函数 |
|---|---|
| 实际成功运行器 | `baseline_event_ctrl_recovery01.py`，调用 `baseline_event_ctrl.py` |
| 积分／闭合小时／真实强迫门 | `baseline_event_ctrl.py` 的 `launch`、`consume_closed`、`forcing_gate`、`completion` |
| 启动与进程保护 | `launcher_identity_guard01.py` |
| 事件真实来源绑定 | `event_source_binding.py` |
| 增量站点评价 | `validate_t2.py` 的 `grid_sampler`、`validate`、`event_metrics` |
| 探空评价 | `validate_profiles.py` 的 `column`、`scores`，复用 `execution/wrf/evaluate_soundings.py` |
| GPU等压面与冷输运 | `validate_fields.py` 的 `select_backend`、`coldflux`、`run` |
| 已提交缓存汇总 | `event_fields/summarize_saved_fields.py` |

最终清单是 `event_actualhours.json`；探空是 `event_profiles_actualhours.json` 与 `event_profiles_terminal_authority.json`。不要把默认 spinup=24h套到 Jan18 新续段。最终报告 `EVENT_MATCH_REVIEW01.md` 已给出完整窗口和异常站点解释。

只读重用：现有报告、`event_validation/cache_window_summary.json`、`event_profiles`、`event_fields/field_metrics.json` 和 `event_field_summary.json` 已完成，通常直接读取即可。新清单和新抽取只能在确有新增未消费状态时执行；不要从 first24重新读取已经增量完成的整段。

## 数值实现与模型构建

| 当前分支 | 实现 |
|---|---|
| REAL8编译 | `native_real8_build/build_real8.py` |
| kind8谱FFT | `native_real8_fftfix01/build_fftfix.py` |
| 局地数值记录／水库存 | `native_real8_qtrace01` 的当前依赖 |
| 完整预算与准确舍入 | `native_real8_pdguard01`、`native_real8_pdguard_fullbudget01`、`native_real8_pdguard_operand_rn01` 的有效补丁与 C／Fortran实现 |
| 最终凝结水作用域 | `native_real8_condensate_scope01/patch_and_build.py`及最终 WRF源码 |
| 重启强迫时钟 | `native_real8_restart_clock01/patch_and_build.py`、`restart_clock.patch`、`input_wrf.F` |

这些目录位于 `execution/pv/real_sham_20261006/`。补丁有继承顺序，不是把任意一个补丁直接套在裸 WRF源码即可。快照保留最终受影响源码和 configure.wrf，以及官方版本锁；共享完整源码／库／强迫与实际重启继续保存在既有 WSL环境。

## 用户已确认的视频

| 功能 | 路径 |
|---|---|
| 基础坐标／缓存／字体 | `outputs/baseline_event_2016_temperature_animation/render_temperature_preview.py` |
| 对照标量插值／布局 | `outputs/baseline_event_2016_temperature_comparison/render_temperature_comparison_preview.py` |
| 并行绘帧／编码／解码 | 同目录 `render_temperature_comparison_movie.py` |
| 完成记录 | 同目录 `movie_manifest.json`／`movie_progress.json` |
| 有效视频 | 同目录 `Temperature_2016_CTRL_ERA5_ISD.mp4` |

视频和参考图直接复用；现有 movie入口会拒绝覆盖已完成 MP4。需要新版本时先显式设计新输出目录和新布局审核，不删除有效视频来触发重绘。

## 运行环境与代码快照

WRF使用 WSL中的 MPI／Fortran／netCDF工具链，后处理依赖 NumPy、pandas、netCDF4、SciPy、pyproj、matplotlib、Pillow；反演依赖 Torch CUDA；成熟大域 backend依赖 CuPy并通过现有 `python-cuda`启动器运行；视频依赖 FFmpeg／FFprobe和系统中文字体。

`source_manifest.json`记录本次实际保存的源码路径、SHA256与依赖关系；`code_snapshot.zip`包含相同源码字节，不引入重新实现的科学算法。`baseline_namelist.input`是实际成功事件的完整配置。源码快照不包含大型原始气象资料、WRF history／restart或完整编译库，因此不是独立完整数据发行包。

`inspect_foundation.py`只读核对源码与快照字节，以及保存的真实积分和视频完成状态。最后一次完整解码结果直接继承；这项检查不重新积分或重新验证整个视频。

2026-10-11非局部调整／信号保持的新增实验入口见`execution/pv/real_sham_20261006/nonlocal_adjustment_20261011/PLAN.md`和`RESULTS.md`。四臂FDDA试验、GPU运动参考与一次最低4层保护反演已完成；修复候选未过全域PV门，未替换本基底。新增反演变体只在该实验目录内，原基础求解源码与已保存快照字节一致。
