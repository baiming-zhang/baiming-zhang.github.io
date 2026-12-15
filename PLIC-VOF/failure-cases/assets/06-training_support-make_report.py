from pathlib import Path
import json
R=Path(__file__).resolve().parent
s=json.loads((R/'support_summary.json').read_text(encoding='utf-8'))
def row(ds,fam,group):return next(x for x in s['records'] if x['dataset']==ds and x['family']==fam and x['group']==group)
scopes=[('随机圆','circle','all'),('物理圆','physical','family_0'),('物理椭圆','physical','family_1'),('物理正弦','physical','family_2')]
lines=['# 冻结通量网络：真实训练支撑诊断','',
'结果不支持“输给 PLIC 的输入普遍位于训练稀疏区/完全未覆盖”的简单解释。物理圆和椭圆的失败样本通常比成功样本更接近真实训练输入，局部训练目标概率质量也没有更低。此结果不能证明容量是根因，也不能排除采样权重、有限分辨率、函数表示/优化或高阶几何的影响。','',
'真实模型为 5×5 VOF → 64 → 64 → 16，2 个隐藏层、3 个 Linear、GELU，**6864 个可训练参数/种子**。16 个输出经过 softplus 成为正质量，归一化累计得到随 C 变化的分段线性 CDF；C 进入确定性解码器，不拼接到 MLP。行反射平均、容量界限、C=0/1 端点是结构约束。冻结种子 4101/4102/4103，stage2 选中步数 11400/12000/12000。它不是 39k 参数的曲率模型。','',
'实际训练来自旧 enhanced cubic 的 |q|≤0.25 子集 **130910** 个几何，以及新圆 **131072** 个几何，总计 **261982**。compact stage1 从随机初始化训练 12000 步；stage2 从 stage1 best 初始化训练 12000 步。stage2 目标为 0.5 旧 transported-volume L1 + 0.5 新圆 transported-volume L1，均匀有放回抽样；旧 batch512，新圆 base batch256。新圆的 16 个 C 是 (j+0.5)/16，每个几何上的损失对16点取平均，不能算成16倍独立几何。新圆原来随机存储的单 C 不用于 stage2 新圆训练。**10M 曲率银行未用于此通量网络。**','',
'旧库生成时已随机50% Cartesian transpose 和50%相位互补；两个来源训练时另做独立50%相位互补、50%行反射，flux 没有在线 transpose。新圆方向均匀分布。按统一3×3 VOF梯度折叠方向，旧库72.19%处于距坐标轴5°以内，新圆11.40%；近轴方向并非从未出现。','',
'完整搜索全部训练几何及实际4种在线增广。距离 d=√[mean25((VOFq−VOFt)²)+(Cq−Ct)²]，即几何使用RMS、C使用原始无量纲差；没有学习白化。旧库用实际单C建KD树；新圆共享16C，按几何/C平方距离可分离精确求解，未复制成巨型16C库。另保存纯VOF距离、8近邻、未增广距离。CPU workers=2，未运行GPU或新训练。','',
f"独立验证集旧/新各固定抽样4096个几何（seed20261130，原来存储的C；与模型选中验证口径一致），等权混合最近距离的95%分位 **{s['thresholds']['mixture_validation_p95']:.8f}**，只是经验参照，不是OOD判据。测试没有抽样。以下原始MAE为三种子绝对误差的平均，误差=|raw-float32中心f×预测ratio−exact swept area|；保留 resolved 且R/h≥4。随机圆32768/32768、物理14976/15552（96.296%）符合范围；576个低分辨率椭圆另保留在NPZ。所有查询的原生/神经非有限失败均为0。",'',
'|范围|查询数|NN MAE|PLIC MAE|NN/PLIC|联合近邻中位数|越过验证95%|',
'|---|---:|---:|---:|---:|---:|---:|']
for label,ds,fam in scopes:
 x=row(ds,fam,'all');lines.append(f"|{label}|{x['samples']}|{x['neural_mae']:.8g}|{x['PLIC_mae']:.8g}|{x['ratio']:.4f}|{x['joint_NN_median']:.6f}|{x['beyond_validation95_percent']:.3f}%|")
lines+=['','|范围|验证95%边界|查询数|NN MAE|PLIC MAE|NN/PLIC|','|---|---|---:|---:|---:|---:|']
for label,ds,fam in scopes:
 for group,cn in [('within_validation95','内'),('beyond_validation95','外')]:
  x=row(ds,fam,group);lines.append(f"|{label}|{cn}|{x['samples']}|{x['neural_mae']:.8g}|{x['PLIC_mae']:.8g}|{x['ratio']:.4f}|")
lines+=['','|范围|失败/成功近邻中位数|失败/成功局部质量中位数(r=.04)|失败/成功局部空区(r=.02)|','|---|---:|---:|---:|']
for label,ds,fam in scopes:
 a=row(ds,fam,'NN_loses');b=row(ds,fam,'NN_wins_or_ties');lines.append(f"|{label}|{a['joint_NN_median']:.6f} / {b['joint_NN_median']:.6f}|{a['objective_mass_r0.04_median']:.4g} / {b['objective_mass_r0.04_median']:.4g}|{a['objective_mass_r0.02_empty_percent']:.2f}% / {b['objective_mass_r0.02_empty_percent']:.2f}%|")
lines+=['',
'局部质量按实际训练目标混合权重计算：0.5×old邻域计数/(4Nold)+0.5×new邻域计数/(4×16Nnew)。重复增广/C是训练概率的等价状态，并非新增独立几何。r=.04 下物理圆/椭圆的全部查询均有支撑。q、折叠方向、中心f、C的解释性粗分箱中，所有可分辨测试查询也都有非零训练质量。粗分箱与小距离均不能说明高阶形状、标签精度或连续Courant函数已被学会。',
'',
'距离与神经绝对误差的 Spearman 相关在随机圆−0.058、物理圆−0.041、椭圆−0.027；没有观察到“距离越远错误越大”的正向模式。这里只作描述，不作因果解释或独立样本显著性检验；物理测试共享形状、相位和方向。',
'',
'更窄的结论是：圆/椭圆失败不能简单归结为粗输入支撑缺失，盲目把另一个曲率任务的10M数据量搬来解释也不成立。特定采样权重、分辨率与导数/形状覆盖仍可能影响精度，需要新的受控实验才能区分；本诊断不训练新模型，也不宣称已证明容量是根因。',
'',
'复现：在有 numpy/scipy 的 Python 环境运行 `python -B analyze_support.py`，再运行 `python -B make_report.py`。缺少scipy可用 `python -m pip install --target vendor scipy --no-deps`。源文件与SHA见 source_manifest.json；分组MAE/覆盖见 support_strata.csv；每个原始查询的距离、局部质量、有限/可分辨标记见 circle_support.npz / physical_support.npz。source_manifest.json 记录全部距离/状态分箱定义。',
'',f"本轮完整计算用时 {s['elapsed_seconds']:.2f} 秒；时间戳为固定UTC−07:00：{s['created']}。"]
(R/'report.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
print(R/'report.md')
