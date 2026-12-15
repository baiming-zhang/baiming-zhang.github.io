"""Concise offline reader report;original scientific data remain downloadable."""
from pathlib import Path
import base64,csv,html,io,statistics,time,traceback
import numpy as np
from study_common import *

def fmt(x):
    if x is None:return '—'
    if x==0:return '0'
    return f'{x:.6f}' if abs(x)>=1e-5 else f'{x:.3g}'
def pm(values):return fmt(statistics.mean(values))+' ± '+fmt(statistics.stdev(values))
def table(headers,rows):
    return '<div class="tablebox"><table><thead><tr>'+''.join('<th>'+html.escape(str(v))+'</th>' for v in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+html.escape(str(v))+'</td>' for v in row)+'</tr>' for row in rows)+'</tbody></table></div>'
def details(title,body):return '<details><summary>'+html.escape(title)+'</summary>'+body+'</details>'
def attach(p,label=None):
    p=Path(p);mime='application/pdf' if p.suffix=='.pdf' else 'text/plain'
    return '<a class="download" download="'+html.escape(p.name)+'" href="data:'+mime+';base64,'+base64.b64encode(p.read_bytes()).decode()+'">'+html.escape(label or p.name)+'</a>'
def figure(stem,caption):
    png=R/'figures'/(stem+'.png');pdf=png.with_suffix('.pdf')
    return '<figure><img alt="'+html.escape(caption)+'" src="data:image/png;base64,'+base64.b64encode(png.read_bytes()).decode()+'"><figcaption>'+caption+' '+attach(pdf,'下载这张图的 PDF')+'</figcaption></figure>'
def csvsave(path,rows):
    with Path(path).open('w',encoding='utf-8-sig',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def plots(blind,timing,dev):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.linewidth':.8,'pdf.fonttype':42,'ps.fonttype':42,'figure.dpi':180,'savefig.dpi':240})
    out=R/'figures';out.mkdir(exist_ok=True)
    def box(ax):
        for s in ax.spines.values():s.set_visible(True)
        ax.tick_params(direction='out',width=.7)
    colors={3:'#1764a3',5:'#85b8dc'}
    if (R/'coverage_results.json').exists():
        coverage=read(R/'coverage_results.json');fig,ax=plt.subplots(figsize=(8.3,3.5));fig.subplots_adjust(left=.12,right=.73,bottom=.19,top=.97)
        for bins,color,marker in [(16,'#bfd9ea','^'),(32,'#5b9cca','s'),(64,'#155b96','o')]:
            rr=sorted([r for r in coverage['overall'] if r['nominal_bins_per_coordinate']==bins],key=lambda r:r['training_geometries'])
            ax.plot([r['training_geometries'] for r in rr],[100*r['target_validation_mass_covered'] for r in rr],marker+'-',color=color,linewidth=1.2,markersize=4,label=f'{bins} bins / parameter')
        ax.set_xscale('log');ax.set_xticks(COUNTS);ax.set_xticklabels(['131,072','1,000,000','10,000,000']);ax.set_ylim(0,104);ax.set_xlabel('Independent training geometries');ax.set_ylabel('Validation probability mass covered [%]');box(ax);ax.legend(loc='center left',bbox_to_anchor=(1.025,.5),frameon=False)
        for ext in ['png','pdf']:fig.savefig(out/f'geometry_coverage.{ext}',bbox_inches='tight',pad_inches=.08)
        plt.close(fig)
    fig,ax=plt.subplots(figsize=(8.3,3.6));fig.subplots_adjust(left=.13,right=.73,bottom=.18,top=.97)
    for k in [3,5]:
        ys=[];ss=[]
        for count in COUNTS:
            values=[m['metrics']['all']['mae'] for m in blind['models'] if m['stencil']==k and m['training_base_count']==count]
            ys.append(statistics.mean(values));ss.append(statistics.stdev(values))
        ax.errorbar(COUNTS,ys,yerr=ss,fmt='o-' if k==3 else 's-',color=colors[k],capsize=3,markersize=4,label=f'{k} × {k}, mean ± seed SD')
    ax.set_xscale('log');ax.set_yscale('log');ax.set_xticks(COUNTS);ax.set_xticklabels(['131,072','1,000,000','10,000,000']);ax.set_xlabel('Independent training geometries');ax.set_ylabel('Held-out mean absolute error, q');box(ax);ax.legend(loc='center left',bbox_to_anchor=(1.025,.5),frameon=False)
    for ext in ['png','pdf']:fig.savefig(out/f'data_scaling.{ext}',bbox_inches='tight',pad_inches=.08)
    plt.close(fig)
    palette={131072:'#bfd9ea',1000000:'#5b9cca',10000000:'#155b96'}
    fig,axes=plt.subplots(1,2,figsize=(11,3.8));fig.subplots_adjust(left=.085,right=.76,bottom=.17,top=.97,wspace=.3)
    for col,batch in enumerate([4096,65536]):
        ax=axes[col];native=[r for r in timing['records'] if r['device']=='CPU' and r['batch']==batch];fast=min(native,key=lambda r:r['metrics']['median_ms'])
        ax.plot(fast['metrics']['median_ms'],fast['q_mae_common'],'D',color='#233746',markersize=6)
        for k in [3,5]:
            for count in COUNTS:
                records=[r for r in timing['records'] if r['device']=='GPU' and r['batch']==batch and r['stencil']==k and r['training_base_count']==count]
                xx=[r['metrics']['median_ms'] for r in records];yy=[r['q_mae_common'] for r in records]
                ax.errorbar(statistics.mean(xx),statistics.mean(yy),xerr=statistics.stdev(xx),yerr=statistics.stdev(yy),fmt='o' if k==3 else 's',color=palette[count],capsize=2,markersize=5)
        ax.set_xscale('log');ax.set_yscale('log');ax.set_xlabel(f'Resident single-call time [ms], B={batch:,}');ax.set_ylabel('Common-support mean error, q');box(ax)
    handles=[Line2D([],[],marker='o',color='none',markerfacecolor='#517c9d',markeredgecolor='#517c9d',label='3 × 3'),Line2D([],[],marker='s',color='none',markerfacecolor='#517c9d',markeredgecolor='#517c9d',label='5 × 5')]
    handles += [Line2D([],[],color=c,linewidth=3,label=f'{n:,} geometries') for n,c in palette.items()]
    handles += [Line2D([],[],marker='D',color='none',markerfacecolor='#233746',markeredgecolor='#233746',label='Fastest CPU particles')]
    fig.legend(handles=handles,loc='center left',bbox_to_anchor=(.78,.5),frameon=False)
    for ext in ['png','pdf']:fig.savefig(out/f'accuracy_time.{ext}',bbox_inches='tight',pad_inches=.08)
    plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(11,3.7));fig.subplots_adjust(left=.09,right=.76,bottom=.17,top=.97,wspace=.3)
    ns=sorted({r['N'] for r in dev['records']})
    for col,k in enumerate([3,5]):
        ax=axes[col]
        for count in COUNTS:
            ys=[];sd=[]
            for n in ns:
                vv=[r['common_physical_kappa']['mae'] for r in dev['records'] if r['N']==n and r['stencil']==k and r['training_base_count']==count]
                ys.append(statistics.mean(vv));sd.append(statistics.stdev(vv))
            ax.errorbar(ns,ys,yerr=sd,fmt='o-' if k==3 else 's-',color=palette[count],capsize=2,markersize=4)
        ref=[next(r['native_aphros_physical']['mae'] for r in dev['records'] if r['N']==n) for n in ns]
        ax.plot(ns,ref,'D--',color='#233746',markersize=4,linewidth=.9)
        ax.set_xscale('log',base=2);ax.set_yscale('log');ax.set_xticks(ns);ax.set_xticklabels([str(n) for n in ns]);ax.set_xlabel(f'Grid N, {k} × {k} network');ax.set_ylabel('Physical curvature mean error');box(ax)
    handles=[Line2D([],[],color=c,marker='o',label=f'{n:,} geometries') for n,c in palette.items()]+[Line2D([],[],color='#233746',marker='D',linestyle='--',label='Aphros particles')]
    fig.legend(handles=handles,loc='center left',bbox_to_anchor=(.78,.5),frameon=False)
    for ext in ['png','pdf']:fig.savefig(out/f'physical_refinement.{ext}',bbox_inches='tight',pad_inches=.08)
    plt.close(fig)

def main():
    register();assert (R/'timing_complete.json').exists()
    blind=read(R/'blind_results.json');timing=read(R/'timing_complete.json');dev=read(R/'development_refinement.json');training=read(R/'training_complete.json')
    plots(blind,timing,dev)
    aggregate=[]
    for k in [3,5]:
        baseline=statistics.mean(m['metrics']['all']['mae'] for m in blind['models'] if m['stencil']==k and m['training_base_count']==131072)
        for count in COUNTS:
            mm=[m for m in blind['models'] if m['stencil']==k and m['training_base_count']==count]
            row=dict(stencil=k,training_geometries=count,q_mae_mean=statistics.mean(m['metrics']['all']['mae'] for m in mm),q_mae_seed_sd=statistics.stdev(m['metrics']['all']['mae'] for m in mm),
              reduction_vs_131072_percent=100*(1-statistics.mean(m['metrics']['all']['mae'] for m in mm)/baseline),
              circle_mae=statistics.mean(m['metrics']['circle']['mae'] for m in mm),graph_mae=statistics.mean(m['metrics']['graph']['mae'] for m in mm),
              plane_mae=statistics.mean(m['metrics']['plane']['mae'] for m in mm),weak_nonzero_mae=statistics.mean(m['metrics']['weak_nonzero']['mae'] for m in mm),
              native_common_mae=statistics.mean(m['common_native_support']['all']['mae'] for m in mm))
            aggregate.append(row)
    csvsave(R/'data_scaling_summary.csv',aggregate)
    individual=[dict(stencil=m['stencil'],training_geometries=m['training_base_count'],seed=m['seed'],best_step=m['best_validation_step'],**{key+'_q_mae':v['mae'] for key,v in m['metrics'].items()}) for m in blind['models']]
    csvsave(R/'all_models_blind.csv',individual)
    gains={r['stencil']:r['reduction_vs_131072_percent'] for r in aggregate if r['training_geometries']==10000000}
    mainrows=[[f"{r['stencil']}×{r['stencil']}",f"{r['training_geometries']:,}",fmt(r['q_mae_mean'])+' ± '+fmt(r['q_mae_seed_sd']),f"{r['reduction_vs_131072_percent']:+.1f}%",fmt(r['circle_mae']),fmt(r['graph_mae']),fmt(r['plane_mae']),fmt(r['weak_nonzero_mae'])] for r in aggregate]
    native_mae=blind['native_common']['aphros']['all']['mae'];native_count=blind['common_native_samples'];total=blind['samples']
    refrows=[]
    for backend in ['aphros','simliquid']:
        full=blind['native'][backend]['all'];refrows.append([backend.capitalize()+' 粒子曲率法',fmt(blind['native_common'][backend]['all']['mae']),f"{full['valid_samples']:,} / {total:,}"])
    for r in aggregate:refrows.append([f"{r['stencil']}×{r['stencil']} / {r['training_geometries']:,} 样本",fmt(r['native_common_mae']),f"{total:,} / {total:,}"])
    timerows=[]
    for batch in [4096,65536]:
        natives=[r for r in timing['records'] if r['device']=='CPU' and r['batch']==batch];fast=min(natives,key=lambda r:r['metrics']['median_ms'])
        for k in [3,5]:
            for count in COUNTS:
                rr=[r for r in timing['records'] if r['device']=='GPU' and r['batch']==batch and r['stencil']==k and r['training_base_count']==count]
                ts=[r['metrics']['median_ms'] for r in rr];es=[r['q_mae_common'] for r in rr]
                timerows.append([f'{batch:,}',f'{k}×{k}',f'{count:,}',pm(ts),fmt(fast['metrics']['median_ms']),f"{fast['metrics']['median_ms']/statistics.mean(ts):.2f}×",pm(es),fmt(fast['q_mae_common']),'是' if all(r['conditional_joint_win'] for r in rr) else '否'])
    native_rows=[[r['batch'],r['backend'],r['workers'],fmt(r['metrics']['median_ms']),fmt(r['q_mae_common']),f"{100*r['full_coverage']:.2f}%"] for r in timing['records'] if r['device']=='CPU']
    initrows=[[r['batch'],f"{r['stencil']}×{r['stencil']}",r['training_base_count'],r['seed'],f"{r['cold_load_warmup_graph_prepare_seconds']:.4f}"] for r in timing['records'] if r['device']=='GPU']
    later=sum(m['best_validation_step']>=.8*STEPS for m in blind['models'])
    def change(x):return ('降低 ' if x>=0 else '增加 ')+f'{abs(x):.1f}%'
    coverage_parts=''
    if (R/'coverage_results.json').exists():
        coverage=read(R/'coverage_results.json');cover_rows=[]
        for count in COUNTS:
            values=[next(r['target_validation_mass_covered'] for r in coverage['overall'] if r['training_geometries']==count and r['nominal_bins_per_coordinate']==b) for b in [16,32,64]]
            cover_rows.append([f'{count:,}',*[f'{100*v:.2f}%' for v in values]])
        family_rows=[]
        for name,label in [('plane','平面：2个自由参数'),('circle','圆：3个自由参数'),('cubic_nonplane','非平面三次曲线：4个自由参数')]:
            rr=[next(r for r in coverage['records'] if r['family']==name and r['nominal_bins_per_coordinate']==64 and r['total_training_geometries']==count) for count in COUNTS]
            family_rows.append([label,*[f"{100*r['target_validation_mass_covered']:.2f}%" for r in rr]])
        coverage_parts='<h2>样本究竟覆盖了多少状态？</h2><p>先固定状态空间和“多近算同一种状态”。若划分出 M 个状态格、独立采样 N 次，N/M 是每格平均样本数，不是覆盖率。均匀采样时，预计覆盖率为 <b>1−(1−1/M)<sup>N</sup>≈1−exp(−N/M)</b>。实际分布不均匀时，要逐格考虑概率。</p><p>本次按独立验证集的分位点固定几何参数箱，三档数据共用完全相同的划分。下面统计：<b>验证样本所在的箱，有多少已出现训练几何</b>，相当于按固定验证分布加权的区域覆盖率。</p>'+table(['独立训练几何','每参数16档','每参数32档','每参数64档'],cover_rows)+figure('geometry_coverage','同一采样分布、同一组验证点。不同线代表不同划分精细度；分箱越细，覆盖越难。3×3与5×5使用相同基础几何，所以这项几何覆盖率相同。')+details('分开看几何族：每参数64档',table(['几何族','131,072样本','1M样本','10M样本'],family_rows))+'<p class="small">圆的状态由圆心位置和半径决定，三次曲线由4个系数决定；3×3或5×5的体积分数并非9或25个独立自由变量。这是设定几何族内、固定尺度的覆盖诊断，不是所有可能VOF状态的覆盖率，也不是箱内精度保证。改采样分布会改变各区域的密度，目标分布与划分需要保持固定才能比较。</p>'
        coverage_parts+=details('非均匀采样时的比例公式','<p>若每次独立采样落入第 j 个状态格的概率为 p<sub>j</sub>，固定目标分布赋予它的权重为 w<sub>j</sub>，则期望任务覆盖率为 <b>Σ<sub>j</sub> w<sub>j</sub>[1−(1−p<sub>j</sub>)<sup>N</sup>]</b>。均匀、等权情形退化为上面的公式。固定分族配额时，各族分别代入各自的样本数再加权。</p><p>修改训练分布改的是 p<sub>j</sub>；比较时固定 w<sub>j</sub> 和分箱。本轮三档数据的分布保持相同，只增加独立样本数。覆盖按未变换的基础几何统计，不能作为任意VOF输入或所有方向、相位状态均已覆盖的证明。</p>')
    parts=['<header><p class="small">只做纯网络曲率 · 3×3 与 5×5 · 输入只有每格含水比例</p><h1>把曲率训练数据增加到 10M，改善了多少？</h1>',
      f'<div class="lead"><p><b>真实扩样已经完成。</b>训练池为 10,000,000 个不同基础几何，其中圆形和平面／弯曲局部图形各一半。旋转、互换水气和重复标签不计入独立样本。</p><p><b>同预算下的结果：</b>从 13.1 万扩大到 10M，3×3 平均误差{change(gains[3])}，5×5 {change(gains[5])}。三次独立训练均保留；当前误差改善幅度较小，训练预算的影响还需与覆盖率分开看。</p></div></header>',
      '<p>每档数据均从头训练，同一窗口大小使用相同结构。三档样本是同一分布的嵌套前缀，分别为 131,072、1,000,000、10,000,000。3×3 从真实 5×5 中央裁切；没有补零或几何推理模块。</p>',
      coverage_parts,
      '<h2>1. 样本多了，曲率误差有没有下降？</h2><p>以下是模型固定后才生成的独立 131,072 个测试样本。q=物理曲率×格宽，平均绝对误差越小越好；“±”为三次独立训练之间的标准差。</p>',
      table(['窗口','独立训练几何','测试 q 误差','比同窗口13万改善','圆形误差','局部图形误差','平面误差','弱非零曲率误差'],mainrows),
      figure('data_scaling','横轴为独立训练几何数，纵轴为全测试集 q 平均误差。每条线只改变样本量；两种窗口的参数量约相同。误差棒保留三次训练的波动。'),
      '<h2>2. 与真正的传统曲率算法比较</h2>',
      f'<p>对照为 Aphros 和 SimLiquid 的原生粒子曲率法（particles），曲率对照并非通量用的 PLIC。下列误差统一在两套传统实现都返回有效结果的 <b>{native_count:,}/{total:,}</b> 个样本上比较；全体失败数与网络全测试误差分别保留。</p>',
      table(['方法','共同有效样本上的 q 误差','全测试有效预测数'],refrows),
      '<h2>3. 数据一直在 GPU 时，时间与精度怎样？</h2><p>只计已准备好的单步曲率推理；不计 CPU↔GPU 传输。CPU 两套传统方法各测 1、4、8 线程，每组选择实测最快者；GPU 保留三次训练。时间为共享 GPU 条件下的实测，首次模型加载和图准备另列。</p>',
      figure('accuracy_time','左、右分别为一次 4,096 与 65,536 个位置的预测。横轴为推理毫秒数，纵轴为同一有效子集的 q 误差，越靠左下越好。颜色表示样本量，形状表示窗口。'),
      table(['单次位置数','窗口','训练几何数','GPU ms','最快 CPU ms','GPU速度比','网络 q 误差','CPU q 误差','三次共同子集均达标'],timerows),
      details('全部 12 个 CPU 实测组合',table(['单次位置数','实现','线程','典型 ms','q 误差','全体覆盖率'],native_rows)),
      details('模型首次准备时间：不计入上表热调用',table(['单次位置数','窗口','训练几何数','训练编号','加载、预热和图准备 s'],initrows)),
      '<h2>4. 网格加密是否改善？</h2><p>下面复用此前已看过的固定物理几何，作为开发诊断，不当作新的盲测。物理曲率误差和上面的 q 误差分别报告；前者换算时需要除以格宽。</p>',
      figure('physical_refinement','两列分别为 3×3 与 5×5；横轴是网格每边格数，纵轴是共同有效样本上的物理曲率误差。仅使用预设评价范围内的样本，不用 q 的缩放掩盖物理误差。'),
      '<h2>训练预算与完整记录</h2>',
      f'<p>每个模型训练 {STEPS:,} 次更新，每批 {BATCH:,} 个几何，共看 {STEPS*BATCH:,} 个样本位置；打乱后不放回遍历，10M 每个几何都实际参与训练。小数据池因此被重复更多次。共有 {later}/18 个模型的最佳验证权重出现在最后 20% 更新区间；本次结果属于固定更新预算，不能据此宣称所有模型都已充分收敛。</p>',
      details('全部 18 个模型的独立测试结果',table(['窗口','独立训练几何','训练编号','最佳验证更新','全体q误差','圆形q误差','局部图形q误差','平面q误差','弱非零q误差','中等q误差','较大q误差'],[[f"{r['stencil']}×{r['stencil']}",f"{r['training_geometries']:,}",r['seed']-4100,r['best_step'],*[fmt(r[k]) for k in list(individual[0])[4:]]] for r in individual])),
      '<p>几何积分与曲率公式只用于离线生成正确答案。运行网络时仅输入体积分数窗口，没有高度、法线、几何曲率特征、SVD 平面模块或几何回退。</p>',
      '<h2>数据、图表与代码下载</h2><p>图像、PDF、结果数据和代码均内嵌在这个 HTML 中，断网可以查看与下载。</p>']
    for filename,label in [('data_scaling_summary.csv','样本量对照 CSV'),('all_models_blind.csv','18 模型完整 CSV'),('blind_results.json','全部分层误差与失败记录'),('timing_complete.json','全部原始计时与共享负载记录'),('development_refinement.json','物理网格开发诊断'),('split_independence.json','独立几何与数据分割检查'),('protocol.json','事先固定的实验设置'),('generate_data.py','数据生成代码'),('train.py','训练代码'),('evaluate.py','精度评估代码'),('timing.py','计时代码'),('report.py','绘图和报告代码'),('study_common.py','共用设置')]:parts.append(attach(R/filename,label))
    if (R/'coverage_results.json').exists():
        parts.extend([attach(R/'coverage_results.json','固定状态划分的完整覆盖率'),attach(R/'coverage_protocol.json','覆盖率定义与范围'),attach(R/'coverage.py','覆盖率计算代码')])
    parts.append('<h2>数据划分</h2>'+table(['用途','不同基础几何数','说明'],[['训练','10,000,000','13.1万、1M、10M为嵌套子集，不相加计数'],['验证','131,072','独立生成，仅用于选择权重'],['最终测试','131,072','18个模型权重固定后生成，未参与选择'],['旧物理网格','原固定数据','仅作开发诊断，不称为新的独立测试']]))
    css='*{box-sizing:border-box}body{margin:30px auto;padding:0 24px 40px;max-width:1250px;color:#20384c;font:16px/1.8 system-ui,"Microsoft YaHei",sans-serif}h1{font-size:32px;line-height:1.4}h2{font-size:24px;border-top:1px solid #d4e2ed;padding-top:24px;margin-top:30px}.lead{padding:12px 22px;background:#f0f6fb;border-left:4px solid #86b6d8}p{max-width:1000px}.small,figcaption{font-size:14px;color:#536b7c}figure{margin:24px 0}img{width:100%;height:auto}table{border-collapse:collapse;width:100%;font-size:13px;font-variant-numeric:tabular-nums}th,td{white-space:nowrap;padding:9px 12px;border-bottom:1px solid #d7e5ee;text-align:left}th{background:#eaf3f9;position:sticky;top:0}.tablebox{overflow:auto;max-height:560px;border:1px solid #d4e2ed;margin:14px 0}details{padding:12px 16px;border:1px solid #d4e2ed;margin:16px 0}summary{cursor:pointer;font-weight:600}.download{display:inline-block;color:#155b96;border:1px solid #d4e2ed;padding:5px 10px;margin:5px;font-size:13px;text-decoration:none}@media(max-width:650px){body{padding:0 16px 30px}h1{font-size:27px}h2{font-size:22px}}'
    doc='<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>10M 纯网络曲率数据量实验</title><style>'+css+'</style></head><body>'+''.join(parts)+'</body></html>'
    target=R/'report.html';target.write_text(doc,encoding='utf-8');delivered=W/'output/html/NeuralVOF-curvature-10M.html';delivered.parent.mkdir(exist_ok=True);delivered.write_text(doc,encoding='utf-8')
    write(R/'summary.json',dict(state='complete',groups=aggregate,training_base_counts=COUNTS,models=18,independent_test_samples=total,native_common_samples=native_count,
      fixed_update_budget=STEPS,best_in_last20_percent=later,pure_neural=True,no_H2D_D2H_in_GPU_time=True,reported_data='full original records and all seeds retained'))
    write(R/'report_complete.json',dict(state='complete_for_root_review',path=str(target.relative_to(W)),offline_HTML=str(delivered.relative_to(W)),figures=4 if coverage_parts else 3,tables_preserved=True,all_seeds_included=True,not_yet_visual_reviewed=True))
    state(state='report_ready_for_review',report=str(target.relative_to(W)))

if __name__=='__main__':
    try:main()
    except BaseException as e:write(R/'report_failure.json',dict(state='failed',error=repr(e),traceback=traceback.format_exc(),updated=now()));raise
