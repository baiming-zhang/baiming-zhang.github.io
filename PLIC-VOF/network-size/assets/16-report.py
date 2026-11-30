"""Depth/width results for people:all seeds,budgets,fit errors and GPU-resident cost."""
from pathlib import Path
import os,json,csv,base64,html
os.environ.setdefault('MPLBACKEND','Agg')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from study import R,W,SEEDS,read,write
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.linewidth':.7,'savefig.dpi':210,'xtick.direction':'out','ytick.direction':'out'})
BLUE='#397FB5';DARK='#174A73';LIGHT='#B9D9EF';GRAY='#999890'

def main():
    e=read(R/'evaluation_complete.json');t=read(R/'timing_complete.json');train=read(R/'training_complete.json');groups=[];figs=R/'figures';figs.mkdir(exist_ok=True)
    for g in train['groups']:
        cfg=g['config']
        for budget in [24000,96000]:
            rr=[r for r in e['records'] if r['config']['id']==cfg['id'] and r['budget']==budget]
            tt=[r for r in t['records'] if r['config']['id']==cfg['id'] and r['budget']==budget and r['batch']==65536]
            assert len(rr)==3 and len(tt)==3
            groups.append(dict(**cfg,budget=budget,train_mae=float(np.mean([r['train_probe']['all']['mae'] for r in rr])),
               validation_mae=float(np.mean([r['validation']['all']['mae'] for r in rr])),test_mae=float(np.mean([r['fresh_test']['all']['mae'] for r in rr])),
               test_mae_seed_sd=float(np.std([r['fresh_test']['all']['mae'] for r in rr],ddof=1)),
               common_mae=float(np.mean([r['common_native_test']['all']['mae'] for r in rr])),
               plane_mae=float(np.mean([r['fresh_test']['plane']['mae'] for r in rr])),weak_mae=float(np.mean([r['fresh_test']['weak_nonzero']['mae'] for r in rr])),
               high_mae=float(np.mean([r['fresh_test']['R4_8']['mae'] for r in rr])),inference_ms_65536=float(np.mean([r['metrics']['median_ms'] for r in tt])),
               timed_common_mae_65536=float(np.mean([r['q_mae_common'] for r in tt])),
               best_steps=[r['best_step'] for r in rr]))
    def get(k,depth,width,budget):return next(g for g in groups if g['stencil']==k and g['depth']==depth and g['width']==width and g['budget']==budget)
    def selected(k,budget):
        s=next(x for x in e['selection'] if x['stencil']==k and x['budget']==budget)
        return next(g for g in groups if g['id']==s['config'] and g['budget']==budget)
    fastest_CPU=min([r for r in t['CPU_records'] if r['batch']==65536],key=lambda r:r['metrics']['median_ms']);findings=[]
    for k in [3,5]:
        anchor=next(g for g in groups if g['stencil']==k and 'original_anchor' in g['roles'] and g['budget']==24000);long=next(g for g in groups if g['id']==anchor['id'] and g['budget']==96000);best=selected(k,96000)
        findings.append(dict(stencil=k,anchor=anchor,longer_anchor=long,validation_selected=best,
          longer_only_error_reduction_percent=100*(1-long['test_mae']/anchor['test_mae']),
          selected_error_reduction_vs_original24k_percent=100*(1-best['test_mae']/anchor['test_mae']),
          selected_error_reduction_vs_original96k_percent=100*(1-best['test_mae']/long['test_mae']),
          selected_inference_cost_ratio=best['inference_ms_65536']/long['inference_ms_65536'],
          same_input_GPU_speedup_vs_fastest_CPU=fastest_CPU['metrics']['median_ms']/best['inference_ms_65536'],
          same_input_error_reduction_vs_fastest_CPU_percent=100*(1-best['timed_common_mae_65536']/fastest_CPU['q_mae_common']),
          plane_reduction_vs_original96k_percent=100*(1-best['plane_mae']/long['plane_mae']),
          weak_reduction_vs_original96k_percent=100*(1-best['weak_mae']/long['weak_mae']),
          strong_R4_8_reduction_vs_original96k_percent=100*(1-best['high_mae']/long['high_mae'])))
    write(R/'summary.json',dict(state='complete',findings=findings,groups=groups,native=e['native'],fresh_test_samples=e['test_samples'],common_native_samples=e['common_native_samples'],
       CPU_records=t['CPU_records'],all_configs=17,seeds=3,budgets=[24000,96000],no_test_model_selection=True,scope='Local curvature;neither flux retraining nor full coupled simulation',convergence_not_assumed=True))
    fields=[key for key in groups[0] if key not in ['roles','best_steps']]
    with (R/'group_summary.csv').open('w',newline='',encoding='utf-8-sig') as f:
        out=csv.DictWriter(f,fieldnames=fields);out.writeheader();out.writerows([{key:g[key] for key in fields} for g in groups])
    fig,axes=plt.subplots(2,2,figsize=(11,5.8));fig.subplots_adjust(left=.09,right=.84,bottom=.12,top=.96,wspace=.4,hspace=.43)
    for row,k in enumerate([3,5]):
        for budget,col,style in [(24000,LIGHT,'o--'),(96000,DARK,'s-')]:
            a=axes[row,0];rr=[get(k,2,w,budget) for w in [96,192,384]];a.errorbar([96,192,384],[x['test_mae'] for x in rr],yerr=[x['test_mae_seed_sd'] for x in rr],fmt=style,color=col,markersize=3,capsize=2,label=f'{budget//1000}k updates')
            a=axes[row,1];rr=[get(k,d,192,budget) for d in [1,2,4,8]];a.errorbar([1,2,4,8],[x['test_mae'] for x in rr],yerr=[x['test_mae_seed_sd'] for x in rr],fmt=style,color=col,markersize=3,capsize=2,label=f'{budget//1000}k updates')
        axes[row,0].set_xticks([96,192,384]);axes[row,0].set_xlabel('Width (units per hidden layer)');axes[row,1].set_xticks([1,2,4,8]);axes[row,1].set_xlabel('Hidden layers (width192)')
        for a in axes[row]:a.set_yscale('log');a.set_ylabel(f'{k}×{k} curvature MAE')
    handles,labels=axes[-1,-1].get_legend_handles_labels();fig.legend(handles,labels,loc='center left',bbox_to_anchor=(.85,.5),frameon=False,fontsize=9)
    for i,a in enumerate(axes.flat):a.text(-.13,1.03,chr(97+i),transform=a.transAxes,fontweight='bold',fontsize=11)
    fig.savefig(figs/'depth_width.png');plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(10.5,3.4));fig.subplots_adjust(left=.09,right=.84,bottom=.22,top=.94,wspace=.5)
    colors={1:LIGHT,2:'#7FAFD1',4:BLUE,8:DARK}
    for a,k in zip(axes,[3,5]):
        for budget,fill in [(24000,False),(96000,True)]:
            for depth in [1,2,4,8]:
                rr=[g for g in groups if g['stencil']==k and g['depth']==depth and g['budget']==budget]
                a.scatter([r['inference_ms_65536'] for r in rr],[r['timed_common_mae_65536'] for r in rr],s=[20+r['width']/8 for r in rr],facecolors=colors[depth] if fill else 'none',edgecolors=colors[depth],linewidths=1)
        for backend,marker in [('aphros','X'),('simliquid','+')]:
            native=min([r for r in t['CPU_records'] if r['backend']==backend and r['batch']==65536],key=lambda r:r['metrics']['median_ms'])
            a.scatter([native['metrics']['median_ms']],[native['q_mae_common']],marker=marker,s=65,color='#5E666D',linewidths=1.3)
        a.set_xscale('log');a.set_yscale('log');a.set_xlabel('Single-step inference,65,536 queries (ms)');a.set_ylabel(f'{k}×{k} common-support MAE')
    from matplotlib.lines import Line2D
    handles=[Line2D([],[],marker='o',linestyle='none',color=c,label=f'{d} layer'+('' if d==1 else 's')) for d,c in colors.items()]+[Line2D([],[],marker='o',linestyle='none',markerfacecolor='none',color=GRAY,label='24k updates'),Line2D([],[],marker='o',linestyle='none',color=GRAY,label='96k updates'),Line2D([],[],marker='X',linestyle='none',color='#5E666D',label='Aphros CPU'),Line2D([],[],marker='+',linestyle='none',color='#5E666D',label='SimLiquid CPU')]
    axes[-1].legend(handles=handles,loc='center left',bbox_to_anchor=(1.02,.5),frameon=False,fontsize=8)
    for i,a in enumerate(axes):a.text(-.13,1.03,chr(97+i),transform=a.transAxes,fontweight='bold',fontsize=11)
    fig.savefig(figs/'accuracy_time.png');plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(10.5,3.2));fig.subplots_adjust(left=.09,right=.79,bottom=.2,top=.95,wspace=.72)
    for a,k in zip(axes,[3,5]):
        anchor=next(g for g in groups if g['stencil']==k and 'original_anchor' in g['roles']);ids=list(dict.fromkeys([anchor['id'],selected(k,96000)['id'],f's{k}_d2_w384']))
        for name,col in zip(ids,[GRAY,DARK,LIGHT]):
            curves=[read(R/'groups'/name/f'seed{s}_curve.json') for s in SEEDS];data=[{x['update']:x['validation']['all']['mae'] for x in curve} for curve in curves];updates=sorted(set(data[0])&set(data[1])&set(data[2]));cfg=next(g for g in groups if g['id']==name)
            a.plot(np.array(updates)/1000,np.mean([[d[u] for u in updates] for d in data],axis=0),color=col,label=f"{cfg['depth']} layers,width{cfg['width']}")
        a.axvline(24,color='#B8C4CE',ls='--',lw=.8);a.set_yscale('log');a.set_xlabel('Training updates (thousands)');a.set_ylabel(f'{k}×{k} validation MAE');a.legend(loc='center left',bbox_to_anchor=(1.01,.5),frameon=False,fontsize=7)
    fig.savefig(figs/'training_curves.png');plt.close(fig)
    def img(name):return '<img src="data:image/png;base64,'+base64.b64encode((figs/(name+'.png')).read_bytes()).decode()+'" alt="'+name+'">'
    def table(headers,rows):return '<div class="scroll"><table><thead><tr>'+''.join('<th>'+html.escape(str(x))+'</th>' for x in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+html.escape(str(v))+'</td>' for v in row)+'</tr>' for row in rows)+'</tbody></table></div>'
    def name(g):return f"{g['stencil']}×{g['stencil']}，{g['depth']}层，每层{g['width']}个单元"
    css='body{font:16px/1.75 system-ui,"Microsoft YaHei",sans-serif;color:#20313e;background:#f3f7fa;margin:0}main{max-width:1120px;margin:auto;background:white;padding:36px}h1{font-size:30px;line-height:1.35}h2{font-size:22px;color:#174a73;margin-top:34px}.lead{padding:18px 22px;background:#edf5fb;border-left:4px solid #397fb5}img{width:100%;height:auto}figure{margin:25px 0}figcaption,.note{font-size:14px;color:#536774}table{border-collapse:collapse;width:100%;font-size:14px;white-space:nowrap}th,td{padding:9px 11px;border-bottom:1px solid #dce6ee;text-align:right}th:first-child,td:first-child{text-align:left}th{background:#edf5fb;color:#174a73}.scroll{overflow-x:auto}a{color:#246799}details{margin-top:20px}@media(max-width:650px){main{padding:20px 16px}h1{font-size:25px}}'
    controlled5=next(g for g in groups if g['stencil']==5 and 'matched_parameters' in g['roles'] and g['depth']==4 and g['budget']==96000);base5=next(f['longer_anchor'] for f in findings if f['stencil']==5)
    text=['<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>曲率网络：深度与宽度消融</title><style>'+css+'</style><main><h1>曲率网络：结构与训练预算的影响</h1><div class="lead">',
      f"<p><strong>在这套局部几何基准上，加深网络和延长训练都有效。</strong>5×5的约3.9万参数四层对照，相比相近参数量、相同训练预算的原两层网络，误差低{100*(1-controlled5['test_mae']/base5['test_mae']):.1f}%；在同一批65,536条输入上，比最快已测原生CPU曲率方法误差低{100*(1-controlled5['timed_common_mae_65536']/fastest_CPU['q_mae_common']):.1f}%，GPU驻留推理快{fastest_CPU['metrics']['median_ms']/controlled5['inference_ms_65536']:.1f}倍。更大的八层网络还能降低误差，但自身推理耗时也更高。</p>",
      '<p>固定同一批10M训练几何，只改网络大小和训练更新次数；不使用几何先验。17种配置、每种3个种子，同时保留24,000次和96,000次更新的结果。</p><details><summary>验证选定大网络的具体结果</summary>']
    def change(value):return ('降低' if value>=0 else '增加')+f'{abs(value):.1f}%'
    for f in findings:
        b=f['validation_selected'];text.append(f"<p><strong>{f['stencil']}×{f['stencil']}：</strong>按验证集选出的网络是{name(b)}。在新独立测试上，相对原网络的24k结果，误差{change(f['selected_error_reduction_vs_original24k_percent'])}；相对同样延长至96k的原网络，误差{change(f['selected_error_reduction_vs_original96k_percent'])}。其GPU推理耗时是延长训练后的原网络的{f['selected_inference_cost_ratio']:.2f}倍。</p>")
        text.append(f"<p>与本轮最快的已测原生CPU曲率方法相比，在相同65,536条输入上，这个网络的GPU驻留推理快<strong>{f['same_input_GPU_speedup_vs_fastest_CPU']:.1f}倍</strong>，平均误差低<strong>{f['same_input_error_reduction_vs_fastest_CPU_percent']:.1f}%</strong>。这里只代表这套局部几何基准，不把它当成完整流体模拟的结论。</p>")
    text.append('</details></div><h2>这次到底改了什么</h2><p>深度指隐藏层数，测试1、2、4、8层；宽度指每个隐藏层的单元数，在两层网络上测试96、192、384。另加参数量约3.9万的深层对照，区分“层数更多”和“参数更多”。激活函数、对称处理、输入VOF、损失和数据顺序均不变。原3×3、5×5网络已完成的24k状态直接复用，之后继续训练。</p><p>延长阶段为所有网络统一增加72k次更新，并使用预先固定的学习率日程。96k相当于平均看过训练银行约19.7遍，仍需结合曲线判断是否稳定，不能仅凭达到这个次数就叫收敛。</p>')
    hardware=read(R/'hardware.json');cpu_name=hardware['CPU'].replace('(R)','').replace('(TM)','');text.append('<p class="note">实验设备：'+html.escape(hardware['GPU'])+'；CPU为'+html.escape(cpu_name)+'，测试1、4、8个固定逻辑核。网络使用FP32、关闭TF32；传统曲率程序按原实现使用双精度，接收相同的原始FP32体积分数值。</p>')
    primary=[]
    for f in findings:
        for role,g in [('原网络24k',f['anchor']),('原网络96k',f['longer_anchor']),('验证选择96k',f['validation_selected'])]:primary.append([role,name(g),f"{g['train_mae']*1e3:.3f}",f"{g['validation_mae']*1e3:.3f}",f"{g['test_mae']*1e3:.3f}",f"{g['inference_ms_65536']:.3f}"])
    text.append('<h2>把训练误差和新测试误差放在一起</h2><p>下表三种误差都是同一个无量纲曲率q的MAE，单位均为×10⁻³。训练误差来自固定131,072条训练样本探针，验证和新测试各131,072条。推理时间只含GPU驻留的单步曲率预测，不含CPU/GPU数据传输。</p>'+table(['对照','网络','训练误差','验证误差','新测试误差','65,536查询耗时/ms'],primary))
    text.append('<p>同分布的训练探针、验证和新测试误差接近；这批结果没有出现训练拟合很好、独立测试却明显变差的情况。延长训练和改变结构都能降低误差，不能把原来的误差平台直接归因于样本数量。</p>')
    native=e['native']['aphros']['common']['all']['mae'];text.append(f'<p class="note">传统曲率算法在共同有效的{e["common_native_samples"]:,}条新测试查询上MAE为{native*1e3:.3f}×10⁻³；完整输出的失败数保留在原始记录。与传统方法的比较必须使用相同共同有效子集，不将其失败填成零误差。</p>')
    text.append('<figure>'+img('depth_width')+'<figcaption>左列固定两层改变宽度，右列固定宽度192改变深度；上行为3×3，下行为5×5。点为3个种子的平均新测试MAE，误差棒为种子间标准差，两个训练预算均完整保留。</figcaption></figure>')
    matched=[g for g in groups if 'matched_parameters' in g['roles']]
    text.append('<h2>参数差不多时，深一些是否仍然更好</h2>'+table(['网络','参数量','更新次数','新测试MAE ×10⁻³','平面MAE ×10⁻³','小非零曲率MAE ×10⁻³','GPU耗时/ms'],[[name(g),f"{g['parameters']:,}",f"{g['budget']:,}",f"{g['test_mae']*1e3:.3f}",f"{g['plane_mae']*1e3:.3f}",f"{g['weak_mae']*1e3:.3f}",f"{g['inference_ms_65536']:.3f}"] for g in matched]))
    text.append(f"<p>同样约3.9万参数、同样96k更新，5×5四层网络比原两层误差低<strong>{100*(1-controlled5['test_mae']/base5['test_mae']):.1f}%</strong>，说明收益并非只来自参数数量。这个四层对照在65,536条同输入上，比最快已测CPU快<strong>{fastest_CPU['metrics']['median_ms']/controlled5['inference_ms_65536']:.1f}倍</strong>，误差低<strong>{100*(1-controlled5['timed_common_mae_65536']/fastest_CPU['q_mae_common']):.1f}%</strong>。同参数规模下，八层窄网络在本轮预算内反而不如四层，深度与宽度需要配合。</p>")
    text.append('<h2>小曲率变好，会不会牺牲强曲率？</h2>')
    for f in findings:text.append(f"<p>{f['stencil']}×{f['stencil']}的验证选定网络，相对同为96k预算的原网络，平面误差{change(f['plane_reduction_vs_original96k_percent'])}，小非零曲率误差{change(f['weak_reduction_vs_original96k_percent'])}，局部半径4–8格的强曲率误差{change(f['strong_R4_8_reduction_vs_original96k_percent'])}。本次这些分组均有改善。</p>")
    bins=['plane','R_ge512','R128_512','R32_128','R8_32','R4_8'];stratum_rows=[]
    for f in findings:
        for role,g in [('原网络96k',f['longer_anchor']),('验证选择96k',f['validation_selected'])]:
            rr=[r for r in e['records'] if r['config']['id']==g['id'] and r['budget']==96000];stratum_rows.append([f"{f['stencil']}×{f['stencil']} {role}"]+[f"{np.mean([r['fresh_test'][key]['mae'] for r in rr])*1e3:.3f}" for key in bins])
    text.append('<details><summary>各局部曲率范围的完整对照（MAE ×10⁻³）</summary>'+table(['网络','平面','等效半径≥512格','128–512格','32–128格','8–32格','4–8格'],stratum_rows)+'<p class="note">半径为局部等效曲率半径|1/q|；非圆曲线也按这个局部量分组，不代表整个结构都是圆。</p></details>')
    text.append('<figure>'+img('accuracy_time')+'<figcaption>网络点为3种子的平均误差与平均GPU驻留耗时；左为3×3，右为5×5。空心为24k，实心为96k；点大小随宽度增加。CPU点是两种原生曲率算法各自最快的已测核数。所有点都使用同一批65,536条新测试输入、同一共同有效子集，横纵轴均为对数。GPU不含主机传输；CPU固定核心且两者预热规则相同，保留共享系统负载的限制。</figcaption></figure>')
    text.append('<details><summary>同输入CPU计时：全部核数与失败计数</summary>'+table(['原生曲率算法','查询数','固定核数','中位耗时/ms','共同子集MAE ×10⁻³','非有限输出数'],[[{'aphros':'Aphros','simliquid':'SimLiquid'}[r['backend']],f"{r['batch']:,}",r['workers'],f"{r['metrics']['median_ms']:.3f}",f"{r['q_mae_common']*1e3:.3f}",r['failures']] for r in t['CPU_records']])+'<p class="note">同输入CPU复测是在新测试生成和正式计时前登记的补充；原有历史计时仍保留，不拿历史最快值替代本轮测量。这里的传统基准是曲率算法，不是PLIC通量。</p></details>')
    text.append('<figure>'+img('training_curves')+'<figcaption>验证集学习曲线：原网络、按验证集选出的96k网络及两层宽384网络；重合配置仅画一次。虚线为24k预算边界。图用于判断是否仍在改善；不根据新测试结果选择曲线。</figcaption></figure>')
    text.append('<details><summary>全部配置与两个预算的数据</summary>'+table(['网络','参数量','预算','训练MAE ×10⁻³','新测试MAE ×10⁻³','种子标准差 ×10⁻³','GPU耗时/ms'],[[name(g),f"{g['parameters']:,}",f"{g['budget']:,}",f"{g['train_mae']*1e3:.3f}",f"{g['test_mae']*1e3:.3f}",f"{g['test_mae_seed_sd']*1e3:.3f}",f"{g['inference_ms_65536']:.3f}"] for g in groups])+'</details>')
    text.append('<details><summary>完整数据与复现代码</summary>')
    for filename in ['protocol.json','timing_extension_protocol.json','hardware.json','group_summary.csv','summary.json','evaluation_complete.json','timing_complete.json','selection_before_test.json','split_independence.json','study.py','evaluate.py','timing.py','report.py','pipeline.py']:
        blob=(R/filename).read_bytes();text.append('<p><a download="'+filename+'" href="data:application/octet-stream;base64,'+base64.b64encode(blob).decode()+'">'+filename+'</a></p>')
    text.append('</details><h2>数据划分</h2>'+table(['用途','独立几何数','是否用于选权重'],[['训练银行','10,000,000','用于训练'],['训练探针','131,072（来自训练银行）','只检查拟合'],['验证集','131,072','是'],['新独立测试','131,072','否；全部权重冻结后生成']])+'<p class="note">新测试按完整父几何参数检查与训练、验证及旧诊断测试的重叠；不把相位、轴交换等增广当成新的独立几何。这里测试局部曲率算子，不代表完整流体模拟已经验证。</p></main></html>')
    doc=''.join(text);(R/'report.html').write_text(doc,encoding='utf-8');dest=W/'output/html/NeuralVOF-network-size.html';dest.write_text(doc,encoding='utf-8');write(R/'report_complete.json',dict(state='awaiting_root_visual_review',html=str(dest),figures=3,tables=doc.count('<table>'),configurations=17,selected_snapshots=len(e['records']),offline_single_HTML=True));print('Size report ready for root review')

if __name__=='__main__':main()
