"""Compact readable failure atlas,with actual VOF inputs and frozen errors."""
from pathlib import Path
import os,json,csv,base64,html
os.environ.setdefault('MPLBACKEND','Agg')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
R=Path(__file__).resolve().parent;W=R.parent
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.linewidth':.7,'xtick.direction':'out','ytick.direction':'out','savefig.dpi':210,'pdf.fonttype':42})
LIGHT='#B9D9EF';BLUE='#397FB5';DARK='#174A73';GRAY='#9A9994'

def main():
    s=json.loads((R/'analysis.json').read_text());rows=list(csv.DictReader((R/'strata.csv').open(encoding='utf-8-sig')));examples=json.loads((R/'examples.json').read_text());out=R/'figures';out.mkdir(exist_ok=True)
    def find(op,ds,k,axis,label):
        return next(r for r in rows if r['operator']==op and r['dataset']==ds and r['stencil']==str(k) and r['baseline']=='aphros' and r['axis']==axis and r['label']==label)
    labels=['plane','R>=512','R128-512','R32-128','R8-32','R4-8'];xx=np.arange(len(labels));ticks=['Plane',r'$\geq512$','128–512','32–128','8–32','4–8']
    fig,ax=plt.subplots(2,2,figsize=(12.2,5.8));fig.subplots_adjust(left=.14,right=.85,bottom=.12,top=.96,wspace=.55,hspace=.53)
    for k,col in [(3,LIGHT),(5,DARK)]:
        rr=[find('curvature','mixed_10M_test',k,'q_radius',l) for l in labels]
        ax[0,0].plot(xx,[float(r['neural_mae'])*1000 for r in rr],'o-',color=col,label=f'{k}×{k}',markersize=3)
        ax[0,1].plot(xx,[float(r['loss_query_percent']) for r in rr],'o-',color=col,label=f'{k}×{k}',markersize=3)
    rr=[find('curvature','mixed_10M_test',5,'q_radius',l) for l in labels]
    ax[0,0].plot(xx,[float(r['native_mae'])*1000 for r in rr],'s--',color=GRAY,label='Traditional',markersize=3)
    for a in ax[0]:a.set_xticks(xx,ticks,fontsize=8);a.set_xlabel(r'Local curvature radius $|1/q|$ (cells)')
    ax[0,0].set_ylabel(r'Curvature MAE ($10^{-3}$)');ax[0,1].set_ylabel('Queries with larger error (%)');ax[0,1].set_ylim(0,105)
    labels2=['Random circles','Physical circles','Ellipses','Weak sine'];rr=[find('flux','circle',5,'all','all')]+[find('flux','physical',5,'family',str(v)) for v in [0,1,2]]
    yy=np.arange(4);ax[1,0].barh(yy-.17,[float(r['native_mae'])*1e4 for r in rr],height=.3,color=GRAY,label='PLIC');ax[1,0].barh(yy+.17,[float(r['neural_mae'])*1e4 for r in rr],height=.3,color=BLUE,label='Neural')
    ax[1,0].set_yticks(yy,labels2);ax[1,0].invert_yaxis();ax[1,0].set_xlabel(r'Transported-volume MAE ($10^{-4}$)')
    cc=['unseen','1-9','10-99','100+ '];rr=[find('curvature','mixed_10M_test',5,'training_bin',c) for c in cc]
    ax[1,1].plot(np.arange(4),[float(r['neural_mae'])*1000 for r in rr],'o-',color=DARK,label='Neural 5×5',markersize=3)
    ax[1,1].plot(np.arange(4),[float(r['native_mae'])*1000 for r in rr],'s--',color=GRAY,label='Traditional',markersize=3)
    ax[1,1].set_xticks(np.arange(4),['0','1–9','10–99','100+']);ax[1,1].set_xlabel('Training geometries in the same parameter bin');ax[1,1].set_ylabel(r'Curvature MAE ($10^{-3}$)')
    for i,a in enumerate(ax.flat):
        a.text(-.12,1.04,chr(97+i),transform=a.transAxes,fontweight='bold',fontsize=11);a.legend(loc='center left',bbox_to_anchor=(1.01,.5),frameon=False,fontsize=8);a.spines['right'].set_visible(True);a.spines['top'].set_visible(True)
    fig.savefig(out/'failure_profiles.png');fig.savefig(out/'failure_profiles.pdf');plt.close(fig)
    cmap=LinearSegmentedColormap.from_list('water',['#FFFFFF','#B9D9EF','#397FB5','#174A73'])
    fig,axes=plt.subplots(2,4,figsize=(10.6,5.5));fig.subplots_adjust(left=.055,right=.89,top=.95,bottom=.09,wspace=.27,hspace=.4)
    for i,(a,e) in enumerate(zip(axes.flat,examples)):
        x=np.array(e['x']);k=len(x);im=a.imshow(x,vmin=0,vmax=1,cmap=cmap,extent=(-k/2,k/2,-k/2,k/2),origin='upper',interpolation='nearest')
        a.set_aspect('equal');a.set_xticks(np.arange(-(k//2),k//2+1));a.set_yticks(np.arange(-(k//2),k//2+1));a.tick_params(labelsize=7)
        a.set_xticks(np.arange(-k/2,k/2+.1),minor=True);a.set_yticks(np.arange(-k/2,k/2+.1),minor=True);a.grid(which='minor',color='#D2DCE4',linewidth=.4);a.tick_params(which='minor',length=0)
        a.add_patch(Rectangle((-.5,-.5),1,1,fill=False,edgecolor='#142F42',linewidth=1.4))
        for r in range(k):
            for c in range(k):a.text(c-k//2,k//2-r,f'{x[r,c]:.2f}',ha='center',va='center',fontsize=6.6,color='white' if x[r,c]>.67 else '#20313E')
        a.text(-.12,1.05,chr(97+i),transform=a.transAxes,fontweight='bold',fontsize=11)
        if i//4==1:a.set_xlabel(r'$x/h$',labelpad=1)
        if i%4==0:a.set_ylabel(r'$y/h$',labelpad=1)
    cax=fig.add_axes([.925,.22,.014,.56]);cb=fig.colorbar(im,cax=cax);cb.set_label('Liquid volume fraction');cb.set_ticks([0,.5,1])
    fig.savefig(out/'actual_vof_examples.png');fig.savefig(out/'actual_vof_examples.pdf');plt.close(fig)
    def img(name):return '<img alt="'+name+'" src="data:image/png;base64,'+base64.b64encode((out/(name+'.png')).read_bytes()).decode()+'">'
    def tbl(headers,data):return '<div class="scroll"><table><thead><tr>'+''.join('<th>'+html.escape(str(h))+'</th>' for h in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+str(v)+'</td>' for v in row)+'</tr>' for row in data)+'</tbody></table></div>'
    cf=[find('curvature','mixed_10M_test',5,'q_radius',l) for l in labels]
    curv_table=tbl(['局部形状 / 等效半径','样本数','5×5误差 ×10⁻³','传统误差 ×10⁻³','误差倍数','网络误差更大的样本'],[[t,f"{int(r['samples']):,}",f"{float(r['neural_mae'])*1000:.3f}",f"{float(r['native_mae'])*1000:.3f}",f"{float(r['error_ratio']):.2f}×",f"{float(r['loss_query_percent']):.1f}%"] for t,r in zip(['平面','≥512格','128–512格','32–128格','8–32格','4–8格'],cf)])
    fr=[find('flux','circle',5,'all','all')]+[find('flux','physical',5,'family',str(v)) for v in [0,1,2]]
    flux_table=tbl(['测试形状','查询数','网络误差 ×10⁻⁴','PLIC误差 ×10⁻⁴','误差倍数','网络误差更大的查询'],[[t,f"{int(r['samples']):,}",f"{float(r['neural_mae'])*1e4:.3f}",f"{float(r['native_mae'])*1e4:.3f}",f"{float(r['error_ratio']):.2f}×",f"{float(r['loss_query_percent']):.1f}%"] for t,r in zip(['独立随机圆弧','固定物理圆形','固定物理椭圆','固定物理弱正弦'],fr)])
    example_names={'plane':'平面','circle_R4_8':'半径4–8格圆弧','weak_cubic':'小曲率三次曲线','circle_R128_512':'半径128–512格圆弧','ellipse':'椭圆','weak_sine':'弱正弦界面'}
    et=tbl(['面板','任务 / 形状','中心液量','局部 q','真值','网络预测范围（3种子）','传统预测'],[[chr(97+i),('曲率' if e['operator']=='curvature' else '通量')+f" {e['stencil']}×{e['stencil']} / "+example_names[e['label']],f"{e['centre_fraction']:.3f}",f"{e['q']:.3g}",f"{e['truth']:.6g}",f"{min(e['neural_predictions']):.6g} ～ {max(e['neural_predictions']):.6g}",f"{e['native_prediction']:.6g}"] for i,e in enumerate(examples)])
    grid=tbl(['场景','网格边长','界面查询数','网络误差 / PLIC误差'],[[('单液滴' if e['scene']=='single_drop' else '多液滴'),e['N'],f"{e['active_queries']:,}",f"{e['aphros_neural_over_native']:.4f}×"] for e in s['true_grid_cases']])
    excess=next(r for r in rows if r['operator']=='curvature' and r['stencil']=='5' and r['baseline']=='aphros' and r['axis']=='training_bin' and r['label']=='unseen')
    all5=next(r for r in s['overall'] if r['operator']=='curvature' and r['stencil']==5)
    seen_contribution=100*(1-float(excess['positive_excess_sum'])/all5['positive_excess_sum'])
    css='body{font:16px/1.75 system-ui,"Microsoft YaHei",sans-serif;color:#20313e;background:#f3f7fa;margin:0}main{max-width:1120px;margin:auto;background:white;padding:36px}h1{font-size:30px;line-height:1.35}h2{font-size:22px;margin-top:35px;color:#174a73}p{max-width:92ch}.lead{padding:18px 22px;background:#edf5fb;border-left:4px solid #397fb5}img{width:100%;height:auto}figure{margin:25px 0}figcaption,.note{font-size:14px;color:#536774}table{border-collapse:collapse;width:100%;font-size:14px;white-space:nowrap}th,td{padding:9px 11px;border-bottom:1px solid #dce6ee;text-align:right}th:first-child,td:first-child{text-align:left}th{background:#edf5fb;color:#174a73}.scroll{overflow-x:auto}a{color:#246799}details{margin-top:20px}code{font-size:13px}@media(max-width:650px){main{padding:20px 16px}h1{font-size:25px}}'
    parts=['<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>网络在哪些输入上输给传统算法</title><style>'+css+'</style><main>',
      '<h1>网络在哪些输入上输给传统算法？</h1><div class="lead"><strong>曲率的弱项是平面、小曲率和部分强弯曲输入；通量的总体优势掩盖了固定物理圆形、椭圆子集上的劣势。</strong><p>这次只读取已经冻结的预测，定位失败样本，没有改权重或重跑模拟。曲率采用10M训练的3×3、5×5网络；通量采用已交付的5×5网络。每组保留全部3个种子。</p></div>',
      '<h2>曲率：不是只在“没采到”的地方出错</h2><p>5×5网络总体曲率误差是传统方法的<strong>1.48倍</strong>，3×3是<strong>3.43倍</strong>。平面与几乎平面的区域，5×5仍约为传统方法的2.3–2.4倍；半径4–8格的圆弧也没有全部解决。这里比较的是无量纲曲率 q=κh，不是PLIC通量。</p>',curv_table,
      f'<p>按前一报告固定的每参数64档分区计算，约<strong>{seen_contribution:.1f}%</strong>的5×5正向额外误差，来自训练已经占用的参数区域。“占用”只表示同一个小区域里出现过训练形状，并非训练见过完全相同的输入；这说明不能把失败全部解释为采样空白，也尚不能单独证明网络容量不足。</p>',
      '<h2>通量：平均更好，不等于每类形状都更好</h2><p>随机圆弧整体误差降低约30%，但固定物理圆形、椭圆测试分别约为PLIC的<strong>5.18倍、19.89倍</strong>。椭圆子集的PLIC误差本来很小，所以同时保留绝对误差，避免只看倍数。弱正弦形状整体误差降低约51%。同样叫“圆”，半径、方向、平移和Courant数的分布不同，也会改变结果。</p>',flux_table,
      '<p class="note">“更差的查询占比”比较每个查询的3种子平均绝对误差，不是把3个预测平均成一个新模型。网络可以在多数查询上略差、在少数查询上改善更多，从而总体MAE更低。物理测试跨网格复用了同一组几何，不把每条查询都当成独立形状。</p>',
      '<figure>'+img('failure_profiles')+'<figcaption>a，曲率误差随局部等效半径变化；b，网络误差较大的查询比例；c，通量按形状分组；d，曲率误差按所在训练参数分区的样本数分组。半径以格数计；非圆曲线使用局部等效半径。误差与占用度的关联不是因果结论。</figcaption></figure>',
      '<h2>实际送进网络的数据长这样</h2><p>下图每个数字就是一个网格单元的液体体积分数：0是空，1是满，蓝色越深液体越多；黑框标出需要预测的中心格。这里展示的是实际输入，并未用重建曲线装饰或替代数据。各类样本都从三个种子均输给传统方法的查询中，选误差差值居中的代表，不是全局最坏样本。</p>',
      '<figure>'+img('actual_vof_examples')+'<figcaption>a–d为曲率输入，e–h为通量输入；各格横纵尺度相同。具体形状、真值和预测见下表。通量行还使用Courant数作为输入，完整数据可在下方下载。</figcaption></figure>',et,
      '<h2>真实大网格整体结果也保留</h2><p>已完成的10个真实网格通量场景中，9个的网络平均误差更低；多液滴512网格约高0.02%，接近持平。上面的局部失败并不推翻这些整体结果，但提醒我们不能只用整体均值决定补什么数据。</p>',grid,
      '<h2>这对后续网络大小消融意味着什么</h2><p>先保持数据和分布不变，比较加深、加宽和延长训练后，上述平面、小曲率、圆形、椭圆的弱项有没有改善；同时测GPU驻留推理时间。若训练样本本身也拟合不好，应优先查优化和表达能力；若训练误差很低而新测试误差高，再重点查数据分布和泛化。后续最终验证将使用新生成的独立测试集，不继续拿这些已经分析过的样本挑模型。全程不引入几何先验。</p>']
    distribution_path=R/'shape_distribution_check.json';paired_path=R/'shape_pair_check.json'
    if distribution_path.exists() and paired_path.exists():
        dist=json.loads(distribution_path.read_text());paired=json.loads(paired_path.read_text());random=next(r for r in dist['records'] if r['dataset']=='circle' and r['scope']=='all_resolved')
        angle_table=tbl(['随机圆弧的局部方向（离网格轴）','查询数','网络误差 ×10⁻⁴','PLIC误差 ×10⁻⁴','误差倍数'],[[r['angle']+'°',f"{r['samples']:,}",f"{r['neural_mae']*1e4:.3f}",f"{r['native_mae']*1e4:.3f}",f"{r['ratio']:.2f}×"] for r in random['angle_groups']])
        paired_ellipse=next(r for r in paired['records'] if r['original_shape']=='ellipse');v=paired_ellipse
        pair_table=tbl(['同一局部条件','网络误差 ×10⁻⁴','PLIC误差 ×10⁻⁴','误差倍数'],[['原椭圆',f"{v['original_neural_mae']*1e4:.4f}",f"{v['original_PLIC_mae']*1e4:.4f}",f"{v['original_neural_over_PLIC']:.2f}×"],['局部贴合圆',f"{v['tangent_circle_neural_mae']*1e4:.4f}",f"{v['tangent_circle_PLIC_mae']*1e4:.4f}",f"{v['tangent_circle_neural_over_PLIC']:.2f}×"]])
        change=100*abs(v['tangent_circle_neural_mae']/v['original_neural_mae']-1)
        insert='<h2>不能概括成“圆好，椭圆差”</h2><p>随机圆弧只有35.3%的输入接近网格轴方向（15°内），物理圆形和椭圆测试则全部落在这个范围。同一批随机圆弧按方向分组后，接近轴方向时网络也更差，较斜方向时才更好。方向由实际VOF邻格变化估计，仅用于解释数据；半径、位置和Courant分布也仍有差异，不能凭形状名称归因。</p>'+angle_table+f'<p>又对16个椭圆的{v["queries"]:,}条查询作了配对检查：用同一最近界面点、切线和局部曲率构造贴合圆，保留原来的Courant数、相位和轴交换。网络误差只变化了<strong>{change:.2f}%</strong>，两种形状都约为PLIC的7倍，说明这批失败主要不是“椭圆”这个形状名称造成的。</p>'+pair_table+'<p class="note">配对只使用局部半径4–512格的共同范围，所以不能与上面全尺度椭圆的19.89倍直接当作同一组数字。贴合圆保留局部二阶几何，高阶变化不同；中心液量未强行调整，实测平均差约7×10⁻⁸。生成这些对照使用离线几何，网络推理仍只接收VOF与Courant数。</p>'
        marker='<h2>实际送进网络的数据长这样</h2>';parts=[p.replace(marker,insert+marker) for p in parts]
    parts.append('<details><summary>完整表格、逐查询误差、代表窗口与分析代码</summary><p>传统曲率方法在131,072条测试中有3条非有限输出，原样保留；对比表使用明确的131,069条共同有限输入。通量只统计原定R/h≥4的可分辨范围。没有修改原数据。</p>')
    files=['protocol.json','strata.csv','examples.json','per_query_errors.npz','true_grid_cases.csv','analyze.py','report.py']
    if distribution_path.exists() and paired_path.exists():files+=['shape_distribution_check.json','shape_pair_check.json','shape_pair_data.npz','shape_distribution.py','shape_pair_check.py']
    for file in files:
        blob=(R/file).read_bytes();parts.append('<p><a download="'+file+'" href="data:application/octet-stream;base64,'+base64.b64encode(blob).decode()+'">'+html.escape(file)+'</a></p>')
    parts.append('</details></main></html>');report=''.join(parts);(R/'report.html').write_text(report,encoding='utf-8');dest=W/'output/html/NeuralVOF-failure-cases.html';dest.parent.mkdir(exist_ok=True,parents=True);dest.write_text(report,encoding='utf-8')
    (R/'report_complete.json').write_text(json.dumps(dict(state='awaiting_visual_review',html=str(dest),figures=2,examples=8,full_strata=len(rows),train_bin_positive_excess_seen_percent=seen_contribution),ensure_ascii=False,indent=2))
    print('Readable diagnostic report generated;2 figures,8 actual input examples.')

if __name__=='__main__':main()
