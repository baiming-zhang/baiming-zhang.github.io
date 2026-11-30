"""Synthesize independent agent checks;preserve every previous figure/table below."""
from pathlib import Path
import base64,html,json,re,os
os.environ.setdefault('MPLBACKEND','Agg')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
R=Path(__file__).resolve().parent;W=R.parent

def read(file):return json.loads((R/file).read_text(encoding='utf-8'))
def table(headers,rows):return '<div class="scroll"><table><thead><tr>'+''.join('<th>'+html.escape(str(h))+'</th>' for h in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+str(x)+'</td>' for x in row)+'</tr>' for row in rows)+'</tbody></table></div>'
def embedded(file):return 'data:application/octet-stream;base64,'+base64.b64encode(file.read_bytes()).decode()
def image(file):return '<img alt="实际VOF输入" src="data:image/png;base64,'+base64.b64encode(file.read_bytes()).decode()+'">'

def main():
    support=read('training_support/support_summary.json');source=read('training_support/source_manifest.json');cond=read('conditional_distribution/results.json');audit=read('example_audit/audit.json');floor=read('example_audit/floor_sensitivity.json');direction=read('example_audit/direction.json')
    base=(R/'report.html').read_text(encoding='utf-8');css=re.search(r'<style>(.*?)</style>',base,re.S)[1];background=re.search(r'<main>(.*?)</main>',base,re.S)[1]
    background=re.sub(r'<h1>.*?</h1>','',background,count=1,flags=re.S);background=re.sub(r'<div class="lead">.*?</div>','',background,count=1,flags=re.S)
    examples=audit['examples'];figdir=R/'figures';figdir.mkdir(exist_ok=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.linewidth':.7,'savefig.dpi':210})
    cmap=LinearSegmentedColormap.from_list('water',['#FFFFFF','#B9D9EF','#397FB5','#174A73']);fig,axes=plt.subplots(2,4,figsize=(10.6,5.5));fig.subplots_adjust(left=.055,right=.89,top=.95,bottom=.09,wspace=.27,hspace=.4)
    for i,(a,e) in enumerate(zip(axes.flat,examples)):
        x=np.asarray(e['vof_5x5']);im=a.imshow(x,vmin=0,vmax=1,cmap=cmap,extent=(-2.5,2.5,-2.5,2.5),origin='upper',interpolation='nearest');a.set_aspect('equal');a.set_xticks([-2,0,2]);a.set_yticks([-2,0,2]);a.tick_params(labelsize=7)
        a.set_xticks(np.arange(-2.5,2.6),minor=True);a.set_yticks(np.arange(-2.5,2.6),minor=True);a.grid(which='minor',color='#D2DCE4',linewidth=.4);a.tick_params(which='minor',length=0);a.add_patch(Rectangle((-.5,-.5),1,1,fill=False,edgecolor='#142F42',linewidth=1.4));a.text(-.1,1.04,e['letter'],transform=a.transAxes,fontweight='bold',fontsize=11)
        if i//4==1:a.set_xlabel(r'$x/h$',labelpad=1)
        if i%4==0:a.set_ylabel(r'$y/h$',labelpad=1)
    cax=fig.add_axes([.925,.22,.014,.56]);cb=fig.colorbar(im,cax=cax);cb.set_label('Liquid volume fraction');cb.set_ticks([0,.5,1]);fig.savefig(figdir/'flux_agent_examples.png');plt.close(fig)
    def sr(dataset,family,group='all'):return next(r for r in support['records'] if r['dataset']==dataset and r['family']==family and r['group']==group)
    items=[('随机圆弧',sr('circle','all'),sr('circle','all','within_validation95')),('物理圆形',sr('physical','family_0'),sr('physical','family_0','within_validation95')),('物理椭圆',sr('physical','family_1'),sr('physical','family_1','within_validation95'))]
    st=table(['测试数据','最近训练距离中位数','超出验证距离边界','边界内网络/PLIC误差'],[[label,f"{r['joint_NN_median']:.4f}",f"{r['beyond_validation95_percent']:.2f}%",f"{inside['ratio']:.2f}×"] for label,r,inside in items])
    matchrows=[]
    for m in cond['caliper_matches']:
        target='物理圆形' if m['comparison']=='physical_circle' else '物理椭圆'
        for label,key in [('相近条件的随机圆弧','a'),(target,'b')]:
            v=m[key];matchrows.append([label+'（'+target+'配对）',f"{v['neural_mae']*1e4:.3f}",f"{v['plic_mae']*1e4:.3f}",f"{v['ratio']:.2f}×"])
    mt=table(['共同条件内的输入','网络MAE ×10⁻⁴','PLIC MAE ×10⁻⁴','误差倍数'],matchrows)
    labels={'A':'随机圆弧：网络更好','B':'随机圆弧：干条带微漏','C':'物理圆形：网络更差','D':'椭圆：干条带微漏','E':'椭圆：干条带微漏','F':'椭圆：绝对误差较大','G':'弱正弦：网络更差','H':'弱正弦：网络更好'}
    et=table(['窗口','实际输入特征','局部半径/格','Courant','中心液量','网络误差 ×10⁻⁴','PLIC误差 ×10⁻⁴'],[[e['letter'],labels[e['letter']],f"{e['radius_cells']:.0f}",f"{e['courant']:.3f}",f"{e['centre_fraction']:.3f}",f"{e['neural_mean_abs_error']*1e4:.3g}",f"{e['plic_abs_error']*1e4:.3g}"] for e in examples])
    floorrows=[]
    for e in floor['examples']:
        actual=next(x for x in examples if x['letter']==e['letter']);noeps=np.mean([r['counterfactual_eps0_swept'] for r in e['per_seed']]);floorrows.append([e['letter'],f"{actual['neural_mean_abs_error']:.3g}",f"{noeps:.3g}",f"{e['mean_eps_contribution_percent']:.1f}%"])
    ft=table(['干条带实例','当前微漏','固定权重、仅移除底值的算术结果','底值贡献比例'],floorrows)
    heads=['<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>网络输给PLIC：分布与失败输入</title><style>'+css+'</style><main><h1>网络在哪些输入上输给PLIC：是不是分布的问题？</h1>',
       '<div class="lead"><strong>分布会改变总体谁更好，但这些失败并不主要表现为“远离训练数据”。</strong><p>三个agent分别检查了条件匹配、真实训练支撑和原始输入/实现。相近局部条件下，随机圆弧也会输给PLIC；训练邻近区域仍然失败。另定位到一个具体结构因素：真实应为零通量时，输出的正质量底值会造成微漏；较大的误差还涉及学得的分段液量不准确。</p></div>',
       '<p>本次检测针对已经冻结的<strong>通量网络</strong>：5×5输入、两个隐藏层、每层64个单元，每种子6,864个参数。真实训练来自130,910个旧曲线几何和131,072个新圆几何，两个来源各占一半训练损失；新圆每个几何有16个Courant监督点。这些监督点不算新的独立几何。10M数据及正在运行的深宽消融属于曲率网络，不能用来说明这个通量模型已接受10M训练。</p>',
       '<h2>这些失败输入，训练时真的没见过附近的吗？</h2><p>按实际5×5体积分数与Courant数搜索真实训练库，并计入训练中的相位、反射等价输入。下表距离越小，表示输入越接近训练样本；用8,192条独立验证输入估计95%距离分位数，作为参照边界。</p>',st,
       '<p>物理圆和椭圆的输入反而更接近训练库，而且留在验证距离边界内仍明显输给PLIC。失败查询通常也不比成功查询更稀疏。因此，当前证据不支持“只要把没覆盖的形状补上就能解决”。最近邻接近不等于对应通量已经学会；采样权重、目标分辨率、优化和表达能力仍可能有影响。</p>',
       '<h2>把条件对齐后，圆和椭圆的差别还在吗？</h2><p>将方向、局部半径、中心液量、Courant数和相位匹配后，原来总体更好的随机圆弧，在这些局部条件下也会输给PLIC。椭圆网络的绝对误差甚至比与它匹配的随机圆弧低约12%，不能把“椭圆”这个标签当作原因。</p>',mt,
       '<p class="note">这套固定匹配规则覆盖共同半径4–512格范围内28.5%的物理圆查询、24.6%的椭圆查询；占全部可分辨物理查询的比例更低。因此这是有共同支持区域的证据，不把它外推到整个数据集。物理圆、椭圆各有16个父几何，跨网格、位置和变换的查询不是独立几何。</p>',
       '<h2>实际失败数据长这样</h2><p>每个方格是网络收到的实际液体体积分数，白色为空、蓝色为液体；黑框是预测通量的中心格，输运方向向右。A、H是网络更好的对照；B、D、E中扫过的区域本来没有液体，网络却预测了微小流出量；F则是绝对误差确实较大的实例。它们是固定类别中的代表样本，不用一个全局最坏点代表全部。</p>',
       '<figure>'+image(figdir/'flux_agent_examples.png')+'<figcaption>A–H均为真实5×5 VOF输入，横纵格长相同，数字见下表，完整输入矩阵和三个种子的预测可下载。近竖直界面是明显弱项之一；近水平与近竖直不能合并解释。PLIC误差接近零时，误差倍数可能非常大，判断时同时看绝对误差。</figcaption></figure>',et,
       '<h2>查到了一个明确的结构性微漏来源</h2><p>当前网络先给沿输运方向的16段预测正权重，归一化成液量分配，再累加得到通量。每个权重都额外加了10⁻⁶的底值；真实空白段却需要零分配。固定网络参数、只移除这个底值做算术敏感性检查，B、E实例约97%、92%的微漏随之消失；D只减少约3%，说明不能把所有误差都归到这一个数上。</p>',ft,
       '<p>F实例的网络误差为2.85×10⁻⁴；同样16段、换成真几何对应的理想分段液量后，该查询误差约3.58×10⁻⁵。这说明本例还存在分段液量估计误差，不能直接断言“16段太少”。理想分段仅用于离线诊断，部署模型和权重均未修改。</p>',
       '<h2>现在能下什么结论</h2><p><strong>测试分布确实影响整体成绩，但失败不能简单归因为训练输入普遍稀疏。</strong>已经确认的弱点包含干区微漏和部分局部输入的液量估计偏差；后续改进应分别检查输出底值、拟合能力和训练目标权重，而不是只把圆换成椭圆、或者继续按原分布堆样本。</p><p>原始标签、查询对齐、相位/转置和原生调用已作针对性核验，目前没有发现造成这些结论的假差别。真实大网格的10个通量场景中仍有9个平均精度更高，唯一稍差场景仅差约0.02%；局部失败诊断与整体优势可以同时成立。</p>',
       '<details><summary>三个agent的完整数据、表格和复现代码</summary><p>保留全部三个种子、匹配覆盖范围、距离定义、原生失败计数及逐查询记录；未重训通量模型。</p>']
    for sub in ['training_support','conditional_distribution','example_audit']:
        heads.append('<p><strong>'+{'training_support':'真实训练支撑','conditional_distribution':'条件分布匹配','example_audit':'实现核验与实际输入'}[sub]+'</strong></p>')
        for file in sorted((R/sub).iterdir()):
            if file.is_file() and file.suffix in ['.py','.json','.csv','.npz','.md','.txt']:
                name=sub+'-'+file.name;heads.append('<p><a download="'+name+'" href="'+embedded(file)+'">'+html.escape(sub+'/'+file.name)+'</a></p>')
    heads.append('<p><a download="agent_report.py" href="'+embedded(Path(__file__))+'">本汇总报告生成代码</a></p></details>')
    heads.append('<details><summary>此前的曲率背景、总体比较与全部原图表</summary>'+background+'</details></main></html>')
    doc=''.join(heads);(R/'agent_report.html').write_text(doc,encoding='utf-8');dest=W/'output/html/NeuralVOF-failure-cases.html';dest.write_text(doc,encoding='utf-8')
    result=dict(state='awaiting_visual_review',reader_source='agent_report.py',offline_HTML=str(dest),figures=3,tables=10,actual_flux_examples=8,all_previous_figures_tables_preserved=True,
       agents=['conditional_distribution','training_support','example_audit'],no_new_flux_training=True,all_original_data_preserved=True)
    (R/'report_complete.json').write_text(json.dumps(result,ensure_ascii=False,indent=2));print(json.dumps(result,ensure_ascii=False))

if __name__=='__main__':main()
