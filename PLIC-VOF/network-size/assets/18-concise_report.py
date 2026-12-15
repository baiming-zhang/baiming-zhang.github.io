"""Reader-first presentation;keep all scientific figures,tables and source data."""
from pathlib import Path
import base64,html,json,re
R=Path(__file__).resolve().parent;W=R.parent

def read(name):return json.loads((R/name).read_text(encoding='utf-8'))
def blob(path):return 'data:application/octet-stream;base64,'+base64.b64encode(path.read_bytes()).decode()

def main():
    original=(R/'report.html').read_text(encoding='utf-8');s=read('summary.json');t=read('timing_complete.json');h=read('hardware.json');groups=s['groups']
    tables=re.findall(r'<div class="scroll"><table>.*?</table></div>',original,re.S);figures=re.findall(r'<figure>(.*?)</figure>',original,re.S);assert len(tables)==6 and len(figures)==3
    sources=re.search(r'<details><summary>完整数据与复现代码</summary>(.*?)</details>',original,re.S)[1]
    bestCPU=min([x for x in t['CPU_records'] if x['batch']==65536],key=lambda x:x['metrics']['median_ms']);cpu_ms=bestCPU['metrics']['median_ms'];cpu_mae=bestCPU['q_mae_common']
    def group(name):return next(g for g in groups if g['id']==name and g['budget']==96000)
    small=group('s5_d4_w109');old=group('s5_d2_w184');large=group('s5_d8_w192');large3=group('s3_d8_w192')
    gain=100*(1-small['test_mae']/old['test_mae']);native_gain=100*(1-small['timed_common_mae_65536']/cpu_mae);speed=cpu_ms/small['inference_ms_65536'];larger_gain=100*(1-large['timed_common_mae_65536']/small['timed_common_mae_65536']);larger_cost=large['inference_ms_65536']/small['inference_ms_65536']
    rows=[]
    for label,g,highlight in [('5×5 两层184',old,False),('5×5 四层109',small,True),('5×5 八层192',large,False),('3×3 八层192',large3,False)]:
        mae=g['timed_common_mae_65536'];values=[label,f"{g['parameters']/1e4:.2f}万",f"{mae*1e3:.3f}",f"{g['inference_ms_65536']:.3f}",f"{cpu_ms/g['inference_ms_65536']:.1f}×"]
        cells=[]
        for i,v in enumerate(values):cells.append('<td>'+('<strong>'+v+'</strong>' if i==2 and mae<cpu_mae else v)+'</td>')
        rows.append('<tr'+(' class="highlight"' if highlight else '')+'>'+''.join(cells)+'</tr>')
    rows.append('<tr><td>原生CPU曲率 · 8核</td><td>—</td><td>'+f'{cpu_mae*1e3:.3f}'+'</td><td>'+f'{cpu_ms:.3f}'+'</td><td>1×</td></tr>')
    core='<div class="scroll"><table><thead><tr><th>配置</th><th>参数量</th><th>MAE ×10⁻³</th><th>推理 / ms</th><th>相对CPU速度</th></tr></thead><tbody>'+''.join(rows)+'</tbody></table></div>'
    css='body{font:16px/1.75 system-ui,"Microsoft YaHei",sans-serif;color:#20313e;background:#f3f7fa;margin:0}main{max-width:1120px;margin:auto;background:white;padding:32px 36px}h1{font-size:30px;line-height:1.35;margin:0 0 10px}h2{font-size:21px;color:#174a73;margin:30px 0 10px}p{margin:10px 0}.lead{padding:14px 20px;background:#edf5fb;border-left:4px solid #397fb5;margin:18px 0}.lead strong{color:#174a73}img{width:100%;height:auto}figure{margin:22px 0}figcaption,.note{font-size:14px;color:#536774}table{border-collapse:collapse;width:100%;font-size:14px;white-space:nowrap}th,td{padding:9px 10px;border-bottom:1px solid #dce6ee;text-align:right}th:first-child,td:first-child{text-align:left}th{background:#edf5fb;color:#174a73}.highlight td{background:#edf5fb;font-weight:700}.scroll{overflow-x:auto}a{color:#246799}details{margin:15px 0}summary{cursor:pointer;font-weight:600;color:#174a73}details>p{font-size:14px}@media(max-width:650px){main{padding:22px 16px}h1{font-size:25px}}'
    text=['<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>曲率网络大小消融：重点结果</title><style>'+css+'</style></head><body><main>',
      '<h1>曲率网络大小消融：重点结果</h1><p class="note">纯网络 · 固定10M训练几何 · 3×3 / 5×5 · 17种配置×3个种子</p>',
      '<div class="lead">',
      f'<p><strong>相近参数量，误差降低约{gain:.0f}%。</strong>5×5从两层改成四层，两者都约3.9万参数、训练96,000次更新。</p>',
      f'<p><strong>四层小网络比CPU误差低约{native_gain:.0f}%，推理快{speed:.0f}倍。</strong>同一批65,536条输入：GPU约{small["inference_ms_65536"]:.2f} ms，最快已测CPU约{cpu_ms:.2f} ms。</p>',
      f'<p><strong>八层大网络还能把误差再降低约{larger_gain:.0f}%，耗时约为四层小网络的{larger_cost:.1f}倍。</strong>四层小网络是本轮一个兼顾精度与速度的折中。</p></div>',
      '<h2>核心对比</h2>',core,
      '<p class="note">表内网络均为96k训练预算，误差取3种子平均。计时是单步局部曲率预测：GPU输入、输出驻留，不含主机传输；CPU使用本轮最快的已测配置。各行使用同一批65,536条输入。</p>',
      '<h2>深度、宽度分别带来了什么</h2>',
      '<p>加宽两层网络可以提高精度；加深也有独立收益。固定约3.9万参数时，5×5四层网络优于两层，八层窄网络却不如四层，说明<strong>深度和宽度需要配合</strong>。</p>',
      '<figure>'+re.sub(r'<figcaption>.*?</figcaption>','<figcaption>左列改变两层网络的宽度；右列固定宽度192、改变层数。上行为3×3，下行为5×5。误差棒为3种子的标准差。</figcaption>',figures[0],flags=re.S)+'</figure>',
      '<h2>精度与推理时间的折中</h2>',
      '<figure>'+re.sub(r'<figcaption>.*?</figcaption>','<figcaption>越靠左越快，越靠下误差越低。所有预定配置和两个训练预算均保留；CPU点分别来自Aphros和SimLiquid原生曲率算法。</figcaption>',figures[1],flags=re.S)+'</figure>',
      '<h2>延长训练本身也有效</h2>',
      '<p>只延长原网络的训练，3×3和5×5的新测试误差分别降低约16%、37%。训练探针、验证集和新测试集的误差接近；这批结果中，原来的平台不能只用“数据不够”解释。</p>',
      '<figure>'+re.sub(r'<figcaption>.*?</figcaption>','<figcaption>原网络、验证集选定的大网络及两层宽384网络的学习曲线。虚线为24k预算边界，之后统一延长至96k。</figcaption>',figures[2],flags=re.S)+'</figure>',
      '<h2>小曲率改善，没有牺牲强曲率</h2>',
      '<p>5×5八层网络相对同为96k预算的原两层网络，平面、小非零曲率和局部半径4–8格的误差分别降低约<strong>56%、57%、68%</strong>；3×3的这些分组也均有改善。</p>',
      '<details><summary>展开各曲率范围的对照</summary>'+tables[2]+'</details>',
      '<details><summary>展开参数量接近的深浅网络对照</summary>'+tables[1]+'</details>',
      '<details><summary>展开训练、验证和新测试误差</summary>'+tables[0]+'</details>',
      '<details><summary>展开全部配置与两个训练预算</summary>'+tables[4]+'</details>',
      '<details><summary>展开CPU全部核数的计时</summary>'+tables[3]+'</details>',
      '<details><summary>实验设置与复现代码</summary>',
      '<p>隐藏层数为1、2、4、8；两层网络宽度为96、192、384，另设约3.9万参数的深层对照。数据、损失、增广和优化器一致；权重按验证集选择，新测试在全部权重冻结后生成。完整测试中的传统算法有3条非有限输出，原始记录保留；上方65,536条计时输入中双方均有效。</p>',
      '<p>GPU：'+html.escape(h['GPU'])+'；CPU：'+html.escape(h['CPU'].replace('(R)','').replace('(TM)',''))+'。网络FP32、关闭TF32；CPU程序按原实现使用双精度。测试对象为局部曲率算子。</p>',sources,
      '<p><a download="concise_report.py" href="'+blob(Path(__file__))+'">简洁版HTML生成代码</a></p></details>',
      '<h2>数据划分</h2>',tables[5],'<p class="note">新测试与训练、验证及旧测试的父几何重叠为0；相位、反射等增广不另算独立几何。</p>',
      '</main></body></html>']
    doc=''.join(text);assert doc.count('<table>')==7 and doc.count('<figure>')==3
    (R/'concise_report.html').write_text(doc,encoding='utf-8');dest=W/'output/html/NeuralVOF-network-size.html';dest.write_text(doc,encoding='utf-8')
    (R/'report_complete.json').write_text(json.dumps(dict(state='awaiting_concise_visual_review',reader_source='concise_report.py',html=str(dest),figures=3,tables=7,all_previous_tables_preserved=True,all_previous_figures_preserved=True,selected_snapshots=102),ensure_ascii=False,indent=2));print('Concise single-file HTML generated;3 figures and all7 tables retained')

if __name__=='__main__':main()
