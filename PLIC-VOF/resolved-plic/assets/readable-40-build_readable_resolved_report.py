"""Make a concise reader edition without changing the scientific evidence."""
from pathlib import Path
from copy import deepcopy
from collections import Counter
from lxml import html, etree
import base64
import hashlib
import json
import re

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'output/html/NeuralVOF-resolved-final-report.html'
TARGET = ROOT / 'output/html/NeuralVOF-results-readable.html'
OUT = ROOT / 'plic-pareto-resolved-20261126/publication/reader-edition'

HEADERS = [
 ['形状','网络误差 ± 训练间波动','Aphros PLIC 误差','误差倍数（网络÷PLIC）','样本数','半径≥4格的比例'],
 ['半径占几格（R/h）','样本数','网络误差 ± 训练间波动','Aphros PLIC 误差','三次训练都更准'],
 ['网格 N','固定样本数','网络误差 ± 训练间波动','Aphros PLIC 误差','SimLiquid PLIC 误差'],
 ['网格 N','主要评价样本','全部样本','可解析比例','跨网格固定样本','预测失败数'],
 ['场景','网格 N','计时范围','原计时：网络 ms','修正后：网络 ms','原计时：CPU ms','修正后：CPU ms'],
 ['场景','网格 N','预测次数','计时范围','网络 ms ± 训练间波动','最快 CPU ms','对照方法 / 线程','网络误差 ± 训练间波动','CPU 方法误差','三次都更准且不更慢'],
 ['场景','网格 N','预测次数','CPU 方法','线程数','平均误差','典型耗时 ms','较快端 P05 ms','较慢端 P95 ms','有效预测比例'],
 ['场景','网格 N','预测次数','独立训练','计时范围','平均误差','典型耗时 ms','较快端 P05 ms','较慢端 P95 ms','有效预测比例'],
 ['场景','网格 N','计时范围','独立训练','预热＋图准备 s','模型加载等全部准备 s','抵消图准备需调用几次','抵消全部准备需调用几次'],
 ['网络结构','每个窗口 1 种步长：误差','每个窗口 16 种步长：误差','平均误差降低','三次训练各降低'],
 ['网络预测方式','曲率误差 q ± 训练间波动','比直接预测改善','比传统粒子法误差高','每个位置需预测几次','原验证集检查'],
 ['开发场景','GPU 执行方式','含传输耗时 ms','最快 CPU ms','网络误差','CPU 方法误差'],
 ['数据集','网格 N','形状','评价范围','方法','独立训练','样本数','失败数','有效预测比例','主要水量误差','流出比例误差','选模型时的水量误差'],
 ['数据部分','独立几何 / 场景数','样本用途与数量'],
]

CELL_NAMES = {
 'single_drop':'单个液滴', 'many_drops':'多个液滴',
 'GPU驻留':'只算 GPU', 'CPU→GPU→CPU':'含来回传输',
 'aphros':'Aphros PLIC', 'simliquid':'SimLiquid PLIC',
 'circle':'圆形', 'physical':'固定物理形状', 'ellipse':'椭圆', 'weak_sine':'平缓波浪',
 'resolved_primary':'半径至少 4 格', 'NN':'本次网络', '确定性':'无需训练',
 '未达，保留':'未同时达到', '全部达标':'达到', '未同时达标':'未同时达到',
 '3×3、宽64、16bin':'3×3 窗口 / 64 神经元 / 16 段',
 '5×5、宽64、16bin':'5×5 窗口 / 64 神经元 / 16 段',
 '7×7、宽176、64bin':'7×7 窗口 / 176 神经元 / 64 段',
 '原网络':'直接预测', 'D4空间平均':'旋转、镜像后平均（D4）',
 '相补奇对称平均':'水气互换后平均', 'D4＋相补平均':'两种平均一起用',
 '普通TorchScript':'常规执行（TorchScript）', 'CUDA Graph':'复用执行流程（CUDA Graph）',
 '开发N4096 · all127090':'4096×4096 开发场 / 全部 127,090 次预测',
 '开发N4096 · unique65536':'同一开发场 / 65,536 个不重复位置',
 '冻结后独立新圆':'最后独立测试：新圆形',
 '冻结后独立物理集':'最后独立测试：固定形状加密',
 '冻结后独立完整真场':'最后独立测试：完整网格',
 '原解析子集·训练':'原有数据：训练', '原解析子集·验证':'原有数据：验证',
 '新增圆·训练':'新增圆形：训练', '新增圆·验证':'新增圆形：验证',
 '训练与同源对照':'训练及相同起点的对照实验',
 '保留条件与权重选择':'检查旧数据表现、选择模型',
 '2个固定物理场景':'2 个固定物理场景',
 '2场景×5分辨率＝10网格实例；实际界面查询逐场见表':'单滴、多滴各 5 档网格，共 10 个网格实例',
}

FILE_NAMES = {
 'metrics.csv':'完整独立精度数据 CSV', 'formal_native_points.csv':'全部 CPU 测量 CSV',
 'formal_neural_seed_points.csv':'全部网络测量 CSV',
 'final_report_resolved.py':'原详细报告的生成代码', 'report_resolved.py':'原报告与绘图工具',
 'data_generation.py':'训练数据生成代码', 'new_large_grid.py':'独立完整网格生成代码',
 'lock_flux_deployment.py':'测试前固定模型的代码', 'start_formal_waiter.py':'原计时启动代码',
 'flux_final_protocol.json':'最终测试设置', 'flux_blind_protocol.json':'独立测试数据设置',
 'flux_blind_evaluation.py':'最终通量精度评估代码', 'blind_evaluation.py':'独立精度评估工具',
 'train_stage2.py':'多步长标签的训练代码', 'export_stage2.py':'模型导出代码',
 'validation_stage2.py':'验证与模型比较代码', 'compact_models.py':'纯网络结构代码',
 'runtime_formal_waiter.py':'第一轮计时代码', 'runtime_stable_waiter.py':'修正后的计时代码',
 'runtime_shared_waiter.py':'共享 GPU 计时代码', 'timing_recovery_protocol.json':'计时方法修正说明',
 'shared_execution_policy.json':'共享 GPU 测量设置', 'runtime_deployment_adapter.py':'模型输入输出代码',
 'runtime_cuda_graph.py':'GPU 执行流程复用代码', 'runtime_formal_plan.json':'计时组合设置',
 'runtime_protocol.json':'推理设置', 'curvature_models.py':'纯网络曲率结构代码',
 'curvature_evaluate.py':'曲率诊断代码', 'curvature_protocol.json':'曲率诊断设置',
}

CSS = '''
:root{--ink:#20384c;--muted:#536b7c;--blue:#1764a3;--line:#d4e2ed;--wash:#f3f8fc}
*{box-sizing:border-box}html{scroll-behavior:smooth;scroll-padding-top:20px}
body{margin:0;background:#fff;color:var(--ink);font:16px/1.8 system-ui,-apple-system,"Segoe UI","Microsoft YaHei",sans-serif}
main{max-width:1260px;margin:auto;padding:30px 30px 48px}a{color:var(--blue);text-underline-offset:4px}
a:focus-visible,summary:focus-visible,input:focus-visible{outline:3px solid #94bedf;outline-offset:4px}
.eyebrow{font-size:14px;color:var(--muted);margin:0 0 12px}h1{font-size:clamp(28px,4vw,42px);letter-spacing:-.025em;line-height:1.3;margin:0 0 14px}
.intro{font-size:20px;line-height:1.65;max-width:900px;margin:12px 0 24px}.takeaways{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:20px;margin:22px 0}
.takeaway{background:var(--wash);border-top:3px solid #87b6d9;padding:18px 20px}.takeaway b{display:block;font-size:18px;margin-bottom:8px}.takeaway p{font-size:15px;margin:0}.takeaway strong{color:#155b93}
p{max-width:960px;margin:12px 0 18px}h2{font-size:25px;line-height:1.45;margin:0 0 14px}h3{font-size:19px;margin:24px 0 12px}
section{padding:30px 0;border-bottom:1px solid var(--line)}.quick-links{display:flex;flex-wrap:wrap;gap:10px 24px;font-size:14px;padding:10px 0 18px;border-bottom:1px solid var(--line)}
.terms{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:8px 26px;margin:16px 0}.terms div{display:grid;grid-template-columns:135px 1fr;gap:12px;font-size:14px}.terms dt{font-weight:650}.terms dd{margin:0;color:var(--muted)}
.note{border-left:3px solid #9ec5e1;padding:10px 16px;background:var(--wash);font-size:14px;color:var(--muted)}
figure{margin:24px 0 30px}figure img{display:block;width:100%;height:auto}figcaption{font-size:14px;line-height:1.7;color:var(--muted);margin-top:10px;max-width:1050px}.download{display:inline-block;font-size:13px;padding:5px 10px;border:1px solid var(--line);text-decoration:none;margin:5px 7px 5px 0;border-radius:3px}
.tablebox{overflow:auto;max-height:540px;border:1px solid var(--line);margin:12px 0 20px;overscroll-behavior-x:contain}table{border-collapse:collapse;font-size:13px;width:100%;font-variant-numeric:tabular-nums}th,td{padding:10px 12px;border-bottom:1px solid #e0e9f0;text-align:left;white-space:nowrap}th{background:#edf4fa;position:sticky;top:0;z-index:1;font-weight:600}tbody tr:nth-child(even){background:#f9fbfd}
details{margin:14px 0;border:1px solid var(--line);padding:12px 16px;border-radius:3px}summary{cursor:pointer;font-size:15px;font-weight:600}details p{font-size:14px;margin-top:12px}.filter{display:block;font:inherit;font-size:14px;padding:8px 10px;margin:14px 0 8px;width:340px;max-width:100%;border:1px solid #aec7d9;border-radius:3px}
.file-grid{display:flex;flex-wrap:wrap;gap:0 6px}.small{font-size:14px;color:var(--muted)}
@media(max-width:700px){main{padding:24px 18px 36px}.takeaways{grid-template-columns:1fr;gap:12px}.takeaway{padding:14px 16px}.terms{grid-template-columns:1fr}.terms div{grid-template-columns:112px 1fr;gap:8px}section{padding:24px 0}h2{font-size:22px}.intro{font-size:18px}figure{margin:22px -4px}details{padding:11px 12px}th,td{padding:9px 10px}}
@media print{details{break-inside:avoid}.quick-links{display:none}main{max-width:none;padding:0}.tablebox{max-height:none}.takeaways{break-inside:avoid}}
'''

def emit(node):
    return etree.tostring(node, encoding='unicode', method='html', with_tail=False)

def numeric_tokens(text):
    text = re.sub(r'(?<=\d),(?=\d)', '', text)
    return re.findall(r'[+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?%?', text, re.I)

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    source = html.fromstring(SOURCE.read_text(encoding='utf-8'))
    tables = source.xpath('//table')
    figures = source.xpath('//figure')
    assert len(tables) == 14 and len(figures) == 3
    timing = json.loads((ROOT/'plic-pareto-resolved-20261126/stage3_runtime_symmetry/runtime_shared_results/summary.json').read_text(encoding='utf-8'))
    queries = {(r['scene'],str(r['N'])):int(r.get('actual_queries',r.get('batch',r.get('active_interface_cells',0)))) for r in timing['cases']}
    assert all(queries.values())
    altered = []
    used_tables = []

    def make_table(index, searchable=False):
        used_tables.append(index)
        table = deepcopy(tables[index])
        table.set('data-original-table',str(index))
        for cell,label in zip(table.xpath('./thead/tr/th'),HEADERS[index]):
            cell.text=label;cell.set('scope','col')
        for row in table.xpath('./tbody/tr'):
            original = [c.text_content() for c in row]
            if index in [4,5,6,7,8]:
                # A stable scene/N/run order makes the complete tables readable.
                row.set('data-order',f"{0 if original[0]=='single_drop' else 1}-{int(original[1]):05d}-"+'-'.join(original[2:5]))
            for col,cell in enumerate(row):
                text=original[col]
                text=CELL_NAMES.get(text,text)
                if index in [4,5,6,7,8]:
                    text=re.sub(r'^aphros / ', 'Aphros PLIC / ',text)
                    text=re.sub(r'^simliquid / ', 'SimLiquid PLIC / ',text)
                if HEADERS[index][col]=='独立训练':
                    text={'4101':'第 1 次','4102':'第 2 次','4103':'第 3 次'}.get(text,text)
                if index in [5,6,7] and col==2:
                    # The old display rounded large integer query counts into
                    # scientific notation. Recover exact counts from the ledger.
                    value=queries[(original[0],original[1])]
                    text=f'{value:,}'
                    if numeric_tokens(original[col])!=numeric_tokens(text):altered.append(dict(table=index,field='query_count',before=original[col],after=value))
                if index==12:
                    if col==0:text={'circle':'新随机圆形','physical':'固定物理形状'}.get(original[col],text)
                    if col==1 and original[col]=='-1':text='不适用'
                    if col in [6,7] and text.isdigit():text=f'{int(text):,}'
                if index in [0,1,2,3] and ('样本' in HEADERS[index][col]) and text.isdigit():text=f'{int(text):,}'
                if index==13:
                    text=text.replace('母圆','个独立圆').replace('母形状','个独立形状').replace('局部几何','个局部形状')
                    text=text.replace('2,097,152监督对＝个独立圆×16C（相关多标签）','2,097,152 组标签＝131,072 个圆×16 种步长；几何没有变多')
                    text=text.replace('16,384主要单C验证查询','16,384 次主要验证预测（每个圆 1 种步长）')
                    text=text.replace('15,552查询＝48×9偏移×4变体×9网格（跨N相关）','15,552 次预测＝48 形状×9 偏移×4 变体×9 网格；跨网格相关')
                    text=text.replace('32,768查询','32,768 次独立预测')
                cell.text=text
                for child in list(cell):cell.remove(child)
        if index in [4,5,6,7,8]:
            body=table.find('tbody')
            body[:]=sorted(body,key=lambda x:x.get('data-order'))
            for row in body:row.attrib.pop('data-order',None)
        top='<input class="filter" aria-label="筛选表格" placeholder="输入场景、网格或方法名筛选" oninput="filterTable(this)">' if searchable else ''
        return top+'<div class="tablebox" tabindex="0">'+emit(table)+'</div>'

    def detail(label,body):
        return '<details><summary>'+label+'</summary>'+body+'</details>'

    def fig(index,caption):
        node=deepcopy(figures[index])
        old=node.find('figcaption')
        links=old.xpath('./a')
        old.clear();old.text=caption+' '
        for link in links:
            link.text='下载这张图的 PDF';old.append(link)
        return emit(node)

    def terms(rows):
        return '<dl class="terms">'+''.join('<div><dt>'+k+'</dt><dd>'+v+'</dd></div>' for k,v in rows)+'</dl>'

    parts=['''<header><p class="eyebrow">纯网络预测 · 主要评价范围：曲率半径至少 4 格</p><h1>纯神经网络能替代 PLIC 吗？</h1><p class="intro">部分场景已经更准、更快；但网格越细越准的目标，以及曲率精度问题，都还没有解决。</p><div class="takeaways">
<div class="takeaway"><b>01 · 加密网格：仍有误差平台</b><p>用同一批样本，将网格从 32 加密到 8192，网络误差只降约 <strong>5.2%</strong>。最细网格上，圆和椭圆仍明显落后于 PLIC。</p></div>
<div class="takeaway"><b>02 · 比速度：已有局部优势</b><p>数据已在 GPU 时，<strong>5/10 组</strong>同时更准且不更慢；加上 CPU↔GPU 传输后为 <strong>1/10 组</strong>。</p></div>
<div class="takeaway"><b>03 · 改训练：有效，但不通用</b><p>5×5 网络增加步长标签后，验证误差降 <strong>14.1%</strong>；曲率的最佳改法只降 <strong>2.02%</strong>，仍不及传统算法。</p></div></div></header>
<nav class="quick-links" aria-label="阅读目录"><a href="#accuracy">精度与收敛</a><a href="#speed">GPU 与 CPU</a><a href="#changes">改了什么</a><a href="#details">完整表格</a><a href="#files">数据与代码</a><a href="#split">数据划分</a></nav>''']

    parts.append('<section id="names"><h2>先把名字说清楚</h2>'+terms([
        ('网络（NN）','本次训练的纯神经网络，不加入几何先验或几何回退。'),
        ('PLIC','传统方法：在每个网格内用直线重建水面，再计算流出水量。'),
        ('Aphros / SimLiquid','两套流体求解器；这里比较它们实际使用的 PLIC 代码。'),
        ('通量 / 曲率','通量是一步里流出的水量；曲率是水面弯曲的程度。'),
        ('网格 N','每一边的格子数。例如 N=8192，就是 8192×8192 网格。'),
        ('平均误差（MAE）','预测与参考答案之差的绝对值取平均，越小越好。'),
    ])+'</section>')

    parts.append('''<section id="accuracy"><h2>1. 精度提高了，为什么还说没有收敛？</h2><p><b>“新样本更准”和“网格加密后持续变准”是两件事。</b>在 32,768 个独立随机圆形上，网络平均误差为 0.0004858，PLIC 为 0.0006916，降低 <b>29.8%</b>。但固定物理形状再加密，结果随形状明显不同。</p><h3>同样到 8192×8192 网格，结果有好有坏</h3>'''+make_table(0)+
        fig(0,'左到右是圆、椭圆、平缓波浪。上排看平均误差，越低越好；下排看“网络误差 ÷ Aphros PLIC 误差”，低于 1 才是网络更准。深蓝是三次训练的平均，浅蓝是各次训练。各网格的合格样本数不同，收敛判断看下一张固定样本图。')+
        '<h3>固定同一批样本，误差很快就不再下降</h3><p>每档网格都用相同的 <b>1,332 个样本</b>。网络误差从 0.0003429 降到 0.0003250，约在 N=128 后趋于平台：继续加密，提升已经很小。</p>'+
        fig(1,'横轴是每边格数 N，纵轴是水量比例的平均误差。每一档都比较同一批形状和位置，因此这张图用来判断加密是否真正带来提升。')+
        detail('按圆形大小看：4 个半径区间的结果',make_table(1))+
        detail('固定样本的 9 档网格误差',make_table(2))+
        detail('每档网格用了多少样本？', '<p>主要评价只使用曲率半径至少 4 格的结构。小网格中有些样本不满足这一条件；上面的收敛曲线始终只用跨网格都满足条件的固定样本。</p>'+make_table(3))+'</section>')

    parts.append('''<section id="speed"><h2>2. GPU 推理能比 CPU 的 PLIC 更快吗？</h2><p>共比较单滴、多滴两种场景，各 5 档网格。CPU 测 Aphros 和 SimLiquid 各 1、4、8 线程，每组与实测最快者比较；网络独立训练三次，<b>三次都更准且不更慢</b>才算达到目标。</p><p><b>只算 GPU</b>：数据已经在显存里，只计这一步预测。<b>含来回传输</b>：还包括 CPU 传入 GPU、计算完成后传回 CPU。两种都不计压力求解、时间推进和绘图。</p>'''+
        fig(2,'上排是单个液滴，下排是多个液滴。左边是“CPU 耗时 ÷ 网络耗时”，高于 1 表示网络更快；右边是“网络误差 ÷ CPU 方法误差”，低于 1 表示网络更准。浅蓝只算 GPU，深蓝包含来回传输；小点保留三次训练的结果。')+
        '<p>例如，多滴 8192×8192 网格上，只算 GPU 用 <b>0.866 ms</b>，CPU 用 <b>1.135 ms</b>，速度为 CPU 的 <b>1.31 倍</b>，误差低 <b>37.0%</b>。但加上来回传输要 <b>1.423 ms</b>，反而比 CPU 慢 <b>25.4%</b>。</p><p class="note">这些时间是在共享 GPU 上、模型已准备好后的单步实测；第一次加载和准备另表保留。当前结果支持部分场景的优势，还不能说网络在所有场景都胜过 PLIC。</p>'+
        detail('查看全部 10 个网格实例、两种计时范围',make_table(5,True))+'</section>')

    parts.append('''<section id="changes"><h2>3. 改训练数据和执行方式，带来了什么？</h2><p>最终通量模型读取附近 <b>5×5 格</b>的含水比例和一步移动距离，预测流出水量；保留容量投影，也就是<b>限制流出水量不超过可用水量</b>。训练时让同一窗口对应 16 种移动距离；运行时用 CUDA Graph 复用 GPU 执行流程，减少重复启动的开销。</p><h3>同样的几何，多给几种步长标签</h3><p>下面只改变每个窗口的步长标签数，其他训练条件保持一致。5×5 网络改善 <b>14.1%</b>，3×3 改善 <b>10.0%</b>；7×7 反而差 <b>2.9%</b>。可见增加标签有用，但并不是窗口越大就一定越好。</p>'''+make_table(9)+
        '<p class="small">“64 神经元”指隐藏层宽度；“16 段”指网络输出的通量曲线分段数。16 种步长就是图表里的 16C；C（Courant 数）表示一步移动了多少格。同一几何得到更多标签，不等于新增了更多独立几何。</p>'+
        '<h3>曲率：多看几个方向，改善仍然有限</h3><p>把窗口旋转、镜像，或者互换水和空气，再把预测按相应方向与正负关系合并。最佳组合只降低 <b>2.02%</b> 的误差，仍比 Aphros 的传统粒子曲率法（particles）高 <b>22.1%</b>，因此曲率没有进入最终独立盲测。</p>'+make_table(10)+
        '<p class="small">D4 是平面上 8 种旋转、镜像变换。q=曲率×格宽，本表比较的是验证集上的 q 误差。“原验证集检查”通过，表示满足原任务的预设要求，不表示优于传统法。</p></section>')

    parts.append('<section id="details"><h2>完整表格与测量说明</h2><p class="small">主结论看上面的三张图。以下保留全部逐次数据，需要时展开或筛选。</p>'+
        detail('CPU：全部 60 组测量',make_table(6,True))+
        detail('网络：全部 60 组测量',make_table(7,True))+
        '<p class="small">三次独立训练使用相同设计、不同随机初始化；表里的“±”是训练之间的波动。每组调用 31 次，“典型耗时”取中位数，P05、P95 是调用耗时的第 5、95 百分位，反映波动范围。</p>'+
        detail('第一次准备需要多久？调用几次才能抵消？','<p>GPU 执行流程需先为固定的预测次数做准备；换批量大小要重新准备。前一列成本包括 12 次预热和图准备，后一列还包含模型加载与缓冲分配。复用次数表示累计节省的时间何时抵消对应准备成本；只对同时达到精度和速度目标的组合计算。</p>'+make_table(8,True))+
        detail('计时方法为什么修正过？','<p>第一轮在预热与正式计时之间插入硬件状态查询，造成空隙。修正后，CPU 和 GPU 都先预热至少 10 次、持续至少 0.5 秒，再立即测 31 次。本报告统一使用修正后的结果；旧轮次保留如下。</p>'+make_table(4,True))+
        detail('早期开发场：常规执行与执行流程复用','<p>TorchScript 是模型的常规执行方式；CUDA Graph 把固定流程预先记录后重复运行。这是旧开发场上的过程记录，最终速度结论使用上面的独立测试。</p>'+make_table(11))+
        detail('独立精度：全部 140 行结果','<p>“有效预测比例”是成功返回结果的比例；“流出比例误差”只看流出比例；“选模型时的水量误差”保留早期评价定义。主结论统一看“主要水量误差”：预测流出水量占单元面积的比例，与解析参考比较。表中的“不适用”表示随机圆数据没有统一的整场网格 N。</p>'+make_table(12,True))+
        detail('图表里其他常见名字',terms([
            ('VOF','每格的含水比例：0 是空气、1 是水，中间值表示水面穿过该格。'),
            ('R/h','曲率半径除以格宽，也就是半径占多少格。'),
            ('FP32','32 位浮点数；本次最终网络使用的数值精度。'),
            ('热调用 / 驻留','模型已准备好后再调用；驻留表示输入数据已经在 GPU。'),
            ('H2D / D2H','分别指 CPU 到 GPU、GPU 到 CPU 的数据传输。'),
            ('验证 / 盲测','验证集用于选择模型；盲测集在模型固定后用于最终评价。'),
        ]))+'</section>')

    attachments=source.xpath('//a[starts-with(@href,"data:") and not(ancestor::figure)]')
    file_parts=[]
    for anchor in attachments:
        node=deepcopy(anchor)
        filename=node.get('download','')
        node.text=FILE_NAMES.get(filename, node.text)
        file_parts.append(emit(node))
    payload=base64.b64encode(Path(__file__).read_bytes()).decode('ascii')
    file_parts.append('<a class="download" download="build_readable_resolved_report.py" href="data:text/plain;base64,'+payload+'">本通俗版报告的生成代码</a>')
    parts.append('<section id="files"><h2>数据与代码</h2><p class="small">三张图、全部表格、原始 CSV 和代码都保留在这个 HTML 中，断网也能查看、下载。</p>'+detail('展开下载原始数据、设置与代码','<div class="file-grid">'+''.join(file_parts)+'</div>')+'</section>')
    parts.append('<section id="split"><h2>数据划分</h2>'+make_table(13)+'<p class="small">“独立几何数”与“预测或标签数量”分开统计；同一形状的步长、偏移和不同网格结果彼此相关。</p></section>')
    script='function filterTable(el){const q=el.value.toLowerCase();el.nextElementSibling.querySelectorAll("tbody tr").forEach(r=>r.hidden=!r.textContent.toLowerCase().includes(q));}'
    doc='<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>纯神经网络能替代 PLIC 吗？通俗版结果报告</title><style>'+CSS+'</style></head><body><main>'+''.join(parts)+'</main><script>'+script+'</script></body></html>'
    assert sorted(used_tables)==list(range(14))
    target=html.fromstring(doc)
    assert len(target.xpath('//table'))==14
    original_assets=Counter(source.xpath('//img/@src | //a[starts-with(@href,"data:")]/@href'))
    readable_assets=Counter(target.xpath('//img/@src | //a[starts-with(@href,"data:")]/@href'))
    assert not(original_assets-readable_assets),'Original figure/PDF/data/code missing'
    assert len(target.xpath('//figure'))==3
    expected_rows=[len(t.xpath('./tbody/tr')) for t in tables]
    for t in target.xpath('//table'):
        i=int(t.get('data-original-table'))
        assert len(t.xpath('./tbody/tr'))==expected_rows[i]
        # Every error and time is unchanged, even if rows were reordered.
        error_columns=[c for c,h in enumerate(HEADERS[i]) if any(x in h for x in ['误差','耗时',' ms',' s','准备 s','降低','改善','误差高','波动'])]
        for c in error_columns:
            before=Counter(tuple(numeric_tokens(tr[c].text_content())) for tr in tables[i].xpath('./tbody/tr'))
            after=Counter(tuple(numeric_tokens(tr[c].text_content())) for tr in t.xpath('./tbody/tr'))
            assert before==after,(i,c,HEADERS[i][c])
    TARGET.write_text(doc,encoding='utf-8')
    report=dict(state='built_for_review',source=str(SOURCE.relative_to(ROOT)),output=str(TARGET.relative_to(ROOT)),
                scientific_figures=3,scientific_tables=14,table_rows=sum(expected_rows),table_rows_by_source=expected_rows,
                all_original_embedded_assets_retained=True,figure_PDF_data_code_bytes_unchanged=True,
                every_error_and_time_unchanged=True,exact_integer_query_counts_restored=altered,
                extra_download='Reader edition build script',single_offline_HTML=True,
                source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),reader_sha256=hashlib.sha256(TARGET.read_bytes()).hexdigest())
    (OUT/'verification.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in report.items() if k in ['state','scientific_figures','scientific_tables','table_rows','all_original_embedded_assets_retained','every_error_and_time_unchanged']},ensure_ascii=False))

if __name__=='__main__':main()
