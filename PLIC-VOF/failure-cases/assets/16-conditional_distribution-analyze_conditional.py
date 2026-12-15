"""Frozen-prediction, CPU-only descriptive transport-error standardization.
Run with Python + NumPy. Does not import training code or touch source artifacts.
"""
from pathlib import Path
import csv, hashlib, json, time
import numpy as np

OUT = Path(__file__).resolve().parent
ROOT = OUT.parent.parent
SOURCE = ROOT / 'plic-pareto-resolved-20261126/flux_blind_test'
SEEDS = [4101, 4102, 4103]

def save(name, value):
    (OUT/name).write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False), encoding='utf-8')

def csvout(name, rows):
    if not rows: return
    with (OUT/name).open('w', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)

def load(name):
    path=SOURCE/'datasets'/f'{name}.npz'
    with np.load(path) as z: d={k:z[k] for k in z.files}
    pred=[]; paths=[]
    for seed in SEEDS:
        p=next((SOURCE/'predictions'/name).glob(f'*seed{seed}*.npz'))
        with np.load(p) as z:
            assert np.array_equal(z['query_id'],d['query_id']), str(p)
            pred.append(z['prediction'].astype('f8'))
        paths.append(str(p.relative_to(ROOT)))
    p=SOURCE/'predictions'/name/'native_aphros_production_flux.npz'
    with np.load(p) as z:
        assert np.array_equal(z['query_id'],d['query_id'])
        native=z['prediction'].astype('f8')
    x=d['stencils'].astype('f8'); f=x[:,3,3]; truth=d['swept_volume'].astype('f8')
    errors=abs(f[None]*np.stack(pred)-truth[None]); baseline=abs(f*native-truth)
    w=np.array([1,2,1]); gx=((x[:,2:5,4]-x[:,2:5,2])*w).sum(1); gy=((x[:,2,2:5]-x[:,4,2:5])*w).sum(1)
    phase=(d['transform']&2)>0
    # Remove declared phase complement only for the offline orientation descriptor.
    theta=(np.degrees(np.arctan2(gy,gx))+180*phase)%360
    folded=abs((theta+45)%90-45)
    radius=d['radius_cells']; finite=np.isfinite(errors).all(0)&np.isfinite(baseline)
    keep=d['resolved']&(radius>=4-1e-12)&finite
    d.update(errors=errors, nn=errors.mean(0), plic=baseline, f=f, phase=phase.astype('i4'),
             theta=theta, folded=folded, dominant_axis=(abs(gy)>abs(gx)).astype('i4'),
             valid=keep, common=keep&(radius<=512),logR=np.log2(radius),
             input_prediction_paths=paths+[str(p.relative_to(ROOT))])
    return d

def stats(d, mask, weights=None):
    ix=np.flatnonzero(mask)
    if weights is None: weights=np.ones(len(ix))
    weights=np.asarray(weights,dtype='f8'); weights=weights/weights.sum()
    nn=float(np.dot(weights,d['nn'][ix])); bb=float(np.dot(weights,d['plic'][ix]))
    _,parentinv=np.unique(d['geometry_id'][ix],return_inverse=True)
    parentmass=np.bincount(parentinv,weights=weights)
    return dict(n=len(ix),parent_geometries=int(len(np.unique(d['geometry_id'][ix]))),
        neural_mae=nn,plic_mae=bb,ratio=nn/bb if bb else None,mean_excess=nn-bb,
        seed_maes=[float(np.dot(weights,v[ix])) for v in d['errors']],
        losing_query_fraction=float(np.dot(weights,d['nn'][ix]>d['plic'][ix])),
        weight_ess=float(1/np.dot(weights,weights)),parent_weight_ess=float(1/np.dot(parentmass,parentmass)))

def bins(values, edges): return np.searchsorted(edges, values, side='right')

def descriptors(d, spec):
    out=[]
    if spec['direction']=='folded': out.append(bins(d['folded'],spec['angle_edges']))
    elif spec['direction']=='full':
        width=spec['angle_width'];out.append(np.floor(((d['theta']+width/2)%360)/width).astype('i4'))
    if 'radius_edges' in spec: out.append(bins(d['radius_cells'],spec['radius_edges']))
    if 'fraction_edges' in spec: out.append(bins(d['f'],spec['fraction_edges']))
    if 'courant_edges' in spec: out.append(bins(d['courants'],spec['courant_edges']))
    if spec.get('phase'): out.append(d['phase'])
    return np.stack(out,1)

SPECS=[
    dict(name='angle_only',direction='folded',angle_edges=[5,15,30]),
    dict(name='angle_radius',direction='folded',angle_edges=[5,15,30],radius_edges=[8,32,128]),
    dict(name='folded_joint',direction='folded',angle_edges=[5,15,30],radius_edges=[8,32,128],fraction_edges=[.2,.5,.8],courant_edges=[1e-12,.05,.25,.5,.75,1-1e-12],phase=True),
    dict(name='primary_full_joint',direction='full',angle_width=30,radius_edges=[8,32,128],fraction_edges=[.2,.5,.8],courant_edges=[1e-12,.05,.25,.5,.75,1-1e-12],phase=True),
    dict(name='fine_full_joint',direction='full',angle_width=15,radius_edges=[8,16,32,64,128,256],fraction_edges=[.1,.3,.5,.7,.9],courant_edges=[1e-12,.05,.25,.5,.75,1-1e-12],phase=True),
]

def weighted_moments(d, ix, w):
    w=w/w.sum()
    vals=np.stack([d['folded'][ix],d['logR'][ix],d['f'][ix],d['courants'][ix],
                   np.cos(np.radians(d['theta'][ix])),np.sin(np.radians(d['theta'][ix])),d['phase'][ix]],1)
    mean=w@vals;var=w@((vals-mean)**2)
    return mean,var

def standardize(a,b,ma,mb,spec,min_count):
    ai=np.flatnonzero(ma);bi=np.flatnonzero(mb)
    codes,inv=np.unique(np.concatenate((descriptors(a,spec)[ai],descriptors(b,spec)[bi])),axis=0,return_inverse=True)
    ca=inv[:len(ai)];cb=inv[len(ai):];na=np.bincount(ca,minlength=len(codes));nb=np.bincount(cb,minlength=len(codes))
    good=(na>=min_count)&(nb>=min_count);ka=good[ca];kb=good[cb]
    aa=ai[ka];bb=bi[kb]
    if not len(aa) or not len(bb): return None,[]
    masks=[]
    for d,ix in [(a,aa),(b,bb)]:
        mask=np.zeros(len(d['q']),bool);mask[ix]=True;masks.append(mask)
    common=float(np.minimum(na/na.sum(),nb/nb.sum())[good].sum())
    rec=dict(specification=spec['name'],minimum_rows_per_cell=min_count,eligible_a=len(ai),eligible_b=len(bi),
             overlap_a=len(aa),overlap_b=len(bb),coverage_a=len(aa)/len(ai),coverage_b=len(bb)/len(bi),
             shared_cells=int(good.sum()),histogram_overlap_mass=common,
             raw_a=stats(a,ma),raw_b=stats(b,mb),shared_unweighted_a=stats(a,masks[0]),shared_unweighted_b=stats(b,masks[1]),estimates=[])
    cellrows=[]
    for code in np.flatnonzero(good):
        ia=ai[ca==code];ib=bi[cb==code]
        cellrows.append(dict(specification=spec['name'],minimum_rows_per_cell=min_count,code='|'.join(map(str,codes[code])),n_a=len(ia),n_b=len(ib),
            a_nn=float(a['nn'][ia].mean()),a_plic=float(a['plic'][ia].mean()),b_nn=float(b['nn'][ib].mean()),b_plic=float(b['plic'][ib].mean()),b_geometries=int(len(np.unique(b['geometry_id'][ib])))))
    # Two explicit estimands: physical-target distribution on common cells;
    # symmetric overlap distribution. No unsupported target rows imputed.
    for target in ['physical_on_common_cells','symmetric_overlap']:
        mass=nb.astype('f8') if target=='physical_on_common_cells' else np.minimum(na/na.sum(),nb/nb.sum())
        mass[~good]=0;mass/=mass.sum()
        wa=mass[ca[ka]]/na[ca[ka]];wb=mass[cb[kb]]/nb[cb[kb]]
        sa=stats(a,masks[0],wa);sb=stats(b,masks[1],wb)
        av,avar=weighted_moments(a,aa,wa);bv,bvar=weighted_moments(b,bb,wb)
        smd=np.divide(bv-av,np.sqrt((avar+bvar)/2),out=np.zeros_like(av),where=(avar+bvar)>1e-18)
        rec['estimates'].append(dict(target=target,a=sa,b=sb,b_minus_a_neural_mae=sb['neural_mae']-sa['neural_mae'],
            b_minus_a_excess=sb['mean_excess']-sa['mean_excess'],b_over_a_neural_mae=sb['neural_mae']/sa['neural_mae'],
            standardized_mean_difference=dict(zip(['folded_angle','log2_radius','center_fraction','courant','cos_theta','sin_theta','phase'],map(float,smd))),
            maximum_absolute_smd=float(abs(smd).max())))
    return rec,cellrows

def caliper_match(a,b,ma,mb):
    """One fixed rule, declared here before inspecting its result; no threshold search.
    Restore phase for direction, keep phase and Courant endpoints exact. Each
    physical row needs >=3 random candidates, and uses nearest up to5. Reuse is
    allowed, explicitly quantified. All target rows are equally weighted.
    """
    ai=np.flatnonzero(ma);bi=np.flatnonzero(mb);weights=np.zeros(len(a['q']));matched=[];pairs=[]
    endpoint_a=np.where(a['courants'][ai]==0,0,np.where(a['courants'][ai]==1,2,1))
    candidate_counts=[]; all_counts=[]; uses=np.zeros(len(a['q']),dtype='i4')
    for j in bi:
        dt=abs((a['theta'][ai]-b['theta'][j]+180)%360-180)
        dr=abs(a['logR'][ai]-b['logR'][j]);df=abs(a['f'][ai]-b['f'][j]);dc=abs(a['courants'][ai]-b['courants'][j])
        endpoint_b=0 if b['courants'][j]==0 else (2 if b['courants'][j]==1 else 1)
        eligible=(a['phase'][ai]==b['phase'][j])&(endpoint_a==endpoint_b)&(dt<=5)&(dr<=.5)&(df<=.1)&(dc<=.1)
        if endpoint_b==1:
            # Prevent an absolute-C caliper from pairing very small C with ordinary C.
            eligible &= (a['courants'][ai]>=b['courants'][j]/2)&(a['courants'][ai]<=b['courants'][j]*2)
        candidates=np.flatnonzero(eligible);all_counts.append(len(candidates))
        if len(candidates)<3:continue
        score=(dt[candidates]/5)**2+(dr[candidates]/.5)**2+(df[candidates]/.1)**2+(dc[candidates]/.1)**2
        chosen=candidates[np.argsort(score,kind='stable')[:5]];source=ai[chosen]
        weights[source]+=1/len(source);uses[source]+=1;matched.append(j);candidate_counts.append(len(candidates))
        for k,ii in zip(chosen,source):
            pairs.append(dict(physical_query_id=int(b['query_id'][j]),physical_geometry_id=int(b['geometry_id'][j]),random_query_id=int(a['query_id'][ii]),random_geometry_id=int(a['geometry_id'][ii]),target_weight_before_normalization=1/len(source),angle_difference_degrees=float(dt[k]),log2R_difference=float(dr[k]),center_fraction_difference=float(df[k]),courant_difference=float(dc[k])))
    am=weights>0;bm=np.zeros(len(b['q']),bool);bm[matched]=True
    if not matched:return dict(state='no_support',eligible_physical=len(bi)),pairs
    wa=weights[am];sa=stats(a,am,wa);sb=stats(b,bm)
    av,avar=weighted_moments(a,np.flatnonzero(am),wa);bv,bvar=weighted_moments(b,np.flatnonzero(bm),np.ones(len(matched)))
    smd=np.divide(bv-av,np.sqrt((avar+bvar)/2),out=np.zeros_like(av),where=(avar+bvar)>1e-18)
    return dict(state='complete',rule=dict(angle_degrees=5,log2_radius=.5,center_fraction=.1,courant_absolute=.1,courant_interior_ratio=[.5,2],phase='exact',courant_endpoint_class='exact0/exact1/interior',minimum_candidates=3,nearest_neighbors_maximum=5,distance='sum of squared caliper-normalized angle/log2R/f/C deviations',replacement=True,thresholds_tuned=False),
        eligible_random=len(ai),eligible_physical=len(bi),matched_physical=len(matched),coverage_physical=len(matched)/len(bi),
        unique_random_parents=int(am.sum()),coverage_random=float(am.sum()/len(ai)),matched_physical_parents=int(len(np.unique(b['geometry_id'][bm]))),
        pair_count=len(pairs),maximum_random_parent_reuse=int(uses.max()),random_parent_reuse_quantiles={str(q):float(np.quantile(uses[am],q)) for q in [.5,.9,.95,1]},
        candidates_all_target_quantiles={str(q):float(np.quantile(all_counts,q)) for q in [0,.25,.5,.75,1]},
        a=sa,b=sb,b_over_a_neural_mae=sb['neural_mae']/sa['neural_mae'],b_minus_a_excess=sb['mean_excess']-sa['mean_excess'],
        standardized_mean_difference=dict(zip(['folded_angle','log2_radius','center_fraction','courant','cos_theta','sin_theta','phase'],map(float,smd))),maximum_absolute_smd=float(abs(smd).max()),
        pair_delta_quantiles={key:{str(q):float(np.quantile([r[key] for r in pairs],q)) for q in [.5,.9,.95,1]} for key in ['angle_difference_degrees','log2R_difference','center_fraction_difference','courant_difference']},
        resolution_coverage=[dict(N=int(n),eligible=int(np.sum(b['N'][bi]==n)),matched=int(np.sum(b['N'][matched]==n))) for n in np.unique(b['N'][bi])]),pairs

def main():
    start=time.monotonic();OUT.mkdir(exist_ok=True);a=load('circle');p=load('physical')
    strata=[];sources=[]
    for name,d in [('random_circle',a),('physical',p)]:
        groups=[('all',np.ones(len(d['q']),bool))]
        if name=='physical':groups += [(label,d['family']==k) for k,label in enumerate(['physical_circle','ellipse','weak_sine'])]
        sources.append(dict(dataset=name,total_rows=len(d['q']),parent_geometries=int(len(np.unique(d['geometry_id']))),
            unique_sample_ids=int(len(np.unique(d['sample_id']))),resolved_rows=int(d['valid'].sum()),common_R4_512_rows=int(d['common'].sum()),
            rows_per_parent_min=int(np.unique(d['geometry_id'],return_counts=True)[1].min()),rows_per_parent_max=int(np.unique(d['geometry_id'],return_counts=True)[1].max()),
            query_id_unique=len(np.unique(d['query_id']))==len(d['query_id']),prediction_paths=d['input_prediction_paths']))
        for group,gmask in groups:
            for scope,smask in [('resolved_Rge4',d['valid']),('resolved_R4_512',d['common'])]:
                m=gmask&smask
                if not m.any(): continue
                base=stats(d,m); strata.append(dict(dataset=name,group=group,scope=scope,axis='overall',label='all',**base))
                desc=[('angle_nearest_axis',str(lo)+'..'+str(hi),(d['folded']>=lo)&(d['folded']<hi)) for lo,hi in [(0,5),(5,15),(15,30),(30,45.0001)]]
                desc += [('R_h',str(lo)+'..'+str(hi),(d['radius_cells']>=lo)&(d['radius_cells']<hi)) for lo,hi in [(4,8),(8,32),(32,128),(128,512.0001),(512.0001,float('inf'))]]
                desc += [('center_fraction',str(lo)+'..'+str(hi),(d['f']>=lo)&(d['f']<hi)) for lo,hi in [(0,.2),(.2,.5),(.5,.8),(.8,1.00001)]]
                desc += [('Courant',str(lo)+'..'+str(hi),(d['courants']>=lo)&(d['courants']<hi)) for lo,hi in [(0,.05),(.05,.25),(.25,.5),(.5,.75),(.75,1.00001)]]
                desc += [('phase',str(v),d['phase']==v) for v in [0,1]]
                desc += [('dominant_axis',str(v),d['dominant_axis']==v) for v in [0,1]]
                desc += [('declared_transform',str(v),d['transform']==v) for v in np.unique(d['transform'])]
                desc += [('resolution',str(v),d['N']==v) for v in np.unique(d['N'])]
                for axis,label,sel in desc:
                    if (m&sel).any():strata.append(dict(dataset=name,group=group,scope=scope,axis=axis,label=label,**stats(d,m&sel)))
    comparisons=[];cells=[];matches=[];matchpairs=[]
    for family,label in [(0,'physical_circle'),(1,'ellipse')]:
        mb=p['common']&(p['family']==family)
        for spec in SPECS:
            for minimum in ([1,5] if spec['name'] in ['primary_full_joint','fine_full_joint'] else [1]):
                rec,rows=standardize(a,p,a['common'],mb,spec,minimum)
                if rec: rec['comparison']=label;comparisons.append(rec)
                for row in rows:row['comparison']=label
                cells.extend(rows)
        match,pairs=caliper_match(a,p,a['common'],mb);match['comparison']=label;matches.append(match)
        for row in pairs:row['comparison']=label
        matchpairs.extend(pairs)
    # Resolution is not a matchable variable: random cell-normalized samples have N=-1.
    # Separately expose changing composition and within-parent refinement statistics.
    parentrows=[]
    for family,label in [(0,'physical_circle'),(1,'ellipse')]:
        for g in np.unique(p['geometry_id'][p['family']==family]):
            for scope,mask in [('resolved_Rge4',p['valid']),('resolved_R4_512',p['common'])]:
                m=mask&(p['geometry_id']==g)
                if m.any():parentrows.append(dict(group=label,geometry_id=int(g),scope=scope,**stats(p,m)))
    result=dict(state='complete',elapsed_seconds=time.monotonic()-start,
        metric='abs(float64(original float32 center VOF)*float64(predicted ratio)-float64 exact swept volume);average three absolute errors,never absolute error of ensemble prediction',
        seeds=SEEDS,baseline='native_aphros_production_flux',query_id_alignment_checked=True,
        support='resolved flag requires both local and conservative structural R/h>=4;comparison additionally local R/h<=512 because random set has no larger radius support',
        orientation='Offline weighted 3x3 VOF gradient only. theta restores declared phase,0..360;full partitions retain face-relative orientation and signs;folded partitions used only as sensitivity. No model input changed.',
        source_structure=sources,partition_definitions=SPECS,comparisons=comparisons,caliper_matches=matches,
        limitations=['Post-hoc diagnostic,not a blind model selection test or a causal shape effect.',
            'Physical samples have16 independent parent geometries per family;offset/transform/N rows are dependent. No query-IID significance or confidence claims.',
            'No common physical N:random N=-1,h=1 describes a cell-normalized radius sweep;matching N would yield zero support. Physical resolution is reported separately.',
            'Common-cell estimates exclude unsupported rows. Coverage and overlap mass are estimand-specific;none is the full physical/random population.',
            'Finite bins leave within-bin imbalance and omit higher geometry derivatives;fine-bin and min5 sensitivities change both resolution and overlap population.',
            'This estimates between-evaluation-distribution composition effects;it does not measure training density or prove a training-distribution failure.',
            'Parent-geometry mean CSV is descriptive only;R4..512 selections contain different numbers ofN per parent.'])
    save('results.json',result);csvout('strata.csv',strata);csvout('common_cells.csv',cells);csvout('parent_geometry.csv',parentrows);csvout('caliper_pairs.csv',matchpairs)
    stages=[]
    for match in matches:
        family=0 if match['comparison']=='physical_circle' else 1
        for stage,sa,sb in [('raw_resolved',stats(a,a['valid']),stats(p,p['valid']&(p['family']==family))),('common_R4_512',stats(a,a['common']),stats(p,p['common']&(p['family']==family))),('fixed_caliper_matched',match['a'],match['b'])]:
            stages.append(dict(comparison=match['comparison'],stage=stage,random_rows=sa['n'],physical_rows=sb['n'],random_nn=sa['neural_mae'],random_plic=sa['plic_mae'],random_ratio=sa['ratio'],physical_nn=sb['neural_mae'],physical_plic=sb['plic_mae'],physical_ratio=sb['ratio'],physical_over_random_nn=sb['neural_mae']/sa['neural_mae']))
    csvout('three_stage_comparison.csv',stages)
    flat=[]
    for c in comparisons:
        for e in c['estimates']:
            flat.append(dict(comparison=c['comparison'],partition=c['specification'],minimum_rows=c['minimum_rows_per_cell'],target=e['target'],coverage_random=c['coverage_a'],coverage_physical=c['coverage_b'],histogram_overlap_mass=c['histogram_overlap_mass'],shared_cells=c['shared_cells'],random_nn=e['a']['neural_mae'],random_plic=e['a']['plic_mae'],random_ratio=e['a']['ratio'],physical_nn=e['b']['neural_mae'],physical_plic=e['b']['plic_mae'],physical_ratio=e['b']['ratio'],physical_over_random_nn=e['b_over_a_neural_mae'],difference_excess=e['b_minus_a_excess'],max_abs_smd=e['maximum_absolute_smd'],random_ess=e['a']['weight_ess'],physical_ess=e['b']['weight_ess']))
    csvout('standardized_summary.csv',flat)
    save('reproducibility.json',dict(script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),input_dataset_sha256={name:hashlib.sha256((SOURCE/'datasets'/f'{name}.npz').read_bytes()).hexdigest() for name in ['circle','physical']},python_numpy=np.__version__,new_training=False,new_inference=False,original_files_modified=False))
    report=['# 冻结通量模型：条件误差与共同支持诊断','',
        '结论：数据组成差异能解释“随机圆总体赢PLIC、物理形状总体输”的相当一部分，但不能由本次诊断证明训练分布是唯一原因。方向、尺度、液量与Courant等接近时，随机圆本身也常输给PLIC。椭圆名称不是失败的因果解释。',
        '', '## 指标与独立性', '',
        '`|float64(原始float32中心VOF) × float64(预测ratio) − 精确swept_volume|`。神经网络先逐种子取绝对误差，再平均4101/4102/4103；不是先平均预测的ensemble。基线为原生Aphros生产PLIC。全部预测query_id与数据严格对齐。',
        '', '随机圆32768个独立base；物理集只有48个父几何（每类16个），各自跨9个偏移、4种phase/axis变换、9个N重复查询。15552行不是15552个独立几何。保留原resolved要求：局部及保守结构R/h均≥4。物理resolved14976行；共同R4..512仅4680行，其中圆3060、椭圆1620，弱正弦无该共同尺度支持。',
        '', '## 三阶段结果', '',
        'MAE以单元面积为单位，下表乘以10⁴显示；ratio仍为NN MAE / PLIC MAE。匹配行的随机圆使用实际匹配引用权重。', '',
        '|比较|阶段|随机NN|随机PLIC|随机ratio|物理NN|物理PLIC|物理ratio|',
        '|---|---|---:|---:|---:|---:|---:|---:|']
    names={'physical_circle':'物理圆','ellipse':'椭圆'};stagenames={'raw_resolved':'原始resolved','common_R4_512':'共同R4..512','fixed_caliper_matched':'固定caliper匹配子集'}
    for r in stages:
        report.append(f"|{names[r['comparison']]}|{stagenames[r['stage']]}|{r['random_nn']*1e4:.4f}|{r['random_plic']*1e4:.4f}|{r['random_ratio']:.3f}|{r['physical_nn']*1e4:.4f}|{r['physical_plic']*1e4:.4f}|{r['physical_ratio']:.3f}|")
    report += ['', '原始椭圆NN MAE实际比随机圆更低（0.297倍），但PLIC误差降得更多，导致ratio高到19.89。只比较ratio会把更小的分母误判成神经网络绝对误差变大。共同尺度限制后，物理圆ratio从5.18降至3.64，椭圆从19.89降至7.07；这不是全体标准化，只是去掉随机集无支持的R>512。',
        '', '## 单套预先写明的匹配规则', '',
        '只采用一套caliper，不搜索阈值：恢复声明phase后的完整VOF梯度方向差≤5°，|Δlog₂R|≤0.5，中心液量差≤0.1，Courant绝对差≤0.1且内部Courant比例在[0.5,2]；phase与Courant的exact0/exact1/interior类别完全相同。每个物理行至少3个随机候选，使用最多5个最近候选，允许重复引用。上述方向仅用于离线诊断，未成为推断输入。', '',
        '|比较|物理匹配覆盖（共同尺度内）|随机唯一父几何|随机权重ESS|物理父几何ESS|最大引用次数|最大均值SMD|',
        '|---|---:|---:|---:|---:|---:|---:|']
    for m in matches:
        report.append(f"|{names[m['comparison']]}|{m['matched_physical']}/{m['eligible_physical']}={100*m['coverage_physical']:.2f}%|{m['unique_random_parents']}|{m['a']['weight_ess']:.1f}|{m['b']['parent_weight_ess']:.2f}/16|{m['maximum_random_parent_reuse']}|{m['maximum_absolute_smd']:.3f}|")
    report += ['', '物理圆匹配后NN绝对MAE比匹配随机圆高7.72%；椭圆反而低12.34%。两边均输PLIC，随机圆分别为PLIC的2.58倍和6.63倍。物理圆相对随机圆的NN−PLIC绝对差额仍多5.31×10⁻⁵；椭圆则少1.86×10⁻⁵。因此残余ratio差别主要还包含PLIC基线精度差别，不能只归咎网络的形状外推。',
        '', '支持范围严格受限：匹配物理圆872行仅占原始resolved5184行的16.82%，椭圆398行仅占原始resolved4608行的8.64%。两类虽均覆盖16个父几何，绝不能当成全体物理分布结论。均值SMD较小不意味着所有高阶分布或几何性质完全相同；各对差值上限与分位数、引用关系均保存在JSON/CSV。',
        '', '## 固定分区敏感性与分辨率', '',
        '固定分区完整保留在results.json与standardized_summary.csv。粗完整方向联合分区（30°、4个R区、4个f区、7个C区、phase）覆盖物理圆99.61%、椭圆99.88%，但最大均值SMD分别0.329/0.868，不能声称可靠平衡。细分区且每格≥5行时覆盖降至18.40%/22.53%；对应物理目标下随机圆ratio为3.017/9.222、物理为3.600/12.180。方向折叠会掩盖相对通量面的差别，单独折叠方向调整不充分。不同分区和门槛改变了支持人群，数值不能用于择优宣称。',
        '', '随机数据N=-1、h=1表示以单元归一化的半径扫描，不是物理分辨率。若要求N相同，两个数据集没有共同支持。因此用R/h进行局部尺度比较，N仅对物理数据单列描述；strata.csv列出逐N、相位、axis变换、方向、R、液量和Courant，JSON记录匹配逐N覆盖。原物理集相同几何/偏移/变换跨N且Courant固定，不能把不同N的行视作独立重复。',
        '', '## 支持与不支持的假设', '',
        '- 支持：总体结论明显受评价数据的方向、局部尺度、中心液量和Courant组成及基线分母影响；有支持的相近局部条件下，圆也存在冻结NN明显输PLIC的case。',
        '- 不支持：把“椭圆”标签本身视作神经网络失败的因果解释；“物理ratio更高等于NN绝对误差更高”；“共同支持子集代表全部物理集”。',
        '- 尚不能判定：训练样本在这些条件是否稀疏、增加此类训练是否改善、网络容量或目标函数是否主因、全体物理分布经过完全标准化后差异多大。需要独立训练密度分析或后续新盲测；本任务无新训练、改权重、重标记或选模型。',
        '', '没有基于查询IID的p值/置信区间。父几何只有每类16个，全部内容作为冻结模型的描述性诊断，不能推导严格因果结论。',
        '', '## 复现与文件', '',
        '`analyze_conditional.py`仅需Python+NumPy，读取原npz与冻结预测，不调用GPU、不做新推断、不改原文件；运行约3秒。`results.json`保留完整定义、逐种子MAE、覆盖、权重ESS、匹配差值；`three_stage_comparison.csv`是上表；`caliper_pairs.csv`可追溯每次引用；其余CSV为分层、固定共同格、父几何与标准化摘要；`reproducibility.json`记录脚本/原数据SHA256。', '']
    (OUT/'report_zh.md').write_text('\n'.join(report),encoding='utf-8')
    print(json.dumps(dict(seconds=result['elapsed_seconds'],three_stage=stages,caliper_matches=matches),ensure_ascii=False))

if __name__=='__main__':main()
