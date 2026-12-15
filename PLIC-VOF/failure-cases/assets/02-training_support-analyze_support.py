"""Read-only support diagnostic for the locked three-seed flux model.

Run with Python + numpy/scipy. No model training or GPU use. Full training
bases are searched exactly, including the four actual flux augmentations.
"""
from pathlib import Path
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']: os.environ[k]='2'
import csv, datetime, hashlib, json, time, sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'vendor'))
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
R=Path(__file__).resolve().parent; W=R.parents[1]; F=W/'plic-pareto-resolved-20261126'

def load(p):
    with np.load(p) as z:return {k:z[k] for k in z.files}
def write(name,obj): (R/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def table(name,rows):
    with (R/name).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def aug(x):return np.concatenate([x,x[:,::-1,:],1-x,1-x[:,::-1,:]]).astype('f4').astype('f8')
def flat(d):return d['stencils'][:,1:6,1:6].reshape(-1,25).astype('f8')/5
def angle(d):
    x=d['stencils'][:,2:5,2:5].astype('f8');w=np.array([1,2,1]);gx=((x[:,:,2]-x[:,:,0])*w).sum(1);gy=((x[:,0,:]-x[:,2,:])*w).sum(1)
    a=np.arctan2(gy,gx);return np.abs((a+np.pi/4)%(np.pi/2)-np.pi/4)*180/np.pi
def summary(a):return dict(mean=float(np.mean(a)),p10=float(np.quantile(a,.1)),median=float(np.median(a)),p90=float(np.quantile(a,.9)),p95=float(np.quantile(a,.95)),max=float(np.max(a)))
def main():
    start=time.monotonic();rng=np.random.default_rng(20261130)
    old=load(W/'operator-ablation-20261122/03-data-stencil/data/enhanced_train.npz');keep=abs(old['curvature'])<=.25;old={k:v[keep] for k,v in old.items()}
    new=load(F/'data/train.npz');grid=load(F/'data/train_multic.npz')['courant_grid'].astype('f8')
    ov=load(W/'operator-ablation-20261122/03-data-stencil/data/enhanced_validation.npz');keep=abs(ov['curvature'])<=.25;ov={k:v[keep] for k,v in ov.items()};nv=load(F/'data/validation.npz')
    # 4096 deterministic uniform validation bases from each source. New-circle
    # validation is evaluated at its originally stored C, not forced to grid.
    ov={k:v[ix] for ix in [np.sort(rng.choice(len(ov['flux']),4096,replace=False))] for k,v in ov.items()}
    nv={k:v[ix] for ix in [np.sort(rng.choice(len(nv['flux']),4096,replace=False))] for k,v in nv.items()}
    datasets={'validation_old':ov,'validation_circle':nv,'circle':load(F/'flux_blind_test/datasets/circle.npz'),'physical':load(F/'flux_blind_test/datasets/physical.npz')}
    lengths={k:len(d['flux']) for k,d in datasets.items()};X=np.concatenate([flat(d) for d in datasets.values()]);C=np.concatenate([d['courants'] for d in datasets.values()]).astype('f8')
    ox=old['stencils'][:,1:6,1:6].astype('f8');nx=new['stencils'][:,1:6,1:6].astype('f8')
    print('building trees',len(old['flux']),len(new['flux']),len(X),flush=True)
    old_tree=cKDTree(np.column_stack([aug(ox).reshape(-1,25)/5,np.tile(old['courants'],4)]))
    new_raw=cKDTree(nx.reshape(-1,25)/5);new_tree=cKDTree(aug(nx).reshape(-1,25)/5)
    print('querying exact neighbours',flush=True)
    od,oi=old_tree.query(np.column_stack([X,C]),k=[1,8],workers=2)
    nd,ni=new_tree.query(X,k=[1,8],workers=2);rd,ri=new_raw.query(X,k=1,workers=2)
    dc=np.min(abs(C[:,None]-grid[None,:]),axis=1)
    nj=np.sqrt(nd[:,0]**2+dc**2);joint=np.minimum(od[:,0],nj)
    masses={}
    for radius in [.02,.04]:
        old_count=old_tree.query_ball_point(np.column_stack([X,C]),radius,workers=2,return_length=True)
        new_count=np.zeros(len(X),dtype='i8')
        for cc in grid:
            use=abs(C-cc)<radius
            new_count[use]+=new_tree.query_ball_point(X[use],np.sqrt(radius**2-(C[use]-cc)**2),workers=2,return_length=True)
        masses[f'objective_mass_r{radius:.2f}']=.5*old_count/(4*len(old['flux']))+.5*new_count/(4*16*len(new['flux']))
    # New-circle fixed-grid Courant product allows exact nearest joint query
    # without constructing 131072*4*16 vectors; geometry/C minima separate.
    offset=0;raw={};rows=[];dist_rows=[];state_rows=[];occupancy=[]
    thresholds=dict(old_validation_p95=float(np.quantile(od[:4096,0],.95)),circle_validation_p95=float(np.quantile(nj[4096:8192],.95)),mixture_validation_p95=float(np.quantile(joint[:8192],.95)),geometry_circle_validation_p95=float(np.quantile(nd[4096:8192,0],.95)))
    # Fixed, interpretable bins; equal-probability phase and row-reflection
    # augmentations leave folded direction unchanged; f is paired with 1-f.
    fedges=np.array([0,.002,.05,.2,.8,.95,.998,1.000001]);aedges=np.array([0,5,15,30,45.00001]);qedges=np.array([0,1/512,1/128,1/32,1/8,.2500001]);cedges=np.array([0,.05,.25,.5,.75,.95,1.000001])
    def features(d):return [abs(d['curvature']),angle(d),d['stencils'][:,3,3].astype('f8'),d['courants'].astype('f8')]
    def code(q,a,f,c):
        return np.ravel_multi_index(tuple(np.clip(np.searchsorted(e,v,side='right')-1,0,len(e)-2) for e,v in zip([qedges,aedges,fedges,cedges],[q,a,f,c])),(5,4,7,6))
    totalbins=5*4*7*6;mass=np.zeros(totalbins)
    for name,d in [('old',old),('circle',new)]:
        q,a,f,c=features(d)
        for ff in [f,1-f]:
            cs=[c] if name=='old' else [np.full(len(c),cc) for cc in grid]
            for cc in cs:mass+=np.bincount(code(q,a,ff,cc),minlength=totalbins)*(.5/2/len(cs)/len(c))
        state_rows.append(dict(source=name,bases=len(c),q_abs_min=float(q.min()),q_abs_max=float(q.max()),fraction_min=float(f.min()),fraction_max=float(f.max()),angle_lt5_percent=float(100*np.mean(a<5)),angle_lt15_percent=float(100*np.mean(a<15)),C_stored_min=float(c.min()),C_stored_max=float(c.max()),C_stored_zero=int((c==0).sum()),C_stored_one=int((c==1).sum())))
    for name,d in datasets.items():
        n=lengths[name];s=slice(offset,offset+n);offset+=n
        q,a,f,c=features(d);bins=code(q,a,f,c);support=mass[bins]
        arrays=dict(old_joint_nn=od[s,0],old_joint_k8=od[s,1],circle_geometry_nn=nd[s,0],circle_geometry_k8=nd[s,1],circle_geometry_raw_nn=rd[s],circle_joint_nn=nj[s],mixture_joint_nn=joint[s],nearest_C_grid_delta=dc[s],state_bin_training_probability=support)
        arrays.update({key:value[s] for key,value in masses.items()})
        raw[name]=arrays
        for key,v in arrays.items():dist_rows.append(dict(dataset=name,measure=key,**summary(v)))
        if name.startswith('validation'):continue
        pp=F/'flux_blind_test/predictions'/name
        pred=np.stack([load(next(pp.glob(f'*seed{seed}*.npz')))['prediction'] for seed in [4101,4102,4103]]).astype('f8')
        bp=load(pp/'native_aphros_production_flux.npz')['prediction'].astype('f8');truth=d['swept_volume'];ne=abs(f[None]*pred-truth[None]).mean(0);be=abs(f*bp-truth);finite=np.isfinite(bp)&np.isfinite(pred).all(0)
        resolved=d['resolved']&(d['radius_cells']>=4);valid=finite&resolved
        raw[name].update(neural_error=ne,native_error=be,finite=finite,resolved=resolved,family=d['family'],query_index=np.arange(n))
        subsets=[('all',np.ones(n,bool))]+[(f'family_{fam}',d['family']==fam) for fam in np.unique(d['family'])]
        for label,subset in subsets:
            mask=valid&subset
            groups=[('all',mask),('NN_loses',mask&(ne>be)),('NN_wins_or_ties',mask&(ne<=be))]
            for lo,hi in [(0,5),(5,15),(15,30),(30,45.00001)]:groups.append((f'angle_{lo}_{min(hi,45):g}',mask&(a>=lo)&(a<hi)))
            for lo,hi in [(4,8),(8,32),(32,128),(128,512),(512,float('inf'))]:groups.append((f'R_{lo}_{hi}',mask&(d['radius_cells']>=lo)&(d['radius_cells']<hi)))
            groups.extend([('within_validation95',mask&(joint[s]<=thresholds['mixture_validation_p95'])),('beyond_validation95',mask&(joint[s]>thresholds['mixture_validation_p95']))])
            for group,m in groups:
                if not m.any():continue
                v=dict(dataset=name,family=label,group=group,samples=int(m.sum()),neural_mae=float(ne[m].mean()),PLIC_mae=float(be[m].mean()),ratio=float(ne[m].mean()/be[m].mean()) if be[m].mean()>1e-15 else None,loss_percent=float(100*np.mean(ne[m]>be[m])),joint_NN_median=float(np.median(joint[s][m])),joint_NN_p95=float(np.quantile(joint[s][m],.95)),geometry_NN_median=float(np.median(nd[s,0][m])),old_NN_median=float(np.median(od[s,0][m])),beyond_validation95_percent=float(100*np.mean(joint[s][m]>thresholds['mixture_validation_p95'])),state_bin_empty_percent=float(100*np.mean(support[m]==0)),state_bin_probability_median=float(np.median(support[m])))
                v.update({key+'_median':float(np.median(value[s][m])) for key,value in masses.items()})
                v.update({key+'_empty_percent':float(100*np.mean(value[s][m]==0)) for key,value in masses.items()})
                rows.append(v)
            # Correlation descriptive only; error/geometry/state confounding remains.
            for metric,vals in [('neural_error',ne),('native_error',be),('excess',ne-be),('loss_indicator',(ne>be).astype(float))]:
                rho=spearmanr(joint[s][mask],vals[mask]).statistic
                occupancy.append(dict(dataset=name,family=label,metric=metric,samples=int(mask.sum()),spearman_rho=float(rho) if np.isfinite(rho) else None))
        print(name,'done',time.monotonic()-start,flush=True)
    for name,arrays in raw.items():np.savez_compressed(R/f'{name}_support.npz',**arrays)
    table('support_strata.csv',rows);table('distance_distributions.csv',dist_rows);table('training_states.csv',state_rows);table('distance_error_correlations.csv',occupancy)
    summary_obj=dict(state='complete',created=datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=-7))).isoformat(timespec='seconds'),elapsed_seconds=time.monotonic()-start,train_bases=dict(old=len(old['flux']),circle=len(new['flux'])),validation_sample=dict(old=4096,circle=4096,seed=20261130),thresholds=thresholds,records=rows,correlations=occupancy,native_nonfinite={name:int((~raw[name]['finite']).sum()) for name in ['circle','physical']},resolved_queries={name:int(raw[name]['resolved'].sum()) for name in ['circle','physical']},metric='sqrt(mean((VOF_5x5_query-VOF_5x5_train)^2)+(C_query-C_train)^2); no learned whitening',search='Full actual train bases, exact scipy cKDTree workers=2. Old 4 augmentations; circle 4 augmentations x full16C Cartesian product, evaluated by separability. Additional circle geometry-only and raw/noaugmentation distances.',warning='Distances and validation percentiles are descriptive support proxies, not strict OOD evidence or causal attribution. Binned probabilities use actual 0.5/0.5 source objective weights and equal phase/Cgrid weights; fold direction removes row-reflection multiplicity. Test rows and seeds are correlated. Finite primary comparisons retain resolved R/h>=4, original native nonfinite preserved in NPZ and counted. No GPU/training used.')
    write('support_summary.json',summary_obj)
    files=['plic-pareto-resolved-20261126/deployment_selection_locked.json','plic-pareto-resolved-20261126/stage2_courant_objective/train_stage2.py','plic-pareto-resolved-20261126/stage2_courant_objective/protocol.json','plic-pareto-resolved-20261126/stage2_courant_objective/training_protocol.json','plic-pareto-resolved-20261126/train_resolved.py','plic-pareto-resolved-20261126/data/generation_protocol.json','operator-ablation-20261122/03-data-stencil/protocol.json','operator-ablation-20261122/03-data-stencil/data/enhanced_train.npz','plic-pareto-resolved-20261126/data/train.npz','plic-pareto-resolved-20261126/data/train_multic.npz']
    write('source_manifest.json',dict(files=[dict(path=p,sha256=hashlib.sha256((W/p).read_bytes()).hexdigest()) for p in files],stage1='compact_s5_w64_b16 initialized from scratch,12000 steps;50:50 resolved enhanced cubic/newcircle mixture,single stored C;ratio+volume MSE',stage2='Initialized from stage1 selected checkpoints,12000 steps;0.5 old transported-volume L1 +0.5 circle transported-volume L1. Old batch512,new basebatch256 with all16C averaged perbase. Uniform base sampling with replacement.',augmentations='independent0.5 phase complement and0.5 row reflection. No flux transpose augmentation. Row-reflection also hard averaged in model.',Cgrid=grid.tolist(),circle_original_stored_C_used_in_stage2_training=False,curvature_10M_bank_used_for_this_flux=False,geometry_independent_count=len(old['flux'])+len(new['flux']),C16_targets_are_not_independent_geometries=True))
    manifest=json.loads((R/'source_manifest.json').read_text(encoding='utf-8'))
    manifest.update(model=dict(architecture='compact_monotone_flux_v1',linear_sizes=[25,64,64,16],hidden_layers=2,hidden_width=64,linear_layers_including_output=3,activation='GELU',trainable_parameters=6864,parameter_formula='26*64+65*64+65*16',stencil='5x5 raw VOF',courant_input='C used by deterministic CDF decoder;not concatenated to MLP',head='16 positive softplus masses,normalized cumulative piecewise-linear CDF;row-reflection mass average;capacity bounds and hard C0/C1 endpoints',seeds=[4101,4102,4103],selected_stage2_steps=[11400,12000,12000]),old_generator='operator-ablation-20261122/03-data-stencil/run_training.py:sample_coeff/make_data;stored random50% Cartesian transpose and50% phase before online augmentation,stored C uniform[0,1]',state_bins=dict(q_abs=qedges.tolist(),folded_gradient_angle_degrees=aedges.tolist(),f=fedges.tolist(),C=cedges.tolist(),interpretation='Coarse bin occupancy only;not completeness of derivatives or labels. q=0 included in first bin.'),local_mass_definition='Sum of actual training objective probability within joint metric balls r=.02/.04: .5*old_count/(4*Nold)+.5*new_count/(4*16*Ncircle). Exact virtual augmentation/C variants,not independent geometry counts.')
    write('source_manifest.json',manifest)
    print('complete',time.monotonic()-start,flush=True)
if __name__=='__main__':main()
