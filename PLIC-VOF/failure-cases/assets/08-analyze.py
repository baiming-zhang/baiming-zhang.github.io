"""Read-only post-hoc localization of frozen neural operator failure cases."""
from pathlib import Path
import os,sys,time,json,csv,base64,html
os.environ.setdefault('OMP_NUM_THREADS','2')
import numpy as np
R=Path(__file__).resolve().parent;W=R.parent
C=W/'curvature-data-scale-10m-20261130';F=W/'plic-pareto-resolved-20261126/flux_blind_test'
SEEDS=[4101,4102,4103]

def write(p,d):
    p.parent.mkdir(parents=True,exist_ok=True);tmp=p.with_suffix(p.suffix+'.tmp');tmp.write_text(json.dumps(d,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8');tmp.replace(p)

def table(path,rows):
    if not rows:return
    with path.open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def stats(errors,native,mask):
    n=int(mask.sum())
    if not n:return None
    e=errors[:,mask];b=native[mask];mean=e.mean(0);excess=mean-b
    return dict(samples=n,neural_mae=float(mean.mean()),native_mae=float(b.mean()),
       error_ratio=float(mean.mean()/b.mean()) if b.mean()>1e-12 else None,
       loss_query_percent=float(100*np.mean(mean>b)),all_three_lose_percent=float(100*np.mean(np.all(e>b[None],axis=0))),
       mean_excess=float(excess.mean()),positive_excess_sum=float(np.maximum(excess,0).sum()),
       seed_maes=[float(v.mean()) for v in e],native_total_error=float(b.sum()))

def qbins(q):
    a=np.abs(q)
    return [('plane',a==0),('R>=512',(a>0)&(a<=1/512)),('R128-512',(a>1/512)&(a<=1/128)),
       ('R32-128',(a>1/128)&(a<=1/32)),('R8-32',(a>1/32)&(a<=1/8)),('R4-8',(a>1/8)&(a<=1/4)),('R<4',a>1/4)]

def strata(q,f,family,c=None,angle=None,N=None):
    result=[('all','all',np.ones(len(q),bool))]
    result += [('q_radius',label,m) for label,m in qbins(q)]
    for value in np.unique(family):result.append(('family',str(value),family==value))
    for lo,hi in [(0,.05),(.05,.2),(.2,.8),(.8,.95),(.95,1.00001)]:result.append(('centre_fraction',f'{lo:g}-{min(hi,1):g}',(f>=lo)&(f<hi)))
    if c is not None:
        for lo,hi in [(0,.05),(.05,.25),(.25,.5),(.5,.75),(.75,.95),(.95,1.00001)]:result.append(('courant',f'{lo:g}-{min(hi,1):g}',(c>=lo)&(c<hi)))
    if angle is not None:
        # Fold normal direction to 0..45 degrees. Complement and axis variants share this descriptor.
        a=np.abs((angle+np.pi/4)%(np.pi/2)-np.pi/4)*180/np.pi
        for lo,hi in [(0,5),(5,15),(15,30),(30,45.0001)]:result.append(('orientation_degrees',f'{lo:g}-{min(hi,45):g}',(a>=lo)&(a<hi)))
    if N is not None:
        for n in np.unique(N):result.append(('resolution',str(n),N==n))
    return result

def coverage_on_test():
    sys.path.insert(0,str(C));import coverage as cv
    train=cv.load('train');val=cv.load('validation');test=cv.load('test');hit=np.zeros(len(test['q']),bool);counts=np.zeros(len(hit),dtype='i4')
    for name in cv.NAMES:
        ti=cv.indices(train,name);vi=cv.indices(val,name);qi=cv.indices(test,name);vc=cv.coordinates(np.asarray(val['params'][vi]),name)
        edges=[]
        for j in range(vc.shape[1]):
            e=np.unique(np.quantile(vc[:,j],np.arange(1,64)/64));edges.append(e[(e>vc[:,j].min())&(e<vc[:,j].max())])
        total=int(np.prod([len(e)+1 for e in edges]));bank=np.zeros(total,dtype='i4')
        for a in range(0,len(ti),262144):
            ix=ti[a:a+262144];code=cv.encode(cv.coordinates(np.asarray(train['params'][ix]),name),edges);np.add.at(bank,code,1)
        code=cv.encode(cv.coordinates(np.asarray(test['params'][qi]),name),edges);counts[qi]=bank[code];hit[qi]=bank[code]>0
    return hit,counts

def choose(errors,native,mask):
    ix=np.flatnonzero(mask&np.all(errors>native[None],axis=0))
    if not len(ix):return None
    # Typical losing query: median excess within predeclared descriptor stratum, not the global worst outlier.
    delta=errors[:,ix].mean(0)-native[ix];return int(ix[np.argsort(delta)[len(ix)//2]])

def main():
    begin=time.monotonic();R.mkdir(exist_ok=True)
    protocol=dict(kind='Post-hoc diagnostic on previously evaluated frozen test data;future architecture comparison needs a new untouched final test',
       primary_baselines=dict(flux='Actual Aphros production PLIC;SimLiquid PLIC also reported separately',curvature='Actual Aphros particles curvature;SimLiquid particles also separately;not PLIC'),
       model_aggregation='Mean of three independent absolute errors,not ensemble prediction;all three per-seed errors retained',
       loss_definition='Mean neural absolute error > native absolute error;native failures excluded only from explicit finite comparison and separately counted',
       selection='Representative examples have median positive error excess among all-three-seed losing queries in fixed shape strata;not worst-case cherry-picks',
       units=dict(flux='abs(raw float32 centre fraction * predicted transported fraction - exact swept area),unit cell area1',curvature='abs(predicted q-exact q),q=kappa*h'),
       no_retraining=True,no_new_simulation=True,no_original_files_modified=True)
    write(R/'protocol.json',protocol);rows=[];examples=[];sets={};coverage,counts=coverage_on_test()
    q=np.asarray(np.load(C/'data/test/q.npy'),dtype='f8');x=np.load(C/'data/test/x.npy',mmap_mode='r');fam=np.load(C/'data/test/family.npy');params=np.load(C/'data/test/params.npy');flags=np.load(C/'data/test/flags.npy')
    with np.load(C/'predictions/native_test.npz') as z:refs={k:z[k] for k in z.files}
    finite=np.isfinite(refs['aphros'])&np.isfinite(refs['simliquid']);failures={k:int((~np.isfinite(v)).sum()) for k,v in refs.items()}
    angle=np.arctan2(params[:,1],params[:,0]);angle=np.where(fam==0,np.arctan(params[:,1]),angle)
    # Cubic coefficients are canonical before transpose. Only circle angle is used for orientation strata.
    desc=strata(q,np.asarray(x[:,3,3]),fam)
    desc += [('training_bin',label,m) for label,m in [('unseen',~coverage),('1-9',(counts>=1)&(counts<10)),('10-99',(counts>=10)&(counts<100)),('100+ ',counts>=100)]]
    for k in [3,5]:
        pred=np.stack([np.load(C/f'predictions/s{k}_n10000000_seed{s}.npy') for s in SEEDS]);err=abs(pred-q[None]);be=abs(refs['aphros']-q)
        sets[f'curvature{k}']=dict(errors=err,native_error=be,q=q,f=np.asarray(x[:,3,3]),finite=finite,family=fam)
        for backend in ['aphros','simliquid']:
            nb=abs(refs[backend]-q)
            for axis,label,m in desc:
                v=stats(err,nb,m&finite)
                if v:rows.append(dict(operator='curvature',dataset='mixed_10M_test',stencil=k,baseline=backend,axis=axis,label=label,**v))
        if k==3:choices=[('plane',q==0)]
        else:choices=[('plane',q==0),('circle_R4_8',(fam==1)&(abs(q)>1/8)&(abs(q)<=1/4)),('weak_cubic',(fam==0)&(abs(q)>0)&(abs(q)<.001))]
        for label,m in choices:
            i=choose(err,be,m&finite)
            if i is None:continue
            a=(7-k)//2;examples.append(dict(operator='curvature',stencil=k,label=label,index=i,x=x[i,a:a+k,a:a+k].tolist(),truth=float(q[i]),
               neural_predictions=pred[:,i].tolist(),native_prediction=float(refs['aphros'][i]),neural_abs_errors=err[:,i].tolist(),native_abs_error=float(be[i]),
               family=int(fam[i]),parent_parameters=params[i].tolist(),transform_flags=flags[i].tolist(),training_bin_samples=int(counts[i]),q=float(q[i]),centre_fraction=float(x[i,3,3])))
    for name in ['circle','physical']:
        with np.load(F/f'datasets/{name}.npz') as z:d={k:z[k] for k in z.files}
        pp=F/'predictions'/name
        pred=np.stack([np.load(next(pp.glob(f'*seed{s}*.npz')))['prediction'] for s in SEEDS]).astype('f8')
        refs={b:np.load(pp/f'{m}.npz')['prediction'] for b,m in [('aphros','native_aphros_production_flux'),('simliquid','native_simliquid_flux')]}
        f=d['stencils'][:,3,3].astype('f8');truth=d['swept_volume'];err=abs(f[None]*pred-truth[None]);finite=d['resolved']&np.isfinite(pred).all(0)&np.isfinite(refs['aphros'])&np.isfinite(refs['simliquid'])
        be=abs(f*refs['aphros']-truth);sets['flux_'+name]=dict(errors=err,native_error=be,q=d['q'],f=f,finite=finite,family=d['family'])
        desc=strata(d['q'],f,d['family'],c=d['courants'],angle=d.get('angle'),N=d['N'])
        for backend,ref in refs.items():
            nb=abs(f*ref-truth)
            for axis,label,m in desc:
                v=stats(err,nb,m&finite)
                if v:rows.append(dict(operator='flux',dataset=name,stencil=5,baseline=backend,axis=axis,label=label,**v))
        if name=='circle':choices=[('circle_R4_8',(d['radius_cells']>=4)&(d['radius_cells']<8)),('circle_R128_512',(d['radius_cells']>=128)&(d['radius_cells']<=512))]
        else:choices=[('ellipse',d['family']==1),('weak_sine',d['family']==2)]
        for label,m in choices:
            i=choose(err,be,m&finite)
            if i is None:continue
            examples.append(dict(operator='flux',dataset=name,stencil=5,label=label,index=i,x=d['stencils'][i,1:6,1:6].tolist(),truth=float(truth[i]),
               neural_predictions=(f[i]*pred[:,i]).tolist(),native_prediction=float(f[i]*refs['aphros'][i]),neural_abs_errors=err[:,i].tolist(),native_abs_error=float(be[i]),
               q=float(d['q'][i]),radius_cells=float(d['radius_cells'][i]),courant=float(d['courants'][i]),centre_fraction=float(f[i]),
               N=int(d['N'][i]),family=int(d['family'][i])))
    table(R/'strata.csv',rows);write(R/'examples.json',examples)
    np.savez_compressed(R/'per_query_errors.npz',**{name+'_'+k:v for name,a in sets.items() for k,v in a.items()})
    s=json.loads((F.parent/'stage3_runtime_symmetry/runtime_shared_results/summary.json').read_text());grid=[]
    for g in s['groups']:
        if g['mode']!='resident':continue
        item=dict(scene=g['scene'],N=g['N'],active_queries=g['actual_queries'],neural_mae=g['error_mean'])
        for backend in ['aphros','simliquid']:
            pp=[r for r in s['native_points'] if r['fixture_id']==g['fixture_id'] and r['backend']==backend]
            v=[r['error'] for r in pp];assert np.max(v)-np.min(v)<1e-12
            item[backend+'_mae']=v[0];item[backend+'_neural_over_native']=g['error_mean']/v[0]
        grid.append(item)
    table(R/'true_grid_cases.csv',grid)
    total=[r for r in rows if r['axis']=='all' and r['baseline']=='aphros']
    result=dict(state='complete',elapsed_seconds=time.monotonic()-begin,overall=total,native_curvature_failures=failures,examples=len(examples),strata=len(rows),true_grid_cases=grid,
       caveats=['Already-seen test now serves as diagnostic development data,not future blind model selection','Family/scale strata are post-hoc descriptions,not causal proof of data shortage or network capacity','Cross-resolution physical queries share geometry,so are not IID geometries','No timing rerun or new simulation performed'])
    write(R/'analysis.json',result)
    print(json.dumps(result,ensure_ascii=False),flush=True)

if __name__=='__main__':main()
