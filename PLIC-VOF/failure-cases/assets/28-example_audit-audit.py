"""Targeted, CPU-only independent failure audit. Does not import training/evaluation drivers."""
from pathlib import Path
import json, hashlib, ctypes, time, os
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
import numpy as np
R=Path(__file__).resolve().parent;W=R.parents[1];F=W/'plic-pareto-resolved-20261126/flux_blind_test'
X32,V32=np.polynomial.legendre.leggauss(32);X64,V64=np.polynomial.legendre.leggauss(64)

def integrate(fun,knots):
    def part(l,r,depth=0):
        m=(l+r)/2;h=(r-l)/2
        a=h*np.dot(V32,fun(m+h*X32));b=h*np.dot(V64,fun(m+h*X64))
        if abs(a-b)<1e-12 or depth==12:return b
        return part(l,m,depth+1)+part(m,r,depth+1)
    return sum(part(l,r) for l,r in zip(knots[:-1],knots[1:]) if r>l)

def ellipse_area(cx,cy,a,b,xl,xh,yl,yh):
    if xh<=xl:return 0.
    cuts=[xl,xh,cx-a,cx+a]
    for y in [yl,yh]:
        t=abs((y-cy)/b)
        if t<1:
            dx=a*np.sqrt((1-t)*(1+t));cuts.extend([cx-dx,cx+dx])
    cuts=np.unique(np.clip(cuts,xl,xh))
    def fun(x):
        t=abs((x-cx)/a);rad=b*np.sqrt(np.maximum(0,(1-t)*(1+t)))
        return np.where(t<1,np.maximum(0,np.minimum(yh,cy+rad)-np.maximum(yl,cy-rad)),0)
    return integrate(fun,cuts)

def area_function(name,d,i):
    if name=='circle':
        a=b=float(d['radius_cells'][i]);cx=float(d['cx'][i]);cy=float(d['cy'][i])
        return lambda *args:ellipse_area(cx,cy,a,b,*args)
    p=d['physical_parameters'][d['physical_id'][i]];sx,sy=d['offsets'][d['offset_id'][i]];h=d['h'][i]
    if p[0]<2:
        a,b=p[1:3]/h;cx=-a*np.cos(p[3])-sx;cy=-b*np.sin(p[3])-sy
        return lambda *args:ellipse_area(cx,cy,a,b,*args)
    def fun(x):
        xx=h*(x+sx)
        return (p[4]*xx+2*p[5]*np.sin(p[6]*xx/2)*np.cos(p[7]+p[6]*xx/2))/h-sy
    def area(xl,xh,yl,yh):
        cuts=[xl,xh]
        for level in [yl,yh]:
            l,r=xl,xh;fl=fun(l)-level;fr=fun(r)-level
            if fl*fr<0:
                for _ in range(60):
                    m=(l+r)/2
                    if fl*(fun(m)-level)<=0:r=m
                    else:l=m;fl=fun(l)-level
                cuts.append((l+r)/2)
        return integrate(lambda x:np.clip(fun(x)-yl,0,yh-yl),sorted(cuts))
    return area

def oracle(name,d,i,window=False):
    area=area_function(name,d,i);tr=int(d['transform'][i]);c=float(d['courants'][i])
    vol=area(-.5,.5,.5-c,.5) if tr&1 else area(.5-c,.5,-.5,.5)
    f=area(-.5,.5,-.5,.5)
    if tr&2:f=1-f;vol=c-vol
    if c==0:vol=0.
    if c==1:vol=f
    if not window:return f,vol
    x=np.array([[area(xx-.5,xx+.5,yy-.5,yy+.5) for xx in range(-3,4)] for yy in range(3,-4,-1)])
    if tr&1:x=x.T[::-1,::-1]
    if tr&2:x=1-x
    return f,vol,x

def stats(e,b,m):
    en=e[:,m].mean(0);bn=b[m]
    return dict(n=int(m.sum()),neural_mae=float(en.mean()),plic_mae=float(bn.mean()),ratio=float(en.mean()/bn.mean()) if bn.mean()>0 else None,
        neural_worse_percent=float(100*np.mean(en>bn)),all_three_worse_percent=float(100*np.mean((e[:,m]>bn).all(0))),
        neural_error_quantiles=np.quantile(en,[0,.25,.5,.75,.9,.99,1]).tolist(),plic_error_quantiles=np.quantile(bn,[0,.25,.5,.75,.9,.99,1]).tolist())

def main():
    start=time.monotonic();result=dict(metric='mean of three independent abs(float32_center*predicted_ratio-exact_swept_volume); unit cell area=1',datasets=[],examples=[],native_boundary={})
    libpath=F.parent/'native_validation/libaphros_production.so';lib=ctypes.CDLL(str(libpath));fn=lib.aphros_native_eval
    fn.argtypes=[ctypes.c_int,ctypes.c_void_p,ctypes.c_int,ctypes.c_int64,ctypes.c_void_p,ctypes.c_void_p,ctypes.c_void_p,ctypes.c_void_p]
    def native(x,c):
        x=np.ascontiguousarray(x,dtype='f8');c=np.ascontiguousarray(c,dtype='f8');out=np.zeros(len(x),dtype='f8')
        code=fn(0,x.ctypes.data,x.shape[1],len(x),c.ctypes.data,out.ctypes.data,None,None);assert code==0
        return out
    saved_arrays={};selected=[]
    for name in ['circle','physical']:
        d=dict(np.load(F/'datasets'/f'{name}.npz'));pp=F/'predictions'/name;pred=[];bindings=[]
        for p in sorted(pp.glob('*.npz')):
            z=dict(np.load(p));meta=json.loads(p.with_suffix('.json').read_text());align=np.array_equal(z['query_id'],d['query_id'])
            sha=hashlib.sha256(p.read_bytes()).hexdigest()==meta['prediction_sha256'];ds=hashlib.sha256((F/'datasets'/f'{name}.npz').read_bytes()).hexdigest()==meta['identity']['dataset_sha256']
            bindings.append(dict(file=p.name,query_id_aligned=bool(align),hash_matches=sha,dataset_binding_matches=ds,nonfinite=int((~z['valid']).sum())))
            assert align and sha and ds
            if 'seed' in p.name:pred.append(z['prediction'].astype('f8'))
        pred=np.stack(pred);bp=np.load(pp/'native_aphros_production_flux.npz')['prediction'];f=d['stencils'][:,3,3].astype('f8');f64=d['center_fraction'];t=d['swept_volume'];m=d['resolved'];e=abs(f[None]*pred-t);b=abs(f*bp-t);en=e.mean(0)
        row=dict(dataset=name,alignment_and_binding=bindings,unique_query_ids=int(len(np.unique(d['query_id']))),resolved=int(m.sum()),raw=int(len(m)),strata=[],float_precision={})
        for fam in np.unique(d['family']):
            mm=m&(d['family']==fam)
            for scope,condition in [('all',np.ones(len(m),bool)),('interior_c',(d['courants']>0)&(d['courants']<1)),('R4_512',(d['radius_cells']>=4)&(d['radius_cells']<=512))]:
                mask=mm&condition
                if mask.any():row['strata'].append(dict(family=int(fam),scope=scope,**stats(e,b,mask)))
            for metric,ee,bb in [('f32_center',e,b),('f64_center_sensitivity_only',abs(f64[None]*pred-t),abs(f64*bp-t))]:
                row['float_precision'][f'{fam}_{metric}']=stats(ee,bb,mm)
        row['float_precision']['max_f32_f64_center_difference']=float(abs(f-f64).max())
        row['endpoint_scopes']=[]
        for c in [0,1]:
            mask=m&(d['courants']==c)
            if mask.any():row['endpoint_scopes'].append(dict(c=c,**stats(e,b,mask),max_neural_ratio_error=float(abs(pred[:,mask]-c).max()),max_plic_ratio_error=float(abs(bp[mask]-c).max()),max_truth_endpoint_error=float(abs(t[mask]-(0 if c==0 else f64[mask])).max())))
        # Full native rerun, using saved library directly; no driver or original output file is touched.
        rerun=native(d['stencils'],d['courants']);row['native_cached_rerun_max_abs']=float(abs(rerun-bp).max())
        # Flux is mathematically only a 3x3 center dependency. Vary every outer cell while preserving that center.
        ix=np.linspace(0,len(m)-1,101).astype(int);outer=d['stencils'][ix].copy();rng=np.random.default_rng(20261130);outer[:]=rng.random(outer.shape);outer[:,2:5,2:5]=d['stencils'][ix,2:5,2:5]
        row['native_outer_halo_perturbation_max_abs']=float(abs(native(outer,d['courants'][ix])-bp[ix]).max())
        if name=='physical':
            x64=d['stencils64'];a=x64.reshape(-1,4,7,7);cf=d['courants'].reshape(-1,4);vv=t.reshape(-1,4)
            row['phase_transpose_checks']=dict(four_variant_courants_equal=bool(np.all(cf==cf[:,:1])),transpose_f64_max_abs=float(abs(a[:,1]-a[:,0].transpose(0,2,1)[:,::-1,::-1]).max()),complement_f64_max_abs=float(max(abs(a[:,2]+a[:,0]-1).max(),abs(a[:,3]+a[:,1]-1).max())),complement_swept_max_abs=float(max(abs(vv[:,2]+vv[:,0]-cf[:,0]).max(),abs(vv[:,3]+vv[:,1]-cf[:,0]).max())))
        # Predeclared representative cohorts. Choose median advantage or median positive excess, never global maximum.
        interior=m&(d['courants']>.02)&(d['courants']<.98)
        cohorts=[]
        if name=='circle':
            cohorts=[('A','circle_R4_8_advantage',interior&(d['radius_cells']<8)&np.all(e<b,0),'gain'),('B','circle_R128_512_disadvantage',interior&(d['radius_cells']>=128)&np.all(e>b,0),'loss')]
        else:
            cohorts=[('C','physical_circle_disadvantage',interior&(d['family']==0)&np.all(e>b,0),'loss'),('D','ellipse_R4_512_disadvantage',interior&(d['family']==1)&(d['radius_cells']<=512)&np.all(e>b,0),'loss'),('E','ellipse_plic_near_exact',interior&(d['family']==1)&(b<1e-6)&np.all(e>b,0),'loss'),('F','ellipse_large_absolute_error',interior&(d['family']==1)&(en>=np.quantile(en[interior&(d['family']==1)],.75))&np.all(e>b,0),'loss'),('G','sine_disadvantage',interior&(d['family']==2)&np.all(e>b,0),'loss'),('H','sine_advantage',interior&(d['family']==2)&np.all(e<b,0),'gain')]
        for letter,label,mask,kind in cohorts:
            ids=np.flatnonzero(mask)
            if not len(ids):continue
            v=(en-b)[ids] if kind=='loss' else (b-en)[ids];i=int(ids[np.argsort(v)[len(ids)//2]])
            x=d['stencils'][i];gx=np.dot([1,2,1],x[2:5,4]-x[2:5,2]);gy=np.dot([1,2,1],x[2,2:5]-x[4,2:5]);direction=float(np.degrees(np.arctan2(gy,gx)))
            ff,vv,xx=oracle(name,d,i,True)
            ex=dict(letter=letter,label=label,dataset=name,index=i,query_id=int(d['query_id'][i]),geometry_id=int(d['geometry_id'][i]),family=int(d['family'][i]),N=int(d['N'][i]),radius_cells=float(d['radius_cells'][i]),courant=float(d['courants'][i]),centre_fraction=float(f[i]),centre_fraction_f64=float(f64[i]),transform=int(d['transform'][i]),gradient_direction_degrees=direction,
                cohort_size=len(ids),selection='median positive error advantage/excess within stated cohort;all three seeds agree',truth=float(t[i]),neural_swept_predictions=(f[i]*pred[:,i]).tolist(),plic_swept_prediction=float(f[i]*bp[i]),neural_abs_errors=e[:,i].tolist(),neural_mean_abs_error=float(en[i]),plic_abs_error=float(b[i]),mean_neural_over_plic=float(en[i]/b[i]) if b[i]>0 else None,oracle_truth_abs=float(abs(vv-t[i])),oracle_center_abs=float(abs(ff-f64[i])),oracle_window_vs_f32_max_abs=float(abs(xx-x).max()),vof_5x5=x[1:6,1:6].tolist())
            ex['mean_absolute_error_excess']=float(en[i]-b[i])
            if name=='physical':ex.update(physical_id=int(d['physical_id'][i]),offset_id=int(d['offset_id'][i]),physical_parameters=d['physical_parameters'][d['physical_id'][i]].tolist(),offset=d['offsets'][d['offset_id'][i]].tolist())
            result['examples'].append(ex);selected.append((letter,x[1:6,1:6],xx[1:6,1:6]));saved_arrays[f'{letter}_vof7']=x;saved_arrays[f'{letter}_oracle7']=xx
        # Verify a small stratified set using an independent numerical chord / sine integral, including every family, N, transform.
        checks=[]
        if name=='circle':ids=np.unique(np.concatenate([np.linspace(0,len(m)-1,32).astype(int),np.array([r['index'] for r in result['examples'] if r['dataset']==name])]))
        else:
            ids=[]
            for n in np.unique(d['N']):
                for fam in np.unique(d['family']):
                    for tr in range(4):ids.append(int(np.flatnonzero((d['N']==n)&(d['family']==fam)&(d['transform']==tr))[0]))
            ids=np.unique(ids+[r['index'] for r in result['examples'] if r['dataset']==name])
        for i in ids:
            ff,vv=oracle(name,d,int(i));checks.append(dict(index=int(i),center_error=float(abs(ff-f64[i])),swept_error=float(abs(vv-t[i]))))
        row['independent_truth']=dict(samples=len(checks),max_center_error=max(z['center_error'] for z in checks),max_swept_error=max(z['swept_error'] for z in checks),checks=checks)
        result['datasets'].append(row)
    s=json.loads((F.parent/'stage3_runtime_symmetry/runtime_shared_results/summary.json').read_text());grids=[]
    for g in s['groups']:
        if g['mode']!='resident':continue
        row=dict(scene=g['scene'],N=g['N'],queries=g['actual_queries'],neural_mae=g['error_mean'],neural_seed_sd=g['error_seed_sd'],resident_neural_ms=g['mean_ms'])
        for backend in ['aphros','simliquid']:
            rows=[r for r in s['native_points'] if r['fixture_id']==g['fixture_id'] and r['backend']==backend];errors=[r['error'] for r in rows]
            assert max(errors)-min(errors)<1e-12
            row[backend+'_mae']=errors[0];row['neural_over_'+backend]=g['error_mean']/errors[0]
            row[backend+'_best_measured_cpu_ms']=min(r['median_ms'] for r in rows)
        grids.append(row)
    result['real_large_grid']=dict(cases=grids,accuracy_worse_than_aphros=sum(r['neural_over_aphros']>1 for r in grids),accuracy_worse_than_simliquid=sum(r['neural_over_simliquid']>1 for r in grids),formal_speed_evidence=s['formal_speed_evidence'],execution_policy=s['execution_policy'],speed_note='Existing shared-hardware timing only; resident GPU boundary differs from CPU. Accuracy ratios do not imply speed wins.')
    result['native_boundary']=dict(library_sha256=hashlib.sha256(libpath.read_bytes()).hexdigest(),input='same raw float32 VOF promoted to float64; Courant float32 promoted to float64',normal='original Aphros Youngs on center 3x3',flux='original Aphros GetLineA/GetLineFlux with face q=Courant,dt=1; no endpoint output replacement',neural='frozen raw 5x5/Courant float32 model, three seeds, no training or GPU invocation')
    result['elapsed_seconds']=time.monotonic()-start
    (R/'audit.json').write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8');np.savez_compressed(R/'examples.npz',**saved_arrays)
    import csv
    columns=['letter','label','dataset','index','geometry_id','family','N','radius_cells','courant','centre_fraction','transform','gradient_direction_degrees','truth','neural_mean_abs_error','plic_abs_error','mean_absolute_error_excess','cohort_size','oracle_truth_abs']
    with (R/'examples.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=columns,extrasaction='ignore');writer.writeheader();writer.writerows(result['examples'])
    plot(selected)
    print(json.dumps(dict(elapsed=result['elapsed_seconds'],examples=[{k:r[k] for k in ['letter','index','dataset','radius_cells','courant','neural_mean_abs_error','plic_abs_error']} for r in result['examples']],datasets=[dict(dataset=r['dataset'],truth=r['independent_truth']['max_swept_error'],native_rerun=r['native_cached_rerun_max_abs']) for r in result['datasets']],grid=grids)))

def plot(selected):
    import matplotlib;matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    fig,axes=plt.subplots(2,4,figsize=(10.4,5.4),layout='constrained');cm=LinearSegmentedColormap.from_list('water',['#ffffff','#1579c4'])
    for ax,(letter,x,_) in zip(axes.flat,selected):
        ax.imshow(x,cmap=cm,vmin=0,vmax=1,extent=[-2.5,2.5,-2.5,2.5],interpolation='nearest');ax.set_aspect('equal');ax.set_xlim(-2.5,2.5);ax.set_ylim(-2.5,2.5)
        for q in np.arange(-2.5,3,1):ax.axhline(q,color='#758ca0',lw=.5);ax.axvline(q,color='#758ca0',lw=.5)
        from matplotlib.patches import Rectangle
        ax.add_patch(Rectangle((-.5,-.5),1,1,fill=False,edgecolor='#0d1e32',lw=1.8));ax.set_xticks([-2,0,2]);ax.set_yticks([-2,0,2]);ax.tick_params(labelsize=8);ax.set_title(letter,loc='left',fontsize=12,pad=7)
        for sp in ax.spines.values():sp.set_linewidth(.9);sp.set_color('#213247')
    fig.savefig(R/'vof_examples.png',dpi=180,facecolor='white');plt.close(fig)
    (R/'caption.txt').write_text('Actual saved 5x5 VOF windows, blue=water volume fraction (white 0, blue 1), each full square is one unit cell. All panels have equal spatial scale and complete boundaries. Dark center box is the queried donor cell; rows run high-y to low-y, transport is towards +x. A-H refer to audit.json examples, which contain cohort definitions, numeric VOF matrices, directions, radius, C, f and per-seed errors. A is a median small-radius circle advantage; B a median large-radius random-circle disadvantage; C physical-circle disadvantage; D R<=512 ellipse disadvantage; E ellipse with PLIC error<1e-6; F upper-quartile neural absolute error ellipse; G/H weak-sine disadvantage/advantage. Selections are median positive error excess/advantage within fixed cohorts, with all three seeds agreeing. These are descriptions of already-seen test data, not causal proof or new blind evaluation.',encoding='utf-8')

if __name__=='__main__':main()
