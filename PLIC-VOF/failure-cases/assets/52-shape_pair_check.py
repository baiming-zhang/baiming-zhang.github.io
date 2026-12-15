"""Offline osculating-circle control;no geometry ever enters neural inference.

Checks whether the same local interface point,tangent and curvature behave
similarly when the ellipse is replaced by its tangent circle. This is a
post-hoc diagnostic,not a new independent accuracy claim or training sampler.
"""
from pathlib import Path
import os,sys,json,importlib.util,time
for name in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ.setdefault(name,'2')
import numpy as np
import torch
R=Path(__file__).resolve().parent;W=R.parent;F=W/'plic-pareto-resolved-20261126'

def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);sys.modules[name]=m;spec.loader.exec_module(m);return m

def main():
    start=time.monotonic();torch.set_num_threads(2);torch.backends.cuda.matmul.allow_tf32=False;torch.backends.cudnn.allow_tf32=False;torch.cuda.set_per_process_memory_fraction(.12)
    sys.path.insert(0,str(F));import data_generation as gen
    with np.load(F/'flux_blind_test/datasets/physical.npz') as z:d={k:z[k] for k in z.files}
    ix=np.flatnonzero(d['resolved']&(d['family']<2)&(d['radius_cells']>=4)&(d['radius_cells']<=512));p=d['physical_parameters'][d['physical_id'][ix]];off=d['offsets'][d['offset_id'][ix]];h=d['h'][ix]
    A=p[:,1]/h;B=p[:,2]/h;theta=p[:,3].copy();centre=np.stack([-A*np.cos(theta)-off[:,0],-B*np.sin(theta)-off[:,1]],1)
    for _ in range(30):
        point=centre+np.stack([A*np.cos(theta),B*np.sin(theta)],1);tangent=np.stack([-A*np.sin(theta),B*np.cos(theta)],1);second=np.stack([-A*np.cos(theta),-B*np.sin(theta)],1)
        delta=np.sum(point*tangent,1)/(np.sum(tangent*tangent,1)+np.sum(point*second,1));theta-=np.clip(delta,-.1,.1)
    point=centre+np.stack([A*np.cos(theta),B*np.sin(theta)],1);normal=np.stack([np.cos(theta)/A,np.sin(theta)/B],1);normal/=np.linalg.norm(normal,axis=1)[:,None]
    curvature=A*B/(A*A*np.sin(theta)**2+B*B*np.cos(theta)**2)**1.5;radius=1/curvature;circle_centre=point-normal*radius[:,None]
    comp=(d['transform'][ix]&2)>0;swap=(d['transform'][ix]&1)>0;truth_q=np.where(comp,-curvature,curvature)
    curvature_delta=float(abs(truth_q-d['q'][ix]).max());assert curvature_delta<1e-8,curvature_delta
    xx,yy=np.meshgrid(np.arange(-3,4),np.arange(3,-4,-1));xl=torch.tensor(xx.reshape(1,-1)-.5,device='cuda',dtype=torch.float64);yl=torch.tensor(yy.reshape(1,-1)-.5,device='cuda',dtype=torch.float64)
    cx,cy,rr=[torch.from_numpy(v.copy()).cuda() for v in [circle_centre[:,0],circle_centre[:,1],radius]];c=torch.from_numpy(d['courants'][ix].astype('f8')).cuda()
    x=gen.disk_rectangle(cx,cy,rr,xl,xl+1,yl,yl+1).reshape(-1,7,7).cpu().numpy()
    lo=torch.full((1,1),-.5,device='cuda',dtype=torch.float64);hi=lo+1
    f=gen.disk_rectangle(cx,cy,rr,lo,hi,lo,hi)[:,0].cpu().numpy();right=gen.disk_rectangle(cx,cy,rr,(.5-c)[:,None],hi,lo,hi)[:,0].cpu().numpy();top=gen.disk_rectangle(cx,cy,rr,lo,hi,(.5-c)[:,None],hi)[:,0].cpu().numpy()
    x[swap]=x[swap].transpose(0,2,1)[:,::-1,::-1];v=right.copy();v[swap]=top[swap];x[comp]=1-x[comp];f[comp]=1-f[comp];v[comp]=d['courants'][ix][comp].astype('f8')-v[comp];v=np.where(d['courants'][ix]==0,0.,np.where(d['courants'][ix]==1,f,v));x=x.astype('f4')
    assert np.isfinite(x).all() and np.isfinite(v).all() and np.all((f>0)&(f<1))
    checks=[]
    for j in np.linspace(0,len(ix)-1,24).astype(int):
        cc=float(d['courants'][ix[j]]);args=[float(circle_centre[j,0]),float(circle_centre[j,1]),float(radius[j])]
        # Coordinates before phase/axis variants. Compare the exact swept strip.
        vv=gen.cpu_oracle(*args,-.5,.5,.5-cc,.5) if swap[j] else gen.cpu_oracle(*args,.5-cc,.5,-.5,.5)
        if comp[j]:vv=cc-vv
        if cc==0:vv=0.
        if cc==1:vv=f[j]
        checks.append(abs(vv-v[j]))
    assert max(checks)<2e-7,max(checks)
    original=d['stencils'][ix];joined=np.concatenate([x,original]);courants=np.tile(d['courants'][ix],2)
    base=module('_shape_check_native_interface',F/'blind_evaluation.py');native=next(r['run'] for r in base.native_runners() if r['model_id']=='native_aphros_production_flux')
    native_pred=np.full(len(joined),np.nan);assert native(np.ascontiguousarray(joined,dtype='f8'),np.ascontiguousarray(courants,dtype='f8'),native_pred)==0
    adapter=module('_shape_check_flux_adapter',F/'stage3_runtime_symmetry/runtime_deployment_adapter.py');lock=json.loads((F/'deployment_selection_locked.json').read_text());pred=[]
    for m in lock['models']:
        runner=adapter.FluxCUDAGraphAdapter(W/m['torchscript_path'],np.ascontiguousarray(joined[:,1:6,1:6]),np.ascontiguousarray(courants,dtype='f4'),mode='resident',expected_artifact_sha256=m['torchscript_sha256'],memory_fraction=.12)
        pred.append(runner.predict_numpy());runner.close();del runner
    pred=np.stack(pred).astype('f8');f32=joined[:,3,3].astype('f8');truth=np.concatenate([v,d['swept_volume'][ix]]);err=abs(f32[None]*pred-truth[None]);be=abs(f32*native_pred-truth);n=len(ix);records=[]
    for fam in [0,1]:
        m=d['family'][ix]==fam;record=dict(original_shape='circle' if fam==0 else 'ellipse',queries=int(m.sum()),geometry_parents=int(len(np.unique(d['physical_id'][ix][m]))),
          VOF_max_abs_difference=float(abs(x[m]-original[m]).max()),VOF_mean_abs_difference=float(abs(x[m]-original[m]).mean()),
          centre_fraction_mean_abs_difference=float(abs(x[m,3,3]-original[m,3,3]).mean()),
          original_neural_mae=float(err[:,n:][:,m].mean()),tangent_circle_neural_mae=float(err[:,:n][:,m].mean()),
          original_PLIC_mae=float(be[n:][m].mean()),tangent_circle_PLIC_mae=float(be[:n][m].mean()),
          original_neural_over_PLIC=float(err[:,n:][:,m].mean()/be[n:][m].mean()),
          tangent_circle_neural_over_PLIC=float(err[:,:n][:,m].mean()/be[:n][m].mean()))
        records.append(record)
    cached=np.stack([np.load(F/'flux_blind_test/predictions/physical'/f"{m['model_id']}.npz")['prediction'][ix] for m in lock['models']])
    parity=float(abs(pred[:,n:]-cached).max());assert parity<2e-6,parity
    result=dict(state='complete',elapsed_seconds=time.monotonic()-start,scope='Original resolved physical circle/ellipse queries with local R/h4..512;all original phases,transposes and Courants kept',
      pairing='Same closest interface point,outward normal and curvature;higher derivatives deliberately differ. Centre fraction not forced equal;actual VOF differences reported.',
      not_a_new_blind_test=True,no_new_training=True,no_inference_geometry_features=True,original_frozen_prediction_max_abs_difference=parity,
      signed_curvature_max_abs_difference=curvature_delta,independent_swept_area_check_max_abs=max(checks),records=records)
    (R/'shape_pair_check.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False));np.savez_compressed(R/'shape_pair_data.npz',original_indices=ix,paired_circle_stencils=x,original_stencils=original,truth=truth,neural_prediction=pred,PLIC_prediction=native_pred,courants=courants)
    print(json.dumps(result,ensure_ascii=False))

if __name__=='__main__':main()
