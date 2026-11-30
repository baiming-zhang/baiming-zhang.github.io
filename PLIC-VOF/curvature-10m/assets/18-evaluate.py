"""Frozen-model blind evaluation and the real native particles references."""
from pathlib import Path
import os,sys
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ.setdefault(key,'1')
import argparse,fcntl,hashlib,time,traceback
import numpy as np
import torch
from study_common import *
sys.path.insert(0,str(W/'operator-width-native-baselines/02-native-bench'))
from native_predict import native_function

def metrics(pred,true,mask=None):
    mask=np.ones(len(true),bool) if mask is None else mask
    valid=mask&np.isfinite(pred);n=int(mask.sum());nv=int(valid.sum());err=abs(pred[valid]-true[valid])
    return dict(samples=n,valid_samples=nv,failures=n-nv,coverage=nv/n if n else None,
      mae=float(err.mean()) if nv==n and n else None,available_only_mae=float(err.mean()) if nv else None,
      rmse=float(np.sqrt(np.mean(err*err))) if nv==n and n else None)

def geometry_keys(folder):
    p=np.load(folder/'params.npy',mmap_mode='r');f=np.load(folder/'family.npy',mmap_mode='r')
    a=np.empty((len(p),33),dtype='u1');a[:,0]=f;a[:,1:]=np.ascontiguousarray(p).view('u1').reshape(-1,32)
    return a.view('V33').reshape(-1)

def independent_check():
    dest=R/'split_independence.json'
    if dest.exists():return read(dest)
    state(state='checking_parent_independence',samples=10000000)
    start=time.monotonic();keys=geometry_keys(R/'data/train');keys.sort()
    duplicates=int(np.count_nonzero(keys[1:]==keys[:-1]));assert duplicates==0
    out={'train':dict(samples=len(keys),duplicates=duplicates)};previous=[]
    for name in ['validation','test']:
        other=geometry_keys(R/'data'/name);own=np.unique(other);assert len(own)==len(other)
        positions=np.searchsorted(keys,other);inside=positions<len(keys)
        overlap=int(np.count_nonzero(keys[positions[inside]]==other[inside]));assert overlap==0
        cross=sum(len(np.intersect1d(other,v)) for v in previous);assert cross==0
        out[name]=dict(samples=len(other),duplicates=0,train_overlap=overlap,other_heldout_overlap=cross);previous.append(other)
    result=dict(state='passed',geometry_key='family+all float64 untransformed parent parameters;phase/transpose not counted as independent',splits=out,seconds=time.monotonic()-start)
    write(dest,result);return result

def native(x):
    x=np.ascontiguousarray(x,dtype='f8');c=np.full(len(x),.5,dtype='f8');out={}
    for name in ['aphros','simliquid']:
        run=native_function(name,'curvature');pred=np.empty(len(x),dtype='f8');residual=np.full(len(x),np.nan);iterations=np.full(len(x),-1,dtype='i4')
        code=run(x,c,pred,residual,iterations);assert code==0,(name,code)
        out[name]=pred
    return out

@torch.inference_mode()
def predict(path,x,k):
    m=torch.jit.load(str(path),map_location='cuda').eval();a=(x.shape[-1]-k)//2;parts=[]
    for start in range(0,len(x),8192):
        xx=torch.from_numpy(np.array(x[start:start+8192,a:a+k,a:a+k],copy=True)).cuda()
        parts.append(m(xx).cpu().numpy())
    return np.concatenate(parts).astype('f8')

def main():
    register();lock=(R/'evaluation.lock').open('a+')
    try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:print('Existing evaluation retained',flush=True);return
    if (R/'evaluation_complete.json').exists():return
    assert (R/'training_complete.json').exists() and (R/'test_data_complete.json').exists()
    torch.set_num_threads(1);torch.backends.cuda.matmul.allow_tf32=False;torch.backends.cudnn.allow_tf32=False;torch.cuda.set_per_process_memory_fraction(.25)
    cpus=sorted(os.sched_getaffinity(0));os.sched_setaffinity(0,{cpus[8] if len(cpus)>8 else cpus[0]})
    independent_check()
    folder=R/'data/test';x=np.load(folder/'x.npy',mmap_mode='r');q=np.asarray(np.load(folder/'q.npy'),dtype='f8');family=np.load(folder/'family.npy')
    masks=dict(all=np.ones(len(q),bool),circle=family==1,graph=family==0,plane=q==0,weak_nonzero=(abs(q)>0)&(abs(q)<.001),moderate=(abs(q)>=.001)&(abs(q)<.1),high=abs(q)>=.1)
    pred_folder=R/'predictions';pred_folder.mkdir(exist_ok=True)
    baseline_path=pred_folder/'native_test.npz'
    if baseline_path.exists():
        with np.load(baseline_path) as z:refs={k:z[k] for k in z.files}
    else:refs=native(x);np.savez(baseline_path,**refs)
    common=np.isfinite(refs['aphros'])&np.isfinite(refs['simliquid']);assert common.any()
    natives={name:{label:metrics(p,q,mask) for label,mask in masks.items()} for name,p in refs.items()}
    models=[];training=read(R/'training_complete.json')
    for group in training['groups']:
        for item in group['models']:
            k=group['stencil'];n=group['training_base_count'];seed=item['seed'];path=pred_folder/f's{k}_n{n}_seed{seed}.npy'
            if path.exists():p=np.load(path)
            else:p=predict(R/item['torchscript'],x,k);np.save(path,p)
            assert len(p)==len(q) and np.isfinite(p).all()
            record=dict(stencil=k,training_base_count=n,seed=seed,best_validation_step=item['best_step'],
              metrics={label:metrics(p,q,mask) for label,mask in masks.items()},
              common_native_support={label:metrics(p,q,mask&common) for label,mask in masks.items()},
              prediction=str(path.relative_to(R)),model=item['torchscript'])
            models.append(record);write(R/'evaluation_progress.json',dict(state='blind_accuracy',models_completed=len(models),total=18))
    native_common={name:{label:metrics(p,q,mask&common) for label,mask in masks.items()} for name,p in refs.items()}
    write(R/'blind_results.json',dict(state='complete',models=models,native=natives,native_common=native_common,
      samples=len(q),common_native_samples=int(common.sum()),primary='Full held-out q MAE for neural data-scaling;native accuracy compared only on explicit shared finite support,with full coverage/failures retained',
      test_not_used_for_selection=True,neural_input='Raw VOF only'))
    # These old physical geometries are known development diagnostics, not new blind data.
    fixture=W/'operator-width-native-baselines/01-evaluation/independent_fixtures_11x11.npz'
    with np.load(fixture) as z:
        fx=z['stencils'];fq=z['q'];hs=z['h'];ns=z['N'];gate=z['frozen_all_methods_common'];families=z['family']
    actual_gate=gate&(abs(fq)<=.25)
    mid=(fx.shape[-1]-7)//2;ref=native(fx[:,mid:mid+7,mid:mid+7]);refok=np.isfinite(ref['aphros'])&np.isfinite(ref['simliquid']);dev=[]
    for group in training['groups']:
        for item in group['models']:
            p=predict(R/item['torchscript'],fx,group['stencil'])
            for N in np.unique(ns):
                mask=(ns==N)&actual_gate;both=mask&refok
                dev.append(dict(stencil=group['stencil'],training_base_count=group['training_base_count'],seed=item['seed'],N=int(N),
                  full_q=metrics(p,fq,mask),full_physical_kappa=metrics(p/hs,fq/hs,mask),
                  common_physical_kappa=metrics(p/hs,fq/hs,both),
                  native_aphros_physical=metrics(ref['aphros']/hs,fq/hs,both),scope='Previously seen development geometries;resolved local q support;no independent-test claim'))
    write(R/'development_refinement.json',dict(state='complete',records=dev,source=str(fixture.relative_to(W)),reused_development_data=True))
    write(R/'evaluation_complete.json',dict(state='complete',models=18,blind_rows=18,refinement_rows=len(dev),test_samples=len(q),independence='passed'))
    state(state='accuracy_complete',models=18,next='GPU-resident/CPU native time and human report')

if __name__=='__main__':
    try:main()
    except BaseException as e:write(R/'evaluation_failure.json',dict(state='failed',error=repr(e),traceback=traceback.format_exc(),updated=now()));raise
