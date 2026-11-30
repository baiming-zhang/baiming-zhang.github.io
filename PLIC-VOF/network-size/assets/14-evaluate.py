"""Freeze selections,then generate a genuinely new final test and matched fit diagnostics."""
import os,sys,time,fcntl,traceback
from pathlib import Path
import numpy as np
import torch
from study import R,W,SOURCE,SEEDS,read,write,state,setup,now

def keys(folder):
    p=np.load(folder/'params.npy',mmap_mode='r');f=np.load(folder/'family.npy',mmap_mode='r');z=np.empty((len(p),33),dtype='u1');z[:,0]=f;z[:,1:]=np.ascontiguousarray(p).view('u1').reshape(-1,32)
    return z.view('V33').reshape(-1)

def check_independence(test):
    p=R/'split_independence.json'
    if p.exists():return read(p)
    query=keys(test);assert len(np.unique(query))==len(query);records=[]
    for split in ['train','validation','test']:
        reference=keys(SOURCE/'data'/split);reference.sort();position=np.searchsorted(reference,query);inside=position<len(reference);overlap=int((reference[position[inside]]==query[inside]).sum());assert overlap==0
        records.append(dict(previous_split=split,samples=len(reference),new_test_parent_overlap=overlap))
    result=dict(state='passed',fresh_test_samples=len(query),fresh_test_duplicates=0,records=records,parent_key='family+all canonical float64 geometry parameters;phase/axis variants not treated as independent');write(p,result);return result

def metrics(pred,q,masks):
    result={}
    for name,mask in masks.items():
        mask=np.asarray(mask,dtype=bool);n=int(mask.sum());valid=mask&np.isfinite(pred);nv=int(valid.sum());err=pred[valid]-q[valid]
        result[name]=dict(samples=n,valid_samples=nv,failures=n-nv,mae=float(np.abs(err).mean()) if n and n==nv else None,
          mse=float(np.mean(err*err)) if n and n==nv else None,available_only_mae=float(np.abs(err).mean()) if nv else None)
    return result

def masks(q,family):
    return dict(all=np.ones(len(q),bool),circle=family==1,graph=family==0,plane=q==0,weak_nonzero=(abs(q)>0)&(abs(q)<.001),
      R_ge512=(abs(q)>0)&(abs(q)<=1/512),R128_512=(abs(q)>1/512)&(abs(q)<=1/128),R32_128=(abs(q)>1/128)&(abs(q)<=1/32),R8_32=(abs(q)>1/32)&(abs(q)<=1/8),R4_8=(abs(q)>1/8)&(abs(q)<=1/4))

@torch.inference_mode()
def predict(model,x,k):
    a=(x.shape[-1]-k)//2;parts=[]
    for t in range(0,len(x),8192):parts.append(model(torch.from_numpy(np.array(x[t:t+8192,a:a+k,a:a+k],copy=True)).cuda()).cpu().numpy())
    return np.concatenate(parts).astype('f8')

def main():
    setup();lock=(R/'evaluation.lock').open('a+')
    try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:print('Existing size evaluation retained');return
    if (R/'evaluation_complete.json').exists():return
    train=read(R/'training_complete.json');selection=[]
    for k in [3,5]:
        for budget in [24000,96000]:
            groups=[g for g in train['groups'] if g['config']['stencil']==k];best=min(groups,key=lambda g:np.mean([r['validation']['all']['mae'] for r in g['records'] if r['budget']==budget]))
            selection.append(dict(stencil=k,budget=budget,config=best['config']['id'],mean_validation_mae=float(np.mean([r['validation']['all']['mae'] for r in best['records'] if r['budget']==budget])),basis='Validation mean across all3 seeds;before fresh test generation'))
    bind=dict(state='frozen_before_test',selected=selection,all_configurations_retained=True,test_used=False)
    dest=R/'selection_before_test.json'
    if dest.exists():assert read(dest)==bind
    else:write(dest,bind)
    sys.path.insert(0,str(SOURCE));import generate_data as gen
    gen.D=R/'data';gen.state=state
    test=R/'data/fresh_test';gen.split('fresh_test',131072,202611300544,7);check_independence(test)
    folder=R/'predictions';folder.mkdir(exist_ok=True)
    x=np.load(test/'x.npy',mmap_mode='r');q=np.asarray(np.load(test/'q.npy'),dtype='f8');family=np.load(test/'family.npy');mm=masks(q,family)
    sys.path.insert(0,str(W/'operator-width-native-baselines/02-native-bench'));from native_predict import native_function
    native_path=folder/'native_fresh_test.npz'
    if native_path.exists():
        with np.load(native_path) as z:refs={key:z[key] for key in z.files}
    else:
        refs={};xx=np.ascontiguousarray(x,dtype='f8');c=np.full(len(x),.5)
        for backend in ['aphros','simliquid']:
            pred=np.full(len(x),np.nan);residual=np.full(len(x),np.nan);iterations=np.full(len(x),-1,dtype='i4');code=native_function(backend,'curvature')(xx,c,pred,residual,iterations);assert code==0;refs[backend]=pred
        np.savez(native_path,**refs)
    common=np.isfinite(refs['aphros'])&np.isfinite(refs['simliquid']);native={key:dict(full=metrics(value,q,mm),common=metrics(value,q,{k:v&common for k,v in mm.items()})) for key,value in refs.items()}
    probe_file=R/'train_probe_indices.npy'
    if probe_file.exists():idx=np.load(probe_file)
    else:idx=np.random.default_rng(202611300441).choice(10000000,131072,replace=False);np.save(probe_file,idx)
    probe_x=np.array(np.load(SOURCE/'data/train/x.npy',mmap_mode='r')[idx],copy=True);probe_q=np.asarray(np.load(SOURCE/'data/train/q.npy',mmap_mode='r')[idx],dtype='f8');probe_family=np.load(SOURCE/'data/train/family.npy',mmap_mode='r')[idx]
    vx=np.load(SOURCE/'data/validation/x.npy',mmap_mode='r');vq=np.asarray(np.load(SOURCE/'data/validation/q.npy'),dtype='f8');vf=np.load(SOURCE/'data/validation/family.npy');records=[]
    for g in train['groups']:
        cfg=g['config'];k=cfg['stencil']
        for item in g['records']:
            name=f"{cfg['id']}_b{item['budget']}_seed{item['seed']}";cache=folder/(name+'.json')
            if cache.exists():records.append(read(cache));continue
            model=torch.jit.load(str(R/item['torchscript']),map_location='cuda').eval();pred=predict(model,x,k);assert np.isfinite(pred).all();np.save(folder/(name+'.npy'),pred)
            probe=predict(model,probe_x,k);val=predict(model,vx,k)
            row=dict(id=name,config=cfg,budget=item['budget'],seed=item['seed'],best_step=item['best_step'],torchscript=item['torchscript'],
               fresh_test=metrics(pred,q,mm),common_native_test=metrics(pred,q,{key:mask&common for key,mask in mm.items()}),
               train_probe=metrics(probe,probe_q,masks(probe_q,probe_family)),validation=metrics(val,vq,masks(vq,vf)),prediction=str((folder/(name+'.npy')).relative_to(R)))
            write(cache,row);records.append(row);state(state='evaluating_size_models',completed=len(records),total=train['selected_snapshots']);del model;torch.cuda.empty_cache()
    assert len(records)==train['selected_snapshots']
    write(R/'evaluation_complete.json',dict(state='complete',records=records,native=native,test_samples=len(q),common_native_samples=int(common.sum()),
       independent_fresh_test=True,selection=selection,train_probe_is_training_data=True,train_probe_count=len(idx),precision='All neural predictions FP32;metrics same q MAE and MSE on each split',
       no_test_selection=True,scope='Local geometry accuracy;not a new DNS integration or simulator claim'))
    state(state='evaluation_complete',snapshots=len(records),next='Resident inference time and human report')

if __name__=='__main__':
    try:main()
    except BaseException as e:write(R/'evaluation_failure.json',dict(state='failed',error=repr(e),traceback=traceback.format_exc(),updated=now()));raise
