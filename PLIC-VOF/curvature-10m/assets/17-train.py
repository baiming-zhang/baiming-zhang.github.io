"""Paired 3/5-window,three-size,three-seed pure-curvature data scaling."""
from pathlib import Path
import os,sys
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ.setdefault(key,'2')
import argparse,copy,fcntl,math,time,traceback
import numpy as np
import torch
from torch.func import functional_call,stack_module_state
from study_common import *
sys.path.insert(0,str(W/'operator-ablation-20261122/03-data-stencil'))
from models import OperatorMLP,model_config

def save(p,value):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);t=Path(str(p)+'.tmp');torch.save(value,t);t.replace(p)

def cuda_array(folder,key,n=None):
    z=np.load(folder/(key+'.npy'),mmap_mode='r');z=z if n is None else z[:n]
    return torch.from_numpy(np.array(z,copy=True)).cuda()

def lr(step):
    return 7e-4 if step<=1500 else 7e-6+.5*(7e-4-7e-6)*(1+math.cos(math.pi*(step-1501)/(STEPS-1501)))

def make_models(k):
    config=model_config('curvature',k);models=[]
    for seed in SEEDS:
        torch.manual_seed(seed);torch.cuda.manual_seed_all(seed);models.append(OperatorMLP(config).cuda())
    params,buffers=stack_module_state(models);base=copy.deepcopy(models[0]).to('meta')
    return config,models,params,buffers,base

def state_dict(params,buffers,i):
    return {**{k:v[i].detach().cpu() for k,v in params.items()},**{k:v[i].detach().cpu() for k,v in buffers.items()}}

def batch_transform(x,y,gens):
    xx=[];yy=[]
    for i,g in enumerate(gens):
        flags=torch.rand((3,len(y[i])),device='cuda',generator=g)<.5
        xi=torch.where(flags[0,:,None,None],1-x[i],x[i]);yi=torch.where(flags[0],-y[i],y[i])
        xi=torch.where(flags[1,:,None,None],xi.flip(1),xi)
        xi=torch.where(flags[2,:,None,None],xi.transpose(1,2),xi)
        xx.append(xi);yy.append(yi)
    return torch.stack(xx),torch.stack(yy)

@torch.no_grad()
def validate(params,buffers,base,xx,yy,family,k):
    a=(xx.shape[-1]-k)//2;fn=torch.vmap(lambda p,b,x:functional_call(base,(p,b),(x,)),in_dims=(0,0,None));parts=[]
    for start in range(0,len(yy),8192):parts.append(fn(params,buffers,xx[start:start+8192,a:a+k,a:a+k]))
    pred=torch.cat(parts,1);masks=dict(all=torch.ones_like(yy,dtype=torch.bool),circle=family==1,graph=family==0,plane=yy==0,weak_nonzero=(yy.abs()>0)&(yy.abs()<.001))
    out=[]
    for p in pred:
        valid=torch.isfinite(p);row={}
        for name,m in masks.items():
            m=m.bool();v=m&valid;n=int(m.sum());nv=int(v.sum());e=(p[v]-yy[v]).abs()
            row[name]=dict(samples=n,valid=nv,coverage=nv/n if n else None,mae=float(e.mean()) if n and n==nv else None)
        out.append(row)
    return out

def preflight(k,x,y):
    config,models,p,b,base=make_models(k);serial=copy.deepcopy(models[0]);del models
    fn=torch.vmap(lambda pp,bb,xx:functional_call(base,(pp,bb),(xx,)),in_dims=(0,0,0))
    x=x[:64,(5-k)//2:(5+k)//2,(5-k)//2:(5+k)//2];y=y[:64]
    bx=x[None].expand(3,-1,-1,-1);by=y[None].expand(3,-1)
    opt=torch.optim.AdamW(p.values(),lr=7e-4,weight_decay=1e-5);so=torch.optim.AdamW(serial.parameters(),lr=7e-4,weight_decay=1e-5)
    losses=(fn(p,b,bx)-by).square().mean(1);opt.zero_grad(set_to_none=True);losses.sum().backward();opt.step()
    sl=(serial(x)-y).square().mean();so.zero_grad(set_to_none=True);sl.backward();so.step()
    delta=max(float((q-p[name][0]).abs().max()) for name,q in serial.named_parameters())
    assert delta<3e-6,(k,delta)
    return dict(stencil=k,config=config,parameters=sum(q.numel() for q in serial.parameters()),first_step_batched_vs_eager_max_abs=delta,passed=True)

def benchmark():
    folder=R/'data/pilot';x=cuda_array(folder,'x');y=cuda_array(folder,'q');results=[]
    for k in [3,5]:
        pre=preflight(k,x,y);config,models,p,b,base=make_models(k);del models
        fn=torch.vmap(lambda pp,bb,xx:functional_call(base,(pp,bb),(xx,)),in_dims=(0,0,0))
        op=torch.optim.AdamW(p.values(),lr=7e-4,weight_decay=1e-5);a=(5-k)//2
        xx=x[:BATCH,a:a+k,a:a+k][None].expand(3,-1,-1,-1);yy=y[:BATCH][None].expand(3,-1)
        for _ in range(20):op.zero_grad(set_to_none=True);(fn(p,b,xx)-yy).square().mean(1).sum().backward();op.step()
        torch.cuda.synchronize();start=time.monotonic()
        for _ in range(500):op.zero_grad(set_to_none=True);(fn(p,b,xx)-yy).square().mean(1).sum().backward();op.step()
        torch.cuda.synchronize();elapsed=time.monotonic()-start
        results.append(dict(**pre,measured_updates=500,seconds=elapsed,estimated_group_training_seconds=elapsed*STEPS/500,shared_GPU=True,excludes_validation_and_save=True))
    write(R/'training_pilot.json',dict(state='passed',groups=results,estimated_training_compute_seconds=3*sum(r['estimated_group_training_seconds'] for r in results),pilot_weights_discarded=True))

def group(k,count,val):
    folder=R/'groups'/f's{k}_n{count}';folder.mkdir(parents=True,exist_ok=True)
    done=folder/'complete.json'
    if done.exists():return read(done)
    cfg,models,p,b,base=make_models(k);del models
    opt=torch.optim.AdamW(p.values(),lr=7e-4,weight_decay=1e-5)
    x=cuda_array(R/'data/train','x',count);y=cuda_array(R/'data/train','q',count)
    epoch=[0]*3;pos=[0]*3;orders=[None]*3
    gens=[torch.Generator(device='cuda').manual_seed(202611300000+s*10+count) for s in SEEDS]
    def order(i):
        gen=torch.Generator(device='cuda').manual_seed(202611300000+SEEDS[i]*1000000+count+epoch[i]*9973)
        return torch.randperm(count,device='cuda',generator=gen)
    best=[float('inf')]*3;curves=[[] for _ in SEEDS];step=0;prior=0.
    ckpath=folder/'last.pt'
    if ckpath.exists():
        ck=torch.load(ckpath,map_location='cuda',weights_only=False);assert (ck['stencil'],ck['count'])==(k,count)
        for name,v in p.items():v.data.copy_(ck['params'][name])
        for name,v in b.items():v.data.copy_(ck['buffers'][name])
        opt.load_state_dict(ck['optimizer']);epoch=ck['epoch'];pos=ck['pos'];best=ck['best'];curves=ck['curves'];step=ck['step'];prior=ck['elapsed_seconds']
        for g,s in zip(gens,ck['generator']):g.set_state(s.cpu())
    orders=[order(i) for i in range(3)]
    fn=torch.vmap(lambda pp,bb,xx:functional_call(base,(pp,bb),(xx,)),in_dims=(0,0,0));a=(5-k)//2
    begin=time.monotonic();begstep=step
    while step<STEPS:
        indices=[]
        for i in range(3):
            if pos[i]+BATCH<=count:ix=orders[i][pos[i]:pos[i]+BATCH];pos[i]+=BATCH
            else:
                tail=orders[i][pos[i]:];need=BATCH-len(tail);epoch[i]+=1;orders[i]=order(i);ix=torch.cat([tail,orders[i][:need]]);pos[i]=need
            indices.append(ix)
        ix=torch.stack(indices);xx=x[ix,a:a+k,a:a+k];yy=y[ix];xx,yy=batch_transform(xx,yy,gens)
        step+=1
        for z in opt.param_groups:z['lr']=lr(step)
        pred=fn(p,b,xx);loss=(pred-yy).square().mean(1)
        assert torch.isfinite(loss).all(),(k,count,step,'nonfinite training loss')
        opt.zero_grad(set_to_none=True);loss.sum().backward();opt.step()
        if step%CHECK==0 or step==STEPS:
            metrics=validate(p,b,base,*val,k);elapsed=prior+time.monotonic()-begin
            for i,seed in enumerate(SEEDS):
                record=dict(update=step,train_mse=float(loss[i]),validation=metrics[i],elapsed_seconds=elapsed)
                curves[i].append(record);v=metrics[i]['all']['mae'];assert v is not None
                if v<best[i]:
                    best[i]=v;save(folder/f'seed{seed}_best.pt',dict(model=state_dict(p,b,i),config=cfg,seed=seed,training_base_count=count,step=step,validation=metrics[i],input='raw VOF only',no_geometry_prior=True))
                write(folder/f'seed{seed}_curve.json',curves[i])
            save(ckpath,dict(stencil=k,count=count,step=step,params={name:v.detach() for name,v in p.items()},buffers=b,optimizer=opt.state_dict(),epoch=epoch,pos=pos,best=best,curves=curves,generator=[g.get_state() for g in gens],elapsed_seconds=elapsed))
            rate=(step-begstep)/max(.001,time.monotonic()-begin)
            state(state='training',stencil=k,training_base_count=count,step=step,total_steps=STEPS,three_seed_validation_mae=best,elapsed_seconds=elapsed,updates_per_second=rate,group_eta_seconds=(STEPS-step)/max(rate,.01),unique_geometries_seen_per_seed=min(count,step*BATCH),epochs=epoch)
            write(folder/'status.json',read(R/'status.json'))
    records=[]
    for seed in SEEDS:
        ck=torch.load(folder/f'seed{seed}_best.pt',map_location='cuda',weights_only=False);m=OperatorMLP(cfg).cuda().eval();m.load_state_dict(ck['model']);example=val[0][:19,(7-k)//2:(7+k)//2,(7-k)//2:(7+k)//2]
        traced=torch.jit.trace(m,example,check_trace=True);traced.save(str(folder/f'seed{seed}_model.ts'))
        with torch.no_grad():assert float((m(example)-traced(example)).abs().max())<2e-6
        records.append(dict(seed=seed,best_step=ck['step'],validation=ck['validation'],checkpoint=str((folder/f'seed{seed}_best.pt').relative_to(R)),torchscript=str((folder/f'seed{seed}_model.ts').relative_to(R))))
    result=dict(state='complete',stencil=k,training_base_count=count,updates=STEPS,examples_presented_per_seed=STEPS*BATCH,
      unique_geometries_seen_per_seed=count,config=cfg,parameters=sum(v.numel() for v in OperatorMLP(cfg).parameters()),elapsed_seconds=prior+time.monotonic()-begin,models=records)
    write(done,result);return result

def main(bench=False):
    register();lock=(R/'training.lock').open('a+')
    try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:print('Existing training retained',flush=True);return
    torch.set_num_threads(2);torch.backends.cuda.matmul.allow_tf32=False;torch.backends.cudnn.allow_tf32=False;torch.cuda.set_per_process_memory_fraction(.25)
    cpus=sorted(os.sched_getaffinity(0));os.sched_setaffinity(0,set(cpus[8:10] or cpus[:2]))
    if bench:benchmark();return
    assert (R/'data_complete.json').exists()
    if (R/'training_complete.json').exists():return
    pilot=R/'data/pilot';pre=[preflight(k,cuda_array(pilot,'x'),cuda_array(pilot,'q')) for k in [3,5]];write(R/'training_preflight.json',dict(state='passed',groups=pre))
    v=R/'data/validation';val=(cuda_array(v,'x'),cuda_array(v,'q'),cuda_array(v,'family'))
    started=time.monotonic();out=[]
    for count in COUNTS:
        for k in [3,5]:
            out.append(group(k,count,val));torch.cuda.empty_cache()
    assert sum(len(x['models']) for x in out)==18
    write(R/'training_complete.json',dict(state='complete',groups=out,models=18,wall_seconds_this_run=time.monotonic()-started,selection='Independent validation only;no blind data read',all_counts_seen=True))
    state(state='training_complete',models=18,next='Generate sealed blind split;native comparisons and report')

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--benchmark',action='store_true');args=parser.parse_args()
    try:main(args.benchmark)
    except BaseException as e:write(R/'training_failure.json',dict(state='failed',error=repr(e),traceback=traceback.format_exc(),updated=now()));raise
