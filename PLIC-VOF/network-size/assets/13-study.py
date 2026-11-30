"""Pure-neural depth/width ablation on the frozen 10M geometry bank."""
from pathlib import Path
import os,sys
for name in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ.setdefault(name,'2')
import argparse,copy,datetime,fcntl,json,math,shutil,time,traceback
import numpy as np
import torch
from torch import nn
from torch.func import functional_call,stack_module_state
R=Path(__file__).resolve().parent;W=R.parent;SOURCE=W/'curvature-data-scale-10m-20261130'
SEEDS=[4101,4102,4103];COUNT=10000000;BATCH=2048;CHECK=1000;STEPS=96000

def now():return datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=-7))).isoformat(timespec='seconds')
def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def write(p,d):
    p=Path(p);p.parent.mkdir(exist_ok=True,parents=True);t=Path(str(p)+'.tmp');t.write_text(json.dumps(d,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8');t.replace(p)
def state(**d):write(R/'status.json',dict(updated=now(),pid=os.getpid(),**d))
def save(p,d):
    p=Path(p);p.parent.mkdir(exist_ok=True,parents=True);t=Path(str(p)+'.tmp');torch.save(d,t);t.replace(p)
def param_count(k,depth,width):return (k*k+1)*width+(depth-1)*(width+1)*width+(width+1)

def configurations():
    result=[]
    for k in [3,5]:
        target=39169 if k==3 else 39009
        cfgs={(2,w):['width'] for w in [96,192,384]}
        cfgs[(2,192)].append('fixed_width_depth')
        for depth in [1,4,8]:cfgs[(depth,192)]=['fixed_width_depth']
        for depth in [4,8]:
            width=min(range(32,513),key=lambda w:abs(param_count(k,depth,w)-target));cfgs.setdefault((depth,width),[]).append('matched_parameters')
        if k==5:cfgs[(2,184)]=['original_anchor','matched_parameters']
        else:cfgs[(2,192)].extend(['original_anchor','matched_parameters'])
        for (depth,width),roles in cfgs.items():
            result.append(dict(id=f's{k}_d{depth}_w{width}',stencil=k,depth=depth,width=width,parameters=param_count(k,depth,width),roles=roles))
    # Readable anchors first,then increasingly large computation,not chosen by outcomes.
    return sorted(result,key=lambda c:('original_anchor' not in c['roles'],c['parameters'],c['id']))

def register():
    d=dict(registered_before_new_training=True,operator='curvature',stencils=[3,5],seeds=SEEDS,configurations=configurations(),
      scope='Only depth,width and total optimization budget vary;fixed data,loss,activation,symmetry,phase gate,precision,optimizer and sample ordering',
      data=dict(source=str(SOURCE.name),training_independent_parents=COUNT,validation_independent_parents=131072,
        distribution_unchanged=True,train_probe_count=131072,train_probe_seed=202611300441,
        final_test=dict(count=131072,seed=202611300544,stencil=7,generation='Only after every architecture/seed weight selection is frozen',
           previous_test='Previous test is diagnostic development data;never used for new model selection;new final test checked against train,validation and previous test')),
      architecture=dict(hidden_depths=[1,2,4,8],width_sweep=[96,192,384],fixed_width_depth=192,
        parameter_control='Additional4/8-hidden-layer widths nearest original39k parameter count for each stencil',
        components='Linear+GELU hidden layers,linear scalar q output;unchanged row-reflection average and pure-phase gate',
        forbidden=['geometric priors','height functions','geometric feature block','analytic curvature/normal inference','planar SVD block','geometric fallback']),
      training=dict(budgets=[24000,96000],batch=BATCH,loss='unweighted q MSE',optimizer='AdamW,weight_decay1e-5',
        schedule='First24k exactly original:7e-4 until1500 then cosine7e-6;continue24k->96k with common7e-5 cosine7e-7;no result-dependent schedule',
        paired_order='Same per-seed no-replacement geometry order and symmetry draws across configurations;fixed10M bank',
        selection='Lowest validation q MAE at1000-update checks for each budget and seed;96k selection may retain24k best',
        original_anchors='Reuse completed exact24k optimizer/model/order/augmentation checkpoints;do not retrain those first24k',
        precision='FP32,TF32off,noAMP',convergence='Report curves and last-best positions;96k is a longer fixed budget,not automatic proof of convergence'),
      diagnosis='Evaluate same MAE/MSE on fixed training probe and independent validation/fresh test;hold out plane/small/large curvature strata',
      timing=dict(boundary='Single local curvature inference;GPU inputs/outputs resident,noH2D/D2H',batches=[4096,65536],warmup='>=10calls and>=0.5s',repeats=31,
        shared_GPU_allowed=True,exclusive_hardware_claim=False,CPU_reference='Earlier pinned native timing reused only as labelled context;no unfair new CPU comparison'),
      failure_localization=str('operator-failure-diagnostic-20261130/report.html'),all_seeds_retained=True)
    p=R/'protocol.json'
    if p.exists():assert read(p)==d
    else:write(p,d)
    return d

class Model(nn.Module):
    def __init__(self,cfg):
        super().__init__();self.k=cfg['stencil'];width=cfg['width'];layers=[];dim=self.k*self.k
        for _ in range(cfg['depth']):layers.extend([nn.Linear(dim,width),nn.GELU()]);dim=width
        layers.append(nn.Linear(width,1));self.net=nn.Sequential(*layers)
        self.register_buffer('bin_starts',torch.arange(64,dtype=torch.float32)[None,:])
    def forward(self,x):
        z=torch.cat((x,x.flip(1)),0).reshape(-1,self.k*self.k);q=self.net(z).reshape(2,-1).mean(0);f=x[:,self.k//2,self.k//2].clamp(0,1)
        return torch.where((f>0)&(f<1),q,torch.zeros_like(q))

def make(cfg):
    models=[]
    for seed in SEEDS:
        torch.manual_seed(seed);torch.cuda.manual_seed_all(seed);models.append(Model(cfg).cuda())
    p,b=stack_module_state(models);base=copy.deepcopy(models[0]).to('meta');return models,p,b,base
def item_state(p,b,i):return {**{k:v[i].detach().cpu() for k,v in p.items()},**{k:v[i].detach().cpu() for k,v in b.items()}}
def cuda_array(folder,key):return torch.from_numpy(np.array(np.load(folder/(key+'.npy'),mmap_mode='r'),copy=True)).cuda()
def lr(step):
    if step<=1500:return 7e-4
    if step<=24000:return 7e-6+.5*(7e-4-7e-6)*(1+math.cos(math.pi*(step-1501)/(24000-1501)))
    return 7e-7+.5*(7e-5-7e-7)*(1+math.cos(math.pi*(step-24001)/(96000-24001)))

def transform(x,y,gens):
    xx=[];yy=[]
    for i,g in enumerate(gens):
        flags=torch.rand((3,len(y[i])),device='cuda',generator=g)<.5
        xi=torch.where(flags[0,:,None,None],1-x[i],x[i]);yi=torch.where(flags[0],-y[i],y[i]);xi=torch.where(flags[1,:,None,None],xi.flip(1),xi);xi=torch.where(flags[2,:,None,None],xi.transpose(1,2),xi)
        xx.append(xi);yy.append(yi)
    return torch.stack(xx),torch.stack(yy)

@torch.no_grad()
def validate(p,b,base,x,y,family,k):
    a=(x.shape[-1]-k)//2;fn=torch.vmap(lambda pp,bb,xx:functional_call(base,(pp,bb),(xx,)),in_dims=(0,0,None));pred=torch.cat([fn(p,b,x[t:t+8192,a:a+k,a:a+k]) for t in range(0,len(y),8192)],1)
    masks=dict(all=torch.ones_like(y,dtype=torch.bool),circle=family==1,graph=family==0,plane=y==0,weak_nonzero=(y.abs()>0)&(y.abs()<.001),high=y.abs()>=.1)
    result=[]
    for pp in pred:
        assert torch.isfinite(pp).all();row={}
        for name,m in masks.items():
            e=pp[m]-y[m];row[name]=dict(samples=int(m.sum()),mae=float(e.abs().mean()),mse=float(e.square().mean()))
        result.append(row)
    return result

def setup():
    R.mkdir(exist_ok=True);register();torch.set_num_threads(2);torch.backends.cuda.matmul.allow_tf32=False;torch.backends.cudnn.allow_tf32=False;torch.cuda.set_per_process_memory_fraction(.35)
    cpus=sorted(os.sched_getaffinity(0));os.sched_setaffinity(0,set(cpus[8:10] or cpus[:2]))

def pilot():
    setup();out=[];src=SOURCE/'data/pilot';x=cuda_array(src,'x')[:BATCH];y=cuda_array(src,'q')[:BATCH]
    for cfg in configurations():
        models,p,b,base=make(cfg);serial=copy.deepcopy(models[0]);del models
        fn=torch.vmap(lambda pp,bb,xx:functional_call(base,(pp,bb),(xx,)),in_dims=(0,0,0));a=(5-cfg['stencil'])//2
        xx=x[:,a:a+cfg['stencil'],a:a+cfg['stencil']][None].expand(3,-1,-1,-1);yy=y[None].expand(3,-1)
        opt=torch.optim.AdamW(p.values(),lr=7e-4,weight_decay=1e-5);so=torch.optim.AdamW(serial.parameters(),lr=7e-4,weight_decay=1e-5)
        opt.zero_grad(set_to_none=True);(fn(p,b,xx)-yy).square().mean(1).sum().backward();opt.step();so.zero_grad(set_to_none=True);(serial(xx[0])-y).square().mean().backward();so.step()
        delta=max(float((v-p[n][0]).abs().max()) for n,v in serial.named_parameters());assert delta<3e-6,(cfg,delta)
        for _ in range(20):opt.zero_grad(set_to_none=True);(fn(p,b,xx)-yy).square().mean(1).sum().backward();opt.step()
        torch.cuda.synchronize();start=time.monotonic()
        for _ in range(200):opt.zero_grad(set_to_none=True);(fn(p,b,xx)-yy).square().mean(1).sum().backward();opt.step()
        torch.cuda.synchronize();seconds=time.monotonic()-start;updates=72000 if 'original_anchor' in cfg['roles'] else STEPS
        out.append(dict(**cfg,seconds_200_updates=seconds,first_step_max_abs=delta,estimated_training_seconds=seconds/200*updates));write(R/'pilot_progress.json',dict(completed=len(out),total=len(configurations()),records=out));del serial,opt,so,p,b,base;torch.cuda.empty_cache()
    write(R/'pilot.json',dict(state='passed',discarded_pilot_weights=True,records=out,estimated_compute_seconds=sum(x['estimated_training_seconds'] for x in out),estimate_excludes_sampling_validation_export=True))

def group(cfg,x,y,val):
    folder=R/'groups'/cfg['id'];folder.mkdir(exist_ok=True,parents=True);done=folder/'complete.json'
    if done.exists():return read(done)
    models,p,b,base=make(cfg);del models;opt=torch.optim.AdamW(p.values(),lr=7e-4,weight_decay=1e-5)
    k=cfg['stencil'];epoch=[0]*3;pos=[0]*3;best=[float('inf')]*3;curves=[[] for _ in SEEDS];step=0;prior=0.;gens=[torch.Generator(device='cuda').manual_seed(202611300000+s*10+COUNT) for s in SEEDS]
    own=folder/'last.pt';source=own if own.exists() else SOURCE/'groups'/f's{k}_n10000000'/'last.pt' if 'original_anchor' in cfg['roles'] else None
    if source:
        ck=torch.load(source,map_location='cuda',weights_only=False);step=ck['step'];assert step<=STEPS
        for name,v in p.items():v.data.copy_(ck['params'][name])
        for name,v in b.items():v.data.copy_(ck['buffers'][name])
        opt.load_state_dict(ck['optimizer']);epoch=ck['epoch'];pos=ck['pos'];best=ck['best'];curves=ck['curves'];prior=ck['elapsed_seconds'] if source==own else 0.
        for g,s in zip(gens,ck['generator']):g.set_state(s.cpu())
        if source!=own:
            for seed in SEEDS:
                original=SOURCE/'groups'/f's{k}_n10000000'/f'seed{seed}_best.pt';old=torch.load(original,map_location='cpu',weights_only=False);save(folder/f'seed{seed}_best.pt',dict(model=old['model'],config=cfg,step=old['step'],validation=old['validation'],seed=seed,reused_original24k=True));shutil.copyfile(folder/f'seed{seed}_best.pt',folder/f'budget24000_seed{seed}.pt')
            write(folder/'anchor_reuse.json',dict(original_folder=str(source.parent),source_updates=24000,new_training_from=24001,original_training_seconds=ck['elapsed_seconds']))
    def order(i):return torch.randperm(COUNT,device='cuda',generator=torch.Generator(device='cuda').manual_seed(202611300000+SEEDS[i]*1000000+COUNT+epoch[i]*9973))
    orders=[order(i) for i in range(3)];fn=torch.vmap(lambda pp,bb,xx:functional_call(base,(pp,bb),(xx,)),in_dims=(0,0,0));a=(5-k)//2;start=time.monotonic();initial=step
    while step<STEPS:
        ix=[]
        for i in range(3):
            if pos[i]+BATCH<=COUNT:z=orders[i][pos[i]:pos[i]+BATCH];pos[i]+=BATCH
            else:
                tail=orders[i][pos[i]:];need=BATCH-len(tail);epoch[i]+=1;orders[i]=order(i);z=torch.cat([tail,orders[i][:need]]);pos[i]=need
            ix.append(z)
        ids=torch.stack(ix);xx,yy=transform(x[ids,a:a+k,a:a+k],y[ids],gens);step+=1
        for g in opt.param_groups:g['lr']=lr(step)
        loss=(fn(p,b,xx)-yy).square().mean(1);assert torch.isfinite(loss).all(),(cfg,step,'nonfinite loss');opt.zero_grad(set_to_none=True);loss.sum().backward();opt.step()
        if step%CHECK==0:
            metrics=validate(p,b,base,*val,k);elapsed=prior+time.monotonic()-start
            for i,seed in enumerate(SEEDS):
                curves[i].append(dict(update=step,train_batch_mse=float(loss[i]),validation=metrics[i],elapsed_new_training_seconds=elapsed))
                v=metrics[i]['all']['mae']
                if v<best[i]:best[i]=v;save(folder/f'seed{seed}_best.pt',dict(model=item_state(p,b,i),config=cfg,seed=seed,step=step,validation=metrics[i],input='raw VOF only',no_geometry_prior=True))
                write(folder/f'seed{seed}_curve.json',curves[i])
            save(own,dict(config=cfg,step=step,params={n:v.detach() for n,v in p.items()},buffers=b,optimizer=opt.state_dict(),epoch=epoch,pos=pos,best=best,curves=curves,generator=[g.get_state() for g in gens],elapsed_seconds=elapsed))
            if step==24000:
                for seed in SEEDS:shutil.copyfile(folder/f'seed{seed}_best.pt',folder/f'budget24000_seed{seed}.pt')
            rate=(step-initial)/max(.001,time.monotonic()-start);status=dict(state='training',config=cfg['id'],step=step,total_steps=STEPS,elapsed_seconds=elapsed,updates_per_second=rate,group_remaining_seconds=(STEPS-step)/rate,best_validation=best)
            state(**status);write(folder/'status.json',status)
    records=[]
    for budget in [24000,96000]:
        for seed in SEEDS:
            file=folder/f'budget{budget}_seed{seed}.pt'
            if budget==96000:shutil.copyfile(folder/f'seed{seed}_best.pt',file)
            ck=torch.load(file,map_location='cuda',weights_only=False);m=Model(cfg).cuda().eval();m.load_state_dict(ck['model']);a=(7-k)//2;example=val[0][:19,a:a+k,a:a+k]
            trace=torch.jit.trace(m,example,check_trace=True);ts=file.with_suffix('.ts');trace.save(str(ts))
            with torch.no_grad():assert float((m(example)-trace(example)).abs().max())<2e-6
            records.append(dict(budget=budget,seed=seed,best_step=ck['step'],validation=ck['validation'],checkpoint=str(file.relative_to(R)),torchscript=str(ts.relative_to(R))))
    result=dict(state='complete',config=cfg,updates=STEPS,new_training_seconds=prior+time.monotonic()-start,examples_per_seed=STEPS*BATCH,approximate_epochs=STEPS*BATCH/COUNT,records=records)
    write(done,result);return result

def train():
    setup();lock=(R/'training.lock').open('a+')
    try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:print('Existing size study retained');return
    if (R/'training_complete.json').exists():return
    assert read(R/'pilot.json')['state']=='passed'
    start=time.monotonic();write(R/'training_process.json',dict(pid=os.getpid(),started=now()));x=cuda_array(SOURCE/'data/train','x');y=cuda_array(SOURCE/'data/train','q');v=SOURCE/'data/validation';val=(cuda_array(v,'x'),cuda_array(v,'q'),cuda_array(v,'family'));out=[]
    for cfg in configurations():
        state(state='starting_configuration',config=cfg['id'],completed=len(out),total=len(configurations()));out.append(group(cfg,x,y,val));torch.cuda.empty_cache()
        write(R/'training_progress.json',dict(configurations_completed=len(out),total=len(configurations()),new_training_seconds=time.monotonic()-start))
    write(R/'training_complete.json',dict(state='complete',configurations=len(out),seeds=SEEDS,selected_snapshots=sum(len(g['records']) for g in out),groups=out,new_training_seconds=time.monotonic()-start));state(state='training_complete',next='New sealed independent test,train-probe diagnosis and resident timing')

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--mode',choices=['pilot','train'],required=True);args=ap.parse_args()
    try:pilot() if args.mode=='pilot' else train()
    except BaseException as e:write(R/(args.mode+'_failure.json'),dict(state='failed',error=repr(e),traceback=traceback.format_exc(),updated=now()));raise
