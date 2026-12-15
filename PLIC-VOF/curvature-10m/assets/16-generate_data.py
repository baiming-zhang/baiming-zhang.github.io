"""Ten million actual independent local geometries;curvature labels only."""
from pathlib import Path
import os,sys
os.environ.setdefault('OMP_NUM_THREADS','2');os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
import argparse,base64,fcntl,json,time,traceback
import numpy as np
import torch
from study_common import *

sys.path.insert(0,str(W/'operator-ablation-20261122/03-data-stencil'))
from run_training import sample_coeff,rectangle
sys.path.insert(0,str(W/'agent_experiments'))
from curvature_retrain_data import curvature
sys.path.insert(0,str(W/'plic-pareto-resolved-20261126'))
from data_generation import proposal,disk_rectangle,cpu_oracle
sys.path.insert(0,str(W/'NeuralVOF-validation-20261104'))
from neuralvof.smooth_generation import rectangle_area,nearest_curvature

D=R/'data';CHUNK=65536;PROPOSALS=4096

def coords(k):
    a=torch.arange(-(k//2),k//2+1,device='cuda',dtype=torch.float64)
    yy,xx=torch.meshgrid(a.flip(0),a,indexing='ij')
    return xx.flatten()[None,:]-.5,yy.flatten()[None,:]-.5

def graph_grid(c,k):
    n=len(c);padded=torch.cat([c,c[:1]]) if n==k*k else c
    xl,yl=coords(k)
    return rectangle(padded,xl,xl+1,yl,yl+1)[:n].clamp(0,1).reshape(n,k,k)

def make_graph(n,k,g):
    parts=[];count=0
    while count<n:
        c,_,_=sample_coeff(PROPOSALS,'enhanced',g)
        f=rectangle(c,[[-.5]],[[.5]],[[-.5]],[[.5]])[:,0]
        c=c[(f>=.002)&(f<=.998)]
        if not len(c):continue
        q=curvature(c);keep=q.abs()<=.25;c=c[keep][:n-count];q=q[keep][:n-count]
        if not len(c):continue
        x=graph_grid(c,k);transpose=torch.rand(len(c),device='cuda',generator=g)<.5;comp=torch.rand(len(c),device='cuda',generator=g)<.5
        x=torch.where(transpose[:,None,None],x.flip((1,2)).transpose(1,2),x)
        x=torch.where(comp[:,None,None],1-x,x);q=torch.where(comp,-q,q)
        parts.append(dict(x=x.float().cpu().numpy(),q=q.float().cpu().numpy(),family=np.zeros(len(c),dtype='u1'),params=c.cpu().numpy(),flags=torch.stack((transpose,comp),1).cpu().numpy().astype('u1')))
        count+=len(c)
    return {key:np.concatenate([p[key] for p in parts]) for key in parts[0]}

def make_circle(n,k,rng):
    parts=[];count=0;xl,yl=coords(k)
    while count<n:
        p=proposal(rng,PROPOSALS);cx,cy,r=[torch.from_numpy(p[key]).cuda() for key in ('cx','cy','radius_cells')]
        centre=disk_rectangle(cx,cy,r,torch.tensor([[-.5]],device='cuda'),torch.tensor([[.5]],device='cuda'),torch.tensor([[-.5]],device='cuda'),torch.tensor([[.5]],device='cuda'))[:,0]
        ix=np.flatnonzero(((centre>=.002)&(centre<=.998)).cpu().numpy())[:n-count]
        if not len(ix):continue
        cx,cy,r=cx[ix],cy[ix],r[ix];x=disk_rectangle(cx,cy,r,xl,xl+1,yl,yl+1).reshape(-1,k,k)
        comp=rng.random(len(ix))<.5;mask=torch.from_numpy(comp).cuda();x=torch.where(mask[:,None,None],1-x,x);q=torch.where(mask,-1/r,1/r)
        parts.append(dict(x=x.float().cpu().numpy(),q=q.float().cpu().numpy(),family=np.ones(len(ix),dtype='u1'),
            params=np.stack([cx.cpu().numpy(),cy.cpu().numpy(),r.cpu().numpy(),np.zeros(len(ix))],1),flags=np.stack([np.zeros(len(ix),dtype='u1'),comp.astype('u1')],1)))
        count+=len(ix)
    return {key:np.concatenate([p[key] for p in parts]) for key in parts[0]}

def verify(data,k):
    reports={}
    for family in [0,1]:
        choices=np.flatnonzero(data['family']==family)
        ix=np.unique(np.concatenate([choices[np.linspace(0,len(choices)-1,min(24,len(choices))).astype(int)],choices[np.argsort(abs(data['q'][choices]))[:4]],choices[np.argsort(abs(data['q'][choices]))[-4:]]]))
        p=np.asarray(data['params'][ix]);flags=np.asarray(data['flags'][ix]);oracle=np.empty((len(ix),k,k),dtype='f8')
        if family==0:
            for row,y in enumerate(range(k//2,-k//2,-1)):
                for col,x in enumerate(range(-(k//2),k//2+1)):oracle[:,row,col]=rectangle_area(p,x-.5,x+.5,y-.5,y+.5)
            q=nearest_curvature(p)
            t=flags[:,0].astype(bool);oracle[t]=oracle[t,::-1,::-1].transpose(0,2,1)
        else:
            for j,(cx,cy,r,_) in enumerate(p):
                oracle[j]=[[cpu_oracle(cx,cy,r,x-.5,x+.5,y-.5,y+.5) for x in range(-(k//2),k//2+1)] for y in range(k//2,-k//2,-1)]
            q=1/p[:,2]
        comp=flags[:,1].astype(bool);oracle[comp]=1-oracle[comp];q=np.where(comp,-q,q)
        error=float(abs(oracle-data['x'][ix]).max());qe=float(abs(q-data['q'][ix]).max())
        assert error<2e-7 and qe<2e-7,(family,error,qe)
        reports[str(family)]=dict(samples=len(ix),VOF_max_abs=error,q_max_abs=qe)
    return reports

def split(name,count,seed,k):
    folder=D/name;folder.mkdir(parents=True,exist_ok=True);done=folder/'complete.json'
    if done.exists():return read(done)
    checkpoint=folder/'state.json';resume=read(checkpoint) if checkpoint.exists() else None
    g=torch.Generator(device='cuda').manual_seed(seed);rng=np.random.default_rng(seed+17)
    arrays={};spec={'x':((count,k,k),'f4'),'q':((count,),'f4'),'family':((count,),'u1'),'params':((count,4),'f8'),'flags':((count,2),'u1')}
    for key,(shape,dtype) in spec.items():
        p=folder/(key+'.npy');arrays[key]=np.lib.format.open_memmap(p,mode='r+' if p.exists() else 'w+',dtype=dtype,shape=shape)
        assert arrays[key].shape==shape and arrays[key].dtype==np.dtype(dtype)
    start=resume['accepted'] if resume else 0;prior=resume['generation_seconds'] if resume else 0.
    if resume:
        assert (resume['seed'],resume['count'],resume['stencil'])==(seed,count,k)
        rng.bit_generator.state=resume['numpy_rng'];g.set_state(torch.tensor(list(base64.b64decode(resume['torch_rng'])),dtype=torch.uint8))
    begin=time.monotonic()
    for a in range(start,count,CHUNK):
        n=min(CHUNK,count-a);n0=n//2;n1=n-n0
        graph=make_graph(n0,k,g);circle=make_circle(n1,k,rng);perm=rng.permutation(n)
        block={key:np.concatenate([graph[key],circle[key]])[perm] for key in arrays}
        assert np.isfinite(block['x']).all() and np.isfinite(block['q']).all()
        assert block['x'].min()>=0 and block['x'].max()<=1
        for key in arrays:arrays[key][a:a+n]=block[key];arrays[key].flush()
        elapsed=prior+time.monotonic()-begin
        write(checkpoint,dict(seed=seed,count=count,stencil=k,accepted=a+n,generation_seconds=elapsed,numpy_rng=rng.bit_generator.state,torch_rng=base64.b64encode(bytes(g.get_state().tolist())).decode()))
        state(state='generating_data',split=name,samples=a+n,total=count,generation_seconds=elapsed,recent_samples_per_second=(a+n-start)/(time.monotonic()-begin),eta_seconds=(count-a-n)/max(1,(a+n-start)/(time.monotonic()-begin)))
    checks=verify(arrays,k)
    report=dict(state='complete',split=name,count=count,seed=seed,stencil=k,generation_seconds=prior+time.monotonic()-begin,checks=checks,
        circle_count=int(np.count_nonzero(arrays['family'])),graph_count=int(np.count_nonzero(arrays['family']==0)),
        parents='One stored sample per fresh parent;3x3 is true central crop of full5x5;no padding;geometry metadata never neural input')
    write(done,report);return report

def main(mode):
    register();D.mkdir(exist_ok=True);lock=(D/'generation.lock').open('a+')
    try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:print('Existing data generator retained',flush=True);return
    torch.set_num_threads(2);torch.backends.cuda.matmul.allow_tf32=False;torch.backends.cudnn.allow_tf32=False;torch.cuda.set_per_process_memory_fraction(.25)
    available=sorted(os.sched_getaffinity(0));os.sched_setaffinity(0,set(available[8:10] or available[:2]))
    state(state='data_preflight',gpu=torch.cuda.get_device_name(),GPU_memory_limit_fraction=.25,shared_GPU_allowed=True)
    pilot=split('pilot',65536,202611300004,5)
    write(R/'pilot.json',dict(state='passed',pilot=pilot,estimated_10M_generation_seconds=pilot['generation_seconds']*10000000/65536,train_tensor_bytes=10000000*26*4,
        current_free_disk_bytes=__import__('shutil').disk_usage(R).free))
    if mode=='pilot':return
    if mode=='test':
        assert (R/'training_complete.json').exists(),'Test requires completed model selection'
        test=split('test',131072,202611300303,7);write(R/'test_data_complete.json',test);return
    val=split('validation',131072,202611300202,7)
    train=split('train',10000000,202611300101,5)
    write(R/'data_complete.json',dict(state='complete',train=train,validation=val,nested_counts=COUNTS,test_generated=False))
    state(state='training_data_complete',samples=10000000,next='Training3x3/5x5 across three nested data sizes')

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--mode',choices=['pilot','train','test'],default='train');args=parser.parse_args()
    try:main(args.mode)
    except BaseException as e:
        write(R/'data_failure.json',dict(state='failed',error=repr(e),traceback=traceback.format_exc(),updated=now()));raise
