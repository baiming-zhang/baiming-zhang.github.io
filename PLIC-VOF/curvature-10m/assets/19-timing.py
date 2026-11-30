"""Shared-GPU resident calls versus actual pinned1/4/8-thread particles CPU."""
from pathlib import Path
import os,sys
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ.setdefault(key,'1')
import concurrent.futures,fcntl,statistics,subprocess,threading,time,traceback
import numpy as np
import torch
from study_common import *
sys.path.insert(0,str(W/'operator-width-native-baselines/02-native-bench'))
from native_predict import native_function

def snap():
    p=subprocess.run(['nvidia-smi','--query-gpu=name,utilization.gpu,memory.used,memory.total','--format=csv,noheader'],capture_output=True,text=True,timeout=20)
    return dict(gpu=p.stdout.strip(),CPU_affinity=sorted(os.sched_getaffinity(0)),shared_GPU_allowed=True)

def measure(fn):
    begin=time.perf_counter();n=0
    while n<10 or time.perf_counter()-begin<.5:fn();n+=1
    raw=[]
    for _ in range(31):
        t=time.perf_counter_ns();fn();raw.append((time.perf_counter_ns()-t)/1e6)
    return dict(median_ms=float(np.median(raw)),p05_ms=float(np.percentile(raw,5)),p95_ms=float(np.percentile(raw,95)),raw_ms=raw,warmup_calls=n)

def common_error(pred,true,mask):
    assert np.isfinite(pred[mask]).all()
    return float(abs(pred[mask]-true[mask]).mean())

def main():
    register();lock=(R/'timing.lock').open('a+')
    try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:print('Existing timing retained',flush=True);return
    if (R/'timing_complete.json').exists():return
    assert (R/'evaluation_complete.json').exists()
    torch.set_num_threads(1);torch.backends.cuda.matmul.allow_tf32=False;torch.backends.cudnn.allow_tf32=False;torch.cuda.set_per_process_memory_fraction(.25)
    cpus=sorted(os.sched_getaffinity(0));host=cpus[8] if len(cpus)>8 else cpus[-1];os.sched_setaffinity(0,{host})
    test=R/'data/test';source=np.load(test/'x.npy',mmap_mode='r');truth=np.asarray(np.load(test/'q.npy'),dtype='f8')
    with np.load(R/'predictions/native_test.npz') as z:fullrefs={key:z[key] for key in z.files}
    records=[];training=read(R/'training_complete.json');output=R/'timing_records';output.mkdir(exist_ok=True)
    for batch in [4096,65536]:
        x=np.ascontiguousarray(source[:batch],dtype='f8');c=np.full(batch,.5,dtype='f8');refs={key:value[:batch] for key,value in fullrefs.items()};mask=np.isfinite(refs['aphros'])&np.isfinite(refs['simliquid'])
        natives=[]
        for backend in ['aphros','simliquid']:
            native=native_function(backend,'curvature')
            for workers in [1,4,8]:
                path=output/f'CPU_{backend}_{workers}_B{batch}.json'
                if path.exists():natives.append(read(path));continue
                destinations=np.empty(batch,dtype='f8');boundaries=np.linspace(0,batch,workers+1).astype(int)
                calls=[]
                for i in range(workers):
                    a,b=boundaries[i:i+2];calls.append((x[a:b],c[a:b],destinations[a:b]))
                counter=[0];mutex=threading.Lock()
                def initialize():
                    with mutex:i=counter[0];counter[0]+=1
                    os.sched_setaffinity(0,{cpus[i]})
                with concurrent.futures.ThreadPoolExecutor(max_workers=workers,initializer=initialize) as pool:
                    barrier=threading.Barrier(workers)
                    list(pool.map(lambda _:barrier.wait(),range(workers)))
                    def call():
                        futures=[pool.submit(native,*args) for args in calls]
                        for f in futures:assert f.result()==0
                    call();assert np.allclose(destinations,refs[backend],rtol=1e-12,atol=1e-12,equal_nan=True)
                    before=snap();values=measure(call)
                record=dict(device='CPU',backend=backend,workers=workers,batch=batch,metrics=values,
                    q_mae_common=common_error(destinations,truth[:batch],mask),full_coverage=float(np.isfinite(destinations).mean()),common_samples=int(mask.sum()),resource_before=before)
                write(path,record);natives.append(record)
        fastest=min(natives,key=lambda x:x['metrics']['median_ms']);records.extend(natives)
        for group in training['groups']:
            k=group['stencil'];count=group['training_base_count'];a=(7-k)//2
            for item in group['models']:
                seed=item['seed'];path=output/f'GPU_s{k}_n{count}_seed{seed}_B{batch}.json'
                if path.exists():records.append(read(path));continue
                before=snap();start=time.perf_counter();model=torch.jit.load(str(R/item['torchscript']),map_location='cuda').eval()
                static=torch.from_numpy(np.array(source[:batch,a:a+k,a:a+k],copy=True)).cuda()
                with torch.inference_mode():
                    stream=torch.cuda.Stream();stream.wait_stream(torch.cuda.current_stream())
                    with torch.cuda.stream(stream):
                        for _ in range(12):model(static)
                    torch.cuda.current_stream().wait_stream(stream);torch.cuda.synchronize()
                    graph=torch.cuda.CUDAGraph()
                    with torch.cuda.graph(graph,stream=stream):pred=model(static)
                    torch.cuda.synchronize();prepare=time.perf_counter()-start
                    def call_gpu():graph.replay();torch.cuda.synchronize()
                    values=measure(call_gpu);p=pred.cpu().numpy().astype('f8');eager=model(static).cpu().numpy()
                assert np.max(abs(p-eager))<2e-6
                record=dict(device='GPU',stencil=k,training_base_count=count,seed=seed,batch=batch,metrics=values,
                  q_mae_common=common_error(p,truth[:batch],mask),q_mae_full=float(abs(p-truth[:batch]).mean()),full_coverage=float(np.isfinite(p).mean()),common_samples=int(mask.sum()),
                  resource_before=before,GPU_resident=True,host_device_transfers_included=False,cold_load_warmup_graph_prepare_seconds=prepare,
                  speedup_vs_fastest_CPU=fastest['metrics']['median_ms']/values['median_ms'],
                  conditional_joint_win=common_error(p,truth[:batch],mask)<=fastest['q_mae_common'] and values['median_ms']<=fastest['metrics']['median_ms'])
                write(path,record);records.append(record);del pred,static,graph,model;torch.cuda.empty_cache()
                state(state='measuring_resident_inference',records=len(records),total=48,batch=batch,stencil=k,training_base_count=count)
    assert sum(r['device']=='CPU' for r in records)==12 and sum(r['device']=='GPU' for r in records)==36
    write(R/'timing_complete.json',dict(state='complete',records=records,CPU_configurations=12,GPU_configurations=36,
      execution_policy='user_authorized_shared_GPU',exclusive_hardware_claim=False,
      boundary='Steady single local curvature inference only;GPU input/output resident;no H2D/D2H;initial preparation separately recorded',
      accuracy_scope='Joint claims conditional on explicitly reported shared finite native support;full native failures/coverage separately reported'))
    state(state='timing_complete',next='Human-readable report and figures')

if __name__=='__main__':
    try:main()
    except BaseException as e:write(R/'timing_failure.json',dict(state='failed',error=repr(e),traceback=traceback.format_exc(),updated=now()));raise
