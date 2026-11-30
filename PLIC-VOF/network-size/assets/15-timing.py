"""Same GPU-resident inference boundary for every architecture and seed."""
import os,time,fcntl,subprocess,traceback,concurrent.futures,threading,sys
import numpy as np
import torch
from study import R,W,SOURCE,setup,state,read,write,now

def measure(fn):
    start=time.perf_counter();n=0
    while n<10 or time.perf_counter()-start<.5:fn();n+=1
    times=[]
    for _ in range(31):
        t=time.perf_counter_ns();fn();times.append((time.perf_counter_ns()-t)/1e6)
    return dict(median_ms=float(np.median(times)),p05_ms=float(np.percentile(times,5)),p95_ms=float(np.percentile(times,95)),raw_ms=times,warmup_calls=n)

def main():
    available_cpus=sorted(os.sched_getaffinity(0));setup();lock=(R/'timing.lock').open('a+')
    try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:print('Existing size timing retained');return
    if (R/'timing_complete.json').exists():return
    extension=read(R/'timing_extension_protocol.json');assert extension['registered_before_timing'] and extension['matched_fresh_native_CPU']
    assert len(available_cpus)>=8;os.sched_setaffinity(0,{available_cpus[8] if len(available_cpus)>8 else available_cpus[-1]})
    sys.path.insert(0,str(W/'operator-width-native-baselines/02-native-bench'));from native_predict import native_function
    result=read(R/'evaluation_complete.json');records=[];CPU_records=[];folder=R/'timing_records';folder.mkdir(exist_ok=True);source=np.load(R/'data/fresh_test/x.npy',mmap_mode='r');truth=np.asarray(np.load(R/'data/fresh_test/q.npy'),dtype='f8')
    with np.load(R/'predictions/native_fresh_test.npz') as z:refs={key:z[key] for key in z.files}
    for batch in [4096,65536]:
        xx=np.ascontiguousarray(source[:batch],dtype='f8');cc=np.full(batch,.5,dtype='f8');common=np.isfinite(refs['aphros'][:batch])&np.isfinite(refs['simliquid'][:batch]);assert common.any()
        for backend in ['aphros','simliquid']:
            native=native_function(backend,'curvature')
            for workers in [1,4,8]:
                dest=folder/f'CPU_{backend}_{workers}_B{batch}.json'
                if dest.exists():CPU_records.append(read(dest));continue
                output=np.empty(batch,dtype='f8');bounds=np.linspace(0,batch,workers+1).astype(int);args=[(xx[bounds[i]:bounds[i+1]],cc[bounds[i]:bounds[i+1]],output[bounds[i]:bounds[i+1]]) for i in range(workers)]
                counter=[0];mutex=threading.Lock();affinities=[]
                def initialize():
                    with mutex:i=counter[0];counter[0]+=1
                    os.sched_setaffinity(0,{available_cpus[i]});affinities.append(sorted(os.sched_getaffinity(0)));assert os.sched_getaffinity(0)=={available_cpus[i]}
                with concurrent.futures.ThreadPoolExecutor(max_workers=workers,initializer=initialize) as pool:
                    barrier=threading.Barrier(workers);list(pool.map(lambda _:barrier.wait(),range(workers)))
                    def call_native():
                        pending=[pool.submit(native,*a) for a in args]
                        for f in pending:assert f.result()==0
                    call_native();assert np.allclose(output,refs[backend][:batch],rtol=1e-12,atol=1e-12,equal_nan=True);v=measure(call_native)
                record=dict(device='CPU',backend=backend,workers=workers,batch=batch,metrics=v,worker_affinities=affinities,affinity_verified=True,
                   q_mae_common=float(abs(output[common]-truth[:batch][common]).mean()),common_samples=int(common.sum()),failures=int((~np.isfinite(output)).sum()),
                   original_serial_output_parity=True,workload='Exact same fresh test prefix as GPU;raw float32 VOF promoted to native float64',shared_system_load=True,exclusive_hardware_claim=False)
                write(dest,record);CPU_records.append(record)
        for row in result['records']:
            dest=folder/(row['id']+f'_B{batch}.json')
            if dest.exists():records.append(read(dest));continue
            cfg=row['config'];k=cfg['stencil'];a=(7-k)//2;before=subprocess.run(['nvidia-smi','--query-gpu=name,utilization.gpu,memory.used,memory.total','--format=csv,noheader'],capture_output=True,text=True,timeout=20).stdout.strip()
            start=time.perf_counter();m=torch.jit.load(str(R/row['torchscript']),map_location='cuda').eval();x=torch.from_numpy(np.array(source[:batch,a:a+k,a:a+k],copy=True)).cuda()
            with torch.inference_mode():
                stream=torch.cuda.Stream();stream.wait_stream(torch.cuda.current_stream())
                with torch.cuda.stream(stream):
                    for _ in range(12):m(x)
                torch.cuda.current_stream().wait_stream(stream);torch.cuda.synchronize();graph=torch.cuda.CUDAGraph()
                with torch.cuda.graph(graph,stream=stream):y=m(x)
                torch.cuda.synchronize();prepare=time.perf_counter()-start
                def call():graph.replay();torch.cuda.synchronize()
                v=measure(call);pred=y.cpu().numpy();eager=m(x).cpu().numpy()
            assert np.max(abs(pred-eager))<2e-6
            assert np.isfinite(pred).all()
            record=dict(device='GPU',id=row['id'],config=cfg,budget=row['budget'],seed=row['seed'],batch=batch,metrics=v,prepare_seconds=prepare,resource_before=before,
               q_mae_common=float(abs(pred.astype('f8')[common]-truth[:batch][common]).mean()),common_samples=int(common.sum()),failures=0,
               GPU_resident=True,host_device_transfers_included=False,shared_GPU_allowed=True,exclusive_hardware_claim=False)
            write(dest,record);records.append(record);state(state='size_resident_inference',completed=len(records),total=2*len(result['records']));del y,eager,pred,graph,x,m;torch.cuda.empty_cache()
    assert len(CPU_records)==12 and len(records)==2*len(result['records'])
    write(R/'timing_complete.json',dict(state='complete',records=records,CPU_records=CPU_records,context_native_timing=str(SOURCE/'timing_complete.json'),
       historical_CPU_context_only=False,matched_fresh_native_CPU=True,timing_extension='timing_extension_protocol.json',
       boundary='Steady single local curvature inference;GPU input/output resident;noH2D/D2H;initialization separate',
       accuracy_for_time='Same fresh input prefix;shared finite native support with explicit failures retained',shared_GPU_allowed=True,exclusive_hardware_claim=False))
    state(state='timing_complete',next='Readable summary,figures and publication')

if __name__=='__main__':
    try:main()
    except BaseException as e:write(R/'timing_failure.json',dict(state='failed',error=repr(e),traceback=traceback.format_exc(),updated=now()));raise
