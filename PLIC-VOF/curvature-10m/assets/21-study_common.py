from pathlib import Path
import datetime,json,os,time

R=Path(__file__).resolve().parent
W=R.parent
SEEDS=[4101,4102,4103]
COUNTS=[131072,1000000,10000000]
STEPS=24000
BATCH=2048
CHECK=1000

def now():return datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=-7))).isoformat(timespec='seconds')
def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def write(p,obj):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);tmp=Path(str(p)+'.tmp')
    tmp.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8');tmp.replace(p)
def state(**kw):write(R/'status.json',dict(updated=now(),pid=os.getpid(),**kw))

def register():
    p=dict(version=1,registered_before_new_outcomes=True,scope='Pure neural curvature only;3x3 and5x5;no9x9/11x11;shared GPU allowed',
      independent_training_base_counts=COUNTS,nested_training_prefixes=True,validation_count=131072,blind_count=131072,
      data=dict(max_training_stencil=5,reference_stencil=7,mix='50%fresh enhanced cubic graphs,50%fresh complete circles',
        graph='Same enhanced sampler as original study;central phase fraction .002..998;retain abs(nearest signed q)<=.25;includes planes and weak curvature',
        circle='Same verified full-disk sampler as resolved study;R/h4..512;new independent centres/radii/offsets',
        transforms='One stored phase/axis variant per base;online variants remain in their own split;variants and multi-labels never counted as independent geometry',
        inputs='Raw float32 VOF only;metadata,geometry,radius,normals,height and curvature are never inference inputs',
        train_seed=202611300101,validation_seed=202611300202,test_seed=202611300303,pilot_seed=202611300004,
        oracle='GPU float64 exact rectangle integrals and signed curvature;independent NumPy geometry oracle',
        splits='Distinct seeds;exact full parent-parameter keys checked for duplicates and cross-split overlap;test generated only after all models selected'),
      models=dict(stencils=[3,5],seeds=SEEDS,initialization='from scratch for every size/count/seed',
        architecture='Existing two-hidden-layer GELU pure curvature MLP with existing row-reflection average and pure-phase gate',
        parameter_matching='Original3x3width192 budget;nearest integer hidden width for5x5;report exact counts',
        forbidden=['geometric feature module','height-function prior','normal/curvature formula at inference','geometric fallback','frozen planar SVD block']),
      training=dict(updates=STEPS,batch=BATCH,loss='unweighted q MSE',optimizer='AdamW;weight_decay1e-5',
        schedule='7e-4 for1500 updates,then cosine down to7e-6',
        ordering='Per-seed shuffled no-replacement epochs;3x3 and5x5 receive same geometry ordering;all10M seen by end of first epoch',
        selection='Lowest independent validation q MAE per seed;all seeds retained;no blind or dynamic-test selection',validation_every=CHECK,
        precision='FP32,TF32off,noAMP',planned_models=18,same_updates_across_counts=True,
        caution='Fixed-update data-efficiency experiment;large pool receives fewer epochs;do not assert universal sample sufficiency or full optimization'),
      evaluation=dict(reference='Actual Aphros and SimLiquid native particles,not PLIC or HF',
        accuracy='MAE q;physical curvature reported separately;original benchmark reuse labelled development diagnostics',
        time='GPU-resident single-step inference versus pinned native CPU;noH2D/D2H;warmup and synchronization identical;initialization separate',
        shared_GPU='Allowed directly;record load;no claim of exclusive hardware performance',
        report='Data-scaling curves,all18 models,held-out strata,coverage and failures;honest negative outcomes;single offline HTML with embedded figures/data/code'),
      recovery='Atomic checkpoints and data memmaps;own-process locks;never overwrite completed work or delete previous data')
    path=R/'protocol.json'
    if path.exists():assert read(path)==p
    else:write(path,p)
    return p
