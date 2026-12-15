"""Fixed-weight arithmetic counterfactual for three true dry-strip examples."""
import os,json
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[k]='1'
import numpy as np
import torch
from audit import R,W,F
torch.set_num_threads(1)

def main():
    audit=json.loads((R/'audit.json').read_text());lock=json.loads((F.parent/'deployment_selection_locked.json').read_text());models=[torch.jit.load(str(W/m['torchscript_path']),map_location='cpu').eval() for m in lock['models']];rows=[]
    for ex in audit['examples']:
        if ex['letter'] not in ['B','D','E']:continue
        d=dict(np.load(F/'datasets'/f"{ex['dataset']}.npz"));i=ex['index'];x=torch.from_numpy(d['stencils'][i:i+1,1:6,1:6].copy());c=torch.tensor([float(d['courants'][i])],dtype=torch.float32);f=x[:,2,2];seedrows=[]
        for meta,m in zip(lock['models'],models):
            with torch.inference_mode():
                z=m.net(torch.cat([x,x.flip(1)],0).reshape(2,25)).reshape(2,1,16)
                soft=torch.nn.functional.softplus(z).mean(0);cover=(16*c[:,None]-torch.arange(16)).clamp(0,1)
                raw0=(cover*soft).sum(1)/soft.sum(1);mass=soft+1e-6;raw1=(cover*mass).sum(1)/mass.sum(1)
                lo=((f+c-1)/f).clamp(0,1);hi=(c/f).clamp(0,1);p0=raw0.maximum(lo).minimum(hi);p1=raw1.maximum(lo).minimum(hi);deployed=m(x,c)
                v0=float((f*p0).item());v1=float((f*p1).item());dep=float((f*deployed).item())
                # Float64 recomputation of the same extracted float32 softplus masses gives a cancellation-stable epsilon contribution.
                sd=soft.double();cv=cover.double();fd=f.double();r0=(cv*sd).sum()/sd.sum();r1=(cv*(sd+1e-6)).sum()/(sd+1e-6).sum();delta64=float((fd*(r1-r0)).item())
            seedrows.append(dict(seed=meta['seed'],saved_truth=ex['truth'],frozen_CPU_swept=dep,reconstructed_eps1e6_swept=v1,counterfactual_eps0_swept=v0,
                eps1e6_contribution_swept_float64=delta64,eps_contribution_percent_of_current_leak=100*delta64/dep,
                softplus_mass_min=float(soft.min()),softplus_mass_sum=float(soft.sum()),positive_softplus_covered_sum=float((soft*cover).sum()),
                reconstructed_vs_frozen_abs=abs(v1-dep)))
        rows.append(dict(letter=ex['letter'],dataset=ex['dataset'],index=i,per_seed=seedrows,mean_eps_contribution_percent=float(np.mean([z['eps_contribution_percent_of_current_leak'] for z in seedrows]))))
    out=dict(method='CPU fixed frozen weights/logits; compare exact same positive softplus masses with additive1e-6 versus0; no model or deployment change',interpretation='For true dry strips f>0,C>0,strictly positive softplus bin masses make raw CDF positive even at epsilon0. Lower-capacity0 does not zero a positive prediction. The floor contributes only the quantified part, not the entire leak.',examples=rows)
    (R/'floor_sensitivity.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps(out))

if __name__=='__main__':main()
