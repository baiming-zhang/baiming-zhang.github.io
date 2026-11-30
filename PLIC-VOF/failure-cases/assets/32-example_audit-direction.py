"""Frozen-output directional strata and eight CPU-only Courant curves; no GPU use."""
from pathlib import Path
import os,json,csv
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[k]='1'
import numpy as np
import torch
from audit import R,W,F,oracle
torch.set_num_threads(1)

def summarize(e,b,truth,pred,f,c,m):
    en=e[:,m].mean(0);bn=b[m];lo=np.maximum(0,f[m]+c[m]-1);hi=np.minimum(f[m],c[m]);linear=f[m]*c[m]
    return dict(n=int(m.sum()),neural_mae=float(en.mean()),plic_mae=float(bn.mean()),ratio=float(en.mean()/bn.mean()) if bn.mean()>0 else None,
        neural_worse_percent=float(100*np.mean(en>bn)),positive_excess_sum=float(np.maximum(en-bn,0).sum()),
        signed_neural_volume_bias=float((f[None,m]*pred[:,m]-truth[m]).mean()),
        truth_vs_fC_mae=float(abs(truth[m]-linear).mean()),neural_vs_fC_mae=float(abs(f[None,m]*pred[:,m]-linear).mean()),
        truth_vs_lower_mae=float(abs(truth[m]-lo).mean()),truth_vs_upper_mae=float(abs(truth[m]-hi).mean()))

def main():
    rows=[];cache={}
    for name in ['circle','physical']:
        d=dict(np.load(F/'datasets'/f'{name}.npz'));pp=F/'predictions'/name;pred=np.stack([np.load(next(pp.glob(f'*seed{s}*.npz')))['prediction'] for s in [4101,4102,4103]]).astype('f8');bp=np.load(pp/'native_aphros_production_flux.npz')['prediction']
        x=d['stencils'].astype('f8');f=x[:,3,3];c=d['courants'].astype('f8');t=d['swept_volume'];e=abs(f[None]*pred-t);b=abs(f*bp-t)
        gx=((x[:,2:5,4]-x[:,2:5,2])*[1,2,1]).sum(1);gy=((x[:,2,2:5]-x[:,4,2:5])*[1,2,1]).sum(1)
        # Angle of the interface tangent to +x: 0=horizontal interface,90=vertical.
        angle=np.degrees(np.arctan2(abs(gx),abs(gy)))
        groups=[('horizontal_0_5',angle<5),('horizontal_5_15',(angle>=5)&(angle<15)),('oblique_15_75',(angle>=15)&(angle<=75)),('vertical_75_85',(angle>75)&(angle<=85)),('vertical_85_90',angle>85)]
        for fam in np.unique(d['family']):
            base=d['resolved']&(d['family']==fam)&(c>0)&(c<1)
            for group,mask in groups:
                m=base&mask
                if m.any():rows.append(dict(dataset=name,family=int(fam),axis='direction',label=group,**summarize(e,b,t,pred,f,c,m)))
            for label,mask in [('vertical_water_right',(angle>75)&(gx>0)),('vertical_water_left',(angle>75)&(gx<0))]:
                m=base&mask
                if m.any():rows.append(dict(dataset=name,family=int(fam),axis='direction_sign',label=label,**summarize(e,b,t,pred,f,c,m)))
            for lo,hi in [(0,.05),(.05,.25),(.25,.5),(.5,.75),(.75,.95),(.95,1)]:
                m=base&(c>=lo)&(c<hi)
                if m.any():rows.append(dict(dataset=name,family=int(fam),axis='courant',label=f'{lo}-{hi}',**summarize(e,b,t,pred,f,c,m)))
            fraction=np.mod(16*c,1)
            for lo,hi in [(0,.25),(.25,.5),(.5,.75),(.75,1.000001)]:
                m=base&(fraction>=lo)&(fraction<hi)
                if m.any():rows.append(dict(dataset=name,family=int(fam),axis='fractional_16C',label=f'{lo}-{min(hi,1)}',**summarize(e,b,t,pred,f,c,m)))
        cache[name]=(d,pred,bp,angle)
    with (R/'direction_strata.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    audit=json.loads((R/'audit.json').read_text());lock=json.loads((F.parent/'deployment_selection_locked.json').read_text());models=[torch.jit.load(str(W/m['torchscript_path']),map_location='cpu').eval() for m in lock['models']]
    grid=np.linspace(0,1,129,dtype='f4');nodes=np.linspace(0,1,17);curves=[];arr={}
    for ex in audit['examples']:
        name=ex['dataset'];i=ex['index'];d,pred,bp,angle=cache[name];f=float(d['stencils'][i,3,3]);c=float(d['courants'][i]);x=d['stencils'][i,1:6,1:6];xx=torch.from_numpy(np.repeat(x[None],len(grid),0).copy());cc=torch.from_numpy(grid)
        with torch.inference_mode():p=np.stack([m(xx,cc).numpy() for m in models]).astype('f8')
        # Independent continuous truth at every C; metadata C changed in a local copy only.
        local=dict(d);local['courants']=d['courants'].copy();truth=[]
        for C in grid:
            local['courants'][i]=C;truth.append(oracle(name,local,i)[1])
        truth=np.asarray(truth);true_nodes=truth[::8]/d['center_fraction'][i]
        ideal=np.interp(grid,nodes,true_nodes);lower=np.maximum(0,f+grid.astype('f8')-1);upper=np.minimum(f,grid.astype('f8'));idealvol=np.clip(f*ideal,lower,upper)
        saved=float(d['courants'][i]);idx=int(np.argmin(abs(grid-saved)))
        atC=np.clip(f*np.interp(saved,nodes,true_nodes),max(0,f+saved-1),min(f,saved))
        curve=dict(letter=ex['letter'],index=i,dataset=name,interface_tangent_angle_degrees=float(angle[i]),original_C=saved,
            original_neural_mean_abs_error=ex['neural_mean_abs_error'],original_plic_abs_error=ex['plic_abs_error'],
            ideal16_at_original_C_abs_error=float(abs(atC-ex['truth'])),
            C_sweep_neural_mae=float(abs(f*p-truth).mean()),C_sweep_ideal16_mae=float(abs(idealvol-truth).mean()),
            C_sweep_neural_signed_bias=float((f*p-truth).mean()),C_sweep_neural_vs_fC_mae=float(abs(f*p-f*grid).mean()),C_sweep_truth_vs_fC_mae=float(abs(truth-f*grid).mean()),
            true16_masses=np.diff(true_nodes).tolist(),frozen_CPU_vs_saved_at_original_C_max_abs=None)
        with torch.inference_mode():atpred=np.array([m(torch.from_numpy(x[None].copy()),torch.tensor([saved],dtype=torch.float32)).item() for m in models])
        curve['frozen_CPU_vs_saved_at_original_C_max_abs']=float(abs(atpred-pred[:,i]).max())
        curves.append(curve);arr[ex['letter']+'_neural_swept']=f*p;arr[ex['letter']+'_truth_swept']=truth;arr[ex['letter']+'_ideal16_swept']=idealvol
    np.savez_compressed(R/'courant_curves.npz',courant_grid=grid,**arr)
    out=dict(structure='Raw25 VOF -> 25-64-64-16 GELU MLP, average softplus-positive bin masses for original/y-reflected window; C only enters subsequent CDF coverage. Piecewise-linear CDF on 1/16 intervals, then exact raw-f32 capacity projection. Equal bin masses can represent ratio=C exactly; vertical capacity-saturated curves are also enforced by capacity bounds. Bin count alone therefore cannot explain every failure.',direction_definition='3x3 Youngs-style offline VOF gradient; tangent angle to transport +x is 0 horizontal interface and90 vertical interface; no geometry used as input',caveat='Direction and fractional16C bins remain confounded with R,f,phase and geometry. Ideal16 uses exact CDF node values, a feasible diagnostic target apart from positive-mass floor; it is not proof of the best fit, not a new model, and not a causal bottleneck test.',rows=rows,example_curves=curves)
    (R/'direction.json').write_text(json.dumps(out,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps(dict(curves=curves,direction=[r for r in rows if r['axis']=='direction'])))

if __name__=='__main__':main()
