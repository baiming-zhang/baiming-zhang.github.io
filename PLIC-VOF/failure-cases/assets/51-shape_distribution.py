"""Describe the actual angle/radius distributions;do not infer causality from labels."""
from pathlib import Path
import json
import numpy as np
R=Path(__file__).resolve().parent;F=R.parent/'plic-pareto-resolved-20261126/flux_blind_test'

def main():
    out=[]
    for dataset in ['circle','physical']:
        with np.load(F/'datasets'/f'{dataset}.npz') as z:d={k:z[k] for k in z.files}
        pp=F/'predictions'/dataset;pred=np.stack([np.load(next(pp.glob(f'*seed{s}*.npz')))['prediction'] for s in [4101,4102,4103]]);native=np.load(pp/'native_aphros_production_flux.npz')['prediction']
        x=d['stencils'].astype('f8');f=x[:,3,3];nn=abs(f[None]*pred-d['swept_volume'][None]).mean(0);bb=abs(f*native-d['swept_volume']);w=np.array([1,2,1]);gx=((x[:,2:5,4]-x[:,2:5,2])*w).sum(1);gy=((x[:,2,2:5]-x[:,4,2:5])*w).sum(1);angle=abs((np.arctan2(gy,gx)+np.pi/4)%(np.pi/2)-np.pi/4)*180/np.pi
        for family in ([0] if dataset=='circle' else [0,1,2]):
            for scope,extra in [('all_resolved',np.ones(len(f),bool)),('R4_512',(d['radius_cells']>=4)&(d['radius_cells']<=512))]:
                m=d['resolved']&(d['family']==family)&extra
                if not m.any():continue
                row=dict(dataset=dataset,family=family,scope=scope,samples=int(m.sum()),angle_lt5_percent=float(100*np.mean(angle[m]<5)),angle_lt15_percent=float(100*np.mean(angle[m]<15)),radius_median=float(np.median(d['radius_cells'][m])),neural_mae=float(nn[m].mean()),native_mae=float(bb[m].mean()),ratio=float(nn[m].mean()/bb[m].mean()),angle_groups=[])
                for lo,hi in [(0,5),(5,15),(15,30),(30,45.001)]:
                    a=m&(angle>=lo)&(angle<hi)
                    if a.any():row['angle_groups'].append(dict(angle=f'{lo}-{min(hi,45):g}',samples=int(a.sum()),neural_mae=float(nn[a].mean()),native_mae=float(bb[a].mean()),ratio=float(nn[a].mean()/bb[a].mean())))
                out.append(row)
    result=dict(state='complete',direction='Weighted3x3 VOF gradient,folded angle to closest grid axis;only an offline diagnostic,never a neural inference input',
       interpretation='Descriptive strata,not a causal adjustment;radius,offset,fraction and Courant still vary within angle bins',records=out)
    (R/'shape_distribution_check.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False));print('Shape and orientation distributions recorded without empty-bin averages')

if __name__=='__main__':main()
