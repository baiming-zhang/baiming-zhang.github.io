"""Post-hoc fixed-bin geometry coverage,not a claim to cover all VOF states."""
from pathlib import Path
import os,time
import numpy as np
from study_common import *

BINS=[16,32,64]
NAMES=['circle','cubic_nonplane','plane']

def load(split):
    p=R/'data'/split
    return {key:np.load(p/(key+'.npy'),mmap_mode='r') for key in ['params','family','q']}

def indices(data,name):
    if name=='circle':mask=data['family']==1
    elif name=='plane':mask=(data['family']==0)&(data['q']==0)
    else:mask=(data['family']==0)&(data['q']!=0)
    return np.flatnonzero(mask)

def coordinates(params,name):
    if name=='circle':
        cx,cy,r=params[:,:3].T
        return np.stack([np.arctan2(cy,cx),np.hypot(cx,cy)-r,np.log(r)],1)
    return params[:,:2] if name=='plane' else params

def encode(values,edges):
    codes=np.zeros(len(values),dtype='i8');mult=1
    for col,e in enumerate(edges):
        codes+=np.searchsorted(e,values[:,col],side='right')*mult;mult*=len(e)+1
    return codes

def main():
    protocol=dict(kind='Post-hoc explanatory diagnostic;no model,training,selection or data changed',
      population='Only the registered circle/cubic geometry family,not arbitrary9D/25D VOF space',
      state_variables=dict(circle=['centre polar angle','centre distance minus radius','log radius'],cubic_nonplane=['a','b','c2','c3'],plane=['a','b']),
      dimensions=dict(circle=3,cubic_nonplane=4,plane=2),marginal_bins=BINS,
      edges='Each family coordinate fixed validation marginal quantiles;duplicate extrema removed;identical edges reused at all training counts',
      primary='Fixed validation sample mass in bins occupied by training;represents this target distribution at stated bin resolution,not global volume coverage or an accuracy guarantee',
      secondary='Occupied boxes/all Cartesian marginal-bin combinations;includes possibly unreachable combinations;never called full physical-state coverage',
      symmetry='Untransformed parent geometry;phase/axis augmentations not counted as independent;these counts do not distinguish3x3/5x5 because their parent samples are identical',
      uniform_toy='Expected occupied fraction=1-(1-1/M)^N;density N/M is average samples/bin,not coverage;real samplers are nonuniform')
    path=R/'coverage_protocol.json'
    if path.exists():assert read(path)==protocol
    else:write(path,protocol)
    train=load('train');val=load('validation');total=len(val['q']);records=[];begin=time.monotonic()
    for name in NAMES:
        ti=indices(train,name);vi=indices(val,name);vc=coordinates(np.asarray(val['params'][vi]),name)
        for bins in BINS:
            edges=[]
            for col in range(vc.shape[1]):
                e=np.unique(np.quantile(vc[:,col],np.arange(1,bins)/bins));e=e[(e>vc[:,col].min())&(e<vc[:,col].max())];edges.append(e)
            radix=[len(e)+1 for e in edges];M=int(np.prod(radix));vcode=encode(vc,edges);seen=np.zeros(M,dtype=bool);position=0
            for count in COUNTS:
                stop=int(np.searchsorted(ti,count));active=ti[position:stop]
                for j in range(0,len(active),262144):
                    cc=coordinates(np.asarray(train['params'][active[j:j+262144]]),name);seen[encode(cc,edges)]=True
                position=stop;hits=int(np.count_nonzero(seen[vcode]));n=stop
                record=dict(family=name,dimensions=vc.shape[1],nominal_bins_per_coordinate=bins,actual_axis_bins=radix,cartesian_boxes=M,
                  total_training_geometries=count,family_training_geometries=n,occupied_boxes=int(seen.sum()),cartesian_box_occupancy=float(seen.mean()),
                  samples_per_cartesian_box=n/M,validation_samples=len(vi),validation_hits=hits,target_validation_mass_covered=hits/len(vi),
                  uniform_expected_occupancy=-float(np.expm1(n*np.log1p(-1/M))))
                records.append(record)
    overall=[]
    for bins in BINS:
        for count in COUNTS:
            rr=[r for r in records if r['nominal_bins_per_coordinate']==bins and r['total_training_geometries']==count]
            assert sum(r['validation_samples'] for r in rr)==total
            overall.append(dict(nominal_bins_per_coordinate=bins,training_geometries=count,validation_samples=total,
                validation_hits=sum(r['validation_hits'] for r in rr),target_validation_mass_covered=sum(r['validation_hits'] for r in rr)/total))
    result=dict(state='complete',seconds=time.monotonic()-begin,protocol=protocol,records=records,overall=overall,model_results_not_used_to_choose_bins=True)
    write(R/'coverage_results.json',result)
    print(__import__('json').dumps(dict(state='complete',seconds=result['seconds'],overall=overall)),flush=True)

if __name__=='__main__':main()
