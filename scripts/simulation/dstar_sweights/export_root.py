"""Export Julia-selected candidates and weights to ROOT; no fits, histograms or plotting."""
import json
from pathlib import Path
import numpy as np
import uproot
BASE=Path(__file__).resolve().parent
OUT=BASE.parents[2]/'results/simulation/dstar_sweights'
load=lambda n:json.loads((OUT/n).read_text())
r=load('results.json');c=load('calibration.json');cfg=load('configuration.json')
for name in r:
 schema=load(name+'_weights_schema.json');n=schema['rows'];w=np.fromfile(OUT/(name+'_weights.bin'),dtype='<f8').reshape((n,len(schema['columns'])),order='F');d=np.fromfile(OUT/(name+'.bin'),dtype='<f8').reshape((n,11),order='F')
 branches={key:w[:,i] for i,key in enumerate(schema['columns'])}
 for key in ['event','selected_candidate']:branches[key]=branches[key].astype(np.int64)
 branches['has_candidate']=branches['has_candidate'].astype(bool);branches.update(M_true_GeV=d[:,2],M_fit_GeV=d[:,3])
 with uproot.recreate(OUT/(name+'_sweights.root')) as f:
  f.mktree('SWeights',{k:v.dtype for k,v in branches.items()});f['SWeights'].extend(branches);f['metadata']=json.dumps({'source':load(name+'_input.json')['path'],'input_sha256':load(name+'_input.json')['source_sha256'],'range_MeV':cfg['fit_range_MeV'],'counting':'One candidate per event; uniform random choice among in-range candidates, made before cuts or weights','seed':r[name]['selection_seed'],'model':'updated','calibration':c['provenance'],'fractions':'fixed to experimental integrated components'})

print('ROOT companions exported from Julia results.')
