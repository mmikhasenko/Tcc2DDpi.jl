"""Independent validation of the one-candidate ROOT export and event statistics."""
import hashlib,json
from pathlib import Path
import numpy as np
import uproot
BASE=Path(__file__).resolve().parent;OUT=BASE.parents[2]/'results/simulation/dstar_sweights'
load=lambda n:json.loads((OUT/n).read_text())
r=load('results.json');report={};cal=load('calibration.json');cfg=load('configuration.json')
TH=cfg['D0_mass_GeV']+cfg['Dstar_mass_GeV'];lo,hi=cfg['fit_range_MeV']
assert cfg['calibration_sample']=='nominal_m4' and cfg['calibration_offset_MeV']==1.0 and cfg['calibration_upper_mass_GeV']==4.0
assert cal['provenance']['sample']=='nominal_m4'
assert cal['provenance']['selected_key']=='nominal_m4_raw_1.0'
assert all(k.startswith('nominal_m4_') for k in cal['fits'])
for name,s in r.items():
 meta=load(name+'_input.json')
 with open(meta['path'],'rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==meta['source_sha256']
 with uproot.open(meta['path']) as f:original=f['DecayTree'].arrays(['event','weight'],library='np')
 with uproot.open(OUT/(name+'_sweights.root')) as f:a=f['SWeights'].arrays(library='np')
 assert np.array_equal(a['event'],original['event']);assert np.array_equal(a['simulation_weight'],original['weight'])
 idx=a['selected_candidate'];good=idx>0;valid=np.column_stack([(a[f'x{i}_MeV']>=lo)&(a[f'x{i}_MeV']<=hi) for i in [1,2]])
 assert np.array_equal(good,valid.any(axis=1));assert np.array_equal(good,a['has_candidate'])
 assert np.all(valid[np.flatnonzero(good),idx[good]-1]);assert np.isin(idx,[0,1,2]).all()
 x=np.column_stack([a['x1_MeV'],a['x2_MeV']]);assert np.array_equal(a['selected_x_MeV'][good],x[np.flatnonzero(good),idx[good]-1])
 assert np.all(a['sweight'][~good]==0)
 both=valid.all(axis=1);assert abs((idx[both]==1).sum()-both.sum()/2)<6*np.sqrt(both.sum()/4)
 z=original['weight']*a['sweight'];assert np.allclose(z,a['combined_event_weight'],rtol=1e-14,atol=0)
 if name=='nominal_m4':
  for offset in [cfg['calibration_offset_MeV'],cfg['stability_offset_MeV']]:
   selected=good & (a['M_true_GeV']>TH+offset/1000) & (a['M_true_GeV']<cfg['calibration_upper_mass_GeV'])
   assert selected.sum()==cal['fits'][f'nominal_m4_raw_{offset}']['events']
 below=a['M_true_GeV']<TH;assert np.isclose(z[below].sum(),s['summary']['sweight']['below'],rtol=1e-12)
 assert np.isclose((z*z).sum(),s['summary']['sweight']['total_mc_error']**2,rtol=1e-12)
 h=s['spectra']['full_reconstructed'];mass=1000*(a['M_fit_GeV']-TH)
 for field,wt in [('sumw',z),('sumw2',z*z)]:assert np.allclose(np.histogram(mass,bins=h['edges'],weights=wt)[0],h['histograms']['sweight'][field],rtol=1e-8,atol=1e-7)
 assert np.isclose(sum(h['histograms']['sweight']['sumw']),z.sum(),rtol=1e-12)
 assert 'all_candidates' not in s['summary']
 report[name]={'source_unchanged':True,'companion_rows':len(z),'at_most_one_eligible_candidate':True,'random_choice_balance':True,'alignment_and_weight_product':True,'full_histogram_and_event_variance':True,'negative_selected_entries':int((a['sweight']<0).sum()),'selection_counts':s['selection_counts']}
models=load('models.json');xx=np.array(models['x']);e=load('experimental.json')
for m in models['models'].values():
 assert abs(np.trapezoid(m['pdf'],xx)-1)<1e-4
 assert abs(np.trapezoid(m['signal'],xx)-e['signal_fraction'])<1e-4
 assert np.max(np.abs(np.array(m['signal_weight'])+m['background_weight']-1))<1e-7
for z in cal['fits'].values():
 assert z['fit']['converged']
 assert np.allclose(z['prediction'],np.array(z['signal_prediction'])+z['other_prediction'],rtol=1e-12)
for sample in load('correlations.json').values():
 for view in sample.values():
  for stage in ['before','after']:
   assert np.isfinite(view[stage]['sumw']).all() and np.min(view[stage]['sumw2'])>=0
report['fixed_fractions_and_weight_closure']=True
report['resolution_calibration_4GeV_sample_and_threshold_verified']=True
(OUT/'artifact_validation.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
