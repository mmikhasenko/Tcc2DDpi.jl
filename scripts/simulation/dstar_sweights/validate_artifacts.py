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
# Independent reconstruction of the new projection and conditional choice variance.
import math
study=load('candidate_choice.json');low=load('low_mass_projection.json')
d=np.fromfile(OUT/'nominal_m4.bin',dtype='<f8').reshape((-1,11),order='F')
x=d[:,5:7];valid=(x>=lo)&(x<=hi);count=valid.sum(axis=1);base=d[:,1]
lowmask=d[:,2]<=TH+cfg['calibration_offset_MeV']/1000
ed=np.array(low['edges']);nb=len(ed)-1
bins=np.minimum(np.searchsorted(ed,x,side='right')-1,nb-1)
w=np.divide(base,count,out=np.zeros_like(base),where=count>0)
h=np.zeros(nb);v=np.zeros(nb)
for j in range(2):
 mask=lowmask&valid[:,j]
 h+=np.bincount(bins[mask,j],weights=w[mask],minlength=nb)
 v+=np.bincount(bins[mask,j],weights=w[mask]**2,minlength=nb)
same=lowmask&valid.all(axis=1)&(bins[:,0]==bins[:,1])
v+=np.bincount(bins[same,0],weights=2*w[same]**2,minlength=nb)
assert np.allclose(h,low['sumw'],rtol=1e-10,atol=1e-7)
assert np.allclose(v,low['sumw2'],rtol=1e-10,atol=1e-7)
f=cal['fits'][cal['provenance']['selected_key']]['fit'];mu,sigma=f['mu'],f['sigma']
norm=.5*(math.erf((hi-mu)/sigma/math.sqrt(2))-math.erf((lo-mu)/sigma/math.sqrt(2)))
signal=np.exp(-.5*((x-mu)/sigma)**2)/(sigma*math.sqrt(2*math.pi)*norm)
bg=(1+e['background_slope']*(x-(lo+hi)/2)/((hi-lo)/2))/(hi-lo)
inv=np.linalg.inv(np.array(load('validation.json')['updated']['information']))
# Evaluate only eligible pairings; the finite-range PDFs are not extrapolated.
pair=np.zeros_like(x);mix=e['signal_fraction']*signal+(1-e['signal_fraction'])*bg
pair[valid]=((inv[0,0]*signal+inv[0,1]*bg)[valid]/mix[valid])
pair*=base[:,None]
mean=np.divide(pair.sum(axis=1),count,out=np.zeros_like(base),where=count>0)
variance=np.where(count==2,(pair[:,0]-pair[:,1])**2/4,0)
for state,col in [('reconstructed',3),('true',2)]:
 z=study['spectra'][state];mass=1000*(d[:,col]-TH)
 for key,weights in [('mean',mean),('seed_variance',variance)]:
  actual=np.histogram(mass,bins=z['edges'],weights=weights)[0]
  assert np.allclose(actual,z[key],rtol=1e-7,atol=1e-6)
below=d[:,2]<TH
assert np.isclose(mean[below].sum(),study['below_mean'],rtol=1e-12)
assert np.isclose(np.sqrt(variance[below].sum()),study['below_seed_sigma'],rtol=1e-12)
report['pairing_average_event_grouped_variance']=True
report['analytic_candidate_choice_propagation']=True

(OUT/'artifact_validation.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
