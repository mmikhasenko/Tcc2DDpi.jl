"""Readable report for the single-candidate Gaussian-plus-linear procedure."""
import json,shutil,subprocess
from pathlib import Path
BASE=Path(__file__).resolve().parent;OUT=BASE.parents[2]/'results/simulation/dstar_sweights'
load=lambda n:json.loads((OUT/n).read_text())
r=load('results.json');e=load('experimental.json');c=load('calibration.json');v=load('validation.json');fit=c['fits'][c['provenance']['selected_key']]['fit']
def rows(items):return '\n'.join(' & '.join(map(str,row))+r' \\' for row in items)
ct=[];yt=[]
for name,title in [('nominal','4 MeV cutoff'),('nominal_m4','4 GeV cutoff')]:
 s=r[name];counts=s['selection_counts'];ct.append([title,*[f'{counts[k]:,}' for k in ['none','one','two']]])
 z=s['summary'];yt.append([title,*[f"{z[k]['below']:,.0f}" for k in ['original_event','window','sweight']],f"{z['sweight']['below']/z['original_event']['below']:.3f}"])
choice=load('candidate_choice.json')
text=(BASE/'report.tex.in').read_text()
values={'FS':f"{e['signal_fraction']:.4f}",'FB':f"{e['background_fraction']:.4f}",'SB':f"{e['signal_background_ratio']:.2f}",'EMU':f"{e['mu']:.3f}",'ESIG':f"{e['sigma']:.3f}",'MU':f"{fit['mu']:.4f}",'SIG':f"{fit['sigma']:.4f}",'SIGCHECK':f"{c['fits']['nominal_m4_raw_0.5']['fit']['sigma']:.4f}",'CHI':f"{fit['chi2_diagonal']:.1f}",'RMS':f"{v['toy']['event_vs_expected_rms']:.5f}",'COUNTS':rows(ct),'YIELDS':rows(yt),'WINDOW':f"{r['nominal']['window_halfwidth_MeV']:.3f}",'ERROR':f"{r['nominal']['summary']['sweight']['below_mc_error']:,.0f}",'THCHECK':f"{100*(r['nominal']['checks']['threshold_0.5']['below_relative_to_nominal']-1):+.2f}",'FITCHECK':f"{100*(r['nominal']['checks']['constrained']['below_relative_to_nominal']-1):+.2f}"}
values.update({'CHOICEMEAN':f"{choice['below_mean']:,.1f}", 'CHOICESIG':f"{choice['below_seed_sigma']:,.1f}", 'CHOICEPCT':f"{100*choice['below_seed_sigma']/choice['below_mean']:.3f}", 'CHOICEREPS':str(choice['validation']['repetitions']), 'CHOICEEMP':f"{choice['validation']['below_empirical_sigma']:,.1f}"})
for key,value in values.items():text=text.replace('@@'+key+'@@',value)
assert '@@' not in text
(OUT/'report.tex').write_text(text)
exe=shutil.which('xelatex') or '/Library/TeX/texbin/xelatex'
for _ in range(2):
 z=subprocess.run([exe,'-interaction=nonstopmode','-halt-on-error','report.tex'],cwd=OUT,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True);(OUT/'report_build.log').write_text(z.stdout)
 if z.returncode:raise RuntimeError(z.stdout[-4000:])
print('Built',OUT/'report.pdf')
