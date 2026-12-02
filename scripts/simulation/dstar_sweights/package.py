"""Archive the analysis and small results; original samples and ROOT companions stay separate."""
from pathlib import Path
import tarfile
BASE=Path(__file__).resolve().parent;ROOT=BASE.parents[2];OUT=ROOT/'results/simulation/dstar_sweights'
archive=OUT/'source_and_results.tar.gz'
files=list(BASE.rglob('*'))+[p for p in OUT.iterdir() if p.suffix in ['.json','.csv','.pdf','.png','.tex','.log'] and p.name not in ['report.log','package.log']]
files=sorted(p for p in files if p.is_file() and '__pycache__' not in p.parts)
with tarfile.open(archive,'w:gz') as f:
 for p in files:f.add(p,arcname=str(p.relative_to(ROOT)),recursive=False)
with tarfile.open(archive) as f:
 names=f.getnames()
 assert 'scripts/simulation/dstar_sweights/Manifest.toml' in names
 assert 'results/simulation/dstar_sweights/report.pdf' in names
 assert 'scripts/simulation/dstar_sweights/vendor/SPlot/src/SPlot.jl' in names
 assert all(not n.startswith('/') and '..' not in Path(n).parts for n in names)
print(archive,len(names),'files',archive.stat().st_size,'bytes')
