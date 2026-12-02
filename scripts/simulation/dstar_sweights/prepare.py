"""Image digitization and lossless ROOT-to-Julia bridge; no event simulation."""
import json, shutil, hashlib, argparse, tomllib
from pathlib import Path
import numpy as np
import uproot
from PIL import Image
BASE=Path(__file__).resolve().parent
OUT=BASE.parents[2]/'results/simulation/dstar_sweights'
OUT.mkdir(parents=True,exist_ok=True)
CFG=tomllib.loads((BASE/'config.toml').read_text())
p=argparse.ArgumentParser(); p.add_argument('--image',type=Path,default=BASE/'experimental.png'); p.add_argument('--digitize-only',action='store_true'); p.add_argument('--input-dir',type=Path,default=Path.home()/'cernbox/tmp'); args=p.parse_args()
if args.image.resolve()!= (BASE/'experimental.png').resolve(): shutil.copy2(args.image,BASE/'experimental.png')
a=np.array(Image.open(BASE/'experimental.png').convert('RGB')).astype(float)
yy,xx=np.indices(a.shape[:2]); r,g,b=a.transpose(2,0,1)
# Tick calibration from supplied image. No information outside the displayed interval is inferred.
x0,x1,y0,y3000=173.,734.,535.,64.
region=(xx>177)&(xx<730)&(yy>35)&(yy<534)&~((xx>552)&(yy<285))
masks={'blue':(b>180)&(r<110)&(g<110),'yellow':(r>180)&(g>130)&(b<100),'green':(g>160)&(r<110)&(b<110),'red':(r>180)&(g<110)&(b<110)}
xmin,xmax=CFG['fit_range_MeV']; bin_width=CFG['fit_bin_width_MeV']
assert 140<=xmin<xmax<=150, 'Requested fit interval extends outside the supplied image'
xgrid=np.arange(xmin+bin_width/2,xmax,bin_width)
cols=[]; points={}
for name,mask in masks.items():
    mask &= region
    xp=[]; yp=[]
    for px in range(178,730):
        ys=np.where(mask[:,px])[0]
        if len(ys): xp.append(140+(px-x0)*10/(x1-x0)); yp.append((y0-np.median(ys))*3000/(y0-y3000))
    points[name]=[xp,yp]
    cols.append(np.interp(xgrid,xp,yp))
# Black envelope is a data/total-fit ridge proxy: markers and curve are inseparable at this resolution.
black=region&(r<70)&(g<70)&(b<70)&(yy>50)
xp=[];yp=[]
for px in range(195,730):
    ys=np.where(black[:,px])[0]
    # Exclude labels and ticks; follow the already extracted sum of colored curves.
    expected=sum(np.interp(140+(px-x0)*10/(x1-x0),*points[n]) for n in masks)
    target=y0-expected*(y0-y3000)/3000
    ys=ys[np.abs(ys-target)<45]
    if len(ys): xp.append(140+(px-x0)*10/(x1-x0)); yp.append((y0-np.median(ys))*3000/(y0-y3000))
cols.append(np.interp(xgrid,xp,yp))
np.savetxt(OUT/'digitized.csv',np.column_stack([xgrid,*cols]),delimiter=',',header='x_MeV,blue,yellow,green,red,black_ridge_proxy',comments='')
(OUT/'digitization.json').write_text(json.dumps(dict(pixel_calibration=dict(x140=x0,x150=x1,y0=y0,y3000=y3000),bin_width_MeV=bin_width,fit_range_MeV=[xmin,xmax],image_sha256=hashlib.sha256((BASE/'experimental.png').read_bytes()).hexdigest(),component_pixels=points,warning='Interpolated colored dash centers; black ridge is not independent data or recoverable Poisson bin counts. Endpoint extrapolation uses nearest visible pixel. Peak errors from original data cannot be recovered.'),indent=2))
if args.digitize_only: raise SystemExit(0)
for name in CFG['samples']:
    path=args.input_dir/(name+'.root')
    with uproot.open(path) as f:
        names=['event','weight','M_true','M_fit','M_raw']+[f'D{i}_{s}_{c}' for i in [1,2] for s in ['raw','fit'] for c in ['E','px','py','pz']]+[f'bach_raw_{c}' for c in ['E','px','py','pz']]+[f'D{i}pi_M_true' for i in [1,2]]
        d=f['DecayTree'].arrays(names,library='np'); meta=str(f['metadata'])
    def four(stem): return np.column_stack([d[stem+'_'+c] for c in ['E','px','py','pz']])
    def mass(v): return np.sqrt(v[:,0]**2-np.sum(v[:,1:]**2,axis=1))
    bach=four('bach_raw'); arrays=[d[k] for k in ['event','weight','M_true','M_fit','M_raw']]
    for s in ['raw','fit']:
        for i in [1,2]:
            v=four(f'D{i}_{s}'); arrays.append(1000*(mass(v+bach)-mass(v)))
    arrays += [1000*(d[f'D{i}pi_M_true']-CFG['D0_mass_GeV']) for i in [1,2]]
    matrix=np.column_stack(arrays).astype('<f8'); assert np.isfinite(matrix).all()
    matrix.T.tofile(OUT/(name+'.bin')) # row-major transposed = Julia column-major N x 11
    (OUT/(name+'_input.json')).write_text(json.dumps(dict(path=str(path),events=len(matrix),columns=['event','weight','M_true_GeV','M_fit_GeV','M_raw_GeV','x1_raw_MeV','x2_raw_MeV','x1_fit_MeV','x2_fit_MeV','x1_true_MeV','x2_true_MeV'],source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),metadata=json.loads(meta)),indent=2))
    print(name,matrix.shape,flush=True)
