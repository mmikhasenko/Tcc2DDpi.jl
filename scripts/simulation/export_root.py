"""Export the Julia row stream as an actual ROOT TTree, then independently reopen it."""
import json,sys,pathlib,numpy as np,uproot
p=pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else pathlib.Path(__file__).resolve().parents[2]/'results/simulation/nominal'
if pathlib.Path(str(p)+'.root').exists():
    raise FileExistsError('ROOT output already exists; choose another sample name')
meta=json.loads(pathlib.Path(str(p)+'.json').read_text()); names=meta['branches']
a=np.memmap(pathlib.Path(str(p)+'.bin'),dtype='<f8',mode='r',shape=(meta['events'],len(names)))
types={n: ('int64' if n=='event' else 'bool' if n.startswith('pass_') or n=='fit_ok' else 'float64') for n in names}
with uproot.recreate(pathlib.Path(str(p)+'.root')) as f:
    tree=f.mktree('DecayTree',types,title='Tcc fast simulation; GeV, radians; weighted preselection events')
    for start in range(0,len(a),25000):
        tree.extend({n:np.asarray(a[start:start+25000,i],dtype=types[n]) for i,n in enumerate(names)})
    f['metadata']=json.dumps(meta)
with uproot.open(pathlib.Path(str(p)+'.root')) as f:
    t=f['DecayTree']; assert t.classname=='TTree' and t.num_entries==len(a)
    assert set(t.keys())==set(names)
    for batch in t.iterate(step_size=25000,library='np'):
        assert all(np.isfinite(v).all() for v in batch.values())
        assert (batch['weight']>=0).all()
    print(pathlib.Path(str(p)+'.root'),t.classname,t.num_entries,len(t.keys()),'branches; verified')
