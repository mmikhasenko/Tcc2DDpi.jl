"""Convert the stored X sample to a TTree compatible with Tcc branch conventions."""
import argparse
import json
from pathlib import Path

import numpy as np
import uproot

AXES = ('px', 'py', 'pz', 'E')


def columns(rows, names):
    out = {name: np.asarray(rows[:, i], dtype='int64' if name == 'event'
                           else 'bool' if name == 'fit_ok' else 'float64')
           for i, name in enumerate(names)}
    def vector(prefix):
        return np.column_stack([out[f'{prefix}_{axis}'] for axis in AXES])
    def mass(v):
        return np.sqrt(np.maximum(0, v[:, 3]**2 - np.sum(v[:, :3]**2, axis=1)))
    pion = vector('pi0_true')
    out['s12'], out['s13'] = out['s_D1pi'], out['s_D2pi']
    parent = vector('D1_true') + vector('D2_true') + pion
    for i, axis in enumerate(AXES):
        out[f'bach_true_{axis}'] = pion[:, i]
        out[f'parent_true_{axis}'] = parent[:, i]
    for number in (1, 2):
        out[f'D{number}pi_M_true'] = np.sqrt(out[f's_D{number}pi'])
        fitted = vector(f'D{number}_fit')
        out[f'D{number}_pt'] = np.hypot(fitted[:, 0], fitted[:, 1])
    for state in ('true', 'raw', 'fit'):
        a, b = vector(f'D1_{state}'), vector(f'D2_{state}')
        ma, mb, m = mass(a), mass(b), mass(a+b)
        out[f'DD_M_{state}'] = m
        out[f'DD_k_{state}'] = np.sqrt(np.maximum(0,
            (m*m-(ma+mb)**2)*(m*m-(ma-mb)**2))) / (2*m)
        for number, dm in ((1, ma), (2, mb)):
            out[f'D{number}_M_{state}'] = dm
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = Path(__file__).resolve().parents[2] / 'results/chic1_3872/fixed_3872'
    parser.add_argument('sample', nargs='?', type=Path, default=default)
    args = parser.parse_args()
    stem = args.sample.with_suffix('') if args.sample.suffix in ('.bin', '.json') else args.sample
    output = Path(str(stem)+'.root')
    meta = json.loads(Path(str(stem)+'.json').read_text())
    names = meta['branches']
    binary = Path(str(stem)+'.bin')
    if meta['format'] != 'row-major little-endian float64':
        raise ValueError('Unsupported native format')
    if binary.stat().st_size != meta['events']*len(names)*8:
        raise ValueError('Native file size does not match metadata')
    rows = np.memmap(binary, dtype='<f8', mode='r', shape=(meta['events'], len(names)))
    types = {name: value.dtype for name, value in columns(rows[:1], names).items()}
    metadata = dict(meta)
    metadata['native_branches'] = names
    metadata['branches'] = list(types)
    metadata['root_export'] = {
        'tree': 'DecayTree', 'units': 'GeV (including DD_k); invariants in GeV^2',
        'aliases': {'s12': 's_D1pi', 's13': 's_D2pi', 'bach_true_*': 'pi0_true_*'},
        'derived': 'parent truth four-vector, D masses and fitted pT, truth Dpi masses, DD mass and rest-frame momentum',
        'omitted': 'Individual charged tracks, covariance, selection flags, and reconstructed pi0 are not stored in the native sample. M_raw/M_fit are not supplied: DD_M_raw/DD_M_fit are feeddown masses, not reconstructed X masses.',
    }
    # create refuses to overwrite an existing ROOT file.
    with uproot.create(output) as root:
        tree = root.mktree('DecayTree', types,
            title='X(3872) fast simulation; GeV; weighted events; fixed parent mass 3.872 GeV')
        for start in range(0, len(rows), 25000):
            batch = columns(rows[start:start+25000], names)
            if not all(np.isfinite(v).all() for v in batch.values()):
                raise ValueError('Nonfinite values in export')
            tree.extend(batch)
        root['metadata'] = json.dumps(metadata)
    # Independently reopen and compare every stored and derived value, event by event.
    with uproot.open(output) as root:
        tree = root['DecayTree']
        assert tree.classname == 'TTree' and tree.num_entries == len(rows)
        assert list(tree.keys()) == list(types)
        assert json.loads(str(root['metadata'])) == metadata
        for start in range(0, len(rows), 25000):
            expected = columns(rows[start:start+25000], names)
            actual = tree.arrays(entry_start=start, entry_stop=start+25000, library='np')
            for name in types:
                np.testing.assert_array_equal(actual[name], expected[name])
            assert (actual['weight'] >= 0).all()
        assert tree.typenames()['event'] == 'int64_t'
        assert tree.typenames()['fit_ok'] == 'bool'
    print(f'{output}: verified {len(rows)} events, {len(types)} branches, all values match')


if __name__ == '__main__':
    main()
