"""Optional CERNBox ROOT analysis: full Tcc -> D0 D0 pi feeddown to k(D0,D0).
Requires numpy, uproot, matplotlib; independent of the native Julia workflow.
"""
import argparse
import json
import os
from pathlib import Path

os.environ.setdefault('MPLCONFIGDIR', '/tmp/tcc-dd-matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import uproot

THRESHOLD = 3.8750858
MD = 1.86483
MPI = 0.13957039


def momentum(a, state):
    p = [np.column_stack([a[f'D{i}_{state}_{c}'] for c in ('E', 'px', 'py', 'pz')]) for i in (1, 2)]
    mass2 = lambda v: v[:, 0]**2 - np.sum(v[:, 1:]**2, axis=1)
    s = mass2(p[0] + p[1])
    m1, m2 = (np.sqrt(mass2(v)) for v in p)
    rad = (s-(m1+m2)**2)*(s-(m1-m2)**2)
    assert np.min(rad) > -1e-8, 'Unphysical DD invariant mass'
    k = 1000*np.sqrt(np.maximum(rad, 0))/(2*np.sqrt(s))
    # Independent Lorentz boost of D1 into the DD rest frame.
    pair = p[0]+p[1]
    beta = pair[:, 1:]/pair[:, :1]
    b2 = np.sum(beta**2, axis=1)
    gamma = pair[:, 0]/np.sqrt(s)
    bp = np.sum(beta*p[0][:, 1:], axis=1)
    factor = gamma**2/(gamma+1)*bp-gamma*p[0][:, 0]
    boosted = p[0][:, 1:]+factor[:, None]*beta
    discrepancy = np.max(np.abs(k-1000*np.linalg.norm(boosted, axis=1)))
    assert discrepancy < 0.001, discrepancy
    return k, s, float(discrepancy)


def read_sample(path):
    with uproot.open(path) as f:
        meta = json.loads(str(f['metadata']))
        names = ['event', 'weight', 'M_true', 's12', 's13', 'fit_ok'] + [f'D{i}_{state}_{c}' for i in (1, 2) for state in ('true', 'fit') for c in ('E', 'px', 'py', 'pz')]
        a = f['DecayTree'].arrays(names, library='np')
    assert all(np.isfinite(v).all() for v in a.values())
    assert np.all(a['weight'] >= 0) and np.sum(a['weight']) > 0
    kt, s, dt = momentum(a, 'true')
    kr, _, dr = momentum(a, 'fit')
    # Three-body invariant identity checks the daughter pairing and units.
    invariant_error = float(np.max(np.abs(s-(a['M_true']**2+2*MD**2+MPI**2-a['s12']-a['s13']))))
    assert invariant_error < 1e-7, invariant_error
    w = a['weight']
    report = dict(input=str(path.resolve()), events=len(w), selected_events=len(w),
                  selection='Entire stored signal; no acceptance, Dpi, parent-threshold or other selection',
                  interpretation='Tcc -> D0 D0 pi; bachelor pion omitted from the pair',
                  definition='k = sqrt((sDD-(m1+m2)^2)*(sDD-(m1-m2)^2))/(2*sqrt(sDD)); DD rest frame',
                  units='MeV/c', config=meta['config'], sum_weights=float(w.sum()),
                  effective_events=float(w.sum()**2/np.sum(w*w)), fit_failures=int(np.sum(~a['fit_ok'].astype(bool))),
                  generated_mass_cutoff_GeV=THRESHOLD+meta['config']['e_max']/1000,
                  below_threshold_weight_fraction=float(w[a['M_true'] < THRESHOLD].sum()/w.sum()),
                  truth_k_range_MeV=[float(kt.min()), float(kt.max())],
                  reconstructed_k_range_MeV=[float(kr.min()), float(kr.max())],
                  boost_check_max_difference_MeV=max(dt, dr), dalitz_identity_max_error_GeV2=invariant_error)
    return a, kt, kr, report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir', type=Path, default=Path.home()/'cernbox/tmp')
    parser.add_argument('--output-dir', type=Path, default=Path(__file__).resolve().parents[2]/'plots/simulation/dd_feeddown')
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    samples = [(name, *read_sample(args.input_dir/(name+'.root'))) for name in ('nominal', 'nominal_m4')]
    width = 2.0
    edges = np.arange(0, np.ceil(max(max(kt.max(), kr.max()) for _, _, kt, kr, _ in samples)/width)*width+2*width, width)
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout='constrained')
    titles = ['Nominal: ΔM(gen) ≤ 4 MeV', 'Extended: M(gen) ≤ 4 GeV']
    reports = {}
    for row, (name, a, kt, kr, report) in enumerate(samples):
        w = a['weight']
        below = a['M_true'] < THRESHOLD
        curves = {}
        for key, values, mask in [('truth', kt, np.ones(len(w), dtype=bool)), ('reconstructed', kr, np.ones(len(w), dtype=bool)), ('reco_below_threshold', kr, below), ('reco_above_threshold', kr, ~below)]:
            h = np.histogram(values[mask], bins=edges, weights=w[mask])[0]
            h2 = np.histogram(values[mask], bins=edges, weights=w[mask]**2)[0]
            assert np.isclose(h.sum(), w[mask].sum(), rtol=1e-10)
            curves[key] = dict(sumw=h.tolist(), sumw2=h2.tolist())
        assert np.allclose(np.array(curves['reconstructed']['sumw']), np.array(curves['reco_below_threshold']['sumw'])+np.array(curves['reco_above_threshold']['sumw']), atol=1e-7)
        report.update(bin_edges_MeV=edges.tolist(), histograms=curves, plot_normalization='Unit area per sample; components use total sample weight')
        reports[name] = report
        np.savez_compressed(args.output_dir/(name+'_dd_feeddown.npz'), event=a['event'], weight=w, k_true_MeV=kt, k_fit_MeV=kr, M_true_GeV=a['M_true'])
        for col, ax in enumerate(axes[row]):
            for key, label, color, ls in [('reconstructed', 'Full signal, reconstructed', '#2166ac', '-'), ('truth', 'Full signal, truth', '#111111', '--'), ('reco_below_threshold', 'Reco: generated below DD* threshold', '#d98c10', '-'), ('reco_above_threshold', 'Reco: generated above DD* threshold', '#7b3294', '-')]:
                density = np.array(curves[key]['sumw'])/w.sum()/width
                if col:
                    density = np.where(density > 0, density, np.nan)
                ax.stairs(density, edges, label=label, color=color, linestyle=ls, linewidth=1.5)
            ax.set(title=titles[row], xlabel=r'$k(D^0D^0)$ in the $D^0D^0$ rest frame [MeV/c]', ylabel=r'Normalized density [(MeV/c)$^{-1}$]')
            ax.grid(alpha=.18)
            ax.set_xlim(0, edges[-1] if col else 160)
            if col:
                ax.set_yscale('log')
                ax.set_ylim(1e-8, .06)
            else:
                ax.set_ylim(bottom=0)
            if row == 0:
                ax.legend(fontsize=8)
    fig.suptitle(r'$T_{cc}^+\to D^0D^0\pi^+$ feeddown — entire weighted signal, no selection', fontsize=15)
    for ext in ('png', 'pdf'):
        fig.savefig(args.output_dir/('dd_feeddown.'+ext), dpi=180)
    (args.output_dir/'dd_feeddown.json').write_text(json.dumps(reports, indent=2)+'\n')
    for name, report in reports.items():
        print(name, json.dumps({k: v for k, v in report.items() if k not in ('histograms', 'config', 'bin_edges_MeV')}), flush=True)


if __name__ == '__main__':
    main()
