"""Plot both D0-pion combinations in full CERNBox signal, near the D* peak."""
import argparse
import json
from pathlib import Path
from dd_feeddown import np, plt, uproot, MD, THRESHOLD


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input-dir', type=Path, default=Path.home()/'cernbox/tmp')
    p.add_argument('--output-dir', type=Path, default=Path(__file__).resolve().parents[2]/'plots/simulation/dpi_mass_difference')
    args = p.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    center = 1000*(2.0102558-MD)
    edges = np.linspace(center-10, center+10, 201)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), layout='constrained')
    split_fig, split_axes = plt.subplots(1, 2, figsize=(12, 4.8), layout='constrained')
    reports = {}
    for ax, name, title in zip(axes, ['nominal', 'nominal_m4'], ['Nominal: ΔM(gen) ≤ 4 MeV', 'Extended: M(gen) ≤ 4 GeV']):
        path = args.input_dir/(name+'.root')
        names = ['weight', 'M_true']+[f'D{i}_{state}_{c}' for i in (1, 2) for state in ('raw', 'fit') for c in ('E', 'px', 'py', 'pz')]+[f'bach_raw_{c}' for c in ('E', 'px', 'py', 'pz')]+[f'D{i}pi_M_{state}' for i in (1, 2) for state in ('true', 'fit')]+[f'D{i}_M_{state}' for i in (1, 2) for state in ('raw', 'fit')]
        with uproot.open(path) as f:
            a = f['DecayTree'].arrays(names, library='np')
            meta = json.loads(str(f['metadata']))
        assert all(np.isfinite(v).all() for v in a.values())
        w = a['weight']
        assert np.all(w >= 0)
        four = lambda stem: np.column_stack([a[stem+'_'+c] for c in ('E', 'px', 'py', 'pz')])
        def mass(v):
            s = v[:, 0]**2-np.sum(v[:, 1:]**2, axis=1)
            assert np.all(s > 0)
            return np.sqrt(s)
        bach = four('bach_raw')
        values = {s: [] for s in ('true', 'raw', 'fit')}
        for i in (1, 2):
            values['true'].append(1000*(a[f'D{i}pi_M_true']-MD))
            for state in ('raw', 'fit'):
                d = four(f'D{i}_{state}')
                dm = mass(d)
                dpi = mass(d+bach)
                assert np.max(np.abs(dm-a[f'D{i}_M_{state}'])) < 1e-7
                if state == 'fit':
                    assert np.max(np.abs(dpi-a[f'D{i}pi_M_fit'])) < 1e-7
                values[state].append(1000*(dpi-dm))
        report = dict(input=str(path.resolve()), events=len(w), combinations=2*len(w), config=meta['config'], selection='All signal events, both D0 + bachelor-pion combinations; no selection', center_MeV=center, bin_edges_MeV=edges.tolist(), normalization='Weighted combinations / total event weight / MeV; full-range integral is two', histograms={})
        for state, label, color, ls in [('true', 'Truth', '#222222', '--'), ('raw', 'Reconstructed Kππ − Kπ (unconstrained)', '#2166ac', '-'), ('fit', 'D⁰ mass-constrained reconstruction', '#d98c10', '-')]:
            h = np.array([np.histogram(v, bins=edges, weights=w)[0] for v in values[state]]).sum(axis=0)
            # Event-level sumw2 includes covariance when both combinations share a bin.
            bins = [np.searchsorted(edges, v, side='right')-1 for v in values[state]]
            for b, v in zip(bins, values[state]):
                b[v == edges[-1]] = len(edges)-2
            h2 = np.zeros(len(edges)-1)
            for b in bins:
                valid = (b >= 0)&(b < len(h2))
                np.add.at(h2, b[valid], w[valid]**2)
            same = (bins[0] == bins[1])&(bins[0] >= 0)&(bins[0] < len(h2))
            np.add.at(h2, bins[0][same], 2*w[same]**2)
            inside = sum(w[(v >= edges[0])&(v <= edges[-1])].sum() for v in values[state])
            assert np.isclose(h.sum(), inside, rtol=1e-10)
            report['histograms'][state] = dict(sumw=h.tolist(), event_sumw2=h2.tolist(), weighted_fraction_in_window=float(inside/(2*w.sum())))
            ax.stairs(h/w.sum()/np.diff(edges), edges, label=label, color=color, linestyle=ls, linewidth=1.6)
        below = a['M_true'] < THRESHOLD
        above = a['M_true'] > THRESHOLD
        assert np.all(below | above), 'An event exactly at threshold needs its own category'
        report['split_threshold_GeV'] = THRESHOLD
        report['split_variable'] = 'Generated parent M_true'
        report['below_threshold_weight_fraction'] = float(w[below].sum()/w.sum())
        report['split_histograms'] = {}
        split_ax = split_axes[len(reports)]
        for state in ('true', 'raw', 'fit'):
            split_h = []
            report['split_histograms'][state] = {}
            for category, mask in [('below', below), ('above', above)]:
                h = sum(np.histogram(v[mask], bins=edges, weights=w[mask])[0] for v in values[state])
                bins = [np.searchsorted(edges, v, side='right')-1 for v in values[state]]
                h2 = np.zeros(len(edges)-1)
                for b, v in zip(bins, values[state]):
                    b[v == edges[-1]] = len(edges)-2
                    valid = mask & (b >= 0) & (b < len(h2))
                    np.add.at(h2, b[valid], w[valid]**2)
                same = mask & (bins[0] == bins[1]) & (bins[0] >= 0) & (bins[0] < len(h2))
                np.add.at(h2, bins[0][same], 2*w[same]**2)
                report['split_histograms'][state][category] = dict(sumw=h.tolist(), event_sumw2=h2.tolist())
                split_h.append(h)
                if state == 'raw':
                    label = 'Generated M < DD*' if category == 'below' else 'Generated M > DD*'
                    color = '#d98c10' if category == 'below' else '#7b3294'
                    split_ax.stairs(h/w.sum()/np.diff(edges), edges, label=label, color=color, linewidth=1.8)
            assert np.allclose(sum(split_h), report['histograms'][state]['sumw'], atol=1e-7)
        for state, label, color, ls in [('raw', 'Full signal, reconstructed', '#2166ac', '-'), ('true', 'Full signal, truth', '#222222', '--')]:
            split_ax.stairs(np.array(report['histograms'][state]['sumw'])/w.sum()/np.diff(edges), edges, label=label, color=color, linestyle=ls, linewidth=1.5)
        split_ax.axvline(center, color='#9C2148', linestyle=':', linewidth=1.2)
        split_ax.set(xlim=(edges[0], edges[-1]), ylim=(0, None), title=title,
                     xlabel=r'$m(K^-\pi^+\pi^+) - m(K^-\pi^+)$ [MeV/$c^2$]',
                     ylabel=r'Weighted combinations / event / (MeV/$c^2$)')
        split_ax.grid(alpha=.18)
        split_ax.legend(fontsize=8, loc='upper left')
        split_ax.set_ylim(0, split_ax.get_ylim()[1]*1.18)
        ax.axvline(center, color='#9C2148', linestyle=':', linewidth=1.4, label=f'D*⁺ − D⁰ = {center:.3f} MeV')
        ax.set(xlim=(edges[0], edges[-1]), ylim=(0, None), title=title, xlabel=r'$m(K^-\pi^+\pi^+) - m(K^-\pi^+)$ [MeV/$c^2$]', ylabel=r'Weighted combinations / event / (MeV/$c^2$)')
        ax.grid(alpha=.18)
        ax.legend(fontsize=7, loc='upper left')
        ax.set_ylim(0, ax.get_ylim()[1]*1.18)
        reports[name] = report
        print(name, len(w), 'events; mass and histogram checks passed', flush=True)
    fig.suptitle(r'$T_{cc}^+\to D^0D^0\pi^+$: both $D^0\pi^+$ combinations, entire signal', fontsize=14)
    split_fig.suptitle(r'Entire signal: both $D^0\pi^+$ pairs; split at generated $M= m(D^0)+m(D^{*+})$', fontsize=14)
    for ext in ('png', 'pdf'):
        split_fig.savefig(args.output_dir/('dpi_mass_difference_split.'+ext), dpi=180)
        fig.savefig(args.output_dir/('dpi_mass_difference.'+ext), dpi=180)
    (args.output_dir/'dpi_mass_difference.json').write_text(json.dumps(reports, indent=2)+'\n')


if __name__ == '__main__':
    main()
