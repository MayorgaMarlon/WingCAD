"""Compare saved grouped fields at fixed projected physical tip distances.

Linear interpolation only, without extrapolation or a prescribed tip law.
Upper-minus-lower strength cancels the arbitrary potential gauge.
"""
from pathlib import Path
import hashlib
import json
import sys
import tomllib
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
DISTANCES = np.array([.02, .03, .05, .075, .1])  # fraction of half-span
CHORDS = np.array([.25, .5, .75])


def interpolate(centers, values, chord, span):
    xc = (centers[:, 0]-abs(centers[:, 1]))/chord
    eta = 2*centers[:, 1]/span
    output = []
    for sign in (1, -1):
        selected = (eta > 0) & (centers[:, 2]*sign > 0)
        levels = np.unique(np.round(eta[selected], 11))
        rows = []
        for level in levels:
            ids = np.flatnonzero(selected & (abs(eta-level) < 1e-10))
            ids = ids[np.argsort(xc[ids])]
            assert np.all(np.diff(xc[ids]) > 0)
            assert xc[ids[0]] <= CHORDS.min() and xc[ids[-1]] >= CHORDS.max()
            rows.append(np.column_stack([np.interp(CHORDS, xc[ids], values[ids, k]) for k in range(values.shape[1])]))
        rows = np.array(rows)
        targets = 1-DISTANCES
        assert targets.min() >= levels.min() and targets.max() <= levels.max(), 'Extrapolation forbidden'
        output.append(np.array([[np.interp(targets, levels, rows[:, j, k]) for k in range(values.shape[1])]
                                for j in range(len(CHORDS))]).transpose(0, 2, 1))
    return np.array(output)


def run(name, out):
    base = ROOT/'exports/flowpanel/weber'
    folder = base/'parent_cross_20261101'/name
    rec = base/'parent_cross_final_20261101'/name
    audit = tomllib.loads((folder/'audit.toml').read_text()); source = Path(audit['source'])
    for f, h in audit['source_hashes'].items():
        assert hashlib.sha256((source/f).read_bytes()).hexdigest() == h
    cfg = tomllib.loads((source/'case.toml').read_text())
    read = lambda p, f: np.loadtxt(p/f, delimiter=',')
    centers = read(folder, 'centers.csv'); gamma = read(folder, 'gamma.csv')
    chord = cfg['sref_m2']/cfg['bref_m']; span = cfg['bref_m']
    cp = read(rec, 'quadratic_candidate_cp.csv')
    values = np.column_stack((gamma/(cfg['speed_mps']*chord), cp, centers[:, 2]))
    sampled = interpolate(centers, values, chord, span)
    # Actual sampler must reproduce affine projected-coordinate fields exactly.
    xc = (centers[:, 0]-abs(centers[:, 1]))/chord
    eta = 2*centers[:, 1]/span
    prescribed = interpolate(centers, (.7*xc-.3*eta+2)[:, None], chord, span)
    expected = .7*CHORDS[:, None]-.3*(1-DISTANCES)[None, :]+2
    np.testing.assert_allclose(prescribed[..., 0], np.broadcast_to(expected, prescribed[..., 0].shape), atol=1e-10, rtol=0)
    jump = sampled[0, :, :, 0]-sampled[1, :, :, 0]
    # Local log slopes diagnose an edge law, do not fit or impose one.
    slopes = np.diff(np.log(abs(jump)), axis=1)/np.diff(np.log(DISTANCES))[None, :]
    assert np.all(np.isfinite(slopes))
    rows = []
    for i, x in enumerate(CHORDS):
        for j, d in enumerate(DISTANCES):
            rows.append([x, d*span/2, jump[i, j], sampled[0, i, j, 1], sampled[1, i, j, 1],
                         sampled[0, i, j, 2], sampled[1, i, j, 2]])
    np.savetxt(out/(name+'.csv'), rows, delimiter=',', header='x_over_c,tip_distance_m,normalized_strength_jump,Cp_upper,Cp_lower,z_upper_m,z_lower_m', comments='')
    return dict(case=name, triangles=audit['triangles'], jump=jump.tolist(), local_exponent=slopes.tolist(),
                cp=sampled[..., 1].tolist(), z=sampled[..., 2].tolist(), span=span)


def main():
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=False)
    cases = [run(n, out) for n in ('c122_s36', 'c122_s54', 'c122_s81', 'c183_s81')]
    comparisons = []
    for a, b in zip(cases, cases[1:]):
        ja, jb = np.array(a['jump']), np.array(b['jump'])
        dc = np.array(b['cp'])-np.array(a['cp'])
        comparisons.append(dict(old=a['case'], new=b['case'],
                                jump_relative_RMS=float(np.linalg.norm(jb-ja)/np.linalg.norm(jb)),
                                jump_max_absolute_change=float(np.max(abs(jb-ja))),
                                Cp_RMS_change=float(np.sqrt(np.mean(dc**2))),
                                Cp_max_change=float(np.max(abs(dc))),
                                z_max_change_m=float(np.max(abs(np.array(b['z'])-np.array(a['z']))))))
    result = dict(scope='Fixed projected x,y positions; z follows each independently faceted surface. Linear interpolation of saved cell values, no extrapolation. Not a new solve or an exact continuous field.',
                  chord_positions=CHORDS.tolist(), tip_distances_m=(DISTANCES*cases[0]['span']/2).tolist(),
                  cases=cases, comparisons=comparisons)
    (out/'audit.json').write_text(json.dumps(result, indent=2))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), constrained_layout=True)
    for i, ax in enumerate(axes):
        for c in cases:
            ax.plot(DISTANCES*cases[0]['span']/2*1000, np.abs(c['jump'][i]), 'o-', label=c['case'])
        ax.set(xlabel='Distance from tip (mm)', ylabel='|upper - lower strength| / (U c)', title=f'x/c = {CHORDS[i]}')
        ax.grid(alpha=.3); ax.legend(fontsize=8)
    fig.savefig(out/'strength.png', dpi=160); plt.close(fig)
    (out/'report.html').write_text('<!doctype html><meta charset="utf-8"><title>Fixed tip distances</title><style>body{font:18px sans-serif;margin:35px}img{max-width:100%}</style><h1>Intensidades a distancias fijas de la punta</h1><p>'+result['scope']+'</p><p>El salto de intensidad elimina una constante de potencial común. Los exponentes locales son diagnósticos; no se impone una ley de raíz cuadrada.</p><img src="strength.png"><h2>Cambios entre mallas</h2><pre>'+json.dumps(comparisons, indent=2)+'</pre><h2>Exponentes locales</h2><pre>'+json.dumps({c['case']: c['local_exponent'] for c in cases}, indent=2)+'</pre>', encoding='utf-8')
    print(json.dumps(dict(comparisons=comparisons, exponents={c['case']: c['local_exponent'] for c in cases}), indent=2))


if __name__ == '__main__':
    main()
