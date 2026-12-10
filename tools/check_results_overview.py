"""Headless presentation checks: selected run, stale plots and missing fields."""
from pathlib import Path
import sys,tempfile,json,hashlib
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from core.results_overview import render_overview,PROJECT_TITLE

assert PROJECT_TITLE in render_overview(None)
with tempfile.TemporaryDirectory() as temp:
    p=Path(temp);(p/'results/plots').mkdir(parents=True)
    coeff=p/'results/coefficients.toml';coeff.write_text('CL = 0.123456\nCD_inviscid = 0.004\n')
    h=render_overview(p)
    assert '0.123456' in h and 'data:image' not in h and 'Trefftz' not in h
    coeff.write_text('CL = 0.654321\nCD_inviscid = 0.005\nCD_trefftz = 0.006\n')
    h=render_overview(p)
    assert '0.654321' in h and '0.123456' not in h and 'Trefftz' in h
    (p/'results/wing_C.vtk').write_text('fixture')
    plots=p/'results/plots';(plots/'pressure.png').write_bytes(b'fixture-image')
    meta=dict(run=str(p.resolve()),coefficients_sha256=hashlib.sha256(coeff.read_bytes()).hexdigest(),source_sha256=hashlib.sha256((p/'results/wing_C.vtk').read_bytes()).hexdigest())
    (plots/'manifest.json').write_text(json.dumps(meta))
    assert 'data:image/png;base64,' in render_overview(p)
    coeff.write_text('CL = 0.7\n')
    assert 'data:image' not in render_overview(p)
    assert 'convergence' not in h.lower() and 'preliminary' not in h.lower()
print('PASS: selected values, missing fields and stale plot rejection; no GUI.')
