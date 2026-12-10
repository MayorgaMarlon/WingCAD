"""Reconstruct and publish a fresh grouped run; no Qt/VTK initialization."""
from pathlib import Path
import sys
import runpy
import tomllib

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from core.flowpanel_workflow import read_case, is_parent_case
from analysis.flowpanel.sweptwing.reconstruct_parent_surface import reconstruct


def package(run):
    run = Path(run).resolve()
    config = read_case(run)
    if not is_parent_case(config):
        raise ValueError('Not a supported grouped-panel run.')
    solved = run/'parent_solution'
    audit = tomllib.loads((solved/'audit.toml').read_text())
    if not audit.get('complete') or Path(audit['source']).resolve() != run:
        raise ValueError('Incomplete or mismatched grouped solve.')
    command = [sys.executable, str(ROOT/'analysis/flowpanel/sweptwing/export_parent_view.py'),
               solved.name, '--solved-base', str(run), '--runnable']
    if 'quadratic' in config['pressure_reconstruction']:
        print('Reconstructing quadratic surface velocity and pressure...', flush=True)
        output = run/'reconstruction'/solved.name
        output.mkdir(parents=True, exist_ok=False)
        reconstruct(solved, output)
        command += ['--reconstruction-base', str(output.parent)]
    previous = sys.argv
    try:
        sys.argv = command[1:]
        runpy.run_path(command[1], run_name='__main__')
    finally:
        sys.argv = previous
    print('Results ready: '+str(solved/'wingcad_view'), flush=True)


if __name__ == '__main__':
    package(Path(sys.argv[1]))
