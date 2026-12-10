"""Controlled geometry-only substitution on native tutorial node stations.

Diagnostic only: deliberately uses reference stations, not an independent mesh.
No Qt or VTK runtime is initialized.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import tomllib
import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from app.application import AeroApplication
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields
from OCP.BRepAlgoAPI import BRepAlgoAPI_Section
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_EDGE
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pln, gp_Pnt, gp_Dir


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--level', choices=['coarse', 'medium', 'fine'], default='coarse')
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    source = ROOT/'exports/flowpanel/weber/official_refinement'/args.level
    project = ROOT/'examples/08_weber_swept_wing.wingcad'
    app = AeroApplication()
    app.abrir_proyecto(project)
    cut = BRepAlgoAPI_Section(app.documento.objetos[0].shape,
                             gp_Pln(gp_Pnt(0, 622.3, 0), gp_Dir(0, 1, 0)))
    cut.Build()
    assert cut.IsDone()
    explorer = TopExp_Explorer(cut.Shape(), TopAbs_EDGE)
    curves = {}
    while explorer.More():
        curve = BRepAdaptor_Curve(TopoDS.Edge_s(explorer.Current()))
        lo, hi = curve.FirstParameter(), curve.LastParameter()
        curves[np.sign(curve.Value((lo+hi)/2).Z())] = curve
        explorer.Next()
    assert set(curves) == {-1, 1}
    cfg = tomllib.loads((source/'coefficients.toml').read_text())
    args.output.mkdir(parents=True)
    audit = {'diagnostic_only': True, 'level': args.level,
             'scope': 'Same tutorial x/y stations, topology, solver and pressure; only profile z changes.',
             'source_hashes': {}, 'maximum_z_change_mm': {}}
    for variant in ('native', 'cad_profile'):
        folder = args.output/variant
        folder.mkdir()
        settings = {k: cfg[k] for k in ('panels', 'contour_intervals', 'span_intervals',
                    'speed_mps', 'aoa_deg', 'density_kg_m3', 'pressure_reconstruction')}
        settings.update(sref_m2=2.4892*.49784, connected_root=False,
                        closed_tips=False, reference_nodes_used=True, identity_control_only=True)
        (folder/'case.toml').write_text('\n'.join(
            f'{k} = {json.dumps(v)}' for k,v in settings.items())+'\n')
        for side in ('L', 'R'):
            file = source/f'wing_{side}.vtk'
            audit['source_hashes'][str(file)] = hashlib.sha256(file.read_bytes()).hexdigest()
            nodes, _, _ = load_fields(file)
            original = nodes.copy()
            if variant == 'cad_profile':
                for node in nodes:
                    x = (node[0]-abs(node[1]))*1000
                    assert -1e-6 <= x <= 497.84+1e-6, x
                    curve = curves[1 if node[2] >= 0 else -1]
                    lo, hi = curve.FirstParameter(), curve.LastParameter()
                    if x < 1e-6 or x > 497.84-1e-6:
                        point = min((curve.Value(lo), curve.Value(hi)),
                                    key=lambda p: abs(p.X()-622.3-x))
                    else:
                        t = brentq(lambda t: curve.Value(t).X()-622.3-x, lo, hi, xtol=1e-12)
                        point = curve.Value(t)
                    node[2] = point.Z()/1000
                assert np.array_equal(nodes[:, :2], original[:, :2])
                audit['maximum_z_change_mm'][side] = float(np.max(abs(nodes[:,2]-original[:,2]))*1000)
            np.savetxt(folder/f'nodes_{side}.csv', nodes, delimiter=',', fmt='%.17g')
    audit['source_hashes'][str(project)] = hashlib.sha256(project.read_bytes()).hexdigest()
    (args.output/'input_audit.json').write_text(json.dumps(audit, indent=2))
    print(json.dumps(audit, indent=2))


if __name__ == '__main__':
    main()
