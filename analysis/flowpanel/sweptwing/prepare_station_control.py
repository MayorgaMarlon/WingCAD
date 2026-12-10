"""Separate chord and span redistribution on the CAD profile, native solver."""
from pathlib import Path
import sys
import shutil
import tomllib
import numpy as np
from prepare_ordered import cad_contour, AeroApplication, ROOT


def main():
    source,output = map(Path,sys.argv[1:])
    if output.exists(): raise FileExistsError(output)
    cfg=tomllib.loads((source/'case.toml').read_text())
    nc,ns=cfg['contour_intervals'],cfg['span_intervals']
    app=AeroApplication()
    app.abrir_proyecto(ROOT/'examples/08_weber_swept_wing.wingcad')
    contour=cad_contour(app.documento.objetos[0].shape,nc//2,'bounded','arc')/1000
    assert len(contour)==nc
    for variant in ('span_uniform','chord_bounded_arc','both'):
        folder=output/variant;folder.mkdir(parents=True)
        shutil.copyfile(source/'case.toml',folder/'case.toml')
        for side,sign in (('L',-1),('R',1)):
            nodes=np.loadtxt(source/f'nodes_{side}.csv',delimiter=',').reshape(ns+1,nc,3)
            old=nodes.copy()
            if variant in ('span_uniform','both'):
                y=np.linspace(1.2446,0,ns+1)
                nodes[:,:,0]+=y[:,None]-abs(nodes[:,:,1])
                nodes[:,:,1]=sign*y[:,None]
            if variant in ('chord_bounded_arc','both'):
                nodes[:,:,0]=abs(nodes[:,:,1])+contour[:,0]
                nodes[:,:,2]=contour[:,1]
            if variant=='span_uniform':
                assert np.array_equal(nodes[:,:,2],old[:,:,2])
            if variant=='chord_bounded_arc':
                assert np.array_equal(nodes[:,:,1],old[:,:,1])
            np.savetxt(folder/f'nodes_{side}.csv',nodes.reshape(-1,3),delimiter=',',fmt='%.17g')
    (output/'README.txt').write_text(
        'Diagnostic only. Baseline: '+str(source.resolve())+
        '\nCAD profile, same panel count, split root, native triangular solution/pressure. '
        'Only node redistribution changes. This is not grouped-panel convergence.\n')


if __name__=='__main__': main()
