"""Export immutable inputs for replay_native_gradient.jl from saved wing solves."""
from pathlib import Path
import argparse
import hashlib
import json
import shutil
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=ROOT/'exports/flowpanel/weber/native_gradient_replay')
    output=parser.parse_args().output
    if output.exists():raise FileExistsError(f'Existing replay preserved: {output}')
    base=ROOT/'exports/flowpanel/weber'
    paths={key:base/'chord_resolved'/key for key in ('coarse','medium','fine')}
    paths.update({f'c{nc}_s{ns}':base/('directional_bounded' if nc<72 and ns==36 else 'stability_cross')/f'c{nc}_s{ns}'
                  for nc in (36,54,72) for ns in (36,54)})
    for folder in paths.values():
        if not (folder/'results/wing_C.vtk').is_file():raise FileNotFoundError(folder)
    for name,folder in paths.items():
        target=output/name;target.mkdir(parents=True)
        source=folder/'results/wing_C.vtk';nodes,cells,fields=load_fields(source)
        for filename,data in [('nodes',nodes),('cells',cells+1),('gamma',fields['Gamma']),('baseline_gradient',fields['Ugradmu'])]:
            np.savetxt(target/(filename+'.csv'),data,delimiter=',',fmt='%d' if filename=='cells' else '%.17g')
        shutil.copyfile(folder/'case.toml',target/'case.toml')
        (target/'source.json').write_text(json.dumps(dict(source=str(source.relative_to(ROOT)),sha256=hashlib.sha256(source.read_bytes()).hexdigest())),encoding='utf-8')


if __name__=='__main__':main()
