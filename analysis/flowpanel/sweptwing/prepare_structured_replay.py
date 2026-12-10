"""Export saved potentials for fixed-mesh structured-gradient diagnostics."""
from pathlib import Path
import hashlib
import json
import shutil
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from analysis.flowpanel.sweptwing.reconstruct_pressure import load_fields


def main():
    base=ROOT/'exports/flowpanel/weber'
    output=base/'structured_gradient_replay'
    output.mkdir()  # Preserve previous experiments.
    provenance=[]
    for label,study,sub in [('cad','cad_official_method','results'),('official','official_refinement','')]:
        for level in ('coarse','medium','fine'):
            folder=base/study/level/sub; dest=output/f'{label}_{level}';dest.mkdir()
            shutil.copyfile(folder/'coefficients.toml',dest/'case.toml')
            for side in ('L','R'):
                source=folder/f'wing_{side}.vtk'
                nodes,cells,fields=load_fields(source)
                for name,value in [('nodes',nodes),('cells',cells+1),('gamma',fields['Gamma']),
                                   ('principal',fields['U']-fields['Ugradmu']),('gradient',fields['Ugradmu'])]:
                    np.savetxt(dest/f'{name}_{side}.csv',value,delimiter=',',fmt='%.17g')
                provenance.append(dict(path=str(source.relative_to(ROOT)),sha256=hashlib.sha256(source.read_bytes()).hexdigest()))
    (output/'inputs.json').write_text(json.dumps(provenance,indent=2))


if __name__=='__main__':main()
