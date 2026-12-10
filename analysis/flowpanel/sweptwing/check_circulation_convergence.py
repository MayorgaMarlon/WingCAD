"""Gamma, CL and Trefftz CD gates; Cp extrema deliberately not acceptance gates."""
from isolate_circulation_profile import BASE,config,read,distribution,comparison,HASHES
from pathlib import Path
import json,sys,hashlib
import numpy as np

out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=False);series={}
for study in ('parent_cross_20261101','tip_cosine_solved_20261110'):
    results=[];previous=None
    for name in ('c122_s36','c122_s54','c122_s81'):
        folder=BASE/study/name;a=config(folder/'audit.toml');source=Path(a['source'])
        for f,h in a['source_hashes'].items():assert hashlib.sha256((source/f).read_bytes()).hexdigest()==h
        cfg=config(source/'case.toml');n=read(source/'nodes_C.csv');c=read(source/'cells_C.csv').astype(int)-1
        d=distribution(n,c,np.repeat(read(folder/'gamma.csv'),2),cfg)
        row=dict(case=name,CL_wake=d['CL_wake'],CD_trefftz=d['CD_trefftz'])
        if previous is not None:
            compare=comparison(previous,d)
            row.update(Gamma_relative_L2_change=compare['raw_relative_L2'],Gamma_shape_relative_L2_change=compare['shape_residual_relative_L2'],
                       CL_change_percent=abs(compare['CL_wake_relative_difference_percent']),CD_change_percent=100*abs(d['CD_trefftz']/previous['CD_trefftz']-1))
            row['global_and_circulation_gate']=row['Gamma_relative_L2_change']<=.01 and row['CL_change_percent']<=1 and row['CD_change_percent']<=1
        results.append(row);previous=d
    series[study]=results
data=dict(criteria=dict(Gamma_relative_L2=0.01,CL_wake_change_percent=1,CD_trefftz_change_percent=1,successive_pairs=2,
                        Cp_minimum='diagnostic only; never an acceptance criterion',note='Engineering reporting thresholds, not rigorous error bounds. Gamma comparison includes tips and integrates piecewise constant fields exactly on union intervals.'),series=series,inputs_sha256=HASHES)
(out/'audit.json').write_text(json.dumps(data,indent=2))
(out/'report.html').write_text('<!doctype html><meta charset="utf-8"><h1>Convergencia: circulación y magnitudes globales</h1><pre>'+json.dumps({k:v for k,v in data.items() if k!='inputs_sha256'},indent=2)+'</pre>',encoding='utf-8')
print(json.dumps(series,indent=2))
