"""Analytic elliptic loading and invariance checks for the common estimator."""
import json
import sys
from pathlib import Path
import numpy as np
from wake_forces import trefftz

rows=[]
for spacing in ('uniform','cosine'):
    for n in (64,128,256,512):
        t=np.linspace(0,1,n+1)
        y=2*t-1 if spacing=='uniform' else -np.cos(np.pi*t)
        trace=np.column_stack((y,np.zeros_like(y)))
        gamma=np.sqrt(1-((y[:-1]+y[1:])/2)**2)
        cl,cd=trefftz(trace,gamma,1.,1.)
        np.testing.assert_allclose(trefftz(trace+[3.,7.],gamma,1.,1.),[cl,cd],rtol=1e-10,atol=1e-12)
        np.testing.assert_allclose(trefftz(trace,2*gamma,2.,1.),[cl,cd],rtol=1e-12,atol=1e-12)
        np.testing.assert_allclose(trefftz(trace,-gamma,1.,1.),[-cl,cd],rtol=1e-12,atol=1e-12)
        rows.append(dict(spacing=spacing,segments=n,CL=cl,CD=cd,relative_drag_error=abs(cd/(np.pi/4)-1),e=cl*cl/(np.pi*4*cd)))
    subset=rows[-4:]
    assert all(b['relative_drag_error']<a['relative_drag_error'] for a,b in zip(subset,subset[1:]))
    assert subset[-1]['relative_drag_error']<.005
out=Path(sys.argv[1]);out.write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))
