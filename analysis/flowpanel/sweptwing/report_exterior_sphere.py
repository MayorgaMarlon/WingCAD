"""Report errors against the analytic exterior velocity of a unit sphere."""
from pathlib import Path
import tomllib
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parents[3]
audit=tomllib.loads((root/'exports/flowpanel/weber/exterior_sphere_control/audit.toml').read_text())
assert audit['complete']
dest=Path(__file__).parent/'results/exterior_sphere_control'
dest.mkdir(parents=True,exist_ok=True)
fig,ax=plt.subplots(figsize=(8,5))
for d in sorted({r['distance_over_radius'] for r in audit['cases']},reverse=True):
    rows=[r for r in audit['cases'] if r['distance_over_radius']==d]
    ax.loglog([r['panels'] for r in rows],[r['velocity_RMS_error'] for r in rows],'o-',label=f'd/R = {d}')
ax.set(xlabel='Triangles',ylabel='Velocity vector RMS error / freestream',title='Exact exterior sphere field: fixed physical points')
ax.grid(alpha=.3);ax.legend();fig.tight_layout();fig.savefig(dest/'errors.png',dpi=160)
(dest/'audit.json').write_text(json.dumps(audit,indent=2))
(dest/'report.html').write_text('''<!doctype html><meta charset="utf-8">
<style>body{font:18px system-ui;max-width:1100px;margin:35px auto}img{max-width:100%}</style>
<h1>Analytic exterior sphere validation</h1><img src="errors.png">
<p>Unit sphere, unit freestream, 256 identical physical targets at each distance on every mesh.
The exact induced velocity is (e_x - 3 rhat_x rhat)/(2 r^3).
No surface gradient is added outside. Four solved meshes: 80, 320, 1280, 5120 triangles.</p>
<p>At d/R=0.1, RMS error decreases 0.20443 → 0.07915 → 0.01260 → 0.00358.
At d/R=0.001 it increases 1.11859 → 1.44971 → 1.64370 → 1.83834.
Thus very near-panel evaluation can worsen over this mesh range even for a known smooth
geometry whose exterior field converges farther away. The near-field wing diagnostic alone
does not prove a defective kernel or establish a correct surface-pressure fix.
Mesh refinement at fixed distance and approach to a fixed discrete surface are distinct tests.</p>
<p>This validates the exterior evaluation path at resolved distances, not wing pressure,
open tips, the wake, or overall wing convergence.</p>''',encoding='utf-8')
