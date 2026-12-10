"""Closed tangent polyhedron with planar quadrilaterals and no polar caps."""
from pathlib import Path
import sys,json
import numpy as np
from scipy.spatial import ConvexHull


def generate(level):
    t=(1+np.sqrt(5))/2
    normals=np.array([[-1,t,0],[1,t,0],[-1,-t,0],[1,-t,0],[0,-1,t],[0,1,t],[0,-1,-t],[0,1,-t],[t,0,-1],[t,0,1],[-t,0,-1],[-t,0,1]],float)
    normals/=np.linalg.norm(normals,axis=1)[:,None]
    for _ in range(level):
        faces=ConvexHull(normals).simplices;edges={tuple(sorted((int(a),int(b)))) for f in faces for a,b in zip(f,np.roll(f,-1))}
        added=np.array([normals[a]+normals[b] for a,b in sorted(edges)])
        added/=np.linalg.norm(added,axis=1)[:,None];normals=np.vstack((normals,added))
    faces=ConvexHull(normals).simplices
    # Intersections of three unit-sphere tangent planes form dual vertices.
    vertices=[np.linalg.solve(normals[f],np.ones(3)) for f in faces]
    midpoint={};quads=[]
    for i,n in enumerate(normals):
        ids=np.flatnonzero(np.any(faces==i,axis=1));pts=np.array([vertices[k] for k in ids])
        t=pts[0]-n;t/=np.linalg.norm(t);b=np.cross(n,t)
        ids=ids[np.argsort(np.arctan2((pts-n)@b,(pts-n)@t))]
        center=len(vertices);vertices.append(n.copy())
        def mid(a,b):
            key=tuple(sorted((int(a),int(b))))
            if key not in midpoint:
                midpoint[key]=len(vertices);vertices.append((vertices[a]+vertices[b])/2)
            return midpoint[key]
        for k,current in enumerate(ids):
            q=[center,mid(ids[k-1],current),int(current),mid(current,ids[(k+1)%len(ids)])]
            p=np.array([vertices[j] for j in q])
            if np.dot(np.cross(p[1]-p[0],p[2]-p[0]),n)<0:q=q[::-1]
            quads.append(q)
    nodes=np.array(vertices);quads=np.array(quads);cells=np.array([tri for a,b,c,d in quads for tri in ((a,b,c),(a,c,d))])
    points=nodes[quads];cross=np.cross(points[:,1]-points[:,0],points[:,2]-points[:,0]);nh=cross/np.linalg.norm(cross,axis=1)[:,None]
    assert np.max(abs(np.sum((points[:,3]-points[:,0])*nh,axis=1)))<1e-12
    assert np.min(np.sum(points.mean(axis=1)*nh,axis=1))>0
    owners={}
    for c in cells:
        for a,b in zip(c,np.roll(c,-1)):owners.setdefault(tuple(sorted((a,b))),[]).append((a,b))
    assert all(len(v)==2 and v[0]==v[1][::-1] for v in owners.values())
    tri=nodes[cells];av=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])/2
    np.testing.assert_allclose(av.sum(axis=0),0,atol=1e-12)
    sizes=np.linalg.norm(points-np.roll(points,1,axis=1),axis=2)
    audit=dict(level=level,triangles=len(cells),parents=len(quads),closed=True,planar=True,
        maximum_edge_ratio=float(np.max(sizes.max(axis=1)/sizes.min(axis=1))),
        maximum_vertex_radius_error=float(np.max(np.linalg.norm(nodes,axis=1)-1)),
        geometry='Circumscribed unit-sphere tangent dual, face-center/edge-midpoint quadrangulation; no polar caps')
    return nodes,cells,audit


if __name__=='__main__':
    root=Path(sys.argv[1]);root.mkdir(exist_ok=False)
    for level in (list(map(int,sys.argv[2:])) if len(sys.argv)>2 else [0,1,2]):
        nodes,cells,audit=generate(level);out=root/f'm{level}';out.mkdir()
        np.savetxt(out/'nodes_C.csv',nodes,delimiter=',');np.savetxt(out/'cells_C.csv',cells+1,delimiter=',',fmt='%d')
        (out/'geometry.json').write_text(json.dumps(audit,indent=2));print(audit)
