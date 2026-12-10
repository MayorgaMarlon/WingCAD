"""Diagnostic affine reconstruction at common points; never modifies solver Cp."""
import numpy as np
from scipy.spatial import cKDTree


def outside_hull(points,targets):
    """Monotone-chain convex hull; avoids the environment's failing Qhull DLL."""
    def cross(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
    ordered=sorted(set(map(tuple,points)));lower=[];upper=[]
    for sequence,part in ((ordered,lower),(ordered[::-1],upper)):
        for p in sequence:
            while len(part)>=2 and cross(part[-2],part[-1],p)<=0:part.pop()
            part.append(p)
    hull=lower[:-1]+upper[:-1]
    if len(hull)<3:raise ValueError('Degenerate sample hull')
    inside=np.ones(len(targets),dtype=bool)
    for a,b in zip(hull,hull[1:]+hull[:1]):
        inside &= (b[0]-a[0])*(targets[:,1]-a[1])-(b[1]-a[1])*(targets[:,0]-a[0])>=-1e-12
    return int(np.sum(~inside))


def reconstruct(points, values, targets, neighbors=8):
    points=np.asarray(points,float);values=np.asarray(values,float);targets=np.asarray(targets,float)
    if len(points)<neighbors or neighbors<3:raise ValueError('Insufficient neighbors')
    tree=cKDTree(points)
    distance,indices=tree.query(targets,k=neighbors)
    output=[];conditions=[];expanded=0;maximum_used=neighbors;maximum_distance=0.
    for target,dist,ids in zip(targets,distance,indices):
        count=neighbors
        while True:
            delta=points[ids]-target
            scale=np.maximum(np.sqrt(np.mean(delta**2,axis=0)),1e-14)
            design=np.column_stack((np.ones(count),delta/scale))
            weights=1/np.maximum(dist, max(float(dist.max())*1e-6,1e-14))
            matrix=design*np.sqrt(weights[:,None])
            value=values[ids];rhs=value*np.sqrt(weights if value.ndim==1 else weights[:,None])
            fit,_,rank,singular=np.linalg.lstsq(matrix,rhs,rcond=None)
            if rank==3 and singular[0]/singular[-1]<1e6:break
            if count>=min(256,len(points)):raise ValueError('Rank deficient sampling stencil')
            count=min(2*count,256,len(points));dist,ids=tree.query(target,k=count)
        expanded+=int(count>neighbors);maximum_used=max(maximum_used,count)
        maximum_distance=max(maximum_distance,float(dist.max()))
        output.append(fit[0]);conditions.append(singular[0]/singular[-1])
    return np.array(output),dict(max_condition=float(max(conditions)),
        outside_centroid_hull=outside_hull(points,targets),
        expanded_stencils=expanded,maximum_neighbors=maximum_used,
        maximum_neighbor_distance=maximum_distance)
