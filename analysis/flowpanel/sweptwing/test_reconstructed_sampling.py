import unittest
import numpy as np
from analysis.flowpanel.sweptwing.reconstructed_sampling import reconstruct


class ReconstructedSamplingTests(unittest.TestCase):
    def test_exact_affine_and_offset(self):
        x,y=np.meshgrid(np.linspace(0,1,15),np.linspace(0,1,11))
        points=np.column_stack((x.ravel(),y.ravel()))
        targets=np.random.default_rng(7).uniform(.1,.9,(40,2))
        for n in (8,16):
            values=4+2*points[:,0]-3*points[:,1]
            result,stats=reconstruct(points,values,targets,n)
            np.testing.assert_allclose(result,4+2*targets[:,0]-3*targets[:,1],atol=1e-12)
            self.assertEqual(stats['outside_centroid_hull'],0)

    def test_quadratic_error_decreases(self):
        targets=np.random.default_rng(19).uniform(.15,.85,(40,2));errors=[]
        for n in (12,24,48):
            x,y=np.meshgrid(np.linspace(0,1,n),np.linspace(0,1,n))
            points=np.column_stack((x.ravel(),y.ravel()))
            result,_=reconstruct(points,np.sum(points**2,axis=1),targets,8)
            errors.append(np.sqrt(np.mean((result-np.sum(targets**2,axis=1))**2)))
        self.assertLess(errors[1],errors[0]/2);self.assertLess(errors[2],errors[1]/2)

    def test_rejects_collinear_neighbors(self):
        points=np.column_stack((np.linspace(0,1,10),np.zeros(10)))
        with self.assertRaises(ValueError):reconstruct(points,np.ones(10),np.array([[.5,0]]))

    def test_expands_collinear_nearest_row(self):
        x,y=np.meshgrid(np.linspace(0,1,80),[0.,.4,.8])
        points=np.column_stack((x.ravel(),y.ravel()));targets=np.array([[.51,.01]])
        result,stats=reconstruct(points,2*points[:,0]-3*points[:,1],targets,8)
        np.testing.assert_allclose(result,2*targets[:,0]-3*targets[:,1],atol=1e-12)
        self.assertEqual(stats['expanded_stencils'],1)
        self.assertGreater(stats['maximum_neighbors'],8)


if __name__=='__main__':unittest.main()
