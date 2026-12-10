"""Section extraction must retain actual panel values and unique intersections."""
import unittest
import numpy as np
from analysis.flowpanel.sweptwing.compare import B, C, section_samples, section_plot_segments


class SectionTests(unittest.TestCase):
    def test_plot_preserves_cell_values_and_discontinuities(self):
        samples=np.array([[.25,-.6,3,0,.5],[.75,.2,8,.5,1]])
        points=section_plot_segments(samples)
        np.testing.assert_allclose(points[[0,1,3,4]],[[0,-.6],[.5,-.6],[.5,.2],[1,.2]])
        self.assertTrue(np.isnan(points[[2,5]]).all())

    def test_vertex_and_opposite_edge(self):
        # Plane y=1 goes through a vertex, counted twice by naive edge traversal.
        tri=np.array([[[0.,1.,1.],[2.,0.,1.],[2.,2.,1.]]])
        rows=section_samples(tri,np.array([.37]),2/B)[0]
        self.assertEqual(rows.shape,(1,5))
        np.testing.assert_allclose(rows[0],[0.,.37,0.,-1/C,1/C])

    def test_shared_span_row_has_one_owner(self):
        tri=np.array([[[0.,1.,1.],[2.,1.,1.],[0.,0.,1.]],
                      [[0.,1.,1.],[2.,1.,1.],[0.,2.,1.]]])
        rows=section_samples(tri,np.array([.2,.4]),2/B)[0]
        self.assertEqual(len(rows),1)
        self.assertEqual(rows[0,1],.4)
        self.assertEqual(rows[0,2],1)

    def test_distinct_upper_lower_raw_values(self):
        tri=np.array([[[0.,0.,1.],[2.,0.,1.],[0.,2.,1.]],
                      [[0.,0.,-1.],[2.,0.,-1.],[0.,2.,-1.]]])
        up,lo=section_samples(tri,np.array([-.6,.2]),1/B)
        self.assertEqual(up[0,1],-.6)
        self.assertEqual(lo[0,1],.2)


if __name__=='__main__':unittest.main()
