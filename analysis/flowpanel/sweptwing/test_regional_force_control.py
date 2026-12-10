import unittest
import numpy as np
from analysis.flowpanel.sweptwing.regional_force_control import fractions


class RegionalTests(unittest.TestCase):
    def test_triangle_cut_has_exact_area(self):
        t=np.array([[0.,0.],[1.,0.],[0.,1.]])
        np.testing.assert_allclose(fractions(t,[0,.5,1]),[[.5,.25],[.25,0]],atol=1e-14)

    def test_winding_does_not_change_fractions(self):
        t=np.array([[0.,0.],[1.,.3],[.2,1.]])
        np.testing.assert_allclose(fractions(t,[0,.05,.95,1]),fractions(t[::-1],[0,.05,.95,1]),atol=1e-14)


if __name__=='__main__':unittest.main()
