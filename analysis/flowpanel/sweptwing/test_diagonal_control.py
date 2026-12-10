import unittest
import numpy as np
from analysis.flowpanel.sweptwing.prepare_diagonal_control import flip_diagonals


class DiagonalTests(unittest.TestCase):
    def test_changes_only_internal_edge(self):
        nodes=np.array([[0.,0.,0.],[2.,0.,0.],[3.,1.,0.],[1.,1.,0.]])
        old=np.array([[0,1,2],[0,2,3]])
        new=flip_diagonals(nodes,old)
        self.assertEqual(set(new[0])&set(new[1]),{1,3})
        restored=flip_diagonals(nodes,new)
        self.assertEqual({tuple(sorted(t)) for t in restored},{tuple(sorted(t)) for t in old})

    def test_rejects_warped_surface(self):
        nodes=np.array([[0.,0.,0.],[2.,0.,0.],[3.,1.,0.],[1.,1.,.1]])
        with self.assertRaises(AssertionError):flip_diagonals(nodes,np.array([[0,1,2],[0,2,3]]))

    def test_rotated_plane_preserves_winding(self):
        nodes=np.array([[0.,0.,0.],[2.,0.,0.],[3.,1.,0.],[1.,1.,0.]])
        angle=.7
        rotation=np.array([[1,0,0],[0,np.cos(angle),-np.sin(angle)],[0,np.sin(angle),np.cos(angle)]])
        nodes=nodes@rotation.T
        new=flip_diagonals(nodes,np.array([[2,1,0],[3,2,0]]))
        expected=-rotation[:,2]
        for t in nodes[new]:self.assertGreater(np.cross(t[1]-t[0],t[2]-t[0])@expected,0)


if __name__=='__main__':unittest.main()
