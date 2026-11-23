import unittest
from itertools import combinations
import numpy as np
from hestonlab.pair_design import pair_information,maximin_design,minimax_pair_risk_design,worst_two_point_risk


class PairDesignTests(unittest.TestCase):
    def test_milp_matches_enumeration(self):
        info=np.random.default_rng(3).uniform(size=(7,8))
        ids,report=maximin_design(info,3)
        exact=max(min(info[:,list(s)].sum(axis=1)) for s in combinations(range(8),3))
        self.assertAlmostEqual(report["minimum_pair_information"],exact,places=8)
        self.assertEqual(len(ids),3)

    def test_pair_filter(self):
        i,g=pair_information([[1,2],[2,3],[3,5]],[0,.01,.02],.1,.015)
        self.assertEqual(i.shape,(1,2))
        np.testing.assert_allclose(i,[[400,900]])

    def test_minimax_pair_risk_enumeration(self):
        rng=np.random.default_rng(11)
        info=rng.uniform(0,5,size=(6,8));gaps=rng.uniform(.003,.02,size=6)
        ids,r=minimax_pair_risk_design(info,gaps,3)
        exact=min(worst_two_point_risk(info,gaps,s) for s in combinations(range(8),3))
        self.assertLessEqual(r["risk_lower"],exact+1e-12)
        self.assertGreaterEqual(r["risk_upper"],exact-1e-12)
        self.assertAlmostEqual(worst_two_point_risk(info,gaps,ids),exact,places=7)

    def test_coverage_constraints(self):
        info=np.random.default_rng(30).uniform(size=(6,8))
        groups=[([0,1,2],1),([3,4,5],1)]
        ids,report=maximin_design(info,3,coverage=groups)
        subsets=[s for s in combinations(range(8),3) if all(len(set(s)&set(g))>=n for g,n in groups)]
        exact=max(min(info[:,list(s)].sum(axis=1)) for s in subsets)
        self.assertAlmostEqual(report["minimum_pair_information"],exact,places=8)


if __name__=="__main__":unittest.main()
