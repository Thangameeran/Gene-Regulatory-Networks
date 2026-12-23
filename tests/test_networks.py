import unittest
import numpy as np
import pandas as pd
from src.networks import analyze

class NetworkTests(unittest.TestCase):
    def setUp(self):
        self.x = pd.DataFrame({'A':[1,2,3,4], 'B':[2,4,6,8], 'C':[8,6,4,2], 'D':[1,1,1,1]},index=list('wxyz'))
        self.p = pd.DataFrame([('A','B'),('A','C'),('A','D')],columns=['tf','target'])
    def test_signed_edges(self):
        a,s,d,g = analyze(self.x,self.p)
        np.testing.assert_allclose(a.spearman_rho.iloc[:2],[1,-1])
        self.assertEqual(g.number_of_edges(),2)
    def test_constant(self):
        a,*_ = analyze(self.x,self.p)
        self.assertTrue(np.isnan(a.spearman_rho.iloc[2]))
        self.assertFalse(a.selected.iloc[2])
    def test_activity(self):
        _,s,_,_ = analyze(self.x,self.p)
        np.testing.assert_allclose(s['A'],0,atol=1e-12)
    def test_degrees(self):
        _,_,d,_ = analyze(self.x,self.p)
        self.assertEqual(d.set_index('gene').loc['A','out_degree'],2)
    def test_missing(self):
        with self.assertRaises(ValueError): analyze(self.x.drop(columns='B'),self.p)
    def test_duplicate_pair(self):
        with self.assertRaises(ValueError): analyze(self.x,pd.concat([self.p,self.p]))
    def test_nonfinite(self):
        self.x = self.x.astype(float)
        self.x.loc['w','A']=np.inf
        with self.assertRaises(ValueError): analyze(self.x,self.p)
    def test_duplicate_sample(self):
        self.x.index=['w','w','y','z']
        with self.assertRaises(ValueError): analyze(self.x,self.p)
    def test_threshold(self):
        with self.assertRaises(ValueError): analyze(self.x,self.p,0)
    def test_self_pair(self):
        with self.assertRaises(ValueError): analyze(self.x,pd.DataFrame([('A','A')],columns=['tf','target']))
    def test_small_sample(self):
        with self.assertRaises(ValueError): analyze(self.x.iloc[:3],self.p)
    def test_activity_not_selected(self):
        p = pd.DataFrame([('A','B')], columns=['tf','target'])
        _,s,_,_ = analyze(self.x,p)
        np.testing.assert_allclose(s.A,(self.x.B-self.x.B.mean())/self.x.B.std(ddof=0))
