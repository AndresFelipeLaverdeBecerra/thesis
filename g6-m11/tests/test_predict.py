import csv
import math
import unittest
from pathlib import Path
from predict import load_model, score

ROOT = Path(__file__).resolve().parents[1]

class FrozenTest(unittest.TestCase):
    def test_counts(self):
        for alias,n,r in [('G6',6,0),('M11',11,2)]:
            m=load_model(alias)
            self.assertEqual(len(m['terms']),n)
            self.assertEqual(sum(t['transform']=='RATIO' for t in m['terms']),r)
            self.assertEqual(m['lambda_ridge'],.02)
    def test_reference(self):
        for alias in ['G6','M11']:
            m=load_model(alias)
            row={g:x for t in m['terms'] for g,x in t['reference_medians'].items()}
            row['CTS5']=m['clinical_mean']
            expected=sum(t['raw_beta']*((row[t['a']] if t['transform']=='LINEAR' else 1)-t['mean']) for t in m['terms'])
            self.assertAlmostEqual(score(row,m)['linear_predictor'],expected,places=12)
    def test_shift_and_ratio(self):
        with (ROOT/'examples/synthetic.csv').open() as f:
            rows=list(csv.DictReader(f))
        for row in rows:
            for alias in ['G6','M11']:
                m=load_model(alias)
                expected=m['clinical_beta']*(float(row['CTS5'])-m['clinical_mean'])
                for t in m['terms']:
                    a=t['a']; b=t['b']; u=float(row[a]); v=t['reference_medians'][a]
                    if t['transform']=='EXP': u=math.exp(math.log(2)*(u-v))
                    elif t['transform']=='RATIO': u=math.exp(math.log(2)*(u-v-float(row[b])+t['reference_medians'][b]))
                    expected+=t['raw_beta']*(u-t['mean'])
                self.assertAlmostEqual(score(row,m)['linear_predictor'],expected,places=12)
    def test_invalid(self):
        m=load_model('G6'); row={g:x for t in m['terms'] for g,x in t['reference_medians'].items()}; row['CTS5']=4
        for value in [None,'nan','inf',1000]:
            with self.assertRaises(ValueError): score(dict(row,**{'5921':value}),m)

if __name__=='__main__': unittest.main()
