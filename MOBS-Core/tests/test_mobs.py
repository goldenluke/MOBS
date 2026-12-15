import copy,json,tempfile,unittest
from pathlib import Path
from fractions import Fraction as Q
from mobs.engine import audit,temporal,capacity,sampling,catalog,screen
from mobs.verify import verify_job,verify_file
from mobs.common import encode,tv_radius
from mobs.core import solve
from mobs.protocol import canonical

class MOBS(unittest.TestCase):
    def test_binary(self):
        for e in (Q(1,16),Q(1,4),Q(1,2)):
            r=solve([[1-e,e],[e,1-e]],[0,1]);self.assertEqual((r['D'],r['U']),(e,e))
    def test_scales(self):
        r=solve([[1],[1]],[0,9],[1,2]);self.assertEqual(r['D'],Q(3));self.assertEqual(r['U'],Q(3))
    def test_star(self):
        K=[[Q(1,3)]*3]+[[int(i==j) for j in range(3)] for i in range(3)];r=verify_job(audit(K,[0,1,1,1],mode='full'));self.assertEqual(r['summary']['profile'],[[Q(k-1,4+k-2)]*2 for k in range(1,5)]);self.assertEqual(r['summary']['kappa'],4)
    def test_singleton(self):self.assertEqual(verify_job(audit([[1]],[2],mode='full'))['summary']['kappa'],1)
    def test_temporal(self):
        a=temporal([[[1,0],[0,1]],[[0,1],[1,0]]],[0,1]);self.assertEqual(verify_job(a)['obstruction'],[Q(1,2)]*2)
    def test_temporal_constant(self):self.assertEqual(verify_job(temporal([[[1],[1]],[[1],[1]]],[0,1]))['obstruction'],[0,0])
    def test_capacity(self):
        a=capacity([[[1,0],[0,1]],[[0,1],[1,0]]],[[0,1]],{'single':[[1],[1]],'two':[[1,0],[0,1]]},0,0);r=verify_job(a);self.assertEqual(r['rows'][0]['status'],'excluded');self.assertEqual(r['rows'][1]['obstruction'],[Q(1,2)]*2)
    def test_invalid_kernel(self):
        with self.assertRaises(ValueError):audit([[2],[1]],[0,1])
    def test_invalid_encoder(self):
        with self.assertRaises(ValueError):encode([[Q(1,2),Q(1,2)]],[[1],[2]])
    def test_bad_prior(self):
        a=audit([[1],[1]],[0,1]);a['certs']['0,1']['p']=[0,0]
        with self.assertRaises(ValueError):verify_job(a)
    def test_wrong_summary(self):
        a=audit([[1],[1]],[0,1]);a['summary']['risk']=[0,0]
        with self.assertRaises(ValueError):verify_job(a)
    def test_missing_subset(self):
        a=audit([[1],[1],[1]],[0,1,2],mode='full');del a['certs']['0,1']
        with self.assertRaises(ValueError):verify_job(a)
    def test_bad_temporal_alignment(self):
        a=temporal([[[1,0],[0,1]],[[0,1],[1,0]]],[0,1]);a['local'][0]['K']=[[0,1],[1,0]]
        with self.assertRaises(ValueError):verify_job(a)
    def test_bad_capacity_encoding(self):
        a=capacity([[[1,0],[0,1]]],[[0,1]],{'x':[[1,0],[0,1]]},0,0);a['items'][0]['E']=[[0,1],[1,0]]
        with self.assertRaises(ValueError):verify_job(a)
    def test_sampling(self):
        a=sampling([[90,10],[20,80]],[0,1]);r=verify_job(a);self.assertEqual(r['confidence'],Q(19,20));self.assertGreater(tv_radius(100,2,2,Q(1,20)),tv_radius(10000,2,2,Q(1,20)))
    def test_sampling_tamper(self):
        a=sampling([[90,10],[20,80]],[0,1]);a['radii']=[0,0]
        with self.assertRaises(ValueError):verify_job(a)
    def test_screen(self):
        r=verify_job(screen({'perfect':[[1,0],[0,1]],'merged':[[1],[1]]},[0,1]));self.assertEqual(r['discarded'],1);self.assertTrue(r['optimal_certified'])
    def test_screen_tamper(self):
        a=screen({'perfect':[[1,0],[0,1]],'merged':[[1],[1]]},[0,1]);a['steps'][1]['cut']=False
        with self.assertRaises(ValueError):verify_job(a)
    def test_discordance(self):
        for K,g,expected,status in [([[1],[1],[1]],[0,Q(1,3),Q(2,3)],Q(1,3),'excluded'),([[Q(1,2),Q(1,2)],[1,0],[0,1]],[0,1,1],Q(1,2),'certified')]:
            r=verify_job(audit(K,g,mode='full',threshold=Q(2,5)))['summary'];self.assertEqual(r['risk'],[expected]*2);self.assertEqual(r['pair'],[Q(1,3)]*2);self.assertEqual(r['discordance'],status)
    def test_abstract_families(self):
        from mobs.scenarios import MODULES,scenario,kernel
        for name in MODULES:
            for split in ('development','test'):
                S=[scenario(name,j,split) for j in range(4)]
                for rep in ('coarse','auxiliary','joint'):
                    K=kernel(S,rep);self.assertTrue(all(sum(r)==1 and min(r)>=0 for r in K))
                    self.assertEqual(len(K),4)
    def test_abstract_transfer(self):
        from mobs.scenarios import scenario,kernel
        S={sp:[scenario('product',j,sp) for j in range(4)] for sp in ('development','test')}
        spec={sp:{rep:(kernel(rows,rep),[r['g'] for r in rows],[r['s'] for r in rows]) for rep in ('coarse','auxiliary')} for sp,rows in S.items()}
        r=verify_job(catalog(spec['development'],spec['test']));self.assertEqual(r['certificates'],4);self.assertIn(r['selected'],('coarse','auxiliary'))
    def test_bundle(self):
        a=audit([[1],[1]],[0,1]);o=dict(schema='mobs-1.0',jobs={'a':a},report={'a':verify_job(a)})
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/'a.json';p.write_text(canonical(o));self.assertEqual(verify_file(p)['certificates'],1);o['report']['a']['exact']=0;p.write_text(canonical(o));
            with self.assertRaises(ValueError):verify_file(p)
if __name__=='__main__':unittest.main()
