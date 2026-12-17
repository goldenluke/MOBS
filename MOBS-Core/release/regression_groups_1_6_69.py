import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path.cwd()))
def flat(s):
 for x in s:
  if isinstance(x,unittest.TestSuite):yield from flat(x)
  else:yield x
xs=list(flat(unittest.defaultTestLoader.discover('tests')));g=int(sys.argv[1]);n=len(xs);a=xs[n*g//4:n*(g+1)//4];print('total',n,'group',g,'tests',len(a),flush=True);r=unittest.TextTestRunner(verbosity=2).run(unittest.TestSuite(a));sys.exit(not r.wasSuccessful())
