import importlib.util,tempfile,unittest,re
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('current_tables',ROOT/'scripts/build_tables.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
class Protocol(unittest.TestCase):
 def test_export_rejects_a_different_configured_budget(self):
  row={'epsilon_relative':'.01','time_limit':str(1000-1)}
  with tempfile.TemporaryDirectory() as d:
   with self.assertRaisesRegex(AssertionError,'budget'):m.build([row],[],Path(d))
 def test_schedule_and_direct_ablation_execution(self):
  code=(ROOT/'reproduce_nist.m').read_text()
  self.assertIn('[100,1000,3600]',code)
  self.assertNotIn('BudgetMode',code)
  code=(ROOT/'run_ablation_reproduction.m').read_text()
  self.assertIn('executionLimits=plan.target_time_limit',code)
  self.assertNotIn('readtable(',code)
  self.assertNotIn('reuse',code)
  self.assertFalse((ROOT/'nist_diagonal_grid_v250/nist_diagonal_reuse.m').exists())
if __name__=='__main__':unittest.main()
