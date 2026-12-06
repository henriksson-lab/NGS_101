from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import chem
from checks import Check
c=Check();g=chem.protocol_graph()
for p in ('s_phase','g1'):
    c(p+' WGA geometry uses native pre-amplification',g.steps[p+'_wga_step'].geometry.template is g.materials[p+'_preamp'].state,True)
    c(p+' library PCR uses allocated bulk template',g.steps[p+'_library_pcr'].geometry.template is g.materials[p+'_bulk_input'].state,True)
    c(p+' assayed diagnostic DNA stays terminal QC',g.terminals[p+'_diagnostic_assayed'].disposition.value,'QC')
    c(p+' bulk PCR receives the threshold result',
      (g.steps[p+'_interpret_qpcr'].inputs[0].material, g.steps[p+'_library_pcr'].inputs[-1].material),
      (p+'_qpcr_product', p+'_production_cycle_choice'))
    c(p+' no inferred index-cycle length','Index 1 (i7)' in g.sequencing[p+'_sequencing_pool'].read_lengths,False)
c.report()
