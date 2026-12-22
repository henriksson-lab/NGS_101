from pathlib import Path
import re
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/"lib")]
import chem
from checks import Check, Source, have
from chemdraw import Construct, complement_segments
from pcr import PrimerExtension
from presentation_audit import sequencing_end_problems
import seqprimers as sp
from storage import sources_root
from build_page import render_page
c=Check();g=chem.protocol_graph()
for p in ('s_phase','g1'):
    c(p+' WGA geometry uses native pre-amplification',g.steps[p+'_wga_step'].geometry.template is g.materials[p+'_preamp'].state,True)
    c(p+' library PCR uses allocated bulk template',g.steps[p+'_library_pcr'].geometry.template is g.materials[p+'_bulk_input'].state,True)
    c(p+' assayed diagnostic DNA stays terminal QC',g.terminals[p+'_diagnostic_assayed'].disposition.value,'QC')
    c(p+' bulk PCR receives the threshold result',
      (g.steps[p+'_interpret_qpcr'].inputs[0].material, g.steps[p+'_library_pcr'].inputs[-1].material),
      (p+'_qpcr_product', p+'_production_cycle_choice'))
    c(p+' no inferred index-cycle length','Index 1 (i7)' in g.sequencing[p+'_sequencing_pool'].read_lengths,False)
root = sources_root() / "screpli-seq__10.1038+s41596-020-0378-5"
vendor = Source(root/"514104.20140221.pdf.txt", "NEXTflex 514104 V13.05, Appendix A")
if have(c, vendor, label="matched catalogue 514104 vendor orders"):
    raw_text = vendor.path.read_text()
    text = re.sub(r"\s+", "", raw_text)
    c("printed catalogue and version", all(value in text for value in ("514104", "V13.05")), True)
    c("complete ordered P5 arm including uninterrupted Read 1 entry", chem.NEXTFLEX_TOP in text, True)
    c("complete ordered i7-bearing arm and six-base slot",
      chem.NEXTFLEX_BOTTOM_PREFIX + "X"*6 + chem.NEXTFLEX_BOTTOM_SUFFIX in text, True)
article = Source(root/"s41596-020-0378-5.pdf.txt", "Published scRepli-seq Reagents and Step 82")
if have(c, article, label="study TPC orders and trimming evidence"):
    text = re.sub(r"\s+", "", article.path.read_text())
    c("study orders both TPC primers with the terminal phosphorothioate bond",
      all(expected[:-1] + "*" + expected[-1] in text for expected in (chem.TPC1, chem.TPC2)), True)
    c("study-provided trimming pattern agrees with the complete catalogue i7 arm",
      chem.NEXTFLEX_BOTTOM_PREFIX + "N"*6 + chem.NEXTFLEX_BOTTOM_SUFFIX in text, True)

for branch, label in (("s_phase", "S-phase cell"), ("g1", "G1 control")):
    role = branch + "_sequencing_pool"
    plan = g.sequencing[role]
    original = g.materials[branch + "_bulk_input"].state
    tpc2, tpc1 = chem.tpc_daughters(label)
    top = Construct(original.strands["ligated top"].segs)
    c(branch + " first TPC2 template matches the retained ligation fork",
      PrimerExtension.matches_reference(top, tpc2.template), True)
    c(branch + " TPC2 daughter is the complementary NEXTflex library",
      PrimerExtension.matches_reference(tpc2.product(),
                                         Construct(complement_segments(list(plan.library)))), True)
    c(branch + " second TPC primer restores both library strands and i7 placement",
      PrimerExtension.matches_reference(tpc1.product(), plan.library), True)
    contacts = [sp.locate(plan.library, primer) for primer in plan.primers]
    c(branch + " full compatible Read 1 and Index 1 contacts",
      [(hit.free5, hit.reads_from.removesuffix("'")) for hit in contacts],
      [(0, label + " WGA insert"), (0, "i7")])
c("the open sequencing readout ends match the produced library",
  sequencing_end_problems(render_page()), [])
c.report()
