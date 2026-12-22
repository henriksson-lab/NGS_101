#!/usr/bin/env python3
"""Original-source checks for i-BLESS declarations and restored reaction order."""
import re
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
from storage import data_root
from checks import Check, Source, have
import chem
c = Check()
graph = chem.protocol_graph()
proximal = graph.materials['proximal_labelled'].state.strands['proximal_path'].segs
closed = graph.materials['dual'].state
c('proximal hairpin is retained between the opposite genomic strands',
  ''.join(segment.top for segment in proximal[1:-1]), chem.BLESS_PROXIMAL)
c('the two printed hairpins cap opposite ends of the circular capture molecule',
  (closed.left_adapter, closed.right_adapter), (chem.BLESS_PROXIMAL, chem.BLESS_DISTAL))
bundle = data_root() / 'sources' / HERE.parent.name
paper = Source(bundle / 'article.xml.txt', 'Original i-BLESS Methods')
supp = Source(bundle / 'supplement.pdf.txt', 'Original i-BLESS Supplementary Table 4')
if have(c, paper, supp, label='Original i-BLESS sources'):
    text = paper.path.read_text()
    table = supp.path.read_text().split('Supplementary Table 4.', 1)[1]
    letters = re.sub(r'[^A-Z]', '', table.replace('[Phos]', '').replace('[BtndT]', 'T'))
    c('all four whole published oligos are molecular graph inputs',
      all(seq in letters for seq in (chem.BLESS_PROXIMAL, chem.BLESS_DISTAL, chem.BLESS_PCR_PROXIMAL, chem.BLESS_PCR_DISTAL)) and
      all(chem.protocol_graph().materials[name].state is not None for name in ('proximal_adapter', 'distal_adapter', 'insert_forward', 'insert_reverse')))
    c('proximal biotin and both terminal phosphate modifications retained',
      table.count('[Phos]') == 2 and '[BtndT]' in table and '/iBiodT/' in chem.oligos()[0])
    steps = list(chem.protocol_graph().steps)
    c('source two sonications remain separated by DNA recovery',
      'once again fragmented by sonication' in text and
      steps.index('initial_sonication') < steps.index('recover_dna') < steps.index('fragment') < steps.index('capture'))
    c('source insert PCR and purification precede XhoI',
      'Purified PCR products were subsequently treated with XhoI' in text and
      steps.index('linearize') < steps.index('insert_pcr') < steps.index('purify_insert') < steps.index('trim_tags'))
    c('XhoI cleavage retains both reported 11-base tags',
      f"({chem.BLESS_PROXIMAL_READ_TAG} and {chem.BLESS_DISTAL_READ_TAG}, respectively)" in text)
    c('source paired 75-base acquisition stays distinct from index configuration',
      '2 × 75' in text.replace('\u2009', ' ') and chem.READ_LENGTHS == {'Read 1': 75, 'Read 2': 75})
manual = Source(bundle / 'ThruPLEX-DNA-seq-Kit-Manual-QAM-108-003-updated-9_16_16.pdf.txt', 'Original September 2016 ThruPLEX guide')
if have(c, manual, label='Contemporaneous kit reference'):
    text = manual.path.read_text()
    c('guide stem-loop mechanism replaces inherited dA/Y-adapter endpoint',
      'stem-loop adaptors with blocked 5’ ends' in text and 'leaving a nick at the 3’ end' in text and
      chem.FINAL_LIBRARY.top().startswith(chem.il.P5) and
      chem.FINAL_LIBRARY.top().endswith(chem.revcomp(chem.il.P7)))
    c('guide reagent indexes do not silently define study index cycles',
      'only the first 6 bases of the 8nt sequence will be sequenced' in text and
      'dual indexes are 8nt long' in text and not any('Index' in key for key in chem.READ_LENGTHS))
graph = chem.protocol_graph()
for key in ("kit_ready", "kit_ligated", "kit_extended"):
    state = graph.materials[key].state
    strands = state.strands.values() if hasattr(state, "strands") else (state,)
    c(key + " carries both full tagged intervals",
      any(chem.BLESS_PROXIMAL_READ_TAG in ''.join(part.top for part in getattr(strand, 'segs', getattr(strand, 'segments', strand)))
          and chem.revcomp(chem.BLESS_DISTAL_READ_TAG) in ''.join(part.top for part in getattr(strand, 'segs', getattr(strand, 'segments', strand)))
          for strand in strands), True)
c('Final amplified product and retained library share the guide-supported physical ends',
  graph.materials["kit_indexed"].state.top(), graph.sequencing["library"].library.top())
c('Guide-derived paired read and candidate i7 contacts land',
  chem.sp.verify(chem.FINAL_LIBRARY, chem.SEQ_PRIMERS,
                 required_roles=chem.ACQUIRED_ROLES + ("Index 1 (i7)",)), [])
c.report()
