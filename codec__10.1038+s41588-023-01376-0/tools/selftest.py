#!/usr/bin/env python3
"""Compare the representative CODEC oligos with original Supplementary Table 5."""
import re
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))
from storage import data_root
import chem as C
from build_page import render
from checks import Check, Source, have
from presentation_audit import Presentation, placeholder_outputs, sequencing_end_problems
from readout_order import early_output_views
check = Check()
root = data_root()
src = Source(root / "sources" / HERE.parent.name / "s41588-023-01376-0_supp_41588_2023_1376_MOESM1_ESM.pdf.txt",
             "Original CODEC Supplementary Table 5; tools/get_sources.py --slugs " + HERE.parent.name)
if have(check, src, label="original Supplementary Table 5"):
    text = src.path.read_text()
    text = text[text.index("Supplementary Table 5."):]
    compact = re.sub(r"\s+", "", text)
    for name, seq in (("LD4-adap5-1", C.CODEC_ADAP5_1[:-1] + "*T"),
                      ("LD4-adap7-1", C.CODEC_ADAP7_1[:-1] + "*T"),
                      ("LD4-brid5-1", "P-" + C.CODEC_BRID5_1),
                      ("LD4-brid7-1", "P-" + C.CODEC_BRID7_1)):
        check(name + " original complete modified ordering sequence", name + seq in compact)
    # Independent transcription boundary: this local output window must retain
    # the original bridge7 orientation, even while global linkage is unresolved.
    segments=list(C.FINAL_LIBRARY)
    first=next(i for i,seg in enumerate(segments) if seg.feature==C.SID7_FEATURE)
    last=next(i for i,seg in enumerate(segments) if seg.name=="Read 2 primer site reverse complement")
    region="".join(seg.top for seg in segments[first:last+1])
    check("final SID7/UMI/Read2rc region preserves original bridge7 orientation",
          "LD4-brid7-1P-"+region in compact)
    strand = C.FINAL_LIBRARY.top()
    left_arm = strand[:len(C.CODEC_ADAP5_1)]
    right_arm = C.revcomp(strand[-len(C.CODEC_ADAP7_1):])
    for stock, arm in (('LD4-adap5-1', left_arm), ('LD4-adap7-1', right_arm)):
        check(stock + ' fixed outer arm matches the color-matched Fig. 1b',
              stock + arm[:-1] + '*' + arm[-1] in compact)
graph = C.protocol_graph()
amplicon = graph.materials['amplified'].state
check('Linked product reference is carried through PCR, both cleanups and the sequencing plan',
      [graph.materials[key].state is amplicon for key in ('first_pcr_eluate', 'library', 'loaded_library')],
      [True, True, True])
check('The sequencing reference is the PCR product', graph.sequencing['loaded_library'].library is amplicon, True)
check('The open readout preserves the SPM commercial ER/AT paired-end acquisition',
      graph.sequencing['loaded_library'].read_lengths, {'Read 1': 260, 'Read 2': 260})
page = render()
presentation = Presentation()
presentation.feed(page)
presentation.close()
check('The visible production route reaches the retained sequencing state before handling',
      [diagram['sequencing_endpoint'] for _, diagram in presentation.open_workflows()], ['true'])
check('The visible sequencing library matches both produced physical ends', sequencing_end_problems(page), [])
check('The sequencing readout follows production', early_output_views(page), ())
check('The open reaction outputs contain known sequence', placeholder_outputs(page), [])
check.report()
