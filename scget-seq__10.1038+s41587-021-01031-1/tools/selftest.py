#!/usr/bin/env python3
from pathlib import Path
import sys
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import scget_seq as P
from checks import Check, Source, have
from storage import sources_root
c=Check();c.section("scGET-seq source transcription")
c("Tn5ME-A.1",P.TN5MEA1,"TCGTCGGCAGCGTCTCCGATCTCGTACTAGAGATGTGTATAAGAGACAG")
c("TnHME-A.4",P.TNHMEA4,"TCGTCGGCAGCGTCTCCGATCTTAAGGCGAAGATGTGTATAAGAGACAG")
c("two identifiers stay distinct",[s.feature.role for s in P.FINAL_LIBRARY if s.feature],["cell_barcode","feature_barcode","sample_index"])
c("First PCR copy complements the indexed final-library reference",
  P.index_first_copy().product().top().upper(), P.FINAL_LIBRARY.bottom()[::-1].upper())
guide = Source(sources_root() / H.parent.name / 'CG000168_ChromiumSingleCell_ATAC_ReagentKits_UserGuide_RevC.pdf.txt',
               '10x Chromium ATAC v1 CG000168 Rev C, Appendix p. 49')
if have(c, guide):
    appendix = ''.join(guide.path.read_text().split())
    gel_bead = '-'.join(part.top for part in P.GEL_BEAD).replace('B', 'N')
    index_primer = '-'.join(part.top for part in P.SI_INDEX_PRIMER)
    c('Rev C printed gel-bead oligo', gel_bead in appendix, True)
    c('Rev C printed forward sample-index PCR primer', P.SI_PRIMER_B + '-3' in appendix, True)
    c('Rev C printed reverse sample-index primer family', index_primer in appendix, True)
c.report()
