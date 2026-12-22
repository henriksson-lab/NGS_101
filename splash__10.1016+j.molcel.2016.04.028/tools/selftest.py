#!/usr/bin/env python3
"""Guard the reaction order read from Aw et al. JoVE 2017 sections 5–9."""
import sys
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
from storage import data_root

from checks import Check, Source, have
import chem

check = Check()
bundle=data_root()/"sources"/"splash__10.1016+j.molcel.2016.04.028"
source=Source(bundle/"1-s2.0-S1097276516301046-mmc1.pdf.txt",chem.DEFINITION.doi)
if have(check,source,label="original 2016 supplemental oligos"):
    text=source.path.read_text()
    check("original Supplemental Experimental Procedures adapter",re.search(r"3’ adapter primer sequence\. 5'-([ACGT]+)-3'",text)[1],chem.RNA_LINKER)
    from splash_oligos import RT_LEFT,RT_MIDDLE,RT_RIGHT
    primer=re.search(r"5'AGATCGGAAGAGC.*?-3'",text,re.S)[0]
    check("original two-spacer RT primer",re.sub(r"\s+","",primer)[2:-3],RT_LEFT+"/iSp18/"+RT_MIDDLE+"/iSp18/"+RT_RIGHT)
graph = chem.protocol_graph()
plan = graph.sequencing["loaded_library"]
cycle = graph.materials["circle_cleanup_out"].state
library, indexed_copy = chem.library_copies(cycle, chem.UNIVERSAL, chem.INDEXED)
check("the forward copy crosses the circle closure without copying either spacer",
      (any("spacer" in part.name for part in library), indexed_copy.anneal_nt), (False, 24))
check("both reference PCR ends reach the retained library",
      (plan.library.top().startswith(chem.UNIVERSAL_PCR_PRIMER),
       plan.library.top().endswith(chem.revcomp(chem.INDEX1_PCR_PRIMER))),
      (True, True))
check("the paired reads face the chimera and the linker respectively",
      tuple(chem.sp.locate(plan.library, p).reads_from for p in plan.primers[:2]),
      ("Antisense copy of linked RNA (length varies per molecule)'", "Copied RNA linker"))
check("gel recovery and final loading preserve the PCR duplex",
      graph.materials["loaded_library"].state, graph.materials["library_library"].state)
check.report()
