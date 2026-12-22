#!/usr/bin/env python3
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
import seqprimers as sp
from checks import Check

check = Check()
graph = chem.protocol_graph()
check("PHAGE-ATAC graph is publishable", graph.publication_problems(), [])
check("EF91 3' end is the EF79 FR3 handle", chem.HANDLE in chem.EF79, True)
spans = sp.feature_spans(chem.PDT_LIBRARY, chem.PRIMERS, chem.READ_LENGTHS)
check("Read 2 reads the FR3 handle then the CDR3 (Supplementary Table 4)",
      [(s.feature.id, s.read) for s in spans if s.feature.id == "phage_clone"],
      [("phage_clone", "Read 2")])
check.report()
