#!/usr/bin/env python3
"""Construct the local source-qualified graph and check original transcriptions."""
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from checks import Check, Source, have
from illumina import P5, P7
from chemdraw import revcomp
from seqprimers import locate
from storage import sources_root
graph = chem.protocol_graph()
check = Check()
plan = graph.sequencing['library_pe75']
check('Reciprocal PCR produces the two library ends',
      (plan.library.top().startswith(P5), plan.library.top().endswith(revcomp(P7))), (True, True))
check('MiSeq reads enter the two preserved fragment boundaries',
      [(site.strand, site.reads_from) for site in (locate(plan.library, p) for p in plan.primers)],
      [('bottom', chem.FRAGMENT.name), ('top', chem.FRAGMENT.name)])
check('MiSeq pooling carries forward the same PCR duplex',
      graph.materials['library_pe75'].state, graph.materials['pcr_library'].state)
check('Independent SR50 library does not inherit the MiSeq example kit assignment',
      graph.sequencing['library_sr50'].library, None)
source = Source(sources_root() / HERE.parent.name / "nar_gkw547_supp_supp_gkw547_nar-00545-met-k-2016-File008.doc.txt",
                "Marchand2016 original supplementary Table S2 run-type key")
if have(check, source):
    import re
    text = "".join(source.path.read_text().split())
    key = re.search(r"SR(\d+)=singleread(\d+)nt,PE2\*(\d+)=paired-end2times(\d+)nt", text)
    if key:
        plans = graph.sequencing
        check("SR acquisition from the published Table S2 key", dict(plans["library_sr50"].read_lengths),
              {"Read 1": int(key.group(2))})
        check("paired acquisition from the published Table S2 key", dict(plans["library_pe75"].read_lengths),
              {"Read 1": int(key.group(4)), "Read 2": int(key.group(4))})
    else:
        check("published Table S2 run key remains identifiable", False)
check.report()
