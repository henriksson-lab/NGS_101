#!/usr/bin/env python3
"""Construct the local source-qualified graph and check original transcriptions."""
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]
import chem
from checks import Check, Source, have
from chemdraw import revcomp
from seqprimers import locate
from storage import sources_root
graph = chem.protocol_graph()
check = Check()
plan = graph.sequencing['loaded_library']
check('Source forward and indexed reverse boundaries survive recovery',
      (plan.library.top().startswith(chem.PSEUDO_FWD.top),
       plan.library.top().endswith(revcomp(chem.il.P7))), (True, True))
check('Both non-nucleotide spacers remain on the PCR input circle',
      sum('iSp18' in part.name for part in graph.materials['circle_product'].chemical_state.linear), 2)
check('PCR library copies the DNA arc and excludes both spacers',
      sum('iSp18' in part.name for part in plan.library), 0)
check('Read 1 compatibility begins at the stop-defined insert',
      locate(plan.library, chem.READ1).reads_from, chem.STOP_INSERT.name)
check('The archive establishes a single biological read and leaves instrument cycles open',
      (plan.acquired_roles, dict(plan.read_lengths)), (('Read 1',), {}))
source = Source(sources_root() / HERE.parent.name / "nature13802_PMC4224642.xml.txt",
                "Pseudo-seq published author manuscript PMC4224642 Library Preparation")
if have(check, source):
    text = source.path.read_text()
    for oligo in chem.oligos():
        name, modified = oligo.split(" — 5′-", 1)
        modified = modified.removesuffix("-3′")
        check(name + " exact modified source string", modified in text)
check.report()
