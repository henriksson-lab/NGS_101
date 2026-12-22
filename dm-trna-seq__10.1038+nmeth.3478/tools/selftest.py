#!/usr/bin/env python3
"""Transcription checks against the defining original, not the rendered model."""
from pathlib import Path
import re
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from storage import data_root
from checks import Check, Source, have
import chem
from chemdraw import revcomp
from readout_order import early_output_views
from seqprimers import locate
from build_page import render_page

check = Check()
bundle = data_root() / 'sources' / HERE.parent.name
source = Source(bundle / 'nmeth.3478_PMC4624326.xml.txt',
                'doi:10.1038/nmeth.3478; ref/MANIFEST.md')
if have(check, source, label='defining Methods original'):
    original = re.sub(r'\s+', '', source.path.read_text())
    check('complete RNA starter including 3-prime block',
          chem.RNA_SEQUENCE + '/3SpC3/' in original, True)
    check('complete multiplex PCR primer', chem.DM_FORWARD.top in original, True)
    reverse = chem.REVERSE_PARTS[0].top + 'BARCODE' + chem.REVERSE_PARTS[-1].top
    check('complete indexed PCR primer with source placeholder', reverse in original, True)
katibah = Source(bundle / '1412842111_pnas.201412842SI.pdf.txt',
                 'Katibah et al. 2014 PNAS SI; ref/MANIFEST.md')
if have(check, katibah, label='cited Katibah 2014 SI Methods'):
    original = re.sub(r'\s+', '', katibah.path.read_text())
    check('cited preparation prints the same blocked RNA starter',
          chem.RNA_SEQUENCE + '/3SpC3/' in original, True)
    check('cited preparation prints the same two PCR primers',
          (chem.DM_FORWARD.top in original,
           chem.REVERSE_PARTS[0].top + 'BARCODE' + chem.REVERSE_PARTS[-1].top in original),
          (True, True))
    check('cited preparation states a 42-nt DNA primer', '42-ntDNAprimer' in original, True)
graph = chem.protocol_graph()
plan = graph.sequencing['library']
check('The retained library carries both source PCR outer ends',
      (plan.library.top().startswith(chem.DM_FORWARD.top),
       plan.library.top().endswith(revcomp(chem.REVERSE_PARTS[0].top))),
      (True, True))
read1 = locate(plan.library, chem.READ1_FOOTPRINT)
check('The matching Read 1 footprint enters the tRNA-derived interval',
      read1 is not None and 'tRNA-derived' in read1.reads_from, True)
check('The open readout follows both forms of the molecular workflow',
      early_output_views(render_page()), ())
check.report()
