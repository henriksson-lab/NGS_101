#!/usr/bin/env python3
"""Oligo transcriptions and the original sample’s inferred production route."""
from pathlib import Path
import re
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
from storage import data_root
from checks import Check,Source,have
import pro_cap as chem
check=Check()
b=data_root()/'sources'/HERE.parent.name
source=Source(b/'PMC5502525_PMC5502525.xml.txt','Mahat2016 Table1 comparator, not assigned historical2013 reagents')
if have(check,source,label='later2016 original comparator table'):
 text=re.sub(r'\s+','',source.path.read_text())
 check('complete comparator RA3 including inverted-dT block',chem.RA3_2016+'-/InverteddT/' in text,True)
 check('complete comparator RA5 RNA',chem.RA5_2016 in text,True)
 check('complete comparator RTP',chem.RTP_2016 in text,True)
 check('complete comparator RP1',chem.RP1_2016 in text,True)
 check('complete comparator RPI-n family',chem.RPI_2016 in text,True)
vendor = Source(b / 'illumina_OligoSeqsSmallRNA.htm.txt', 'Illumina 1000000002694 v22')
if have(check, vendor, label='Small RNA v1 and v1.5 vendor oligo table'):
    text = vendor.path.read_text()
    for title, order in (
        ('5′ RNA Adapter', chem.ADAPTER_5.top),
        ('Small RNA v1.5 3′ Adapter', '/5rApp/' + chem.ADAPTER_3_REGION.top + '/3ddC/'),
        ('RT Primer', chem.RT_PRIMER.top()),
        ('Small RNA PCR Primer 1', chem.RT_PRIMER.top()),
        ('Small RNA PCR Primer 2', chem.PCR_PRIMER_2.top()),
        ('Small RNA Sequencing Primer', chem.SEQ_PRIMERS[0].seq),
    ):
        check(f'vendor order for {title}', bool(re.search(
            re.escape(title) + r"\s+5['′] " + re.escape(order) + r"\s", text)), True)
graph = chem.protocol_graph()
ap = graph.materials['dephosphorylated_rna'].state
tap = graph.materials['cap_selected_rna'].state
linked = graph.materials['five_prime_product'].state
check('AP and TAP expose a phosphate only on the selected cap-origin class',
      (ap.strands['cap-origin RNA'].mod5, tap.strands['cap-origin RNA'].mod5),
      ('cap', 'P'))
check('The possible uncapped 5′-OH class remains separate through 5′ ligation',
      tuple(scene.strands['possible uncapped RNA'].mod5 for scene in (ap, tap, linked)),
      ('OH', 'OH', 'OH'))
stock = graph.materials['three_prime_adapter'].state.strands['v1.5 3′ adapter']
ligated = graph.materials['three_prime_product'].state.strands['3′-ligated RNA']
check('First ligation seals the inferred v1.5 donor and retains its distal block',
      (stock.mod5, stock.mod3, ligated.segs[-1], ligated.mod3),
      ('rApp', 'ddC', chem.ADAPTER_3_REGION, 'ddC'))
plan = graph.sequencing['purified_library']
library = graph.materials['purified_library'].state
check('PCR and PAGE supply both ends of the sequencing library',
      (plan.library, library.top()),
      (library, 'AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGACGATC'
                '[cap-origin nascent RNA]ATCTCGTATGCCGTCTTCTGCTTG'))
check('Inferred Read 1 enters the insert immediately after the 5′ adapter',
      chem.sp.locate(library, chem.SEQ_PRIMERS[0]).end,
      len(library.segments[0]) + len(library.segments[1]))
check.report()
