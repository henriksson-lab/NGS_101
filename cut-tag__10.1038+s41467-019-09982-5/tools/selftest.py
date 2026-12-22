#!/usr/bin/env python3
"""Check complete loaded oligos against the cited original, including phosphate."""
from pathlib import Path
import re
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from storage import data_root
from checks import Check, Source, have
import cut_tag

check = Check()
bundle = data_root() / 'sources' / HERE.parent.name
source = Source(bundle / 'PMC4248319_PMC4248319.xml.txt',
                'Picelli2014 doi:10.1101/gr.177881.114; ref/MANIFEST.md')
if have(check, source, label='Picelli transposome assembly original'):
    original = re.sub(r'\s+', '', source.path.read_text())
    check('complete source ME-A', '5′-' + cut_tag.ME_A + '-3′' in original, True)
    check('complete source ME-B', '5′-' + cut_tag.ME_B + '-3′' in original, True)
    check('complete source MErev with phosphate',
          '5′-[phos]' + cut_tag.ME_REVERSE + '-3′' in original, True)
source = Source(bundle / '41586_2015_BFnature14590_MOESM36_ESM.xlsx.txt',
                'doi:10.1038/nature14590 original MOESM36; catalogue/extra_sources.tsv')
if have(check, source, label='cited original custom-primer workbook'):
    rows = [line.split('\t') for line in source.path.read_text().splitlines()]
    for family, primer in (('v2_Ad1.', cut_tag.P5_POOL), ('v2_Ad2.', cut_tag.P7_POOL)):
        sequences = [row[1] for row in rows if len(row) > 1 and row[0].startswith(family)]
        before, after = primer.top().split('N' * 8)
        check(f'{family} complete printed family architecture',
              bool(sequences) and all(len(seq) == len(before) + 8 + len(after)
                                      and seq.startswith(before) and seq.endswith(after)
                                      for seq in sequences), True)
graph = cut_tag.protocol_graph()
check('Extraction carries the same gapped fragment class into gap filling',
      graph.materials['recovered_dna'].state, graph.materials['gapped_ab'].state)
check('PCR receives the same mix and primers carried through gap filling',
      tuple(p.material for p in graph.steps['pcr'].inputs[1:]),
      graph.steps['gap_fill'].outputs[1:])
plan = graph.sequencing['submitted_pool']
check('Selected bulk library has the flow-cell ends in both orientations',
      (plan.library.top()[:len(cut_tag.il.P5)], plan.library.top()[-len(cut_tag.il.P7):]),
      (cut_tag.il.P5, cut_tag.il.P7_RC))
check('Only the i7 position is a sample identifier',
      tuple(part.feature.id for part in plan.library if part.feature), ('sample_index_i7',))
hits = tuple(cut_tag.sp.locate(plan.library, primer) for primer in plan.primers)
check('Paired footprints enter the insert at opposite genomic flanks',
      tuple((hit.strand, hit.reads_from) for hit in hits),
      (('bottom', 'A-side genomic flank'), ('top', 'B-side genomic flank')))
check.report()
