#!/usr/bin/env python3
"""Optional transcription checks against original pex2423v1 attachment."""
from pathlib import Path
import sys
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
from checks import Check,Source,have
from storage import sources_root
import chem as P
from build_page import render
from chemdraw import revcomp
from chemistry_validation import Status, check_graph
from presentation_audit import measure, sequencing_end_problems
from readout_order import early_output_views
from tagmentation import check_canonical_gapped_duplexes
c=Check()
s=Source(sources_root()/H.parent.name/'3b3ac9309196696067b340eb.xlsx.txt','LiMCA pex2423v1 original attached LiMCAOligos workbook')
if have(c,s,label='LiMCA original oligos'):
 text=s.path.read_text()
 for name,seq in [('META20_1',P.META20_1),('META20_2',P.META20_2),('META40_1',P.META40_1),('META40_4',P.META40_4),('ME19',P.ME19),('UDP5example',P.UDP5),('UDP7example',P.UDP7),('sourceTSO',P.TSO_DNA+'rGrG+G')]:c(name+' matches original workbook',seq in text,True)
dipc = Source(sources_root() / H.parent.name / '41594_2019_205_MOESM1_ESM.pdf.txt',
              'Tan 2019 Dip-C Supplementary Note 3')
if have(c, dipc, label='Dip-C transfer duplex'):
 comparison = P.dipc_meta_adapter()
 c('Dip-C comparison matches the full transfer order and paired companion in Note 3',
   all(sequence in dipc.path.read_text() for sequence in
       (comparison.strands['transfer'].text(), '/5Phos/' + P.ME19)), True)
metatac = Source(sources_root() / H.parent.name / 'pnas.2206450119.sd01.xlsx.txt',
                 'METATAC Dataset S1, METATAC Oligos sheet')
if have(c, metatac, label='METATAC Dataset S1'):
 text = metatac.path.read_text()
 c('METATAC transposon, 19bp-ME and first-PCR orders match Dataset S1',
   all(row in text for row in ("5'-[META sequence]-" + P.METATAC_ME_TRANSFER + "-3'",
                               "5'-/phos/-" + P.ME19 + "-3'",
                               "5'-[META sequence]-" + P.METATAC_PCR_ME + "-3'",
                               "META16-2\tCTCGGCGA TAAA",
                               "5'-" + P.METATAC_ADP1_ARM + "-[cell barcode]",
                               "5'-" + P.METATAC_ADP2_ARM + "-[cell barcode]")), True)
c('LiMCA META20 3′ ends equal the METATAC first-PCR mosaic interval',
  P.META20_1.endswith(P.METATAC_PCR_ME) and P.META20_2.endswith(P.METATAC_PCR_ME), True)
dm_orders = Source(s.path.with_name('topgen-n321-n322.html.txt'), 'Topgen VAHTS Set 4 and Set 5 order records')
if have(c, dm_orders):
 text = dm_orders.path.read_text()
 for primer, index in ((P.DM5_PRIMER, 'i5'), (P.DM7_PRIMER, 'i7')):
  printed = primer.top()[:-1].replace('N' * 8, f'[{index}]') + '-s-T'
  c(f'{primer.name} matches the two distributor kit entries', text.count(printed), 2)
g=P.protocol_graph()
pcr=g.steps['meta_pcr']
ports=tuple(port.material for port in pcr.inputs if port.role is P.I.STRUCTURAL)
c('META20 PCR continues with primers carried from its initial extension',
  tuple(g.producer_of(port).id for port in ports),('meta_extend','meta_extend'))
extension_ports=tuple(port.material for port in g.steps['meta_extend'].inputs if port.role is P.I.STRUCTURAL)
c('META20 opposing roles enter extension from one pool inventory',
  tuple(g.producer_of(port).id for port in extension_ports),('meta20_roles','meta20_roles'))
c('META20 is a pool, without a single-species geometry claim',pcr.geometry.symmetric_species,False)
meta40 = g.materials['meta40_pcr_out'].chemical_state
native_dna = g.sequencing['dna_library'].library
carried = {'Representative META40 primer arm', 'Representative META20 tag',
           'Shared 13 bases of mosaic end', "Opposite META40 primer arm'",
           "Opposite META20 tag'", "Opposite shared 13 mosaic bases'"}
c('Nuclear indexing retains the copied META40 arm, tag and shared mosaic interval',
  tuple((part.name, part.top) for part in native_dna if part.name in carried),
  tuple((part.name, part.top) for part in meta40 if part.name in carried))
c('Nuclear readout includes carried sequence intervals on both sides',
  {part.name for part in native_dna if part.name in carried}, carried)
candidate_sites = tuple(P.sp.locate(native_dna, primer) for primer in P.DNA_CANDIDATE_PRIMERS)
c('Candidate sequencing contacts enter the opposing technical tags',
  tuple((site.strand, site.end - site.start, site.reads_from) for site in candidate_sites),
  (('bottom', 33, 'Representative META20 tag'), ('top', 34, "Opposite META20 tag'")))
dm_geometry = g.steps['dna_index'].geometry
c('The DM primer families match the two printed META40 contacts',
  (dm_geometry.forward_hit.end - dm_geometry.forward_hit.start,
   dm_geometry.reverse_hit.end - dm_geometry.reverse_hit.start), (33, 32))
c('The copied nuclear product preserves the inferred primer termini and molecular features',
  [claim.status for claim in check_graph(g) if claim.target == 'dna_index' and
   claim.question == P.MolecularRelation.PCR_PRODUCT.value], [Status.CONDITIONAL])
c('The nuclear family has fixed P5 and P7 ends and two unresolved 8-base index members',
  (native_dna.segments[0].top, native_dna.segments[-1].top,
   tuple(p.top for p in native_dna if p.feature in (P.CELL_INDEX, P.CELL_INDEX_OTHER))),
  (P.il.P5, revcomp(P.il.P7), ('N' * 8, 'N' * 8)))
c('The retained nuclear duplex shown at readout is the DM-indexed product',
  tuple(g.materials['dna_library'].state.strands['top'].segs), tuple(native_dna))
tagged = g.materials['rna_tag_out'].state
check_canonical_gapped_duplexes(tagged)
c('TD502 representative product has two transferred strands and their short complements',
  tuple(tagged.strands), ('s5 strand', 's7 strand', 'left short adapter', 'right short adapter'))
indexed = g.materials['rna_index_out'].chemical_state
rna = g.sequencing['rna_library']
c('the retained RNA product has the complete common P5 and P7 ends',
  (indexed.segments[0].top, indexed.segments[-1].top), (P.il.P5, revcomp(P.il.P7)))
c('the readout uses the same indexed RNA library provided by PCR', tuple(rna.library), tuple(indexed))
c('RNA index physical widths and sequencing acquisition stay distinct',
  (len(P.RNA_I5_PRIMER.segments[1]), len(P.RNA_I7_PRIMER.segments[1]), rna.acquired_roles),
  (10, 10, ('Read 1', 'Read 2')))
page = render()
c('Both open production routes reach their retained libraries before readout',
  ([route['end'] for route in measure(page)['visible_workflow_routes']], early_output_views(page)),
  (['rna_library', 'dna_library'], ()))
c('Both libraries have source-supported fixed outer sequences in the open readout',
  sequencing_end_problems(page), [])
c.report()
