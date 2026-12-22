#!/usr/bin/env python3
from pathlib import Path
import sys,re
from xml.etree import ElementTree
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import methyl_hic as M
from checks import Check,Source,have
from storage import sources_root
c=Check()
s=Source(sources_root()/"methyl-hic__10.1038+s41592-019-0502-z"/"s41592-019-0502-z_41592_2019_502_MOESM1_ESM.pdf.txt","Published MOESM1 bulk sonication/inactivation instructions")
if have(c,s,label="published bulk protocol"):
 text=s.path.read_text()
 enzyme=re.search(r"Inactivate (DpnII) by incubating",text)
 c("published inactivation enzyme",M.DIGEST.enzyme.name,enzyme.group(1))
 cycles=re.search(r"For PE 2x(\d+)",text)
 c("bulk PE read-length reference",M.BULK_READ_NT,int(cycles.group(1)))
graph = M.protocol_graph()
c('The sample and the independently sheared lambda use the same adapter stock',
  (graph.steps['adapter_ligation'].inputs[1].material, graph.steps['adapt_lambda'].inputs[1].material),
  ('adapter', 'adapter'))
c('The conversion spike carries the separately adapted lambda molecules',
  (graph.steps['adapt_lambda'].inputs[0].material, graph.steps['convert'].inputs[1].material),
  ('lambda_fragments', 'lambda'))
archive = Source(sources_root()/H.parent.name/'sra-SRR7770795-full.xml',
                 'Original matched SRX4626250 archive experiment package')
if have(c, archive):
 root = ElementTree.parse(archive.path)
 original_files = [entry.get('filename') for entry in root.findall('.//RUN/SRAFiles/SRAFile')
                   if entry.get('supertype') == 'Original']
 c('Archive original filenames preserve the three matched mate pairs',
   original_files, [f'{stem}.R{mate}.fastq.bz2' for stem in M.ARCHIVE_ORIGINAL_STEMS for mate in (1, 2)])
reaction_strand = graph.materials['convert_out'].state.strands['contact']
eluate_strand = graph.materials['conversion_eluate'].state.strands['contact']
reaction_junction = next(segment for segment in reaction_strand.segs if segment.name == M.CONVERTED_JUNCTION)
eluate_junction = next(segment for segment in eluate_strand.segs if segment.name == M.CONVERTED_JUNCTION)
c('column recovery keeps the converted contact sequence', eluate_junction.top, reaction_junction.top)
c('the selected contact contains a sulphonated intermediate',
  'sulphonated deoxyuridine' in reaction_junction.note, True)
c('the column eluate contact carries plain deoxyuridine',
  eluate_junction.note, 'Selected unprotected junction; U denotes deoxyuridine')
selection = graph.steps['size_selection']
c('Second AMPure selection receives the first retained supernatant',
  selection.inputs[0].material, 'size_selection_supernatant')
retained = graph.materials['size_selection_supernatant'].state
selected = graph.materials['size_selection_out'].state
c('Double AMPure selection carries the same representative duplex across both fractions',
  selected is retained, True)
c('Final library preserves the amplified contact and adapter junction intervals',
  tuple(selected.strands['top'].segs),
  tuple(graph.materials['amplified'].state.strands['top'].segs))
c('Pooling receives the retained duplex and the QC measurements',
  tuple(entry.material for entry in graph.steps['balance_sequencing_pool'].inputs),
  ('library_for_pool', 'sequencing_balance', 'final_qc_measurements'))
c('The retained library still carries the selected duplex after QC allocation',
  graph.materials['library_for_pool'].state is selected, True)
c('Balanced pooling retains the selected contact duplex',
  graph.materials['sequencing_pool'].state is selected, True)
clusters = graph.materials['clustered_library'].state
c('The pooled library generates the clustered template used for sequencing',
  (graph.steps['generate_clusters'].inputs[0].material,
   graph.steps['sequence_pool'].inputs[0].material,
   graph.materials['sequenced_library'].state is clusters),
  ('sequencing_pool', 'clustered_library', True))
c('Sequence window carried into the clustered template matches the readout',
  tuple(clusters.strands['cluster template'].segs),
  tuple(graph.sequencing['sequenced_library'].library))
c.report()
