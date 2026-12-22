#!/usr/bin/env python3
import json
from pathlib import Path
import sys
H=Path(__file__).resolve().parent; sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import snrandom_seq as M
from build_page import render
from checks import Check, Source, have
from presentation_audit import measure, sequencing_end_problems
from readout_order import early_output_views
from storage import sources_root
c=Check(); c.section("snRandom-seq source transcription")
c("block primer",M.BLOCK_PRIMER,"GAGAATGTGAGTGAAGATGTATGGTGANNNNNNN")
c("acrydite bead anchor",M.BEAD_ANCHOR_WRITTEN,"/5Acryd/ATTATATATATUGTGAGTGATGGTTGAGGATGTGTGGAGATA")
c("bead oligo published T tract",M.barcode_parts()[-1].top,"TTTTTTTTTTTTTTTTTTTT")
c("PCR primer1",M.PCR1,"GGAGTTGGAGTGAGTGGATGAGTGATG")
c("PCR primer2",M.PCR2,"GTGAGTGATGGTTGAGGATGTGTGGAGATA")
graph = M.protocol_graph()
c('The blocked nuclear state retains the printed primer before the genomic copy',
  ''.join(part.top for part in graph.materials['blocked'].state.strands['blocked_copy'].segs[:2]),
  M.BLOCK_PRIMER)
release = graph.steps['release_droplet_templates']
primer = graph.materials['released_bead_primer'].state
c('Barcode extension takes the released primer and co-present dA-tailed cDNA',
  tuple(port.material for port in graph.steps['bead_extend'].inputs[:2]), release.outputs)
c('The drawn released primer retains the PCR handle after the unresolved cleavage site',
  (primer.segments[0].is_role_token(), primer.segments[1].top), (True, M.PCR2))

library = graph.sequencing["sequencing_stock"].library
c("cell barcode length", sum(len(part) for part in library if part.feature and part.feature.role == "cell_barcode"), 30)
c("UMI length", sum(len(part) for part in library if part.feature and part.feature.role == "umi"), 8)
c("The retained library preserves the full selected cDNA amplicon",
  tuple(library)[2:-4], tuple(graph.materials["endprep_input"].chemical_state))
tail_position = next(i for i, part in enumerate(library) if 'Variable extra dA-tail-derived sequence' in part.name)
c('The retained cDNA distinguishes bead T20 from any copied dA-tail bases',
  (library.segments[tail_position - 1].top, library.segments[tail_position].is_role_token()),
  ('T' * 20, True))
c("End preparation consumes the input retained after analytical sampling",
  graph.steps["endprep"].inputs[0].material, "endprep_input")
c("The loading step receives the retained library, the matched sequencer and both final measurements",
  tuple(port.material for port in graph.steps["load_mouse_liver_library"].inputs),
  ("retained_after_final_qc_allocation", "mouse_liver_novaseq", "final_qubit_result", "final_qsep_result"))
c("The same cDNA molecules carry through final cleanup and loading",
  graph.materials["library"].state is graph.materials["sequencing_stock"].state, True)
reference = M.single_index_reference(library)
c("The two stock-family reference arms support all three candidate contacts",
  [p.role for p in M.SINGLE_INDEX_CONTACTS if M.sp.locate(reference, p)],
  ["Read 1", "Read 2", "Index 1 (i7)"])
c("The library ends are the inferred standard P5 and P7 adapter ends",
  (library.top().startswith(M.PRIMER_MIX3_P5), library.top().endswith(M.SINGLE_INDEX_RIGHT),
   library.segments[0].inferred, library.segments[-1].inferred), (True, True, True, True))
metadata = Source(sources_root() / H.parent.name / 'gsa_CRX737303_CRR820073_search.json',
                  'Official GSA matched experiment and run metadata')
if have(c, metadata, label='Matched mouse-liver GSA metadata'):
    result = json.loads(metadata.path.read_text())
    records = {record['id']: record['attrs'] for record in result['result']['data']['data']}
    experiment = records[M.GSA_EXPERIMENT]
    c('GSA identifies the paired mouse-liver NovaSeq library',
      (records[M.GSA_RUN]['Experiment'], experiment['BioSample'], experiment['Title'],
       experiment['Taxon'], experiment['LibLayout'], experiment['PlatformName']),
      (M.GSA_EXPERIMENT, M.GSA_SAMPLE, 'Liver', 'Mus musculus', 'PAIRED', 'Illumina NovaSeq 6000'))
    c('The depositor reports paired reads of 150 bases',
      'paired end reads of 150' in experiment['LibDesign'], True)
markup = render()
c('The visible production route reaches retained stock from blocked nuclei before readout',
  (tuple((route['start'], route['end']) for route in measure(markup)['visible_workflow_routes']),
   early_output_views(markup)), ((('nucleus', 'sequencing_stock'),), ()))
c('The readout passes the sequencing-ends gate with inferred standard adapter ends',
  sequencing_end_problems(markup), [])
c.report()
