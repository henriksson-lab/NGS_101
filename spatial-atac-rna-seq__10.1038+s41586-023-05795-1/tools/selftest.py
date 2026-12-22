#!/usr/bin/env python3
"""Transcription of the original 2023 modified RT and library oligos.

The ordinary source guard checks exact unmodified whole strands. This suite also
checks the internal biotin nucleotide and source TSO modification notation.
"""
from pathlib import Path
import re
import sys
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem as P
from checks import Check, Source, have
from storage import sources_root
c=Check()
bundle=sources_root()/"spatial-atac-rna-seq__10.1038+s41586-023-05795-1"
table=Source(bundle/"s41586-023-05795-1_supp_41586_2023_5795_MOESM1_ESM.pdf.txt", "Published2023 SupplementaryInformation, Table4")
if have(c,table,label="2023 oligo table"):
    text=table.path.read_text()
    block=text[text.index("RT primer"):text.index("Supplementary Table 5.")]
    def value(name,next_name):
        return re.sub(r"\s+","",block.split(name,1)[1].split(next_name,1)[0])
    c("RT physical internal biotin-dT is a nucleotide in the printed modified oligo",
      "/5Phos/"+P.RT_HANDLE+P.RT_UMI+"/iBiodT/"+P.RT_POLYT,
      value("RT primer","Ligation linker 1"))
    c("first ligation linker",P.LINKER1,value("Ligation linker 1","Ligation linker 2"))
    c("second ligation linker",P.LINKER2,value("Ligation linker 2","PCR Primer 1"))
    c("RNA amplification primer1",P.B_PREFIX,value("PCR Primer 1","PCR Primer 2"))
    c("RNA amplification primer2",P.PCR2,value("PCR Primer 2","N501"))
    c("N501 remains a source-printed reference member",P.N501,value("N501","N701"))
    c("N701 remains a source-printed reference member",P.N701,value("N701","N702"))
main=Source(bundle/"s41586-023-05795-1_PMC10076218.xml.txt", "Published2023 Methods, on-bead template switching")
if have(c,main,label="2023 modified TSO"):
    text=main.path.read_text()
    printed=re.search(r"template switch primer \(([^)]+)\)",text)
    c("source terminal RNA/RNA/LNA-G notation",P.TSO_WRITTEN,printed.group(1) if printed else None)
graph=P.protocol_graph()
for step_id, stage in (
    ('rna_first_pcr', 'rna_copy_two'),
    ('rna_more_pcr', 'rna_monitored'),
    ('dna_pcr', 'dna_after_extension'),
    ('dna_additional', 'dna_production'),
):
    step=graph.steps[step_id]
    reagents={port.material for port in step.inputs
              if port.role in (P.I.STRUCTURAL, P.I.CATALYST)}
    c(step_id + ' uses the reagents carried in the existing reaction',
      reagents, {f'{stage}_{role}' for role in ('forward', 'reverse', 'mix')})
c('Analytical qPCR receives its own newly added primer pair and mix',
  {port.material for port in graph.steps['qpcr'].inputs
   if port.role in (P.I.STRUCTURAL, P.I.CATALYST)}, {'qpcr_p5', 'qpcr_p7', 'qpcr_mix'})
c('Analytical qPCR checks both inferred primers on the preamplified aliquot',
  tuple((contact.strand,contact.primer_id,contact.primer.top())
        for contact in graph.steps['qpcr'].geometry.contacts),
  (('bottom','qpcr_p5',P.N501),('top','qpcr_p7',P.N701)))
c('RNA indexing retains the later N501 example and the compatible N7xx family',
  tuple((graph.materials[key].state.top(),graph.materials[key].inferred)
        for key in ('rna_index_p5','rna_index_p7')),
  ((P.N501,True),(P.nx.n7xx_primer('N'*8),True)))
rna=graph.sequencing['rna_library']
c('RNA sequencing duplex has the fixed P5 and P7 termini',
  (rna.library.top().startswith(P.il.P5),rna.library.top().endswith(P.il.P7_RC)),
  (True,True))
c('Selected RNA reads enter the transcript and barcode-B sides',
  tuple(P.sp.locate(rna.library,primer).reads_from for primer in rna.primers),
  ('Stagger in transcript','Stagger near barcode B'))
c('Indexed RNA preserves the copied UMI and both spatial barcodes',
  tuple(part.feature for part in rna.library if part.feature in (P.UMI,P.A_FEATURE,P.B_FEATURE)),
  (P.UMI,P.A_FEATURE,P.B_FEATURE))
c('Index acquisition stays open on both readouts',
  tuple(plan.unassigned_roles for plan in graph.sequencing.values()),
  (('Index 1 (i7)','Index 2 (i5)'),)*2)
from tagmentation import check_canonical_gapped_duplexes
check_canonical_gapped_duplexes(graph.materials['rna_tagment_out'].state)
c.report()
