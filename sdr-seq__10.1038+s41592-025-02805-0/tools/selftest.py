#!/usr/bin/env python3
"""Optional transcription against the selected published original."""
from pathlib import Path
import sys,re
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
from checks import Check,Source,have
from storage import sources_root
import chem as P
from build_page import render
from chemdraw import revcomp
from presentation_audit import sequencing_end_problems

c=Check()
s=Source(sources_root()/H.parent.name/'s41592-025-02805-0_supp_41592_2025_2805_MOESM3_ESM.xlsx.txt','Selected published original source; see native migration bounded record')
if have(c,s,label='Original source transcription'):
 compact=re.sub(r'\s+','',s.path.read_text())
 for name,seq in [('V2RT_primer1_8',P.RNA_FORWARD+'TCGCCTTA'+'N'*8+'T'*16+'VN'),('Nextera_R1N_S502',P.P5+'CTCTCTAT'+P.R1N_INDEX_ARM),('DNA_N701',P.P7+'TCGCCTTA'+P.R2N_INDEX_ARM),('RNA_N701',P.P7+'TCGCCTTA'+P.R2)]:c(name+' originalV2tabletranscription',seq in compact,True)
graph = P.protocol_graph()
for modality, strand in (('dna', 'gDNAcopies'), ('rna', 'rnacopies')):
    plan = graph.sequencing[modality + '_library']
    pcr = graph.steps[modality + '_index_pcr']
    indexed = graph.materials[modality + '_indexed'].state.strands[strand].segs
    c(modality + ' PCR places the complete outer P5 and P7 ends',
      (indexed[0].top, indexed[-1].top), (P.P5, revcomp(P.P7)))
    c(modality + ' indexed PCR produces the same representative library shown at readout',
      tuple(plan.library), tuple(indexed))
    c(modality + ' index PCR binds opposite actual template strands',
      tuple(contact.strand for contact in pcr.geometry.contacts), (strand + '_mate', strand))
    c(modality + ' Read 2 and Index 1 use the source-defined reverse-arm family',
      tuple(primer.seq for primer in plan.primers),
      (P.R2N, revcomp(P.R2N)) if modality == 'dna' else (P.RNA_DROPLET_R2, revcomp(P.RNA_DROPLET_R2)[1:]))
c('both libraries pass the visible sequencing-end gate', sequencing_end_problems(render()), [])
c.report()
