#!/usr/bin/env python3
"""Optional transcription against the selected published original."""
from pathlib import Path
from xml.etree import ElementTree
import sys,re
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/'lib')]
from checks import Check,Source,have
from storage import sources_root
import chem as P
c=Check()
s=Source(sources_root()/'scgro-seq__10.1038+s41586-024-07517-7'/'s41586-024-07517-7_supp_41586_2024_7517_MOESM1_ESM.pdf.txt','Selected published original source; see native migration bounded record')
if have(c,s,label='Original source transcription'):
 compact=re.sub(r'\s+','',s.path.read_text())
 c('design3 physicalazideT/SpC3 withsourceN5/J10',('[azideT]ACAGG'+'N'*5+'J'*10+P.ARM+'[SpC3]') in compact,True)
article=Source(sources_root()/'scgro-seq__10.1038+s41586-024-07517-7'/'s41586-024-07517-7_PMC11222150.xml.txt',
               'Published Methods, Alignment and pre-processing')
if have(c,article,label='Original trim motif orientation'):
 match=re.search(r'read\s+1 sequence ([ACGT]+) and the read\s+2 sequence ([ACGT]+)',article.path.read_text())
 c('First-strand TSO junction agrees with reported R1 trim prefix',
   P.revcomp(P.TSO_FOOTPRINT+'GGG').startswith(P.READ1_TRIM) and P.READ1_TRIM == match[1])
 c('Sense adaptor arm agrees with reported R2 trim prefix',
   P.ARM.startswith(P.READ2_TRIM) and P.READ2_TRIM == match[2])
graph = P.protocol_graph()
precursor = graph.materials['iodo_adaptor'].state.strands['adaptor'].segs
azido = graph.materials['click_oligo'].state.strands['adaptor'].segs
clicked = graph.materials['clicked_rna'].state.strands['RNA-DNA'].segs
c('The adaptor enters CuAAC after the 5′ iodide-to-azide conversion',
  (precursor[0].name, azido[0].name), ('5′ iodo-dT', '5′ azido-dT'))
c('The clicked DNA retains its barcode arm and carries triazole-linked dT',
  (clicked[2].name, clicked[3:]), ('Triazole-linked dT', azido[1:]))
c('The clicked population does not double-count the separately retained unclicked adaptor',
  [part.name for strand in graph.materials['clicked_rna'].state.strands.values()
   for part in strand.segs if part.name == '5′ azido-dT'], [])
c("Independent unclicked DNA survives RT and enters the PAGE workup",
  (graph.producer_of("rt_uncopied_barcode").id,
   graph.steps["size_select"].inputs[2].material),
  ("reverse_transcription", "rt_uncopied_barcode"))
plan = graph.sequencing["loaded_library"]
c("The readout carries the pre-amplified interior through final PCR",
  plan.library.segments[3:-3],
  graph.materials["pre_library"].state.strands["sense"].segs[1:-1])
c("Both outer library ends are drawn as marked inferences",
  [segment.inferred for segment in (*plan.library.segments[:3], *plan.library.segments[-3:])],
  [True] * 6)
archive = Source(sources_root() / H.parent.name / 'ncbi_SRR25872243_experiment.xml',
                 P.ARCHIVED_PAIRED_SOURCE)
if have(c, archive, label='Original paired archive metadata'):
    run = ElementTree.parse(archive.path).find(f'.//RUN[@accession="{P.ARCHIVED_PAIRED_RUN}"]')
    mates = run.findall('./Statistics/Read')
    c('Published sequencing cycles stay separate from variable archive run lengths',
      (tuple(mate.get('average') for mate in mates),
       all(float(mate.get('stdev')) > 0 for mate in mates),
       tuple(plan.read_lengths[role] for role in ('Read 1', 'Read 2'))),
      (P.ARCHIVED_PAIRED_MEAN_LENGTHS, True, (64, 43)))
c.report(exit_on_fail=True)
