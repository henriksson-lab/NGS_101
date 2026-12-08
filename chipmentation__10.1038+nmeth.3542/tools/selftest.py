#!/usr/bin/env python3
from pathlib import Path
import sys,re
from xml.etree import ElementTree
H=Path(__file__).resolve().parent;sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chipmentation as M
from checks import Check,Source,have
from storage import sources_root
c=Check();s=Source(sources_root()/"chipmentation__10.1038+nmeth.3542"/"nmeth.3542_PMC4589892.xml.txt","Published main ChIPmentation and amplification Methods")
if have(c,s):
 text=s.path.read_text()
 match=re.search(r"incubated at (37)°C for (10) minutes",text)
 c("beadbound tagment temperature",M.TAG_TEMP,int(match.group(1)))
 c("beadbound tagment minutes",M.TAG_MINUTES,int(match.group(2)))
 match=re.search(r"(24) cycles of 98°C",text)
 c("analyticalqPCR cyclecount",M.QPCR_CYCLES,int(match.group(1)))
graph = M.protocol_graph()
descriptor = Source(sources_root() / H.parent.name / "SRR2085879.xml",
                    "ENA SRR2085879 run metadata")
if have(c, descriptor, label="Deposited single-end run layout"):
 spot = ElementTree.parse(descriptor.path).find("./RUN/SPOT_DESCRIPTOR/SPOT_DECODE_SPEC")
 c("The selected read length follows the deposited forward application read",
   (spot.findtext("SPOT_LENGTH"),
    [(read.findtext("READ_TYPE"), read.findtext("BASE_COORD")) for read in spot.findall("READ_SPEC")]),
   (str(dict(M.DEPOSIT.reads)["Read 1"]), [("Forward", "1")]))
c('Immunoprecipitation uses the clarified chromatin supernatant',
  graph.steps['chip'].inputs[0].material, 'sonicated_supernatant')
for key in ('q_nick', 'main_nick'):
 incoming = graph.materials[graph.steps[key].inputs[0].material].state
 product = graph.materials[key + '_out'].state
 c(key + ' retains both source tagged strand regions',
   [product.strands[name].segs for name in ('A', 'B')],
   [incoming.strands[name].segs for name in ('A', 'B')])
 c(key + ' retains the paired genomic register',
   (product.strands['B'].partner, product.strands['B'].rev, product.strands['B'].col),
   ('A', True, incoming.strands['B'].col))
tagged = graph.materials['tagment_out'].state
recovered = graph.materials['tagged_eluate'].state
c('Transferred DNA preserves the tagged strand segments through crosslink reversal',
  all(before is after for name in ('A', 'B')
      for before, after in zip(tagged.strands[name].segs, recovered.strands[name].segs, strict=True)),
  True)
cycling_dye = graph.materials['q_nick_dye']
c('Analytical cycling uses SYBR carried from the nick-translation tube',
  (graph.producer_of(cycling_dye.id).id,
   {port.material for port in graph.steps['qpcr'].inputs} & {'q_nick_dye', 'qpcr_sybr'}),
  ('q_nick', {'q_nick_dye'}))
c('Production PCR receives the cycle count without analytical dye',
  {port.material for port in graph.steps['enrich'].inputs} & {'cycles', 'q_nick_dye', 'qpcr_sybr'},
  {'cycles'})
daughter = graph.materials['amp'].state
loaded = graph.materials['loaded_library'].state
top, bottom = daughter.strands['top'], daughter.strands['bottom']
insert_name = 'ChIP-selected DNA copy'
insert = next(part for part in top.segs if part.name == insert_name)
c('The loaded daughter retains a paired, unknown genomic interval',
  (loaded is daughter, insert.placeholder and not insert.is_role_token(),
   bottom.span(insert_name + "'")),
  (True, True, top.span(insert_name)))
c.report()
