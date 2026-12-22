#!/usr/bin/env python3
"""Optional checks against explicitlyidentified defining published originals."""
from pathlib import Path
import sys,re
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H),str(H.parents[1]/"lib")]
import chem as P
from dumbbell import Dumbbell
from build_page import render
from presentation_audit import measure, sequencing_end_problems
from checks import Check,Source,have
from storage import sources_root
c=Check()
source=Source(sources_root()/'paiso-seq__10.1038+s41467-019-13228-9'/'s41467-019-13228-9_supp_41467_2019_13228_MOESM1_ESM.pdf.txt',"Defining published original; exact manifest identity recorded in source_reviews")
if have(c,source,label="publishedoriginaltranscription"):
    text=source.path.read_text()
    table=text.split('Supplementary Table 1.',1)[1].split('Supplementary Table 2.',1)[0]
    compact=re.sub(r'\s+','',table)
    for name,seq in [('TSO',P.TSO_ORDERING),('RTprimer',P.RT_PRIMER),('PCRprimer',P.PCR_PRIMER)]:c(name+' originaltranscription',seq in compact)
    c('whole15modifiedsourceguideoligos',all(P.extension_oligo(i) in compact for i in range(1,16)))
c.section('Retained PAIso-seq template')
graph = P.protocol_graph()
template = graph.materials['library'].chemical_state
c('closed library uses a duplex and two hairpin caps', isinstance(template, Dumbbell))
c('sequencing retains the caps shown in the production route',
  graph.materials['loaded_smrtbell'].chemical_state is template, True)
c('the same closed template moves from the MagBeads to the Sequel well',
  (graph.steps['load_sequel'].inputs[0].material,
   graph.materials['loaded_smrtbell'].chemical_state is graph.materials['sequencing_library'].chemical_state),
  ('sequencing_library', True))
c('the published RT primer lands beyond the native tail',
  graph.materials['rt_primed_rna'].state.strands['primer'].segs[0].top, P.RT_PRIMER)
readme = Source(source.path.with_name('gh_README.md'), "Pinned original author analysis README")
if have(c, readme):
    c('the pictured BC3 and RT-side sequence match the author trimming target',
      P.BC3_TRIMMING_TARGET in readme.path.read_text(), True)
kit = Source(source.path.with_name('Insert-Sequencing-Primer-v3-new.pdf.txt'),
             P.PRIMER_V3_COMPARATOR)
if have(c, kit):
    supplied = ' '.join(kit.path.read_text().split())
    c('official v3 stock and MagBead compatibility',
      all(x in supplied for x in ('100-997-400', '101-374-000', 'MagBead loading on the Sequel')), True)
legacy_guide = Source(
    source.path.with_name('Guide-Pacific-Biosciences-Template-Preparation-and-Sequencing.pdf.txt'),
    P.C2_GUIDE)
if have(c, legacy_guide):
    guide_text = ''.join(legacy_guide.path.read_text().split())
    c('2014 blunt cap and C2 primer match the original guide',
      (f'p{P.C2_BLUNT_CAP}' in guide_text,
       P.C2_PRIMER_TAIL + P.C2_PRIMER_FOOTPRINT in guide_text), (True, True))
view = P.c2_contact_reference()
c('Only the C2 comparator has an exact primer–cap contact',
  view.strands['cap'].segs[1].top, P.revcomp(P.C2_PRIMER_FOOTPRINT))
c('The native cap labels follow the TSO-to-RT orientation',
  tuple(cap.label for cap in graph.materials['loaded_smrtbell'].state.rows[2].visual[1:]),
  ('TSO cap', 'RT cap'))
page = render()
c('MagBead loading is visible before the open readout',
  0 <= page.find('MagBeads capture the polymerase')
    < page.find('Magnetic loading delivers the bound template') < page.find('id="sequencing-readout"'), True)
c('the Figure 1a cleanup feeds both size selections and appears before readout',
  (graph.steps['allocate'].inputs[0].material,
   0 <= page.find('Recover amplified cDNA after PCR cleanup') < page.find('id="sequencing-readout"')),
  ('cleaned_cdna', True))
c('the independent bulk size selections carry their own published bead ratios',
  [(graph.steps[step].inputs[0].material,
    graph.materials[graph.steps[step].inputs[1].material].label)
   for step in ('select_200', 'select_2000')],
  [('allocated_200', '1× Pure PB beads'), ('allocated_2000', '0.4× Pure PB beads')])
c('visible output sequence gate stays active', measure(page)['visible_placeholder_outputs'], [])
c('the closed readout passes the ends gate with inferred standard hairpins',
  sequencing_end_problems(page), [])
c('the amplified top strand presents the source-supported BC3 sequence in transcript sense',
  [part.top for part in P.INSERT if part.feature == P.SAMPLE_BARCODE],
  [P.revcomp(P.REPRESENTATIVE_BARCODE)])
c('the extended RNA retains the example tail junction next to the BC3 copy',
  [part.name for part in graph.materials['extended'].state.strands['originalRNA'].segs][-3:],
  ['Example terminal RNA A tract','BC3 copied into DNA','RT landing site in DNA'])
c('the acquisition follows the closed template circuit',
  graph.sequencing['loaded_smrtbell'].library.top(), template.pass_sequence)
c.report()
