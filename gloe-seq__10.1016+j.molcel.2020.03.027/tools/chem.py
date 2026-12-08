"""GLOE core route: native 3-prime end ligation precedes fragmentation."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature, oligo, revcomp, complement_segments
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import Disposition, MolecularRelation, InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan, StepKind as S, Terminal, Highlight
from protocol_model import molecule, role
PAGE_FILE='gloe-seq.html'
TITLE='GLOE-Seq — capture native 3-prime hydroxyl ends before fragmentation'
NOTES='01_gloe-seq.html'
SOURCE='<a href="https://doi.org/10.1016/j.molcel.2020.03.027">Sriramachandran et al. (2020)</a>, published STAR Methods, MethodsS1 and rendered FigureS1.'
SUMMARY = ("A single-end read starts at the captured fragment's original 3′ boundary. "
           "Direct mapping assigns that terminal nucleotide on the opposite genomic strand. "
           "Read lengths vary by NextSeq run. The single-index runs use seven cycles, "
           "whereas the represented P7 family contains six index bases.")
CAVEAT='INFERRED — strand assemblies are derived from the printed oligos and FigureS1. Genomic sequence and the selected six-base P7 index are unassigned. This page follows the native-end core route, not a lesion-specific enzyme treatment or an assigned dual-index run. Heat release from streptavidin is represented operationally; the specific covalent biotin-release chemistry is unassigned.'
SPLINT_CORE=il.TRUSEQ_READ1[-22:]
SPLINT=SPLINT_CORE+'N'*6
SECOND=il.NEBNEXT_UNIVERSAL_PRIMER[17:]
PROXIMAL=revcomp(SECOND)+'TTTT'
DISTAL1=il.TRUSEQ_READ2[2:]
DISTAL2=il.NEBNEXT_ARM_READ2
P5=il.NEBNEXT_UNIVERSAL_PRIMER
P7_ARM=il.TRUSEQ_READ2
P7=il.P7+'N'*6+P7_ARM
SAMPLE_INDEX=feature('gloe_i7','sample_index','unknown')
CAPTURED=Construct((role('original captured DNA strand; native 3-prime end at adapter junction'),Segment('proximal adapter',PROXIMAL,'r1')),name='source captured single strand')

def biotin_capture_strand():
 sc = Scene()
 sc.strand('captured DNA', list(CAPTURED), mod3='biotin-dT',
           label='One native-end fragment with the covalently ligated 3899 adapter')
 parts = tuple(CAPTURED)
 sc.junction('captured DNA', parts[0].name, parts[1].name, 'Original DNA 3′ end')
 return sc

TEMPLATE=Construct((Segment('second-strand primer',SECOND,'r1'),role('reverse complement of captured genomic fragment'),Segment('distal arm reverse complement',revcomp(DISTAL1),'r2')),name='INFERRED — A/T-ligated pre-PCR template')
FINAL_LIBRARY=Construct((Segment('P5 primer',P5,'p5',inferred=True),role('reverse complement of captured genomic fragment'),Segment('P7 binding arm reverse complement',revcomp(P7_ARM),'r2',inferred=True),Segment('six-base P7 index reverse complement','N'*6,'cbc',placeholder=True,feature=SAMPLE_INDEX,inferred=True),Segment('P7 reverse complement',il.P7_RC,'p7',inferred=True)),name='INFERRED — GLOE single-index endpoint')
FINAL_CAPTION='INFERRED — single-index family printed in MethodsS1; six molecular index bases do not imply a six-cycle instrument mask. Read sequence is the reverse complement of the original captured DNA.'
SOURCE_OLIGO_EXCEPTIONS={'p7':'MethodsS1 p4 prints (X)6 between P7 and the complete annealing arm. The shared scraper does not expand this notation; local selftest verifies the complete printed polymer with (X)6 verbatim.'}
SEQ_PRIMERS=()
SEQUENCING_UNAVAILABLE='STAR Methods specifies single-end NextSeq500 runs of 75/84/92/150/160 bases, seven index cycles for single-index runs, or 8+8 for dual-index runs. Exact acquired run-primer oligos, run assignment and the dual-index molecular architecture are unassigned here; MethodsS1 prints a six-base P7 index.'
SEQUENCING_ENDING='GLOE-Pipe assigns each mapped read to the opposite strand: direct mode reports the original 3-prime terminal nucleotide, indirect mode shifts the inferred signal to the base immediately 3-prime of the break for lesion-conversion enzymes cutting 5-prime of the lesion.'
READ_SPECS=(sp.read_spec('Read 1','75/84/92/150/160; run dependent','reverse complement of original captured fragment, starting at its 3-prime boundary','include'),sp.read_spec('Index 1 (i7)','7 for source single-index runs','six molecular bases in represented P7 family; extra acquired cycle is not another declared index base','demultiplex'),sp.read_spec('Index 2 (i5)','not assigned to this molecular branch','source also reports dual-index runs; architecture deferred','undetermined'))

def oligos():
 rows=[]
 for n,s,m in [('3898 splinter',SPLINT,'3-prime NH2; phosphorothioate between final two random bases'),('3899 proximal',PROXIMAL,'5Phos; 3-prime biotin-dT'),('3790 second-strand primer',SECOND,''),('3791 distal',DISTAL1,''),('3792 distal',DISTAL2,''),('P5',P5,''),('P7 six-base family',P7,'six N positions denote selected sample index')]:rows.append(oligo(n,[Segment(n,s,placeholder=False)],mods=m))
 return rows

def proximal_adapter_scene():
 # Six arbitrary terminal genomic bases are complementary to six random splint
 # bases. N is a degenerate substrate class, never a UMI annotation.
 sc=Scene()
 sc.strand('proximal',[Segment('adapter annealing core',PROXIMAL[:len(SPLINT_CORE)]),Segment('adapter tail',PROXIMAL[len(SPLINT_CORE):])],label='3899 adapter',mod5='5Phos',mod3='biotin-dT')
 sc.anneal('splinter',[Segment('splinter core',SPLINT_CORE),Segment('random splinter bases','N'*6,placeholder=True)],to='proximal',pair=('splinter core','adapter annealing core'),label='3898 splinter; final random bond phosphorothioate',mod3='NH2')
 return sc


def proximal_geometry():
 sc=proximal_adapter_scene()
 sc.anneal('substrate',[role('genomic flank'),Segment('terminal genomic bases','N'*6,placeholder=True)],to='splinter',pair=('terminal genomic bases','random splinter bases'),label='native genomic 3-OH end')
 sc.ligation_end('substrate','terminal genomic bases',kind='splinted',polarity='3-prime',owner='substrate')
 sc.ligation_end('proximal','adapter annealing core',kind='splinted',polarity='5-prime',owner='adapter')
 return AdapterLigationGeometry.known('splinted',sc,statement='Methods S1 p. 4 and Figure S1A show the ligatable end class projected from denatured genomic DNA. Six matched bases represent a degenerate contact, with separate 3898 splinter and 5-phosphorylated 3899 adapter.')

def a_tailed_distal_end():
 # Figure S1A marks the A used at the distal junction; this view tracks that end.
 core=(Segment('3790-derived region',SECOND,inferred=True),
       Segment('genomic duplex (length schematic)','N'*20,placeholder=True,inferred=True))
 adenine=Segment('distal 3′ dA','A')
 partners=complement_segments(core)
 sc=Scene()
 sc.strand('substrate',(*core,adenine),label='3790-initiated strand')
 sc.anneal('partner',(*partners,Segment('3899 terminal T tract',PROXIMAL[len(SECOND):],inferred=True)),
           to='substrate',pair=(partners[0].name,core[-1].name),label='paired captured strand')
 sc.ligation_end('substrate',adenine.name,kind='cohesive',polarity='3-prime',owner='substrate')
 return sc


def distal_geometry():
 sc=Scene()
 sc.strand('distal1',[Segment('distal core',DISTAL1[:-1]),Segment('distal T overhang','T')],label='3791 distal adapter')
 sc.anneal('distal2',[Segment('distal complementary arm',DISTAL2)],to='distal1',pair=('distal complementary arm','distal core'),label='3792 distal adapter')
 sc.ligation_end('distal1','distal T overhang',kind='cohesive',polarity='3-prime',owner='adapter')
 return AdapterLigationGeometry.known('cohesive',sc,statement='FigureS1A shows T-overhang adapter against A-tailed genomic duplex; MethodsS1 steps41-42. Source oligos3791/3792 define the duplex.')

def protocol_graph():
 g=ProtocolGraph(TITLE,authority='Published GLOE2020 STAR Methods; MethodsS1 pp4,6-10; FigureS1A')
 dna=g.input('dna','gently extracted DNA carrying native free 3-prime hydroxyl ends',K.MOLECULAR,state=molecule('native substrate',(role('DNA containing native nicks, gaps or DSB ends'),)),primary=True)
 heat=g.input('heat','95 C denaturation, ice quench; yeast y23 or mammalian m22',K.CONDITION)
 denatured=g.product('denatured','denatured DNA exposing native 3-prime ends',K.MOLECULAR,state=molecule('single-stranded substrate',(role('captured genomic strand ending in native 3-OH'),)))
 g.react('denature','Denature intact DNA before fragmentation',S.THERMAL_TREATMENT,((dna,R.TEMPLATE),(heat,R.CONDITION)),(denatured,))
 g.annotate(Highlight(
  'dna', 'Optional parallel yeast DNA preparations',
  'Methods S1 Note 6 describes splitting a difficult-to-resuspend yeast DNA sample before RNase A '
  'treatment and processing the two portions in parallel. The schematic follows one extracted DNA '
  'input from the shared downstream library route. The source also offers a scaled single preparation.',
 ))
 adapter=g.input('proximal_adapter','3899 biotinylated/5-phosphorylated adapter annealed with blocked 3898 splinter',K.ADAPTER,state=proximal_adapter_scene())
 ligase=g.input('t4_ligase','T4 DNA ligase; source ligation program',K.CATALYST)
 tagged_state = biotin_capture_strand()
 ligated=g.product('ligated','native end covalently sealed to proximal adapter',K.MOLECULAR,state=tagged_state)
 g.react('capture_ligation','Seal native 3-OH to proximal adapter 5-phosphate before sonication',S.LIGATION,((denatured,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST)),(ligated,),geometry=proximal_geometry())
 sonic=g.input('sonication','Bioruptor Pico sonication to about 200 nt',K.CONDITION)
 fragmented=g.product('fragmented','adapter-bearing sonicated fragments',K.MOLECULAR,state=tagged_state)
 untagged=g.product('untagged','sonicated fragments lacking captured proximal end',K.MOLECULAR,state=molecule('other sonication fragments',(role('DNA without proximal biotin tag'),)))
 g.react('fragment','Sonicate only after original-end ligation',S.FRAGMENTATION,((ligated,R.TEMPLATE),(sonic,R.CONDITION)),(fragmented,untagged))
 fragment_qc_source = 'Published GLOE-seq Methods S1, steps 29–30 and Section E, QC sample 1.'
 fragment_qc=g.product('fragment_qc_aliquot','Analytical aliquot of the sonicated DNA mixture',K.QC)
 retained_tagged=g.product('retained_tagged_fragments','Adapter-bearing sonicated DNA retained for cleanup',
                           K.MOLECULAR,state=fragmented.state)
 retained_untagged=g.product('retained_untagged_fragments','Untagged sonicated DNA retained for cleanup',
                             K.MOLECULAR,state=untagged.state)
 g.react('allocate_fragment_qc','Sample the sonicated mixture for fragment sizing',S.SPLIT,
         ((fragmented,R.TEMPLATE),(untagged,R.TEMPLATE)),
         (retained_tagged,retained_untagged,fragment_qc),changes_molecule=False,source=fragment_qc_source)
 g.mark_terminal(Terminal(fragment_qc.id,Disposition.QC,'Independent fragment-size profile.'))
 g.declare_reviewed_scope(('allocate_fragment_qc',retained_tagged.id,retained_untagged.id,fragment_qc.id),
                          fragment_qc_source)
 sources = ((retained_tagged, R.TEMPLATE), (retained_untagged, R.TEMPLATE))
 fragment_workup=[]
 for repeat in (1, 2):
  step=f'fragment_cleanup_{repeat}'
  bead_cleanup=g.input(f'fragment_cleanup_reagent_{repeat}',f'AMPure, NaCl and PEG for pass {repeat}',
                       K.SELECTION)
  recovered_fragments=g.product(f'clean_fragments_{repeat}',f'Sonicated DNA recovered after AMPure pass {repeat}',
                                K.MOLECULAR,state=tagged_state)
  cleanup_waste=g.product(f'fragment_cleanup_waste_{repeat}',f'AMPure fractions excluded in pass {repeat}',
                          K.WASTE)
  g.react(step,f'Recover sonicated DNA by AMPure pass {repeat}',S.CLEANUP,
          (*sources,(bead_cleanup,R.SELECTION)),(recovered_fragments,cleanup_waste))
  g.discard(cleanup_waste,'Methods S1 step 30 excludes these physical cleanup fractions.')
  sources=((recovered_fragments,R.TEMPLATE),)
  fragment_workup.extend((step,bead_cleanup.id,recovered_fragments.id,cleanup_waste.id))
 beads = g.input('streptavidin', 'MyOne C1 streptavidin beads', K.SELECTION)
 bound = g.product('bound_fragments', 'Bead-bound proximal-adapter-linked fragments', K.MOLECULAR, state=recovered_fragments.state)
 flowthrough = g.product('capture_flowthrough', 'Initial capture supernatant', K.WASTE)
 g.react('enrich', 'Capture tagged fragments on streptavidin beads', S.AFFINITY_CAPTURE,
         ((recovered_fragments, R.TEMPLATE), (beads, R.SELECTION)), (bound, flowthrough))
 g.discard(flowthrough, 'Methods S1 step 33 removes the initial supernatant.')
 capture_source = 'Published GLOE-seq Methods S1, steps 31–36'
 ssc = g.input('capture_ssc', 'SSC for the two bead washes', K.SELECTION, source=capture_source)
 washed_ssc = g.product('capture_ssc_washed', 'SSC-washed adapter-linked DNA on C1 beads',
                       K.MOLECULAR, state=bound.state)
 ssc_waste = g.product('capture_ssc_waste', 'Excluded SSC wash fractions', K.WASTE)
 g.react('wash_capture_ssc', 'Wash the captured DNA on C1 beads with SSC', S.CLEANUP,
         ((bound, R.TEMPLATE), (ssc, R.SELECTION)), (washed_ssc, ssc_waste),
         changes_molecule=False, source=capture_source)
 g.discard(ssc_waste, 'Methods S1 step 34 physical wash fractions.')
 g.declare_reviewed_scope((ssc.id, 'wash_capture_ssc'), capture_source)
 alkali = g.input('splint_wash_condition', 'NaOH wash followed by water rinse', K.SELECTION)
 washed = g.product('washed_beads', 'Bead-bound, adapter-linked DNA after the splinter wash',
                    K.MOLECULAR, state=washed_ssc.state)
 wash = g.product('capture_wash', 'Discarded wash with removed splinter', K.WASTE,
                  state=Construct([Segment('3898 removed splinter', SPLINT)]))
 g.react('wash_splint', 'Wash away the splinter while DNA stays on the beads', S.CLEANUP,
         ((washed_ssc, R.TEMPLATE), (alkali, R.SELECTION)), (washed, wash))
 g.discard(wash, 'Methods S1 steps 35–36 remove the wash before heat elution.')
 elution = g.input('capture_elution_condition', 'Hot water and magnetic separation', K.CONDITION)
 retained = g.product('retained', 'Eluted adapter-linked DNA after splinter removal', K.MOLECULAR, state=CAPTURED)
 spent = g.product('capture_beads', 'Beads excluded from the collected eluate', K.WASTE)
 g.react('elute_capture', 'Collect the heated DNA eluate separately from the beads', S.EXTRACTION,
         ((washed, R.TEMPLATE), (elution, R.CONDITION)), (retained, spent))
 g.discard(spent, 'Methods S1 step 37 collects supernatant. The exact released biotin species remains unassigned.')
 capture_qc_source = 'Published GLOE-seq Methods S1, steps 37–38 and Section E, QC sample 2.'
 capture_qc=g.product('capture_qc_aliquot','Analytical aliquot of the capture eluate',K.QC)
 retained_capture=g.product('retained_capture_eluate','Capture eluate retained for complementary-strand synthesis',
                            K.MOLECULAR,state=retained.state)
 g.react('allocate_capture_qc','Separate the capture quality-control and library samples',S.SPLIT,
         ((retained,R.TEMPLATE),),(retained_capture,capture_qc),changes_molecule=False,source=capture_qc_source)
 g.mark_terminal(Terminal(capture_qc.id,Disposition.QC,'Independent test of capture and removal of free adapter.'))
 g.declare_reviewed_scope(('allocate_capture_qc',capture_qc.id,retained_capture.id),capture_qc_source)
 g.declare_reviewed_scope((
  *fragment_workup,
  'bound_fragments', 'capture_flowthrough', 'splint_wash_condition', 'wash_splint',
  'washed_beads', 'capture_elution_condition', 'elute_capture', 'capture_beads',
 ), g.authority)
 primer=g.input('second_primer','3790 complementary-strand primer',K.OLIGO,state=Construct([Segment('3790',SECOND)]))
 phusion=g.input('phusion','Phusion FLASH polymerase mix',K.CATALYST)
 duplex=g.product('duplex','INFERRED — complementary strand synthesized from 3790',K.MOLECULAR,state=Construct((Segment('3790',SECOND),role('reverse complement of genomic fragment')),name='INFERRED — complementary strand'),inferred=True)
 g.react('second_strand','INFERRED — complementary strand synthesis',S.EXTENSION,((retained_capture,R.TEMPLATE),(primer,R.STRUCTURAL),(phusion,R.CATALYST)),(duplex,))
 second_cleanup=g.input('second_cleanup_condition','AMPure beads and water elution; Methods S1 steps 39–40',K.SELECTION)
 clean_duplex=g.product('clean_duplex','Purified duplex released into water on the original AMPure bead suspension',
                        K.MOLECULAR,state=duplex.state,inferred=True)
 second_waste=g.product('second_waste','Second-strand cleanup supernatants and washes',K.WASTE)
 g.react('second_cleanup','Purify second-strand duplex and keep the original AMPure beads',S.CLEANUP,
         ((duplex,R.TEMPLATE),(second_cleanup,R.SELECTION)),(clean_duplex,second_waste))
 g.discard(second_waste,'Methods S1 steps 39–40 remove the wash fractions before eluting DNA into water on the beads.')
 polishing_input=g.product('polishing_input','17 µl DNA eluate with original AMPure beads',K.MOLECULAR,
                           state=duplex.state,inferred=True)
 other_bead_suspension=g.product('other_bead_suspension','Untransferred part of the original DNA and bead suspension',
                                 K.MOLECULAR)
 g.react('take_polishing_input','Allocate eluate and original beads to end polishing',S.SPLIT,
         ((clean_duplex,R.TEMPLATE),),(polishing_input,other_bead_suspension))
 g.annotate(Highlight(
  'take_polishing_input', 'QC sample 3 has two source placements',
  'Methods S1 Step 40 marks QC sample 3 before end polishing and distal-adapter ligation. '
  'Section E also describes sample 3 as a check of distal-adapter ligation. '
  'The schematic leaves the QC withdrawal point unresolved.',
 ))
 g.mark_terminal(Terminal(other_bead_suspension.id,Disposition.UNRESOLVED,
                          'The source does not assign the detailed fate of the remainder of this suspension.'))
 endprep=g.input('endprep','NEBNext UltraII EndPrep; 20 C 30 min / 65 C 30 min',K.CATALYST)
 tailed_end=a_tailed_distal_end()
 polished=g.product('polished','End-polished and A-tailed duplex with original AMPure beads',
                    K.MOLECULAR,state=tailed_end,inferred=True)
 g.react('end_repair','Polish and A-tail in the original AMPure suspension',S.END_REPAIR,
         ((polishing_input,R.TEMPLATE),(endprep,R.CATALYST)),(polished,))
 adapter_end=distal_geometry()
 distal=g.input('distal_adapter','annealed distal adapter3791/3792; T-overhang',K.ADAPTER,state=adapter_end.scenes[0])
 mix=g.input('ligation_mix','NEBNext UltraII Ligation Master Mix and enhancer; 20 C 20 min',K.CATALYST)
 preamp=g.product('preamp','INFERRED — distal-adapter-ligated DNA with original AMPure beads',
                  K.MOLECULAR,state=TEMPLATE,inferred=True)
 g.react('distal_ligation','INFERRED — ligate distal adapter at A/T cohesive junction',S.LIGATION,
         ((polished,R.TEMPLATE),(distal,R.STRUCTURAL),(mix,R.CATALYST)),(preamp,),geometry=AdapterLigationGeometry.known(
             'cohesive',tailed_end,*adapter_end.scenes,statement=adapter_end.statement))
 salt_peg=g.input('pre_pcr_cleanup_condition','Salt, PEG and water for DNA rebinding to the carried beads',
                  K.CONDITION)
 initial_eluate=g.product('first_pre_pcr_eluate','DNA eluted after rebinding to original beads',
                          K.MOLECULAR,state=preamp.state,inferred=preamp.inferred)
 original_beads=g.product('original_beads_and_washes','Original AMPure beads and first post-ligation wash fractions',
                          K.WASTE)
 g.react('rebind_original_beads','Rebind ligated DNA to the carried beads, wash and elute',S.CLEANUP,
         ((preamp,R.TEMPLATE),(salt_peg,R.CONDITION)),(initial_eluate,original_beads),
         changes_molecule=False)
 g.discard(original_beads,'Original beads and wash fractions leave the selected library path after elution.')
 fresh_beads=g.input('fresh_pre_pcr_beads','Fresh AMPure beads for the second post-ligation cleanup',
                     K.SELECTION)
 clean=g.product('clean_preamp','20 µl purified distal-ligated eluate',K.MOLECULAR,
                 state=initial_eluate.state,inferred=initial_eluate.inferred)
 pre_waste=g.product('pre_pcr_waste','Fresh pre-PCR beads and second wash fractions',K.WASTE)
 g.react('pre_pcr_cleanup','Purify the first eluate on fresh AMPure beads',S.CLEANUP,
         ((initial_eluate,R.TEMPLATE),(fresh_beads,R.SELECTION)),(clean,pre_waste),
         changes_molecule=False)
 g.discard(pre_waste,'The fresh beads and wash fractions leave the selected library path after elution.')
 pcr_input=g.product('pre_pcr_aliquot','7.25 µl distal-ligated DNA for library PCR',K.MOLECULAR,
                     state=clean.state,inferred=clean.inferred)
 unused_eluate=g.product('residual_pre_pcr_eluate','Untransferred distal-ligated eluate',K.MOLECULAR)
 g.react('split_pre_pcr_eluate','Allocate purified distal-ligated DNA for library PCR',S.SPLIT,
         ((clean,R.TEMPLATE),),(pcr_input,unused_eluate))
 g.mark_terminal(Terminal(unused_eluate.id,Disposition.UNRESOLVED,
                          'Methods S1 permits storage at this stage. The remaining eluate fate is unassigned.'))
 p5=g.input('p5','P5 primer',K.OLIGO,state=Construct([Segment('P5',P5)]))
 p7=g.input('p7','P7 six-base indexed primer family',K.OLIGO,state=Construct([Segment('P7 prefix',il.P7),Segment('six-base index','N'*6,placeholder=True,feature=SAMPLE_INDEX),Segment('P7 annealing arm',P7_ARM)]))
 q5=g.input('q5','Q5 DNA polymerase; eight cycles',K.CATALYST)
 amplified=g.product('amplified','INFERRED — amplified single-index GLOE library',K.MOLECULAR,state=FINAL_LIBRARY,inferred=True)
 g.react('pcr','INFERRED — P5/P7 PCR; source eight cycles',S.PCR,((pcr_input,R.TEMPLATE),(p5,R.STRUCTURAL),(p7,R.STRUCTURAL),(q5,R.CATALYST)),(amplified,),geometry=PCRGeometry.exact(pcr_input.state,PCRPrimer('P5',P5,anneal_nt=len(SECOND)),PCRPrimer('P7 family',P7,anneal_nt=len(DISTAL1)),statement='MethodsS1 p4, steps47-49; endpoint derived from printed primer extensions.'),relations=(MolecularRelation.PCR_PRODUCT,))
 recovered=amplified
 final_workup=[]
 for repeat in (1, 2):
  step=f'cleanup_pcr_{repeat}'
  ampure=g.input(f'ampure_pcr_{repeat}',f'AMPure beads for cleanup {repeat}',K.SELECTION)
  eluate=g.product(f'pcr_eluate_{repeat}',f'Amplified library recovered after cleanup {repeat}',
                   K.MOLECULAR,state=recovered.state,inferred=recovered.inferred)
  waste=g.product(f'pcr_waste_{repeat}',f'AMPure supernatant and washes from pass {repeat}',K.WASTE)
  g.react(step,f'Recover amplified GLOE library by AMPure pass {repeat}',S.CLEANUP,
          ((recovered,R.TEMPLATE),(ampure,R.SELECTION)),(eluate,waste),changes_molecule=False)
  g.discard(waste,'Methods S1 steps 48–49 separate the supernatant and washes.')
  final_workup.extend((step,ampure.id))
  recovered=eluate
 qc_source = 'Published GLOE-seq Methods S1, steps 48–50 and Section E, QC sample 4.'
 qubit=g.product('qubit_qc','Qubit dsDNA concentration assay aliquot',K.QC)
 sizing=g.product('final_sizing_sample','Separate aliquot for the final Bioanalyzer profile',K.QC)
 retained=g.product('retained_library','Amplified library retained for pooling',K.MOLECULAR,
                    state=FINAL_LIBRARY,inferred=True)
 g.react('allocate_qubit','Sample the purified library for concentration and fragment sizing',S.SPLIT,
         ((recovered,R.TEMPLATE),),(retained,qubit,sizing),changes_molecule=False,source=qc_source)
 sizing_chip=g.input('final_sizing_chip','High Sensitivity DNA chip for Agilent 2100 Bioanalyzer',
                      K.CONDITION,source=qc_source)
 sizing_profile=g.product('final_sizing_profile','Analytical profile of the cleaned amplified library',K.QC)
 g.react('measure_final_sizing','Analyze 1 µL of cleaned library on the Bioanalyzer',
         S.GENERIC,((sizing,R.TEMPLATE),(sizing_chip,R.CONDITION)),(sizing_profile,),
         changes_molecule=False,source=qc_source)
 g.mark_terminal(Terminal(sizing_profile.id,Disposition.QC,'Independent test for free adapters and adapter concatemers.'))
 g.annotate(Highlight(
  'measure_final_sizing','High Sensitivity DNA kit catalogue number',
  'The publication Key Resources Table and Methods S1 Materials list 5067-4646. '
  'Agilent Quick Start Guide G2938-90322 lists 5067-4626 for the named Agilent 2100 High Sensitivity DNA kit. '
  'The schematic uses the assay name from Methods S1 and leaves the study kit number unassigned.',
 ))
 g.annotate(Highlight(
  'measure_final_sizing','Different published QC sample 4 instruments',
  'Supplementary Figure S1B labels the final profile as High Sensitivity DNA ScreenTape '
  'on a TapeStation. Methods S1, Section E, specifies an Agilent 2100 Bioanalyzer. '
  'The schematic follows the Bioanalyzer option; the illustrated source trace is from the TapeStation.',
 ))
 instrument = g.input('qubit_instrument', 'Qubit fluorometer and dsDNA quantification reagents',
                      K.CONDITION, source=qc_source)
 assayed = g.product('qubit_assayed_material', 'Quantified analytical aliquot', K.QC)
 concentration = g.product('qubit_concentration', 'Measured concentration used to prepare the sequencing pool',
                           K.CONDITION)
 g.react('measure_qubit', 'Measure concentration of the analytical aliquot',
         S.GENERIC, ((qubit,R.TEMPLATE),(instrument,R.CONDITION)),(assayed,concentration),
         changes_molecule=False,source=qc_source)
 g.mark_terminal(Terminal(assayed.id,Disposition.QC,'Independent concentration measurement.'))
 siblings=g.input('other_libraries','Other quantified GLOE library contributions',K.MOLECULAR)
 library=g.product('library','INFERRED — normalized 4 nM GLOE sequencing pool',K.LIBRARY,
                   state=FINAL_LIBRARY,inferred=True)
 g.react('pool_libraries','Combine quantified libraries into the 4 nM sequencing pool',S.POOL,
         ((retained,R.TEMPLATE),(siblings,R.TEMPLATE),(concentration,R.CONDITION)),(library,),changes_molecule=False)
 g.declare_reviewed_scope((instrument.id,'measure_qubit',sizing.id,sizing_chip.id,'measure_final_sizing'),qc_source)
 g.sequence(library,SequencingPlan(
     library=FINAL_LIBRARY, acquired_roles=("Read 1",),
     read_uses={"Read 1": "After trimming and mapping, the 5′ end is assigned to the "
                         "opposite genomic strand to report the captured DNA break."},
     limitation=SEQUENCING_UNAVAILABLE))
 g.declare_reviewed_scope(('dna','heat','denatured','denature','proximal_adapter','t4_ligase','ligated','capture_ligation','sonication','fragmented','untagged','fragment','streptavidin','retained','capture_wash','enrich','second_primer','phusion','duplex','second_strand','second_cleanup_condition','clean_duplex','second_waste','second_cleanup','take_polishing_input','endprep','polished','end_repair','distal_adapter','ligation_mix','preamp','distal_ligation','pre_pcr_cleanup_condition','rebind_original_beads','first_pre_pcr_eluate','fresh_pre_pcr_beads','clean_preamp','pre_pcr_waste','pre_pcr_cleanup','split_pre_pcr_eluate','p5','p7','q5','amplified','pcr',*final_workup,'allocate_qubit','other_libraries','pool_libraries','library'),g.authority)
 return g.require_publishable()

def render_page():
 from batch_page import oligo_rows
 from chemdraw import duplex_rows, panel, protocol_graph_panels
 from page import head, info
 from protocol_graph import AnnotationSlot
 from protocol_views import assemble_page, sequencing_limitation

 graph = protocol_graph().require_publishable()
 plan = graph.sequencing["library"]
 library = plan.library
 unpaired = tuple(segment.name + "'" for segment in library if segment.is_role_token())
 return assemble_page(graph, (
     head(TITLE), '<div class="wrap" data-protocol-complete="true">',
     f'<h1>{TITLE}</h1>', info(SOURCE),
     f'<p class="research-notes"><a href="{NOTES}">Research notes</a></p>',
     '<h2 id="sequencing-readout">Sequencing readout</h2>',
     sp.read_spec_table(READ_SPECS),
     panel(duplex_rows(library, label="single-index library", unpaired=unpaired),
           caption=FINAL_CAPTION),
     info("Read 1 starts with the complement of the captured fragment’s original 3′ end. "
          "Direct-mode alignment assigns it to the opposite genomic strand to report the "
          "original terminal nucleotide. The sequence represents a captured 3′ hydroxyl."),
     sequencing_limitation(plan),
     '<h2>From a native DNA 3′ end to the indexed library</h2>',
     info("The proximal adapter tags a free 3′ hydroxyl while the DNA is still intact. "
          "Sonication comes after tagging. Streptavidin recovery selects tagged fragments, "
          "which are copied, end-prepared and joined to the distal adapter before PCR."),
     protocol_graph_panels(graph, collapse_precursors=True, first_view=(
         ("fragmented", "denatured"),
         ("bound_fragments", "clean_fragments_2"),
         ("retained", "washed_beads"),
         ("duplex", "retained_capture_eluate"),
         ("preamp", "polishing_input"),
         ("amplified", "pre_pcr_aliquot"),
     )),
     '<details><summary>Printed splinter, adapters and library primer orders</summary><seq>',
     *oligo_rows(oligos()), '</seq></details>',
     '<details><summary>Parallel yeast preparation, heat release and QC source differences</summary>',
     info(CAVEAT), AnnotationSlot.AFTER_WORKFLOW, '</details>',
     '<details><summary>Direct and lesion-conversion coordinate modes</summary>',
     info(SEQUENCING_ENDING), '</details></div>',
 ))

def selftest():
 import re
 from checks import Check, Source, have
 from storage import sources_root
 c=Check();source=Source(sources_root()/HERE.parent.name/'j.molcel.2020.03.027_supp_mmc2_Methods_S1.pdf.txt','published MethodsS1 p4')
 if have(c,source,label='MethodsS1 oligos'):
  text=re.sub(r'\s+','',source.path.read_text())
  for name,seq in [('3898',SPLINT_CORE+'NNNNN*N-NH2'),('3899','PO4-'+PROXIMAL+'-Bio'),('3790',SECOND),('3791',DISTAL1),('3792',DISTAL2),('P5',P5),('P7',il.P7+'(X)6'+P7_ARM)]:c('source '+name,seq in text,True)
 graph=protocol_graph()
 c('End polishing receives the eluate with original beads',graph.steps['end_repair'].inputs[0].material,'polishing_input')
 c('Fresh bead cleanup receives the first post-ligation eluate',graph.steps['pre_pcr_cleanup'].inputs[0].material,'first_pre_pcr_eluate')
 c('PCR consumes its allocated aliquot of the second eluate',graph.steps['pcr'].inputs[0].material,'pre_pcr_aliquot')
 render_page()
 c.report()
