"""Vendor-revision-owned native molecular declaration."""
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from protocol_model import molecule, role
from protocol_graph import DetailView, ProtocolGraph, MaterialKind as M, InputRole as I, StepKind as K, SequencingPlan, Disposition, Terminal, SourceDiscrepancy, SourceClaim, AnnotationSlot
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex,blunt_duplex_scene,dA_tailed_scene
import illumina as il
import seqprimers as sp
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
SEQUENCING_INTRO = ("These standard Illumina primers have computed compatible sites on "
                    "the retained E7335 example. The example does not identify a loaded "
                    "sequencing primer, acquired index, cycle count or run-specific read orientation.")
SEQUENCING_UNAVAILABLE = SEQUENCING_INTRO
SEQUENCING_ENDING = SEQUENCING_INTRO
CAVEAT='This reference uses the separately sold E7335 single-index oligos. Index 1 is the illustrated vendor option. No sequencing run is assigned. The ligation view shows a local compatible end; the full loop-to-insert assembly and the extent of native USER cleavage remain open.'
I5=feature('sample_i5','sample_index','unknown')
I7=feature('sample_i7','sample_index','unknown')
def ss(label,parts):return molecule(label,tuple(parts))
def endpoint(label,payload,left,right):return Construct((left,*payload,right),name=label)
def recover(g,key,template,label,state=None,kind=M.MOLECULAR):
 reagent=g.input(key+'_selection',label,M.SELECTION)
 kept=g.product(key+'_retained','recovered '+template.label,kind,state=template.state if state is None else state)
 waste=g.product(key+'_waste','physically removed supernatant/washes or excluded bead fraction',M.WASTE)
 g.react(key,label,K.CLEANUP,((template,I.TEMPLATE),(reagent,I.SELECTION)),(kept,waste),changes_molecule=False)
 g.discard(waste,'Physical non-retained fraction; complete species-specific depletion is not inferred.')
 return kept

def pcr(g,key,template,state,label,forward,reverse,polymerase):
 product=g.product(key+'_product',label+' product',M.MOLECULAR,state=state)
 residual=g.product(key+'_residual','original-template and other co-carried molecular classes; recovery unassigned',M.MOLECULAR,state=template.state)
 inputs=[(template,I.TEMPLATE),(forward,I.STRUCTURAL),(polymerase,I.CATALYST)]
 if reverse is not None:inputs.insert(2,(reverse,I.STRUCTURAL))
 first_strand = Construct(template.state.strands['firstDNA'].segs,
                          name='Retained USER-treated first-strand class')
 leading_arm, _, d_a, trailing_arm = first_strand
 first_copy = PrimerExtension(
     first_strand, REVERSE, len(d_a.top + trailing_arm.top),
     'The last bases of Index Primer 1 pair to the opened adapter arm and the adjacent '
     'ligation-derived dA on the representative retained first strand.',
 )
 opposite = PrimerExtension(
     first_copy.product('Copy made by E7335 Index Primer 1'), UNIVERSAL, len(leading_arm.top),
     'The universal primer pairs with the copied Read 1 arm on the Index 1 daughter '
     'if the first copying reaction reaches that arm.',
 )
 geometry = StrandPCRGeometry(
     template.state,
     (PCRStrandContact('firstDNA', reverse.id, REVERSE, first_copy.anneal_nt),),
     first_copy.statement,
 )
 g.react(key,label,K.PCR,inputs,(product,residual),geometry=geometry)
 g.annotate(DetailView(key, 'INFERRED — universal primer on the first PCR daughter',
                       opposite.statement, state=opposite.rows()))
 g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'PCR does not chemically erase original templates or physically purify co-carried polymers; later recovery is unassigned.'))
 return product

def sequence(g,current):
 lib=g.product('library','source-qualified sequencing library',M.LIBRARY,state=current.state)
 g.react('retain_library','Retain recovered library for sequencing',K.GENERIC,((current,I.TEMPLATE),),(lib,),changes_molecule=False)
 g.sequence(lib, SequencingPlan(library=lib.state, primers=SEQ_PRIMERS,
                                acquisition="unspecified", limitation=SEQUENCING_UNAVAILABLE))
 return lib

TITLE='NEBNext Ultra II Directional RNA'
NOTES='01_nebnext-ultra-ii-directional-rna.html'
SOURCE='<a href="https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7760_e7765.pdf">NEB E7760/E7765 original manual v7.0_4/25</a>, selectedSection4 purified mRNA/rRNA-depleted RNA.'
SUMMARY = ("The view starts with the directional cDNA duplex. Earlier random-primed reverse "
           "transcription produced the first strand, while second-strand synthesis incorporated "
           "dUTP into its complement. USER treatment and the illustrated E7335 PCR follow adapter "
           "ligation. The view ends at recovered library before the analytical sample is withdrawn.")
CAVEAT+=' The dUTP-marked second strand and USER reagents are source-known; USER cleavage/strand-selectivity and native adapter processing are inferred, not a validated complete-destruction mechanism. No second-strand primer pool is invented from a buffer name. The blunt duplex and opposed dA tails are inferred from the combined End Prep and selected dT-adapter chemistry.'
OLIGOS = "NEB E7335 Index Primer Set 1 manual v8.0, pp. 5 and 9"
HAIRPIN = il.NEBNEXT_HAIRPIN_MODEL
INDEX_1_IN_PRIMER = "CGTGAT"
SAMPLE = feature("directional_library_i7", "sample_index", "fixed",
                 note="NEB E7335 Index Primer 1")
INDEX = Segment("i7 as carried by Index Primer 1", INDEX_1_IN_PRIMER, feature=SAMPLE)
UNIVERSAL = Construct([
    Segment("Universal PCR primer", il.NEBNEXT_UNIVERSAL_PRIMER, note="3′ terminal phosphorothioate bond"),
])
REVERSE = Construct([
    Segment("P7 arm", il.P7), INDEX,
    Segment("Reverse primer annealing arm", il.TRUSEQ_READ2, note="3′ terminal phosphorothioate bond"),
])
FINAL_LIBRARY = Construct([
    Segment("Universal-primer derived arm", il.NEBNEXT_UNIVERSAL_PRIMER),
    role("daughter cDNA insert; source RNA sequence unassigned"),
    Segment("Opposite primer-derived arm", revcomp(il.TRUSEQ_READ2)),
    Segment("Opposite strand of i7", revcomp(INDEX_1_IN_PRIMER), feature=SAMPLE),
    Segment("P7 complement in 5′ to 3′ orientation", revcomp(il.P7)),
], name="Representative amplified E7335 single-index library")
FINAL_CAPTION = "Representative E7335 single-index library. Index 1 is shown as a reagent choice. Read acquisition remains open."
FRAG_MINUTES=(8,15)
RT_PROGRAM=((25,10),(42,15),(70,15))
SECOND_STRAND=(16,60)

def reaction_state(stage,adapted=False):
 sc=Scene()
 first=[role('first-strand DNA copied from source RNA; native sequence unassigned')]
 if adapted:
  if stage == "user":
   first = [Segment("Opened Read 1 arm", il.NEBNEXT_ARM_READ1), *first,
            Segment("Ligation-derived dA", "A"), Segment("Opened Read 2 arm", il.NEBNEXT_ARM_READ2)]
  else:
   first = [Segment("Left hairpin stem and ligating dT", HAIRPIN.right_stem + HAIRPIN.overhang_3),
            *first, Segment("Ligation-derived dA", "A"), Segment("Right hairpin stem", HAIRPIN.left_stem)]
 sc.strand('firstDNA',first,label='normal first-strand DNA; source RNA-complement lineage')
 if stage!='first':
  second=[role('physical second-strand DNA made with dUTP Mix; dU positions unassigned')]
  if stage=='user':second=[role('native dU-bearing second strand and possible USER-cleaved fragments; extent/survival unassigned',inferred=True)]
  if adapted:second=[role('native second-strand adapter context A'),*second,role('native second-strand adapter context B')]
  sc.strand('secondDNA',second,label='independent opposite-strand/processed class; not chemically converted to normal daughter DNA')
 sc.strand('RNA',[role('source RNA and possible RNA-derived products; exact retention/processing unassigned')],label='independent RNA population')
 return sc

def directional_end_state(*, tailed=False):
 body=Segment('unknown cDNA interval','X'*24,placeholder=True)
 if tailed:
  prep=EndPreparedDuplex(Construct((body,)),five_prime_phosphate=None,overhang_inferred=True)
  sc=dA_tailed_scene(prep)
 else:
  sc=blunt_duplex_scene(Construct((body,)))
 sc.strands['top'].label='Normal first-strand DNA'
 sc.strands['bottom'].label='Opposite dUTP-marked second-strand DNA'
 sc.note('top','Schematic insert width; native sequence, length and 5′ chemistry unassigned.')
 sc.strand('RNA',[role('independent source RNA-derived population; recovery unassigned')],
           label='Separate RNA-derived material')
 return sc

def hairpin_stock():
 return Construct([
     Segment("NEBNext non-indexed hairpin", HAIRPIN.sequence,
             note="5′ phosphate; internal dU; phosphorothioate bond before 3′ dT"),
 ], name="E7335 adapter E7337")


def ligation_ready(substrate):
 tail = substrate.strands["top"].segs[-1]
 sc = Scene()
 sc.strand("fragment", [role("end-prepared cDNA"), tail])
 sc.anneal("adapter", [Segment("hairpin stem interval", HAIRPIN.right_stem),
                      Segment("dT", HAIRPIN.overhang_3)],
           to="fragment", pair=("dT", tail.name), label="Regional E7335 adapter end")
 donor = sc.ligation_end("adapter", "dT", kind="cohesive", polarity="3-prime")
 return sc, donor


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 rna=g.input('rna','DNA-free purified mRNA or rRNA-depleted RNA; Section4',M.BIOLOGICAL,state=ss('source RNA',(role('source RNA'),)),primary=True)
 buffer=g.input('fragment_buffer','First Strand Synthesis Reaction Buffer',M.CONDITION)
 primer_stock=g.input('random_primers','NEBNext Random Primers (E7422); NEB manual E7760/E7765 does not print their length or sequence',M.OLIGO)
 fragments=g.product('fragmented','Fragmented and primed RNA',M.MOLECULAR,
                     state=ss('primed RNA',(role('RNA fragments with unassigned boundaries'),)))
 primer=g.product('carried_random_primers','Random Primers carried into first-strand synthesis',
                  M.OLIGO, state=primer_stock.state)
 g.react('fragment','Fragment and prime source RNA §4.1',K.FRAGMENTATION,
         ((rna,I.TEMPLATE),(buffer,I.CONDITION),(primer_stock,I.STRUCTURAL)),
         (fragments,primer),source=SOURCE+' §4.1–4.2')
 ssr=g.input('strand_reagent','NEBNext Strand Specificity Reagent (E7766); NEB does not disclose its composition',M.CONDITION)
 rt=g.input('rt','NEBNext First Strand Synthesis Enzyme Mix',M.CATALYST)
 rt_program=g.input('rt_program','25 °C 10 min, 42 °C 15 min, 70 °C 15 min (§4.2)',M.CONDITION)
 first=g.product('first','RNA plus actual first-strand cDNA',M.MOLECULAR,state=reaction_state('first'))
 g.react('rt_copy','Synthesize first-strand cDNA §4.2',K.REVERSE_TRANSCRIPTION,((fragments,I.TEMPLATE),(primer,I.STRUCTURAL),(ssr,I.CONDITION),(rt,I.CATALYST),(rt_program,I.CONDITION)),(first,))
 second_source = 'NEB E7760/E7765 manual v7.0_4/25, §4.3'
 dutp=g.input('dutp_buffer','Second Strand Synthesis Reaction Buffer with dUTP Mix',
             M.MOLECULAR,source=second_source)
 second_nt=g.product('second_strand_nucleotide_component','Nucleotides including dUTP from the supplied buffer',
                     M.MOLECULAR)
 second_buf=g.product('second_strand_buffer_component','Reaction buffer from the same supplied stock',
                      M.CONDITION)
 g.react('inventory_second_strand_stock','Identify the dUTP and buffer contributions in the same stock',
         K.GENERIC,((dutp,I.TEMPLATE),),(second_nt,second_buf),changes_molecule=False,source=second_source)
 g.declare_reviewed_scope(('inventory_second_strand_stock',), second_source)
 enzyme=g.input('second_enzyme','NEBNext Second Strand Synthesis Enzyme Mix',M.CATALYST)
 second_program=g.input('second_program','16 °C 60 min (§4.3)',M.CONDITION)
 second=g.product('second','normal firstDNA and physical dU-bearing secondDNA',M.MOLECULAR,state=reaction_state('second'))
 g.react('second_copy','Synthesize second-strand DNA using source dUTPMix §4.3',K.EXTENSION,((first,I.TEMPLATE),(second_nt,I.STRUCTURAL),(second_buf,I.CONDITION),
           (enzyme,I.CATALYST),(second_program,I.CONDITION)),(second,),source=second_source)
 clean1=recover(g,'ds_cleanup',second,'§4.4 1.8X144µl beads; twoEtOH washes; recover50µl')
 end_source = 'NEB E7760/E7765 manual v7.0_4/25, §4.5'
 er = g.input('endprep', 'Ultra II End Prep Enzyme Mix', M.CATALYST, source=end_source)
 end_buffer = g.input('endprep_buffer', 'Ultra II End Prep Reaction Buffer',
                      M.CONDITION, source=end_source)
 tailed = g.product('tailed', 'INFERRED — opposed 3′ dA cDNA ends',
                    M.MOLECULAR, state=directional_end_state(tailed=True), inferred=True)
 g.react('end_repair', 'INFERRED — repair and A-tail the directional duplex in one End Prep reaction',
         K.END_REPAIR, ((clean1, I.TEMPLATE), (er, I.CATALYST), (end_buffer, I.CONDITION)),
         (tailed,), source=end_source)
 g.annotate(DetailView('end_repair', 'INFERRED — blunt duplex before dA addition',
                      'The intermediate is represented within the combined End Prep reaction.',
                      state=directional_end_state()))
 adapter=g.input('adapter','E7335 non-indexed dU hairpin E7337',M.ADAPTER,
                 state=hairpin_stock(),source=OLIGOS)
 ligation_source = 'NEB E7760/E7765 manual v7.0_4/25, §4.6.2'
 ligase = g.input('ligase', 'NEBNext Ultra II Ligation Master Mix', M.CATALYST, source=ligation_source)
 enhancer = g.input('ligation_enhancer', 'NEBNext Ligation Enhancer stock', M.CONDITION,
                    source=ligation_source)
 g.declare_reviewed_scope((enhancer.id,), ligation_source)
 adapted=g.product('adapted','native adapter-ligated directional DNA/RNA mixture',M.MOLECULAR,state=reaction_state('second',True))
 contact, hairpin_tip = ligation_ready(tailed.state)
 recipient = next(end for end in tailed.state.overhangs if end.strand == "top")
 g.react('ligate','Ligate native adapter §4.6',K.LIGATION,((tailed,I.TEMPLATE),(adapter,I.STRUCTURAL),(ligase,I.CATALYST),(enhancer,I.CONDITION)),(adapted,),geometry=AdapterLigationGeometry.known(
         'cohesive', tailed.state, contact, contact_pairs=((hairpin_tip, recipient),), statement='The selected E7335 3′ dT supports a complementary cDNA 3′ dA reference. The local junction window omits the distal hairpin loop.'))
 user=g.input('user','NEBNext USER Enzyme added to the ligation tube',M.CATALYST)
 user_program=g.input('user_program','3 µl USER, 37 °C 15 min (§4.6.5–6)',M.CONDITION)
 opened = reaction_state('user', True)
 mixture = reaction_state('user', True)
 mixture.strand('adapter cleavage companions', [
     role('Possible USER-cleaved adapter pieces and reaction companions', inferred=True)
 ], label='Co-present material before cleanup')
 treated = g.product('user_treated', 'USER-treated mixture with first-strand DNA, dU-derived classes and RNA',
                     M.MOLECULAR, state=mixture, inferred=True)
 g.react('user_treat', 'INFERRED molecular cleavage scope — USER treatment §4.6.5–6',
         K.DIGESTION, ((adapted, I.TEMPLATE), (user, I.CATALYST), (user_program, I.CONDITION)), (treated,))
 clean2 = recover(g, 'ligation_cleanup', treated,
                  '§4.7: recover the USER-treated ligation with 0.9× beads', state=opened)
 f=g.input('forward','E7335 universal PCR primer',M.OLIGO,state=UNIVERSAL,source=OLIGOS)
 r=g.input('reverse','E7335 Index 1 PCR primer',M.OLIGO,state=REVERSE,source=OLIGOS)
 pol = g.input('polymerase', '25 µL NEBNext Ultra II Q5 Master Mix', M.CATALYST,
               source='NEB E7760/E7765 manual v7.0_4/25, §4.8.1A')
 amplified=pcr(g,'pcr',clean2,FINAL_LIBRARY,'Amplify the recovered USER-treated DNA with separate tube primers (6–13 cycles by RNA input, §4.8A)',f,r,pol)
 bound=recover(g,'pcr_cleanup',amplified,'Bind DNA to 0.9× beads and remove the unbound liquid (§4.9.1–4)')
 washed=recover(g,'pcr_bead_wash',bound,'Wash retained DNA beads twice with ethanol and air-dry (§4.9.5–7)')
 eluent=g.input('pcr_elution_buffer','23 µL of 0.1× TE',M.CONDITION)
 eluate=g.product('pcr_eluate','Recovered 20 µL library eluate',M.MOLECULAR,state=washed.state)
 residual=g.product('pcr_elution_residue','Beads and residual liquid after eluate transfer',M.MOLECULAR)
 g.react('pcr_elute','Elute the DNA and transfer 20 µL of cleared supernatant (§4.9.8–9)',
         K.EXTRACTION,((washed,I.TEMPLATE),(eluent,I.CONDITION)),(eluate,residual),
         changes_molecule=False)
 g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'The residual volume and DNA recovery are unassigned.'))
 assay=g.product('library_qc','1 µL analytical library aliquot',M.QC,state=eluate.state)
 final=g.product('library_stock','Library stock retained after QC sampling',M.MOLECULAR,state=eluate.state)
 g.react('sample_library_qc','Take a separate Bioanalyzer aliquot (§4.10.1)',K.SPLIT,
         ((eluate,I.TEMPLATE),),(assay,final),changes_molecule=False)
 qc_source='NEB E7760/E7765 manual v7.0_4/25, §4.10'
 chip=g.input('qc_chip','Agilent DNA 1000 or High Sensitivity chip',M.CONDITION)
 readout=g.product('qc_readout','Assayed library size profile',M.QC)
 g.react('measure_library_qc','Assess size distribution on the withdrawn library sample',
         K.GENERIC,((assay,I.TEMPLATE),(chip,I.CONDITION)),(readout,),changes_molecule=False)
 g.mark_terminal(Terminal(readout.id,Disposition.QC,'Independent analytical aliquot.'))
 g.declare_reviewed_scope((chip.id,'measure_library_qc'),qc_source)
 sequence(g,final)
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
REVIEWED=('rna','fragment_buffer','fragment','random_primers','strand_reagent','rt','rt_program','rt_copy','dutp_buffer','second_enzyme','second_program','second_copy','ds_cleanup_selection','ds_cleanup','endprep','endprep_buffer','end_repair','adapter','ligase','ligate','user','user_program','user_treat','ligation_cleanup_selection','ligation_cleanup','forward','reverse','polymerase','pcr','pcr_cleanup_selection','pcr_cleanup','pcr_bead_wash_selection','pcr_bead_wash','pcr_elution_buffer','pcr_elute','sample_library_qc','retain_library','library')
