"""Source-qualified bulk and low-input KAS-seq."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from protocol_model import molecule, role
from protocol_graph import InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan, StepKind as S, Terminal, Disposition
import seqprimers as sp
from illumina import P5, P7, TRUSEQ_READ1, TRUSEQ_READ2
import nextera as nx
PAGE_FILE='kas-seq.html'
TITLE='KAS-seq — reversible guanine tagging and DNA enrichment'
NOTES='01_kas-seq.html'
SOURCE='<a href="https://doi.org/10.1038/s41592-020-0797-9">Wu et al. (2020)</a>, publisher Supplementary Protocol sections1–3; associated accepted manuscript PMC7205578; <a href="https://doi.org/10.1038/s41592-020-0881-1">Author Correction</a>.'
SWIFT_GUIDE = 'Swift Accel-NGS Methyl-Seq DNA Library Kit 30024, version 2.0, pp. 2, 4, 10–13 and Appendix D pp. 18–19.'
LOW_INDEX_SOURCE = (
    "Wu et al. Supplementary Protocol low-input steps 6 and 13–16, Illumina 20027213 "
    "tagmentation UD index set and Illumina Adapter Sequences #1000000002694 v22 pp. 3–4."
)
SUMMARY='N3-kethoxal tags accessible guanines in single-stranded DNA. Azide–DBCO coupling adds biotin for streptavidin enrichment. Bulk sonication/Swift library preparation and low-input tagmentation/on-bead PCR remain distinct branches.'
CAVEAT=('INFERRED — the displayed guanine represents a possible accessible site, not an assigned genomic coordinate or complete labeling. '
'Only fragment enrichment is mapped; the sequencing read does not directly identify the adduct position. '
'The cited Keth-seq reagent paper characterizes the corresponding guanine adduct on RNA. '
'The KAS-seq DNA capture and library steps are taken from the KAS-seq sources. '
'The graph follows the published Supplementary Protocol: bulk click input2µg and RNaseA15min; low-input D4074 and Tn5 15027865. '
'The associated accepted-manuscript Methods instead describes1µg/5min, D4068 and10527865. Those source/version differences are not silently merged. '
'The published correction changes the synthetic-oligo characterization concentration from100mM to100µM; live-cell5mM N3-kethoxal is unchanged. '
 "Bulk uses the shared Swift LT/HT architecture. Low-input uses the printed Nextera-class "
 "arms compatible with the source-named IDT tagmentation index set. Exact stock members remain open.")

@dataclass(frozen=True)
class TaggedDNA:
    """Local chemical label state, separate from unassigned genomic positions.

    These declarations carry the source-described functional group, not an atom-level
    reaction proof or a claim that this position is known in a biological molecule.
    """
    guanine_state: str
    genomic_positions: str='unassigned; representative accessible G only'
    end_architecture: str='unassigned genomic ends'
    rna_component: str='not represented; no absence claim'
    treatment: str=''
    def __post_init__(self):
        if self.guanine_state not in {'accessible G','azido-kethoxal G adduct','biotin-clicked G adduct','heat-deprotected DNA','post-heat adduct status unresolved'}:
            raise ValueError('unknown KAS functional-group state')
    def rows(self):
        sc=Scene()
        segments=[role('genomic flank'),Segment('representative accessible guanine','G',inferred=True),role('genomic flank after selected site')]
        if self.end_architecture.startswith('Tn5-tagged;'):
            sc.strand('opposite', (Segment('Transferred Read 2 arm', nx.READ2_PRIMER, "r2",
                                           inferred=True), *complement_segments(segments)),
                      label='Representative opposite partial strand')
            segments=[Segment('Transferred Read 1 arm', nx.READ1_PRIMER, "r1", inferred=True),
                      *segments]
        sc.strand('dna',segments,label='INFERRED — representative genomic site')
        sc.note('dna','End architecture: '+self.end_architecture)
        if self.treatment:
            sc.note('dna', self.treatment)
        if self.rna_component!='not represented; no absence claim':
            sc.strand('rna',[role(self.rna_component)],label='possible co-isolated RNA material; amount unassigned')
        sc.note('dna',self.guanine_state+'; '+self.genomic_positions)
        if self.guanine_state=='azido-kethoxal G adduct':sc.note('dna','Source: kethoxal adduct at exposed guanine N1/N2, with azide click handle. Watson–Crick-protected guanines are not asserted labeled.')
        if self.guanine_state=='biotin-clicked G adduct':sc.note('dna','Source: DBCO-PEG4-biotin couples to azide; reversible kethoxal linkage remains on guanine until source heating.')
        if self.guanine_state=='heat-deprotected DNA':sc.note('dna','95 C treatment removes the reversible label operationally; released tag chemistry and conversion yield are not assigned.')
        return sc.rows()

# Appendix D prints the same outer 25 P5 bases and Read 1 arm for LT and HT.
# HT has the extra ACAC and an eight-base i5 between these shared regions. The terminal
# 22 bases are present in every printed P7-side option. Only some options
# print AT immediately upstream of this common physical 3′ end.
BULK_P5 = Segment("Shared 25-base P5 interval", P5[:-4], "p5", inferred=True)
BULK_R1 = Segment("Shared Swift Read 1 arm", TRUSEQ_READ1, "r1", inferred=True)
BULK_R2 = Segment("Shared opposite Swift arm", revcomp(TRUSEQ_READ2[:-1]), "r2", inferred=True)
BULK_P7 = Segment("Shared 3′ Swift P7 interval", revcomp(P7)[2:], "p7", inferred=True)
BULK_I5_CHOICE = role("ACAC and i5 only in the HT option", inferred=True)
BULK_I7 = Segment("Swift i7 read window", "N" * 8, "idx", placeholder=True,
                  feature=feature("kas_bulk_i7", "sample_index", "unknown"))
BULK_P7_CHOICE = role("Two additional bases in some Swift options", inferred=True)
ADAPTASE_TAIL = role("Variable Adaptase-added tail", inferred=True)
GENOMIC = Segment("Selected human genomic fragment", "X" * 78, placeholder=True)
BULK_PRIMERS = tuple(sp.TRUSEQ[key] for key in ("R1", "I1"))
LOW_PRIMERS = tuple(sp.NEXTERA[key] for key in ("R1", "I1", "I2"))
LOW_FWD = Construct((
    Segment("P5", P5, "p5"), Segment("i5", "N" * 10, "idx", placeholder=True,
                                    feature=feature("kas_low_i5", "sample_index", "unknown")),
    Segment("S5", nx.S5, "r1"),
), name="20027213-compatible i5 primer family")
LOW_REV = Construct((
    Segment("P7", P7, "p7"), Segment("i7", "N" * 10, "idx", placeholder=True,
                                    feature=feature("kas_low_i7", "sample_index", "unknown")),
    Segment("S7", nx.S7, "r2"),
), name="20027213-compatible i7 primer family")
LOW_CORE = (
    Segment("Read 1N", nx.READ1_PRIMER, "r1", inferred=True), GENOMIC,
    Segment("Read 2N complement", revcomp(nx.READ2_PRIMER), "r2", inferred=True),
)
LOW_LIBRARY = Construct((
    *LOW_FWD.segments[:-1], *LOW_CORE, *complement_segments(LOW_REV.segments[:-1], ""),
), name="Inferred low-input KAS library, compatible with the named tagmentation stock")
FINAL_LIBRARY = LOW_LIBRARY
SEQ_PRIMERS = LOW_PRIMERS
SEQUENCING_ENDING = (
    "Input and enriched fractions are sequenced separately. The enrichment localizes "
    "fragments that carried the reversible tag. Sequencing does not identify which "
    "guanine carried that tag."
)

def _take(g,key,stock,label):
 part=g.product(key+'_selected',label,K.MOLECULAR,state=stock.state)
 rest=g.product(key+'_remainder','Actual untransferred source DNA stock after selected contribution; amount is branch-qualified',K.MOLECULAR,state=stock.state)
 g.react(key,label,S.SPLIT,((stock,R.TEMPLATE),),(part,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Source DNA stock is not entirely consumed by the selected allocation'))
 return part

def _loading_portion(g,prefix,stock):
 lib=g.product(prefix+'_sequenced','Actual sequencing loading portion; volume unassigned',K.LIBRARY,state=stock.state)
 rest=g.product(prefix+'_library_stock','Untransferred prepared library stock; amount unassigned',K.LIBRARY,state=stock.state)
 g.react(prefix+'_load','Actual selected library loading allocation',S.SPLIT,((stock,R.TEMPLATE),),(lib,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'No entire-stock consumption or physical pool is invented'))
 return lib

def _cleanup(g,prefix,substrate,label,*,output_kind=K.MOLECULAR,retained_state=None):
 condition=g.input(prefix+'_condition',label,K.CONDITION)
 state=substrate.state if retained_state is None else retained_state
 recovered=g.product(prefix+'_dna','recovered DNA',output_kind,state=state)
 waste=g.product(prefix+'_waste','removed recovery fractions',K.WASTE)
 g.react(prefix,label,S.CLEANUP,((substrate,R.TEMPLATE),(condition,R.CONDITION)),(recovered,waste))
 g.discard(waste,'Source purification separates discarded fractions; their exact composition and recovery efficiency are unassigned.')
 return recovered


def _front(g,prefix,cells,n3,dbco,rnase,*,extraction,rnase_minutes,click_amount):
 labelled=g.product(prefix+'_labelled','N3-kethoxal-tagged DNA in cells',K.MOLECULAR,state=TaggedDNA('azido-kethoxal G adduct'))
 g.react(prefix+'_label','Label accessible guanines:5mM N3-kethoxal,10min37C',S.CHEMICAL_CONVERSION,((cells,R.TEMPLATE),(n3,R.STRUCTURAL),(g.input(prefix+'_label_conditions','Actual 5 mM labelling medium; 10 min at 37°C',K.CONDITION),R.CONDITION)),(labelled,))
 kit=g.input(prefix+'_extraction',extraction,K.CONDITION)
 extracted=g.product(prefix+'_extracted','isolated adduct-bearing DNA',K.MOLECULAR,state=labelled.state)
 waste=g.product(prefix+'_extraction_waste','DNA-extraction removed fractions',K.WASTE)
 g.react(prefix+'_extract','Isolate DNA into25mM borate pH7',S.EXTRACTION,((labelled,R.TEMPLATE),(kit,R.CONDITION)),(extracted,waste));g.discard(waste,'Source DNA-isolation kit removes unretained material; label-containing RNA contamination is not assumed absent.')
 extracted=_take(g,prefix+'_click_dna',extracted,'Actual 2 µg DNA selected into 85 µl borate for bulk click reaction'if prefix=='bulk'else'Actual 42.5 µl of 43 µl DNA stock for low-input click reaction')
 clicked=g.product(prefix+'_clicked','biotin-clicked DNA preparation with possible RNA carryover',K.MOLECULAR,state=TaggedDNA('biotin-clicked G adduct',rna_component='possible co-isolated RNA carrying RNaseA-sensitive phosphodiester bonds'))
 g.react(prefix+'_click',click_amount+'; DBCO-PEG4-biotin37C90min',S.CHEMICAL_CONVERSION,((extracted,R.TEMPLATE),(dbco,R.STRUCTURAL),(g.input(prefix+'_click_conditions','Actual click reaction in borate/PBS; 37°C for 90 min at 500 rpm',K.CONDITION),R.CONDITION)),(clicked,))
 treated=g.product(prefix+'_rnase_treated','RNaseA-treated DNA preparation',K.MOLECULAR,state=TaggedDNA('biotin-clicked G adduct',rna_component='RNA digestion fragments; completeness not quantified'))
 g.react(prefix+'_rnase','RNaseA37C for'+str(rnase_minutes)+'min',S.DIGESTION,((clicked,R.TEMPLATE),(rnase,R.CATALYST)),(treated,))
 return _cleanup(g,prefix+'_click_cleanup',treated,'DNA Clean & Concentrator D4043; borate elution',retained_state=TaggedDNA('biotin-clicked G adduct'))


def _capture(g,prefix,dna,*,reserve,bead_volume):
 aliquot=g.input(prefix+'_split_condition',reserve,K.CONDITION)
 control=g.product(prefix+'_input','reserved input DNA control',K.MOLECULAR,state=dna.state)
 capture=g.product(prefix+'_capture_input','DNA aliquot for streptavidin enrichment',K.MOLECULAR,state=dna.state)
 g.react(prefix+'_split',reserve,S.SPLIT,((dna,R.TEMPLATE),(aliquot,R.CONDITION)),(control,capture))
 raw=g.input(prefix+'_beads_raw',str(bead_volume)+' µl actual C1 bead stock',K.MOLECULAR)
 prep=g.input(prefix+'_bead_preparation','Source three prewashes with '+str(50 if prefix=='bulk'else 25)+' µl 1× binding/wash buffer, then resuspend in '+str(95 if prefix=='bulk'else 50)+' µl 2× buffer',K.CONDITION)
 beads=g.product(prefix+'_beads','Actual source prewashed/resuspended C1 capture stock',K.SELECTION)
 prewash=g.product(prefix+'_bead_prewash_waste','Actual three prewash fractions',K.WASTE)
 g.react(prefix+'_prepare_beads','Prepare actual C1 beads before capture',S.CLEANUP,((raw,R.TEMPLATE),(prep,R.CONDITION)),(beads,prewash));g.discard(prewash,'Actual source prewash fractions')
 enriched=g.product(prefix+'_enriched','bead-bound enriched DNA',K.MOLECULAR,state=dna.state)
 waste=g.product(prefix+'_unretained','capture supernatant and wash fractions',K.WASTE)
 g.react(prefix+'_capture','Capture biotin-bearing DNA; wash five times',S.AFFINITY_CAPTURE,((capture,R.TEMPLATE),(beads,R.SELECTION)),(enriched,waste));g.discard(waste,'Physical unretained capture/wash fractions; not a claim of perfect exclusion of untagged molecules.')
 return control,enriched


def _bulk_library(g,prefix,dna,cycles):
 def stock(suffix, label, kind, port, *, state=None):
  return g.input(prefix+'_'+suffix,label,kind,state=state,source=SWIFT_GUIDE),port

 adaptase=stock('swift_adaptase_mix','Reference Adaptase reaction mix',K.CONDITION,R.CONDITION)
 genomic_core = GENOMIC
 first=molecule('Adaptase reference product',(
     genomic_core,
     ADAPTASE_TAIL,
     role('first truncated adaptor', inferred=True),
 ))
 adapted=g.product(prefix+'_swift_adapted','DNA with the first reference adaptor at its 3′ end',
                   K.MOLECULAR,state=first,inferred=True)
 g.react(prefix+'_swift_adaptase','INFERRED — tail the selected DNA strand and attach the first truncated adaptor',
         S.CHEMICAL_CONVERSION,((dna,R.TEMPLATE),adaptase),(adapted,),source=SWIFT_GUIDE)
 def duplex_view():
  parts = adapted.state.strands['molecule'].segs
  parent = parts[0]
  complement, = complement_segments((parent,))
  extension_primer = role('first truncated adaptor primer region', inferred=True)
  view = Scene()
  view.strand('parent DNA', parts, label='INFERRED — parent with first adaptor')
  view.anneal('copied DNA', [extension_primer, complement], to='parent DNA',
              pair=(complement.name, parent.name), unpaired=(extension_primer.name,),
              mod3="OH", label='INFERRED — adaptor-primed copy of the genomic interval')
  view.mark('copied DNA', complement.name, 'Extension-derived 3′ hydroxyl at the ligation side')
  view.note('copied DNA', 'Swift places the first truncated adaptor primer region at this copy’s 5′ end. '
            'The native primer sequence and occupied contact remain unassigned.')
  return view

 extension_y1=stock('swift_extension_y1','Reference Reagent Y1 contribution to the Extension mix',
                    K.MOLECULAR,R.STRUCTURAL)
 extension_y2=stock('swift_extension_y2','Reference Enzyme Y2 contribution to Extension mix',
                    K.CATALYST,R.CATALYST)
 duplex=g.product(prefix+'_swift_extended','DNA with a complementary strand copied from the adapted parent',
                  K.MOLECULAR,state=duplex_view(),inferred=True)
 g.react(prefix+'_swift_extend','INFERRED — extend a primer to make the complementary DNA strand',
         S.EXTENSION,((adapted,R.TEMPLATE),extension_y1,extension_y2),(duplex,),source=SWIFT_GUIDE)
 clean=_cleanup(g,prefix+'_swift_extension_cleanup',duplex,
                'Swift reference — recover extended DNA by bead cleanup')
 adapter_view=Scene()
 second_adaptor = role('Second truncated adaptor', inferred=True)
 adapter_view.strand('kit adaptor', [second_adaptor], label='Swift workflow adaptor 2')
 adapter_view.mark('kit adaptor', second_adaptor.name, 'Inferred ligating 5′ side; terminal chemistry unassigned')
 adapter=stock('swift_second_adapter','Reference second truncated adaptor in the ligation reagents',
               K.ADAPTER,R.STRUCTURAL,state=adapter_view)
 ligase=stock('swift_ligase','Reference ligation enzyme B3',K.CATALYST,R.CATALYST)
 ligation_buffer=stock('swift_ligation_buffer','Reference Buffer B1 in the Ligation mix',
                       K.CONDITION,R.CONDITION)
 retained_parent = clean.state.strands['parent DNA']
 retained_copy = clean.state.strands['copied DNA']
 ligated_view = Scene()
 ligated_view.strand('parent DNA', retained_parent.segs, label=retained_parent.label)
 ligated_view.anneal('copied DNA', [*retained_copy.segs, second_adaptor], to='parent DNA',
                     pair=(retained_copy.segs[1].name, retained_parent.segs[0].name),
                     unpaired=(retained_copy.segs[0].name, second_adaptor.name), label=retained_copy.label)
 ligated_view.junction('copied DNA', retained_copy.segs[-1].name, second_adaptor.name,
                       'Workflow reference: copied-strand 3′ end to adaptor 2')
 ligated_view.note('copied DNA', 'The Swift workflow places truncated adaptor 2 at this end. '
                   'Native terminal bases and adaptor activation remain open.')
 ligated=g.product(prefix+'_swift_ligated','Reference DNA with the second truncated adaptor',
                   K.MOLECULAR,state=ligated_view,inferred=True)
 g.react(prefix+'_swift_ligate','INFERRED — ligate the second truncated adaptor after extension',
         S.LIGATION,((clean,R.TEMPLATE),adapter,ligase,ligation_buffer),(ligated,),source=SWIFT_GUIDE,
         geometry=AdapterLigationGeometry.unavailable('Swift v2.0 p. 2 places adaptor 2 on the copied strand. Its exact donor chemistry and terminal bases remain open.',
                                                      clean.state, adapter[0].state))
 prepared=_cleanup(g,prefix+'_swift_ligation_cleanup',ligated,
                   'Swift reference — recover adaptor-bearing DNA by bead cleanup')
 p5_arm = molecule('Documented Swift LT forward arm with the common P5/Read 1 interval',
                   (BULK_P5, BULK_R1))
 p7_arm = molecule('Documented common insert-facing reverse primer interval',
                   (Segment('Shared insert-facing reverse arm', TRUSEQ_READ2[:-1], inferred=True),))
 primers=(stock('swift_p5','Shared Swift forward arm; i5 applies only to HT',
                K.OLIGO,R.STRUCTURAL,state=p5_arm),
          stock('swift_p7','Shared Swift reverse arm; complete order depends on stock',
                K.OLIGO,R.STRUCTURAL,state=p7_arm))
 polymerase=stock('swift_pcr_mix','Reference Enzyme R3 in the Indexing PCR mix',K.CATALYST,R.CATALYST)
 pcr_buffer=stock('swift_pcr_buffer','Reference Buffer R1 in the Indexing PCR mix',K.CONDITION,R.CONDITION)
 pcr_reagent=stock('swift_pcr_reagent','Reference Reagent R2 in the Indexing PCR mix; composition unresolved',
                   K.MOLECULAR,R.STRUCTURAL)
 indexed_reference = Construct(
     (BULK_P5, BULK_I5_CHOICE, BULK_R1, *prepared.state.strands['parent DNA'].segs[:2],
      BULK_R2, BULK_I7, BULK_P7_CHOICE, BULK_P7),
     name="Inferred common Swift 30024 endpoint for bulk KAS",
 )
 amplified=g.product(prefix+'_swift_amplified','Indexed PCR DNA before cleanup',K.MOLECULAR,
                     state=indexed_reference,inferred=True)
 g.react(prefix+'_library_prep','Amplify the bulk library for '+cycles+' PCR cycles',S.PCR,
         ((prepared,R.TEMPLATE),*primers,polymerase,pcr_buffer,pcr_reagent),(amplified,),
         geometry=PCRGeometry.unavailable(prepared.state, reason='Swift v2.0 Appendix D supplies fixed insert-facing arms for both sides. The actual TruSeq indexing option, native precursor ends and occupied sites remain open.'))
 library=_cleanup(g,prefix+'_swift_pcr_cleanup',amplified,
                  'Swift reference — recover the indexed DNA library',output_kind=K.LIBRARY)
 g.declare_reviewed_scope(tuple(prefix+'_'+suffix for suffix in (
     'swift_adaptase_mix','swift_adaptase','swift_extension_y1','swift_extension_y2','swift_extend',
     'swift_extension_cleanup_condition','swift_extension_cleanup','swift_second_adapter',
     'swift_ligase','swift_ligation_buffer','swift_ligate','swift_ligation_cleanup_condition','swift_ligation_cleanup',
     'swift_p5','swift_p7','swift_pcr_mix','swift_pcr_buffer','swift_pcr_reagent','swift_pcr_cleanup_condition','swift_pcr_cleanup',
     'swift_pcr_cleanup_dna',
 )),SWIFT_GUIDE)
 selected=_loading_portion(g,prefix,library)
 acquisition_source='Wu et al. 2020, published Methods, KAS-seq section, DOI 10.1038/s41592-020-0797-9'
 platform=g.input(prefix+'_nextseq','Illumina NextSeq 500',K.CONDITION,source=acquisition_source)
 loaded=g.product(prefix+'_loaded','Selected bulk library presented for single-end acquisition',
                  K.LIBRARY,state=selected.state)
 g.react(prefix+'_present_library','Present the selected bulk library for sequencing',S.GENERIC,
         ((selected,R.TEMPLATE),(platform,R.CONDITION)),(loaded,),
         changes_molecule=False,source=acquisition_source)
 g.declare_reviewed_scope((platform.id,prefix+'_present_library',loaded.id),acquisition_source)
 g.sequence(loaded,SequencingPlan(
     library=indexed_reference, primers=BULK_PRIMERS, read_lengths={'Read 1':80},
     acquired_roles=('Read 1',), unassigned_roles=('Index 1 (i7)',),
     read_uses={'Read 1':'include'},
     limitation='The published Methods report single-end NextSeq 500 reads of 80 bases. '
                'The four matched DMSO-control HEK293 input and IP runs average 83 deposited '
                'bases per spot. The sequencing table uses the Methods’ reported 80-base '
                'read setting. The reason for the difference and the full instrument cycle '
                'mask and selected index remain open. The drawn contacts follow the compatible '
                'Swift constant intervals printed in Appendix D.'))


def _low_library(g,prefix,dna,i5,i7,*,enriched=False):
 water = g.input(prefix+'_water', '20 µl nuclease-free water' if enriched else
                 '15 µl nuclease-free water', K.CONDITION)
 sample = g.product(prefix+'_pcr_sample', '20 µl bead suspension' if enriched else
                    '20 µl diluted control DNA', K.MOLECULAR, state=dna.state)
 g.react(prefix+'_resuspend' if enriched else prefix+'_dilute',
         'Resuspend washed beads' if enriched else 'Dilute the reserved 5 µl input',
         S.GENERIC, ((dna,R.TEMPLATE),(water,R.CONDITION)), (sample,), changes_molecule=False)
 stock=g.input(prefix+'_q5_stock','Actual 25 µl NEBNext Ultra II Q5 Master Mix M0544S allocation for this source PCR',K.MOLECULAR)
 polymerase=g.product(prefix+'_q5_enzyme','Polymerase component of the same actual 25 µl Q5 Master Mix',K.CATALYST)
 nts=g.product(prefix+'_q5_nt','Nucleotide component of the same actual 25 µl Q5 Master Mix; no fresh dNTP dose',K.MOLECULAR)
 buf=g.product(prefix+'_q5_buffer','Buffer component of the same actual 25 µl Q5 Master Mix',K.CONDITION)
 g.react(prefix+'_q5_components','Copresent components of the actual prepared stock; no physical separation or extra additions',S.GENERIC,((stock,R.TEMPLATE),),(polymerase,nts,buf),changes_molecule=False)
 def low_duplex(label, note):
  view = Scene.duplex(LOW_CORE, on=GENOMIC.name, label=label)
  view.note("top", note)
  return view

 extended_state = low_duplex(
     "Inferred low-input extension product",
     "Both transfer arms bound the selected genomic interval. The adduct position is unassigned.",
 )
 filled = g.product(prefix+'_extended', 'Low-input DNA after initial extension', K.MOLECULAR,
                    state=extended_state)
 program_source = 'Published Supplementary Protocol MOESM1 low-input step 14'
 extension_program = g.input(prefix+'_extension_program', '72 °C for 5 minutes',
                             K.CONDITION, source=program_source)
 cycling_program = g.input(prefix+'_cycling_program', '15 cycles of 98 °C for 10 s, '
                           '60 °C for 30 s and 72 °C for 1 min',
                           K.CONDITION, source=program_source)
 g.declare_reviewed_scope((extension_program.id, cycling_program.id), program_source)
 supplies = ((i5,R.STRUCTURAL),(i7,R.STRUCTURAL),(polymerase,R.CATALYST),
             (nts,R.STRUCTURAL),(buf,R.CONDITION))
 carried = tuple((g.product(prefix+'_carried_'+item.id, item.label+' carried in the same reaction',
                            item.kind, state=item.state), role) for item,role in supplies)
 g.react(prefix+'_initial_extension', 'Initial extension in the assembled PCR reaction',
         S.EXTENSION, ((sample,R.TEMPLATE), *supplies, (extension_program,R.CONDITION)),
         (filled, *(item for item,_ in carried)),
         source='Published Supplementary Protocol MOESM1 low-input steps 12–14')
 preheat = g.input(prefix+'_preheat_condition', '95 °C for 10 minutes', K.CONDITION)
 heated = g.product(prefix+'_preheated', 'Preheated low-input PCR template', K.MOLECULAR,
                    state=low_duplex("Inferred preheated low-input DNA",
                                     "The two arms are retained through heating. The exact "
                                     "strand and adduct populations remain open."))
 g.react(prefix+'_preheat', 'Preheat before cycling', S.THERMAL_TREATMENT,
         ((filled,R.TEMPLATE),(preheat,R.CONDITION)), (heated,))
 amplified=g.product(prefix+'_amplified','low-input indexed PCR products',K.MOLECULAR,state=LOW_LIBRARY)
 forward, reverse = (item for item, _ in carried[:2])
 g.react(prefix+'_pcr', 'Amplify and index the low-input tagmentation ends', S.PCR,
         ((heated, R.TEMPLATE), *carried, (cycling_program, R.CONDITION)), (amplified,),
         geometry=StrandPCRGeometry(
             heated.state,
             (PCRStrandContact("bottom", forward.id, LOW_FWD, len(nx.S5)),
              PCRStrandContact("top", reverse.id, LOW_REV, len(nx.S7))),
             "Compatible Nextera S5 and S7 landing sites retain both 10-base index families.",
         ), source=LOW_INDEX_SOURCE)
 library=_cleanup(g,prefix+'_cleanup',amplified,'Remove beads if enriched; MinElute PCR purification;200–600bp',output_kind=K.LIBRARY)
 g.sequence(_loading_portion(g, prefix, library), SequencingPlan(
     library=LOW_LIBRARY, primers=LOW_PRIMERS, acquired_roles=("Read 1",),
     unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
     limitation="Publisher low-input protocol gives a single-end read without its length. "
                "The installed arms support compatible contacts. The exact historical 10-base "
                "members and instrument index recipes remain open.",
 ))


def protocol_graph():
 g=ProtocolGraph(TITLE,authority='Published Supplementary Protocol, MOESM1 sections1–3; associated manuscript Results/Methods; correction2020')
 bulk=g.input('bulk_cells','bulk1–5million mammalian cells',K.BIOLOGICAL,state=TaggedDNA('accessible G'),primary=True)
 low=g.input('low_cells','alternative low-input1000/5000/10000cells',K.BIOLOGICAL,state=TaggedDNA('accessible G'),primary=True)
 n3=g.input('n3_kethoxal','Actual N3-kethoxal reagent stock; 500 mM stock diluted to 5 mM per source branch reaction, aggregate allocation unassigned',K.MOLECULAR)
 dbco=g.input('dbco','Actual 20 mM DBCO-PEG4-biotin reagent stock; 5 µl bulk/2.5 µl low-input additions in borate/PBS',K.MOLECULAR)
 rnase=g.input('rnase_a','RNaseA',K.CATALYST)
 bulk_dna=_front(g,'bulk',bulk,n3,dbco,rnase,extraction='PureLink K182001;25mM borate elution',rnase_minutes=15,click_amount='2µg DNA in100µL click mixture')
 low_dna=_front(g,'low',low,n3,dbco,rnase,extraction='Quick-DNA Microprep Plus D4074;43µL borate elution',rnase_minutes=5,click_amount='42.5µL DNA in50µL click mixture')
 bulk_dna=_take(g,'bulk_shear_dna',bulk_dna,'Actual 1 µg of biotinylated DNA stock selected for 100 µl sonication')
 sonication=g.input('bulk_sonication_condition','Bioruptor Pico30cycles30s-on/off;150–350bp',K.CONDITION)
 fragmented=g.product('bulk_fragmented','sonicated biotinylated genomic fragments',K.MOLECULAR,state=bulk_dna.state)
 g.react('bulk_fragment','Sonicate1µg tagged DNA in100µL borate',S.FRAGMENTATION,((bulk_dna,R.TEMPLATE),(sonication,R.CONDITION)),(fragmented,))
 control,enriched=_capture(g,'bulk',fragmented,reserve='Reserve5µL of100µL input;95µL for enrichment',bead_volume=10)
 heat=g.input('bulk_heat','Source 95 °C heat treatment',K.CONDITION)
 ice=g.input('bulk_heat_ice','Immediate chilling on ice after bulk heat treatment',K.CONDITION)
 for prefix,dna in [('bulk_input',control),('bulk_enriched',enriched)]:
  heated=g.product(prefix+'_heated','heat-treated DNA; reversible label removed',K.MOLECULAR,state=TaggedDNA('heat-deprotected DNA'))
  bulk_source = 'Published KAS-seq Supplementary Protocol, bulk steps 11–12'
  g.react(prefix+'_heat', 'Heat the enriched bead suspension' if prefix == 'bulk_enriched'
          else 'Heat the reserved DNA solution in parallel', S.THERMAL_TREATMENT,
          ((dna,R.TEMPLATE),(heat,R.CONDITION)),(heated,),source=bulk_source)
  chilled_input = heated
  if prefix == 'bulk_enriched':
   magnet = g.input('bulk_elution_magnet', 'Magnetic rack for eluate separation',
                    K.SELECTION, source=bulk_source)
   chilled_input = g.product('bulk_enriched_eluate', 'Transferred supernatant containing enriched DNA',
                              K.MOLECULAR, state=heated.state)
   residual=g.product('bulk_residual_beads','C1 beads and associated material after elution',K.MOLECULAR)
   g.react('transfer_bulk_eluate', 'Magnetically clear and transfer the heated supernatant',
           S.EXTRACTION, ((heated, R.TEMPLATE), (magnet, R.SELECTION)), (chilled_input, residual),
           changes_molecule=False, source=bulk_source)
   g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,
                           'Residual source beads are excluded from the eluate. Later fate is unassigned.'))
   g.declare_reviewed_scope((magnet.id, 'transfer_bulk_eluate'), bulk_source)
  cooled=g.product(prefix+'_cooled','Heat-recovered DNA after immediate chilling',
                   K.MOLECULAR,state=heated.state)
  g.react(prefix+'_chill','Chill the heat-treated DNA on ice',S.THERMAL_TREATMENT,
          ((chilled_input,R.TEMPLATE),(ice,R.CONDITION)),(cooled,),changes_molecule=False)
  _bulk_library(g,prefix,cooled,'7–8' if prefix=='bulk_input' else '12–14')
 g.declare_reviewed_scope(('bulk_heat_ice','bulk_input_chill','bulk_enriched_chill'),
                          'Published KAS-seq Methods and Supplementary Protocol, bulk library preparation')
 tn5=g.input('low_tn5','Tagmentation DNA Enzyme15027865',K.CATALYST)
 buffer=g.input('low_tn5_buffer','Buffer15027866;37C30min;1.5/2/5µL enzyme for1000/5000/10000cells',K.CONDITION)
 transfer_arms = Scene()
 transfer_arms.strand("Read 1N transfer strand", (Segment("Read 1N", nx.READ1_PRIMER, "r1"),))
 transfer_arms.strand("Read 2N transfer strand", (Segment("Read 2N", nx.READ2_PRIMER, "r2"),))
 adapters=g.input('low_loaded_adapters', 'Compatible Nextera transfer strands',
                  K.ADAPTER, state=transfer_arms, inferred=True, source=LOW_INDEX_SOURCE)
 low_dna=_take(g,'low_tagment_dna',low_dna,'Actual 23.5/23/20 µl selected from 25 µl according to 1000/5000/10000-cell branch; selected branch unassigned')
 tagged=g.product('low_tagmented','Tn5-tagged biotinylated genomic DNA',K.MOLECULAR,state=TaggedDNA('biotin-clicked G adduct',end_architecture='Tn5-tagged; inferred mixed Nextera transfer arms'))
 g.react('low_tagment','Tagment biotinylated DNA before enrichment',S.TAGMENTATION,((low_dna,R.TEMPLATE),(adapters,R.STRUCTURAL),(tn5,R.CATALYST),(buffer,R.CONDITION)),(tagged,))
 purified=_cleanup(g,'low_tagment_cleanup',tagged,'DNA Clean & Concentrator D4043;55µL borate elution')
 low_control,low_enriched=_capture(g,'low',purified,reserve='Reserve5µL of55µL input;50µL for enrichment (not5%)',bead_volume=5)
 i5 = g.input('low_i5', LOW_FWD.name, K.OLIGO, state=LOW_FWD, inferred=True, source=LOW_INDEX_SOURCE)
 i7 = g.input('low_i7', LOW_REV.name, K.OLIGO, state=LOW_REV, inferred=True, source=LOW_INDEX_SOURCE)
 _low_library(g,'low_input',low_control,i5,i7)
 _low_library(g,'low_enriched',low_enriched,i5,i7,enriched=True)
 # Curator-written source inventory; do not derive coverage from graph keys.
 targets=('bulk_cells','low_cells','n3_kethoxal','dbco','rnase_a','bulk_labelled','bulk_label','bulk_extraction','bulk_extracted','bulk_extraction_waste','bulk_extract','bulk_clicked','bulk_click','bulk_rnase_treated','bulk_rnase','bulk_click_cleanup_condition','bulk_click_cleanup_dna','bulk_click_cleanup_waste','bulk_click_cleanup','low_labelled','low_label','low_extraction','low_extracted','low_extraction_waste','low_extract','low_clicked','low_click','low_rnase_treated','low_rnase','low_click_cleanup_condition','low_click_cleanup_dna','low_click_cleanup_waste','low_click_cleanup','bulk_sonication_condition','bulk_fragmented','bulk_fragment','bulk_split_condition','bulk_input','bulk_capture_input','bulk_split','bulk_beads','bulk_enriched','bulk_unretained','bulk_capture','bulk_heat','bulk_input_heated','bulk_input_heat','bulk_input_library_prep','bulk_enriched_heated','bulk_enriched_heat','bulk_enriched_library_prep','low_tn5','low_tn5_buffer','low_loaded_adapters','low_tagmented','low_tagment','low_tagment_cleanup_condition','low_tagment_cleanup_dna','low_tagment_cleanup_waste','low_tagment_cleanup','low_split_condition','low_input','low_capture_input','low_split','low_beads','low_enriched','low_unretained','low_capture','low_i5','low_i7','low_input_extended','low_input_initial_extension','low_input_amplified','low_input_pcr','low_input_cleanup_condition','low_input_cleanup_dna','low_input_cleanup_waste','low_input_cleanup','low_enriched_extended','low_enriched_initial_extension','low_enriched_amplified','low_enriched_pcr','low_enriched_cleanup_condition','low_enriched_cleanup_dna','low_enriched_cleanup_waste','low_enriched_cleanup')
 g.declare_reviewed_scope(targets,g.authority)
 g.declare_reviewed_scope(('bulk_label_conditions','bulk_click_conditions','low_label_conditions','low_click_conditions','bulk_click_dna', 'low_click_dna', 'bulk_shear_dna', 'low_tagment_dna', 'bulk_beads_raw', 'bulk_bead_preparation', 'bulk_prepare_beads', 'low_beads_raw', 'low_bead_preparation', 'low_prepare_beads', 'low_input_q5_stock', 'low_input_q5_components', 'low_enriched_q5_stock', 'low_enriched_q5_components', 'bulk_input_load', 'bulk_input_sequenced', 'bulk_enriched_load', 'bulk_enriched_sequenced', 'low_input_load', 'low_input_sequenced', 'low_enriched_load', 'low_enriched_sequenced'),'Published MOESM1 protocol sections 1/3: actual selected DNA contributions, prewashed C1 stock, 25 µl Q5 Master Mix, Swift PCR supply classes and actual sequencing loading fractions. Bookkeeping views preserve known same-stock components, not fresh doses; whole kit formulation unassembled.')
 g.declare_reviewed_scope(
     ('low_input_water', 'low_input_dilute', 'low_enriched_water', 'low_enriched_resuspend',
      'low_input_preheat_condition', 'low_input_preheat',
      'low_enriched_preheat_condition', 'low_enriched_preheat'),
     'Published MOESM1 low-input steps 12–14: control dilution, bead resuspension, '
     'and precycling heat after the initial extension.')
 return g.require_publishable()


def walkthrough(graph):
 from chemdraw import MolecularState, Workflow

 start = graph.materials['bulk_fragmented']
 workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
 for action, key, note in (
     ('Retain tag-bearing fragments by affinity capture', 'bulk_enriched',
      'The input control is reserved before capture and follows its own library preparation.'),
     ('Heat-release enriched genomic DNA', 'bulk_enriched_eluate',
      'Reversing the adduct releases DNA into the collected supernatant.'),
     ('INFERRED — attach the first truncated adaptor', 'bulk_enriched_swift_adapted',
      'The source Swift kit guide establishes the order; exact occupied ends remain open.'),
     ('INFERRED — copy the adapted strand', 'bulk_enriched_swift_extended',
      'The complementary copy provides the substrate for the opposite adaptor.'),
     ('INFERRED — ligate the opposite adaptor', 'bulk_enriched_swift_ligated',
      'The display retains the supported insert-facing region and leaves the exact junction open.'),
     ('INFERRED — install the shared Swift indexed ends', 'bulk_enriched_swift_amplified',
      'The two source configurations share the final P5 and distal P7 positions.'),
     ('Recover indexed bulk DNA', 'bulk_enriched_swift_pcr_cleanup_dna',
      'The retained enriched library and saved input are sequenced separately.'),
 ):
  material = graph.materials[key]
  state = material.state
  if isinstance(state, Construct):
   scene = Scene()
   scene.strand('reference', list(state), label=state.name)
   state = scene
  workflow.react(action, state.rows(), name=material.label, note=note)
 return workflow


def render_page():
 from page import head, table
 from chemdraw import workflow_from_protocol_graph, workflow_panel
 from protocol_views import SequencingReadout, SourceRead, assemble_page, WorkflowSection

 g = protocol_graph()
 return assemble_page(g, (
     head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>'+TITLE+'</h1>',
     '<p>'+SUMMARY+'</p><p>'+SOURCE+' · <a href="01_kas-seq.html">Research note and detailed source differences</a></p>',
     '<h2>Retained bulk molecular route</h2>',
     '<p>Exposed guanines acquire a reversible tag that is coupled to biotin. '
     'From the fragmented DNA, streptavidin selects the biotinylated molecules '
     'and heating releases the enriched DNA for Swift library preparation. '
     'An input aliquot reserved before capture is prepared and sequenced separately.</p>',
     workflow_panel(walkthrough(g)),
     '<p>The published correction replaces 100 mM with 100 µM for the synthetic oligo characterization assay. '
     'The workflows follow the published Supplementary Protocol, whose bulk click and '
     'low-input preparation differ from the accepted manuscript.</p>',
     '<details><summary>Published supplement and accepted-manuscript preparation differences</summary>',
     table(('Item', 'Published Supplementary Protocol', 'Associated accepted manuscript'), (
         ('Bulk click input / RNase A', '2 µg /15 min', '1 µg /5 min'),
         ('Low-input extraction kit', 'D4074', 'D4068'),
         ('Low-input Tn5 identifier', '15027865; buffer 15027866', '10527865'),
         ('Low-input input/capture allocation', '5 µl of 55 µl / 50 µl', 'No separate assignment in inspected paragraph'),
     )),
     '</details>',
     '<h2>Retained low-input molecular route</h2>',
     '<p>Tagmentation precedes the input split and affinity capture. The enriched '
     'DNA remains on beads through the index PCR. The two reactions install '
     'the same types of P5 and P7 ends on the separate fractions.</p>',
     workflow_panel(workflow_from_protocol_graph(g, 'low_enriched_sequenced',
                                                 stop_steps={'low_tagment_dna'})),
     '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
     '<h3>Bulk Swift library</h3>',
     SequencingReadout(
         'bulk_enriched_loaded',
         note="The published Methods report a single 80-base genomic read on NextSeq 500. "
              "Four matched bulk runs average 83 deposited bases per spot. The cause "
              "of the difference remains open.",
         caption="Inferred shared Swift LT/HT terminal architecture from Appendix D.",
         reads=(SourceRead("Read 1", 80, "Genomic DNA from the selected input or capture fraction", "include"),),
         after_html='<p>The LT option has no P5-side index. The HT option has an eight-base i5. '
                    'Both can carry a technical i7 read window. Study index members and index '
                    'acquisition remain open.</p>',
     ).render_library(g),
     '<h3>Low-input tagmentation library</h3>',
     SequencingReadout(
         'low_enriched_sequenced',
         caption="Inferred Nextera arms compatible with the source-named 20027213 tagmentation indexes.",
         reads=(SourceRead("Read 1", "Unassigned", "Genomic DNA from the selected input or capture fraction",
                           "include"),),
     ).render_library(g),
     '<p>' + SEQUENCING_ENDING + ' The 150-base extension happens in alignment processing.</p>',
     '</section>',
     '<details><summary>Full bulk and low-input preparation and material outcomes</summary>',
     WorkflowSection('Source-qualified bulk and low-input workflows'), '</details></main>',
 ))


def selftest():
 from checks import Check
 c=Check()
 g=protocol_graph();render_page()
 c('Labelling reagent molecular, not hidden condition',g.materials['n3_kethoxal'].kind,K.MOLECULAR)
 c('Click reagent molecular, not hidden condition',g.materials['dbco'].kind,K.MOLECULAR)
 c('Bulk click takes selected stock contribution',g.steps['bulk_click'].inputs[0].material,'bulk_click_dna_selected')
 c('Low click takes selected42.5ul portion',g.steps['low_click'].inputs[0].material,'low_click_dna_selected')
 c('Bulk sonication takes selected1ug portion',g.steps['bulk_fragment'].inputs[0].material,'bulk_shear_dna_selected')
 c('Low tagmentation leaves25ulstock remainder','low_tagment_dna_remainder'in g.terminals,True)
 c('Bulk residual beads excluded from library','bulk_residual_beads'in g.terminals,True)
 c('Low-input preheat follows its own extension',
   g.steps['low_enriched_preheat'].inputs[0].material, 'low_enriched_extended')
 for prefix in ('low_input','low_enriched'):
  c(prefix+' Q5 single stock provenance',g.steps[prefix+'_q5_components'].inputs[0].material,prefix+'_q5_stock')
  c(prefix+' PCR geometry views the incoming material state',
    g.steps[prefix+'_pcr'].geometry.template is g.materials[prefix+'_preheated'].state, True)
  c(prefix+' PCR consumes the nucleotide contribution carried through extension',
    any(i.material==prefix+'_carried_'+prefix+'_q5_nt' for i in g.steps[prefix+'_pcr'].inputs),True)
 for prefix in ('bulk_input','bulk_enriched','low_input','low_enriched'):
  c(prefix+' library stock remainder',prefix+'_library_stock'in g.terminals,True)
 for key, plan in g.sequencing.items():
  expected_3_prime = revcomp(P7)[2:] if key.startswith("bulk") else revcomp(P7)
  c(key + ' common 5′ and 3′ ends retained',
    plan.library.top().startswith(BULK_P5.top if key.startswith("bulk") else P5)
    and plan.library.top().endswith(expected_3_prime), True)
  c(key + ' compatible read direction',
    sp.verify(plan.library, plan.primers, required_roles=plan.acquired_roles), [])
 from checks import Source, have
 from storage import sources_root
 swift = Source(sources_root() / HERE.parent.name / "source_pdf_e041f0a1d769b6f938da.pdf.txt",
                "Swift 30024 v2.0 Appendix D")
 if have(c, swift):
  text = swift.path.read_text()
  c("Swift LT prints the 25-base P5 interval and Read 1 without i5",
    BULK_P5.top + TRUSEQ_READ1 in text)
  c("Swift HT has ACAC and eight i5 bases between the shared P5 interval and Read 1",
    P5 + "XXXXXXXX" + TRUSEQ_READ1 in text)
  c("Swift LT/HT share the distal 22 bases across both printed opposite endings",
    all(BULK_R2.top + middle + BULK_P7.top in text for middle in
        ("XXXXXX(XX)", "XXXXXX(XX)AT", "XXXXXXXXAT")))
 c('Publication source gate',g.publication_problems(),[])
 c.report()
