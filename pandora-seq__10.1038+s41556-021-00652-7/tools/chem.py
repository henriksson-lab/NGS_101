"""PANDORA source-owned native pretreatment and historical-kit boundaries."""
from copy import deepcopy
from chemdraw import Construct,Scene,Segment,feature,revcomp
from protocol_model import molecule,role
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry,PrimerExtension
from protocol_graph import DetailView,Highlight,ProtocolGraph,MaterialKind,InputRole,StepKind,SequencingPlan,Terminal,Disposition
from illumina import P5, P7, TRUSEQ_READ2
import seqprimers as sp
TITLE='PANDORA-seq — pan-small-RNA sequencing'
NOTES='01_pandora_seq.html'
SOURCE='Shi et al., Nature Cell Biology(2021), <a href="https://doi.org/10.1038/s41556-021-00652-7">doi:10.1038/s41556-021-00652-7</a>; published PMC8236090 Methods RNA isolation/treatments/library preparation.'
SUMMARY='Pre-size-selected small RNA undergoes terminal repair and internal demethylation, then the source NEBNext E7330S adapter/RT/PCR route.'
CAVEAT='Selected PNK-first/AlkB-second route; the source also compares reversed treatment order. Initial15–50nt selection precedes treatment; library preparation reselects15–45nt. The inferred 3′ and 5′ adapters come from the same catalogue number in the 2025 manual. The separate Takara assay in the paper corroborates the bases. The displayed first strand represents a copy that reaches the inferred 5′ adapter. The historical NEB lot, occupied primer and complete library geometry remain unassigned.'
SEQ_PRIMERS=()
READ_LENGTHS=None
SEQUENCING_INTRO='Source SE50 generally; sperm-head libraries useSE75. Sample-specific index acquisition/width and exact historical sequencing-primer sites remain unassigned.'
SEQUENCING_ENDING=SEQUENCING_INTRO
SEQUENCING_UNAVAILABLE='Native E7330S kit end/junction and primer-binding geometry have not been reconstructed for the2021 version.'
READ_SPECS = (
    sp.read_spec("Read 1", "50 (BGI) or 75 (UC San Diego sperm-head libraries)",
                 "Small-RNA sequence after kit adapter; exact entry site unassigned", "include"),
    sp.read_spec("Index 1 (i7)", None, "Acquisition and selected index species/width unassigned", "undetermined"),
    sp.read_spec("Index 2 (i5)", None, "Presence and acquisition unassigned for the historical kit", "undetermined"),
)
READ_SPECS_NOTE = ("The paper reports two sample-specific run strategies. The graph describes their "
                   "shared read role and leaves a single cycle count unassigned.")
FINAL_LIBRARY=Construct([role('E7330S flow-cell/read end; historical bases unassigned'),role('15–45nt small-RNA-derived DNA'),role('opposite E7330S end; sample index placement unassigned',molecular_feature=feature('pandora_sample','sample_index','unknown'))],name='PANDORA source-limited historical E7330S endpoint')
FINAL_CAPTION='Expected kit endpoint only; actual first-strand cDNA is the PCR input. No2025 index sequence or width is assigned.'
SR3_BASES = 'AGATCGGAAGAGCACACGTCT'
SR5_BASES = 'GUUCAGAGUUCUACAGUCCGACGAUC'
SR_PCR_CONTACT = 'GTTCAGAGTTCTACAGTCCGA'


def forward_copy_reference(first_strand):
 first_strand_regions = first_strand.strands['molecule'].segs
 template = Construct([
     Segment('E7330 SR RT primer reference', revcomp(SR3_BASES), inferred=True),
     *first_strand_regions[1:],
 ], name='Conditional 5′-adapter copy on the retained first-strand model')
 primer=Construct([Segment('2025 SR PCR primer', P5+SR_PCR_CONTACT, inferred=True)],
                  name='E7330 forward PCR comparator')
 return PrimerExtension(template, primer, len(SR_PCR_CONTACT),
                        'NEB E7330 manual p. 20; conditional on copying through the 5′ SR adapter.')

oligos = lambda: ('2025 comparator only — NEBNext E7330 3′ SR adapter — 5′-rApp'+SR3_BASES+'-NH2-3′',
 '2025 comparator only — NEBNext E7330 5′ SR adapter — '
 '5′-' + ''.join('r' + base for base in SR5_BASES) + '-3′',
 '2025 comparator only — NEBNext E7330 SR RT primer — 5′-AGACGTGTGCTCTTCCGATCT-3′',
 '2025 comparator only — NEBNext E7330 SR PCR primer — '
 '5′-' + P5 + SR_PCR_CONTACT[:-1] + '*A-3′',
 "2025 comparator only — NEBNext E7330 index 1 PCR primer (kit example; experiment's index choice unstated) — "
 '5′-CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC*T-3′')

def sr3_segment():
 return Segment('E7330S 3′ SR adapter', SR3_BASES, inferred=True)

def sr3_donor():
 sc = Scene()
 sc.strand('donor', [sr3_segment()], mod5='App', mod3='NH₂')
 sc.ligation_end('donor', 'E7330S 3′ SR adapter', kind='single-strand',
                 polarity='5-prime', owner='adapter',
                 text='Preadenylated adapter donor')
 return sc

def sr5_segment():
 return Segment('E7330S 5′ SR adapter', SR5_BASES, inferred=True, note='RNA oligonucleotide')


def sr5_donor():
 sc = Scene()
 sc.strand('donor', [sr5_segment()], mod3='OH')
 sc.ligation_end('donor', 'E7330S 5′ SR adapter', kind='single-strand',
                 polarity='3-prime', owner='adapter', text='Adapter 3′ OH')
 return sc


def rna_scene(label, *, repaired=False, demethylated=False):
 sc = Scene()
 context = ('small RNA; AlkB-treated, residual modification distribution unassigned'
            if demethylated else 'small RNA; internal modifications heterogeneous')
 sc.strand('RNA', [role(context)], label=label,
           mod5='P' if repaired else '', mod3='OH' if repaired else '')
 return sc


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 total=g.input('total_rna','isolated total RNA',MaterialKind.BIOLOGICAL,state=rna_scene('native total RNA'),primary=True)
 size=g.input('initial_page','15%ureaPAGE;15–50nt excision,diffusion4°C overnight,ethanol precipitation',MaterialKind.SELECTION)
 rna=g.product('small_rna','15–50nt RNA fraction before treatment',MaterialKind.MOLECULAR,state=rna_scene('preselected15–50nt RNA'))
 excluded=g.product('initial_offsize','RNA outside initial selected gel window',MaterialKind.WASTE)
 g.react('initial_size_select','Select15–50nt RNA before enzymatic treatment',StepKind.SELECTION,((total,InputRole.TEMPLATE),(size,InputRole.SELECTION)),(rna,excluded));g.discard(excluded,'Not included in excised source gel fraction; reduces intact tRNA/rRNA substrates for degradation artifacts.')
 pnk=g.input('pnk','T4PNK10U,1mMATP,50µL;37°C20min',MaterialKind.CATALYST)
 repaired=g.product('repaired_rna','PNK-treated RNA targets',MaterialKind.MOLECULAR,state=rna_scene('PNK-treated RNA',repaired=True))
 g.react('end_repair','Repair3′P/cyclic-P and add5′P',StepKind.END_REPAIR,((rna,InputRole.TEMPLATE),(pnk,InputRole.CATALYST)),(repaired,))
 recovery=g.input('pnk_recovery','Add500µLTRIzol;source RNA-isolation procedure',MaterialKind.SELECTION)
 clean=g.product('pnk_clean','RNA recovered afterPNK',MaterialKind.MOLECULAR,state=repaired.state)
 loss=g.product('pnk_waste','TRIzol phases/precipitation washes',MaterialKind.WASTE)
 g.react('recover_pnk','Isolate RNA between the selected treatments',StepKind.EXTRACTION,((repaired,InputRole.TEMPLATE),(recovery,InputRole.SELECTION)),(clean,loss));g.discard(loss,'Source RNA extraction phase/supernatant transfers; molecular partition unspecified.')
 alkb=g.input('alkb','AlkB4µg/ml,Fe/αKG/ascorbate,200ngRNA/50µL;37°C30min',MaterialKind.CATALYST)
 demeth=g.product('demethylated_rna','PNK/AlkB-treated RNA',MaterialKind.MOLECULAR,state=rna_scene('PNK/AlkB-treated RNA',repaired=True,demethylated=True))
 g.react('demethylate','Reduce internal methylation barriers withAlkB',StepKind.CHEMICAL_CONVERSION,((clean,InputRole.TEMPLATE),(alkb,InputRole.CATALYST)),(demeth,))
 ar=g.input('alkb_recovery','Add500µLTRIzol;RNA-isolation procedure',MaterialKind.SELECTION)
 recovered=g.product('treated_clean','recovered doubly treated RNA',MaterialKind.MOLECULAR,state=demeth.state)
 aw=g.product('alkb_waste','postAlkB extraction/precipitation fractions',MaterialKind.WASTE)
 g.react('recover_alkb','Isolate RNA afterAlkB treatment',StepKind.EXTRACTION,((demeth,InputRole.TEMPLATE),(ar,InputRole.SELECTION)),(recovered,aw));g.discard(aw,'Physically excluded source extraction/precipitation fractions.')
 second_size=g.input('library_page','Library Methods:PAGE15–45nt stripe,recoverRNA',MaterialKind.SELECTION)
 selected=g.product('library_rna','15–45nt treated RNA for library preparation',MaterialKind.MOLECULAR,state=recovered.state)
 off=g.product('library_offsize','RNA outside15–45nt excision',MaterialKind.WASTE)
 g.react('library_size_select','Reselect15–45nt RNA for source library preparation',StepKind.SELECTION,((recovered,InputRole.TEMPLATE),(second_size,InputRole.SELECTION)),(selected,off));g.discard(off,'Not present in excised library-preparation gel stripe.')
 a3=g.input('three_adapter','E7330S 3′ SR adapter inferred from vendor catalogue number',MaterialKind.ADAPTER,state=sr3_donor())
 l3=g.input('three_ligation_system','Source3′adapter system;70°C2min,25°C1h or sperm16°C18h',MaterialKind.CATALYST)
 native = selected.state.strands['RNA']
 donor = a3.state.strands['donor']
 ligated_three = Scene()
 ligated_three.strand('RNA', [*native.segs, *donor.segs],
                      label='3′-adapted RNA', mod5=native.mod5, mod3=donor.mod3)
 ligated_three.junction('RNA', native.segs[-1].name, donor.segs[0].name, 'RNA 3′ ligation')
 lig3 = g.product('three_ligated', '3′ adapter-ligated RNA',
                  MaterialKind.MOLECULAR, state=ligated_three)
 g.react('three_ligation','INFERRED — ligate the E7330S 3′ adapter before RT-primer annealing',StepKind.LIGATION,((selected,InputRole.TEMPLATE),(a3,InputRole.STRUCTURAL),(l3,InputRole.CATALYST)),(lig3,),geometry=AdapterLigationGeometry.known('single-strand', selected.state, a3.state, statement='Regional single-strand donor geometry inferred from the same catalogue number; 2021 lot unverified.'))
 primer=g.input('rt_primer','HistoricalE7330S RT primer;physical sequence unassigned',MaterialKind.OLIGO)
 anneal=g.input('anneal_conditions','75°C5min,37°C15min,15°C15min',MaterialKind.CONDITION)
 annealed = deepcopy(lig3.state)
 annealed.strand('RTprimer', [role('separate source RT primer; binding geometry unassigned')],
                 label='RNA-bound/free primer population unresolved')
 primed=g.product('primer_annealed','3′adapted RNA plus RT primer before5′ligation',MaterialKind.MOLECULAR,state=annealed)
 source_primer = 'Published PANDORA-seq Methods, Small RNA library construction and deep sequencing, line 331.'
 carried_primer=g.product('rt_primer_in_5_ligation','RT primer carried into the 5′ adapter reaction',
                          MaterialKind.OLIGO,state=primer.state)
 g.react('anneal_rt_primer','Add and anneal RT primer before 5′ adapter mix',StepKind.HYBRIDIZATION,
         ((lig3,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),(anneal,InputRole.CONDITION)),
         (primed,carried_primer),source=source_primer)
 a5=g.input('five_adapter','E7330S 5′ SR adapter inferred from vendor catalogue number',
            MaterialKind.ADAPTER,state=sr5_donor(),inferred=True)
 l5=g.input('five_ligation_system','Source5′adapter mix;70°C2min,25°C1h',MaterialKind.CATALYST)
 retained = primed.state.strands['RNA']
 donor = a5.state.strands['donor']
 two_adapter_rna = Scene()
 two_adapter_rna.strand('RNA', [*donor.segs, *retained.segs], mod3=retained.mod3,
                       label='RNA carrying both selected adapter arms')
 two_adapter_rna.junction('RNA', donor.segs[-1].name, retained.segs[0].name, 'RNA 5′ ligation')
 two_adapter_rna.junction('RNA', retained.segs[-2].name, retained.segs[-1].name, 'RNA 3′ ligation')
 adapted = deepcopy(two_adapter_rna)
 primer_view = primed.state.strands['RTprimer']
 adapted.strand('RTprimer', primer_view.segs, label=primer_view.label)
 dual=g.product('adapted_rna','two-adapter RNA/RT-primer population',MaterialKind.MOLECULAR,state=adapted)
 rtp_for_rt=g.product('rt_primer_in_rt','RT primer remaining in the same reaction after 5′ ligation',
                      MaterialKind.OLIGO,state=carried_primer.state)
 g.react('five_ligation','INFERRED adapter strands — ligate the 5′ adapter after RT-primer addition',
         StepKind.LIGATION,((primed,InputRole.TEMPLATE),(a5,InputRole.STRUCTURAL),
                            (carried_primer,InputRole.STRUCTURAL),(l5,InputRole.CATALYST)),
         (dual,rtp_for_rt),source=source_primer,geometry=AdapterLigationGeometry.known(
     'single-strand', primed.state, a5.state,
     statement='The matching 2025 E7330 manual supplies the RNA donor. Its 3′ OH joins '
               'the repaired small-RNA 5′ phosphate. The historical lot and RT-primer pairing '
               'remain unassigned.'))
 rt=g.input('reverse_transcriptase','Source first-strand system;70°C2min,50°C1h',MaterialKind.CATALYST)
 source_five = two_adapter_rna.strands['RNA'].segs[0]
 copied_five = Segment('copy through the inferred 5′ SR adapter',
                       revcomp(source_five.top.replace('U','T')), inferred=True)
 ss=molecule('INFERRED — representative first cDNA reaching the 5′ adapter',
             (role('source RT primer retained in cDNA'),
              role('copied 3′ adapter span beyond primer; extent unassigned'),
              role('small-RNA-derived cDNA'), copied_five))
 cdna=g.product('first_strand','first-strand cDNA target including an inferred full-copy class',
                MaterialKind.MOLECULAR,state=ss,inferred=True)
 residual = g.product('rt_rna', 'RNA templates after RT', MaterialKind.MOLECULAR,
                      state=two_adapter_rna)
 g.react('reverse_transcribe','INFERRED full-copy class — reverse-transcribe adapted small RNA',StepKind.REVERSE_TRANSCRIPTION,((dual,InputRole.TEMPLATE),(rtp_for_rt,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(cdna,residual));g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'RT does not consume RNA; the defining Methods does not assign a template-removal reaction here. Graph follows cDNA targets into PCR; RNA recovery is unresolved.'))
 pcr_source = 'Published PANDORA-seq Methods, Small RNA library construction and deep sequencing.'
 cocktail=g.input('pcr_primer_cocktail','Study PCR Primer Cocktail',MaterialKind.MOLECULAR,source=pcr_source)
 f=g.product('pcr_forward','Forward primer role in the supplied cocktail',MaterialKind.OLIGO)
 r=g.product('pcr_reverse','Reverse primer role in the supplied cocktail',MaterialKind.OLIGO)
 g.react('inventory_pcr_cocktail','Identify both primer roles in the same PCR Primer Cocktail',
         StepKind.GENERIC,((cocktail,InputRole.TEMPLATE),),(f,r),changes_molecule=False,source=pcr_source)
 g.declare_reviewed_scope((cocktail.id,'inventory_pcr_cocktail'),pcr_source)
 g.annotate(Highlight(
     'inventory_pcr_cocktail', 'Study PCR cocktail and historical kit reagents',
     'The 2018 NEB E7330 protocol lists the SR primer and a separate index primer, with LongAmp Taq master mix. '
     'The study identifies E7330S as the adapter source and describes its PCR Primer Cocktail and PCR Master Mix '
     'without naming their formulations. The study reaction carries the two roles in its one cocktail.',
 ))
 mix=g.input('pcr_master_stock','Study PCR Master Mix',MaterialKind.MOLECULAR,source=pcr_source)
 pol=g.product('pcr_mix','Polymerase contribution of the study PCR Master Mix',MaterialKind.CATALYST)
 remaining_mix=g.product('pcr_master_stock_remainder','Other contributions of the same PCR Master Mix',MaterialKind.MOLECULAR)
 g.react('inventory_pcr_master','Identify contributions of the PCR Master Mix',StepKind.GENERIC,
         ((mix,InputRole.TEMPLATE),),(pol,remaining_mix),changes_molecule=False,source=pcr_source)
 g.declare_reviewed_scope((mix.id,'inventory_pcr_master'),pcr_source)
 amp=g.product('amplified','amplified historical kit endpoint',MaterialKind.MOLECULAR,state=FINAL_LIBRARY)
 g.react('library_pcr','Amplify actual first-strand cDNA target population',StepKind.PCR,((cdna,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),(pol,InputRole.CATALYST),(remaining_mix,InputRole.STRUCTURAL)),(amp,),geometry=PCRGeometry.unavailable(cdna.state,reason='Actual ss first-strand target, not completed library. Historical2021 cocktail/primer sites and native first-copy geometry remain unassigned.'))
 forward_reference=forward_copy_reference(cdna.state)
 g.annotate(DetailView('library_pcr', 'INFERRED — 2025 E7330 forward primer contact',
                      'The comparator primer pairs if reverse transcription copied the 5′ adapter. '
                      'The 2018 same-catalogue protocol names the SR and Index primers separately. '
                      'The defining study identifies its two functions in one PCR Primer Cocktail. '
                      'Historical primer identity remains open.',
                      state=forward_reference))
 index_example = Construct((
    Segment('Index 1 example P7', P7, inferred=True),
    Segment('Index 1 example code', 'CGTGAT', inferred=True,
            feature=feature('pandora.e7330_reference_index_1', 'sample_index', 'fixed')),
    Segment('Common indexed-primer arm', TRUSEQ_READ2, inferred=True,
            note='Vendor prints the terminal internucleotide bond as phosphorothioate.'),
 ), name='2025 E7330 Index 1 comparator')
 reverse_reference=PrimerExtension(
    forward_reference.product('Conditional 2025 E7330 SR-primer daughter'),
    index_example, len(SR3_BASES),
    'The 2025 E7330 indexed-primer suffix pairs with the copied SR RT-primer region '
    'if the forward daughter reaches it. The historical cocktail and sample index remain open.',
 )
 g.annotate(DetailView('library_pcr', 'INFERRED — 2025 E7330 index primer on the SR-primer daughter',
                      reverse_reference.statement, state=reverse_reference.rows()))
 page=g.input('final_page','Source postPCR PAGE purification;exact selected window unassigned',MaterialKind.SELECTION)
 lib=g.product('library','PAGE-purified PANDORA library',MaterialKind.LIBRARY,state=amp.state)
 waste=g.product('final_offsize','postPCR fractions outside selected gel band',MaterialKind.WASTE)
 g.react('purify_library','PAGE-purify source amplified library',StepKind.SELECTION,((amp,InputRole.TEMPLATE),(page,InputRole.SELECTION)),(lib,waste));g.discard(waste,'Outside physically excised postPCR gel band.')
 g.sequence(lib,SequencingPlan(library=lib.state,acquired_roles=('Read 1',),
                             read_uses={'Read 1': 'include'}, limitation=SEQUENCING_ENDING))
 g.declare_reviewed_scope(('total_rna','initial_page','initial_size_select','pnk','end_repair','pnk_recovery','recover_pnk','alkb','demethylate','alkb_recovery','recover_alkb','library_page','library_size_select','three_adapter','three_ligation_system','three_ligation','rt_primer','anneal_conditions','anneal_rt_primer','five_adapter','five_ligation_system','five_ligation','reverse_transcriptase','reverse_transcribe','pcr_forward','pcr_reverse','pcr_mix','library_pcr','final_page','purify_library','library'),SOURCE)
 return g.require_publishable()
