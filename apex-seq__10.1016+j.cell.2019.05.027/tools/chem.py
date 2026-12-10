"""APEX-seq cytosolic poly(A) library preparation."""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow,
                      workflow_from_protocol_graph, workflow_panel)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_graph import DepositedReadLayout,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceCoverage,SourceItem,SequencingPlan,Terminal,Disposition,SourceClaim,SourceDiscrepancy

def clean(g,key,x,procedure,retained='source-recovered preparation; exact molecular partition/carryover unquantified', *, kind=K.MOLECULAR, state=None):
    condition=g.input(key+'_condition',procedure,K.CONDITION)
    out=g.product(key+'_kept',retained,kind,state=state)
    waste=g.product(key+'_separated','Source physically separated fractions; no perfect molecular recovery/removal claimed',K.WASTE)
    g.react(key,procedure,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(out,waste));g.discard(waste,'Actual source physical separation only.');return out

def op(g,key,x,label,kind,*,reagent=None,catalyst=False,product=None,reason='',changes_molecule=True,molecular=False):
    inputs=[(x,R.TEMPLATE)]
    if reagent:
        stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.MOLECULAR if molecular else K.CONDITION);inputs.append((stock,R.CATALYST if catalyst else R.STRUCTURAL if molecular else R.CONDITION))
    if molecular and kind in {S.CHEMICAL_CONVERSION,S.QUENCHING,S.CROSS_LINKING}:
        condition=g.input(key+'_conditions',label+'; source conditions, not an extra reagent dose',K.CONDITION);inputs.append((condition,R.CONDITION))
    out=g.product(key+'_product',product or label+'; reaction products/remnants/carryover remain unassigned',K.MOLECULAR)
    g.react(key,label,kind,inputs,(out,),reason=reason,changes_molecule=changes_molecule);return out
PAGE_FILE = 'apex-seq.html'
TITLE = 'APEX-seq — mammalian poly(A) RNA library'
PUBLISHED = ('https://static1.squarespace.com/static/5cb63ceb0b77bd52bea84443/t/'
             '6228e7185945fa24ab28fe46/1646847779526/'
             'Atlas%2Bof%2BSubcellular%2BRNA%2BLocalization%2BRevealed%2Bby%2BAPEX-seq.pdf')
STRANDED_GUIDE = ('https://crtp.ccr.cancer.gov/wp-content/uploads/fsgc-protocols/'
                  'truseq-stranded-mrna-sample-prep-guide-15031047-e.pdf')
V2_GUIDE = ('https://dnatech.ucdavis.edu/sites/g/files/gdvnsk15531/files/inline-files/'
            '004.TruSeq_RNA_SamplePrep_v2_Guide_15026495_A.pdf')
SOURCE = 'Fazal et al. 2019, published Cell STAR Methods, associated manuscript and studied TruSeq manuals.'
CYTOSOL_SAMPLE = 'GSE116008, GSM3206960 and GSM3206961, NES (Cytosol) Target 1 and 2'
CYTOSOL_ARCHIVE = DepositedReadLayout(
    'SRR7367284', (('Read 1', 76), ('Read 2', 76)), 'https://www.ncbi.nlm.nih.gov/sra/SRR7367284')


def poly_a_state(bound):
    """A local window shared by both candidate kits, without assigning reagent lengths."""
    scene = Scene()
    width = 8
    scene.strand('mRNA', [Segment('Unassigned transcript', 'N', placeholder=True),
                          Segment('RNA poly(A) tail interval', 'A' * width)],
                 label='Representative polyadenylated RNA')
    if bound:
        scene.anneal('bead oligo(dT)', [Segment('Bead oligo(dT) interval', 'T' * width)],
                     to='mRNA', pair=('Bead oligo(dT) interval', 'RNA poly(A) tail interval'),
                     label='Representative interval of bead-bound oligo(dT)')
    return scene


@dataclass(frozen=True)
class SelectedDirectRNA:
    sequence:str
    guanine_adducts:frozenset[int]=frozenset()
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGU'):raise ValueError('explicit RNA required')
        if any(type(i)is not int or not 0<=i<len(self.sequence) or self.sequence[i]!='G' for i in self.guanine_adducts):raise ValueError('this selected source G-adduct class requires actual G positions; broader site chemistry unmodelled')
    def label_selected(self,positions):
        return replace(self,guanine_adducts=self.guanine_adducts|frozenset(positions))
    def after_proteinase(self):
        return self # this selected substrate contains a direct RNA adduct, not a protein-borne label

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    cells = g.input('cells', 'HEK293T cells from the NES-targeted cytosol preparation',
                    K.BIOLOGICAL, primary=True, source=CYTOSOL_SAMPLE)
    loaded=op(g,'load_bp',cells,'BP500µM30min37°C',S.MAGIC,reagent='source biotinphenol/media',reason='Source exposure known; intracellular distribution/association unassembled.',molecular=True)
    tagged=op(g,'label',loaded,'APEX2/H2O2final1mM1min direct RNA-labeling population',S.CHEMICAL_CONVERSION,reagent='Actual source H2O2 oxidant; APEX2 already in input cells, no fresh freeperoxidase',molecular=True,product='Selected covalent RNA/phenol-biotin adduct classes plus labeled proteins/unlabeled/background molecules; no perfect specificity')
    retained=clean(g,'replace_medium',tagged,'Source aspiration/replacement oflabelingmedium beforequench;retaincellularpreparation')
    quenched=op(g,'quench',retained,'Replace media with Trolox5mM/ascorbate10mM/azide10mMquench',S.QUENCHING,reagent='Actual source Trolox/ascorbate/azide quenchsolution',molecular=True)
    washed=clean(g,'cell_wash',quenched,'Source threeTrolox/ascorbateDPBS washes and harvest/pellet300g4min')
    extraction_source = 'Published STAR Methods, RNA extraction for RT-qPCR or RNA-seq; QIAGEN HB-0574-002, steps 1–8'
    lysed = op(g, 'rna_lysis', washed, 'Lyse the recovered cells for RNA isolation', S.EXTRACTION,
               reagent='RNeasy Plus lysis buffer with the reported β-mercaptoethanol addition')
    passed_dna_column = clean(g, 'remove_gdna', lysed,
                              'Retain the RNA-containing gDNA Eliminator flow-through')
    conditioned = op(g, 'condition_rna_binding', passed_dna_column,
                     'INFERRED — add the guide’s ethanol binding condition', S.GENERIC,
                     reagent='RNeasy guide ethanol addition', changes_molecule=False)
    bound_rna = clean(g, 'bind_rna', conditioned, 'Bind the recovered RNA to the RNeasy column')
    rinsed_rna = clean(g, 'wash_rna_rwt', bound_rna, 'Wash the column with RWT substituted for RW1')
    washed_rna = clean(g, 'wash_rna_rpe', rinsed_rna, 'INFERRED — complete the column washes with RPE')
    rna_eluate = clean(g, 'rna_extract', washed_rna, 'Recover extracted RNA in RNase-free water')
    rna_qc = g.product('extracted_rna_qc', 'Analytical aliquot of the extracted RNA', K.QC)
    rna = g.product('extracted_rna', 'RNA meeting the reported integrity requirement for enrichment',
                    K.MOLECULAR, state=rna_eluate.state)
    g.react('allocate_extracted_rna', 'Separate the RNA integrity assay from the retained sample',
            S.SPLIT, ((rna_eluate, R.TEMPLATE),), (rna_qc, rna),
            changes_molecule=False, source=extraction_source)
    g.mark_terminal(Terminal(
        rna_qc.id, Disposition.QC, 'Bioanalyzer RNA Pico. The source advances RNA with RIN above 8.5.'))
    g.declare_reviewed_scope(
        ('rna_lysis', 'rna_lysis_stock', 'remove_gdna', 'remove_gdna_condition',
         'condition_rna_binding', 'condition_rna_binding_stock', 'bind_rna', 'bind_rna_condition',
         'wash_rna_rwt', 'wash_rna_rwt_condition', 'wash_rna_rpe', 'wash_rna_rpe_condition',
         'allocate_extracted_rna'), extraction_source)
    beads = g.input('streptavidin', 'Pierce streptavidin magnetic bead stock', K.MOLECULAR)
    prepared = beads
    for number, buffer in enumerate(('B&W', 'B&W', 'B&W', 'Solution A', 'Solution A', 'Solution B'), 1):
        key = 'bead_prewash' if number == 6 else f'bead_prewash_{number}'
        prepared = clean(g, key, prepared, f'Wash magnetic bead stock with {buffer} ({number} of 6)',
                         'Retained streptavidin beads', kind=K.SELECTION if number == 6 else K.MOLECULAR)
        g.declare_reviewed_scope((key, f'{key}_condition'),
                                 'Published PMC6786773 STAR Methods, RNA enrichment, JATS line 245')
    salt = g.input('capture_salt', 'Resuspend beads in 0.1 M NaCl and rotate with RNA '
                   'for 2 h at 4 °C', K.CONDITION)
    bound = g.product('bound', 'Bead-associated RNA before post-capture washing', K.MOLECULAR)
    flow = g.product('flowthrough', 'Nonretained capture supernatant', K.WASTE)
    g.react('capture', 'Capture biotinylated RNA and separate the supernatant',
            S.AFFINITY_CAPTURE,
            ((rna, R.TEMPLATE), (prepared, R.SELECTION), (salt, R.CONDITION)),
            (bound, flow))
    g.discard(flow, 'Capture supernatant removed on the magnet')
    washed_beads = bound
    for number in range(1, 4):
        key = 'capture_wash' if number == 3 else f'capture_wash_{number}'
        washed_beads = clean(g, key, washed_beads, f'Wash captured beads with B&W ({number} of 3)',
                             'Retained RNA-bearing magnetic beads')
        g.declare_reviewed_scope((key, f'{key}_condition'),
                                 'Published PMC6786773 STAR Methods, RNA enrichment, JATS line 245')
    suspended = op(g, 'resuspend_capture', washed_beads, 'Resuspend the washed beads in water',
                   S.GENERIC, reagent='54 µL water', changes_molecule=False)
    digested=op(g,'proteinase',suspended,'ProteinaseK/sarcosine42°C1h then55°C1h',S.DEPROTEINIZATION,reagent='source ProteinaseK20mg/ml10µl plus digestionbuffer/Ribolock',catalyst=True,product='RNA-containing preparation with directRNA adducts, digested bead-associated proteins and other remnants; no automatic physical disposal or RNA-adduct reversal')
    cleanup_ref = 'Zymo RNA Clean & Concentrator-5 v2.2.1, p. 3, steps 1–7; kit-family reference'
    conditioned = op(g, 'zymo_binding_buffer', digested, 'Add RNA Binding Buffer',
                     S.GENERIC, reagent='Reference RNA Binding Buffer', changes_molecule=False)
    conditioned = op(g, 'zymo_ethanol', conditioned, 'Add ethanol to the conditioned sample',
                     S.GENERIC, reagent='Reference ethanol', changes_molecule=False)
    column = clean(g, 'zymo_bind', conditioned, 'Load Zymo-Spin IC column and remove flow-through',
                   'RNA retained on the Zymo-Spin IC column')
    for key, label in (
        ('zymo_prep_wash', 'Wash with RNA Prep Buffer'),
        ('zymo_first_wash', 'Wash with RNA Wash Buffer'),
        ('zymo_final_wash', 'Repeat RNA Wash Buffer wash and clear residual buffer'),
    ):
        column = clean(g, key, column, label, 'Retained RNA-bearing column')
    purified = clean(g, 'rna_cleanup', column, 'Elute RNA into a fresh tube with nuclease-free water',
                     'Recovered RNA eluate for poly(A) selection')
    g.declare_reviewed_scope((
        'zymo_binding_buffer', 'zymo_binding_buffer_stock', 'zymo_ethanol',
        'zymo_ethanol_stock', 'zymo_bind', 'zymo_bind_condition',
        'zymo_prep_wash', 'zymo_prep_wash_condition', 'zymo_first_wash',
        'zymo_first_wash_condition', 'zymo_final_wash', 'zymo_final_wash_condition',
        'rna_cleanup', 'rna_cleanup_condition',
    ), cleanup_ref)
    oligo_dt = g.input('poly_a_beads', 'TruSeq oligo(dT) RNA purification beads', K.SELECTION)
    selected_rna = g.product('poly_a_bound', 'Bead-bound polyadenylated RNA',
                             K.MOLECULAR, state=poly_a_state(bound=True))
    selection_waste = g.product('poly_a_unbound', 'Physical unbound and wash fractions', K.WASTE)
    g.react('select_poly_a', 'Capture polyadenylated RNA on oligo(dT) beads',
            S.AFFINITY_CAPTURE, ((purified, R.TEMPLATE), (oligo_dt, R.SELECTION)),
            (selected_rna, selection_waste))
    g.discard(selection_waste, 'Unbound and wash fractions of the RNA-selection step.')
    stranded_copies = 'Illumina TruSeq Stranded mRNA guide 15031047 Rev. E, pp. 19–27; kit family confirmed for the selected cytosol samples'
    elution_stock = g.input('poly_a_elution_buffer', 'Reference Fragment, Prime, Finish Mix',
                            K.MOLECULAR, inferred=True, source=stranded_copies)
    hexamers = g.product('stranded_random_primers', 'Random hexamer component from the same mix',
                         K.OLIGO, inferred=True)
    fragmentation_buffer = g.product('stranded_fragment_buffer', 'Fragmentation buffer contribution',
                                     K.CONDITION, inferred=True)
    g.react('stranded_fragment_stock', 'Identify the co-present priming and fragmentation functions',
            S.GENERIC, ((elution_stock, R.TEMPLATE),), (hexamers, fragmentation_buffer),
            changes_molecule=False, source=stranded_copies)
    primed = Scene()
    rna_core = Segment('Selected RNA fragment', 'N' * 16, placeholder=True)
    rna_contact = Segment('Random primer interval on RNA', 'N' * 6, placeholder=True)
    primer = Segment('Selected random DNA hexamer', 'N' * 6, placeholder=True)
    primed.strand('RNA', [rna_core, rna_contact], label='Selected RNA fragment')
    primed.anneal('hexamer', [primer], to='RNA', pair=(primer.name, rna_contact.name))
    fragmented = g.product('stranded_fragmented_rna', 'Primed RNA fragments in the final elution mixture',
                            K.MOLECULAR, state=primed, inferred=True)
    g.react('stranded_fragment_prime', 'INFERRED — fragment and prime RNA during final elution',
            S.FRAGMENTATION, ((selected_rna, R.TEMPLATE), (hexamers, R.STRUCTURAL),
                              (fragmentation_buffer, R.CONDITION)),
            (fragmented,), source=stranded_copies)
    eluted = g.product('poly_a_eluted', 'Recovered eluate of primed RNA fragments',
                       K.MOLECULAR, state=primed, inferred=True)
    post_elution_beads = g.product('poly_a_elution_beads', 'Residual beads and retained RNA',
                                   K.MOLECULAR)
    g.react('elute_poly_a', 'INFERRED — transfer primed RNA away from the bead fraction',
            S.CLEANUP, ((fragmented, R.TEMPLATE),), (eluted, post_elution_beads),
            changes_molecule=False, source=stranded_copies)
    g.mark_terminal(Terminal(post_elution_beads.id, Disposition.UNRESOLVED,
                             'Residual material does not enter the library path.'))
    rt = g.input('stranded_rt', 'Reference SuperScript II reverse transcriptase',
                 K.CATALYST, inferred=True, source=stranded_copies)
    act_d_mix = g.input('stranded_first_strand_mix', 'Reference first-strand synthesis Act D mix',
                        K.CONDITION, inferred=True, source=stranded_copies)
    hybrid_view = Scene()
    dna_copy = Segment('Copied first-strand interval', 'N' * len(rna_core.top),
                       placeholder=True, inferred=True)
    hybrid_view.strand('RNA', [rna_core, rna_contact], label='Selected RNA fragment retained in hybrid')
    hybrid_view.anneal('cDNA', [primer, dna_copy], to='RNA',
                       pair=(primer.name, rna_contact.name), label='Selected first-strand cDNA')
    hybrid = g.product('stranded_first_cdna', 'RNA and first-strand cDNA hybrid',
                       K.MOLECULAR, state=hybrid_view, inferred=True)
    g.react('stranded_first_strand', 'INFERRED — extend a primed RNA fragment with reverse transcriptase',
            S.REVERSE_TRANSCRIPTION, ((eluted, R.TEMPLATE), (rt, R.CATALYST),
                                      (hexamers, R.STRUCTURAL), (act_d_mix, R.CONDITION)),
            (hybrid,), source=stranded_copies,
            reason='The primer contribution is already present in the eluted mixture.')
    second_mix = g.input('stranded_second_mix', 'Reference Second Strand Marking Master Mix',
                         K.MOLECULAR, inferred=True, source=stranded_copies)
    second_enzyme = g.product('stranded_second_enzyme', 'Second-strand synthesis enzyme contribution',
                              K.CATALYST, inferred=True)
    second_nucleotides = g.product('stranded_second_nucleotides', 'Nucleotide contribution with dUTP',
                                   K.MOLECULAR, inferred=True)
    g.react('stranded_second_inventory', 'Identify the co-present second-strand mix components',
            S.GENERIC, ((second_mix, R.TEMPLATE),), (second_enzyme, second_nucleotides),
            changes_molecule=False, source=stranded_copies)
    first_strand_regions = hybrid.state.strands['cDNA'].segs
    second_view = Scene.duplex(first_strand_regions, label='INFERRED — blunt cDNA duplex')
    second_view.note('bottom', 'Second-strand DNA carries dU at its unassigned A-complement positions.')
    copied_duplex = g.product('stranded_second_cdna', 'Blunt cDNA duplex with a dUTP-marked second strand',
                              K.MOLECULAR, state=second_view, inferred=True)
    g.react('cdna_preparation', 'INFERRED — replace the RNA strand with marked second-strand DNA',
            S.EXTENSION, ((hybrid, R.TEMPLATE), (second_enzyme, R.CATALYST),
                          (second_nucleotides, R.NUCLEOTIDES)),
            (copied_duplex,), source=stranded_copies)
    duplex = clean(g, 'stranded_second_cleanup', copied_duplex,
                   'INFERRED — AMPure recovery of blunt cDNA before adenylation', state=second_view)
    g.declare_reviewed_scope(('poly_a_elution_buffer', 'stranded_fragment_stock',
                              'stranded_fragment_prime', 'elute_poly_a',
                              'stranded_rt', 'stranded_first_strand_mix', 'stranded_first_strand',
                              'stranded_second_mix', 'stranded_second_inventory', 'cdna_preparation', 'stranded_second_cleanup',
                              'stranded_second_cleanup_condition'), stranded_copies)
    tailing = g.input('adenylation_mix', 'Candidate-kit adenylation enzyme mix', K.CATALYST)
    tailed_view = dA_tailed_scene(EndPreparedDuplex(
        Construct(first_strand_regions), five_prime_phosphate=False, overhang_inferred=True))
    tailed_view.note('bottom', 'The same uracil-marked DNA strand remains before amplification.')
    tailed = g.product('tailed_cdna', 'Representative cDNA with opposing 3′ dA overhangs',
                       K.MOLECULAR, state=tailed_view)
    g.react('adenylate', 'INFERRED — add one dA to each cDNA 3′ end', S.TAILING,
            ((duplex, R.TEMPLATE), (tailing, R.CATALYST)), (tailed,),
            source='Illumina 15031047 Rev. E and 15026495 Rev. A, adenylation sections')
    finishing = 'Illumina TruSeq Stranded mRNA 15031047 Rev. E, pp. 28–40; reference settings within the confirmed kit family'
    adapter_body = Segment('Unassigned TruSeq adapter region', 'XXXXXXXX', placeholder=True)
    overhang = Segment('Adapter 3′ dT', 'T', inferred=True)
    adapter_view = Scene()
    adapter_view.strand('adapter', [adapter_body, overhang], mod3='OH')
    adapter_view.ligation_end('adapter', overhang.name, kind='cohesive',
                              polarity='3-prime', owner='adapter')
    adapter = g.input('truseq_adapter', 'Reference TruSeq adapter with complementary 3′ dT',
                      K.ADAPTER, state=adapter_view, inferred=True, source=finishing)
    ligase = g.input('truseq_ligase', 'Reference TruSeq DNA Ligase Mix', K.CATALYST,
                      inferred=True, source=finishing)
    joined = Scene()
    retained_cDNA = tailed.state.strands['top'].segs[:-1]
    joined.strand('top', (adapter_body, overhang, *retained_cDNA),
                  label='INFERRED — local ligated adapter and cDNA interval')
    opposing_strand = tailed.state.strands['bottom'].segs
    joined.anneal('bottom', opposing_strand,
                  to='top', pair=(opposing_strand[-2].name, retained_cDNA[0].name))
    joined.junction('top', overhang.name, retained_cDNA[0].name, 'Local adapter-to-cDNA seal')
    joined.note('top', 'The adapter body and the opposite end remain unassigned.')
    joined.note('bottom', 'The same uracil-marked second strand remains in this local interval.')
    ligated = g.product('truseq_ligated', 'Representative adapter-ligated cDNA', K.MOLECULAR,
                        state=joined, inferred=True, source=finishing)
    g.react('library_prep', 'INFERRED — ligate adapters to the dA-tailed cDNA',
            S.LIGATION, ((tailed, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)),
            (ligated,), source=finishing, geometry=AdapterLigationGeometry.known(
                'cohesive', tailed.state, adapter_view,
                statement='The Stranded mRNA reference establishes a local dA/dT contact. '
                          'Full study adapter arms and sealed junctions remain open.'))
    stop_source = 'Illumina TruSeq Stranded mRNA 15031047 Rev. E, Add STL and Clean Up ALP pp. 35–37'
    stop = g.input('truseq_ligation_stop_buffer', 'Reference TruSeq Stop Ligation Buffer',
                   K.CONDITION, source=stop_source, inferred=True)
    stopped = g.product('truseq_ligation_stopped', 'Stopped adapter-ligation preparation',
                        K.MOLECULAR, state=ligated.state, inferred=True)
    g.react('truseq_ligation_stop', 'INFERRED — stop the adapter ligation',
            S.QUENCHING, ((ligated, R.TEMPLATE), (stop, R.CONDITION)), (stopped,),
            changes_molecule=False, source=stop_source)
    first_recovery = clean(g, 'truseq_first_ligation_cleanup', stopped,
                           'INFERRED — first AMPure XP recovery from the adapter reaction',
                           state=stopped.state)
    recovered = clean(g, 'truseq_ligation_cleanup', first_recovery,
                      'INFERRED — second AMPure XP recovery before PCR', state=first_recovery.state)
    g.declare_reviewed_scope((
        stop.id, 'truseq_ligation_stop', 'truseq_first_ligation_cleanup_condition',
        'truseq_first_ligation_cleanup', 'truseq_ligation_cleanup_condition',
        'truseq_ligation_cleanup',
    ), stop_source)
    cocktail = g.input('truseq_primer_cocktail', 'Reference TruSeq PCR Primer Cocktail',
                       K.MOLECULAR, inferred=True, source=finishing)
    forward = g.product('truseq_forward', 'Forward contribution to the reference cocktail', K.OLIGO)
    reverse = g.product('truseq_reverse', 'Reverse contribution to the reference cocktail', K.OLIGO)
    g.react('truseq_primer_inventory', 'Identify the two primer roles in the cocktail',
            S.GENERIC, ((cocktail, R.TEMPLATE),), (forward, reverse), changes_molecule=False,
            source=finishing)
    pcr_mix = g.input('truseq_pcr_mix', 'Reference TruSeq PCR Master Mix catalytic contribution',
                      K.CATALYST, inferred=True, source=finishing)
    ligated_body, ligated_dt, *recovered_regions = recovered.state.strands['top'].segs
    amplified_view = Scene.duplex(
        [ligated_body, ligated_dt, *recovered_regions],
        label='INFERRED — representative daughter with the retained ligation boundary',
    )
    amplified_view.junction('top', ligated_dt.name, recovered_regions[0].name,
                            text='Copied adapter-to-insert boundary')
    amplified_view.note('top', 'The known terminal T from the conditional donor is retained '
                               'next to the copied cDNA. The neighboring adapter span is symbolic. Full adapter arms and occupied PCR '
                               'sites remain open.')
    amplified = g.product('truseq_amplified', 'Reference amplified adapter-bearing cDNA',
                          K.MOLECULAR, state=amplified_view, inferred=True)
    g.react('truseq_pcr', 'INFERRED — enrich recovered adapter-bearing cDNA',
            S.PCR, ((recovered, R.TEMPLATE), (forward, R.STRUCTURAL),
                    (reverse, R.STRUCTURAL), (pcr_mix, R.CATALYST)), (amplified,),
            geometry=PCRGeometry.unavailable(
                recovered.state, reason='The recovered duplex supplies the local dA/dT seal. '
                'The Stranded mRNA guide identifies the cocktail and enrichment operation, '
                'but does not assign an ordered primer interval to this precursor. '
                'The opposite adapter and occupied ends remain unresolved.'),
            source=finishing)
    library = clean(g, 'truseq_pcr_cleanup', amplified,
                    'INFERRED — recover the amplified library with AMPure XP',
                    kind=K.LIBRARY, state=amplified.state)
    g.declare_reviewed_scope(('truseq_adapter', 'truseq_ligase', 'truseq_primer_cocktail',
                              'truseq_primer_inventory', 'truseq_pcr_mix', 'truseq_pcr',
                              'truseq_pcr_cleanup_condition', 'truseq_pcr_cleanup'), finishing)
    g.annotate(SourceDiscrepancy(
        'library_prep', 'The published TruSeq kit identifiers differ',
        (SourceClaim('Cell STAR Methods, APEX-seq library preparation',
                     'TruSeq Stranded mRNA; libraries described as stranded.'),
         SourceClaim('Cell Key Resources Table, Critical Commercial Assays',
                     'TruSeq RNA Sample Preparation v2, RS-122-2001.'),
         SourceClaim(CYTOSOL_SAMPLE, 'The sample records specify TruSeq Stranded mRNA with poly(A) selection.')),
        'Use the TruSeq Stranded mRNA route for the selected cytosol libraries.',
        'The individual cytosol target records agree with STAR Methods and also report the separate MiSeq quality check.',
        'The study kit revision, actual adapter and index orders, occupied contacts and full library geometry remain unassigned.'))
    qc_source = 'Published Cell STAR Methods, APEX-seq library preparation'
    qa = g.product('miseq_qa', 'Separate library aliquot for MiSeq QC', K.LIBRARY,
                   state=library.state)
    retained = g.product('library_after_qa', 'Library stock outside the MiSeq aliquot',
                         K.LIBRARY, state=library.state)
    g.react('miseq_allocate', 'Allocate a separate library aliquot to MiSeq sequencing',
            S.SPLIT, ((library, R.TEMPLATE),), (qa, retained), changes_molecule=False)
    miseq = g.input('miseq_instrument', 'Illumina MiSeq library QC acquisition', K.CONDITION,
                    source=qc_source)
    readout = g.product('miseq_result', 'Analytical MiSeq quality readout', K.QC)
    acceptance = g.product('miseq_acceptance', 'Library passes the reported unique-read QC criterion',
                           K.CONDITION)
    g.react('miseq_qc', 'Sequence the analytical aliquot and assess unique reads',
            S.GENERIC, ((qa, R.TEMPLATE), (miseq, R.CONDITION)), (readout, acceptance),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(readout.id, Disposition.QC, 'Separate analytical acquisition.'))
    instrument = g.input('production_hiseq', 'Illumina HiSeq 4000', K.CONDITION,
                         source=qc_source)
    loaded = g.product('loaded_library', 'QC-passing library for HiSeq 4000 sequencing',
                       K.LIBRARY, state=retained.state)
    g.react('loading_allocate', 'Advance library stock passing MiSeq QC to the production run',
            S.GENERIC, ((retained, R.TEMPLATE), (acceptance, R.CONDITION), (instrument, R.CONDITION)), (loaded,),
            changes_molecule=False, source=qc_source)
    g.sequence(loaded, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 75, 'Read 2': 75},
        deposited_reads=(CYTOSOL_ARCHIVE,),
        read_uses={
            'Read 1': 'Trim barcode and primer sequence, then align jointly to GRCh38 with STAR.',
            'Read 2': 'Trim barcode and primer sequence, then align jointly to GRCh38 with STAR.',
        },
        limitation='Published STAR Methods use greater than 80% unique reads as the MiSeq QC criterion, followed by HiSeq 4000 paired-end 2 × 75. This preview follows the poly(A)-selected library. The mitochondrial total-RNA arm omits poly(A) selection. Exact library, index and primer geometry remain open.'))
    g.declare_reviewed_scope(('cells','load_bp_stock','load_bp','label_stock','label_conditions','label','replace_medium_condition','replace_medium','quench_stock','quench_conditions','quench','cell_wash_condition','cell_wash','rna_extract_condition','rna_extract','streptavidin','capture_salt','capture','resuspend_capture_stock','resuspend_capture','proteinase_stock','proteinase','miseq_allocate','miseq_instrument','miseq_qc','loading_allocate'),SOURCE)
    g.declare_reviewed_scope((instrument.id,), qc_source)
    g.declare_reviewed_scope(('poly_a_beads', 'select_poly_a',
                             'adenylation_mix',
                             'adenylate', 'library_prep', 'loaded_library'),
                             SOURCE)
    g.add_source_item(SourceItem('selected_kit',
        'TruSeq kit family for the selected cytosol preparation',
        'The cytosol target records and the published Methods identify the Stranded mRNA route. '
        'Manufacturer settings and molecule examples retain their reference scope.'))
    g.cover_source_item(SourceCoverage('selected_kit', 'modelled', 'library_prep'))
    g.add_source_item(SourceItem(
        'rna_cleanup_workup', 'RNA Clean & Concentrator-5 procedure after Proteinase K',
        'The published Methods identify the kit. The vendor instructions supply a kit-family '
        'workup; the study SKU, revision and any optional DNase treatment are unassigned.'))
    g.cover_source_item(SourceCoverage('rna_cleanup_workup', 'modelled', 'rna_cleanup'))
    g.add_source_item(SourceItem(
        'native_library_geometry', 'Native adapter, index and primer placement',
        'Published kit and sample records support the selected library family and run layout. '
        'The physical study adapter/index assembly and primer contacts remain unresolved.'))
    return g

def render_page():
    import seqprimers as sp
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import deposited_read_layouts, render_annotations

    graph = protocol_graph()
    plan = graph.sequencing['loaded_library']
    retained = Workflow(MolecularState(
        'Polyadenylated RNA recovered after affinity enrichment',
        tuple(graph.materials['poly_a_bound'].state.rows())), track_graph=False)
    for key, action, caption in (
        ('poly_a_eluted', 'Fragment RNA and retain primed fragments',
         'The oligo(dT) contact selects the parent RNA. The eluted fragment shown here keeps '
         'the random-primer contact for copying.'),
        ('stranded_first_cdna', 'Copy the primed RNA into first-strand cDNA',
         'The priming interval becomes one end of the RNA-complementary DNA.'),
        ('stranded_second_cdna', 'Replace the RNA with marked second-strand DNA',
         'The same cDNA supplies the template for the dUTP-marked strand. The kit’s '
         'amplification favors products derived from first-strand cDNA.'),
        ('tailed_cdna', 'Add one 3′ dA to each end of the cDNA duplex',
         'The blunt duplex gains a single-base overhang on each end.'),
        ('truseq_ligated', 'Join a sequencing adapter to the cDNA',
         'The adapter dT pairs at a tailed end. Only a local ligation boundary is assigned here.'),
        ('loaded_library', 'Enrich and recover adapter-bearing cDNA for sequencing',
         'The modeled daughter retains the same primer-derived region and adapter boundary. '
         'Both occupied PCR sites and the complete library ends remain open.'),
    ):
        state = graph.materials[key].state
        retained.react(action, state.rows(), name=action, note=caption)

    return '\n'.join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_apex_seq.html">Research notes</a></p>',
        info(f'Private preview of the poly(A)-selected NES cytosol preparation. '
             f'<a href="{PUBLISHED}">Published article</a>.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table(
            (sp.read_spec(role, plan.read_lengths[role],
                          'One end of an RNA-derived cDNA fragment', 'include')
             for role in plan.acquired_roles),
            plan.limitation),
        '<p>The cytosol Target 1 deposit stores 76 bases per mate. The published run '
        'description specifies 75. The analysis trims primer and barcode sequence before aligning the pair. '
        'The sample index length, its acquisition and the exact positions of the sequencing '
        'primers remain open.</p>',
        '<p>The published Methods and both cytosol deposits name TruSeq Stranded mRNA. '
        'The article’s Key Resources Table names TruSeq RNA v2. The selected route follows '
        'the Methods and sample records. The library snapshots use the Stranded mRNA guide as a reference.</p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From the recovered RNA to the adapter-bearing library</h2>',
        workflow_panel(retained),
        '<details><summary>Library preparation and the separate MiSeq quality check</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'loaded_library',
                                                    stop_steps={'select_poly_a'})),
        workflow_panel(workflow_from_protocol_graph(graph, 'miseq_result',
                                                    stop_steps={'truseq_pcr_cleanup'}),
                       reference=True),
        '</details>',
        '<details><summary>Stored mate lengths for the cytosol samples</summary>',
        deposited_read_layouts(plan, label='Target 1'),
        '<p>The separately submitted Target 2 comparator also stores fixed 76-base mates on '
        'HiSeq 4000. <a href="https://www.ncbi.nlm.nih.gov/sra/SRR7367285">SRR7367285</a></p>',
        '</details>',
        '<details><summary>Historical kit guides</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        f'<p><a href="{STRANDED_GUIDE}">TruSeq Stranded mRNA guide</a> · '
        f'<a href="{V2_GUIDE}">TruSeq RNA v2 guide</a></p>',
        '</details>', '</main>',
    ))


def selftest():
    import xml.etree.ElementTree as ET
    from checks import Check, Source, have
    from storage import sources_root
    c=Check();x=SelectedDirectRNA('ACGGU').label_selected({2})
    c('direct selected RNA adduct preserves nucleotide positions',x.sequence,'ACGGU')
    c('direct RNA-bound label survives protein-only proteolysis relation',x.after_proteinase().guanine_adducts,frozenset({2}))
    try:SelectedDirectRNA('ACGGU').label_selected({1});bad=False
    except ValueError:bad=True
    c('selected G-adduct relation cannot silently relabel C as G',bad,True)
    c('unlabeled molecule need not be labeled merely because G-rich',SelectedDirectRNA('GGGG').guanine_adducts,frozenset())
    graph = protocol_graph()
    c('Selected cytosol workflow retains the native library geometry finding',
      graph.publication_problems(),
      ["authoritative source item 'native_library_geometry' is not accounted for"])
    c('MiSeq QA material is separate from main library stock',
      graph.terminals['miseq_result'].disposition, Disposition.QC)
    first_strand = graph.materials['stranded_first_cdna'].state.strands['cDNA'].segs
    c('The amplified library carries forward the priming and copied intervals',
      graph.materials['loaded_library'].state.strands['top'].segs[2:], first_strand)
    c('The copied library interval preserves the local adapter region',
      graph.materials['loaded_library'].state.strands['top'].segs[:2],
      graph.materials['truseq_ligated'].state.strands['top'].segs[:2])
    c('The reference mix contributes dUTP through the nucleotide supply port',
      tuple(port.material for port in graph.steps['cdna_preparation'].inputs
            if port.role is R.NUCLEOTIDES), ('stranded_second_nucleotides',))
    sources = sources_root() / Path(__file__).resolve().parents[1].name
    for experiment, run in (('SRX4240233', 'SRR7367284'), ('SRX4240234', 'SRR7367285')):
        archive = Source(sources / f'sra-{experiment}-full.xml', f'https://www.ncbi.nlm.nih.gov/sra/{run}')
        if have(c, archive):
            record = ET.parse(archive.path)
            fields = record.findall(f".//RUN[@accession='{run}']/Statistics/Read")
            c(f'{run} stores fixed 76-base HiSeq 4000 mates',
              (record.findtext('.//INSTRUMENT_MODEL'),
               [(int(field.get('average')), float(field.get('stdev'))) for field in fields]),
              ('Illumina HiSeq 4000', [(76, 0), (76, 0)]))
    c.report()
if __name__=='__main__':selftest()
