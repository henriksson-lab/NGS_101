"""Source-local bounded partial model; no inherited kit recipe or finished library claim."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from dataclasses import dataclass,replace
from chemdraw import Construct,Scene,Segment,feature,revcomp,panel,workflow_from_protocol_graph,workflow_panel
from endprep import EndPreparedDuplex,dA_tailed_scene
from protocol_graph import DepositedReadLayout,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SequencingPlan
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import role
from page import head,info
from protocol_views import deposited_read_layouts
from seqprimers import read_spec, read_spec_table
PAGE_FILE='chem.html'

def cleanup(g,key,x,label,procedure,state=None,*,kind=K.MOLECULAR):
    sel=g.input(key+'_selection',procedure,K.SELECTION)
    kept=g.product(key+'_kept',label,kind,state=state)
    waste=g.product(key+'_waste','Physically separated '+key+' rejects',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(sel,R.SELECTION)),(kept,waste))
    g.discard(waste,'Source-described physical separation; purity and quantitative recovery are not assumed')
    return kept

def render_page():
    g=protocol_graph()
    plan = g.sequencing['barcode_loading']
    endogenous = g.sequencing['endogenous_ready_kept']
    return '\n'.join([head(TITLE),'<main class="wrap"><h1>'+TITLE+'</h1>',
        '<p class="research-notes"><a href="'+NOTE+'">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', 'Run settings open',
                      'First 16 bases identify the cell barcode. The linked v2 code reads the UMI at bases 17–26.',
                      'extract'),
            read_spec('Read 2', 'Run settings open',
                      'First eight bases identify the membrane sample tag. The paper describes a conflicting UMI interval.',
                      'extract'),
        ), 'The matched CMO barcode sample SRR8890635 preserves 26 and 10 bases. '
           'Those archive lengths describe this sample. The instrument mask remains open.'),
        info(f'The <a href="{DEMULTIPLEX_APRIL}">April 2019 deMULTIplex revision</a> already '
             'extracts the v2 UMI at bases 17–26 of Read 1. The published Methods assign those '
             'positions to Read 2. In SRR8890635, that interval fits the first deposited '
             'block but extends past the second. The exact script used for this file remains open.'),
        '<p>The companion CMO gene-expression library stores three blocks of 26, 98 and 8 bases. '
        'Its named Rev C guide assigns the cell barcode and UMI to Read 1, transcript sequence '
        'to Read 2 and a library index to i7. The deposited block roles follow that guide '
        'as an inference for this library.</p>',
        '<h2>Sample-tag library from the separated barcode fraction</h2>',
        info('Private incomplete source model. '+LIMIT),
        workflow_panel(workflow_from_protocol_graph(g, 'barcode_loading', stop_steps={'size_partition'})),
        '<details><summary>Full barcode-library preparation and deposit evidence</summary>',
        workflow_panel(workflow_from_protocol_graph(g,'barcode_loading')),
        deposited_read_layouts(plan), '</details>',
        '<details><summary>Separate endogenous-library preparation and tag binding</summary>',
        deposited_read_layouts(endogenous),
        ''.join(workflow_panel(workflow_from_protocol_graph(g,x)) for x in ENDPOINTS[1:]),
        detail(), '</details></main>'])

def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Unassembled source and endpoint remain unpublished',g.publishable,False)
    c('Private preview has no completion marker','data-protocol-complete=' in render_page(),False)
    before = g.materials['endogenous_size_kept'].state.strands['top'].segs[0]
    after = g.materials['endogenous_ready_kept'].state.strands['top'].segs
    c('The same endogenous interval survives the adapter and indexing handoff',
      (after[1], len(after)), (before, 3))
    c('Barcode archive lengths stay distinct from instrument-cycle settings',
      (g.sequencing['barcode_loading'].deposited_reads[0].reads,
       g.sequencing['barcode_loading'].read_lengths),
      ((('Block 1', 26), ('Block 2', 10)), {}))
    endogenous = g.sequencing['endogenous_ready_kept']
    c('Companion gene-expression archive stays separate from the tag library',
      (endogenous.deposited_reads[0].accession, endogenous.deposited_reads[0].reads,
       endogenous.read_lengths),
      ('SRR8890646', (('Block 1', 26), ('Block 2', 98), ('Block 3', 8)), {}))
    p=sources_root()/Path(__file__).resolve().parents[1].name/SOURCE_FILE
    if p.exists():
        source=''.join(p.read_text().split()).upper()
        for seq in TRANSCRIBED:c('Original transcription '+seq,seq.upper() in source,True)
    else:c.skip('Source transcription','External original unavailable')
    source_checks(c,g)
    c.report()
import illumina as il
TITLE='MULTI-seq — published supplemental protocol variant'
NOTE='01_multi_seq.html'
MAIN_PDF='https://gartnerlab.ucsf.edu/sites/pharm.ucsf.edu/files/2019-mcginnis-multiseq.pdf'
DEMULTIPLEX_APRIL = ('https://github.com/chris-mcginnis-ucsf/MULTI-seq/blob/'
                    '42b8ec9cca91eb51cc8535871bddeb6bf79be5c1/R/MULTIseq.Align.Suite.R#L227-L232')
TENX_V2_PROCEDURE = (
    "10x Chromium Single Cell 3′ v2 CG00052 Rev. D, steps 1 and 2.1, "
    "historical kit-family reference; exact study revision unresolved"
)
TENX_V2_LAYOUT='https://cdn.10xgenomics.com/image/upload/v1660261286/support-documents/CG000108_AssayConfiguration_SC3v2.pdf'
SOURCE='Published SI DOI10.1038/s41592-019-0433-8, MOESM1 pp. 33–35; final published Methods shown as a separate source variant'
LIMIT='INFERRED — the SI protocol is the selected recipe. The 10x v2 kit-family bead primer supports a local tag-capture and cDNA reference. The exact study kit revision, complete tag and endogenous library preparation, occupied strands and sequencing-primer placement remain open.'
SOURCE_FILE='s41592-019-0433-8_41592_2019_433_MOESM1_ESM.pdf.txt'
CO='AGTGACAGCTGGATCGTTAC'
BARCODE_ARM=il.TRUSEQ_SMALL_RNA_RA3
HANDLE=revcomp(BARCODE_ARM)
ANCHOR_SI=BARCODE_ARM+revcomp(CO)
ANCHOR_MAIN=revcomp(CO)+BARCODE_ARM
ADDITIVE_SI='CTTGGCACCCGAGAATTCC'
ADDITIVE_MAIN='CCTTGGCACCCGAGAATTCC'
P5=il.NEBNEXT_UNIVERSAL_PRIMER
RPI_TAIL='GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA'
TRANSCRIBED=(ANCHOR_SI,CO,HANDLE+'N'*8+'A30',ADDITIVE_SI,il.P7+'N'*6+RPI_TAIL,P5)
ENDPOINTS=('barcode_loading','endogenous_ready_kept','assembly')
@dataclass(frozen=True)
class MembraneComplex:
    version:str='published_si'
    def __post_init__(self):
        if self.version not in {'published_si','published_main'}:raise ValueError('Version identity must be explicit')
    @property
    def anchor(self):return ANCHOR_SI if self.version=='published_si' else ANCHOR_MAIN
    @property
    def additive(self):return ADDITIVE_SI if self.version=='published_si' else ADDITIVE_MAIN
    def scene(self, *, include_co_anchor=True):
        sc=Scene()
        arms=[Segment('barcode-binding arm',BARCODE_ARM),Segment('co-anchor-binding arm',revcomp(CO))]
        if self.version=='published_main':arms.reverse()
        sc.strand('anchor',arms,mod5='lipid (version-specific source)',label=self.version+' lipid anchor')
        if include_co_anchor:
            sc.anneal('co',[Segment('co-anchor',CO)],to='anchor',pair=('co-anchor','co-anchor-binding arm'),mod3='lipid (version-specific source)')
        sc.anneal('barcode',[Segment('sample-tag handle',HANDLE),Segment('sample tag','N'*8,'idx',placeholder=True,
            feature=feature('multi.biological_sample','sample_index','unknown',note='Membrane sample tag; distinct from Illumina library index')),
            Segment('polyA capture tail','A'*30)],to='anchor',pair=('sample-tag handle','barcode-binding arm'),unpaired=('sample tag','polyA capture tail'))
        sc.note('barcode','Sample tag and polyA are unpaired overhangs in this partial binding view, not a covalent continuation of anchor/co-anchor')
        return sc

def rpi_primer():return Construct([Segment('P7',il.P7),Segment('sequencer library index','N'*6,'idx',placeholder=True,feature=feature('multi.library_index','sample_index','unknown')),
    Segment('RPIX constant tail',RPI_TAIL)])


CELL = feature("multi.cell_barcode", "cell_barcode", "whitelist",
               whitelist="10x Chromium Single Cell 3′ v2 cell barcode set")
UMI = feature("multi.umi", "umi", "random")
SAMPLE = feature("multi.biological_sample", "sample_index", "unknown",
                 note="Membrane sample tag; distinct from Illumina library index")


def bead_reference():
    return Construct((
        Segment("10x v2 Read 1 handle", il.TRUSEQ_READ1[-22:], inferred=True),
        Segment("16-base cell barcode", "N" * 16, "cbc", placeholder=True, feature=CELL, inferred=True),
        Segment("10-base UMI", "N" * 10, "umi", placeholder=True, feature=UMI, inferred=True),
        Segment("bead oligo(dT)", "T" * 30, inferred=True),
        Segment("VN anchor", "VN", placeholder=True, inferred=True),
    ), name="INFERRED — Chromium 3′ v2 bead primer")


def tag_copy_state():
    scene = Scene()
    bead = bead_reference()
    # The complete occupied poly(dT)/VN register varies with the sample tag.
    # This first-copy reference preserves the capture tract and known copied handle.
    scene.strand("copy", (*bead.segments[:3], Segment("dT window", "TTTTTT", inferred=True),
                          role("anchor and copy junction", inferred=True),
                          Segment("copied sample tag", "N" * 8, "idx", placeholder=True,
                                  feature=SAMPLE, inferred=True),
                          Segment("copied tag handle", BARCODE_ARM, inferred=True)),
                 label="INFERRED — bead-primed sample-tag copy without template switch")
    scene.strand("endogenous", (role("independent endogenous RNA-derived cDNA"),),
                 label="Endogenous lineage in the same reaction")
    return scene


def additive_extension_view():
    copied = tag_copy_state()
    return PrimerExtension(
        Construct(copied.strands['copy'].segs, name='Representative first tag copy'),
        Construct((Segment('SI additive primer', ADDITIVE_SI),)),
        anneal_nt=len(ADDITIVE_SI),
        statement='The full published SI additive primer pairs within the copied tag handle.')

def rpi_contact_reference():
    """Compare the RPIX footprint when the SI additive primer supplies the handle."""
    additive, adjacent_base, tag, *_ = additive_extension_view().product().segments
    interval = additive.top + adjacent_base.top
    template = Construct((
        Segment('Sample tag on the candidate template', tag.top, placeholder=True,
                feature=tag.feature, inferred=True),
        Segment('Copy of the SI additive-primer interval and its first extended base',
                revcomp(interval), inferred=True),
    ))
    return PrimerExtension(
        template, rpi_primer(), anneal_nt=len(interval),
        statement='The RPIX primer can pair across the copied SI additive-primer interval '
                  'and the first base extended from it if this strand survives enrichment.',
    )


def indexed_tag_reference(rpi):
    """Continue the checked RPIX extension to one candidate indexed product."""
    p5 = PrimerExtension(rpi.product('RPIX-initiated strand'),
                         Construct((Segment('Universal i5 primer', P5),)),
                         len(bead_reference().segments[0].top),
                         'Universal i5 contacts the copied bead-primer handle.')
    parts = [replace(part, top='X' * 8 if part.top.startswith('[') else part.top, inferred=True)
             for part in p5.product('Conditional indexed tag strand').segments]
    return Scene.duplex(parts, label='INFERRED — indexed sample-tag library reference')


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    cells=g.input('cells','Source prepared single-cell suspension; independent sample label per pool',K.BIOLOGICAL,primary=True)
    lmo_source = 'Published Supplementary Information, MULTI-seq protocol, Anchor LMO and Co-Anchor LMO orders'
    si_anchor_view = Scene()
    si_anchor_view.strand('anchor', [Segment('Published SI anchor', ANCHOR_SI)],
                         mod5='lipid', label='Ordered SI lipid anchor')
    anchor = g.input('anchor', 'Published SI 5′-lipid anchor sequence', K.OLIGO,
                     state=si_anchor_view, source=lmo_source)
    barcode=g.input('barcode','Published SI sample-tag DNA with8base tag and A30',K.OLIGO,state=Construct([Segment('handle',HANDLE),
        Segment('sample tag','N'*8,'idx',placeholder=True,feature=feature('multi.biological_sample','sample_index','unknown')),
        Segment('polyA','A'*30)]))
    preassembled = MembraneComplex().scene(include_co_anchor=False)
    assembly=g.product('assembly','Noncovalent anchor/barcode duplex from1:1 stock; co-anchor supplied later',K.MOLECULAR,
                       state=preassembled)
    g.react('assemble','Pre-anneal anchor and sample-barcode oligos in1:1 molar ratio',S.HYBRIDIZATION,((anchor,R.TEMPLATE),(barcode,R.STRUCTURAL)),(assembly,))
    bound=g.product('bound','Anchor/barcode membrane-associated cells plus free reagent fractions',K.MOLECULAR,
                    state=preassembled)
    cold=g.input('cold','Published SI5min on ice; no BSA or serum during initial labeling',K.CONDITION)
    g.react('label','Associate anchor/barcode with cell membranes',S.BINDING,((cells,R.TEMPLATE),(assembly,R.STRUCTURAL),(cold,R.CONDITION)),(bound,),changes_molecule=False)
    si_co_view = Scene()
    si_co_view.strand('co-anchor', [Segment('Published SI co-anchor', CO)],
                      mod3='lipid', label='Ordered SI lipid co-anchor')
    co = g.input('co', 'Published SI 3′-lipid co-anchor', K.OLIGO, state=si_co_view, source=lmo_source)
    stabilized=g.product('stabilized','Co-anchor-associated membrane sample tags plus free oligos',K.MOLECULAR,state=MembraneComplex().scene(),chemical_state=MembraneComplex())
    g.react('co_anchor','Add co-anchor;5min further on ice',S.HYBRIDIZATION,((bound,R.TEMPLATE),(co,R.STRUCTURAL),(cold,R.CONDITION)),(stabilized,))
    bsa=g.input('bsa','1ml ice-cold1%BSA inPBS per SI protocol',K.CONDITION)
    quenched=g.product('quenched','BSA-quenched sample; free LMO/BSA complexes remain until washes',K.MOLECULAR)
    g.react('quench','Quench free lipid-oligo labeling using BSA',S.QUENCHING,((stabilized,R.TEMPLATE),(bsa,R.CONDITION)),(quenched,))
    washed=cleanup(g,'cell_washes',quenched,'Washed labeled-cell pools','Centrifuge4°C;at least two ice-cold1%BSA/PBS washes;combine/filter pools')
    bead = g.input('tenx_bead_primer', 'Chromium 3′ v2 bead capture oligo; exact study revision open',
                   K.OLIGO, state=bead_reference(), source=TENX_V2_LAYOUT, inferred=True)
    oil = g.input('tenx_partitioning_oil', 'Chromium v2 partitioning oil',
                  K.MOLECULAR, source=TENX_V2_PROCEDURE, inferred=True)
    rt = g.input('tenx_rt_enzyme', 'Reverse transcriptase from the delegated Chromium v2 master mix',
                 K.CATALYST, source=TENX_V2_PROCEDURE, inferred=True)
    gems = g.product('tenx_gems', 'Partitioned labeled-cell preparation with bead primers',
                     K.MOLECULAR, inferred=True)
    companion_gems = g.product('tenx_companion_gems', 'Other GEMs, including partitions without cells',
                               K.MOLECULAR, inferred=True)
    g.react('tenx_partition', 'INFERRED — partition labeled cells with bead primers in GEMs',
            S.PARTITION, ((washed, R.TEMPLATE), (bead, R.STRUCTURAL), (oil, R.STRUCTURAL)),
            (gems, companion_gems), changes_molecule=False, source=TENX_V2_PROCEDURE)
    copied = g.product('tenx_gem_rt', 'Co-present endogenous cDNA and copied synthetic DNA tags in GEMs',
                       K.MOLECULAR, state=tag_copy_state(), inferred=True)
    g.react('tenx_boundary', 'INFERRED — make endogenous cDNA and copies of the separate DNA tags in GEMs',
            S.REVERSE_TRANSCRIPTION, ((gems, R.TEMPLATE), (companion_gems, R.TEMPLATE),
                                      (bead, R.STRUCTURAL), (rt, R.CATALYST)),
            (copied,), source=TENX_V2_PROCEDURE,
            reason='The primer port references the bead oligo already allocated during partitioning. '
                   'The tag-copy panel represents DNA-templated extension in the same GEM incubation. '
                   'Exact occupied registers and complete endogenous products remain open.')
    recovery = g.input('tenx_recovery_agent', 'Chromium v2 Recovery Agent',
                       K.CONDITION, source=TENX_V2_PROCEDURE, inferred=True)
    aqueous = g.product('tenx_aqueous', 'Aqueous post-GEM reaction with both copy populations',
                        K.MOLECULAR, state=copied.state, inferred=True)
    removed_oil = g.product('tenx_removed_oil', 'Removed oil and Recovery Agent phase',
                            K.WASTE, inferred=True)
    g.react('tenx_gem_break', 'INFERRED — disrupt GEMs and recover the aqueous phase',
            S.CLEANUP, ((copied, R.TEMPLATE), (recovery, R.CONDITION)),
            (aqueous, removed_oil), source=TENX_V2_PROCEDURE)
    g.discard(removed_oil, 'The guide removes the lower phase. Trace carryover remains possible.')
    silane = g.input('tenx_silane_cleanup', 'Chromium v2 MyOne Silane cleanup stock',
                     K.SELECTION, source=TENX_V2_PROCEDURE, inferred=True)
    captured = g.product('post_rt', 'Recovered mixed endogenous cDNA and barcode-derived DNA for PCR',
                         K.MOLECULAR, state=aqueous.state, inferred=True)
    washes = g.product('tenx_silane_rejects', 'Physically separated Silane supernatant and wash fractions',
                       K.WASTE, inferred=True)
    g.react('tenx_silane_elution', 'INFERRED — separate residual reagents and recover the PCR input',
            S.CLEANUP, ((aqueous, R.TEMPLATE), (silane, R.SELECTION)), (captured, washes),
            source=TENX_V2_PROCEDURE,
            reason='The SI applies the delegated cleanup before amplification. Tag-specific recovery '
                   'is unassigned.')
    g.discard(washes, 'The reference cleanup removes these fractions before transferring the eluate.')
    g.declare_reviewed_scope(
        ('tenx_partitioning_oil', 'tenx_rt_enzyme', 'tenx_partition', 'tenx_boundary',
         'tenx_recovery_agent', 'tenx_gem_break', 'tenx_silane_cleanup', 'tenx_silane_elution'),
        TENX_V2_PROCEDURE)
    amplification_source = "Published MULTI-seq Supplementary Information, Library Preparation step 10"
    mix=g.input('amplification_mix','50 µL 10x cDNA amplification master mix',K.CATALYST)
    tenxprimers=g.input('tenx_primers','2 µL 10x cDNA primer mix; exact members unassigned',K.OLIGO)
    additive=g.input('additive','Published SI 19-nt MULTI-seq additive primer',K.OLIGO,
                     state=Construct([Segment('additive',ADDITIVE_SI)]))
    water=g.input('amplification_water','7 µL nuclease-free water',K.CONDITION)
    tenx_additive=g.input('tenx_cdna_additive','5 µL distinct 10x cDNA additive',K.CONDITION)
    assembled=g.product('assembled_amplification_mix','Per-lane amplification mix with both additives',K.MOLECULAR)
    g.react('assemble_amplification_mix','Prepare the SI cDNA amplification mix',S.GENERIC,
            ((mix,R.CATALYST),(water,R.CONDITION),(tenx_additive,R.CONDITION),
             (tenxprimers,R.STRUCTURAL),(additive,R.STRUCTURAL)),(assembled,),
            source=amplification_source,changes_molecule=False)
    carried_mix=g.product('carried_amplification_mix','10x catalyst contribution in the prepared mix',K.CATALYST)
    carried_primers=g.product('carried_amplification_primers','10x primers in the prepared mix',K.OLIGO)
    carried_additive=g.product('carried_multi_seq_additive','MULTI-seq primer in the prepared mix',
                              K.OLIGO,state=additive.state)
    g.react('amplification_mix_components','Identify co-present amplification contributions',S.GENERIC,
            ((assembled,R.TEMPLATE),),(carried_mix,carried_primers,carried_additive),
            source=amplification_source,changes_molecule=False)
    g.declare_reviewed_scope(('amplification_water','tenx_cdna_additive','assemble_amplification_mix',
                              'amplification_mix_components'),amplification_source)
    tag_window = Scene()
    tag_window.strand('tag copy', captured.state.strands['copy'].segs,
                      label='Selected carried tag interval; complete PCR ends open')
    amplified_view = Scene()
    amplified_view.strand('tag copy', tag_window.strands['tag copy'].segs,
                          label='Selected carried tag interval; complete PCR ends open')
    amplified_view.strand('endogenous', captured.state.strands['endogenous'].segs,
                          label='Separate endogenous cDNA class in the same reaction')
    amplified=g.product('amplified','Amplified endogenous and barcode-derived populations in same reaction',
                        K.MOLECULAR,state=amplified_view)
    g.react('cdna_amplification', 'INFERRED — amplify with the 10x primer mix and SI additive',
            S.PCR, ((captured,R.TEMPLATE),(carried_primers,R.STRUCTURAL),
                    (carried_additive,R.STRUCTURAL),(carried_mix,R.CATALYST)), (amplified,),
            geometry=StrandPCRGeometry(
                captured.state,
                (PCRStrandContact('copy', carried_additive.id, carried_additive.state,
                                  len(ADDITIVE_SI)),),
                'The full SI additive pairs within the selected carried tag copy. '
                'The historical 10x primer members and full mixed PCR geometry remain open.',
            ),
            source=amplification_source)
    spri=g.input('partition_spri','0.6×SPRI size selection',K.SELECTION)
    endogenous=g.product('endogenous','Bead-bound endogenous cDNA fraction retained for separate10x library preparation',K.MOLECULAR)
    tags=g.product('tag_supernatant','Barcode-derived DNA supernatant; RETAINED, not discarded',K.MOLECULAR,state=tag_window)
    g.react('size_partition','Separate endogenous bead fraction from barcode supernatant',S.SELECTION,((amplified,R.TEMPLATE),(spri,R.SELECTION)),(endogenous,tags))
    endogenous_library(g, endogenous)
    clean=cleanup(g,'barcode_enrichment',tags,'Recovered barcode-derived cDNA','3.2×finalSPRI plus1.8×isopropanol;ethanol washes;EBelution',
                  state=tags.state)
    yield_source = 'Published MULTI-seq Methods, scRNA-seq and snRNA-seq library preparation (PMC6837808)'
    sample = g.product('tag_qubit_aliquot', 'Separate barcode cDNA quantitation sample', K.QC)
    retained = g.product('tag_cdna_retained', 'Barcode cDNA retained for indexing',
                        K.MOLECULAR, state=clean.state)
    g.react('allocate_tag_quantitation', 'Separate a barcode cDNA sample for Qubit',
            S.SPLIT, ((clean,R.TEMPLATE),), (retained,sample), source=yield_source)
    qubit = g.input('tag_qubit_instrument', 'Qubit library input quantitation', K.CONDITION,
                    source=yield_source)
    measured = g.product('tag_qubit_measurement', 'Measured barcode cDNA concentration', K.QC)
    concentration = g.product('tag_cdna_concentration', 'Concentration for selecting the PCR input',
                              K.CONDITION)
    g.react('measure_tag_concentration', 'Measure purified barcode cDNA by Qubit',
            S.GENERIC, ((sample,R.TEMPLATE),(qubit,R.CONDITION)), (measured,concentration),
            changes_molecule=False, source=yield_source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Separate analytical sample.'))
    selected = g.product('barcode_aliquot_chosen', '3.5 ng barcode cDNA for indexing PCR',
                         K.MOLECULAR, state=retained.state)
    remainder = g.product('barcode_aliquot_remainder', 'Barcode cDNA outside the selected PCR',
                          K.MOLECULAR, state=retained.state)
    g.react('barcode_aliquot', 'Select 3.5 ng barcode-derived cDNA for library PCR',
            S.SPLIT, ((retained,R.TEMPLATE),(concentration,R.CONDITION)),
            (selected,remainder), source=yield_source)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, 'Untransferred sample; fate unassigned.'))
    g.declare_reviewed_scope(('allocate_tag_quantitation','tag_qubit_instrument',
                              'measure_tag_concentration'), yield_source)
    p5=g.input('p5','Published SI UniversalI5/P5 primer',K.OLIGO,state=Construct([Segment('P5 primer',P5)]))
    rpi=g.input('rpi','Published SI TruSeqRPIX with unassigned6base library index',K.OLIGO,state=rpi_primer())
    index_source = "McGinnis et al. 2019, Supplementary Information, steps 25–26"
    stock = g.input('kapa', 'KAPA HiFi HotStart ReadyMix for barcode library PCR',
                    K.MOLECULAR, source=index_source)
    kapa = g.product('tag_index_enzyme', 'Polymerase from that ReadyMix', K.CATALYST)
    mix_other = g.product('tag_index_mix_other', 'Other constituents of the same ReadyMix', K.MOLECULAR)
    g.react('tag_index_mix_roles', 'Identify co-present barcode PCR master-mix contributions',
            S.GENERIC, ((stock, R.TEMPLATE),), (kapa, mix_other),
            changes_molecule=False, source=index_source)
    water = g.input('tag_index_water', 'Water added separately to final reaction volume',
                    K.CONDITION, source=index_source)
    program = g.input('tag_index_program', 'SI repeats the 98/60/72 °C cycle steps 8–12 times',
                      K.CONDITION, source=index_source)
    g.declare_reviewed_scope(('tag_index_mix_roles', water.id, program.id), index_source)
    geometry = StrandPCRGeometry(
        selected.state,
        (PCRStrandContact('tag copy', rpi.id, rpi.state, rpi_contact_reference().anneal_nt),),
        'RPIX contacts the represented tag cDNA carried through enrichment and allocation. '
        'The reciprocal universal i5 contact requires its first copy. Sample-specific '
        'occupancy and the chosen library index remain open.',
    )
    library = g.product('library_pcr',
                        'Barcode library-PCR products with source sample tags and distinct sequencer index',
                        K.MOLECULAR, state=indexed_tag_reference(geometry.bindings()[0]), inferred=True)
    g.react('library_amplify', 'INFERRED — representative indexed product from the SI-specific barcode PCR',
            S.PCR, ((selected,R.TEMPLATE),(p5,R.STRUCTURAL),(rpi,R.STRUCTURAL),(kapa,R.CATALYST),
                    (mix_other,R.STRUCTURAL),(water,R.CONDITION),(program,R.CONDITION)),
            (library,), source=index_source, geometry=geometry)
    final=cleanup(g,'library_cleanup',library,'Purified MULTI-seq barcode-library material',
                  '1.6× SPRI cleanup, ethanol washes and EB elution',state=library.state,kind=K.LIBRARY)
    qa = g.product('barcode_library_qa', 'Analytical aliquot for Bioanalyzer High Sensitivity DNA',
                   K.QC, state=final.state, inferred=True)
    loading = g.product('barcode_loading', 'Barcode library contribution for sequencing',
                        K.LIBRARY, state=final.state, inferred=True)
    g.react('barcode_library_allocate', 'Allocate an analytical aliquot and retain the barcode library',
            S.SPLIT, ((final, R.TEMPLATE),), (qa, loading))
    qa_source = "McGinnis et al. 2019, Supplementary Information, step 38"
    dilution = g.input('barcode_qa_dilution', 'Analytical 1:5 dilution, diluent unassigned',
                       K.CONDITION, source=qa_source)
    diluted = g.product('diluted_barcode_library_qa', 'Diluted analytical aliquot',
                        K.QC, state=qa.state, inferred=True)
    g.react('dilute_barcode_library_qa', 'Dilute the analytical aliquot 1:5',
            S.GENERIC, ((qa, R.TEMPLATE), (dilution, R.CONDITION)), (diluted,),
            changes_molecule=False, source=qa_source)
    chip = g.input('barcode_bioanalyzer_chip', 'Bioanalyzer High Sensitivity DNA chip',
                   K.CONDITION, source=qa_source)
    measurement = g.product('barcode_library_measurement', 'Measured barcode library concentration', K.QC)
    g.react('barcode_library_measure', 'Measure the diluted analytical aliquot',
            S.GENERIC, ((diluted, R.TEMPLATE), (chip, R.CONDITION)), (measurement,),
            changes_molecule=False, source=qa_source)
    g.mark_terminal(Terminal(measurement.id, Disposition.QC, 'Analytical material stays separate.'))
    g.declare_reviewed_scope((dilution.id, 'dilute_barcode_library_qa', diluted.id,
                              chip.id, 'barcode_library_measure'), qa_source)
    g.sequence(loading, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        deposited_reads=(DepositedReadLayout(
            'SRR8890635', (('Block 1', 26), ('Block 2', 10)), 'https://www.ncbi.nlm.nih.gov/sra/SRR8890635',
        ),),
        read_uses={
            'Read 1': 'Match the first 16 bases to the cell barcode reference.',
            'Read 2': 'Assign the sample tag from the first eight bases. The printed Methods '
                      'also assign the UMI here, in conflict with the source code and stored length.',
        },
        limitation='The April 11 2019 revision of the paper-linked deMULTIplex code uses '
                   'Read 1 bases 17–26 for the v2 UMI. The printed Methods name Read 2. '
                   'SI step 39 permits barcode sequencing independently or alongside the '
                   'endogenous library. The selected pooling route, study code revision, '
                   'run register, index acquisition and occupied '
                   'sequencing-primer sites remain open.',
    ))
    g.declare_reviewed_scope(REVIEWED + ('barcode_library_allocate', 'barcode_library_qa',
                                        'barcode_loading'), SOURCE)
    g.add_source_item(SourceItem(
        'native_barcode_stock', 'Study assignment of the published barcode preparation variants',
        'Published Methods and Supplementary Information give different anchor and additive-'
        'primer variants. The selected preview follows the Supplementary Information route.'))
    g.add_source_item(SourceItem(
        'historical_endogenous_library', 'Endogenous Chromium v2 adapter and PCR occupancy',
        'GSM3716610 names CG00052 Rev C for the companion CMO gene-expression library. '
        'Actual library oligos and occupied ligation, PCR and sequencing contacts remain open.'))
    g.add_source_item(SourceItem(
        'barcode_read_register', 'Barcode sequencing allocation and original UMI read register',
        'Published Barcode library pre-processing and the April 11 2019 code each identify a '
        'different mate for the v2 UMI. The exact study revision, '
        'pooling choice and actual index and read mask remain open.'))
    return g

def endogenous_library(graph, cdna):
    source = ('Published MULTI-seq endogenous post-SPRI handoff and companion CMO '
              'GSM3716610 extraction protocol, 10x Chromium v2 CG00052 Rev C, Step 3')
    fragmentation = graph.input('endogenous_fragmentation_mix',
                                'Chromium v2 fragmentation and end-preparation mix', K.CATALYST)
    frag_buffer = graph.input('endogenous_fragmentation_buffer',
                              'Chromium v2 Fragmentation Buffer', K.CONDITION)
    native_view = dA_tailed_scene(EndPreparedDuplex(
        Construct((Segment('unknown endogenous cDNA interval','X'*24,placeholder=True),)),
        five_prime_phosphate=None,overhang_inferred=True),
        label='INFERRED Chromium v2 end-preparation class; exact insert length unassigned')
    prepared = graph.product('endogenous_prepared',
                             'Fragmented and end-prepared endogenous cDNA', K.MOLECULAR,
                             state=native_view,inferred=True)
    graph.react('endogenous_endprep', 'Fragment, end repair and dA-tail endogenous cDNA',
                S.FRAGMENTATION, ((cdna, R.TEMPLATE), (fragmentation, R.CATALYST), (frag_buffer, R.CONDITION)),
                (prepared,), source=source)
    prepared = cleanup(graph, 'endogenous_size', prepared, 'Recovered endogenous cDNA',
                       'Chromium v2 double-sided SPRI size selection', state=native_view)
    adapter = graph.input('endogenous_adapter', 'Chromium v2 Adaptor Mix', K.ADAPTER)
    ligase = graph.input('endogenous_ligase', 'Chromium v2 DNA Ligase mix', K.CATALYST)
    ligation_buffer = graph.input('endogenous_ligation_buffer', 'Chromium v2 Ligation Buffer', K.CONDITION)
    graph.declare_reviewed_scope((frag_buffer.id, ligation_buffer.id),
                                 source)
    # Keep the retained cDNA interior visible through the delegated kit handoff.
    carried = prepared.state.strands['top'].segs[:-1]
    ligated_view = Scene.duplex([
        Segment('Unknown adapter-derived end', 'XXX...XXX', placeholder=True),
        *carried,
        Segment('Opposite adapter-derived end', 'XXX...XXX', placeholder=True),
    ], label='Selected cDNA after adapter ligation')
    ligated_view.note('top', 'Native adapter strands, occupied junctions and termini lie outside this view.')
    adapted = graph.product('endogenous_adapted', 'Endogenous cDNA with library adaptors',
                            K.MOLECULAR, state=ligated_view)
    graph.react('endogenous_ligation', 'Ligate Chromium v2 library adaptors to endogenous cDNA',
                S.LIGATION, ((prepared, R.TEMPLATE), (adapter, R.STRUCTURAL),
                             (ligase, R.CATALYST), (ligation_buffer, R.CONDITION)), (adapted,), source=source,
                geometry=AdapterLigationGeometry.unavailable(
                    'The historical stock adapter ends and occupied study junction remain open.',
                    prepared.state))
    adapted = cleanup(graph, 'endogenous_ligation_cleanup', adapted, 'Recovered ligation products',
                      'Chromium v2 post-ligation SPRI cleanup', state=adapted.state)
    forward = graph.input('endogenous_si_primer', 'Chromium v2 SI-PCR Primer', K.OLIGO)
    reverse = graph.input('endogenous_index_primer', 'Chromium v2 selected i7 index mix', K.OLIGO)
    enzyme = graph.input('endogenous_pcr_mix', 'Chromium v2 Amplification Master Mix', K.CATALYST)
    amplified = graph.product('endogenous_amplified',
                              'Indexed endogenous cDNA products', K.MOLECULAR,
                              state=adapted.state)
    graph.react('endogenous_si_pcr', 'Index and amplify the endogenous cDNA library',
                S.PCR, ((adapted, R.TEMPLATE), (forward, R.STRUCTURAL),
                        (reverse, R.STRUCTURAL), (enzyme, R.CATALYST)), (amplified,),
                source=source, geometry=PCRGeometry.unavailable(
                    adapted.state, reason='The selected primer members, actual insert '
                    'and occupied sites are unresolved.'))
    library = cleanup(graph, 'endogenous_ready', amplified, 'Recovered indexed endogenous library',
                      'Chromium v2 post-PCR double-sided SPRI size selection',
                      state=amplified.state, kind=K.LIBRARY)
    graph.declare_reviewed_scope((
        'endogenous_fragmentation_mix', 'endogenous_endprep', 'endogenous_size_selection',
        'endogenous_size', 'endogenous_adapter', 'endogenous_ligase', 'endogenous_ligation',
        'endogenous_ligation_cleanup_selection', 'endogenous_ligation_cleanup',
        'endogenous_si_primer', 'endogenous_index_primer', 'endogenous_pcr_mix',
        'endogenous_si_pcr', 'endogenous_ready_selection', 'endogenous_ready',
    ), source)
    graph.declare_reviewed_scope((library.id,), 'Paired CMO gene-expression archive, '
                                 'GSM3716610 / SRX5676295, and Rev C final library structure.')
    graph.sequence(library, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2', 'Index 1'),
        deposited_reads=(DepositedReadLayout(
            'SRR8890646', (('Block 1', 26), ('Block 2', 98), ('Block 3', 8)),
            'https://www.ncbi.nlm.nih.gov/sra/SRR8890646',
        ),),
        read_uses={
            'Read 1': 'Read the 16-base cell barcode and 10-base UMI in the named Rev C guide.',
            'Read 2': 'Read the endogenous transcript-derived cDNA.',
            'Index 1': 'Read the i7 library index specified by the named guide.',
        },
        limitation='The Rev C guide assigns these roles. The companion archive stores three '
                   'fixed-length blocks without role labels. Actual cycles, the selected index '
                   'member and native sequencing-primer contacts remain open.',
    ))


def detail():
    return (
        info(f'<a href="{MAIN_PDF}#page=10">Final published Methods</a> and '
             f'<a href="{TENX_V2_LAYOUT}">10x assay configuration CG000108 Rev. A</a>. '
             'The tag-copy panel uses the v2 bead oligo architecture within the delegated preparation.')
        + info('Both publications are authoritative within their own recipe. The published SI specifies anchor '
               + ANCHOR_SI + ' and additive ' + ADDITIVE_SI + '. The final main article Methods specify anchor '
               + ANCHOR_MAIN + ' and additive ' + ADDITIVE_MAIN + '. The schematic uses the SI oligos '
               'and retains the main-article interface as a comparison. The experimental assignment remains open.')
        + info('Final barcode preprocessing assigns R1 bases 1–16 to the cell barcode and R2 bases 1–8 to '
               'the sample tag. It lists R2 bases 17–26 for UMI extraction, while the named 10x v2 layout '
               'puts the UMI directly after the cell barcode. The equivalent physical read placement in the '
               'MULTI-seq tag library is still open.')
        + panel(rpi_contact_reference().rows(),
                caption='INFERRED — the RPIX contact on a copy of the SI additive primer')
        + panel(MembraneComplex().scene().rows(), caption='Published SI molecular-interface variant')
        + panel(MembraneComplex('published_main').scene().rows(),
                caption='Final main-article molecular-interface variant')
    )


def source_checks(c,g):
    for variant in ('published_si','published_main'):
        state=MembraneComplex(variant);sc=state.scene()
        c('Separate physical strands retained for '+variant,len(sc.strands),3)
        c('Version-specific anchor conserved through Scene for '+variant,''.join(s.top for s in sc.strands['anchor'].segs),state.anchor)
    c('Barcode supernatant supplies barcode enrichment',g.steps['barcode_enrichment'].inputs[0].material,'tag_supernatant')
    c('Endogenous preparation starts from the independent cDNA fraction',
      g.steps['endogenous_endprep'].inputs[0].material, 'endogenous')
    c('Biological sample tag differs from library index',rpi_primer().get('sequencer library index').feature.id,'multi.library_index')

REVIEWED=('cells', 'anchor', 'barcode', 'assembly', 'cold', 'bound', 'co', 'stabilized', 'bsa', 'quenched', 'cell_washes_selection', 'cell_washes_kept', 'cell_washes_waste', 'tenx_bead_primer', 'post_rt', 'amplification_mix', 'tenx_primers', 'additive', 'amplified', 'partition_spri', 'endogenous', 'tag_supernatant', 'barcode_enrichment_selection', 'barcode_enrichment_kept', 'barcode_enrichment_waste', 'barcode_aliquot_chosen', 'barcode_aliquot_remainder', 'p5', 'rpi', 'kapa', 'library_pcr', 'library_cleanup_selection', 'library_cleanup_kept', 'library_cleanup_waste', 'assemble', 'label', 'co_anchor', 'quench', 'cell_washes', 'cdna_amplification', 'size_partition', 'barcode_enrichment', 'barcode_aliquot', 'library_amplify', 'library_cleanup')
