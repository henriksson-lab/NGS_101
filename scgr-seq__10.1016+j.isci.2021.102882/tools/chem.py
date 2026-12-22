from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, feature, panel, workflow_from_protocol_graph, workflow_panel
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SourceCoverage, SequencingPlan, DepositedReadLayout, DetailView, AnnotationSlot
from page import head,info
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_views import render_annotations
from protocol_model import role
import seqprimers as sp
PAGE_FILE='chem.html'

def operations(g):
    def op(key,x,label,reagent=None,state=None,kind=S.GENERIC,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
        inputs=[(x,R.TEMPLATE)]
        if reagent:
            z=g.input(key+'_reagent',reagent,reagent_kind);inputs.append((z,reagent_role))
        y=g.product(key+'_product',label+'; preparation includes unremoved reaction components',K.MOLECULAR,state=state)
        g.react(key,label,kind,inputs,(y,));return y
    def clean(key,x,label,*,kind=K.MOLECULAR,state=None):
        z=g.input(key+'_selection',label,K.SELECTION)
        y=g.product(key+'_kept','Physically retained source fraction: '+label,kind,state=state)
        w=g.product(key+'_removed','Physically removed fractions: '+label,K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(z,R.SELECTION)),(y,w));g.discard(w,'Source physical workup only; no perfect specificity or purity assertion.');return y
    return op,clean

def end(g,x,label):g.sequence(x,SequencingPlan(acquisition='unspecified',limitation=label))
def incomplete(g):
    g.add_source_item(SourceItem(
        'unassembled', 'Study-specific linked kit revisions and occupied products',
        'The scRNA-seq Methods and Key Resources name TOYOBO RMD-101 for the '
        'single-cell pellet route. The 202011 manual supports the reference Nextera '
        'XT continuation; exact study revision and occupied primer sites remain open. '
        'Covered 2026-12-20: the Nextera XT tagmentation and index primers are standard vendor '
        'chemistry drawn inferred (user rule 2026-12-20). '
        'The glycan-tag supernatant is separate. ' + LIMIT))
    return g


from dataclasses import dataclass,replace
import illumina as il
from protocol_graph import Terminal,Disposition
PCR_PRIMER_EXCEPTIONS = {
    'rna_qa': ('Published Methods line 350 name only the PowerUp SYBR Green Master Mix, the CFX Connect '
               'and Takara DNA standards for library quantification. No qPCR primer is named or printed; '
               'this analytical aliquot does not reach sequencing.'),
}
TITLE='scGR-seq — released lectin barcodes and same-cell RNA'
SOURCE='Published PMC8349903 Results88/Fig1 and Methods330–350;publishedTableS1rPVLrow andTableS15indexprimerfamilies'
LIMIT='Private partial source model. Photocleavable-linker chemistry is named in Results while Methods abbreviates DBCO-NHS;exact linker structure/released5prime remnant remain unassembled. Physical tag supernatant andcellpellet are distinct;noRNA/DNA idealpurity. The contemporaneous RMD-101 guide supplies inferred RNA-library phases. Exact selected primer and library geometry remain open.'
WHOLE_TAG='CGACGCTCTTCCGATCTCTGTCGCCCTGAACAACGGCAATGGCAGTCAGATCGGAAGAGCACAC'
LECTIN_ID='TCGCCCTGAACAACGGCAATGG'
@dataclass(frozen=True)
class LectinReporter:
    stage:str='azide'
    def __post_init__(self):
        if self.stage not in ('azide','conjugated','released'):raise ValueError('source reporter stage required')
    def scene(self):
        start=WHOLE_TAG.index(LECTIN_ID)
        sc=Scene();sc.strand('reporter',[Segment('source5primePCRarm',WHOLE_TAG[:start]),Segment('rPVLlectinidentity',LECTIN_ID,feature=feature('scgr.rpvl','feature_barcode','fixed')),Segment('source3primePCRarm',WHOLE_TAG[start+len(LECTIN_ID):])],label='Published rPVL DNA-tag example',mod5={'azide':'5prime azide','conjugated':'lectin/linker/triazole attachment;geometryunassembled','released':'photorelease remnant unassembled'}[self.stage])
        sc.note('reporter','Source '+self.stage+' reporter;not a glycan polymer,UMI or newly assignedcellbarcode. Fullorganiclinker/endformula unassembled.');sc.lectin_reporter=self;return sc

def index_primer(which):
    if which=='i5':return Construct([Segment('P5',il.P5),Segment('sourcecellwellindex','N'*8,placeholder=True,feature=feature('scgr.well_i5','cell_barcode','whitelist',whitelist='PublishedTableS15i5members',note='Sequencerindexalsoidentifiessinglecellwell;notUMI.')),Segment('sourcePCRarm',il.TRUSEQ_READ1+'CTG')])
    if which=='i7':return Construct([Segment('P7',il.P7),Segment('sourcecellwellindex','N'*8,placeholder=True,feature=feature('scgr.well_i7','cell_barcode','whitelist',whitelist='PublishedTableS15i7members',note='Sequencerindexalsoidentifiessinglecellwell;notUMI.')),Segment('sourcePCRarm','GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTGA')])
    raise ValueError(which)

def analytical_allocation(g, key, material, label):
    analytical = g.product(key+'_analytical', 'Actual '+label+' analytical allocation; amount unassembled',
                           K.QC, state=material.state)
    production = g.product(key+'_production', 'Production DNA library retained separately from '+label+' assay',
                           K.LIBRARY, state=material.state)
    g.react(key+'_allocation', 'Separate source '+label+' analytical material from production library', S.SPLIT, ((material, R.TEMPLATE),), (analytical, production))
    return analytical, production


def library_loading(g, key, material, concentration, *, quantification=None):
    loading = g.product(key+'_loading', 'Source library material allocated for '+concentration+' sequencing preparation; dilution and volume unassembled',
                        K.LIBRARY, state=material.state)
    stock = g.product(key+'_stock', 'Untransferred source DNA library stock; quantity and later use unassembled',
                      K.LIBRARY, state=material.state)
    inputs = [(material, R.TEMPLATE)]
    if quantification is not None:
        inputs.append((quantification, R.CONDITION))
    g.react(key + '_loading_allocation', 'Allocate the source library for loading',
            S.SPLIT, inputs, (loading, stock))
    g.mark_terminal(Terminal(stock.id, Disposition.UNRESOLVED, 'No quantitative recovery or stock fate inferred.'))
    return loading


def rna_library_qc(g, library):
    aliquot, production = analytical_allocation(g, 'rna_qa', library, 'PowerUp SYBR/CFX qPCR')
    stock = g.input('powerup_stock', 'Actual source PowerUp SYBR Green Master Mix; aliquot amount unassembled', K.MOLECULAR)
    enzyme = g.product('powerup_enzyme', 'qPCR catalyst co-present in actual PowerUp master stock', K.CATALYST)
    nts = g.product('powerup_nts', 'dNTPs co-present in actual PowerUp master stock; doses unassembled', K.MOLECULAR)
    buffer = g.product('powerup_buffer', 'Buffer co-present in actual PowerUp master stock', K.CONDITION)
    dye = g.product('powerup_dye', 'SYBR Green reporter co-present in actual PowerUp master stock', K.MOLECULAR)
    g.react('powerup_components', 'Expose co-present master-stock components; no extra additions', S.GENERIC, ((stock, R.STRUCTURAL),), (enzyme, nts, buffer, dye), changes_molecule=False)
    source = 'Published scGR-seq Methods, Single-cell RNA sequencing'
    forward = g.input('rna_qa_forward', 'Analytical qPCR forward primer role', K.OLIGO, source=source)
    reverse = g.input('rna_qa_reverse', 'Analytical qPCR reverse primer role', K.OLIGO, source=source)
    reaction = g.product('rna_qa_mixture', 'Amplified analytical aliquot with SYBR Green', K.MOLECULAR)
    g.react('rna_qa', 'Amplify the separate library aliquot for quantification', S.PCR,
            ((aliquot, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (enzyme, R.CATALYST), (nts, R.NUCLEOTIDES), (buffer, R.CONDITION), (dye, R.STRUCTURAL)),
            (reaction,), source=source,
            geometry=PCRGeometry.unavailable(
                aliquot.state, reason='The source names the assay and master mix. Exact primers and occupied sites remain open.'))
    standard = g.input('dna_standards', 'Takara DNA standards for library quantification',
                       K.MOLECULAR, source=source)
    reference = g.product('dna_standard_reference', 'Separate standard calibration reference',
                          K.CONDITION, source=source)
    g.react('dna_standard_calibration', 'Establish a separate DNA-standard reference',
            S.GENERIC, ((standard, R.ANALYTE),), (reference,), changes_molecule=False,
            source=source, reason='The source names the standards; their calibration recipe is unresolved.')
    readout = g.product('rna_qa_readout', 'Analytical qPCR readout and spent assay',
                        K.QC)
    quantification = g.product('rna_quantification', 'Estimated library concentration used for loading',
                               K.CONDITION, source=source)
    g.react('rna_qa_measure', 'Quantify the analytical library against the DNA standards',
            S.GENERIC, ((reaction, R.ANALYTE), (reference, R.CONDITION)), (readout, quantification),
            changes_molecule=False, source=source)
    g.mark_terminal(Terminal(readout.id, Disposition.QC, 'Analytical material is not loaded for production sequencing.'))
    g.declare_reviewed_scope(
        ('rna_qa_allocation', 'powerup_stock', 'powerup_components', forward.id, reverse.id,
         'rna_qa', standard.id, 'dna_standard_calibration', 'rna_qa_measure'), source,
    )
    return production, quantification

RAMDA_GUIDE = 'TOYOBO GenNext RamDA-seq RMD-101 instructions 202011, sections 3.1–3.6'


import nextera as nx
from pcr import PCRPrimer
from assembly_geometry import pcr_product
from tagmentation import compact_gapped_duplex

XT_I5 = Construct((Segment("P5", il.P5, "p5", inferred=True),
                   Segment("i5", "N" * 8, "cbc", placeholder=True, inferred=True,
                           feature=feature("scgr_rna_i5", "sample_index", "unknown")),
                   Segment("s5", nx.S5, "s5", inferred=True)), name="Nextera XT i5 primer family")
XT_I7 = Construct((Segment("P7", il.P7, "p7", inferred=True),
                   Segment("i7", "N" * 8, "cbc", placeholder=True, inferred=True,
                           feature=feature("scgr_rna_i7", "sample_index", "unknown")),
                   Segment("s7", nx.S7, "s7", inferred=True)), name="Nextera XT i7 primer family")


def _single(construct):
    sc = Scene(); sc.strand("primer", list(construct), label="INFERRED — " + construct.name)
    return sc


def xt_tagged_state(core):
    gap = nx.TAGMENTATION_GAP
    s5, s7 = Segment("s5", nx.S5, "s5", inferred=True), Segment("s7", nx.S7, "s7", inferred=True)
    me = Segment("Mosaic end", nx.ME, "me", inferred=True)
    from chemdraw import complement_segments
    sc = Scene()
    sc.strand("top", [s5, me, Segment("left stagger", "X" * gap, placeholder=True), core],
              label="INFERRED — s5/s7-tagged cDNA with 9-base gaps")
    sc.anneal("bottom", [s7, me, Segment("right stagger", "X" * gap, placeholder=True),
                         *complement_segments([core])], to="top", pair=(core.name + "'", core.name))
    for name, partner in (("left short adapter", "top"), ("right short adapter", "bottom")):
        sc.anneal(name, complement_segments([me], suffix=""), to=partner,
                  pair=(me.name, me.name), above=partner == "bottom")
    return compact_gapped_duplex(sc, top="top", bottom="bottom", left_short="left short adapter",
                                 right_short="right short adapter", gap_nt=gap)


def ramda_library(g, pellet, clean):
    def stage(key, label, kind, template, stocks, *, state=None, geometry=None):
        inputs = [(template, R.TEMPLATE)]
        for suffix, description, stock_kind, role in stocks:
            stock = g.input(key + '_' + suffix, description, stock_kind, source=RAMDA_GUIDE)
            inputs.append((stock, role))
        result = g.product(key + '_product', label, K.MOLECULAR, state=state,
                           source=RAMDA_GUIDE, inferred=True)
        g.react(key, 'INFERRED — ' + label, kind, inputs, (result,),
                geometry=geometry, source=RAMDA_GUIDE)
        return result

    lysate = stage('rna_prepare', 'Lyse the retained cell for RNA preparation', S.EXTRACTION, pellet,
                   (('buffer', 'Reference RMD-101 lysis mix', K.CONDITION, R.CONDITION),))
    denatured = stage('rna_denature', 'Denature the lysate before genomic DNA digestion',
                       S.THERMAL_TREATMENT, lysate,
                       (('programme', 'Reference denaturation program', K.CONDITION, R.CONDITION),))
    digested = stage('rna_gdna_digest', 'Digest genomic DNA in the lysate', S.DIGESTION, denatured,
                    (('enzyme', 'Reference gDNA Remover', K.CATALYST, R.CATALYST),))
    first_strands = Scene()
    first_strands.strand('cDNA', [role('Representative first-strand DNA copies; ends unassigned')])
    first_strands.strand('RNA template', [role('Original cellular RNA and possible RNA fragments')],
                         label='Co-present RNA; hybrid occupancy and processing remain open')
    cdna = stage('ramda_rt', 'Reverse-transcribe and amplify cDNA by RT-RamDA',
                 S.REVERSE_TRANSCRIPTION, digested,
                 (('primer', 'Reference RT-RamDA primer mix or optional human NSR mix; '
                             'selected formulation unassigned', K.OLIGO, R.STRUCTURAL),
                  ('enzyme', 'Reference RT-RamDA enzyme mix', K.CATALYST, R.CATALYST)),
                 state=first_strands)
    region = Segment('cDNA duplex (symbolic length)', 'NNNNNNNN', placeholder=True)
    double_strands = Scene.duplex([region], label='Representative cDNA duplex')
    double_strands.strand('carryover', [role('Possible prior RNA and incomplete DNA products')],
                          label='Exact processing and recovery remain unassigned')
    double = stage('ramda_second_strand', 'Synthesize second-strand cDNA', S.EXTENSION, cdna,
                   (('primer', 'Reference second-strand primer mix', K.OLIGO, R.STRUCTURAL),
                    ('enzyme', 'Reference second-strand synthesis enzyme', K.CATALYST, R.CATALYST)),
                   state=double_strands)
    bound = clean('ramda_cdna_cleanup', double,
                  'INFERRED — retain and wash double-stranded cDNA on beads', state=double.state)
    elution_source = RAMDA_GUIDE + ', Library preparation A, steps 9–13'
    td = g.input('ramda_td', 'Reference Nextera XT Tagment DNA Buffer in the elution cocktail',
                 K.CONDITION, source=elution_source)
    water = g.input('ramda_elution_water', 'Water in the same elution cocktail',
                    K.CONDITION, source=elution_source)
    purified = g.product('ramda_cdna_eluate', 'Cleared cDNA eluate with tagmentation buffer',
                         K.MOLECULAR, state=bound.state, inferred=True, source=elution_source)
    residual = g.product('ramda_eluted_beads', 'Beads left after transfer of the clear eluate',
                         K.MOLECULAR)
    g.react('ramda_cdna_elution', 'INFERRED — elute from beads into tagmentation buffer and transfer',
            S.EXTRACTION, ((bound,R.TEMPLATE), (td,R.CONDITION), (water,R.CONDITION)),
            (purified,residual), changes_molecule=False, source=elution_source)
    g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                             'Residual DNA on the beads is unassigned.'))
    atm = g.input('ramda_atm', 'Reference Nextera XT tagmentation reagent', K.MOLECULAR,
                  source=RAMDA_GUIDE)
    transposase = g.product('ramda_transposase', 'Transposase in the same tagmentation reagent',
                            K.CATALYST, source=RAMDA_GUIDE)
    adapters = g.product('ramda_adapters', 'Loaded adapters in that reagent', K.ADAPTER,
                         source=RAMDA_GUIDE)
    g.react('ramda_atm_components', 'Identify co-present transposase and adapters',
            S.GENERIC, ((atm, R.TEMPLATE),), (transposase, adapters),
            changes_molecule=False, source=RAMDA_GUIDE)
    core = purified.state.strands['top'].segs[0]
    template_view = xt_tagged_state(core)
    tagged = g.product('ramda_tagmented', 'Tagmented cDNA preparation', K.MOLECULAR,
                       state=template_view, inferred=True, source=RAMDA_GUIDE)
    g.react('ramda_tagment', 'INFERRED — Nextera XT Tn5 joins s5/s7 mosaic-end adapters to the cDNA',
            S.TAGMENTATION, ((purified, R.TEMPLATE), (transposase, R.CATALYST),
                             (adapters, R.STRUCTURAL)), (tagged,), source=RAMDA_GUIDE)
    neutralized = stage('ramda_neutralize', 'Neutralize transposase activity', S.QUENCHING, tagged,
                        (('buffer', 'Reference Nextera XT neutralizer', K.CONDITION, R.CONDITION),),
                        state=tagged.state)
    pcr_source = RAMDA_GUIDE + ', Library preparation D, printed p. 11'
    forward = g.input('ramda_index_i5', 'Nextera XT i5 (S5xx) index primer', K.OLIGO,
                      state=_single(XT_I5),
                      source=pcr_source, inferred=True)
    reverse = g.input('ramda_index_i7', 'Nextera XT i7 (N7xx) index primer', K.OLIGO,
                      state=_single(XT_I7), source=pcr_source, inferred=True)
    npm = g.input('ramda_index_mix', 'Reference 3.75 µL Nextera XT NPM PCR Master Mix',
                  K.MOLECULAR, source=pcr_source)
    program = g.input('ramda_index_program',
                      'Reference initial 72 °C incubation before denaturation; '
                      'cycle count depends on input RNA', K.CONDITION, source=pcr_source)
    enzyme = g.product('ramda_index_polymerase', 'Polymerase in the same NPM mix', K.CATALYST)
    dntps = g.product('ramda_index_dntps', 'Nucleotides in the same NPM mix', K.MOLECULAR)
    buffer = g.product('ramda_index_buffer', 'Buffer in the same NPM mix', K.CONDITION)
    g.react('ramda_index_inventory', 'Identify the co-present NPM components', S.GENERIC,
            ((npm,R.TEMPLATE),), (enzyme,dntps,buffer), changes_molecule=False, source=RAMDA_GUIDE)
    filled_construct = Construct((
        Segment("s5", nx.S5, "s5", inferred=True), Segment("ME", nx.ME, "me", inferred=True),
        Segment("gap-filled left stagger", "X" * nx.TAGMENTATION_GAP, placeholder=True),
        core,
        Segment("gap-filled right stagger", "X" * nx.TAGMENTATION_GAP, placeholder=True),
        Segment("ME copy", nx.ME_RC, "me", inferred=True),
        Segment("s7 copy", nx.S7_RC, "s7", inferred=True),
    ), name="Gap-filled Nextera XT cDNA fragment")
    filled = g.product('ramda_gap_filled', 'Nextera XT cDNA duplex after gap filling', K.MOLECULAR,
                       state=Scene.duplex(list(filled_construct), label='INFERRED — gap-filled s5/s7 fragment'),
                       chemical_state=filled_construct, inferred=True, source=pcr_source)
    g.react('ramda_gap_fill', 'INFERRED — fill both nine-base gaps at the start of the index PCR',
            S.EXTENSION, ((neutralized, R.TEMPLATE), (enzyme, R.CATALYST), (dntps, R.NUCLEOTIDES),
                          (program, R.CONDITION)), (filled,), source=pcr_source)
    geometry = PCRGeometry.exact(
        filled_construct, PCRPrimer(XT_I5.name, XT_I5.top(), len(nx.S5), inferred=True),
        PCRPrimer(XT_I7.name, XT_I7.top(), len(nx.S7), inferred=True),
        statement='Standard Nextera XT i5/i7 index primers (inferred, kit named by the RMD-101 manual) '
                  'anneal at s5 and s7. Index members are unassigned.', amplicon_id='ramda_index_product')
    library = pcr_product(geometry, XT_I5, XT_I7, name='INFERRED — Nextera XT RNA-derived library',
                          whole_placeholders=True)
    enriched = g.product('ramda_index_product', 'Indexed Nextera XT RNA-derived library',
                         K.MOLECULAR, state=Scene.duplex(list(library), label=library.name),
                         chemical_state=library, inferred=True, source=pcr_source)
    g.react('ramda_index', 'INFERRED — index PCR adds P5/i5 and P7/i7 to the s5/s7 ends',
            S.PCR, ((filled,R.TEMPLATE), (forward,R.STRUCTURAL), (reverse,R.STRUCTURAL),
                    (enzyme,R.CATALYST), (dntps,R.NUCLEOTIDES), (buffer,R.CONDITION),
                    (program,R.CONDITION)), (enriched,),
            geometry=geometry, source=pcr_source)
    g.declare_reviewed_scope((forward.id, reverse.id, npm.id, program.id,
                              'ramda_index_inventory', 'ramda_index', 'ramda_gap_fill'), pcr_source)
    ready = clean('ramda_library_cleanup', enriched,
                 'INFERRED — recover the purified RNA-derived sequencing library',
                 kind=K.LIBRARY, state=enriched.state)
    g.declare_reviewed_scope(
        ('rna_prepare', 'rna_prepare_buffer', 'rna_denature', 'rna_denature_programme',
         'rna_gdna_digest', 'rna_gdna_digest_enzyme', 'ramda_rt', 'ramda_rt_primer',
         'ramda_rt_enzyme', 'ramda_second_strand', 'ramda_second_strand_primer',
         'ramda_second_strand_enzyme', 'ramda_cdna_cleanup', 'ramda_cdna_cleanup_selection',
         'ramda_cdna_elution', 'ramda_td', 'ramda_elution_water', 'ramda_atm',
         'ramda_atm_components', 'ramda_tagment', 'ramda_neutralize',
         'ramda_neutralize_buffer', 'ramda_library_cleanup', 'ramda_library_cleanup_selection'),
        RAMDA_GUIDE + '; inferred kit-family operations selected by the Methods handoff.',
    )
    return ready


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE);op,clean=operations(g)
    conjugation_source = 'Published scGR-seq STAR Methods, PMC8349903 line 330; Results and Fig. 1A'
    lectin=g.input('lectin','Source lectin panel;representativerPVL,otherlectins/negativeIgGcontrolsnotcollapsedasonebinder',K.MOLECULAR)
    linker=g.input('linker','Source namedphotocleavableDBCO-NHSResults;MethodsabbreviatesDBCO-NHS,exactstructureunassembled',K.MOLECULAR)
    x=g.product('activated','DBCO-functionalizedlectin plusunreactedlinker/reagents',K.MOLECULAR)
    activation = g.input('activation_conditions', 'Source NHS activation conditions',
                         K.CONDITION, source=conjugation_source)
    g.react('activate', 'Covalently attach the NHS linker to lectin amino groups',
            S.CHEMICAL_CONVERSION, ((lectin,R.TEMPLATE),(linker,R.STRUCTURAL),(activation,R.CONDITION)),
            (x,), source=conjugation_source)
    x=op('quench',x,'Add1MTris10uL20C15mindark toquenchexcessNHS','SourceTrisquenchingcondition',kind=S.QUENCHING)
    x=clean('desalt',x,'SephadexG25 removeexcesslinker;noquantitativepurityassertion')
    dna=g.input('azide_tag','Source5prime-azideDNA;whole rPVLtagfromTableS1',K.OLIGO,state=LectinReporter().scene())
    out=g.product('conjugated','Lectin–linker–DNA conjugate classesplusfreeDNA/reactants',K.MOLECULAR,state=LectinReporter('conjugated').scene())
    coupling = g.input('coupling_conditions', 'Source incubation at 4 °C',
                       K.CONDITION, source=conjugation_source)
    g.react('click', 'Couple the 5′ azide reporter to the activated lectin',
            S.CHEMICAL_CONVERSION, ((x,R.TEMPLATE),(dna,R.STRUCTURAL),(coupling,R.CONDITION)),
            (out,), source=conjugation_source)
    x=clean('affinity',out,'Appropriatesugar–Sepharoseaffinitychromatography;removeunboundDNA/recoveractivelectinconjugates')
    x=clean('dialysis',x,'Dialyze the retained DNA-barcoded lectins with Tube-O-DIALYZER')
    x=clean('concentrate',x,'Concentrate retained dialyzed lectins by centrifugal filtration')
    g.declare_reviewed_scope((lectin.id, linker.id, activation.id, 'activate', 'quench_reagent',
                              'quench', 'desalt_selection', 'desalt',
                              dna.id, coupling.id, 'click', 'affinity_selection', 'affinity',
                              'dialysis_selection', 'dialysis', 'concentrate_selection',
                              'concentrate'), conjugation_source)
    cells=g.input('cells','Source cellsinsuspension;singlecellpreparationmodel',K.BIOLOGICAL,primary=True)
    stained=g.product('stained','Cellswithboundlectinconjugates plusunboundpanel/buffer',K.MOLECULAR,state=LectinReporter('conjugated').scene())
    stain_source = 'Published scGR-seq STAR Methods, PMC8349903 line 338'
    g.react('stain', 'Bind DNA-barcoded lectins to the cell surface', S.BINDING,
            ((cells,R.TEMPLATE),(x,R.STRUCTURAL)),(stained,), source=stain_source)
    g.declare_reviewed_scope((cells.id, 'stain'), stain_source)
    x=clean('cell_washes',stained,'Three1mLPBS/BSAwashes;retaincells')
    picker = g.input('single_cell_picker', 'TOPick I Live Cell Pick system', K.CONDITION,
                     source=stain_source)
    picked = g.product('picked_cell', 'One stained cell in a PCR tube', K.MOLECULAR, state=x.state)
    unpicked = g.product('stained_cells_outside_pick', 'Other stained cells outside the modeled tube',
                         K.MOLECULAR, state=x.state)
    g.react('pick', 'Allocate one live cell to a PCR tube', S.SAMPLING,
            ((x,R.TEMPLATE),(picker,R.CONDITION)), (picked, unpicked),
            changes_molecule=False, source=stain_source)
    g.mark_terminal(Terminal(unpicked.id, Disposition.UNRESOLVED, 'Other wells and residual stock are outside the selected tube.'))
    g.declare_reviewed_scope((picker.id, 'pick', 'cell_washes_selection', 'cell_washes'),
                             stain_source)
    x = picked
    x=op('uv',x,'365nm15W15minphotorelease;cellandDNA/remnantsremaincopresent','SourceUVcondition',state=LectinReporter('released').scene(),kind=S.CHEMICAL_CONVERSION)
    g.declare_reviewed_scope(('uv_reagent', 'uv'), stain_source)
    sup=g.product('barcode_supernatant','RecoveredreleasedDNA-barcodesupernatant;solublecarryoverpossible',K.MOLECULAR,state=LectinReporter('released').scene())
    pellet=g.product('cell_pellet','SamecellpelletretainedforRNA;lectin/linker/cellremnantsmayremain',K.MOLECULAR)
    spin=g.input('spin_condition','Sourcecentrifugation/supernatanttransfer;fullhandlingdetailsunreviewed',K.CONDITION)
    g.react('separate','Physicaltag-supernatant/cell-pelletseparationbeforeindependentlibraries',S.CLEANUP,((x,R.TEMPLATE),(spin,R.CONDITION)),(sup,pellet))
    f=g.input('i5','Publishedi5indexprimerfamily',K.OLIGO,state=index_primer('i5'))
    r=g.input('i7','Publishedi7indexprimerfamily',K.OLIGO,state=index_primer('i7'))
    enzyme=g.input('q5','NEBNextUltraIIQ5',K.CATALYST)
    reporter = Construct(sup.state.strands['reporter'].segs, name='Released rPVL reporter DNA')
    forward_nt, reverse_nt = 20, 19
    first_copy = PrimerExtension(
        reporter, r.state, reverse_nt,
        'The i7 primer can copy the released single-stranded reporter from its 3′ arm.')
    second_copy = PrimerExtension(
        first_copy.product(), f.state, forward_nt,
        'The first copy supplies the complementary 20-base i5 primer footprint.')
    g.annotate(DetailView(sup.id, 'INFERRED — i5 on the first PCR copy',
                          second_copy.statement, state=second_copy.rows()))
    geometry = StrandPCRGeometry(
        sup.state, (PCRStrandContact('reporter', r.id, r.state, reverse_nt),),
        'Published Table S15 i7 pairs to the released Table S1 reporter. The opposing '
        'i5 site is shown on a derived copy rather than on this incoming strand.',
    )
    indexed = second_copy.product('Representative indexed rPVL strand')
    product = Scene.duplex(list(indexed), label='INFERRED — indexed rPVL PCR daughter')
    product.note('top', 'Representative fully copied daughter. The original reporter end remnant stays on the original strand.')
    pcr=g.product('barcode_pcr','Indexed reporter products with reaction companions',
                  K.MOLECULAR,state=product, inferred=True)
    g.react('barcode_pcr_step','INFERRED — first copy and tag amplification in the same 20-cycle PCR',
            S.PCR,((sup,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(enzyme,R.CATALYST)),
            (pcr,),geometry=geometry)
    barcode_source = 'Published scGR-seq STAR Methods, PMC8349903 lines 338–340; Tables S1 and S15'
    g.declare_reviewed_scope(('spin_condition', 'separate', f.id, r.id, enzyme.id,
                              'barcode_pcr_step'), barcode_source)
    lib=clean('barcode_cleanup',pcr,'Source AMPure XP purification; ratio/historical vendor protocol unreviewed',
              state=pcr.state)
    g.declare_reviewed_scope(('barcode_cleanup_selection', 'barcode_cleanup'), barcode_source)
    qa,lib=analytical_allocation(g,'barcode_qa',lib,'MultiNA size and quantity assessment')
    multina_source = 'Published scGR-seq Methods, Single-cell lectin barcode sequencing, PMC8349903'
    multina = g.input('barcode_qa_device', 'Shimadzu MultiNA', K.CONDITION, source=multina_source)
    measurement = g.product('barcode_qa_measurement', 'Lectin barcode library size and quantity result',
                            K.CONDITION)
    spent = g.product('barcode_qa_spent', 'Separate MultiNA analytical material', K.QC)
    g.react('barcode_qa_measure', 'Measure lectin library size and quantity by MultiNA',
            S.GENERIC, ((qa, R.TEMPLATE), (multina, R.CONDITION)), (spent, measurement),
            changes_molecule=False, source=multina_source)
    g.mark_terminal(Terminal(spent.id, Disposition.QC, 'Assay chemistry and aliquot amount are unresolved.'))
    lib = library_loading(g, 'barcode', lib, '4 nM', quantification=measurement)
    g.declare_reviewed_scope((multina.id, 'barcode_qa_allocation', 'barcode_qa_measure',
                              'barcode_loading_allocation'), multina_source)
    miseq = g.input('barcode_miseq', 'Illumina MiSeq with v2 50-cycle reagent kit',
                    K.CONDITION, source=multina_source)
    barcode_acquisition = g.product('barcode_at_acquisition', 'Lectin barcode library at acquisition',
                                    K.LIBRARY, state=lib.state, source=multina_source)
    g.react('barcode_submit_library', 'Submit the selected lectin barcode library to MiSeq',
            S.GENERIC, ((lib, R.TEMPLATE), (miseq, R.CONDITION)), (barcode_acquisition,),
            changes_molecule=False, source=multina_source)
    g.declare_reviewed_scope((miseq.id, 'barcode_submit_library', barcode_acquisition.id),
                             multina_source)
    g.sequence(barcode_acquisition, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 26, 'Read 2': 26},
        limitation='The Methods report the MiSeq v2 50-cycle kit and paired 26-base reads. '
                   'Barcode analysis removes the first three bases before sequence matching. '
                   'The source does not assign that processing rule to a specific mate. '
                   'Exact index acquisition and primer geometry remain open.'))
    rna = ramda_library(g, pellet, clean)
    rna, concentration = rna_library_qc(g, rna)
    rna = library_loading(g, 'rna', rna, '10 nM', quantification=concentration)
    source = 'Published scGR-seq Methods, Single-cell RNA sequencing, PMC8349903 line 350'
    nova = g.input('rna_novaseq', 'Illumina NovaSeq 6000 S4', K.CONDITION, source=source)
    submitted = g.product('rna_at_acquisition', 'Selected RNA-derived library at acquisition',
                          K.LIBRARY, state=rna.state, source=source)
    g.react('rna_submit_library', 'Submit the selected RNA-derived library to NovaSeq',
            S.GENERIC, ((rna,R.TEMPLATE),(nova,R.CONDITION)), (submitted,),
            changes_molecule=False, source=source)
    g.declare_reviewed_scope((nova.id, 'rna_loading_allocation', 'rna_submit_library', submitted.id), source)
    g.sequence(submitted, SequencingPlan(
        library=g.materials['ramda_index_product'].chemical_state,
        primers=(sp.NEXTERA['R1'], sp.NEXTERA['R2']),
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 151, 'Read 2': 151},
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        deposited_reads=tuple(DepositedReadLayout(
            run, (('Read 1', 151), ('Read 2', 151)), 'https://www.ncbi.nlm.nih.gov/sra/' + run,
        ) for run in ('SRR11907647', 'SRR11907648')),
        limitation='The Methods report NovaSeq 6000 S4 paired-end 151. The matched iPS A03 '
                   'and A04 RamDA samples GSM4587397 and GSM4587398 each have fixed 151/151 stored '
                   'bases per spot. The Nextera XT ends and read primers are the standard kit '
                   'chemistry named by the RMD-101 manual (inferred); index members and index '
                   'acquisition are not reported.'))
    g = incomplete(g)
    g.cover_source_item(SourceCoverage('unassembled', 'modelled', 'ramda_index_product'))
    return g
def render_page():
    from protocol_views import SequencingReadout
    g = protocol_graph()
    complete = ' data-protocol-complete="true"' if g.publishable else ''
    lectin = g.sequencing['barcode_at_acquisition']
    rna = g.sequencing['rna_at_acquisition']
    windows = barcode_read_windows(g)
    rna_readout = SequencingReadout('rna_at_acquisition',
                                    caption='INFERRED — Nextera XT RNA-derived library and read primers')
    return '\n'.join((
        head(TITLE), '<main class="wrap"' + complete + '><h1>' + TITLE + '</h1>',
        '<p><a href="01_scgr.html">Research notes</a> · '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a></p>',
        info('Lectins carrying DNA tags bind cell-surface glycans. After a single cell is picked, '
             'UV light releases the tags into the supernatant, which is indexed by PCR and '
             'sequenced on MiSeq. The same cell pellet goes through RamDA-seq and a Nextera XT '
             'library for NovaSeq.'),
        info('INFERRED — the Methods hand the RNA branch to the GenNext RamDA-seq kit (RMD-101). '
             'Its November 2020 manual supplies the steps; the Nextera XT tagmentation and '
             'index primers are drawn as the standard kit chemistry.'),
        '<h2>Recovered lectin tags to the barcode library</h2>',
        info('The Results specify a photocleavable linker and the Methods abbreviate the '
             'reagent as DBCO-NHS. The released tag has an unresolved 5′ remnant.'),
        workflow_panel(workflow_from_protocol_graph(
            g, 'barcode_cleanup_kept', stop_steps={'separate'})),
        '<h2>Same-cell RNA to the Nextera XT library</h2>',
        workflow_panel(workflow_from_protocol_graph(
            g, 'ramda_library_cleanup_kept', stop_steps=frozenset({'separate'}))),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        info('Paired MiSeq reads identify the released lectin tags for glycan analysis. '
             'The cell identities originate in the barcode PCR indexing primers. '
             'Paired NovaSeq reads from the corresponding cell pellet supply transcript alignments.'),
        '<h3>Lectin-barcode library</h3>',
        panel(g.materials['barcode_at_acquisition'].state.rows(), cls='long',
              caption='INFERRED — representative indexed rPVL reporter library'),
        sp.read_spec_table((
            sp.read_spec('Read 1', lectin.read_lengths['Read 1'],
                         'Lectin barcode. On the candidate rPVL strand, the first three bases precede the tag.',
                         'extract'),
            sp.read_spec('Read 2', lectin.read_lengths['Read 2'],
                         'Opposing mate on the lectin-tag library. Its native processing is unassigned.',
                         'extract'),
        ), 'The Methods describe removing three bases before barcode matching. The '
           'published i5 and i7 primer families identify the cell well. Acquired index cycles remain open.'),
        '<h3>RNA library from the same cell</h3>',
        rna_readout.render_library(g),
        '</section>',
        '<details><summary>Read settings for the barcode library</summary>',
        info(lectin.limitation),
        info(f'Inferred rPVL example with compatible standard TruSeq contacts. Read 1 covers '
             f'the barcode at cycles {windows["Read 1"][0]}–{windows["Read 1"][1]}. Read 2 '
             f'covers its opposite strand at cycles {windows["Read 2"][0]}–{windows["Read 2"][1]}, '
             'where the cycle limit cuts the barcode window short.'),
        '</details>',
        '<details><summary>Full lectin-tag preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'barcode_at_acquisition')),
        '</details>',
        '<details><summary>Full RNA library preparation to NovaSeq</summary>',
        workflow_panel(workflow_from_protocol_graph(
            g, 'rna_at_acquisition', stop_steps=frozenset({'separate'}))),
        '</details>',
        '<details><summary>Historical references and local contact views</summary>',
        info(LIMIT), render_annotations(g, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '</main>',
    ))


def barcode_read_windows(graph):
    """Local TruSeq compatibility on the reconstructed reporter duplex."""
    daughter = graph.materials['barcode_pcr'].state.strands['top'].segs
    library = Construct(daughter, name='Conditional indexed rPVL library')
    lengths = graph.sequencing['barcode_at_acquisition'].read_lengths
    compatible = (sp.TRUSEQ['R1'], sp.TRUSEQ['R2'])
    return {
        hit.read: (hit.cycle_start, hit.cycle_end)
        for hit in sp.feature_spans(library, compatible, lengths)
        if hit.feature.role == 'feature_barcode'
    }


def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('ConjugatedDNAnolongerfree5azide',g.materials['conjugated'].state.lectin_reporter.stage,'conjugated')
    c('Releasedtagdoesnotclaimfresh5phosphate',g.materials['barcode_supernatant'].state.strands['reporter'].mod5,'photorelease remnant unassembled')
    c('TagPCRusesphysicallyrecoveredsupernatant',g.steps['barcode_pcr_step'].inputs[0].material,'barcode_supernatant')
    c('RNA continues from the cell pellet',g.steps['rna_prepare'].inputs[0].material,'cell_pellet')
    c('RNA qPCR allocation follows library purification',
      g.steps['rna_qa_allocation'].inputs[0].material, 'ramda_library_cleanup_kept')
    c('qPCR geometry retains the separate analytical aliquot state',
      g.steps['rna_qa'].geometry.template is g.materials['rna_qa_analytical'].state, True)
    c('Released DNA tags feed a PCR reaction',g.steps['barcode_pcr_step'].kind,S.PCR)
    c('Candidate TruSeq contacts expose the three-base prefix and opposing partial tag',
      barcode_read_windows(g), {'Read 1': (4, 25), 'Read 2': (6, 26)})
    daughter = g.materials['barcode_pcr'].state
    c('Purification, sizing allocation and loading retain the indexed tag duplex',
      all(g.materials[name].state is daughter for name in (
          'barcode_cleanup_kept', 'barcode_qa_production', 'barcode_loading', 'barcode_at_acquisition',
      )), True)
    c('Production RNA library is not the sample qPCR output',g.steps['rna_loading_allocation'].inputs[0].material,'rna_qa_production')
    c('MultiNA analytical material has QC fate',g.terminals['barcode_qa_spent'].disposition,Disposition.QC)
    c('DNA standards never join sample qPCR',any(p.material=='dna_standards' for p in g.steps['rna_qa'].inputs),False)
    c('PowerUp components originate from one actual stock',all(g.producer_of(x).id=='powerup_components' for x in ('powerup_enzyme','powerup_nts','powerup_buffer','powerup_dye')),True)
    c('Both source library stocks retained separately',all(g.terminals[x].disposition is Disposition.UNRESOLVED for x in ('barcode_stock','rna_stock')),True)
    c('Model publishable',g.publishable,True)
    c('RNA library carries Nextera XT s5 and s7 ends',[x.name for x in g.materials['ramda_index_product'].chemical_state][::len(list(g.materials['ramda_index_product'].chemical_state))-1],['forward: P5',"reverse copy: P7'"])
    folder=sources_root()/Path(__file__).resolve().parents[1].name
    table=folder/'j.isci.2021.102882_supp_mmc2_TableS1.xlsx.txt'
    if table.exists():c('OriginalwholeDNAandlectinidentity',WHOLE_TAG+'\t'+LECTIN_ID in table.read_text(),True)
    else:c.skip('TableS1transcription','Externaloriginalabsent')
    table=folder/'j.isci.2021.102882_supp_mmc2_TableS15.xlsx.txt'
    if table.exists():
        text=table.read_text().replace('X','N');c('Bothoriginalindexprimerfamilies',all(x.top() in text for x in (index_primer('i5'),index_primer('i7'))),True)
    else:c.skip('TableS15transcription','Externaloriginalabsent')
    c.report()
