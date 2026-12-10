from pathlib import Path
import sys
import xml.etree.ElementTree as ET
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            SourceItem, SequencingPlan, DepositedReadLayout, Terminal, Disposition, DetailView, Highlight, AnnotationSlot)
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from page import head,info
import seqprimers as sp
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from rt import SMART_HANDLE
from protocol_views import deposited_read_layouts, render_annotations
PAGE_FILE='chem.html'

def operations(g):
    def op(key,x,label,reagent=None,state=None,kind=S.MAGIC,*,additional=(),output_kind=K.MOLECULAR):
        inputs=[(x,R.TEMPLATE)]
        if reagent:
            z=g.input(key+'_reagent',reagent,K.MOLECULAR);inputs.append((z,R.STRUCTURAL))
        inputs.extend(additional)
        kw={}
        if kind is S.MAGIC:kw['reason']='Actual source operation; full molecular inputs/products, geometry and recovery unassembled.'
        if kind is S.GENERIC:kw['changes_molecule']=False
        if kind is S.CROSS_LINKING:
            condition=g.input(key+'_conditions',label+'; source exposure, not an extra chemical dose',K.CONDITION);inputs.append((condition,R.CONDITION))
        y=g.product(key+'_product',label+'; preparation includes unremoved reaction components',output_kind,state=state)
        g.react(key,label,kind,inputs,(y,),**kw);return y
    def clean(key, x, label, *, kept_label=None, source=None, extra=()):
        selection = g.input(key + '_selection', label, K.SELECTION, source=source)
        retained = g.product(key + '_kept', kept_label or 'Physically retained source fraction: ' + label,
                             K.MOLECULAR, state=x.state, source=source)
        removed = g.product(key + '_removed', 'Physically removed fractions: ' + label, K.WASTE,
                            source=source)
        g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (selection, R.SELECTION), *extra),
                (retained, removed), source=source)
        g.discard(removed, 'Source physical workup only; no perfect specificity or purity assertion.')
        return retained
    return op,clean

def end(g, library, limitation, read_uses, deposit):
    g.sequence(library, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
                                       limitation=limitation, read_uses=read_uses,
                                       deposited_reads=(deposit,)))
def incomplete(g):
    # Literal reviewed source scope; unread Visium capture/library internals
    # and whole products are not covered by iterating over constructed nodes.
    g.declare_reviewed_scope(('section','antibodies','antibody_buffer_exchange_selection','antibody_buffer_exchange','fix_reagent','fix_conditions','fix','fixation_rinse_selection','fixation_rinse','block_reagent','block','saponin_reagent','saponin','polyt_block','stain','stain_wash_selection','stain_wash','stain_ssc_rinse_selection','stain_ssc_rinse','image','permeabilize_reagent','permeabilize_time','permeabilize','permeabilization_wash_selection','permeabilization_wash','additive','second_strand','qpcr_allocation','qpcr_reagent','qpcr','amplification_additive','cdna_amp_mix','cdna_primer_stock','cdna_primer_roles','amplify','size_reagent','size_separate','adt_cleanup1_selection','adt_cleanup1','adt_cleanup2_selection','adt_cleanup2','adt_pre_pcr_elution_selection','adt_pre_pcr_elution','si_pcr','rpi','adt_pcr','adt_final_selection','adt_final','adt_elution_selection','adt_elution','allocate_adt_qc','adt_sequencing_library'),SOURCE)
    g.add_source_item(SourceItem('unassembled','Unreviewed linked originals and full molecular geometry',LIMIT));return g

from dataclasses import dataclass
import illumina as il
TITLE='SPOTS — spatial RNA and antibody-derived tags (>20-antibody buffer-exchange route)'
SOURCE='Published SI MOESM1 Library Preparation Workflow pp.14–21 and MOESM3 antibody table; accepted PMC10272089 Methods separately qualified'
LIMIT='Private source-limited operational model. Published SI is primary here; accepted manuscript differs in additive-primer volumes and is not merged. Inferred GEX finishing follows the Rev B Visium guide. Exact study revision, whole capture/tag polymers and product/read geometry remain unresolved.'
@dataclass(frozen=True)
class PhysicalOligo:
    bases:str
    notation:str
    modifications:tuple
    terminal3:str=''
    def scene(self):
        sc=Scene();sc.strand('oligo',[Segment(self.notation,self.bases)],label=self.notation,mod3=self.terminal3)
        sc.note('oligo','Physical source oligo: '+self.notation+'; '+', '.join(self.modifications))
        sc.source_oligo=self;return sc
BLOCK=PhysicalOligo('T'*25,'T23*T*T*/3InvdT/',('terminal phosphorothioate linkages as printed','3-prime inverted dT'),'inverted dT (blocked)')
ADDITIVE=PhysicalOligo('CCTTGGCACCCGAGAATTCCA','CCTTGGCACCCGAGAATT*C*C*A',('three printed phosphorothioate linkages',))
CD4_HANDLE = "CCTTGGCACCCGAGAATTCCA"  # BioLegend 100569, product bulletin rev. 2018-07-13
CD4_BARCODE = "AACAAGACCCTTGAG"
CD4_FEATURE = feature("spots.cd4", "feature_barcode", "fixed")
RPI_INDEX_EXAMPLE = "AAGATTAC"
RPI_ARM = "GTGACTGGAGTT" + ADDITIVE.bases
SI_PCR = il.P5 + 'TCTTTCCCTACACGACGCTC'
GEX_DEPOSIT = DepositedReadLayout(
    'SRR18292191', (('Read 1', 28), ('Read 2', 90)),
    'https://www.ncbi.nlm.nih.gov/sra/SRR18292191')
ADT_DEPOSIT = DepositedReadLayout(
    'SRR18292175', (('Read 1', 28), ('Read 2', 90)),
    'https://www.ncbi.nlm.nih.gov/sra/SRR18292175')


def rpi_example():
    return Construct([
        Segment("P7", il.P7),
        Segment("Example sample index", RPI_INDEX_EXAMPLE,
                feature=feature("spots.sample", "sample_index", "fixed")),
        Segment("Source RPI arm", RPI_ARM),
    ], name="RPI_B1")


def blocker_contact():
    """Local pairing for the study's blocker on a representative TotalSeq-A capture tract."""
    scene = Scene()
    tag_parts = [
        Segment("TotalSeq-A family PCR handle", ADDITIVE.bases, inferred=True),
        Segment("CD4 barcode", CD4_BARCODE, feature=CD4_FEATURE),
        Segment("Tag boundary", "[boundary]", placeholder=True, inferred=True),
        Segment("Local poly(A) contact", "A" * len(BLOCK.bases), inferred=True),
    ]
    scene.strand("tag", tag_parts, label="Partial TotalSeq-A reference")
    scene.anneal("blocker", [Segment("dT25 blocker", BLOCK.bases)], to="tag",
                 pair=("dT25 blocker", "Local poly(A) contact"),
                 label="Published blocker", mod3=BLOCK.terminal3)
    scene.note("blocker", "Representative pairing window. The physical blocking oligo retains its "
               "three reported phosphorothioates and terminal inverted dT.")
    return scene


def cd4_reference_strand():
    """Regional CD4 continuation with an uncertain Visium-side assembly."""
    handle = il.TRUSEQ_READ1[-22:]
    return Construct([
        Segment('Visium Rev B capture handle', handle, inferred=True),
        Segment('Spatial barcode', 'N' * 16, placeholder=True, inferred=True,
                feature=feature('spots.visium.spot', 'spatial_barcode', 'whitelist',
                                whitelist='10x-visium-spot-barcode-set')),
        Segment('Capture UMI', 'N' * 12, placeholder=True, inferred=True,
                feature=feature('spots.visium.umi', 'umi', 'random')),
        Segment('Unknown tag-capture junction', 'X' * 12, placeholder=True, inferred=True),
        Segment('CD4 barcode complement', revcomp(CD4_BARCODE), feature=CD4_FEATURE, inferred=True),
        Segment('Copied TotalSeq-A handle', revcomp(CD4_HANDLE), inferred=True),
    ], name='Conditional CD4 tag cDNA')

def adt_indexed_reference(first_copy):
    """Continue the selected RPI_B1 daughter with the opposing SI-PCR primer."""
    si = PrimerExtension(first_copy,
                         Construct([Segment('SI-PCR primer', SI_PCR, inferred=True)]),
                         len('CTACACGACGCTC'),
                         'The SI-PCR 3′ tract pairs to the copied Rev B capture handle.')
    return Scene.duplex(si.product('Conditional indexed ADT strand').segments,
                        label='INFERRED — conditional indexed CD4 ADT duplex')


def tag_inventory():
    sc=Scene();sc.strand('tag',[Segment('CD4 antibody identity example',CD4_BARCODE,feature=CD4_FEATURE)]);sc.note('tag','Published MOESM3 CD4 RM4-5 identity only; whole antibody-conjugated oligo and conjugation geometry unassembled.');return sc

def adt_precursor():
    """Conditional, source-defined order of the amplified ADT reporter regions."""
    parts = [
        Segment("Read 1 side", "N", placeholder=True, inferred=True),
        Segment("spatial barcode", "N", placeholder=True, inferred=True,
                feature=feature("spots.spatial", "spatial_barcode", "unknown")),
        Segment("UMI", "N", placeholder=True, inferred=True,
                feature=feature("spots.umi", "umi", "random")),
        Segment("poly(A)–poly(T) tract", "N", placeholder=True, inferred=True),
        Segment("antibody barcode", "N", placeholder=True, inferred=True,
                feature=feature("spots.antibody", "feature_barcode", "unknown")),
        Segment("distal antibody-tag handle", "N", placeholder=True, inferred=True),
    ]
    state = Scene.duplex(parts, label="INFERRED — ADT library precursor classes")
    state.strand('regional CD4 daughter', cd4_reference_strand().segments,
                 label='INFERRED — selected CD4 copy reaching the TotalSeq-A handle')
    state.note('regional CD4 daughter', 'MOESM3 identifies BioLegend 100569. The manufacturer '
               'names its handle and barcode; the native capture junction and kit lot remain open.')
    return state


def add_gex_interval(scene):
    insert = Segment('Selected GEX duplex interior', 'XXXX...XXXX', placeholder=True)
    scene.strand('gex', [insert], label='RNA-derived cDNA duplex interval')
    scene.anneal('gex complement', [insert], to='gex', pair=(insert.name, insert.name),
                 label='Complementary cDNA strand')
    scene.note('gex', 'The cDNA handles, exact ends and full population composition remain open.')
    return scene


def gex_library(g, gene_beads, clean):
    """Continue the retained bead fraction through the delegated Visium route."""
    guide = 'Published SPOTS workflow; CG000239 Rev B, §§4.3–5.7 comparator'
    cdna = clean('gex_cdna_elute', gene_beads,
                 'INFERRED — wash the retained GEX beads and transfer the cDNA eluate', source=guide)
    qc = g.product('gex_cdna_qc', 'cDNA quantification aliquot', K.QC,
                   state=cdna.state, inferred=True)
    allocated = g.product('gex_cdna_input', 'Selected cDNA for library construction',
                          K.MOLECULAR, state=cdna.state, inferred=True)
    stock = g.product('gex_cdna_remainder', 'Untransferred recovered cDNA', K.MOLECULAR,
                      state=cdna.state)
    g.react('gex_cdna_allocate', 'INFERRED — allocate cDNA for QC and library construction',
            S.SPLIT, ((cdna, R.TEMPLATE),), (qc, allocated, stock), source=guide)
    g.mark_terminal(Terminal(qc.id, Disposition.QC, 'The guide uses cDNA QC before library preparation.'))
    g.mark_terminal(Terminal(stock.id, Disposition.UNRESOLVED,
                             'Amount and later fate of untransferred study cDNA unresolved.'))

    mix = g.input('gex_fragment_mix', 'Visium fragmentation and end-preparation enzyme mix',
                  K.CATALYST, inferred=True, source=guide)
    interval = Segment('Selected GEX cDNA interval', 'NNNNNNNN', placeholder=True,
                       inferred=True, note='Unknown insert sequence and length')
    tailed = dA_tailed_scene(EndPreparedDuplex(Construct([interval]),
                                               five_prime_phosphates=(None, None), overhang_inferred=True),
                             label='Selected cDNA fragment with opposing 3′ dA overhangs')
    prepared = g.product('gex_end_prepared', 'Fragmented cDNA and end-preparation companions',
                         K.MOLECULAR, state=tailed, inferred=True)
    g.react('gex_fragment_end_prep', 'INFERRED — fragment, repair and dA-tail cDNA in the same mix',
            S.END_REPAIR, ((allocated, R.TEMPLATE), (mix, R.CATALYST)), (prepared,), source=guide)
    small_fraction = clean('gex_fragment_large', prepared,
                           'INFERRED — remove the first bead fraction and transfer the supernatant',
                           kept_label='Supernatant after first size cut', source=guide)
    selected = clean('gex_fragment_small', small_fraction,
                     'INFERRED — bind selected cDNA from that supernatant, wash and elute', source=guide)

    adapter_stock = Scene()
    adapter_stock.strand('Visium adapter stock',
                         [Segment('Unassigned contemporaneous adapter oligos',
                                  '[ordered strands and termini unassigned]', placeholder=True)])
    adapter = g.input('gex_adapter', 'Visium Adapter Oligos 2000094 comparator',
                      K.ADAPTER, state=adapter_stock, inferred=True, source=guide)
    ligase = g.input('gex_ligase', 'Visium DNA ligase and buffer comparator', K.CATALYST,
                     inferred=True, source=guide)
    left_arm = Segment('Unassigned left adapter-derived region', 'XXXX',
                       placeholder=True, inferred=True)
    right_arm = Segment('Unassigned right adapter-derived region', 'XXXX',
                        placeholder=True, inferred=True)
    selected_interval = selected.state.strands['top'].segs[0]
    ligated_view = Scene.duplex(
        [left_arm, selected_interval, right_arm],
        unpaired=(left_arm.name + "'", right_arm.name + "'"),
        label='INFERRED — retained cDNA interval and unassigned adapter-derived regions',
    )
    ligated_view.note('top', 'The native adapter bodies and sealed junctions remain unassigned.')
    ligated = g.product('gex_ligation_product', 'Adapter ligation mixture, junction unassigned',
                        K.MOLECULAR, state=ligated_view, inferred=True)
    g.react('gex_ligation', 'INFERRED — ligate adapters to the prepared cDNA', S.LIGATION,
            ((selected, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)),
            (ligated,), geometry=AdapterLigationGeometry.unavailable(
                'The reference kit supports a dA-tailed cDNA substrate. The actual study '
                'adapter ends and junctions remain unresolved.', selected.state, adapter.state), source=guide)
    eluate = clean('gex_ligation_cleanup', ligated,
                   'INFERRED — recover the ligated cDNA by SPRI cleanup', source=guide)

    primers = g.input('gex_index_stock', 'Selected Visium sample index primer mix', K.MOLECULAR,
                      inferred=True, source=guide)
    forward = g.product('gex_index_forward', 'Forward index primer component', K.OLIGO)
    reverse = g.product('gex_index_reverse', 'Reverse index primer component', K.OLIGO)
    g.react('gex_index_components', 'Identify the two primer roles in the selected mix',
            S.GENERIC, ((primers, R.TEMPLATE),), (forward, reverse), changes_molecule=False)
    amp = g.input('gex_index_mix', 'Visium amplification mix from the reference procedure',
                  K.CATALYST, inferred=True, source=guide)
    amplified_region = Scene.duplex([
        Segment('GEX PCR copy with unassigned native junctions and index arms',
                'XXXXXXXX', placeholder=True),
    ], label='Selected duplex within the indexed GEX preparation')
    amplified = g.product('gex_index_product', 'Amplified GEX library and reaction companions',
                          K.MOLECULAR, state=amplified_region, inferred=True)
    g.react('gex_index_pcr', 'INFERRED — amplify and index the recovered GEX products', S.PCR,
            ((eluate, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (amp, R.CATALYST)), (amplified,),
            geometry=PCRGeometry.unavailable(
                eluate.state, reason='The study-specific index primer orders, occupied '
                                     'sites and assembled amplicon remain unresolved.'),
            source=guide)
    small_library = clean('gex_library_large', amplified,
                          'INFERRED — remove the first post-PCR bead fraction and transfer its supernatant',
                          kept_label='Supernatant from the first library size cut', source=guide)
    purified = clean('gex_library_small', small_library,
                     'INFERRED — recover the selected library from the second bead fraction', source=guide)
    library_qc = g.product('gex_library_qc', 'GEX library quality assessment aliquot', K.QC,
                           state=purified.state, inferred=True)
    library = g.product('gene_library_product', 'Recovered GEX library for sequencing',
                        K.LIBRARY, state=purified.state, inferred=True)
    g.react('gex_library_allocate', 'INFERRED — allocate GEX library for QC and sequencing',
            S.SPLIT, ((purified, R.TEMPLATE),), (library_qc, library), source=guide)
    g.mark_terminal(Terminal(library_qc.id, Disposition.QC,
                             'Guide recommends library quality assessment after construction.'))
    g.declare_reviewed_scope((
        'gex_cdna_elute_selection', 'gex_cdna_elute', 'gex_cdna_allocate',
        'gex_fragment_mix', 'gex_fragment_end_prep', 'gex_fragment_large_selection',
        'gex_fragment_large', 'gex_fragment_small_selection', 'gex_fragment_small',
        'gex_adapter', 'gex_ligase', 'gex_ligation', 'gex_ligation_cleanup_selection',
        'gex_ligation_cleanup', 'gex_index_stock', 'gex_index_components', 'gex_index_mix',
        'gex_index_pcr', 'gex_library_large_selection', 'gex_library_large',
        'gex_library_small_selection', 'gex_library_small', 'gex_library_allocate',
        'gene_library_product'), guide)
    return library

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE);op,clean=operations(g)
    tissue=g.input('section','10um frozen OCT tissue on Visium spatial capture slide',K.BIOLOGICAL,primary=True)
    antibodies=g.input('antibodies','TotalSeq-A antibody panel; source CD4 identity example',K.MOLECULAR,state=tag_inventory())
    antibodies=clean('antibody_buffer_exchange',antibodies,'Optional source >20-antibody pool 50kDa ultrafiltration/3xSSC wash; recover retentate')
    x=op('fix',tissue,'Fix in 1% formaldehyde for 10 min','Formaldehyde in PBS',kind=S.CROSS_LINKING)
    x = clean('fixation_rinse', x, 'Rinse fixed slide with five dips in 3× SSC')
    x=op('block',x,'Source Fc/RVC blocking15min4C','Actual source blocking mixture; molecular constituents not assigned here',kind=S.BINDING)
    x=op('saponin',x,'Saponin pre-permeabilization10min4C','Source saponin mixture',kind=S.GENERIC)
    block=g.input('polyt_block','Published protected dT25 blocker',K.OLIGO,state=BLOCK.scene())
    stained=g.product('stained','Antibody-bound tissue plus unbound panel/blocker',K.MOLECULAR)
    g.react('stain','Antibody staining90min4C;polyT blocker limits ADT capture during staining',S.BINDING,((x,R.TEMPLATE),(antibodies,R.STRUCTURAL),(block,R.STRUCTURAL)),(stained,))
    x = clean('stain_wash', stained, 'Wash the stained wells four times in Wash Buffer')
    x = clean('stain_ssc_rinse', x, 'Remove the slide from the holder and rinse with 20 dips in 3× SSC')
    x = op('image', x, 'Image the stained slide and its fiducial frame', kind=S.GENERIC)
    imaging_source = 'Published SPOTS MOESM1 Library Preparation Workflow, Tissue staining and imaging'
    x = clean('after_image_rinse', x, 'Remount the slide and rinse each well with 1× SSC',
              kept_label='Imaged slide kept wet before permeabilization', source=imaging_source)
    g.declare_reviewed_scope(('after_image_rinse_selection', 'after_image_rinse'), imaging_source)
    g.annotate(Highlight('after_image_rinse', 'Coverslip handling when used during imaging',
                          'The supplement calls for detaching the optional coverslip by gravity '
                          'in 1× SSC before remounting. The post-imaging well rinse applies to the '
                          'retained slide. Keep it wet before permeabilization.'))
    perm_time = g.input('permeabilize_time', 'Incubation time selected by tissue optimization',
                       K.CONDITION)
    x = op('permeabilize', x, 'Permeabilize tissue on the slide with the enzyme mixture',
           '70 µL tissue removal enzyme, SDS and SSC mixture per well',
           kind=S.PERMEABILIZATION, additional=((perm_time, R.CONDITION),))
    x = clean('permeabilization_wash', x, 'Remove permeabilization mixture and wash each '
              'well three times with 150 µL of 0.1× SSC',
              kept_label='Slide-associated material after permeabilization and washing')
    capture_scope = ('Published SPOTS MOESM1 Library Preparation Workflow, Reverse Transcription '
                     'handoff; CG000239 Rev B §2.2 and Appendix p. 75 as comparator')
    capture_primer = [
        Segment('Partial TruSeq Read 1 handle', il.TRUSEQ_READ1[-22:], inferred=True),
        Segment('Spot barcode', 'N' * 16, placeholder=True, inferred=True,
                feature=feature('spots.visium.spot', 'spatial_barcode', 'whitelist',
                                whitelist='10x-visium-spot-barcode-set')),
        Segment('Capture UMI', 'N' * 12, placeholder=True, inferred=True,
                feature=feature('spots.visium.umi', 'umi', 'random')),
        Segment('Capture poly(dT)', 'T' * 30, inferred=True),
        Segment('Anchoring VN', 'VN', placeholder=True, inferred=True),
    ]
    slide_view = Scene()
    slide_view.strand('capture', capture_primer,
                      label='INFERRED — Rev B slide primer, tethered at its 5′ end')
    slide = g.input('visium_capture_primer', 'Comparator slide-bound capture primer',
                    K.OLIGO, state=slide_view, inferred=True, source=capture_scope)
    tso = g.input('visium_tso', 'Comparator template-switch oligo',
                  K.OLIGO, state=Construct([Segment('TSO DNA', SMART_HANDLE + 'ACAT', inferred=True),
                                           Segment('TSO RNA', 'GGG', inferred=True,
                                                   note='Three terminal riboguanosines')]),
                  inferred=True, source=capture_scope)
    enzyme = g.input('visium_rt_enzyme', 'Comparator reverse transcriptase',
                     K.CATALYST, inferred=True, source=capture_scope)
    rt_buffer = g.input('visium_rt_buffer', 'Comparator RT reagent and conditions',
                        K.CONDITION, inferred=True, source=capture_scope)
    reference_cdna = Construct([
        *capture_primer,
        Segment('Transcript cDNA', 'X' * 24, placeholder=True, inferred=True),
        Segment('Copied template-switch region',
                revcomp(SMART_HANDLE + 'ACAT' + 'GGG'), inferred=True),
    ])
    cdna_view = Scene()
    cdna_view.strand('cdna', list(reference_cdna),
                     label='INFERRED — Rev B GEX first strand on the slide')
    cdna_view.note('cdna', 'Representative GEX product. ADT product and study-specific assignments remain open.')
    cdna = g.product('capture_rt_product', 'On-slide first-strand preparation from RNA and antibody tags',
                     K.MOLECULAR, state=cdna_view, inferred=True, source=capture_scope)
    g.react('capture_rt', 'INFERRED — reverse transcribe slide-captured templates',
            S.REVERSE_TRANSCRIPTION, ((x, R.TEMPLATE), (slide, R.STRUCTURAL),
                                      (tso, R.STRUCTURAL), (enzyme, R.CATALYST),
                                      (rt_buffer, R.CONDITION)), (cdna,), source=capture_scope)
    g.declare_reviewed_scope(('visium_capture_primer', 'visium_tso', 'visium_rt_enzyme',
                              'visium_rt_buffer', 'capture_rt'), capture_scope)
    x = cdna
    add=g.input('additive','Published SI: 2 µL of 100 µM FB additive primer in 77 µL total',K.OLIGO,state=ADDITIVE.scene())
    guide_scope = ('SPOTS published Supplementary Methods; CG000239 Rev B §§3.1–3.2 '
                   'and Appendix p. 75 comparator')
    enzyme = g.input('visium_second_strand_enzyme', 'Visium second-strand enzyme stock',
                     K.CATALYST)
    second_strand_primer = Construct([
        Segment('Second Strand Primer PN 2000217', SMART_HANDLE[:22], inferred=True)
    ])
    primer = g.input('visium_second_strand_primer', 'Visium Second Strand Primer PN 2000217',
                     K.OLIGO, state=second_strand_primer, inferred=True, source=guide_scope)
    second_strand_contact = PrimerExtension(
        reference_cdna, second_strand_primer, len(second_strand_primer),
        'The full Rev B primer pairs to the copied template-switch interval. The study reaction '
        'also receives the reported FB primer; its actual occupied ADT sites remain open.')
    conditions = g.input('visium_second_strand_conditions', 'Visium second-strand reagent and buffer',
                         K.CONDITION)
    y = g.product('second_strand_product', 'On-slide second-strand products from RNA and ADT inputs',
                  K.MOLECULAR, state=Scene.duplex(list(reference_cdna)),
                  inferred=True, source=guide_scope)
    g.react('second_strand', 'INFERRED — synthesize the second strand on the slide with supplemental FB primer',
            S.EXTENSION, ((x, R.TEMPLATE), (enzyme, R.CATALYST), (primer, R.STRUCTURAL),
                          (add, R.STRUCTURAL), (conditions, R.CONDITION)),
            (y,), source=guide_scope)
    g.annotate(DetailView('second_strand', 'INFERRED — Rev B second-strand primer contact',
                          second_strand_contact.statement, state=second_strand_contact.rows()))
    adt_template = Construct([
        Segment('Copied mouse CD4 barcode', revcomp(CD4_BARCODE), feature=CD4_FEATURE, inferred=True),
        Segment('Copied TotalSeq-A handle', revcomp(CD4_HANDLE), inferred=True),
    ], name='Conditional CD4 first-strand contact')
    fb_contact = PrimerExtension(
        adt_template, Construct([Segment('FB additive primer', ADDITIVE.bases)]),
        len(ADDITIVE.bases),
        'The FB 3′ end faces the copied CD4 barcode on this conditional strand. '
        'The occupied site in study material and the remaining strand are unassigned.')
    g.annotate(DetailView('second_strand', 'INFERRED — FB contact on a TotalSeq-A-derived first strand',
                          fb_contact.statement, state=fb_contact.rows()))
    denaturation = g.input('visium_cdna_release_conditions',
                           'Comparator denaturation and collection into neutralizing buffer',
                           K.CONDITION)
    release_view = Scene()
    release_view.strand('released cDNA', list(reference_cdna),
                        label='INFERRED — representative strand after comparator release')
    released = g.product('released_cdna', 'Transferred cDNA from the slide',
                         K.MOLECULAR, state=release_view, inferred=True)
    slide_residue = g.product('cdna_slide_remainder', 'Slide and untransferred material',
                              K.MOLECULAR)
    g.react('release_cdna', 'INFERRED — denature and transfer cDNA off the slide',
            S.EXTRACTION, ((y, R.TEMPLATE), (denaturation, R.CONDITION)),
            (released, slide_residue), source=guide_scope)
    g.mark_terminal(Terminal(slide_residue.id, Disposition.UNRESOLVED,
                             'Exact study workup and residual species remain unresolved.'))
    g.declare_reviewed_scope(('visium_second_strand_primer', 'visium_second_strand_enzyme',
                              'visium_second_strand_conditions', 'visium_cdna_release_conditions',
                              'release_cdna'), guide_scope)
    q=g.product('qpcr_aliquot','Source qPCR aliquot; volume unassembled',K.MOLECULAR,
                state=released.state, inferred=True)
    remaining=g.product('remaining_cdna','Remaining cDNA preparation for amplification',K.MOLECULAR,
                        state=released.state, inferred=True)
    g.react('qpcr_allocation','Allocate source qPCR material;not all cDNA consumed in cycle determination',S.SPLIT,((released,R.TEMPLATE),),(q,remaining))
    qpcr_source = ('SPOTS Supplementary Methods cDNA amplification; '
                   'CG000239 Rev A pp. 11, 48 and 75, conditional Visium reference')
    qpcr_mix = g.input('qpcr_reagent', 'Comparator KAPA SYBR FAST qPCR Master Mix KK4600',
                       K.CATALYST, inferred=True, source=qpcr_source)
    qpcr_primers = g.input('qpcr_primer_stock', 'Analytical Visium cDNA Primers PN 2000089',
                           K.MOLECULAR, source=qpcr_source)
    analytical_f = PCRPrimer('Visium cDNA forward primer', il.TRUSEQ_READ1[-22:])
    analytical_r = PCRPrimer('Visium cDNA reverse primer', SMART_HANDLE[:22])
    qpcr_forward = g.product('qpcr_forward', analytical_f.name, K.OLIGO, inferred=True,
                             state=Construct([Segment(analytical_f.name, analytical_f.sequence,
                                                      inferred=True)]), source=qpcr_source)
    qpcr_reverse = g.product('qpcr_reverse', analytical_r.name, K.OLIGO, inferred=True,
                             state=Construct([Segment(analytical_r.name, analytical_r.sequence,
                                                      inferred=True)]), source=qpcr_source)
    g.react('qpcr_primer_roles', 'Identify the two roles in the analytical primer mix',
            S.GENERIC, ((qpcr_primers,R.TEMPLATE),), (qpcr_forward,qpcr_reverse),
            changes_molecule=False, source=qpcr_source)
    qpcr_template = q.state
    analytical_products = g.product('qpcr_products', 'Cycle calibration PCR products', K.MOLECULAR)
    g.react('qpcr', 'INFERRED — amplify the analytical aliquot to calibrate cycles', S.PCR,
            ((q,R.TEMPLATE),(qpcr_forward,R.STRUCTURAL),(qpcr_reverse,R.STRUCTURAL),
             (qpcr_mix,R.CATALYST)), (analytical_products,),
            geometry=PCRGeometry.unavailable(
                qpcr_template, reason='The guide pair fits the selected GEX reference. '
                                      'Actual released analytical GEX and ADT contacts remain open.'),
            source=qpcr_source)
    contacts = PCRGeometry.exact(
        reference_cdna, analytical_f, analytical_r,
        statement='Both PN 2000089 primers can bind an intact duplex carrying the '
                  'comparator capture and template-switch arms.')
    g.annotate(DetailView('qpcr', 'INFERRED — analytical primers on a Visium GEX duplex',
                          contacts.statement, state=contacts.rows()))
    measured = g.product('qpcr_product', 'Measured qPCR result', K.QC)
    cycle_count = g.product('amplification_cycles', 'Production cycle count chosen by the qPCR assay',
                            K.CONDITION)
    g.react('measure_qpcr', 'Measure qPCR and select the production cycle count',
            S.GENERIC, ((analytical_products,R.TEMPLATE),), (measured,cycle_count),
            changes_molecule=False, source=qpcr_source)
    g.mark_terminal(Terminal(measured.id,Disposition.QC,'Analytical qPCR contribution; not the library substrate.'))
    g.declare_reviewed_scope(('qpcr_primer_stock','qpcr_primer_roles','measure_qpcr'), qpcr_source)
    x=remaining
    amp_add=g.input('amplification_additive','Actual fresh source1uL0.2uM FB additive for cDNA amplification, distinct from second-strand dose',K.OLIGO,state=ADDITIVE.scene())
    amp_mix = g.input('cdna_amp_mix', '51 µL Visium Amp Mix (2000047)', K.MOLECULAR)
    enzyme = g.product('cdna_amp_enzyme', 'Polymerase activity from the cDNA Amp Mix', K.CATALYST)
    nucleotide_mix = g.product('cdna_amp_nucleotides', 'Nucleotide contribution from the cDNA Amp Mix',
                               K.MOLECULAR)
    buffer = g.product('cdna_amp_buffer', 'Conditions supplied by the cDNA Amp Mix', K.CONDITION)
    g.react('cdna_amp_mix_inventory', 'Identify co-present contributions of the cDNA Amp Mix',
            S.GENERIC, ((amp_mix, R.TEMPLATE),), (enzyme, nucleotide_mix, buffer),
            changes_molecule=False, source=SOURCE)
    g.declare_reviewed_scope(('cdna_amp_mix_inventory',), SOURCE)
    primer_stock = g.input('cdna_primer_stock', '15 µL Visium cDNA Primers (2000089)',
                           K.MOLECULAR)
    forward = g.product('cdna_forward', 'Forward role of the supplied cDNA primer stock', K.OLIGO)
    reverse = g.product('cdna_reverse', 'Reverse role of the supplied cDNA primer stock', K.OLIGO)
    g.react('cdna_primer_roles', 'Identify the primer roles from one Visium stock',
            S.GENERIC, ((primer_stock, R.TEMPLATE),), (forward, reverse), changes_molecule=False)
    amplified = g.product('amplify_out', 'Amplified cDNA and antibody-tag products before size separation',
                          K.MOLECULAR, state=add_gex_interval(adt_precursor()))
    g.react('amplify', 'Amplify the retained cDNA with Visium primers and fresh FB additive',
            S.PCR, ((x, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                    (amp_add, R.STRUCTURAL), (enzyme, R.CATALYST),
                    (nucleotide_mix, R.NUCLEOTIDES), (buffer, R.CONDITION),
                    (cycle_count, R.CONDITION)), (amplified,),
            geometry=PCRGeometry.unavailable(
                x.state, reason='The defining supplement names the Visium primer stock and FB additive. '
                                'The native capture polymers and occupied primer sites remain unresolved.'))
    g.annotate(DetailView(
        'amplify', 'INFERRED — cDNA primer contacts from the named Visium stock',
        'The production method names PN 2000089. The analytical Visium guide uses this primer formulation '
        'for its comparator reaction as well. The contact drawing tests that formulation on the '
        'selected GEX comparator only. The mixed native cDNA and ADT precursor remains unresolved.',
        contacts.rows()))
    x = amplified
    separation_source = 'Published SPOTS Supplementary Note 2, cDNA and Antibody-product Size selection'
    sel=g.input('size_reagent','60 µL SPRI reagent for the 0.6× cut',K.SELECTION,source=separation_source)
    mixed = g.product('mixed_cdna_size_cut','Mixed libraries with the 0.6× bead-binding reaction',
                      K.MOLECULAR,state=x.state)
    g.react('bind_spots_cdna','Incubate the amplified dual-library reaction with SPRI beads',
            S.BINDING,((x,R.TEMPLATE),(sel,R.SELECTION)),(mixed,),source=separation_source)
    magnet = g.input('size_separation_magnet','High-position magnet',K.SELECTION,source=separation_source)
    gene=g.product('gene_beads','Bead fraction enriched for >300bp RNA-derived cDNA',
                   K.MOLECULAR, state=add_gex_interval(Scene()), source=separation_source)
    adt=g.product('adt_supernatant','Retained supernatant enriched for ~180bp antibody products;contains soluble reagents',K.MOLECULAR,state=adt_precursor(),inferred=True,source=SOURCE)
    g.react('size_separate', 'Retain the magnetic bead fraction and transfer the clear supernatant',
            S.CLEANUP, ((mixed, R.TEMPLATE), (magnet, R.SELECTION)), (gene, adt),
            changes_molecule=False, source=separation_source,
            reason='The defining workflow transfers the ADT-enriched supernatant to a new '
                   'tube and sends the retained beads to the delegated Visium cleanup.')
    g.declare_reviewed_scope(('bind_spots_cdna',magnet.id),separation_source)
    gene = gex_library(g, gene, clean)
    end(g, gene, 'The Visium Rev B comparator supplies the GEX read assignments. '
        'SpaceRanger combines reads with the matched histology to produce the spatial RNA count matrix. '
        'Exact study indexing and acquired cycles remain open.',
        {'Read 1': 'Spatial barcode and UMI in the Visium reference',
         'Read 2': 'Transcript-derived insert in the Visium reference'}, GEX_DEPOSIT)
    adt_cleanup_source = 'Published SPOTS Supplementary Note 2, Antibody-product cleanup'
    ethanol_first = g.input('adt_first_ethanol', '80% ethanol for the single first-cut wash',
                            K.CONDITION, source=adt_cleanup_source)
    ethanol_second = g.input('adt_second_ethanol', '80% ethanol for two second-cut washes',
                             K.CONDITION, source=adt_cleanup_source)
    first_water = g.input('adt_first_resuspension', '50 µL water for the first bead resuspension',
                          K.CONDITION, source=adt_cleanup_source)
    second_water = g.input('adt_second_elution', '45 µL water to elute the twice-cleaned DNA',
                           K.CONDITION, source=adt_cleanup_source)
    adt = clean("adt_cleanup1", adt,
                "First 1.9× SPRI: discard supernatant and retain the washed beads in suspension",
                kept_label="Resuspended first-cleanup beads and retained ADT preparation",
                source=adt_cleanup_source,
                extra=((ethanol_first,R.CONDITION),(first_water,R.CONDITION)))
    adt = clean("adt_cleanup2", adt,
                "Add 95 µL beads directly to the resuspension, retain the pellet and wash twice",
                kept_label="Washed beads retaining the selected ADT products", source=adt_cleanup_source,
                extra=((ethanol_second,R.CONDITION),))
    adt = clean("adt_pre_pcr_elution", adt,
                "Elute the second pellet, magnetically clear and transfer the supernatant",
                kept_label="45 µL bead-cleared ADT eluate for indexing PCR", source=adt_cleanup_source,
                extra=((second_water,R.CONDITION),))
    g.declare_reviewed_scope((ethanol_first.id, ethanol_second.id, first_water.id, second_water.id),
                             adt_cleanup_source)
    f=g.input('si_pcr','2.5 µl of SI-PCR primer',K.OLIGO,state=Construct([Segment('SI-PCR',SI_PCR)]))
    r=g.input('rpi','2.5 µl of RPIx primer; published RPI_B1 shown as the example',
              K.OLIGO,state=rpi_example())
    contact = StrandPCRGeometry(
        adt.state, (PCRStrandContact('regional CD4 daughter', r.id, r.state, len(CD4_HANDLE)),),
        'INFERRED — RPI_B1 pairs to the copied BioLegend 100569 handle in the selected '
        'CD4 strand retained after SPRI cleanup. Native occupancy and index member remain open.')
    founder, = contact.bindings()
    y=g.product('adt_pcr_product','ADT PCR population with a conditional indexed product',
                K.MOLECULAR, state=adt_indexed_reference(founder.product()), inferred=True)
    adt_workup_source = 'Published SPOTS Supplementary Note 2, FB Antibody Sequencing Library Amplification'
    mix = g.input("adt_amp_mix", "Source Amp Mix 2000047 (50 µl in the 100 µl reaction)",
                  K.MOLECULAR, source=adt_workup_source)
    polymerase = g.product("adt_amp_polymerase", "Polymerase in the supplied Amp Mix", K.CATALYST)
    components = g.product("adt_amp_components", "Other components of the same Amp Mix", K.MOLECULAR)
    g.react("adt_amp_inventory", "Identify co-present Amp Mix contributions", S.GENERIC,
            ((mix, R.TEMPLATE),), (polymerase, components),
            changes_molecule=False, source=adt_workup_source)
    program = g.input('adt_pcr_program', 'Published approximately 6–10-cycle ADT indexing program',
                      K.CONDITION, source=adt_workup_source)
    g.react("adt_pcr", "INFERRED — ADT indexing with the conditional CD4 product shown",
            S.PCR, ((adt, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL),
                    (polymerase, R.CATALYST), (components, R.STRUCTURAL),
                    (program, R.CONDITION)), (y,), source=adt_workup_source,
            geometry=contact)
    washed_adt = clean("adt_final", y, "Bind amplified ADT DNA to 1× SPRI beads and wash twice",
                       kept_label="Washed beads retaining the amplified ADT library",
                       source=adt_workup_source)
    adt = clean("adt_elution", washed_adt, "Elute the amplified ADT DNA and transfer the clear supernatant",
                kept_label="Bead-cleared ADT library eluate for quantification and sequencing",
                source=adt_workup_source)
    qc = g.product("adt_library_qc", "Analytical aliquot for library quantification",
                   K.QC, state=adt.state, inferred=True, source=adt_workup_source)
    library = g.product("adt_sequencing_library", "Recovered ADT library for sequencing",
                        K.LIBRARY, state=adt.state, inferred=True)
    g.react("allocate_adt_qc", "Allocate ADT library material for quantification and sequencing",
            S.SPLIT, ((adt, R.TEMPLATE),), (qc, library), changes_molecule=False,
            source=adt_workup_source)
    method = g.input('adt_quantification_method',
                     'Published options: Qubit, Bioanalyzer or qPCR; method for selected aliquot unassigned',
                     K.CONDITION, source=adt_workup_source)
    result = g.product('adt_quantification_result', 'Recorded ADT library quantification', K.QC)
    g.react('measure_adt_library', 'Quantify a separate aliquot of the recovered ADT library',
            S.GENERIC, ((qc, R.TEMPLATE), (method, R.CONDITION)), (result,),
            changes_molecule=False, source=adt_workup_source)
    g.mark_terminal(Terminal(result.id, Disposition.QC, 'Analytical material stays separate from library loading.'))
    g.declare_reviewed_scope((mix.id, 'adt_amp_inventory', program.id, method.id,
                              'measure_adt_library'),
                             adt_workup_source)
    end(g, library, 'The conditional layout assigns Read 1 to the capture-side identifiers and '
        'Read 2 to the antibody tag. RPIx supplies a separate library index. Exact native '
        'primer contacts and acquired index cycles remain open.',
        {'Read 1': 'Inferred spatial barcode and capture UMI',
         'Read 2': 'Inferred antibody barcode'}, ADT_DEPOSIT)
    return incomplete(g)
def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('qPCR samples cDNA after transfer off the slide',
      g.steps['qpcr_allocation'].inputs[0].material, 'released_cdna')
    c('Private partial graph',g.publishable,False)
    c('ADT cleanup uses retained supernatant',g.steps['adt_cleanup1'].inputs[0].material,'adt_supernatant')
    c('Second cleanup follows first physical recovery',g.steps['adt_cleanup2'].inputs[0].material,'adt_cleanup1_kept')
    c("ADT PCR receives the 45 µl bead-cleared eluate",
      g.steps["adt_pcr"].inputs[0].material, "adt_pre_pcr_elution_kept")
    c("ADT library QC remains separate from the sequencing product",
      "adt_library_qc" in g.sequencing, False)
    mixed = g.materials['amplify_out'].state
    c('GEX and ADT are already separate molecular groups before fractionation',
      (mixed.strands['gex'].partner, mixed.strands['gex complement'].partner,
       mixed.strands['regional CD4 daughter'].partner), (None, 'gex', None))
    c('SPRI binding receives the same represented molecular mixture',
      g.materials['mixed_cdna_size_cut'].state is mixed, True)
    c('The retained gene and antibody fractions show the appropriate classes',
      ('regional CD4 daughter' in g.materials['gene_beads'].state.strands,
       'gex' in g.materials['adt_supernatant'].state.strands), (False, False))
    for experiment, sample, deposit in (
        ('SRX14429858', 'GSM5945505', GEX_DEPOSIT),
        ('SRX14429860', 'GSM5945506', ADT_DEPOSIT),
    ):
        archive = sources_root() / Path(__file__).resolve().parents[1].name / f'sra-{experiment}-full.xml'
        if not archive.is_file():
            c.skip(f'{experiment} archive metadata', 'External source absent')
            continue
        record = ET.parse(archive)
        c(f'{experiment} identifies the matched sample and NextSeq 500',
          (record.findtext('.//EXPERIMENT/TITLE').split(':', 1)[0], record.findtext('.//INSTRUMENT_MODEL')),
          (sample, 'NextSeq 500'))
        run = record.find(f".//RUN[@accession='{deposit.accession}']")
        c(f'{deposit.accession} confirms fixed paired deposited lengths',
          [(int(r.get('average')), r.get('stdev')) for r in run.findall('.//Statistics/Read')],
          [(length, '0') for _, length in deposit.reads])
        if deposit is ADT_DEPOSIT:
            samples = [f.get('filename') for f in run.findall('.//SRAFile') if f.get('supertype') == 'Original']
            c('The ADT archive filename index matches the printed RPI_B1 index read',
              bool(samples) and all(f'_si-{revcomp(RPI_INDEX_EXAMPLE)}_' in name for name in samples), True)
    c('Blocker inversion retained',g.materials['polyt_block'].state.source_oligo.modifications[-1],'3-prime inverted dT')
    c('Actual blocker strand carries terminal block',g.materials['polyt_block'].state.strands['oligo'].mod3,'inverted dT (blocked)')
    c('Additive physical modifications retained',g.materials['additive'].state.source_oligo.modifications,ADDITIVE.modifications)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'s41587-022-01536-3_41587_2022_1536_MOESM1_ESM.pdf.txt'
    if p.exists():
        t=p.read_text();c('Original retained supernatant instruction','DO NOT DISCARD!' in t,True);c('Modified source oligos','TTTTTTTTTTTTTTTTTTTTTTT*T*T*/3InvdT/' in t and ADDITIVE.notation in t,True)
    else:c.skip('Source transcription','External source absent')
    c.report()

def retained_adt_route(g):
    start = g.materials['amplify_out']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, note in (
        ('adt_supernatant', 'Separate the tag and transcript products',
         'The smaller antibody-tag products are enriched in the supernatant. The beads carry the RNA-derived cDNA forward.'),
        ('adt_pre_pcr_elution_kept', 'Recover the antibody-tag fraction',
         'Two bead cleanups retain the selected tag products before elution.'),
        ('adt_sequencing_library', 'Index and recover the antibody-tag library',
         'The conditional CD4 example shows its antibody identity, the spatial identifiers and the added library index.'),
    ):
        output = g.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=note)
    return workflow_panel(retained)


def render_page():
    g = protocol_graph()
    gene = g.sequencing['gene_library_product']
    tags = g.sequencing['adt_sequencing_library']
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
        '<p><a href="01_spots.html">Research notes</a></p>',
        '<p>One tissue section yields separate libraries for transcript abundance and antibody tags. '
        'Both use the spatial identifiers copied from the capture surface.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Both matched mouse spleen replicate 1 libraries list NextSeq 500 and deposit '
        'the mate lengths shown below. '
        'The antibody-tag FASTQ filenames carry '
        '<code>GTAATCTT</code>, the index-read sequence printed for RPI_B1.</p>',
        '<h3>Gene expression library</h3>',
        sp.read_spec_table(
            tuple(sp.read_spec(role, length, gene.read_uses[role],
                               'extract' if role == 'Read 1' else 'include')
                  for role, length in GEX_DEPOSIT.reads), gene.limitation),
        '<h3>Antibody-derived tag library</h3>',
        sp.read_spec_table(
            tuple(sp.read_spec(role, length, tags.read_uses[role],
                               'extract' if role == 'Read 1' else 'include')
                  for role, length in ADT_DEPOSIT.reads), tags.limitation),
        '<h2>From the mixed cDNA pool to the antibody-tag library</h2>',
        retained_adt_route(g),
        '<details><summary>Full antibody-tag cleanup, indexing and quantification</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'adt_sequencing_library',
                                                   stop_steps={'size_separate'})),
        '</details>',
        '<details><summary>Shared preparation up to size separation</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'adt_supernatant')),
        '</details>',
        '<details><summary>Separate gene expression library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'gene_library_product',
                                                   stop_steps={'size_separate'})),
        '</details>',
        '<details><summary>Matched spleen archive records and source scope</summary>',
        deposited_read_layouts(gene, 'Gene expression'), deposited_read_layouts(tags, 'Antibody tags'),
        info(LIMIT), '</details>',
        '<details><summary>Antibody tag reference and source details</summary>',
        render_annotations(g, AnnotationSlot.AFTER_WORKFLOW),
        panel(blocker_contact().rows(), caption='INFERRED — blocker pairing on a TotalSeq-A reference'),
        '</details>',
        '</main>',
    ))
