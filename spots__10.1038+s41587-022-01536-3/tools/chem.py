from pathlib import Path
import sys
import xml.etree.ElementTree as ET
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            SourceItem, SequencingPlan, DepositedReadLayout, Terminal, Disposition, DetailView, Highlight, AnnotationSlot,
                            SourceClaim, SourceDiscrepancy, SourceCoverage)
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from page import head,info
import seqprimers as sp
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from chemdraw import complement_segments
import nextera as nx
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

def end(g, library, limitation, deposit, final, primers, acquired, unassigned=()):
    g.sequence(library, SequencingPlan(
        library=final, primers=primers, acquired_roles=acquired, unassigned_roles=unassigned,
        read_lengths={r: n for r, n in (('Read 1', 28), ('Read 2', 90)) if r in acquired},
        read_uses={'Read 1': 'extract', 'Read 2': 'include'}, read_length_basis='recommended',
        limitation=limitation, deposited_reads=(deposit,)))
def incomplete(g):
    # Literal reviewed source scope; unread Visium capture/library internals
    # and whole products are not covered by iterating over constructed nodes.
    g.declare_reviewed_scope(('section','antibodies','antibody_buffer_exchange_selection','antibody_buffer_exchange','fix_reagent','fix_conditions','fix','fixation_rinse_selection','fixation_rinse','block_reagent','block','saponin_reagent','saponin','polyt_block','stain','stain_wash_selection','stain_wash','stain_ssc_rinse_selection','stain_ssc_rinse','image','permeabilize_reagent','permeabilize_time','permeabilize','permeabilization_wash_selection','permeabilization_wash','additive','second_strand','qpcr_allocation','qpcr_reagent','qpcr','amplification_additive','cdna_amp_mix','cdna_primer_stock','cdna_primer_roles','amplify','size_reagent','size_separate','adt_cleanup1_selection','adt_cleanup1','adt_cleanup2_selection','adt_cleanup2','adt_pre_pcr_elution_selection','adt_pre_pcr_elution','si_pcr','rpi','adt_pcr','adt_final_selection','adt_final','adt_elution_selection','adt_elution','allocate_adt_qc','adt_sequencing_library'),SOURCE)
    g.add_source_item(SourceItem('unassembled','Visium cDNA and GEX index PCR primers, GEX adapter ends and primer-derived read layouts (published main and SI read 2026-12-21; drawn as inferred standard 10x chemistry from the Visium guide appendix)',LIMIT))
    g.cover_source_item(SourceCoverage('unassembled','modelled','gene_library_product'))
    g.annotate(SourceDiscrepancy(
        'gex_index_pcr', 'Visium and Feature Barcode guides print the TT i5 primer and the Read 2 adaptor differently',
        (SourceClaim('10x CG000239 Rev A, Appendix Protocol Step 5.5',
                     'i5 primer 5\'-AATGATACGGCGACCACCGAGATCT-N10-ACACTCTTTCCCTACACGACGCTC-3\', and a PCR product beginning ...GAGATCT-N10-ACACTCTTT...'),
         SourceClaim('10x CG000330 Rev A, Appendix Protocol Step 5.5 (5\' v2 with Feature Barcode, same TT Set A kit)',
                     'Same i5 primer line, but a PCR product beginning ...GAGATCTACAC-N10-ACACTCTTT...'),
         SourceClaim('10x CG000239 Rev A, Appendix Protocol Step 5.3 versus its own ligation product',
                     'Adaptor strand printed as 32 bases ...CCAGTCA-3\', while the ligation product line ends ...CCAGTCAC-3\'.')),
        'The model draws the standard 29-base Illumina P5 end and the 33-base Read 2 adaptor strand.',
        'The CG000330 product line and the Visium product line (with a following C) disagree with the printed primer or adaptor lines.',
        'The 10x plate oligos were not checked beyond these printed lines.', slot=AnnotationSlot.SEQUENCING))
    return g

from dataclasses import dataclass
import illumina as il
TITLE='SPOTS — spatial RNA and antibody-derived tags (>20-antibody buffer-exchange route)'
SOURCE='Published Nature Biotechnology Methods (SPOTS, solutions, sequencing); published SI MOESM1 Supplementary Note 2 pp.14–21 and MOESM3 antibody table'
LIMIT='Private source-limited operational model. Published Supplementary Note 2 is the operational protocol here; the published main Methods give different FB additive amounts (declared discrepancy). Inferred GEX finishing follows the Rev B Visium guide. Exact study revision, whole capture/tag polymers and product/read geometry remain unresolved.'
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
GUIDE_A = ('10x CG000239 Visium Spatial Gene Expression User Guide Rev A, Appendix Oligonucleotide Sequences, '
           'Protocol Steps 2.2, 3.1, 4.2, 5.3 and 5.5 (standard 10x chemistry; the study cites no revision)')
READ1_PARTIAL = il.TRUSEQ_READ1[-22:]
TSO_FULL = SMART_HANDLE + 'ACAT' + 'GGG'
PARTIAL_TSO = SMART_HANDLE[:22]
SPOT = feature('spots.visium.spot', 'spatial_barcode', 'whitelist', whitelist='10x-visium-spot-barcode-set')
UMI12 = feature('spots.visium.umi', 'umi', 'random')
I5 = feature('spots.i5', 'sample_index', 'unknown')
I7 = feature('spots.i7', 'sample_index', 'unknown')


def inf(name, top, tag=None, **kw):
    return Segment(name, top, tag, inferred=True, **kw)


def gex_core(insert='X' * 24, tail=True):
    """Visium GEX cDNA, 5' to 3': Partial Read 1, spot barcode, UMI, poly(dT)VN, insert, copied TSO."""
    parts = [inf('Partial Read 1 handle', READ1_PARTIAL, 'r1'),
             inf('Spot barcode', 'N' * 16, 'cbc', placeholder=True, feature=SPOT),
             inf('Capture UMI', 'N' * 12, 'umi', placeholder=True, feature=UMI12),
             inf('Capture poly(dT)', 'T' * 30), inf('Anchoring VN', 'VN', placeholder=True),
             inf('Transcript cDNA', insert, placeholder=True)]
    if tail:
        parts.append(inf('Copied template-switch region', revcomp(TSO_FULL), 'tso'))
    return parts


def gex_amplified_scene(label='INFERRED — amplified GEX cDNA duplex'):
    top = gex_core()
    sc = Scene(); sc.strand('gex', top, label=label)
    bottom = complement_segments(top)
    sc.anneal('gex complement', bottom, to='gex', pair=(bottom[-1].name, top[0].name), label=label,
              unpaired=tuple(p.name for p in bottom if p.is_role_token()))
    return sc


ADAPTOR_LONG = il.INDEX1_PRIMER
ADAPTOR_SHORT = il.STEM_COMPLEMENT + 'T'


def adaptor_scene():
    sc = Scene()
    sc.strand('long oligo', [inf('Partial Read 2 adaptor strand', ADAPTOR_LONG, 'r2')], label='INFERRED — Read 2 adaptor strand')
    sc.anneal('short oligo', [inf('adaptor stem complement', ADAPTOR_SHORT[:-1], 'r2'),
                              inf("adaptor 3' T", ADAPTOR_SHORT[-1], 'r2')], to='long oligo',
              pair=('adaptor stem complement', 'Partial Read 2 adaptor strand'),
              label='INFERRED — short adaptor strand')
    sc.ligation_end('short oligo', "adaptor 3' T", kind='cohesive', polarity='3-prime',
                    owner='adapter', text='3′-T overhang')
    return sc


def ligated_scene(tailed):
    top = list(tailed.strands['top'].segs); bottom = list(tailed.strands['bottom'].segs)
    sc = Scene()
    long_seg = inf('Partial Read 2 adaptor strand', ADAPTOR_LONG, 'r2')
    sc.strand('top', [*top, long_seg], label='INFERRED — Read 2 adaptor on the cDNA-distal end')
    tokens = tuple(x.name for x in bottom if x.is_role_token())
    sc.anneal('bottom', [inf('adaptor stem complement', ADAPTOR_SHORT[:-1], 'r2'),
                         inf("adaptor 3' T", ADAPTOR_SHORT[-1], 'r2'), *bottom], to='top',
              pair=(bottom[-2].name, top[0].name), unpaired=tokens)
    sc.junction('top', top[-1].name, 'Partial Read 2 adaptor strand', 'inferred ligation')
    sc.junction('bottom', "adaptor 3' T", bottom[0].name, 'inferred ligation')
    return sc, Construct([*top, long_seg], name='adaptor-ligated GEX fragment')


def tt_primers():
    i5 = Construct([inf('P5', il.P5, 'p5'), inf('TT i5', 'N' * 10, 'cbc', placeholder=True, feature=I5),
                    inf('Partial Read 1', 'ACACTCTTTCCCTACACGACGCTC', 'r1')], name='TT Set A i5 primer')
    i7 = Construct([inf('P7', il.P7, 'p7'), inf('TT i7', 'N' * 10, 'cbc', placeholder=True, feature=I7),
                    inf('Partial Read 2', 'GTGACTGGAGTTCAGACGTGT', 'r2')], name='TT Set A i7 primer')
    return i5, i7


def gex_final():
    return Construct([
        inf('P5', il.P5, 'p5'), inf('i5', 'J' * 10, 'cbc', placeholder=True, feature=I5),
        inf('Read 1 arm', il.TRUSEQ_READ1, 'r1'),
        inf('Spot barcode', 'N' * 16, 'cbc', placeholder=True, feature=SPOT),
        inf('Capture UMI', 'N' * 12, 'umi', placeholder=True, feature=UMI12),
        inf('Capture poly(dT)', 'T' * 30), inf('Anchoring VN', 'VN', placeholder=True),
        inf('Transcript cDNA', 'X' * 38, placeholder=True), inf('dA junction', 'A'),
        inf('Index 1 / Read 2 arm', il.INDEX1_PRIMER, 'r2'),
        inf('i7 reverse complement', 'I' * 10, 'cbc', placeholder=True, feature=I7),
        inf('P7 reverse complement', il.P7_RC, 'p7')], name='SPOTS GEX library')


def adt_final():
    """Conditional CD4 ADT library: SI-PCR primer, capture side, tag, RPIx primer (RPI_B1 example)."""
    return Construct([
        inf('P5', il.P5, 'p5'),
        inf('Read 1 site', 'TCTTTCCCTACACGACGCTCTTCCGATCT', 'r1'),
        inf('Spatial barcode', 'N' * 16, 'cbc', placeholder=True, feature=SPOT),
        inf('Capture UMI', 'N' * 12, 'umi', placeholder=True, feature=UMI12),
        inf('Tag-capture junction', 'X' * 12, placeholder=True),
        inf('CD4 antibody barcode (example)', revcomp(CD4_BARCODE), 'cbc', feature=CD4_FEATURE),
        inf('TotalSeq-A handle', revcomp(CD4_HANDLE), 'r2'),
        inf('RPI arm', 'AACTCCAGTCAC', 'r2'),
        inf('RPI_B1 index (example)', revcomp(RPI_INDEX_EXAMPLE), 'cbc',
            feature=feature('spots.sample', 'sample_index', 'fixed')),
        inf('P7 reverse complement', il.P7_RC, 'p7')], name='SPOTS ADT library')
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
    top = gex_core()
    scene.strand('gex', top, label='INFERRED — amplified GEX cDNA duplex')
    bottom = complement_segments(top)
    scene.anneal('gex complement', bottom, to='gex', pair=(bottom[-1].name, top[0].name),
                 label='INFERRED — complementary cDNA strand',
                 unpaired=tuple(p.name for p in bottom if p.is_role_token()))
    scene.note('gex', 'Visium Rev A appendix, Protocol Step 4.2. The insert is a placeholder.')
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
    interval = Segment('Selected GEX cDNA interval', 'XXXX', placeholder=True,
                       inferred=True, note='Unknown insert sequence and length')
    tailed = dA_tailed_scene(EndPreparedDuplex(Construct([*gex_core(insert='XXXX', tail=False)[:-1], interval]),
                                               five_prime_phosphates=(None, None), overhang_inferred=True),
                             label='INFERRED — selected capture-end GEX fragment with 3′ dA overhangs')
    prepared = g.product('gex_end_prepared', 'Fragmented cDNA and end-preparation companions',
                         K.MOLECULAR, state=tailed, inferred=True)
    g.react('gex_fragment_end_prep', 'INFERRED — fragment, repair and dA-tail cDNA in the same mix',
            S.END_REPAIR, ((allocated, R.TEMPLATE), (mix, R.CATALYST)), (prepared,), source=guide)
    small_fraction = clean('gex_fragment_large', prepared,
                           'INFERRED — remove the first bead fraction and transfer the supernatant',
                           kept_label='Supernatant after first size cut', source=guide)
    selected = clean('gex_fragment_small', small_fraction,
                     'INFERRED — bind selected cDNA from that supernatant, wash and elute', source=guide)

    adapter = g.input('gex_adapter', 'Visium Adaptor Oligos PN-2000094', K.ADAPTER,
                      state=adaptor_scene(), inferred=True, source=GUIDE_A)
    ligase = g.input('gex_ligase', 'Visium DNA ligase and buffer', K.CATALYST,
                     inferred=True, source=guide)
    joined, linked = ligated_scene(selected.state)
    ligated = g.product('gex_ligation_product', 'Adaptor-ligated GEX fragments',
                        K.MOLECULAR, state=joined, inferred=True)
    g.react('gex_ligation', 'INFERRED — ligate the Read 2 adaptor to the A-tailed fragments', S.LIGATION,
            ((selected, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)),
            (ligated,), geometry=AdapterLigationGeometry.known(
                'cohesive', selected.state, adapter.state,
                statement='Visium Rev A Appendix, Protocol Step 5.3 prints the adaptor strands '
                          '5\'-GATCGGAAGAGCACACGTCTGAACTCCAGTCA(C)-3\' paired with 3\'-TCTAGCCTTCTCG-5\'; '
                          'fragments are A-tailed at step 5.1. The study cites no guide revision.'),
            source=GUIDE_A)
    eluate = clean('gex_ligation_cleanup', ligated,
                   'INFERRED — recover the ligated cDNA by SPRI cleanup', source=guide)

    primers = g.input('gex_index_stock', 'Selected Dual Index Plate TT Set A well', K.MOLECULAR,
                      inferred=True, source=GUIDE_A)
    tt_i5, tt_i7 = tt_primers()
    forward = g.product('gex_index_forward', 'TT Set A i5 primer', K.OLIGO, state=tt_i5, inferred=True,
                        source=GUIDE_A)
    reverse = g.product('gex_index_reverse', 'TT Set A i7 primer', K.OLIGO, state=tt_i7, inferred=True,
                        source=GUIDE_A)
    g.react('gex_index_components', 'Identify the two primer roles in the selected well',
            S.GENERIC, ((primers, R.TEMPLATE),), (forward, reverse), changes_molecule=False)
    amp = g.input('gex_index_mix', 'Visium Amp Mix for sample index PCR',
                  K.CATALYST, inferred=True, source=guide)
    amplified = g.product('gex_index_product', 'Sample-indexed GEX PCR product',
                          K.MOLECULAR, state=Scene.duplex(list(gex_final()), label='INFERRED — indexed GEX library'),
                          inferred=True)
    g.react('gex_index_pcr', 'INFERRED — select the capture end and add sample indexes', S.PCR,
            ((eluate, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (amp, R.CATALYST)), (amplified,),
            geometry=PCRGeometry.exact(
                linked, PCRPrimer(tt_i5.name, tt_i5.top(), anneal_nt=13, inferred=True),
                PCRPrimer(tt_i7.name, tt_i7.top(), anneal_nt=21, inferred=True),
                statement='Visium Rev A Appendix, Protocol Step 5.5 prints both Dual Index TT Set A primer '
                          'families; the selected well supplies the ten-base indexes. The i7 site lies on '
                          'the Read 2 adaptor.'),
            source=GUIDE_A)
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
    tissue=g.input('section','OCT-embedded frozen tissue section on a Visium spatial capture slide',K.BIOLOGICAL,primary=True)
    antibodies=g.input('antibodies','TotalSeq-A antibody panel; source CD4 identity example',K.MOLECULAR,state=tag_inventory())
    antibodies=clean('antibody_buffer_exchange',antibodies,'Optional source >20-antibody pool 50kDa ultrafiltration/3xSSC wash; recover retentate')
    x=op('fix',tissue,'Fix the tissue with formaldehyde','Formaldehyde in PBS',kind=S.CROSS_LINKING)
    x = clean('fixation_rinse', x, 'Rinse the fixed slide in SSC')
    x=op('block',x,'Block with Fc blocker and vanadyl complex','Actual source blocking mixture; molecular constituents not assigned here',kind=S.BINDING)
    x=op('saponin',x,'Pre-permeabilize with saponin','Source saponin mixture',kind=S.GENERIC)
    block=g.input('polyt_block','Published protected dT25 blocker',K.OLIGO,state=BLOCK.scene())
    stained_view=Scene()
    stained_view.strand('tissue',[Segment('antibody-bound tissue surface',"[antibody-bound tissue surface]",placeholder=True)],label='Stained tissue section')
    stained_view.strand('tag oligo',[Segment('TotalSeq-A handle',ADDITIVE.bases,inferred=True),
                                     Segment('CD4 antibody barcode (example)',CD4_BARCODE,feature=CD4_FEATURE,inferred=True),
                                     Segment('poly(A) capture tract','A'*30,inferred=True)],
                        label='INFERRED — antibody-conjugated TotalSeq-A oligo (CD4 example)')
    stained=g.product('stained','Antibody-bound tissue plus unbound panel/blocker',K.MOLECULAR,state=stained_view)
    g.react('stain','Stain with the antibody panel while the dT25 blocker limits tag capture',S.BINDING,((x,R.TEMPLATE),(antibodies,R.STRUCTURAL),(block,R.STRUCTURAL)),(stained,))
    x = clean('stain_wash', stained, 'Wash the stained wells in Wash Buffer')
    x = clean('stain_ssc_rinse', x, 'Remove the slide from the holder and rinse in SSC')
    x = op('image', x, 'Image the stained slide and its fiducial frame', state=x.state, kind=S.GENERIC)
    imaging_source = 'Published SPOTS MOESM1 Library Preparation Workflow, Tissue staining and imaging'
    x = clean('after_image_rinse', x, 'Remount the slide and rinse each well in SSC',
              kept_label='Imaged slide kept wet before permeabilization', source=imaging_source)
    g.declare_reviewed_scope(('after_image_rinse_selection', 'after_image_rinse'), imaging_source)
    g.annotate(Highlight('after_image_rinse', 'Coverslip handling when used during imaging',
                          'The supplement calls for detaching the optional coverslip by gravity '
                          'in 1× SSC before remounting. The post-imaging well rinse applies to the '
                          'retained slide. Keep it wet before permeabilization.'))
    perm_time = g.input('permeabilize_time', 'Incubation time selected by tissue optimization',
                       K.CONDITION)
    x = op('permeabilize', x, 'Permeabilize tissue on the slide with the enzyme mixture',
           'Tissue removal enzyme, SDS and SSC mixture',
           state=x.state, kind=S.PERMEABILIZATION, additional=((perm_time, R.CONDITION),))
    x = clean('permeabilization_wash', x, 'Remove the permeabilization mixture and wash each '
              'well in dilute SSC',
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
    g.annotate(SourceDiscrepancy(
        'second_strand', 'FB additive primer amounts',
        (SourceClaim('Published main-text Methods, SPOTS',
                     '8.8 µl of 100 µM (second strand) and 4 µl of 0.2 µM (cDNA amplification)'),
         SourceClaim('Published Supplementary Note 2, second strand synthesis and cDNA amplification',
                     '2 µl of 100 µM in 77 µl and 1 µl of 0.2 µM in 102 µl')),
        'The model follows the point-by-point Supplementary Note 2, which the main Methods name as '
        'the extended protocol. The additive is drawn once per reaction; no amount enters the molecular model.',
        'Both published sources add the same FB additive primer at second-strand synthesis and cDNA '
        'amplification; the accepted manuscript PMC10272089 agrees with the main-text amounts.',
        'Which amounts the sequenced libraries used remains open.'))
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
    forward = g.product('cdna_forward', 'Forward role of the supplied cDNA primer stock: Partial Read 1', K.OLIGO,
                        state=Construct([inf('Partial Read 1 primer', READ1_PARTIAL, 'r1')]), inferred=True,
                        source=GUIDE_A)
    reverse = g.product('cdna_reverse', 'Reverse role of the supplied cDNA primer stock: Partial TSO', K.OLIGO,
                        state=Construct([inf('Partial TSO primer', PARTIAL_TSO, 'tso')]), inferred=True,
                        source=GUIDE_A)
    g.react('cdna_primer_roles', 'Identify the primer roles from one Visium stock',
            S.GENERIC, ((primer_stock, R.TEMPLATE),), (forward, reverse), changes_molecule=False)
    amplified = g.product('amplify_out', 'Amplified cDNA and antibody-tag products before size separation',
                          K.MOLECULAR, state=add_gex_interval(adt_precursor()))
    g.react('amplify', 'Amplify the retained cDNA with Visium primers and fresh FB additive',
            S.PCR, ((x, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                    (amp_add, R.STRUCTURAL), (enzyme, R.CATALYST),
                    (nucleotide_mix, R.NUCLEOTIDES), (buffer, R.CONDITION),
                    (cycle_count, R.CONDITION)), (amplified,),
            geometry=StrandPCRGeometry(
                x.state, (PCRStrandContact('released cDNA', reverse.id, reverse.state, len(PARTIAL_TSO)),),
                'Visium Rev A Appendix, Protocol Step 4.2: the Partial TSO primer pairs to the copied '
                'template-switch end of the released GEX first strand. The Partial Read 1 primer and the FB '
                'additive pair to strands made later and are not drawn.', template_id=x.id),
            source=GUIDE_A)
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
    end(g, gene, 'The Visium guide recommends 28 and 90 base reads and the deposit stores fixed 28 and 90 base mates. '
        'SpaceRanger combines reads with the matched histology to produce the spatial RNA count matrix. '
        'Index reads are not reported; exact run cycles are open.',
        GEX_DEPOSIT, gex_final(), (sp.TRUSEQ['R1'], sp.TRUSEQ['R2']), ('Read 1', 'Read 2'))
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
                "First SPRI cleanup: discard the supernatant and retain the washed beads in suspension",
                kept_label="Resuspended first-cleanup beads and retained ADT preparation",
                source=adt_cleanup_source,
                extra=((ethanol_first,R.CONDITION),(first_water,R.CONDITION)))
    adt = clean("adt_cleanup2", adt,
                "Add more beads directly to the resuspension, retain the pellet and wash twice",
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
    read2_candidate = sp.custom(
        'Read 2', 'Candidate Read 2 primer (RPI 3′ arm)', RPI_ARM,
        'Candidate only: the RPIx 3′ arm of the TruSeq Small RNA primer (SI Supplementary Note 2); '
        'the study does not name its Read 2 primer',
        'The deposit stores a 90-base Read 2 for this library. A standard TruSeq Read 2 primer does not '
        'match the RPIx-derived end, so the primer that read it is not established.')
    end(g, library, 'Read 1 uses the TruSeq Read 1 site. The deposit stores a 90-base Read 2, but the study does not '
        'name the primer for it; the RPIx 3′ arm is drawn as a labelled candidate and its role stays unassigned. '
        'The antibody barcode sits next to that arm and the capture identifiers lie at the far end. '
        'RPIx supplies a separate library index.',
        ADT_DEPOSIT, adt_final(), (sp.TRUSEQ['R1'], read2_candidate), ('Read 1',), ('Read 2',))
    return incomplete(g)
def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('qPCR samples cDNA after transfer off the slide',
      g.steps['qpcr_allocation'].inputs[0].material, 'released_cdna')
    c('Graph is publishable',g.publishable,True)
    c('Page carries the finished marker','data-protocol-complete="true"' in render_page(),True)
    c('Visium GEX library carries both TruSeq reads',[p.role for p in g.sequencing['gene_library_product'].primers],['Read 1','Read 2'])
    c('ADT library string equals the PCR product top strand',''.join(x.top for x in adt_final()).replace('Y',''),''.join(x.top for x in g.materials['adt_pcr_product'].state.strands['top'].segs))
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
    from protocol_views import SequencingReadout
    g = protocol_graph()
    gene = g.sequencing['gene_library_product']
    tags = g.sequencing['adt_sequencing_library']
    complete = ' data-protocol-complete="true"' if g.publishable else ''
    gex_readout = SequencingReadout('gene_library_product', caption='INFERRED — gene expression library')
    adt_readout = SequencingReadout('adt_sequencing_library', caption='INFERRED — antibody-derived tag library (CD4 example)')
    return '\n'.join((
        head(TITLE), '<main class="wrap"' + complete + '><h1>' + TITLE + '</h1>',
        '<p><a href="01_spots.html">Research notes</a> · <a href="#sequencing-readout">Jump to the sequencing readout</a></p>',
        '<p>One tissue section yields separate libraries for transcript abundance and antibody tags. '
        'Both use the spatial identifiers copied from the capture surface.</p>',
        info('INFERRED — the Visium capture, cDNA amplification, GEX finishing and index primers are standard 10x '
             'chemistry drawn from the Visium guide appendix; the study cites no guide revision. '
             'The Read 2 primer of the antibody-tag run is not named and is drawn as a labelled candidate.'),
        render_annotations(g, AnnotationSlot.INTRO),
        '<h2>From the stained section to the antibody-tag library</h2>',
        workflow_panel(workflow_from_protocol_graph(g, 'adt_sequencing_library')),
        '<h2>From the bead fraction to the gene expression library</h2>',
        workflow_panel(workflow_from_protocol_graph(g, 'gene_library_product', stop_steps={'size_separate'})),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<p>Both matched mouse spleen replicate 1 libraries list NextSeq 500 and deposit '
        'the mate lengths shown in the archive records below. '
        'The antibody-tag FASTQ filenames carry <code>GTAATCTT</code>, the index-read sequence printed for RPI_B1.</p>',
        '<h3>Gene expression library</h3>', gex_readout.render_library(g),
        '<h3>Antibody-derived tag library</h3>', adt_readout.render_library(g),
        render_annotations(g, AnnotationSlot.SEQUENCING),
        '</section>',
        '<details><summary>Matched spleen archive records and source scope</summary>',
        deposited_read_layouts(gene, 'Gene expression'), deposited_read_layouts(tags, 'Antibody tags'),
        info(LIMIT), '</details>',
        '<details><summary>Antibody tag reference and source details</summary>',
        render_annotations(g, AnnotationSlot.AFTER_WORKFLOW),
        panel(blocker_contact().rows(), caption='INFERRED — blocker pairing on a TotalSeq-A reference'),
        '</details>',
        '</main>',
    ))
