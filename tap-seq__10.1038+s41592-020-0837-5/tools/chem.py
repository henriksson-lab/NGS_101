"""Bounded, source-local molecular workflow; not a complete protocol review."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, panel, revcomp
from protocol_graph import (
    AnnotationSlot, DepositedReadLayout, DetailView, Disposition, InputRole as R,
    MaterialKind as K, ProtocolGraph, SequencingPlan, SourceItem, StepKind as S, Terminal,
)
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_handoff import declare_input_origin
from protocol_model import role
from page import head, info
import seqprimers as sp
PAGE_FILE='chem.html'

CELL_BARCODE = feature('tap.cell', 'cell_barcode', 'unknown')
UMI = feature('tap.umi', 'umi', 'random')
READ_LENGTHS = {'Read 1': 26, 'Read 2': 58, 'Index 1': 8}
MARROW_SOURCE = "Schraivogel et al. Figure 4 and Table S5, GEO GSM4012685 and SRA SRX6665856"
MARROW_RUN = "SRR9916610"
MARROW_RUN_URL = "https://www.ncbi.nlm.nih.gov/sra/" + MARROW_RUN


def recovered_bead_regions():
    """Source-qualified order from the 10x v2 bead, with variable bases."""
    return [
        Segment('10x cell barcode', 'B' * 16, 'cbc', placeholder=True,
                inferred=True, feature=CELL_BARCODE),
        Segment('10x UMI', 'U' * 10, 'umi', placeholder=True,
                inferred=True, feature=UMI),
        Segment('poly-dT-derived region and copied target; length unknown', 'N',
                placeholder=True, inferred=True),
    ]

def target_panel_example(key):
    """One published order from each pool, with all other members unresolved."""
    sequence = PANEL1_ARFIP2[key]
    scene = Scene()
    scene.strand('ARFIP2', [Segment('Panel 1 ARFIP2 '+key+' primer', sequence)])
    scene.strand('other pool members', [role('other independently supplied gene primers')])
    return scene


def targeted_product_view(key):
    """Show regional primer-derived boundaries of one conditional targeted product."""
    return Construct([
        Segment('PartialRead1-derived end', PARTIAL_READ1, inferred=True),
        *recovered_bead_regions(),
        Segment('ARFIP2 '+key+' primer-derived region', revcomp(PANEL1_ARFIP2[key]), inferred=True),
    ], name='Inferred ARFIP2 amplicon class')


def adapted_product_scene(forward, reverse, geometry):
    """Show primer-derived regions of an intended final PCR copy."""
    forward_body = forward.state.strands['primer'].segs[0]
    opposite_end = [replace(segment, inferred=True)
                    for segment in complement_segments(reverse.state.segments)]
    return Scene.duplex([
        Segment('Forward primer-derived bases', forward_body.top, inferred=True),
        Segment('Retained PartialRead1 bases', PARTIAL_READ1[geometry.forward_hit.end:], inferred=True),
        *recovered_bead_regions(),
        Segment('Retained nested primer-derived region',
                revcomp(PANEL1_ARFIP2['inner'][geometry.reverse_hit.end -
                                             geometry.reverse_hit.start:]), inferred=True),
        *opposite_end,
    ], on='Forward primer-derived bases',
        label='Locally reconstructed PCR copy; full target and bead-derived sequence open')


def clean(g,key,material,label,selection,kind=K.MOLECULAR):
    sel=g.input(key+'_selection',selection,K.SELECTION)
    kept=g.product(key+'_kept',label,kind,state=material.state,chemical_state=material.chemical_state)
    waste=g.product(key+'_waste','Separated material from '+key,K.WASTE)
    g.react(key,label,S.CLEANUP,((material,R.TEMPLATE),(sel,R.SELECTION)),(kept,waste))
    g.discard(waste,'Removed only at this source-described physical separation; recovery is not predicted')
    return kept

def pcr(g,key,template,forward,reverse,label,conditions):
    f=g.input(key+'_forward',forward,K.OLIGO,state=(target_panel_example(key) if key in PANEL1_ARFIP2 else primer_state(forward)),chemical_state={'source_terminal_bonds':'C*C*G phosphorothioates'} if key=='adapters' else None)
    r=g.input(key+'_reverse',reverse,K.OLIGO,state=primer_state(reverse))
    stock=g.input(key+'_mix','PublishedSI actual50µlKAPAHiFi reagent; AM namesHotstartReadyMix; individual formulation unassembled',K.MOLECULAR)
    cat=g.product(key+'_enzyme','Copresent polymerizing catalyst class from actual source reagent',K.CATALYST)
    nt=g.product(key+'_nucleotides','Copresent nucleotide supply class; source formulation unassembled',K.MOLECULAR)
    buf=g.product(key+'_buffer','Source reagent buffer component',K.CONDITION)
    g.react(key+'_mix_inventory', 'View co-present components of the same source reagent addition; formulation unresolved', S.GENERIC,
            ((stock,R.TEMPLATE),), (cat,nt,buf), changes_molecule=False)
    cond=g.input(key+'_conditions',conditions,K.CONDITION)
    ports=[(template,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(cat,R.CATALYST),(nt,R.STRUCTURAL),(buf,R.CONDITION),(cond,R.CONDITION)]
    if key in ('outer','inner'):
        body=CROP_OUTER if key=='outer' else CROP_INNER
        crop=g.input(key+'_crop','SourceSI10µl12µM '+('CROPouter' if key=='outer' else 'CROPinner')+'; AM2µl differs; gene-relative excess not derived from unspecified panel count',K.OLIGO,state=Construct([Segment('CROP primer',body)]))
        ports.append((crop,R.STRUCTURAL))
    reference = None
    if key == 'adapters':
        reference = PCRGeometry.exact(
            template.state, PCRPrimer('Targeted10X', TARGETED10X),
            PCRPrimer('N7XX', r.state.top(), anneal_nt=len(r.state.get('N7 primer tail').top)),
            statement='The local contacts land on the inferred ARFIP2 PCR2 product. '
                      'The target interior and bead-derived regions are symbolic.')
        regional_product = adapted_product_scene(f, r, reference)
    elif key == 'inner':
        reference = PCRGeometry.single_contact(
            template.state, PCRPrimer('PartialRead1', PARTIAL_READ1), strand='bottom',
            statement='PartialRead1 lands on its copied site in the inferred PCR1 product. '
                      'The ARFIP2 inner target site remains unassigned.')
        regional_product = targeted_product_view(key)
    else:
        regional_product = targeted_product_view(key)
        copied_bead_end = Construct(complement_segments(template.state.segments),
                                   name="Conditional opposite strand copied from the retained PCR1 input")
        first_handle = PrimerExtension(
            copied_bead_end, r.state, len(PARTIAL_READ1),
            "PartialRead1 can extend once a target-directed copy has made its complementary "
            "bead-derived site. The initial target-primer landing on recovered cDNA remains unresolved.")
        g.annotate(DetailView(template.id, 'INFERRED — PCR1 PartialRead1 contact after copying',
                              first_handle.statement, state=first_handle.rows()))
    if key == 'inner':
        geometry = reference
    else:
        geometry = PCRGeometry.unavailable(
            template.state, reason='The full native bead-derived and target template is unresolved.')
    if key == 'adapters':
        g.annotate(DetailView(template.id, 'INFERRED — ARFIP2 PCR3 contacts',
                              reference.statement, state=reference.rows()))
    out=g.product(key+'_product',label,K.MOLECULAR,state=regional_product,chemical_state={'inherited_cell_and_molecule_identifiers':template.chemical_state,'source_sample_index':r.state.get('sample index').feature if key=='adapters' else None,'occupied_product':'unassembled; no inferred whole-strand order'})
    g.react(key,'INFERRED — ' + label,S.PCR,ports,(out,),geometry=geometry)
    return out

def aliquot(g,key,material,label):
    selected=g.product(key+'_selected',label,material.kind,state=material.state,chemical_state=material.chemical_state)
    remainder=g.product(key+'_remainder','Untransferred '+key+' material',material.kind,chemical_state=material.chemical_state)
    g.react(key,label,S.SPLIT,((material,R.TEMPLATE),),(selected,remainder))
    g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'The source specifies an aliquot; remaining reaction material is not claimed discarded.'))
    return selected
SOURCE='https://doi.org/10.1038/s41592-020-0837-5; publishedSI MOESM1 steps16–41 and Tables S1/S6, associatedAMMethods189–207 comparison; finalVORprocedure equivalence unverified'
TITLE='TAP-seq — 10x3primev2/CROP-seq branch'

def reference_protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    first_strand = Construct([
        Segment('PartialRead1 bead handle', PARTIAL_READ1, inferred=True),
        *recovered_bead_regions(),
    ], name='Selected TSO-omitted GEM-RT cDNA strand')
    cdna=g.input('cdna','35µl source10x3primev2 GEM-RT cDNA; RT template-switch oligo omitted upstream',K.MOLECULAR,state=first_strand,primary=True,chemical_state={'cell_barcode': CELL_BARCODE, 'umi': UMI})
    first=pcr(g,'outer',cdna,'Source outer gene-primer pool; ARFIP2 example and separate CROPouter','PartialRead1 universal bead-handle primer','Outer targetedPCR products','PublishedSI representativePCR1x12 (recommended11–14); AMstandard11 differs. PrintedPCR1components101.5µl beforewaterad100µl unresolved; no negativewater or silent correction')
    first=clean(g,'outer_cleanup',first,'Purified outerPCR products','1.5×AMPureXP; publishedSIonce300µl+twice200µl80percentEtOH;30µl elution')
    first=qc(g,'outer_qubit',first,'PublishedSI1µl eluate forQubitDNAHS')
    hold_condition = g.input('outer_hold_condition', '4 °C for 12 h or overnight', K.CONDITION)
    held = g.product('outer_held', 'Purified PCR1 stock after the optional cold hold',
                     first.kind, state=first.state, chemical_state=first.chemical_state)
    g.react('outer_hold', 'Optional PCR1 pause before starting PCR2', S.THERMAL_TREATMENT,
            ((first, R.TEMPLATE), (hold_condition, R.CONDITION)), (held,),
            changes_molecule=False)
    g.declare_reviewed_scope(('outer_hold', 'outer_hold_condition'),
                             'Published Supplementary Information MOESM1, step 24')
    second=pcr(g,'inner',aliquot(g,'outer_transfer',held,'10ng outerPCR product'),
        'Source inner gene-primer pool; ARFIP2 example and separate CROPinner','PartialRead1 universal bead-handle primer','Semi-nested targetedPCR products','KAPA HiFi;8cycles')
    second=clean(g,'inner_cleanup',second,'Purified nestedPCR products','1.5×AMPureXP; publishedSIonce300µl+twice200µl80percentEtOH;30µl elution')
    second=qc(g,'inner_qubit',second,'PublishedSI1µl eluate forQubitDNAHS')
    third=pcr(g,'adapters',aliquot(g,'inner_transfer',second,'10ng nestedPCR product'),
        'Targeted10X primer','Selected Illumina N7XX reverse index primer','Illumina-adapted targetedPCR products','KAPA HiFi;8cycles')
    lib=clean(g,'adapter_cleanup',third,'TAP-seq gene/CROP-seq pooled targeted library','1.5×AMPureXP; publishedSIonce300µl+twice200µl80percentEtOH;30µl elution',K.LIBRARY)
    final_qc_source = 'Published Supplementary Information MOESM1, step 40'
    concentration = g.product('final_concentration', 'Final library concentration measured by Qubit',
                              K.CONDITION)
    lib = qc(g, 'final_qubit', lib, 'Allocate 1 µL of final eluate for Qubit',
             assay=('Measure concentration with Qubit dsDNA HS', concentration),
             source=final_qc_source)
    lib = qc(g, 'final_bioanalyzer', lib, 'Allocate 1 ng of final eluate for Bioanalyzer',
             basis=concentration, assay=('Assess the library on the Bioanalyzer', None),
             source=final_qc_source)
    lib=aliquot(g,'loading',lib,'Selected source sequencing contribution; loading amounts/untransferred stock unassigned')
    g.sequence(lib,SequencingPlan(acquired_roles=('Read 1','Read 2','Index 1'),read_lengths=READ_LENGTHS,
        limitation='Main Methods: Read1 cell barcode+UMI26cycles; Read2 cDNA approximately58cycles; i7 sample index8cycles. Read2=58 is the representative approximate source schedule, not a fixed mandatory run length. Read 1 identifier cycles and the opposite Read 2 and i7 contacts are checked on the conditional ARFIP2 PCR3 strand. Actual native flanks, run stocks and index assignment remain open.'))
    g.declare_reviewed_scope(REVIEWED,SOURCE)
    g.declare_reviewed_scope(ADDITIONAL_REVIEWED,SOURCE)
    g.declare_reviewed_scope(('final_qubit_assay', 'final_bioanalyzer_assay'), final_qc_source)
    g.add_source_item(SourceItem(
        'pcr1_stock_arithmetic', 'First targeted PCR stock reconciliation',
        'Published Supplementary Information steps 16–17 and the associated Methods differ '
        'in the representative PCR1 program. The published PCR1 components exceed the '
        'printed target volume before water is added.'))
    g.add_source_item(SourceItem(
        'native_target_contacts', 'Occupied target primers and recovered source cDNA',
        'Published Supplementary Information step 8 omits the standard TSO and Tables S1/S6 '
        'provide primer orders. A conditional ARFIP2 product anchors shared handles. '
        'Native target contacts and the complete intervening sequence remain open.'))
    g.add_source_item(SourceItem(
        'native_sequence_assignment', 'Selected library index and sequencing-primer stocks',
        'Published Methods give representative Read 1, Read 2 and i7 schedules. The '
        'conditional adapter product checks contact direction, while the actual selected '
        'index member and run-specific sequencing-primer stock remain open.'))
    declare_input_origin(g,'cdna',protocol='10x-chromium-single-cell-3-ge-v2',page='10x-3prime-v2.html',
        stage='Purified GEM-RT cDNA before targeted PCR; upstream template-switch oligo omitted',
        source='Published Supplementary Information MOESM1, Chromium run step 8 (PDF text lines 1226–1246); associated manuscript Methods Cell barcoding and reverse transcription (PMC7610614, line 191).',
        limitation='TAP-seq deliberately omits the v2 RT primer containing the TSO. The linked standard Chromium v2 route is a reference preparation, not an equivalent substrate: its template-switched or amplified cDNA must not be imported. The Rev D guide is the checked reference, while the study does not identify a revision. The displayed upstream product inherits no molecular state from the ordinary v2 page.')
    return g


def protocol_graph():
    g = ProtocolGraph("TAP-seq — unperturbed total mouse bone marrow",
                      authority=MARROW_SOURCE, representation="published_instance")
    marrow = Scene()
    marrow.strand("selected cDNA", (
        role("cell barcode", tag="cbc", molecular_feature=CELL_BARCODE),
        role("UMI", tag="umi", molecular_feature=UMI),
        role("mouse transcript interval"),
    ), label="Read-facing regions of a representative cDNA copy")
    library = g.input("marrow_library", "Completed total mouse bone-marrow sample 2 library",
                      K.LIBRARY, state=marrow, primary=True, source=MARROW_SOURCE)
    g.sequence(library, SequencingPlan(
        acquired_roles=("Read 1", "Read 2"),
        deposited_reads=(DepositedReadLayout(
            MARROW_RUN, (("Read 1", 26), ("Read 2", 58)), MARROW_RUN_URL,
        ),),
        limitation="The selected NextSeq 500 archive contains 26- and 58-base mates. The article "
                   "describes an eight-cycle i7 sample index for the general protocol. "
                   "Run-specific index acquisition and native adapter ends remain open.",
    ))
    g.declare_reviewed_scope(("marrow_library",), MARROW_SOURCE)
    g.add_source_item(SourceItem(
        "marrow_library_preparation", "Physical library preparation for mouse bone-marrow sample 2",
        "Figure 4, Table S5 and the exact archive identify the completed analytical library. "
        "Its native primer placements and full preparation are unresolved.",
    ))
    return g

def qc(g,key,stock,label, *, basis=None, assay=None, source=None):
    measured=g.product(key+'_qc',label,K.QC)
    remaining=g.product(key+'_remaining','Remaining source stock after actualQC aliquot',stock.kind,state=stock.state,chemical_state=stock.chemical_state)
    inputs = [(stock, R.TEMPLATE)]
    if basis is not None:
        inputs.append((basis, R.CONDITION))
    g.react(key,label,S.SPLIT,tuple(inputs),(measured,remaining), source=source)
    if assay is not None:
        assay_label, result = assay
        assayed = g.product(key+'_assayed', 'Analytical material from '+key, K.QC)
        outputs = (assayed,) if result is None else (assayed, result)
        g.react(key+'_assay', assay_label, S.GENERIC, ((measured, R.TEMPLATE),),
                outputs, changes_molecule=False, source=source)
        measured = assayed
    g.mark_terminal(Terminal(measured.id,Disposition.QC,'Actual source QC aliquot; not sequenced or molecularly copied.'))
    return remaining

REVIEWED=('cdna', 'outer_forward', 'outer_reverse', 'outer_enzyme', 'outer_product', 'outer_cleanup_selection', 'outer_cleanup_kept', 'outer_cleanup_waste', 'outer_transfer_selected', 'outer_transfer_remainder', 'inner_forward', 'inner_reverse', 'inner_enzyme', 'inner_product', 'inner_cleanup_selection', 'inner_cleanup_kept', 'inner_cleanup_waste', 'inner_transfer_selected', 'inner_transfer_remainder', 'adapters_forward', 'adapters_reverse', 'adapters_enzyme', 'adapters_product', 'adapter_cleanup_selection', 'adapter_cleanup_kept', 'adapter_cleanup_waste', 'outer', 'outer_cleanup', 'outer_transfer', 'inner', 'inner_cleanup', 'inner_transfer', 'adapters', 'adapter_cleanup')
def extra_checks(c,g):
    from storage import sources_root
    source=sources_root()/Path(__file__).resolve().parents[1].name
    original=source/SOURCE_FILE
    if original.exists():
        text=''.join(original.read_text().split())
        for oligo in TRANSCRIBED:
            c('Verified original transcription '+oligo,oligo in text)
    else:c.skip('Original transcription checks','External original unavailable')
    panel = source/SOURCE_PANEL_FILE
    if panel.exists():
        row = next(line.split('\t') for line in panel.read_text().splitlines()
                   if line.startswith('ARFIP2\t'))
        c('Panel 1 ARFIP2 orders match the original worksheet',
          tuple(PANEL1_ARFIP2.values()), tuple(row[1:3]))
    else:
        c.skip('Panel 1 ARFIP2 orders', 'External original unavailable')
    source_checks(c,g)


import illumina as il
import nextera as nx
PANEL1_ARFIP2 = {
    'outer': 'GGCCTGACACCAGTTTTGCC',
    'inner': 'GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGCCCTGGGCCAATGATGTTGC',
}
PARTIAL_READ1='CTACACGACGCTCTTCCGATCT'
CROP_OUTER='AATGGACTATCATATGCTTACCGT'
CROP_INNER=nx.ADAPTOR_S7+'TGTGGAAAGGACGAAACACC'
TARGETED10X=il.P5+'TCTTTCCCTACACGACGCTCTTCCG'
SOURCE_FILE='s41592-020-0837-5_supp_EMS118361-supplement-Table_S6.xlsx.txt'
SOURCE_PANEL_FILE='s41592-020-0837-5_supp_EMS118361-supplement-Table_S1.xlsx.txt'
TRANSCRIBED=(PARTIAL_READ1,CROP_OUTER,CROP_INNER,TARGETED10X[:-3]+'C*C*G')
def primer_state(label):
    if label=='PartialRead1 universal bead-handle primer':return Construct([Segment('PartialRead1',PARTIAL_READ1)])
    if label=='Targeted10X primer':
        sc=Scene();sc.strand('primer',[Segment('Targeted10X',TARGETED10X)],label='Targeted10X; terminal C*C*G phosphorothioate linkages')
        return sc
    if label=='Selected Illumina N7XX reverse index primer':return Construct([
        Segment('P7',il.P7),Segment('sample index','N'*8,'idx',placeholder=True,feature=feature('tap.sample','sample_index','unknown')),
        Segment('N7 primer tail','GTCTCGTGGGCTCGG')])
    return None

def source_checks(c,g):
    c('Actual CROPouter stays in same targetedPCR reaction','outer_crop' in tuple(p.material for p in g.steps['outer'].inputs),True)
    c('Sample index role is structured',primer_state('Selected Illumina N7XX reverse index primer').get('sample index').feature.role,'sample_index')

def conditional_reference_contacts(graph):
    library = Construct(graph.materials['loading_selected'].state.strands['top'].segs)
    r1 = sp.TRUSEQ['R1']
    r2 = sp.NEXTERA['R2']
    i7 = sp.NEXTERA['I1']
    read2_site = sp.locate(library, r2)
    index_site = sp.locate(library, i7)
    if (read2_site is None or read2_site.free5 or read2_site.strand != 'top'
            or read2_site.reads_from != 'Retained nested primer-derived region'
            or index_site is None or index_site.free5 or index_site.strand != 'bottom'
            or index_site.reads_from != "sample index'"):
        raise ValueError('The reference Read 2 and i7 primers must face the target and index respectively')
    read1_spans = sp.feature_spans(library, (r1,), {r1.role: READ_LENGTHS[r1.role]})
    return tuple((span.segment, span.cycles) for span in read1_spans)


def render_page():
    graph = protocol_graph()
    library = graph.materials["marrow_library"]
    plan = graph.sequencing[library.id]
    reads = dict(plan.deposited_reads[0].reads)
    return "\n".join([
        head("TAP-seq"), '<main class="wrap"><h1>TAP-seq</h1>',
        '<p><a href="01_tap_seq.html">Research notes</a></p>',
        '<p>This example follows the completed library from unperturbed total mouse bone marrow '
        'sample 2. The targeted transcript reads distinguish cell types and differentiation states.</p>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table((
            sp.read_spec("Read 1", reads["Read 1"], "Cell barcode and molecular identifier.",
                         "extract"),
            sp.read_spec("Read 2", reads["Read 2"], "Targeted mouse transcript sequence.",
                         "include"),
            sp.read_spec("Index 1 (i7)", "8 in the general method", "Sample index. Acquisition for this "
                         "run remains unassigned.", "undetermined"),
        ), plan.limitation),
        panel(library.state.rows(), caption="Region-level view of one selected cDNA copy"),
        '<p>The cell barcode assigns each transcript read to a cell. The UMI groups repeated '
        'reads from the same molecule within that cell. The resulting expression profiles are '
        'compared with a separately prepared whole-transcriptome reference.</p>',
        '<details><summary>Sample identity and reference comparison</summary>',
        '<p><a href="' + MARROW_RUN_URL + '">Selected NextSeq archive</a> · '
        '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122465">'
        'Whole-transcriptome reference</a></p>',
        '</details>', '</main>',
    ])

def selftest():
    from checks import Check
    c=Check(); g=reference_protocol_graph()
    issues=g.publication_problems()
    c('Only the specific open source obligations block publication', issues, [
        "authoritative source item 'pcr1_stock_arithmetic' is not accounted for",
        "authoritative source item 'native_target_contacts' is not accounted for",
        "authoritative source item 'native_sequence_assignment' is not accounted for",
    ])
    c('Private preview does not claim protocol completion','data-protocol-complete="true"' in render_page(),False)
    extra_checks(c,g)
    ports=lambda key:tuple(p.material for p in g.steps[key].inputs)
    c('separate actual CROPinner component present','inner_crop' in ports('inner'),True)
    c('CROPouter exact polymer retained',g.materials['outer_crop'].state.top(),CROP_OUTER)
    c('CROPinner exact polymer retained',g.materials['inner_crop'].state.top(),CROP_INNER)
    c('one actual outer ReadyMix stock',ports('outer_mix_inventory'),('outer_mix',))
    c('actual nucleotide component consumed','outer_nucleotides' in ports('outer'),True)
    c('actual inner ReadyMix nucleotide consumed','inner_nucleotides' in ports('inner'),True)
    c('source finalQubit typedQC',g.materials['final_qubit_qc'].kind,K.QC)
    c('source finalBioAnalyzer typedQC',g.materials['final_bioanalyzer_qc'].kind,K.QC)
    c('source loading remainder retained',g.terminals['loading_remainder'].disposition,Disposition.UNRESOLVED)
    c('target bases remain a placeholder', list(g.materials['cdna'].state)[-1].placeholder, True)
    c('source existing cell identity structured',g.materials['cdna'].chemical_state['cell_barcode'].role,'cell_barcode')
    c('source UMI retains its original feature',g.materials['cdna'].chemical_state['umi'],UMI)
    c('PCR3 actual contacts stay unresolved', g.steps['adapters'].geometry.availability, 'unavailable')
    c('Read 1 starts at the bead-derived identifiers in the conditional reference',
      conditional_reference_contacts(g), (("10x cell barcode", "1–16"), ("10x UMI", "17–26")))
    c('Mouse archive belongs only to its own library endpoint',
      (protocol_graph().sequencing["marrow_library"].deposited_reads[0].accession,
       g.sequencing["loading_selected"].deposited_reads), (MARROW_RUN, ()))
    c('Remaining marrow preparation blocks publication', protocol_graph().publication_problems(),
      ["authoritative source item 'marrow_library_preparation' is not accounted for"])
    c.report(exit_on_fail=True)

ADDITIONAL_REVIEWED=('outer_mix','outer_mix_inventory','outer_conditions','outer_crop','inner_mix','inner_mix_inventory','inner_conditions','inner_crop','adapters_mix','adapters_mix_inventory','adapters_conditions','outer_qubit','inner_qubit','final_qubit','final_bioanalyzer','loading','loading_selected')
