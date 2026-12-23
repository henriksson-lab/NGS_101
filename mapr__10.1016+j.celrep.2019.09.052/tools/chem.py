"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Scene, Segment, Construct, MolecularState, Workflow, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_model import role, molecule
from protocol_graph import ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, SourceItem, SequencingPlan, DepositedReadLayout, Terminal, Disposition
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from pcr import PCRGeometry
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from page import head, info
from seqprimers import read_spec, read_spec_table

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state):
    reagent = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', K.MOLECULAR, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def end_boundary(label):
    sc = molecule('unassembled ligation-ready geometry', (role(label),))
    return AdapterLigationGeometry('unavailable', 'unavailable', (sc,), label + '; no source-absence claim.')

def render_page():
    g = protocol_graph()
    endpoint = 'nextseq_library'
    plan = g.sequencing[endpoint]
    deposit, = plan.deposited_reads
    recovered = g.materials['library_input']
    route = Workflow(MolecularState('Recovered HEK293 MapR DNA', tuple(recovered.state.rows())),
                     track_graph=False)
    for key, title, caption in (
        ('end_repair_product', 'Make a blunt genomic duplex',
         'End-It repair supplies the duplex for tailing. The two sequenced intervals in this '
         'example align to the human XIST region. The physical ends remain open.'),
        ('a_tail_product', 'Add a 3′ dA tail at each end',
         'The inferred duplex presents the two source-described tailing sites.'),
        ('adapter_ligation_product', 'Add custom adapter arms',
         'INFERRED — both ends gain the 11-bp adapter stem that short-insert mates read after '
         'the insert. The adapter beyond the stem and its barcode remain open.'),
        ('size_select', 'Retain the larger adapter-bearing fragments',
         'The SPRI fraction above 150 bp continues to PCR.'),
        ('lm_pcr_product', 'Amplify the retained library',
         'Q5 ligation-mediated PCR uses custom barcoded Illumina primers. Exact primer contacts and barcode members remain open.'),
    ):
        output = g.materials[key]
        route.react(title, output.state.rows(), name=title, note=caption)
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>MapR</h1>',
        f'<p><a href="{NOTES}">Research notes</a></p>',
        '<p>The HEK293 MapR library profiles genomic DNA released near native R-loops. '
        'The pair locates each recovered fragment. Read density across many fragments '
        'supports the enrichment profile.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table(tuple(
            read_spec(role, f'{length} deposited bases', plan.read_uses[role], 'include')
            for role, length in deposit.reads
        ), 'The matched NextSeq 500 run stores 38 fixed bases from each fragment end. '
           'Original cycles, trimming, custom oligos and index acquisitions remain open.'),
        '<p>The example uses the two mates of SRR7942338 spot 8219. They match opposite '
        'strands at XIST across a 181-base reference span. The central reference gap '
        'sets the display width. The sample’s interior bases and length, physical '
        'termini and sequence beyond the observed windows remain open.</p>',
        '<h2>From recovered MapR DNA to the sequencing library</h2>',
        '<p>The short and detailed methods give different RNA- and protein-removal reagent amounts. '
        'The source wording is recorded below.</p>',
        workflow_panel(route),
        '<details><summary>Full MapR recovery and library workflow</summary>',
        workflow_panel(workflow_from_protocol_graph(g, endpoint)), '</details>',
        '<details><summary>Source wording and matched HEK293 archive</summary>',
        info(SOURCE), info(CAVEAT), info(READOUT),
        f'<p><a href="{deposit.source_url}">Matched run SRR7942338</a></p></details>',
        '</main>',
    ))

def selftest():
    import xml.etree.ElementTree as ET
    from checks import Check
    c = Check(); g = protocol_graph()
    c('Pending source/assembly boundary prevents finished publication', bool(g.publication_problems()))
    c('Private preview has no finished marker', 'data-protocol-complete=' not in render_page())
    c('Every DNA molecular output continues to an operation or explicit terminal',not any(m.kind in {K.MOLECULAR,K.LIBRARY} and m.id not in g.terminals and not any(port.material==m.id for step in g.steps.values() for port in step.inputs) for m in g.materials.values()))
    c('MNase activation uses already introduced fusion, not a new catalytic aliquot',any(port.material=='retained_fusion' and port.role is R.CATALYST for port in g.steps['mnase'].inputs))
    c('RNase/release mixture is not physically discarded',all(g.materials[mid].kind is not K.WASTE for mid in g.steps['stop_rna_release'].outputs))
    from checks import Source,have
    from storage import sources_root
    src=Source(sources_root()/HERE.parent.name/'j.celrep.2019.09.052_PMC6870988.xml.txt','Associated original MapR manuscript, standard get_sources')
    if have(c,src,label='internal source values'):
        text=src.path.read_text()
        c('Detailed printed RNaseA token remains source-qualified','5 0μg RNaseA' in text)
        c('Detailed proteinase stock mass differs from short5microgram method','2.5 μL Proteinase K (20 mg/ml)' in text and '5 μg proteinase K' in text)
    start = g.materials['a_tail_product'].state.strands['top'].segs[:-1]
    c('Recovered insert remains the prior tailed genomic interval',
      g.materials['nextseq_library'].state.strands['fragment'].segs[3:-3], start)
    fragment = g.materials['nextseq_library'].state.strands['fragment'].segs
    c('Both adapter-proximal stems carry the read-through bases',
      (fragment[1].top, fragment[-2].top), (revcomp(READ_THROUGH_STEM), READ_THROUGH_STEM))
    c('Adapter ligation geometry pairs dT with the insert dA',
      g.steps['adapter_ligation'].geometry.cohesive_end_compatibility(), True)
    archive = Source(src.path.parent / 'sra-SRX4776621-full.xml', 'Official SRA XML for SRX4776621')
    if have(c, archive, label='Matched HEK293 MapR archive'):
        doc = ET.parse(archive.path)
        c('Archive instrument and sample identity',
          (doc.findtext('.//EXPERIMENT/TITLE').split(':', 1)[0], doc.findtext('.//INSTRUMENT_MODEL')),
          ('GSM3406753', 'NextSeq 500'))
        deposit, = g.sequencing['nextseq_library'].deposited_reads
        mates = doc.findall(f".//RUN[@accession='{deposit.accession}']/Statistics/Read")
        c('Matched archive holds two fixed 38-base mates',
          [(mate.get('average'), mate.get('stdev')) for mate in mates],
          [(str(length), '0') for _, length in deposit.reads])
    c.report()

def unassembled(label):
    return mixture(('source-derived DNA',(role(label),)),('possible carryover',(role('other original DNA/RNA, reaction fragments or protein carryover; quantities and exact partition unassigned'),)))

def operation(g,ident,label,kind,x,state,reagent,*,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
    stock=g.input(ident+'_stock',reagent,reagent_kind)
    out=g.product(ident+'_product',label,K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular geometry/mixture relation not computed.'} if kind in {S.MAGIC,S.GENERIC} else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    g.react(ident,label,kind,((x,R.TEMPLATE),(stock,reagent_role)),(out,),**kw)
    return out

# Read check 2026-12-23 (SRR7942338, first 20,000 spots): in every spot whose
# mates overlap completely, both mates continue past the insert with
# A + GATCGGAAGAG.  The A is the insert's 3' dA; the following 11 bases are the
# 5' end of the adapter strand joined to that dA.  No longer stretch is reachable
# in 2 x 38 reads, so the rest of the adapter stays a placeholder.
READ_THROUGH_STEM = 'GATCGGAAGAG'
READ_CHECK_SOURCE = ('Bounded read check of SRR7942338 (first 20,000 spots, 2026-12-23): '
                     'adapter read-through after complete mate overlap')

def adapter_end_scene(label):
    sc = Scene()
    sc.strand('dT strand', (
        role('custom adapter sequence beyond the read-through window', inferred=True),
        Segment('Adapter stem complement', revcomp(READ_THROUGH_STEM), inferred=True),
        Segment('Adapter dT', 'T', inferred=True),
    ), label=label)
    sc.anneal('stem strand', (
        Segment('Read-through adapter stem', READ_THROUGH_STEM, inferred=True,
                note='Observed after the insert in both mates of short-insert spots'),
        role('stem-strand continuation beyond the observed bases', inferred=True),
    ), to='dT strand', pair=('Read-through adapter stem', 'Adapter stem complement'), mod5='P',
        unpaired=('stem-strand continuation beyond the observed bases',))
    sc.overhang('dT strand', 'Adapter dT', polarity='3-prime', owner='adapter')
    return sc

def adapted_strand(insert, suffix=''):
    return (
        role('custom adapter sequence beyond the read-through window' + suffix, inferred=True),
        Segment('Adapter stem complement' + suffix, revcomp(READ_THROUGH_STEM), inferred=True),
        Segment('Adapter dT' + suffix, 'T', inferred=True),
        *insert,
        Segment('Insert 3′ dA' + suffix, 'A', inferred=True),
        Segment('Read-through adapter stem' + suffix, READ_THROUGH_STEM, inferred=True),
        role('stem-strand continuation beyond the observed bases' + suffix, inferred=True),
    )

def ligate(g,ident,label,x,adapter_label):
    adapter_scene=adapter_end_scene('INFERRED — custom adapter end seen in read-through')
    adapter=g.input(ident+'_adapter',adapter_label,K.ADAPTER,state=adapter_scene,
                    inferred=True,source=READ_CHECK_SOURCE)
    enzyme=g.input(ident+'_enzyme','source T4DNA ligase',K.CATALYST)
    adapted = Scene()
    *insert, _ = x.state.strands['top'].segs
    *partner, _ = x.state.strands['bottom'].segs
    adapted.strand('fragment', adapted_strand(insert),
                   label='INFERRED — adapter-bearing fragment with XIST read windows')
    adapted.anneal('insert_complement', adapted_strand(partner, ' (opposite end)'), to='fragment',
                   pair=(partner[-1].name, insert[0].name),
                   unpaired=('custom adapter sequence beyond the read-through window (opposite end)',
                             'stem-strand continuation beyond the observed bases (opposite end)'))
    adapted.note('fragment', 'Both ends carry the 11-bp adapter stem seen in read-through. '
                 'The adapter beyond it, the barcode and the outer ends are unassigned.')
    out=g.product(ident+'_product',label,K.MOLECULAR,state=adapted,inferred=True)
    geometry=AdapterLigationGeometry.known(
        'cohesive', x.state, adapter_scene,
        statement='INFERRED — the dA-tailed duplex meets a 3′ dT adapter end. Short-insert mates '
                  'of SRR7942338 read A + GATCGGAAGAG after the insert at both ends, which places '
                  'an 11-bp stem next to the dT. The rest of the custom adapter is not observable '
                  'in the 38-base reads.')
    g.react(ident,label,S.LIGATION,((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(enzyme,R.CATALYST)),(out,),geometry=geometry)
    return out

def amplify(g,ident,label,x,primer_label):
    f=g.input(ident+'_forward',primer_label+' forward member; exact member unassigned',K.OLIGO,state=molecule('forward primer',(role('source primer identity unassembled'),)))
    r=g.input(ident+'_reverse',primer_label+' reverse member; exact member unassigned',K.OLIGO,state=molecule('reverse primer',(role('source primer identity unassembled'),)))
    enzyme=g.input(ident+'_enzyme','source Q5DNApolymerase',K.CATALYST)
    out=g.product(ident+'_product','Amplified library with paired insert interior; residual templates remain',
                  K.LIBRARY,state=x.state,inferred=True)
    g.react(ident,label,S.PCR,((x,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(enzyme,R.CATALYST)),(out,),geometry=PCRGeometry.unavailable(x.state,reason='Exact original adapters/primer/member/strand geometry unassembled.'))
    return out

PCR_PRIMER_EXCEPTIONS = {
    'lm_pcr': (
        'PMC6870988 Library Preparation and Sequencing (line 168) names only Q5 LM-PCR "with custom '
        'barcoded adapters for Illumina sequencing"; the Key Resources oligo list (lines 700-714) and '
        'bioRxiv 457226v1 (lines 450-455) print no library primer. The 2026-12-23 read check of '
        'SRR7942338 reaches only the 11-bp adapter stem next to the dT, not the primer-binding arms or '
        'barcode. The Cell Reports version of record is still unread.'
    ),
}

PAGE_FILE='mapr.html'
TITLE='MapR'
NOTES='01_mapr.html'
SOURCE='<a href="https://doi.org/10.1016/j.celrep.2019.09.052">Defining article</a>; Associated author manuscript PMC6870988 main58, Methods160–244 and SI published FigureS1–S5 legends'
CAVEAT='Selected original2019 detailed MapR branch, not RHΔCUT&RUN control or later2020 revision. Short Methods162 specify5µgRNaseA and5µgProteinaseK, whereas Step-by-Step214/220 print ambiguous RNaseA token5 0µg and2.5µl20mg/mlProteinaseK(50µg); both values remain visible, detailed branch selected without claiming correction. The cited CUT&RUN extraction scope was checked separately from the native MapR library. The exact MapR adapter and primer assignments remain open.'
READOUT = (
    'The paper identifies NextSeq 500. The matched HEK293 MapR replicate 3 '
    '(GSM3406753, SRR7942338) was deposited as paired reads. Official SRA statistics '
    'record two fixed 38-base mates. A prior check of the first 10,000 spots agrees. '
    'The mates read the ends of recovered genomic DNA '
    'fragments, and the analysis uses their mapped density to identify enriched regions. '
    'Original cycle counts, pre-deposit '
    'trimming, index reads and custom adapter assignments remain open.'
)
XIST_READ_1 = 'AATGCCCCTCCTCCAGAAATTATTGATGTGCAAAATGC'
XIST_READ_2 = 'AGGGTGTGAGCAGTTGGGATCTTAATTTAATGGAAAAG'
XIST_MAPPED_SPAN = 181

@dataclass(frozen=True)
class HybridPopulation:
    stage: str
    def __post_init__(self):
        if self.stage not in {'native','cut','rna_processed','bisulfite','second_strand','udg'}:raise ValueError('unsupported selected source population')
    def rows(self):
        sc=Scene()
        sc.strand('template',[role('original hybrid-template genomic DNA; source coordinates and sequence unassigned')],label='original template DNA')
        if self.stage in {'native','cut','rna_processed','bisulfite','second_strand','udg'}:
            sc.strand('displaced',[role('original displaced genomic strand; exposed cytosines selected as C-to-U class' if self.stage in {'bisulfite','second_strand'} else 'UDG-treated displaced-DNA/AP-product class; fragmented state not computed' if self.stage=='udg' else 'original displaced genomic DNA; no U label assigned')],label='displaced DNA, independent strand')
        sc.strand('rna',[role('RNA-fragment population and possible residual hybrid RNA; no physical discard' if self.stage in {'rna_processed','second_strand','udg'} else 'RNA associated noncovalently with template DNA; not a covalent DNA extension')],label='RNA or RNA-derived products')
        if self.stage in {'second_strand','udg'}:
            sc.strand('new_dna',[role('new dUTP-containing DNA second strand' if self.stage=='second_strand' else 'UDG-treated dU-DNA/AP-product class; exact secondary fragmentation unassembled')],label='new DNA, independent polymer')
        if self.stage=='udg':sc.strand('free_bases',[role('excised uracil and other reaction products remain until actual cleanup')],label='reaction products, not sequenced base calls')
        sc.strand('other',[role('other genomic DNA/protein and possible background or digestion fragments; recovery unquantified')],label='other physical material')
        return sc.rows()

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    current=g.input('cells','unfixed source cells with native R-loop population',K.MOLECULAR,state=HybridPopulation('native'),primary=True)
    current=cleanup(g,'cell_wash','Source wash buffer; centrifuge600g3min and repeat',current,current.state)
    current=operation(g,'immobilize','ConcanavalinA beads, source binding buffer preparation and1h roomtemperature binding',S.BINDING,current,current.state,'source washed ConA-coated beads',reagent_kind=K.SELECTION,reagent_role=R.SELECTION)
    current=cleanup(g,'magnetic_transfer','Magnetic removal of liquid after source cell immobilization',current,current.state)
    current=operation(g,'permeabilize','Source0.02%digitonin Dig-wash permeabilization',S.GENERIC,current,current.state,'source Dig-wash buffer')
    current = operation(g, 'target', 'Bind GST–RHΔ–MNase under calcium-free conditions',
                        S.BINDING, current, current.state, 'Source 1 µM GST–RHΔ–MNase, overnight '
                        'at 4 °C. MNase-only is a separate control.',
                        reagent_kind=K.MOLECULAR, reagent_role=R.STRUCTURAL)
    current = cleanup(g, 'target_washes', 'Wash three times in Dig-wash buffer',
                      current, current.state)
    targeted = g.product('targeted_cells', 'Washed targeted cell preparation', K.MOLECULAR,
                         state=current.state)
    retained = g.product('retained_fusion', 'Target-bound MNase component of the washed preparation',
                         K.CATALYST)
    g.react('target_inventory', 'Identify the nuclease retained after washing', S.GENERIC,
            ((current, R.TEMPLATE),), (targeted, retained), changes_molecule=False)
    calcium = g.input('calcium', '2 µL of 100 mM CaCl₂; incubate at 0 °C for 30 min', K.MOLECULAR)
    fragmented = g.product('mnase_product', 'Fusion-targeted cleavage before physical release',
                           K.MOLECULAR, state=HybridPopulation('cut'))
    g.react('mnase', 'Activate and digest with the retained MNase', S.DIGESTION,
            ((targeted, R.TEMPLATE), (retained, R.CATALYST), (calcium, R.STRUCTURAL)),
            (fragmented,))
    current=fragmented
    # Copresent components of the one source-named 2X STOP stock. These views
    # neither prescribe separate additions nor introduce an extra enzyme dose.
    spike=g.input('yeast_spike','Copresent heterologous yeast DNA component of source 2X STOP buffer; no exact sequence assigned',K.MOLECULAR,state=unassembled('source spike-in genomic DNA'))
    stop = g.input('stop_buffer', 'Copresent 2× STOP buffer and carrier components: NaCl, EDTA, '
                   'EGTA, digitonin and linear acrylamide', K.CONDITION)
    rnase = g.input('stop_rnase', 'RNase A already present in the STOP stock; detailed printed '
                    '5 0 µg and short 5 µg remain unresolved', K.CATALYST)
    stop_source = 'PMC6870988 accepted manuscript, detailed MapR steps at JATS lines 216–220'
    quenched = g.product('stopped_chromatin', 'Quenched chromatin and copresent STOP components',
                         K.MOLECULAR, state=current.state)
    g.react('stop_mnase', 'Quench MNase with the single 2× STOP addition', S.QUENCHING,
            ((current, R.TEMPLATE), (stop, R.CONDITION), (spike, R.STRUCTURAL),
             (rnase, R.CATALYST)), (quenched,), source=stop_source)
    release_condition = g.input('release_condition', '37 °C release interval after STOP addition',
                                K.CONDITION)
    released = g.product('release_mixture', 'RNase-treated chromatin release mixture before centrifugation',
                         K.MOLECULAR, state=HybridPopulation('rna_processed'))
    g.react('stop_rna_release', 'Warm the stopped preparation for chromatin release with RNase A already present',
            S.DIGESTION, ((quenched, R.TEMPLATE), (rnase, R.CATALYST), (release_condition, R.CONDITION)),
            (released,), source=stop_source)
    current=cleanup(g,'supernatant','Source16000g5min4C and magnetic separation; transfer supernatant',released,released.state)
    current=operation(g,'proteolyze','SDS/proteinaseK70C10min; detailed2.5µl20mg/ml(50µg) versus short5µg discrepancy',S.DEPROTEINIZATION,current,current.state,'source ProteinaseK withSDS; peptide products retained',reagent_kind=K.CATALYST,reagent_role=R.CATALYST)
    current=cleanup(g,'organic','Source phenol/chloroform/isoamyl extraction and phase-lock aqueous transfer',current,unassembled('recovered MapR DNA; RNA/protein-product carryover unquantified'))
    current = operation(g, 'ethanol_precipitate', 'Mix upper aqueous phase with the precipitation stock',
                        S.GENERIC, current, current.state,
                        'Ammonium acetate, linear acrylamide and cold ethanol')
    current = cleanup(g, 'ethanol_pellet', 'Centrifuge and remove the precipitation supernatant',
                      current, current.state)
    current = cleanup(g, 'ethanol', 'Wash the DNA pellet in 75% ethanol and remove the wash',
                      current, current.state)
    current = operation(g, 'redissolve_pellet', 'Dissolve the retained dried pellet in 20 µL buffer',
                        S.GENERIC, current, current.state, 'Tris–EDTA resuspension buffer')
    allocation_source = 'PMC6870988 detailed MapR protocol, lines 240–242'
    library_input = g.product('library_input', '7 µL recovered MapR DNA for library preparation',
                              K.MOLECULAR, state=current.state, source=allocation_source)
    remaining = g.product('recovery_balance', 'Unallocated recovered DNA',
                          K.MOLECULAR, state=current.state, source=allocation_source)
    g.react('allocate_library_input', 'Take the reported aliquot for library preparation',
            S.SPLIT, ((current, R.TEMPLATE),), (library_input, remaining),
            changes_molecule=False, source=allocation_source)
    g.mark_terminal(Terminal(remaining.id, Disposition.UNRESOLVED,
                             'The detailed protocol assigns only the library aliquot.'))
    g.declare_reviewed_scope(('allocate_library_input',), allocation_source)
    gap = XIST_MAPPED_SPAN - len(XIST_READ_1) - len(XIST_READ_2)
    body = Construct([
        Segment('Schematic flank before the first read window', 'XXXX', placeholder=True),
        Segment('Read 2 observed bases on the XIST reference forward strand', XIST_READ_2, inferred=True),
        Segment('Reference-width gap between mate windows', 'X' * gap, placeholder=True,
                note='105 reference bases; the physical sample interval is unassigned'),
        Segment('Read 1 observed bases oriented to the same strand', revcomp(XIST_READ_1), inferred=True),
        Segment('Schematic flank after the last read window', 'XXXX', placeholder=True),
    ], name='INFERRED — representative MapR fragment from SRR7942338 spot 8219')
    repaired = blunt_duplex_scene(body, label='INFERRED — representative blunt duplex')
    current = operation(g, 'end_repair', 'INFERRED — End-It repair yields a blunt duplex for dA tailing',
                        S.END_REPAIR, library_input, repaired, 'End-It repair reagents',
                        reagent_kind=K.CATALYST, reagent_role=R.CATALYST)
    tail = dA_tailed_scene(
        EndPreparedDuplex(body, five_prime_phosphate=None, overhang_inferred=True),
        label='INFERRED — representative dA-tailed MapR duplex',
    )
    tail_source = 'PMC6870988 Library Preparation; Enzymatics P7010 specification Rev 02, usage instructions'
    klenow = g.input('a_tail_stock', 'Enzymatics Klenow exo-minus', K.CATALYST,
                      source=tail_source)
    datp = g.input('a_tail_datp', 'Kit-reference dATP contributor', K.MOLECULAR,
                   inferred=True, source=tail_source)
    tailed = g.product('a_tail_product', 'Representative MapR DNA with 3′ dA tails',
                       K.MOLECULAR, state=tail, inferred=True)
    g.react('a_tail', 'INFERRED reference substrate — add dA with Klenow exo-minus',
            S.TAILING, ((current, R.TEMPLATE), (klenow, R.CATALYST), (datp, R.STRUCTURAL)),
            (tailed,), source=tail_source)
    g.declare_reviewed_scope((klenow.id, datp.id, 'a_tail'), tail_source)
    current = tailed
    current=ligate(g,'adapter_ligation','Source custom adapter/T4DNA ligation',current,'source custom Illumina-compatible adapter')
    library_source = 'MapR associated manuscript PMC6870988, Library Preparation and Sequencing, line 168'
    beads = g.input('size_select_condition', 'SPRI for selection of fragments greater than 150 bp',
                    K.SELECTION, source=library_source)
    selected = g.product('size_select', 'SPRI-retained adapter-bearing library fragments',
                         K.MOLECULAR, state=current.state)
    excluded = g.product('size_select_waste', 'Material outside the retained size selection', K.WASTE)
    g.react('size_select_step', 'Select library fragments greater than 150 bp with SPRI',
            S.SELECTION, ((current, R.TEMPLATE), (beads, R.SELECTION)), (selected, excluded),
            changes_molecule=False, source=library_source)
    g.discard(excluded, 'Size-selection workup fraction outside the reported library.')
    current=amplify(g,'lm_pcr','Source Q5 ligation-mediated PCR; cycle count unassigned',selected,'source custom barcoded Illumina primers')
    g.declare_reviewed_scope((
        'adapter_ligation_adapter', 'adapter_ligation_enzyme', 'adapter_ligation',
        beads.id, 'size_select_step', 'lm_pcr_forward', 'lm_pcr_reverse', 'lm_pcr_enzyme', 'lm_pcr',
    ), library_source)
    acquisition_source = 'Associated manuscript PMC6870988, Library Preparation and Sequencing'
    sequencer = g.input('nextseq', 'Illumina NextSeq 500', K.CONDITION,
                        source=acquisition_source)
    submission = g.product('nextseq_library', 'MapR library submitted to the NextSeq',
                           K.LIBRARY, state=current.state)
    g.react('submit_library', 'Submit the amplified library to the NextSeq 500', S.GENERIC,
            ((current, R.TEMPLATE), (sequencer, R.CONDITION)), (submission,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((sequencer.id, 'submit_library', submission.id), acquisition_source)
    g.sequence(submission, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'), limitation=READOUT,
        read_uses={'Read 1': 'Map one end of the recovered genomic fragment.',
                   'Read 2': 'Map the opposite end for the genomic enrichment profile.'},
        deposited_reads=(DepositedReadLayout(
            'SRR7942338', (('Read 1', 38), ('Read 2', 38)),
            'https://www.ncbi.nlm.nih.gov/sra/SRR7942338',
        ),),
    ))
    # Display terminal aliases are physical material IDs, not new molecular transformations.
    g.declare_reviewed_scope(('target_inventory','calcium','mnase','yeast_spike','stop_buffer','stop_rnase','stop_mnase','release_condition','stop_rna_release'),'Associated manuscript PMC6870988 main Methods162 and detailed steps208–216. One STOP stock is represented by copresent components; no extra dosing or exact RNA/product geometry is claimed.')
    g.declare_reviewed_scope(
        ('cells', 'cell_wash_condition', 'cell_wash_step', 'immobilize_stock', 'immobilize',
         'magnetic_transfer_condition', 'magnetic_transfer_step', 'permeabilize_stock',
         'permeabilize', 'target_stock', 'target', 'target_washes_condition', 'target_washes_step'),
        'PMC6870988 detailed MapR protocol, cell collection through target binding and Dig-wash '
        'steps, JATS lines 172–206. Scope is the use of prepared reagent in host cells.')
    g.declare_reviewed_scope(
        ('supernatant_condition', 'supernatant_step', 'proteolyze_stock', 'proteolyze',
         'organic_condition', 'organic_step', 'ethanol_precipitate_stock', 'ethanol_precipitate',
         'ethanol_pellet_condition', 'ethanol_pellet_step', 'ethanol_condition', 'ethanol_step',
         'redissolve_pellet_stock', 'redissolve_pellet'),
        'PMC6870988 detailed MapR release and recovery steps, JATS lines 220–239. '
        'This record covers the physical transfers and workups; the unresolved Proteinase K wording stays qualified.')
    g.declare_reviewed_scope(('end_repair_stock', 'end_repair'),
        'PMC6870988 Library Preparation and Sequencing, text line 168, names End-It repair before dA tailing; '
        'exact stock and molecular product occupancy stay open.')
    g.add_source_item(SourceItem('pending_originals','Historical MapR custom adapter and run construction','Skene 2018 was checked for the delegated CUT&RUN context. MapR describes its own custom adapter library steps. The printed EMSA oligos belong to a separate binding assay. They cannot establish a library adapter or primer. Exact study oligos and run geometry remain open.'))
    return g
