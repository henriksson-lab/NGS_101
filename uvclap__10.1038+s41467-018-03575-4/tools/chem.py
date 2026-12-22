"""Source-local uvCLAP preparation for the selected HEK293 hDHX9 replicate A library."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
from chemdraw import (Construct, MolecularState, Segment, Scene, Workflow, complement_segments,
                      feature, revcomp, workflow_from_protocol_graph, workflow_panel)
from page import head, info
import illumina as il
import seqprimers as sp
from protocol_graph import (AnnotationSlot, DepositedReadLayout, ProtocolGraph, MaterialKind as K,
                            InputRole as R, StepKind as S, Terminal, Disposition, SourceClaim,
                            SourceCoverage, SourceDiscrepancy, SourceItem, SequencingPlan)
from protocol_views import SequencingReadout, assemble_page
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, StrandPCRGeometry
from circular import CircularizationGeometry
from protocol_model import closed_circle, role
SOURCE = ('Published PMC5861125 Methods 171 and 183–201, MOESM1 Fig. S1 and Table 7, '
          'and archive sample GSM2258636, F1 hDHX9 repA.')
PAGE_FILE = 'uvclap.html'
TAG = 'TGATA'
GEO_SOURCE = 'GSM2258636 Extract_protocol and Description, F1 hDHX9 repA'
ICLIP_SOURCE = 'König et al. 2011, DOI 10.3791/2638, §§12–13; cited by GSM2258636'
ROX2_SOURCE = 'Ilik et al. 2017, Genes Dev. 31:1973, PMC5710142, Methods "uvCLAP"'
READ_SOURCE = ('Bounded read check: first 200,000 pairs of SRR3997085 and first 100,000 '
               'Read 1 records of SRR3997086/87 (ENA FASTQ, untrimmed)')
DHX9_RUNS = tuple(
    DepositedReadLayout(run, (('Read 1', 75), ('Read 2', 75)),
                       f'https://www.ncbi.nlm.nih.gov/sra/{run}')
    for run in ('SRR3997085', 'SRR3997086', 'SRR3997087')
)
# Read-through after the Read 2 adapter in Read 1 of each run (reverse complement of the
# six primer positions printed as NNNNNN). Observed values, not a source-printed index.
OBSERVED_INDEX_READTHROUGH = {'SRR3997085': 'GGTAGC', 'SRR3997086': 'CTAGCT', 'SRR3997087': 'TAATCG'}
P5_PRIMER=il.TRUSEQ_P5_FULL
P7_PATTERN=il.P7+'N'*6+il.TRUSEQ_READ2
PCR_SAMPLE_INDEX=feature('uv_pcr_sample','sample_index','fixed')
# Interval shared by the 3' linker and the RT primer. The reads show it after the
# replicate tag; it is also the 3' end of the printed reverse PCR primer.
LINKER_RT_SITE = revcomp(il.TRUSEQ_READ2)[:21]           # AGATCGGAAGAGCACACGTCT
RT_READ1_ARM = revcomp(P5_PRIMER[-19:])                  # AGATCGGAAGAGCGTCGTG
RT_BAMHI_PART = 'GATCC'                                  # with the preceding G forms GGATCC


@dataclass(frozen=True)
class TagLayout:
    """Local tag geometry for the selected, source-identified library."""
    five_tag:str=TAG
    replicate_pattern:str='DYRRY'
    inferred:bool=True
    def __post_init__(self):
        if len(self.five_tag)!=5 or set(self.five_tag)-set('ACGT') or self.replicate_pattern not in {'DRYYR','DYRRY'}:raise ValueError('Explicit5baseconditiontag and one of two source replicate-pattern families required')
    @property
    def replicate_meanings(self):
        # Both meanings are structured locally; one Segment feature alone cannot express both.
        return (feature('uv_replicate','sample_index','degenerate'),feature('uv_rep_random','umi','degenerate',note='Replicate family membership and within-family variation both carry information; complete read geometry unassembled'))
    def five_window(self):
        return Construct([Segment('UMI left','NNN',placeholder=True,inferred=self.inferred,feature=feature('uv_umi_left','umi','random',group='uv_umi',part='left')),Segment('condition tag',self.five_tag,inferred=self.inferred,feature=feature('uv_condition','sample_index','fixed')),Segment('UMI right','NN',placeholder=True,inferred=self.inferred,feature=feature('uv_umi_right','umi','random',group='uv_umi',part='right'))])
    def replicate(self):
        return Segment(
            '3′ replicate tag', self.replicate_pattern, placeholder=True, inferred=True,
            feature=self.replicate_meanings[0],
            note='Read-oriented as in Read 1. The GSM2258636 label RYYR is the core as it '
                 'appears at the start of Read 2; Read 2 starts RYYRH, the reverse complement of DYRRY.')


def rt_primer_parts(tags):
    """The barcoded RT primer, 5′→3′, as reconstructed from read-through and iCLIP layout."""
    window = tags.five_window().segments
    return (
        Segment('UMI right (RT primer copy)', 'NN', placeholder=True, inferred=True,
                feature=window[2].feature),
        Segment('condition tag (RT primer copy)', revcomp(tags.five_tag), inferred=True,
                feature=window[1].feature),
        Segment('UMI left (RT primer copy)', 'NNN', placeholder=True, inferred=True,
                feature=window[0].feature),
        Segment('Read 1-side arm', RT_READ1_ARM, inferred=True),
        Segment('BamHI-site remainder', RT_BAMHI_PART, inferred=True),
        Segment('Linker-complementary 3′ arm', revcomp(LINKER_RT_SITE), inferred=True),
    )


def unknown(label):
    s=Scene();s.strand('mixture',[Segment('unassembled','['+label+']',placeholder=True)]);return s

def op(g,key,x,label,reagent='Source catalysts/conditions; complete mixture inventory unassembled',kind=S.MAGIC,*,state=None,condition=None):
    is_enzyme=kind in {S.DIGESTION,S.DEPROTEINIZATION,S.REVERSE_TRANSCRIPTION}
    stock=g.input(key+'_stock',reagent,K.CATALYST if is_enzyme else K.CONDITION);y=g.product(key+'_product',label+'; companions/reagents retained until source separation',K.MOLECULAR,state=state)
    kwargs={'reason':'Source-known operation; exact molecular geometry and full conditions remain unassembled.'}if kind==S.MAGIC else {}
    inp=[(x,R.TEMPLATE),(stock,R.CATALYST if is_enzyme else R.CONDITION)]
    if condition:inp.append((g.input(key+'_condition',condition,K.CONDITION),R.CONDITION))
    g.react(key,label,kind,inp,(y,),**kwargs);return y

def separate(g,key,x,label,*,state=None):
    r=g.input(key+'_selection',label,K.SELECTION);y=g.product(key+'_retained','Source retained physical preparation; exact composition/carryover unassigned',K.MOLECULAR,state=state);w=g.product(key+'_removed','Actual source separated/unbound/matrix fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(r,R.SELECTION)),(y,w));g.discard(w,'Source physical separation only; no perfect target/background classifier.');return y

def protocol_graph():
    g=ProtocolGraph('uvCLAP — hDHX9 FLAG/streptavidin RNA library',authority=SOURCE,representation='published_instance')
    x=g.input('cells','HEK293 F1 hDHX9 repA source sample',K.BIOLOGICAL,primary=True)
    x=op(g,'uv',x,'Crosslink protein to RNA with UV-C',
         reagent='UV-C light at about 254 nm',condition='0.15 mJ/cm² as printed; no unit conversion')
    method_source = 'Published uvCLAP procedure, PMC5861125 JATS line 171, HEK293 FLAG path'
    spin = g.input('harvest_centrifugation', 'Source centrifugation before freezing',
                   K.CONDITION, source=method_source)
    pellet = g.product('crosslinked_cell_pellet', 'Pelleted UV-crosslinked HEK293 cells', K.BIOLOGICAL)
    supernatant = g.product('harvest_supernatant', 'Separated pre-lysis supernatant', K.MOLECULAR)
    g.react('harvest_cells', 'Pellet the crosslinked cells before storage', S.CLEANUP,
            ((x,R.TEMPLATE),(spin,R.CONDITION)), (pellet,supernatant), source=method_source)
    g.mark_terminal(Terminal(supernatant.id,Disposition.UNRESOLVED,'Outside the pelleted cell preparation.'))
    storage = g.input('pellet_storage_condition','Snap-freeze in liquid nitrogen; hold at −80 °C',
                      K.CONDITION,source=method_source)
    stored = g.product('stored_cell_pellet','Pellet after the source storage hold',K.BIOLOGICAL)
    g.react('store_pellet','Store the crosslinked pellet before extraction',S.GENERIC,
            ((pellet,R.TEMPLATE),(storage,R.CONDITION)),(stored,),
            changes_molecule=False,source=method_source)
    lysis = g.input('flag_lysis_buffer','Lysis buffer for the published FLAG pulldown',
                   K.CONDITION,source=method_source)
    lysate = g.product('harvest_lysis_product','Thawed pellet lysate for FLAG capture',K.MOLECULAR)
    g.react('harvest_lysis','Thaw, lyse in the FLAG buffer and mildly sonicate',S.EXTRACTION,
            ((stored,R.TEMPLATE),(lysis,R.CONDITION)),(lysate,),source=method_source)
    g.declare_reviewed_scope((spin.id,'harvest_cells',storage.id,'store_pellet',lysis.id,'harvest_lysis'),method_source)
    x = lysate
    x=separate(g,'flag_capture',x,'Retain hDHX9-associated material on anti-FLAG M2 beads')
    x=separate(g,'flag_peptide_release',x,'Recover the FLAG-peptide eluate from the first bead matrix')
    x=separate(g,'streptavidin',x,'Capture the biotinylated protein on MyOne C1 beads and wash at high stringency')
    x=op(g,'rna_trim',x,'Trim crosslinked RNA with RNase I and remove DNA',
         reagent='TURBO DNase and diluted RNase I (1:2000–1:8000 from 100 U/µL) in NDB',
         kind=S.DIGESTION,condition='37 °C for 3 min, then immediate cooling on ice')
    rna_part = role("Selected RNA after end dephosphorylation")
    rna_view = Scene()
    rna_view.strand("selected RNA end", [rna_part], mod3="OH")
    rna_view.ligation_end("selected RNA end", rna_part.name, kind="single-strand", polarity="3-prime")
    pnk_source = 'Published PMC5861125 Methods line 171, ribonucleoprotein preparation'
    pnk = g.input("pnk_stock", "Reported T4 PNK contribution", K.CATALYST, source=pnk_source)
    buffer = g.input("pnk_buffer", "Low-pH MES buffer with salt, MgCl₂ and Tween-20",
                     K.CONDITION, source=pnk_source)
    inhibitor = g.input("pnk_rnasin", "Reported RNasin contribution", K.MOLECULAR, source=pnk_source)
    repaired = g.product("pnk_product", "End-treated RNA and residual reaction material",
                         K.MOLECULAR, state=rna_view)
    g.react("pnk", "Dephosphorylate cyclic RNA phosphate ends before linker ligation",
            S.DEPHOSPHORYLATION, ((x, R.TEMPLATE), (pnk, R.CATALYST), (buffer, R.CONDITION),
                                  (inhibitor, R.STRUCTURAL)), (repaired,), source=pnk_source)
    g.declare_reviewed_scope(("pnk_stock", "pnk_buffer", "pnk_rnasin", "pnk"), pnk_source)
    x = repaired
    tags = TagLayout()
    replicate = tags.replicate()
    linker_site = Segment('Linker RT-primer site', LINKER_RT_SITE, inferred=True)
    linker_view = Scene()
    linker_view.strand("preadenylated linker", [replicate, linker_site], mod5="App",
                       label="INFERRED — replicate-A 3′ linker; 3′ end and block unpublished")
    linker_view.ligation_end("preadenylated linker", replicate.name,
                             kind="single-strand", polarity="5-prime")
    a = g.input("adapter3", "Replicate-A preadenylated 3′ linker (L3-type)", K.ADAPTER,
                state=linker_view, inferred=True, source=READ_SOURCE + '; ' + ROX2_SOURCE)
    e = g.input("rna_ligase", "T4 RNA ligase 1", K.CATALYST)
    ligated_view = Scene()
    ligated_view.strand("RNA–linker", [rna_part, replicate, linker_site],
                        label="INFERRED — linker-tagged RNA")
    ligated_view.junction("RNA–linker", rna_part.name, replicate.name)
    y = g.product("rna_adapter_mixture", "Adapter-ligated RNA plus other RNA and reaction material",
                  K.MOLECULAR, state=ligated_view)
    g.react("rna_adapter", "Ligate the preadenylated 3′ linker", S.LIGATION,
            ((x, R.TEMPLATE), (a, R.STRUCTURAL), (e, R.CATALYST)), (y,),
            geometry=AdapterLigationGeometry.known(
                "single-strand", rna_view, linker_view,
                statement="Figure S1 and Methods establish preadenylation and the order of PNK "
                          "treatment and ligation. The selected RNA 3′ hydroxyl is shown. Read-through "
                          "in the matched runs places the replicate tag and then AGATCGGAAGAGCACACGTCT "
                          "directly after the insert; the linker 3′ end is unpublished."))
    x=separate(g,'adapter_wash',y,'Wash away excess linker on the beads')
    x=op(g,'pk',x,'Release the 3′-tagged RNA from protein with proteinase K',reagent='Proteinase K',kind=S.DEPROTEINIZATION)
    x=separate(g,'column',x,'Recover RNA on a Zymo DNA Clean and Concentrator column')
    primer_parts = rt_primer_parts(tags)
    cdna_parts = (*primer_parts, *complement_segments([rna_part, replicate]))
    rt_view = Scene()
    rt_view.strand('RNA–linker', [rna_part, replicate, linker_site], label='Linker-tagged RNA')
    rt_view.anneal('new cDNA', cdna_parts, to='RNA–linker',
                   pair=(primer_parts[-1].name, linker_site.name), mod5='P',
                   unpaired=(rna_part.name + "'", rna_part.name),
                   label='INFERRED — barcoded RT primer extended into cDNA')
    rt_primer_view = Scene()
    rt_primer_view.strand('RT primer', primer_parts, mod5='P',
                          label='INFERRED — hDHX9 barcoded RT primer (TGATA condition)')
    rt_stock = g.input('rt_stock', 'SuperScript III and dNTPs; exact buffer and time unpublished', K.CATALYST)
    rt_primer = g.input('rt_primer', 'Barcoded RT primer for the hDHX9 condition', K.OLIGO,
                        state=rt_primer_view, inferred=True, source=READ_SOURCE + '; ' + ICLIP_SOURCE)
    rt_product = g.product('rt_product', 'First-strand cDNA on the linker-tagged RNA; companions retained',
                           K.MOLECULAR, state=rt_view, inferred=True)
    g.react('rt', 'INFERRED — prime reverse transcription on the linker', S.REVERSE_TRANSCRIPTION,
            ((x, R.TEMPLATE), (rt_primer, R.STRUCTURAL), (rt_stock, R.CATALYST)), (rt_product,))
    x = rt_product
    other=g.input('other_cdnas','Independent biological replicate, condition and mock-control cDNAs',K.MOLECULAR,primary=True);pool=g.product('cdna_pool','Pooled cDNAs before gel and joint PCR; no independent normalization asserted',K.MOLECULAR,state=x.state);g.react('joint_pool','Mix the relevant RT products before gel fractionation',S.POOL,((x,R.TEMPLATE),(other,R.TEMPLATE)),(pool,))
    linear = Scene()
    linear.strand('cDNA', cdna_parts, label='INFERRED — denatured first-strand cDNA',
                  mod5='P', mod3='OH')
    gel_source = 'Published uvCLAP Methods, human uvCLAP procedure, PMC5861125 line 171.'
    gel_matrix = g.input('cdna_gel_matrix', '6% polyacrylamide and 6 M urea', K.SELECTION,
                         source=gel_source)
    selected_gel = g.product('selected_cdna_gel', 'Selected pooled cDNA gel fractions',
                             K.MOLECULAR, state=linear)
    other_regions = g.product('other_cdna_gel_regions', 'Gel regions outside the chosen cDNA fractions',
                              K.WASTE)
    g.react('urea_page', 'Separate the pooled cDNA by denaturing PAGE', S.SELECTION,
            ((pool, R.TEMPLATE), (gel_matrix, R.SELECTION)), (selected_gel, other_regions),
            source=gel_source, changes_molecule=False)
    g.discard(other_regions, 'Outside the selected denaturing gel fractions.')
    x = separate(g, 'cdna_recover_from_gel', selected_gel,
                 'Recover the selected cDNA from the gel for circularization', state=linear)
    g.declare_reviewed_scope(('cdna_gel_matrix', 'cdna_recover_from_gel'), gel_source)
    ligase = g.input('circle_stock', 'CircLigase (CircLigase II in the cited iCLIP and roX2 procedures)', K.CATALYST)
    circularized = g.product(
        'circle_product', 'Circularized selected cDNA and co-present reaction products',
        K.MOLECULAR, inferred=True,
        state=closed_circle('INFERRED — selected cDNA circle', cdna_parts,
                            closure_label='cDNA 3′ end joined to the RT-primer 5′ phosphate'))
    g.react('circle', 'INFERRED — join the ends of gel-recovered cDNA',
            S.CIRCULARIZATION, ((x, R.TEMPLATE), (ligase, R.CATALYST)), (circularized,),
            geometry=CircularizationGeometry.known(
                'single-strand intramolecular ligation',
                statement='The study reports CircLigase. The period product manual establishes '
                          'ligation of a 5′ monophosphate to its own 3′ hydroxyl. The RT primer '
                          '5′ end supplies the phosphate in the iCLIP layout.'))
    g.declare_reviewed_scope(('urea_page', 'circle_stock', 'circle'),
                             'Published Methods 171 and MOESM1 Fig. S1; CircLigase manual p. 2; ' + ROX2_SOURCE)
    x = circularized
    linear_parts = (primer_parts[4], primer_parts[5], *cdna_parts[6:], *primer_parts[:4])
    opened=Scene()
    opened.strand('linear cDNA', linear_parts, mod5='P', mod3='OH',
                  label='INFERRED — cDNA reopened at the RT-primer BamHI site')
    bamhi = g.input('linearize_stock', 'BamHI (FastDigest in the cited iCLIP procedure)', K.CATALYST,
                    source=ICLIP_SOURCE + '; ' + ROX2_SOURCE, inferred=True)
    cut_oligo = g.input('cut_oligo', 'Cut oligo forming a local BamHI duplex; uvCLAP sequence unpublished',
                        K.OLIGO, source=ICLIP_SOURCE, inferred=True)
    reopened = g.product('linearize_product', 'Reopened cDNA plus cut oligo, uncut circles and reaction material',
                         K.MOLECULAR, state=opened, inferred=True)
    g.react('linearize', 'INFERRED — reopen the circle with BamHI on an annealed cut oligo', S.DIGESTION,
            ((x, R.TEMPLATE), (cut_oligo, R.STRUCTURAL), (bamhi, R.CATALYST)), (reopened,),
            source=ICLIP_SOURCE)
    x = reopened
    f=g.input('pcr_forward','Published ScriptSeq forward primer',K.OLIGO,
              state=Construct([Segment('source ScriptSeq P5',P5_PRIMER)]))
    r=g.input('pcr_reverse','Published ScriptSeq reverse primer pattern',K.OLIGO,
              state=Construct([Segment('source P7',il.P7),
                               Segment('PCR sample index','N'*6,placeholder=True,feature=PCR_SAMPLE_INDEX),
                               Segment('source Read 2 handle',il.TRUSEQ_READ2)]))
    e=g.input('pcr_catalyst','AccuPrime Supermix 1 in the cited iCLIP PCR; uvCLAP enzyme not restated',
              K.CATALYST, source=ICLIP_SOURCE, inferred=True)
    window = tags.five_window().segments
    insert = Segment('Crosslinked RNA-derived insert', 'XXX...XXX', placeholder=True)
    endpoint=Construct([
        Segment('installed ScriptSeq forward primer',P5_PRIMER,inferred=True),
        *window, insert, replicate,
        Segment('installed Read 2 handle complement',revcomp(il.TRUSEQ_READ2),inferred=True),
        Segment('PCR sample index complement','N'*6,placeholder=True,inferred=True,feature=PCR_SAMPLE_INDEX),
        Segment('installed P7 complement',revcomp(il.P7),inferred=True),
    ],name='Inferred uvCLAP library (Read 1 orientation)')
    lib=g.product('library','Jointly amplified sequencing preparation with primer-defined ends',
                  K.LIBRARY, state=Scene.duplex(endpoint.segments, label=endpoint.name),
                  inferred=True)
    g.react('joint_pcr','INFERRED — amplify the reopened cDNA with the ScriptSeq primers',
            S.PCR,((x,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(e,R.CATALYST)),(lib,),
            geometry=StrandPCRGeometry(
                opened,
                (PCRStrandContact('linear cDNA', f.id, f.state, len(RT_READ1_ARM)),),
                'The forward primer 3′ end pairs with the Read 1-side arm at the cDNA 3′ end. '
                'The reverse primer acts on the first copy through the linker-complementary arm; '
                'its 3′ 22 bases match the reopened end in the read-through.'))
    g.sequence(lib, SequencingPlan(
        library=endpoint,
        primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['R2']),
        acquired_roles=('Read 1', 'Read 2'),
        unassigned_roles=('Index 1 (i7)',),
        read_lengths={'Read 1': 75, 'Read 2': 75},
        read_uses={'Read 1': 'extract_then_include', 'Read 2': 'extract_then_include'},
        deposited_reads=DHX9_RUNS,
        limitation='The three matched HiSeq 2000 runs store two fixed, untrimmed 75-base reads per '
                   'spot and correspond to three PCR-index size fractions. Read-through after the '
                   'Read 2 adapter shows GGTAGC, CTAGCT and TAATCG at the index positions of '
                   'SRR3997085, -86 and -87. No index read is deposited. Deduplication combines both '
                   'mapped starts with the UMIs. Methods line 201 clips 5/10 bases from the first/second '
                   'mate; the GEO record gives 10/5.'))
    g.declare_reviewed_scope((
        'cells', 'uv', 'uv_stock', 'uv_condition', 'flag_capture', 'flag_capture_selection',
        'flag_peptide_release', 'flag_peptide_release_selection',
        'streptavidin', 'streptavidin_selection',
    ), GEO_SOURCE + '; published Methods line 171')
    g.declare_reviewed_scope((
        'rna_trim', 'rna_trim_stock', 'rna_trim_condition', 'adapter3', 'rna_adapter', 'rna_ligase',
        'adapter_wash', 'adapter_wash_selection', 'pk', 'pk_stock', 'column',
        'column_selection', 'rt', 'rt_primer', 'rt_stock', 'other_cdnas', 'joint_pool',
        'cdna_recover_from_gel_selection',
    ), SOURCE + '; ' + READ_SOURCE)
    g.declare_reviewed_scope(('linearize', 'linearize_stock', 'cut_oligo'), SOURCE + '; ' + ICLIP_SOURCE)
    g.declare_reviewed_scope(('joint_pcr', 'pcr_forward', 'pcr_reverse', 'pcr_catalyst', 'library'),
                             'Published Methods lines 185–187, printed ScriptSeq oligo classes; '
                             + ICLIP_SOURCE + '; ' + READ_SOURCE)
    g.annotate(SourceDiscrepancy(
        target='library', title='Mate-specific read clipping',
        claims=(SourceClaim('Maticzka et al. 2018, Methods (PMC5861125 line 201)',
                            'clip 5 nt from the 3′ ends of first-mate reads and 10 nt from second-mate reads'),
                SourceClaim('GSM2258636 Data processing',
                            'clip 10 and 5 nt from the 3′ ends of first and second mate reads')),
        model_choice='The readout states both values and does not assign one to this deposit.',
        evidence='Read 1 can run through the 5-nt replicate tag; Read 2 can run through the 10-nt '
                 'UMI and condition window. The published Methods assignment matches those lengths.',
        uncertainty='The clipping actually applied to the processed GEO files is not otherwise documented.'))
    g.add_source_item(SourceItem(
        'pending', 'Native RT/linker, circle opening, primer contacts and sample index',
        'Selected tag placements and first capture are supported. Native RT and linker orders, exact '
        'restriction-opening adaptation, PCR catalyst, occupied contacts and sample index remain open.'))
    g.cover_source_item(SourceCoverage(
        'pending', 'modelled', 'joint_pcr',
        'Reviewed 2026-12-20: article Methods/MOESM1/MOESM2, GSM2258636, König 2011 §§12–14, '
        'Ilik 2017 Genes Dev Methods and supplement, Aktaş 2017 Supplementary Table 2, and the '
        'superseded preprint supplements. None prints the linker, RT primer or cut oligo. '
        'Read-through in SRR3997085–87 supports the drawn RT-primer body, linker site and '
        'BamHI opening; their termini and the cut oligo remain open on the page.'))
    return g.require_publishable()


def render_page():
    graph = protocol_graph()
    start = graph.materials['rna_adapter_mixture']
    route = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for action, product, title, note in (
        ('Prime the barcoded RT primer on the linker and copy the RNA', 'rt_product',
         'Barcoded first-strand cDNA',
         'INFERRED — the RT primer carries the split UMI around the condition tag, a Read 1-side '
         'arm and a BamHI site. Its 3′ arm pairs with the linker.'),
        ('Close the gel-selected cDNA into a circle', 'circle_product', 'Closed barcoded cDNA',
         'INFERRED — the cDNA 3′ end now abuts the RT-primer 5′ end and its barcode window.'),
        ('Reopen the circle at the BamHI site', 'linearize_product', 'Reopened linear cDNA',
         'INFERRED — the cut places the Read 1-side arm at the 3′ end and the linker-complementary '
         'arm at the 5′ end, flanking the barcodes and insert.'),
        ('Add the ScriptSeq amplification arms', 'library', 'Amplified library duplex',
         'The printed ScriptSeq primers add P5/P7 and the six-position size-fraction index.'),
    ):
        route.react(action, graph.materials[product].state.rows(), name=title, note=note)
    readout = SequencingReadout(
        'library',
        note='Selected HEK293 F1 hDHX9 replicate A. Read 1 starts with the 3 + 5 + 2 window: '
             'TGATA marks the hDHX9 condition between two random UMI blocks. Read 2 starts with '
             'the reverse complement of the replicate tag (RYYRH for DYRRY). Both mapped ends '
             'and UMIs inform deduplication. The size-fraction index is carried by the molecule; '
             'the source deposits no index read.',
        caption='INFERRED — final library with TruSeq-compatible sequencing primers')
    return assemble_page(graph, [
        head('uvCLAP'), '<div class="wrap" data-protocol-complete="true"><h1>uvCLAP</h1>',
        info('Tandem FLAG/streptavidin purification isolates crosslinked hDHX9–RNA. A 3′ linker '
             'adds the replicate tag, a barcoded RT primer adds the condition tag and UMI, and '
             'circularization and BamHI reopening place both tags between the PCR arms. '
             'The linker and RT primer bodies are INFERRED from read-through in the matched '
             'runs; their full orders are unpublished. <a href="#sequencing-readout">Jump to the readout</a>.'),
        AnnotationSlot.INTRO,
        '<h2>From linker-tagged RNA to the library</h2>',
        workflow_panel(route),
        '<details><summary>Full uvCLAP preparation and library recovery</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        readout,
        '<p><a href="01_uvclap.html">Research notes</a> · '
        '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2258636">Matched GEO sample</a></p>',
        '</div>',
    ])


def selftest():
    import gzip
    import xml.etree.ElementTree as ET
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();layout=TagLayout();parts=layout.five_window().segments
    c('SplitUMIparts sharelogicalgroup',parts[0].feature.group==parts[2].feature.group,True);c('SplitUMIparts retain distinctidentities',parts[0].feature.id!=parts[2].feature.id,True);c('Prototypewindowinferredbydefault',all(s.inferred for s in parts),True);c('Dualreplicatemeanings retained',set(f.role for f in layout.replicate_meanings),{'sample_index','umi'});c('AllRTclassespoolbeforefractionation',g.steps['urea_page'].inputs[0].material,'cdna_pool')
    def ids(material, strand):
        return {s.feature.id for s in g.materials[material].state.strands[strand].segs if s.feature}
    tags = {'uv_umi_left', 'uv_condition', 'uv_umi_right', 'uv_replicate'}
    c('RT, reopening and library carry the same tag features',
      (tags <= ids('rt_product', 'new cDNA'), tags <= ids('linearize_product', 'linear cDNA'),
       tags <= ids('library', 'top')), (True, True, True))
    try:TagLayout(replicate_pattern='NNNNN');bad=False
    except ValueError:bad=True
    c('Unsupportedreplicatepatternrejected',bad,True)
    src=Source(sources_root()/'uvclap__10.1038+s41467-018-03575-4'/'s41467-018-03575-4_PMC5861125.xml.txt','get_sources --slugs uvclap__10.1038+s41467-018-03575-4;publishedMethods187')
    if have(c,src,label='PublishedMain'):
        text=''.join(src.path.read_text().split());c('BothwholepublishedPCRpatterns',P5_PRIMER in text and P7_PATTERN in text,True);c('LiteralUVunit preserved','0.15mJ/cm2'in text,True)
    archive = Source(src.path.parent / 'sra-SRX1997890-full.xml', 'Official hDHX9 archive')
    if have(c, archive, label='Matched hDHX9 experiment'):
        record = ET.parse(archive.path)
        c('Matched archive identifies human hDHX9 replicate A on HiSeq 2000',
          (record.findtext('.//SAMPLE/TITLE'), record.findtext('.//INSTRUMENT_MODEL')),
          ('F1 hDHX9 repA', 'Illumina HiSeq 2000'))
        for layout in DHX9_RUNS:
            stats = record.findall(f".//RUN[@accession='{layout.accession}']/Statistics/Read")
            c(f'{layout.accession} stores fixed 75-base mates',
              [(field.get('average'), field.get('stdev')) for field in stats],
              [('75', '0'), ('75', '0')])
    reads = Source(sources_root().parent / 'reads' / Path(__file__).resolve().parents[1].name
                   / 'SRR3997085' / 'SRR3997085_2.head.fastq',
                   'tools/sample_ena_reads.py SRR3997085 (first 200,000 Read 2 records)')
    if have(c, reads, label='Matched read sample'):
        body = reads.path.read_text().splitlines()[1::4]
        junction = RT_READ1_ARM + RT_BAMHI_PART + revcomp(LINKER_RT_SITE)[:16]
        c('Read 2 shows the contiguous RT-primer body across the BamHI site',
          sum(junction in s for s in body) > 50, True)
    c.report()
if __name__=='__main__':selftest()
