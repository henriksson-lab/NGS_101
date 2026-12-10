"""Source-local uvCLAP preparation and tagged-window declarations; no complete library."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
from chemdraw import (Construct, MolecularState, Segment, Scene, Workflow, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
from seqprimers import read_spec, read_spec_table
import illumina as il
from protocol_graph import (DepositedReadLayout, ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, Terminal, Disposition, SourceItem, SequencingPlan)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from circular import CircularizationGeometry
from protocol_model import closed_circle, role
SOURCE = ('Published PMC5861125 Methods 171 and 183–201, MOESM1 Fig. S1 and Table 7, '
          'and archive sample GSM2258636, F1 hDHX9 repA.')
PAGE_FILE = 'uvclap.html'
TAG = 'TGATA'
GEO_SOURCE = 'GSM2258636 Extract_protocol and Description, F1 hDHX9 repA'
ICLIP_SOURCE = 'König et al. 2011, DOI 10.3791/2638, §12; cited by GSM2258636'
DHX9_RUNS = tuple(
    DepositedReadLayout(run, (('Read 1', 75), ('Read 2', 75)),
                       f'https://www.ncbi.nlm.nih.gov/sra/{run}')
    for run in ('SRR3997085', 'SRR3997086', 'SRR3997087')
)
P5_PRIMER=il.TRUSEQ_P5_FULL
P7_PATTERN=il.P7+'N'*6+il.TRUSEQ_READ2
PCR_SAMPLE_INDEX=feature('uv_pcr_sample','sample_index','fixed')


@dataclass(frozen=True)
class TagLayout:
    """Local tag geometry for the selected, source-identified library."""
    five_tag:str=TAG
    replicate_pattern:str='DRYYR'
    inferred:bool=True
    def __post_init__(self):
        if len(self.five_tag)!=5 or set(self.five_tag)-set('ACGT') or self.replicate_pattern not in {'DRYYR','DYRRY'}:raise ValueError('Explicit5baseconditiontag and one of two source replicate-pattern families required')
    @property
    def replicate_meanings(self):
        # Both meanings are structured locally; one Segment feature alone cannot express both.
        return (feature('uv_replicate','sample_index','degenerate'),feature('uv_rep_random','umi','degenerate',note='Replicate family membership and within-family variation both carry information; complete read geometry unassembled'))
    def five_window(self):
        return Construct([Segment('UMI left','NNN',placeholder=True,inferred=self.inferred,feature=feature('uv_umi_left','umi','random',group='uv_umi',part='left')),Segment('condition tag',self.five_tag,inferred=self.inferred,feature=feature('uv_condition','sample_index','fixed')),Segment('UMI right','NN',placeholder=True,inferred=self.inferred,feature=feature('uv_umi_right','umi','random',group='uv_umi',part='right'))])

def unknown(label):
    s=Scene();s.strand('mixture',[Segment('unassembled','['+label+']',placeholder=True)]);return s

def op(g,key,x,label,reagent='Source catalysts/conditions; complete mixture inventory unassembled',kind=S.MAGIC,*,state=None):
    is_enzyme=kind in {S.DIGESTION,S.DEPROTEINIZATION,S.REVERSE_TRANSCRIPTION}
    stock=g.input(key+'_stock',reagent,K.CATALYST if is_enzyme else K.CONDITION);y=g.product(key+'_product',label+'; companions/reagents retained until source separation',K.MOLECULAR,state=state)
    kwargs={'reason':'Source-known operation; exact molecular geometry and full conditions remain unassembled.'}if kind==S.MAGIC else {}
    inp=[(x,R.TEMPLATE),(stock,R.CATALYST if is_enzyme else R.CONDITION)]
    if kind==S.REVERSE_TRANSCRIPTION:inp.append((g.input(key+'_primer','Source barcodedRTprimer; wholeoligo/modifiedendsunassembled',K.OLIGO),R.STRUCTURAL))
    g.react(key,label,kind,inp,(y,),**kwargs);return y

def separate(g,key,x,label,*,state=None):
    r=g.input(key+'_selection',label,K.SELECTION);y=g.product(key+'_retained','Source retained physical preparation; exact composition/carryover unassigned',K.MOLECULAR,state=state);w=g.product(key+'_removed','Actual source separated/unbound/matrix fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(r,R.SELECTION)),(y,w));g.discard(w,'Source physical separation only; no perfect target/background classifier.');return y

def protocol_graph():
    g=ProtocolGraph('uvCLAP — hDHX9 FLAG/streptavidin RNA library',authority=SOURCE,representation='published_instance')
    x=g.input('cells','HEK293 F1 hDHX9 repA source sample',K.BIOLOGICAL,primary=True)
    x=op(g,'uv',x,'Main UV-C~254nm printed0.15mJ/cm2; no silent unit conversion to0.15J/cm2')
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
    lysate = g.product('harvest_lysis_product','Thawed pellet lysate for His capture',K.MOLECULAR)
    g.react('harvest_lysis','Thaw, lyse in the FLAG buffer and mildly sonicate',S.EXTRACTION,
            ((stored,R.TEMPLATE),(lysis,R.CONDITION)),(lysate,),source=method_source)
    g.declare_reviewed_scope((spin.id,'harvest_cells',storage.id,'store_pellet',lysis.id,'harvest_lysis'),method_source)
    x = lysate
    x=separate(g,'flag_capture',x,'Retain hDHX9-associated material on anti-FLAG M2 beads')
    x=separate(g,'flag_peptide_release',x,'Recover the FLAG-peptide eluate from the first bead matrix')
    x=separate(g,'streptavidin',x,'SourceMyONEC1 secondcapture/highstringencySDS/NaCl/LiDS/LiCl washes;proteinbiotin is not DNAUMI')
    x=op(g,'rna_trim',x,'SourceNDB/TURBODNase/RNaseI37C3min→ice',reagent='Source2ulTURBODNase plus10uldilutedRNaseI1:2000–1:8000from100Uul in1mlNDB',kind=S.DIGESTION)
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
    linker_part = role("source 3′ linker; sequence unresolved")
    linker_view = Scene()
    linker_view.strand("preadenylated linker", [linker_part], mod5="App")
    linker_view.ligation_end("preadenylated linker", linker_part.name,
                             kind="single-strand", polarity="5-prime")
    a = g.input("adapter3", "Source preadenylated 3′ linker", K.ADAPTER, state=linker_view)
    e = g.input("rna_ligase", "T4 RNA ligase 1", K.CATALYST)
    ligated_view = Scene()
    ligated_view.strand("regional ligated RNA", [rna_part, linker_part])
    ligated_view.junction("regional ligated RNA", rna_part.name, linker_part.name)
    y = g.product("rna_adapter_mixture", "Adapter-ligated RNA plus other RNA and reaction material",
                  K.MOLECULAR, state=ligated_view)
    g.react("rna_adapter", "Ligate the preadenylated 3′ linker", S.LIGATION,
            ((x, R.TEMPLATE), (a, R.STRUCTURAL), (e, R.CATALYST)), (y,),
            geometry=AdapterLigationGeometry.known(
                "single-strand", rna_view, linker_view,
                statement="Figure S1 and Methods establish preadenylation and the order of PNK "
                          "treatment and ligation. The selected RNA 3′ hydroxyl is shown."))
    x=separate(g,'adapter_wash',y,'Source wash removes excess adapters')
    x=op(g,'pk',x,'SourceProteinaseK release of3taggedRNA',reagent='SourceProteinaseK/proteolysisconditionsunassembled',kind=S.DEPROTEINIZATION)
    x=separate(g,'column',x,'SourceZymoDNA CleanandConcentratorcolumn recovery')
    tags = TagLayout()
    insert = Segment('Host transcript-derived cDNA', 'XXX...XXX', placeholder=True)
    replicate = Segment(
        '3′ replicate tag on the Read 1-oriented strand', tags.replicate_pattern, placeholder=True,
        inferred=True, feature=tags.replicate_meanings[0],
        note='GEO identifies the RYYR core for replicate A. The 5-base DRYYR family follows the published method.',
    )
    retained_region = (*tags.five_window().segments, insert, replicate)
    circle_parts = (role('Unassigned RT-primer arm', inferred=True), *retained_region,
                    role('Unassigned opposite arm', inferred=True))
    rt_mixture = Scene()
    rt_mixture.strand('parental RNA', (rna_part, linker_part))
    rt_mixture.strand('new cDNA', circle_parts,
                      label='INFERRED — representative first-strand cDNA tag regions')
    x=op(g,'rt',x,'SourceSuperScriptIII/barcodedRT, mixture retained beforepool',reagent='SourceSSIII/dNTPs;exactbuffer/timeunassembled',kind=S.REVERSE_TRANSCRIPTION,state=rt_mixture)
    other=g.input('other_cdnas','Independent biologicalreplicate/condition/mockcontrolcDNAs; individualpreparations unassembled',K.MOLECULAR,primary=True);pool=g.product('cdna_pool','Source pooledcDNAs beforegel andjointPCR; no independentnormalization asserted',K.MOLECULAR,state=x.state);g.react('joint_pool','MixrelevantRTproducts before gel fractionation',S.POOL,((x,R.TEMPLATE),(other,R.TEMPLATE)),(pool,))
    linear = Scene()
    linear.strand('cDNA', circle_parts, label='INFERRED — circle-competent cDNA class',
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
    ligase = g.input('circle_stock', 'Source CircLigase', K.CATALYST)
    circularized = g.product(
        'circle_product', 'Circularized selected cDNA and co-present reaction products',
        K.MOLECULAR, inferred=True,
        state=closed_circle('INFERRED — selected cDNA circle', circle_parts,
                            closure_label='Original cDNA ends joined by CircLigase'))
    g.react('circle', 'INFERRED local closure — join the ends of gel-recovered cDNA',
            S.CIRCULARIZATION, ((x, R.TEMPLATE), (ligase, R.CATALYST)), (circularized,),
            geometry=CircularizationGeometry.known(
                'single-strand intramolecular ligation',
                statement='The study reports CircLigase. The period product manual establishes '
                          'ligation of a selected 5′ monophosphate to its own 3′ hydroxyl. '
                          'Precursor end installation and complete orders remain open.'))
    g.declare_reviewed_scope(('urea_page', 'circle_stock', 'circle'),
                             'Published Methods 171 and MOESM1 Fig. S1; CircLigase manual p. 2')
    x = circularized
    precursor=Scene()
    precursor.strand('retained cDNA interval', retained_region,
                     label='INFERRED — retained interval after restriction opening')
    precursor.note('retained cDNA interval', 'Regional view. The complete strand, restriction '
                   'opening position and neighboring termini are unassigned.')
    x=op(g,'linearize',x,'Source restriction linearization of circularized cDNA',
         reagent='König iCLIP uses BamHI with a cut oligo. Exact uvCLAP enzyme and cut-oligo order are open.',
         kind=S.DIGESTION,state=precursor)
    f=g.input('pcr_forward','Published ScriptSeq forward primer',K.OLIGO,
              state=Construct([Segment('source ScriptSeq P5',P5_PRIMER)]))
    r=g.input('pcr_reverse','Published ScriptSeq reverse primer pattern',K.OLIGO,
              state=Construct([Segment('source P7',il.P7),
                               Segment('PCR sample index','N'*6,placeholder=True,feature=PCR_SAMPLE_INDEX),
                               Segment('source Read 2 handle',il.TRUSEQ_READ2)]))
    e=g.input('pcr_catalyst','Source PCR catalyst and cycles unassigned',K.CATALYST)
    endpoint=Construct([
        Segment('installed ScriptSeq forward primer',P5_PRIMER,inferred=True),
        *retained_region,
        Segment('installed Read 2 handle complement',revcomp(il.TRUSEQ_READ2),inferred=True),
        Segment('PCR sample index complement','N'*6,placeholder=True,inferred=True,feature=PCR_SAMPLE_INDEX),
        Segment('installed P7 complement',revcomp(il.P7),inferred=True),
    ],name='Inferred primer-defined uvCLAP PCR product')
    lib=g.product('library','Source jointly amplified sequencing preparation with inferred primer-defined ends',
                  K.LIBRARY, state=Scene.duplex(endpoint.segments, label=endpoint.name),
                  inferred=True)
    g.react('joint_pcr','INFERRED — joint PCR from size-fractionated linearized cDNA',
            S.PCR,((x,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(e,R.CATALYST)),(lib,),
            geometry=PCRGeometry.unavailable(
                x.state,reason='The printed ScriptSeq oligos define the primer-derived product ends. '
                               'Native RT/linker sequences and the exact opening site are unassigned, '
                               'so the diagram leaves the input primer footprints open.'))
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        deposited_reads=DHX9_RUNS,
        read_uses={
            'Read 1': 'Recover tags and the first mate endpoint. After adapter removal, '
                      'clip five bases from its 3′ end to exclude potential read-through into '
                      'the opposite semi-random tag.',
            'Read 2': 'Recover tags and the second mate endpoint. After adapter removal, '
                      'clip ten bases from its 3′ end to exclude potential read-through into '
                      'the opposite tag and UMI.',
        },
        limitation='The three matched HiSeq 2000 runs store two fixed 75-base reads per spot. '
                   'Deduplication combines both '
                   'mapped starts with the UMIs. The pair-specific clipping in Methods line 201 '
                   'is a processing boundary. Exact cycles, instrument, '
                   'index assignments and occupied sequencing contacts remain open.'))
    g.declare_reviewed_scope((
        'cells', 'uv', 'uv_stock', 'flag_capture', 'flag_capture_selection',
        'flag_peptide_release', 'flag_peptide_release_selection',
        'streptavidin', 'streptavidin_selection',
    ), GEO_SOURCE + '; published Methods line 171')
    g.declare_reviewed_scope((
        'rna_trim', 'rna_trim_stock', 'adapter3', 'rna_adapter', 'rna_ligase',
        'adapter_wash', 'adapter_wash_selection', 'pk', 'pk_stock', 'column',
        'column_selection', 'rt', 'rt_primer', 'rt_stock', 'other_cdnas', 'joint_pool',
        'cdna_recover_from_gel_selection',
    ), SOURCE + '; reagent classes and selected operations')
    g.declare_reviewed_scope(('linearize', 'linearize_stock'), SOURCE + '; ' + ICLIP_SOURCE)
    g.declare_reviewed_scope(('joint_pcr', 'pcr_forward', 'pcr_reverse', 'library'),
                             'Published Methods lines 185–187, printed ScriptSeq oligo classes')
    g.add_source_item(SourceItem(
        'pending', 'Native RT/linker, circle opening, primer contacts and sample index',
        'Selected tag placements and first capture are supported. Native RT and linker orders, exact '
        'restriction-opening adaptation, PCR catalyst, occupied contacts and sample index remain open.'))
    return g

def render_page():
    graph = protocol_graph()
    start = graph.materials['rna_adapter_mixture']
    plan = graph.sequencing['library']
    route = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for action, product, title in (
        ('Copy the linker-bearing RNA into first-strand cDNA', 'rt_product', 'Barcoded first-strand cDNA'),
        ('Close the gel-selected cDNA into a circle', 'circle_product', 'Closed barcoded cDNA'),
        ('Reopen the cDNA by restriction digestion', 'linearize_product', 'Retained linear cDNA interval'),
        ('Add the ScriptSeq amplification arms', 'library', 'Amplified library duplex'),
    ):
        route.react(action, graph.materials[product].state.rows(), name=title)
    return '\n'.join((
        head('uvCLAP'), '<main class="wrap"><h1>uvCLAP</h1>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', '75 deposited', 'Condition tag, split UMI and first fragment endpoint',
                      'include'),
            read_spec('Read 2', '75 deposited', 'Replicate tag family, within-family variation and second endpoint',
                      'include'),
        ), 'Selected HEK293 F1 hDHX9 replicate A. All three archived HiSeq 2000 runs '
           'store fixed 75-base mates. Programmed cycles and index acquisition remain open.'),
        info('Read 1 starts with a 3 + 5 + 2 window. The five central bases TGATA identify '
             'the hDHX9 condition. Read 2 starts with the reverse complement of the replicate '
             'tag, whose archived core is RYYR. Both mapped ends and UMIs inform deduplication.'),
        info('A six-base index position is printed in the PCR oligo. No separate index read is '
             'assigned for the selected route.'),
        info('The paper clips 5/10 bases from the mate ends. The selected GEO record gives 10/5. '
             'The clipping applied to this deposit remains open.'),
        '<h2>From linker-bearing RNA to the library</h2>',
        workflow_panel(route),
        '<details><summary>Full uvCLAP preparation and library recovery</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Read trimming and acquisition limits</summary>',
        info(plan.read_uses['Read 1'] + ' ' + plan.read_uses['Read 2']),
        info(plan.limitation), '</details>',
        '<p><a href="01_uvclap.html">Research notes</a> · '
        '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2258636">Matched GEO sample</a></p>',
        '</main>',
    ))


def selftest():
    import xml.etree.ElementTree as ET
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();layout=TagLayout();parts=layout.five_window().segments
    c('SplitUMIparts sharelogicalgroup',parts[0].feature.group==parts[2].feature.group,True);c('SplitUMIparts retain distinctidentities',parts[0].feature.id!=parts[2].feature.id,True);c('Prototypewindowinferredbydefault',all(s.inferred for s in parts),True);c('Dualreplicatemeanings retained',set(f.role for f in layout.replicate_meanings),{'sample_index','umi'});c('AllRTclassespoolbeforefractionation',g.steps['urea_page'].inputs[0].material,'cdna_pool');c('No fullread/chemicalvalidationclaim',bool(g.publication_problems()),True)
    copied = g.materials['rt_product'].state.strands['new cDNA'].segs[1:-1]
    reopened = g.materials['linearize_product'].state.strands['retained cDNA interval'].segs
    amplified = g.materials['library'].state.strands['top'].segs[1:1 + len(copied)]
    c('RT, restriction opening and duplex retain the same source tag region',
      tuple(copied) == tuple(reopened) == tuple(amplified), True)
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
    c.report()
if __name__=='__main__':selftest()
