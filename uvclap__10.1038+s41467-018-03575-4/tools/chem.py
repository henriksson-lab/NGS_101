"""Source-local uvCLAP preparation and tagged-window declarations; no complete library."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
from chemdraw import (Construct, Segment, Scene, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
import illumina as il
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SequencingPlan
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from circular import CircularizationGeometry
from protocol_model import closed_circle, role
SOURCE='PublishedPMC5861125 Results45–53/Methods171/183–201; publishedSI/MOESM1 FigS1originalp2 andTable7originalp12. Main/SI two originals; no predecessor recipe imported.'
PAGE_FILE = 'uvclap.html'
TAG='AGTCA'
P5_PRIMER=il.TRUSEQ_P5_FULL
P7_PATTERN=il.P7+'N'*6+il.TRUSEQ_READ2
PCR_SAMPLE_INDEX=feature('uv_pcr_sample','sample_index','fixed')


@dataclass(frozen=True)
class TagLayout:
    """Source pattern membership; no observed library/specimen/complete oligo assignment."""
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
    g=ProtocolGraph('uvCLAP — source His/streptavidin path with jointly amplified libraries',authority=SOURCE,representation='published_instance')
    x=g.input('cells','Source taggedRBP-expressing cells;tag installation/expression upstreamunassembled',K.BIOLOGICAL,primary=True)
    x=op(g,'uv',x,'Main UV-C~254nm printed0.15mJ/cm2; no silent unit conversion to0.15J/cm2')
    method_source = 'Published uvCLAP procedure, PMC5861125 JATS line 171, HEK293 His path'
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
    lysis = g.input('his_lysis_buffer','PBS, NaCl, Triton X-100 and Tween-20 His pulldown buffer',
                   K.CONDITION,source=method_source)
    lysate = g.product('harvest_lysis_product','Thawed pellet lysate for His capture',K.MOLECULAR)
    g.react('harvest_lysis','Thaw on ice, lyse in His buffer and mildly sonicate',S.EXTRACTION,
            ((stored,R.TEMPLATE),(lysis,R.CONDITION)),(lysate,),source=method_source)
    g.declare_reviewed_scope((spin.id,'harvest_cells',storage.id,'store_pellet',lysis.id,'harvest_lysis'),method_source)
    x = lysate
    x=separate(g,'his_capture',x,'SourceHisTagDynabeads10min/lysisbufferwash;FLAG1h branch unselected')
    x=separate(g,'imidazole_release',x,'Source250mMimidazoleeluate retained; originalHisbeadmatrix separated')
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
    rt_mixture = Scene()
    rt_mixture.strand('parental RNA', [role('Adapter-ligated RNA template')])
    rt_mixture.strand('new cDNA', [role('Barcoded first-strand cDNA')])
    x=op(g,'rt',x,'SourceSuperScriptIII/barcodedRT, mixture retained beforepool',reagent='SourceSSIII/dNTPs;exactbuffer/timeunassembled',kind=S.REVERSE_TRANSCRIPTION,state=rt_mixture)
    other=g.input('other_cdnas','Independent biologicalreplicate/condition/mockcontrolcDNAs; individualpreparations unassembled',K.MOLECULAR,primary=True);pool=g.product('cdna_pool','Source pooledcDNAs beforegel andjointPCR; no independentnormalization asserted',K.MOLECULAR,state=x.state);g.react('joint_pool','MixrelevantRTproducts before gel fractionation',S.POOL,((x,R.TEMPLATE),(other,R.TEMPLATE)),(pool,))
    circle_parts = (
        role('RT-primer-derived region', inferred=True),
        role('transcript-derived cDNA', inferred=True),
        role('opposite cDNA end', inferred=True),
    )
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
    precursor.strand('linearized copy',[role('native cDNA end at restriction opening'),
                                       role('barcoded cDNA path through circle closure'),
                                       role('opposite native cDNA end at restriction opening')],
                     label='Representative restriction-linearized cDNA strand')
    x=op(g,'linearize',x,'Source restriction linearization of circularized cDNA',
         reagent='Source restriction enzyme; identity unassigned for this route',
         kind=S.DIGESTION,state=precursor)
    f=g.input('pcr_forward','Published ScriptSeq forward primer',K.OLIGO,
              state=Construct([Segment('source ScriptSeq P5',P5_PRIMER)]))
    r=g.input('pcr_reverse','Published ScriptSeq reverse primer pattern',K.OLIGO,
              state=Construct([Segment('source P7',il.P7),
                               Segment('PCR sample index','N'*6,placeholder=True,feature=PCR_SAMPLE_INDEX),
                               Segment('source Read 2 handle',il.TRUSEQ_READ2)]))
    e=g.input('pcr_catalyst','Source PCR catalyst and cycles unassigned',K.CATALYST)
    tags = TagLayout()
    endpoint=Construct([
        Segment('installed ScriptSeq forward primer',P5_PRIMER,inferred=True),
        *tags.five_window().segments,
        Segment('Host transcript-derived insert', 'XXX...XXX', placeholder=True),
        Segment('Complement of the 3′ replicate tag', 'N' * 5, placeholder=True,
                inferred=True, feature=tags.replicate_meanings[0],
                note='Selected pattern DRYYR on the read strand; within-pattern variation also contributes molecular identity.'),
        Segment('installed Read 2 handle complement',revcomp(il.TRUSEQ_READ2),inferred=True),
        Segment('PCR sample index complement','N'*6,placeholder=True,inferred=True,feature=PCR_SAMPLE_INDEX),
        Segment('installed P7 complement',revcomp(il.P7),inferred=True),
    ],name='Inferred primer-defined uvCLAP PCR product')
    lib=g.product('library','Source jointly amplified sequencing preparation with inferred primer-defined ends',
                  K.LIBRARY,state=endpoint,inferred=True)
    g.react('joint_pcr','INFERRED — joint PCR from size-fractionated linearized cDNA',
            S.PCR,((x,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(e,R.CATALYST)),(lib,),
            geometry=PCRGeometry.unavailable(
                x.state,reason='The printed ScriptSeq oligos define the primer-derived product ends. '
                               'Native RT/linker sequences and the exact opening site are unassigned, '
                               'so the diagram leaves the input primer footprints open.'))
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_uses={
            'Read 1': 'Recover tags and the first mate endpoint. After adapter removal, '
                      'clip five bases from its 3′ end to exclude potential read-through into '
                      'the opposite semi-random tag.',
            'Read 2': 'Recover tags and the second mate endpoint. After adapter removal, '
                      'clip ten bases from its 3′ end to exclude potential read-through into '
                      'the opposite tag and UMI.',
        },
        limitation='Paired-end sequencing is the published default. Deduplication combines both '
                   'mapped starts with the UMIs. The pair-specific clipping in Methods line 201 '
                   'is a processing boundary. Exact cycles, instrument, '
                   'sample and index assignments, and occupied sequencing contacts remain open.'))
    g.add_source_item(SourceItem('pending','FulloperationalRT/linker/circle/cut/PCR/run and sourcecoverage','Publishedselectedscope only; otherfiles/experiments/linkedpredecessors/vendororiginalsunread,notconfirmedabsent.'))
    return g

def render_page():
    graph = protocol_graph()
    return '\n'.join((
        head('uvCLAP'), '<main class="wrap"><h1>uvCLAP</h1>',
        '<p><a href="01_uvclap.html">Research notes</a></p>',
        info('Private preview of the selected human uvCLAP route. The historical RT and '
             'library oligos, occupied contacts and sequencing assignments remain open.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();layout=TagLayout();parts=layout.five_window().segments
    c('SplitUMIparts sharelogicalgroup',parts[0].feature.group==parts[2].feature.group,True);c('SplitUMIparts retain distinctidentities',parts[0].feature.id!=parts[2].feature.id,True);c('Prototypewindowinferredbydefault',all(s.inferred for s in parts),True);c('Dualreplicatemeanings retained',set(f.role for f in layout.replicate_meanings),{'sample_index','umi'});c('AllRTclassespoolbeforefractionation',g.steps['urea_page'].inputs[0].material,'cdna_pool');c('No fullread/chemicalvalidationclaim',bool(g.publication_problems()),True)
    try:TagLayout(replicate_pattern='NNNNN');bad=False
    except ValueError:bad=True
    c('Unsupportedreplicatepatternrejected',bad,True)
    src=Source(sources_root()/'uvclap__10.1038+s41467-018-03575-4'/'s41467-018-03575-4_PMC5861125.xml.txt','get_sources --slugs uvclap__10.1038+s41467-018-03575-4;publishedMethods187')
    if have(c,src,label='PublishedMain'):
        text=''.join(src.path.read_text().split());c('BothwholepublishedPCRpatterns',P5_PRIMER in text and P7_PATTERN in text,True);c('LiteralUVunit preserved','0.15mJ/cm2'in text,True)
    c.report()
if __name__=='__main__':selftest()
