from dataclasses import replace
"""Private PADSE-seq fixed-cell~30nmHER2/proximityprotein reporter preparation."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, panel, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from page import head,info
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from protocol_views import render_annotations
from seqprimers import read_spec, read_spec_table
class B:
    def __init__(self,title,authority,start):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,K.MOLECULAR,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source copresent reaction mixture; incomplete/unreacted classes and carryover unassigned',state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']='Positive source operation; historical component formulation/whole molecular products unassembled, not source absence.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def split(self,key,label,branches):
        yy=tuple(self.g.product(key+'_'+name,txt,K.MOLECULAR,state=self.x.state)
                 for name,txt,disp in branches);self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),yy)
        for y,(_,txt,disp)in zip(yy,branches):
            if disp is not None:self.g.mark_terminal(Terminal(y.id,disp,txt))
        self.x=yy[0];return yy
    def clean(self,key,label):
        y=self.g.product(key+'_kept','Source retained physical fraction; recovery/carryover unassigned',K.MOLECULAR);w=self.g.product(key+'_waste','Actual separated wash/workup fraction',K.WASTE);self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Source separated workup; no perfect specificity/yield.');self.x=y

from chemdraw import feature
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
SP='CTT'+'A'*9+'GCTGAGGCTGAGGCTGAGGCACATCTTC'
BP={'her1':'CTTCAGTTAACCAAATAAACAACAGTCTTTAAACGTACGAGTCTTTATGTGCCTCAGCCAAAA','epcam':'ATATGTATAACCAAATAAACAACAGTCTTTAACTTCGTGAGTCTTTATGTGCCTCAGCCAAAA','pdl1':'TAAATTGCAACCAAATAAACAACAGTCTTTAAAACAGTGAGTCTTTATGTGCCTCAGCCAAAA'}
ASSORI='ATGTGCCTCAGCCTCAGCCTCAGCAAAA'
TP_HEAD='CTTAGCGACGGATCCTCAGCACATTCAGTTTCATCTCAAG'
TP_TAIL='GGCACATAAAGACTCAAAA'
TP=TP_HEAD+'N'*30+TP_TAIL
FP='AACCAAATAAACAACAGTCTTTAA'
RP='TCAGCACATTCAGTTTCATCTCAAG'
MOLECULAR_ID = feature('padse.tp.mid','inline_barcode','random',note='SourceTPmolecularID; ordinaryUMIusage/minimalcontextnotassumed')
HER1_ID = 'ACGTAC'
HER1_REPORTER_REGION = 'ACGTACGAGTCTTTATGTGCC'
HER1_FEATURE = feature('padse.protein.her1', 'feature_barcode', 'fixed',
                       note='Six-base HER1 barcode shown in published SI Fig. S15.')
SOURCE_ORDERINGS={'sp':'N3-'+SP,**{k:'N3-'+v for k,v in BP.items()},'assori':ASSORI,'tp':TP,'fp':FP,'rp':RP}
def literal(seq,azide=False):
    identity=next((k for k,v in BP.items()if v==seq),None)
    ident=feature('padse.protein.'+identity,'feature_barcode','fixed',note='Sourceassignedprotein-IDprobebodycontext; minimalbarcode-onlyintervalunassembled')if identity else None
    s=Scene();s.strand('source',[Segment('source_whole',seq,feature=ident)],mod5='SourceazideN3(non-nucleotide),notNmer'if azide else'Unassigned');return s
def template():
    s=Scene();s.strand('template',[Segment('head',TP_HEAD),Segment('molecular_id','N'*30,placeholder=True,feature=MOLECULAR_ID),Segment('tail',TP_TAIL)]);return s
def local_candidate(a,b,inferred=True):
    """Longest exact antiparallel span, conditional context; nopreferredbinding/end-product claim."""
    candidates=[];brc=revcomp(b)
    for i in range(len(a)):
        for j in range(len(brc)):
            n=0
            while i+n<len(a)and j+n<len(brc)and a[i+n]==brc[j+n]:n+=1
            if n:candidates.append((n,i,j))
    n,i,j=max(candidates);bs=len(b)-(j+n);s=Scene();ap=[];bp=[]
    if i:ap.append(Segment('a_left',a[:i],inferred=inferred))
    ap.append(Segment('a_pair',a[i:i+n],inferred=inferred))
    if i+n<len(a):ap.append(Segment('a_right',a[i+n:],inferred=inferred))
    if bs:bp.append(Segment('b_left',b[:bs],inferred=inferred))
    bp.append(Segment('b_pair',b[bs:bs+n],inferred=inferred))
    if bs+n<len(b):bp.append(Segment('b_right',b[bs+n:],inferred=inferred))
    s.strand('a',ap,label='INFERRED candidate placement, completeinputbasesretained; reactionoccupancyunassigned');s.anneal('b',bp,to='a',pair=('b_pair','a_pair'),unpaired=tuple(p.name for p in bp if p.name!='b_pair'));return s

def activated_bp_end():
    s=Scene();s.strand('activated',[Segment('unassembled_body','[source nicked BP body]',placeholder=True)],mod5='SourceAb/linker-associatedcontextunassembled',mod3='OH — sourceactivatedBPprimerend');return s

def protocol_graph():
    b=B('PADSE-seq selected fixedcellHER2/threeproximityprotein branch','PublishedPMC12012555main125–135/165 andSI133–187/124–131/TableS1originalp28/p29. NotSanger/origami/fluorescencevalidation. WholeSDAproducts/outsourcedNGSlibraryunassembled.','Source10,000cells oncollagenAcoveredcoverslip/PDMSchamberovernight; selectedsourcecelllineunassigned');g=b.g
    b.op('fix','Source4percentformaldehyde15minRT',S.CROSS_LINKING,(b.cond('formaldehyde','Source4percentformaldehyde'),));cells=b.x
    # Four independently sourcedAb-DNAfactory aliquots. Wholemanufacturerantibodystructure/dosingintoassayunassembled.
    probes={}
    for name,seq in [('her2',SP)]+list(BP.items()):
        b.x=g.input(name+'_antibody','Source10ul1mgmlanti'+name+'Abfactoryaliquot; manufacturerbodyunassembled',K.MOLECULAR)
        b.op(name+'_dbco','Source.5mMDBCOsulfoNHS1xPBS1hRTrotation',S.CHEMICAL_CONVERSION,(b.stock(name+'_dbco_stock','SourcephysicalDBCOsulfoNHSreactant',K.MOLECULAR,R.STRUCTURAL),b.cond(name+'_dbco_conditions','SourcePBS1hRT')),product='SourceDBCOmodified/unmodifiedantibodyclasses/freecrosslinker; substitution/yieldunassigned')
        b.clean(name+'_dbco_clean','SourceAmicon30kpurification; exactfreevsboundrecoveryunassigned')
        dna=g.input(name+'_azide_dna','Source15ul15uM5azideDNA '+('N3-'+seq),K.OLIGO,state=literal(seq,azide=True),chemical_state={'source_ordering':'N3-'+seq,'5prime':'azidechemicalgroup,N3isNOTthreerandomnucleotides','source_protein_identity':name})
        b.op(name+'_click','SourceazideDNA+DBCOAb4C1weekgentlerotation',S.CHEMICAL_CONVERSION,((dna,R.STRUCTURAL),b.cond(name+'_click_conditions','Source4C1week')),product='SourceAb-DNAconjugateclassesandremainingunconjugatedmaterial; exactlinkerstructure/attachmentstoichiometryunassembled')
        b.clean(name+'_conjugate_clean','SourceAmicon30kpurify/store4C')
        used,rest=b.split(name+'_assay_aliquot','SourceactualassayAdaaliquotselected; volumeunassigned',[('selected','Selected'+name+'Adaassayaliquot',None),('rest','Untransferred'+name+'Adafactorystock',Disposition.UNRESOLVED)]);probes[name]=used
        g.declare_reviewed_scope(
            (name + '_' + suffix for suffix in (
                'antibody', 'dbco', 'dbco_stock', 'dbco_conditions', 'dbco_clean',
                'dbco_clean_condition', 'azide_dna', 'click', 'click_conditions',
                'conjugate_clean', 'conjugate_clean_condition', 'assay_aliquot',
            )),
            'Published PADSE-seq SI lines 134–148, preparation of the selected antibody-DNA probes',
        )
    b.x=cells
    b.op('block','Source20ulperwell/QuickBlock1hRT',S.GENERIC,(b.cond('blocker','SourceQuickBlockbuffer'),))
    b.op('her2_recognition','SourceHER2Ada highsaltdilutionstock/overnight4C; finalNaClconcentrationunassigned',S.BINDING,((probes['her2'],R.STRUCTURAL),b.cond('her2_binding_conditions','SourceQuickBlockdilutionbuffer literal5MNaCldescriptor; actualfinaldilutionunassigned')))
    b.clean('her2_wash','Source3xnextstepbufferwash; retainfixedcells/Ada-boundclasses')
    ass=g.input('assori','Source500nMAssoriblockingoligo',K.OLIGO,state=literal(ASSORI))
    b.op('sp_block','SourceAssori500nM/1ulspermDNA.5mgml/4ulformamide/2ul20xSSC5h37C',S.HYBRIDIZATION,((ass,R.STRUCTURAL),b.stock('sperm_block','Sourcephysical1ulspermDNA.5mgmlblockingstock',K.MOLECULAR,R.STRUCTURAL),b.cond('sp_block_conditions','Source20ulassay/SSC/formamide5h37C; completebindingoccupancyunassigned')))
    b.clean('sp_block_wash','Source3xnextstepbufferwash')
    b.op('bp_recognition','SourceHER1/EpCAM/PDL1AdarecognitionfollowingHER2conditions; actualadditiontiming/dilutionsunassigned',S.BINDING,tuple((probes[k],R.STRUCTURAL)for k in BP)+(b.cond('bp_binding_conditions','SourcecorrespondingAdaantibody-bindingconditions'),))
    b.clean('bp_wash','Source3xnextstepbufferwash')
    b.op('activate','Source5UNtBbvCI1xCutSmart3h37C',S.DIGESTION,(b.stock('nickase_initial','Source5UNtBbvCIinitialactivation'),b.cond('activation_buffer','Source1xCutSmart3h37C')),product='Copresentactivated/inactiveantibody-associatedBP/freeproducts/reusedSPclasses; exactnickcoordinates/efficiencynotinferred')
    b.clean('activation_wash','Source3xnextstepbufferwash; releasedDNA/reagentsphysicalwashfractions')
    tp=g.input('tp','Source1uMTPcel randommolecularIDtemplate',K.OLIGO,state=template(),chemical_state={'source_ordering':TP,'source_molecular_ID_length':30,'ordinary_UMI_semantics':'unassigned'})
    b.op('tp_hybrid','SourceTPcel1uM/spermDNA/formamide2xSSC5h37C',S.HYBRIDIZATION,((tp,R.STRUCTURAL),b.stock('sperm_template','SourceSECONDfresh1ulspermDNA.5mgmlstock',K.MOLECULAR,R.STRUCTURAL),b.cond('tp_conditions','Source4ul100percentformamide/2xSSC5h37C')))
    b.clean('template_wash','Source3xnextstepbufferwash; occupancy/recoveryunassigned')
    templ=g.product('retained_tp','Samewellco-retainedTPtemplatecomponent',K.MOLECULAR,state=template());primer=g.product('retained_bp_primers','Samewellpreviouslyconjugated/activatedBP3OHprimerclasses; exactnick/wholeproductsunassembled',K.OLIGO,state=activated_bp_end());other=g.product('well_copresent','Othercopresentcells/Ada/SP/uncut/freeclasses; notphysicallyfractionated',K.MOLECULAR)
    g.react('sda_components','Trackcopresenttemplate/previousBPprimer/othercellcompartmentcomponents, NOnewprimerstockorphysicalseparation',S.GENERIC,((b.x,R.TEMPLATE),),(templ,primer,other),changes_molecule=False);b.x=templ
    nickase = b.stock('nickase_sda', '10 U Nt.BbvCI added for SDA after the earlier activation reaction')
    polymerase = b.stock('klenow', '5 U Klenow fragment lacking 3′→5′ exonuclease activity')
    nucleotides = b.stock('sda_nt', '500 nM dNTPs in the shared SDA reaction; concentration convention unresolved', K.MOLECULAR, R.STRUCTURAL)
    conditions = b.cond('sda_buffer', 'Shared CutSmart reaction, 37 °C for 3 hours')
    b.op('sda', 'Extend a retained BP primer along TP in the shared SDA reaction', S.EXTENSION,
         ((primer, R.STRUCTURAL), (other, R.STRUCTURAL), polymerase, nucleotides, conditions),
         product='Selected BP extension across TP; other cell-associated material remains')
    b.op('sda_recut', 'Nick the site formed during forward extension', S.DIGESTION,
         (nickase, conditions),
         product='Selected nicked extension class with a new priming site; exact register unresolved')
    reporter = Scene()
    if not TP_HEAD.endswith(RP) or FP + HER1_REPORTER_REGION not in BP['her1']:
        raise ValueError('The source reporters no longer contain the modeled primer intervals')
    reporter.strand('SDA reporter', (
        Segment('FP142s interval in the BP-derived region', FP, inferred=True),
        Segment('HER1 barcode', HER1_ID, inferred=True, feature=HER1_FEATURE),
        Segment('Remaining displayed BPcel-1 interval', HER1_REPORTER_REGION[len(HER1_ID):],
                inferred=True),
        Segment('Native reporter junction', 'XXXXXXXX', placeholder=True),
        Segment('copied TP molecular ID', 'N' * 30, placeholder=True, inferred=True,
                feature=MOLECULAR_ID),
        Segment('complementary RPcel interval', revcomp(RP), inferred=True),
    ), label='INFERRED — representative BPcel-1 reporter containing both IDs')
    reporter.note('SDA reporter',
                  'Compatible primer intervals shown on a complete-copy path. '
                  'Exact nick and release boundaries, retained flanks and other reporter species remain open.')
    b.op('sda_reverse', 'Extend from the new priming site and displace reporter DNA',
         S.EXTENSION, (polymerase, nucleotides, conditions),
         product='Selected displaced reporters and cell-associated companions from the recurring reaction',
         state=reporter)
    sup=g.product('sda_supernatant','SourcecollectedSDAreportercontainingsupernatant',
                  K.MOLECULAR,state=b.x.state);surface=g.product('surface_residual','Sourcecell/surface-associatedresidualfraction',K.MOLECULAR);g.react('collect_supernatant','SourcecollectSDA supernatant, notentirecellcompartment',S.EXTRACTION,((b.x,R.TEMPLATE),b.cond('collection','Sourcephysicalsupernatantcollection')),(sup,surface));g.mark_terminal(Terminal(surface.id,Disposition.UNRESOLVED,'Residualcells/Ada/DNAfateunassigned.'));b.x=sup
    b.op('heat_stop','Source80C20mininactivation',S.THERMAL_TREATMENT,(b.cond('heat_conditions','Source80C20min'),),state=b.x.state)
    reverse_order = Construct([Segment('RPcel', RP)], name='Published RPcel order')
    reverse = b.stock('pcr_rp', 'Source RPcel at 100 nM', K.OLIGO, R.STRUCTURAL,
                      state=reverse_order)
    forward_order = Construct([Segment('FP142s', FP)], name='Published FP142s order')
    forward = b.stock('pcr_fp', 'Source FP142s at 100 nM', K.OLIGO, R.STRUCTURAL,
                      state=forward_order)
    contact = StrandPCRGeometry(
        b.x.state, (PCRStrandContact('SDA reporter', reverse[0].id, reverse_order, len(RP)),),
        'On the retained representative complete-copy reporter, RPcel pairs to its '
        'TP-derived complement. The forward site requires the opposite copy. '
        'Native reporter distributions and whole product boundaries remain open.')
    first_copy, = contact.bindings()
    reciprocal = PrimerExtension(
        first_copy.product('Selected first RPcel extension'),
        forward_order, len(FP),
        'On a complete RPcel copy, FP142s pairs to the BP-derived interval.')
    selected_product = Scene.duplex(
        [replace(part, inferred=True) for part in reciprocal.product()],
        label='INFERRED — selected PCR duplex retaining the TP molecular ID')
    selected_product.note('top', 'The shown class requires both extensions to traverse '
                          'the represented reporter. Native insert and junction boundaries remain open.')
    b.op('pcr', 'INFERRED — amplify the selected reporter class', S.PCR,
         (reverse, forward, b.stock('taq', 'Source 1 U HotStart Taq DNA polymerase'),
          b.stock('pcr_nt', 'Source 500 nM dNTP addition', K.MOLECULAR, R.STRUCTURAL),
          b.cond('pcr_conditions', '95 °C 10 min; 30 × (95 °C 15 s, 60 °C 30 s, '
                 '72 °C 20 s); 72 °C 5 min')), geometry=contact, state=selected_product)
    g.annotate(DetailView(
        'pcr', 'INFERRED — reciprocal FP142s contact on the first RPcel copy',
        'The preceding reaction view checks RPcel on the retained reporter. This view checks '
        'FP142s against the resulting conditional first copy before the illustrated PCR duplex.',
        state=reciprocal,
    ))
    b.split('outsource_aliquot','Source5ngconvertedPCRDNAselectedforSangon',[('selected','Source5ngPCRDNAforsequencingprovider',None),('rest','UntransferredPCRstock; mass/fateunassigned',Disposition.UNRESOLVED)])
    b.op('provider_library', 'Provider prepares the selected reporter library', S.MAGIC,
         product='Provider sequencing library with unassigned adapters, indexes and platform')
    provider_source = ('Published PMC12012555 SI Appendix pp. 3–4, PCR of SDA products '
                       'on DNA origami substrates and on fixed cells for NGS')
    provider = g.input('sangon_sequencing', 'Sangon Biotech sequencing service',
                       K.CONDITION, source=provider_source)
    lib = g.product('library', 'Provider sequencing library from fixed-cell proximity reporters',
                    K.LIBRARY, state=b.x.state)
    g.react('load', 'Submit the provider-prepared library for sequencing', S.GENERIC,
            ((b.x, R.TEMPLATE), (provider, R.CONDITION)), (lib,),
            changes_molecule=False, source=provider_source)
    g.declare_reviewed_scope(('source', 'formaldehyde', 'fix'),
                             'Published PADSE-seq SI lines 149–155, fixed-cell preparation')
    g.declare_reviewed_scope(
        ('blocker', 'block', 'her2_binding_conditions', 'her2_recognition',
         'her2_wash_condition', 'her2_wash', 'assori', 'sperm_block',
         'sp_block_conditions', 'sp_block', 'sp_block_wash_condition', 'sp_block_wash',
         'bp_binding_conditions', 'bp_recognition', 'bp_wash_condition', 'bp_wash',
         'nickase_initial', 'activation_buffer', 'activate', 'activation_wash_condition',
         'activation_wash', 'tp', 'sperm_template', 'tp_conditions', 'tp_hybrid',
         'template_wash_condition', 'template_wash'),
        'Published PADSE-seq SI lines 164–178 and Table S1, selected fixed-cell binding and activation',
    )
    g.declare_reviewed_scope(
        ('sda_components', 'nickase_sda', 'klenow', 'sda_nt', 'sda_buffer',
         'sda', 'sda_recut', 'sda_reverse', 'collection', 'collect_supernatant',
         'heat_conditions', 'heat_stop'),
        'Published PADSE-seq SI lines 179–182 and main Results, mechanism of PADSE-seq; '
        'three graph operations show one source-scoped molecular path within a shared reaction',
    )
    g.declare_reviewed_scope(
        ('pcr_rp', 'pcr_fp', 'taq', 'pcr_nt', 'pcr_conditions', 'pcr',
         'outsource_aliquot', 'provider_library', provider.id, 'load', lib.id),
        provider_source,
    )
    g.sequence(lib, SequencingPlan(
        limitation='The fixed-cell NGS Methods refer to the origami NGS subsection for '
                   'the provider handoff. Platform, run settings, adapter and read landing '
                   'remain open for this sample. The linked project PRJNA1185922 uses CRE '
                   'and DRE group labels for the three cell lines. Their correspondence '
                   'to the selected HER2 route and proximity range remains open.'))
    g.add_source_item(SourceItem('unassembled','Knownsource5azidewholeprobes/TPN30/proteinlabelsretained; fullAbDNAbackbone/nick/SDAproducts/providerlibraryunassembled.','Localcomputedpairingsareconditionalcandidateviews, notwholechemicalvalidation orsourceabsence.'));return g

PAGE_FILE = 'padse-seq.html'
TITLE = 'PADSE-seq fixed-cell DNA reporter workflow'


def render_page():
    graph = protocol_graph()
    plan = graph.sequencing['library']
    start = graph.materials['sda_supernatant']
    route = Workflow(MolecularState('Collected proximity reporter DNA from the fixed-cell supernatant',
                                    tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('pcr_product', 'Copy the protein and molecular IDs into a PCR duplex',
         'On the inferred complete-copy path, RPcel extends across the template ID '
         'and the BPcel-1 region. FP142s pairs to the resulting copy.'),
        ('outsource_aliquot_selected', 'Select the PCR product for the sequencing provider',
         'The aliquot carries the reporter IDs. Provider adapter, index and read placement remain open.'),
    ):
        output = graph.materials[key]
        route.react(title, output.state.rows(), name=title, note=caption)
    return '\n'.join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_padse-seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Sequencing output', 'unassigned',
                      'The BP-derived field identifies the protein near HER2. '
                      'The template contributes a separate 30-base molecular ID.', 'include'),
        ), 'Supplementary Figure S17 shows a 51-base analyzed interval for the ~30 nm fixed-cell case. '
           'The displayed protein field occupies 21 bases, including the six-base HER1 barcode '
           'ACGTAC in this example. The analyzed interval is part of the readout. Its mate, '
           'position in the instrument read and cycle count remain open.'),
        panel(graph.materials['outsource_aliquot_selected'].state.rows(),
              caption='INFERRED — fixed-cell HER2 reporter before provider library preparation. '
                      'The reported HER1 field and molecular ID are carried on this PCR duplex.'),
        '<h2>Recovered reporter to provider library</h2>',
        '<p>Activated proximity probes contribute the protein field to the displaced DNA reporter '
        'that is recovered from the supernatant.</p>',
        workflow_panel(route),
        '<details><summary>Reciprocal primer contact and provider read limits</summary>',
        info(plan.limitation),
        info('The SK-BR-3 CRE1 and DRE1 archive examples each store 150-base mates. '
             'Their experimental labels do not establish which run, if either, supplied the '
             'selected HER2 reporter interval.'),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</details>',
        '<details><summary>Full fixed-cell reporter preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')), '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    import re
    c=Check();g=protocol_graph();c('AzideisnotthreeNnucleotides',sum(len(x.top)for x in literal(SP,True).strands['source'].segs),len(SP));c('Fourconjugatefactoryremainders',sum(k.endswith('_assay_aliquot_rest')for k in g.terminals),4);c('UseactualconjugatedHER2aliquot',any(p.material=='her2_assay_aliquot_selected'for p in g.steps['her2_recognition'].inputs),True);c('TPnt30retained',TP.count('N'),30);c('Source3OHBPprimersco-retainednotnewstock',any(p.material=='retained_bp_primers'and p.role==R.STRUCTURAL for p in g.steps['sda'].inputs),True);c('Initialnick5UandSDA10Useparatestocks',g.producer_of('sda_product').id,'sda');c('SDAactualnucleotides',any(p.material=='sda_nt'and p.role==R.STRUCTURAL for p in g.steps['sda'].inputs),True);c('Collectedsupernatantnotcellstock',g.steps['heat_stop'].inputs[0].material,'sda_supernatant');c('PCRactualNTcontribution',any(p.material=='pcr_nt'and p.role==R.STRUCTURAL for p in g.steps['pcr'].inputs),True);c('Provideronly5ngaliquot',g.steps['provider_library'].inputs[0].material,'outsource_aliquot_selected');c('Surfacefateunresolved',g.terminals['surface_residual'].disposition,Disposition.UNRESOLVED)
    provider_input = g.materials['outsource_aliquot_selected'].state
    c('The selected provider aliquot retains the copied molecular ID',
      [len(part) for part in provider_input.strands['top'].segs if part.feature == MOLECULAR_ID],
      [30])
    c('The selected provider aliquot retains the HER1 barcode and 21-base observed interval',
      ([part.top for part in provider_input.strands['top'].segs if part.feature == HER1_FEATURE],
       len(HER1_REPORTER_REGION)),
      ([HER1_ID], 21))
    p=sources_root()/Path(__file__).resolve().parents[1].name/'pnas.2425000122_supp_pnas.2425000122.sapp.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1073/pnas.2425000122')):
        t=re.sub(r'\s+','',p.read_text())
        for k,v in SOURCE_ORDERINGS.items():c('Originalwholemodifiedordering '+k,v in t,True)
    c('SPAssoricandidateexactpaircomputable',len(local_candidate(SP,ASSORI).strands),2);c('Privatepartial',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
