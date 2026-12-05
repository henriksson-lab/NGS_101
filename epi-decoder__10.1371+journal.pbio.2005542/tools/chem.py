from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Scene,Segment,feature,revcomp,complement_segments,
                     MolecularState,Workflow,workflow_panel,Construct)
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry, PCRPrimer
class B:
    def __init__(self,title,authority,start,kind=K.BIOLOGICAL,state=None):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,kind,primary=True,state=state)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source mixture including incomplete/unreacted/off-target classes; occupancy/recovery unassigned',reason=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR);kw={}
        if kind==S.MAGIC:kw['reason']=reason or 'Positive source operation; complete occupied molecular inputs/products and historical formulation unassembled, not a missing-information conclusion.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,extra=()):
        y=self.g.product(key+'_kept','Actual source retained physical fraction; yield/carryover unassigned',K.MOLECULAR);w=self.g.product(key+'_waste','Actual separated source workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label))+tuple(extra),(y,w));self.g.discard(w,'Actual workup fraction excluded; no perfect specificity or molecular yield claim.');self.x=y
    def split(self,key,label,selected,remainder):
        y=self.g.product(key+'_selected',selected,K.MOLECULAR);r=self.g.product(key+'_remainder',remainder,K.MOLECULAR)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r));self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder));self.x=y;return y

def unknown_scene():
    s=Scene();s.strand('unassembled',[Segment('source products unassembled','[unassembled]',placeholder=True)]);return s
AUTHORITY='Published PLOS2018 PMC6059479 Methods170/174/178, Fig1 original PDFp3; actual S1Fig TIFF and S7Table XLSX. HO/KanMX route only, not ADE2.'
ORDERS={
'2B_UP_Fw':'AATGATACGGCGACCACCGAGATCTACACCTTCCGATCTAGATGTCCACGAGGTCTCT',
'2B_DN_Fw':'AATGATACGGCGACCACCGAGATCTACACTCTTCCGATCTACGGTGTCGGTCTCGTAG',
'2B_UP_Rv_all':'CAAGCAGAAGACGGCATACGAGATNNNNNNGTCGACCTGCAGCGTACG',
'2B_DN_Rv_all':'CAAGCAGAAGACGGCATACGAGATNNNNNNAACGAGCTCGAATTCATCGA',
'2B_UP_Seq':'ACACCTTCCGATCTAGATGTCCACGAGGTCTCT',
'2B_DN_Seq':'ACACTCTTCCGATCTACGGTGTCGGTCTCGTAG'}
def oligo(name):
    sc=Scene();s=ORDERS[name]
    if 'NNNNNN' in s:
        a,z=s.split('NNNNNN');parts=[Segment(name+' P7-side',a),Segment('Six-base sample index','NNNNNN',feature=feature('epidecoder.sample','sample_index','unknown',note='Input/IP plate index; selected values unassigned')),Segment(name+' genomic foot',z)]
    else:parts=[Segment(name,s)]
    sc.strand(name,parts);return sc

def qc(b,key,label):
    y=b.g.product(key+'_qc',label,K.MOLECULAR);r=b.g.product(key+'_stock','Stock remaining after analytical allocation; amount unassigned',K.MOLECULAR);b.g.react(key,label,S.SPLIT,((b.x,R.TEMPLATE),),(y,r));b.g.mark_terminal(Terminal(y.id,Disposition.QC,label));b.x=r

def genomic_reporter():
    sc=Scene();sc.strand('HO reporter partial context',[Segment('BC_UP20','[20-base-BC_UP]',placeholder=True,feature=feature('epidecoder.ho.up','feature_barcode','unknown',note='Clone-linked tagged-protein reporter identity, not cell/UMI')),Segment('Intervening KanMX genomic context','[unassembled HO/KanMX interval]',placeholder=True),Segment('BC_DN20','[20-base-BC_DN]',placeholder=True,feature=feature('epidecoder.ho.dn','feature_barcode','unknown',note='Paired clone-linked locus reporter; exact barcode lookup deferred'))]);return sc

def reporter_pcr_geometry(locus):
    reverse_name = "2B_" + locus + "_Rv_all"
    reverse = ORDERS[reverse_name]
    foot = reverse.split("N" * 6)[1]
    reporter = genomic_reporter().strands["HO reporter partial context"]
    barcode = reporter.segs[0 if locus == "UP" else 2]
    template = Construct([
        Segment("reverse genomic foot", foot, inferred=True),
        role("reporter flank"),
        barcode,
        role("opposite reporter flank"),
    ], name="INFERRED selected " + locus + " reporter fragment")
    return PCRGeometry.regional(
        template, PCRPrimer(reverse_name, reverse, len(foot)),
        reverse_pool="2B_" + locus + "_Fw",
        reverse_region="opposite reporter flank",
        statement="INFERRED — the printed reverse genomic foot specifies a "
                  "conditional contact on a selected reporter fragment. The "
                  "forward primer region is shown without a founding register.")


def protocol_graph():
    b=B('Epi-Decoder HO reporter: input and TAP-ChIP barcode libraries',AUTHORITY,'Actual pool of yeast clones: paired HO/KanMX genomic barcodes and one endogenous TAP-tagged protein per clone',state=genomic_reporter());g=b.g
    b.op('crosslink', 'Cross-link the log-phase culture for 20 minutes', S.CROSS_LINKING,
         (b.cond('fix', 'One-tenth culture volume of fresh Fix Solution: 1% formaldehyde, '
                        '50 mM HEPES-KOH pH 7.5, 100 mM NaCl and 1 mM EDTA'),
          b.cond('fix_conditions', 'Culture OD660 approximately 0.4')),
         product='Fixed yeast-cell suspension with unresolved cross-link occupancy')
    b.op('quench', 'Quench formaldehyde fixation with glycine', S.QUENCHING,
         (b.stock('glycine', '125 mM final glycine', K.MOLECULAR, R.STRUCTURAL),
          b.cond('quench_time', '5 min')))
    b.clean('cells','ColdTBS/.2mMPMSF wash; pellet frozen -80C')
    b.op('lyse', 'Disrupt approximately 1.5 billion fixed cells by bead beating', S.EXTRACTION,
         (b.cond('lysis_supplies', 'Zirconia/silica beads and 200 µL breaking buffer: '
                                   '100 mM Tris pH 7.9, 20% glycerol and EDTA-free protease inhibitor'),),
         product='Crude cell lysate containing chromatin before washes and clarification')
    b.clean('fa','Two1mlFA washes: HEPES/NaCl/EDTA/Triton/deoxycholate/PIC')
    b.op('sonicate', 'Shear washed chromatin with a Bioruptor PICO', S.FRAGMENTATION,
         (b.cond('sonication', '10 min, 30 s intervals'),),
         product='Sheared chromatin and insoluble material before clarification; '
                 'fragment ends and crosslink occupancy unassigned')
    b.clean('clarify','Clarify4000rpm5min4C, retain chromatin lysate')
    inp=g.product('input100','Actual100ul INPUT chromatin allocation',K.MOLECULAR);ip=g.product('ip1000','Actual1ml chromatin for HO IgG-Sepharose IP',K.MOLECULAR);rem=g.product('chromatin_remainder','Untransferred clarified chromatin; amount unassigned',K.MOLECULAR)
    g.react('chromatin_allocate','Separate source INPUT and IP allocations',S.SPLIT,((b.x,R.TEMPLATE),),(inp,ip,rem));g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Untransferred chromatin'))
    rawbeads=g.input('igg_beads_raw','Actual IgGSepharose6FastFlow allocation before source prewash',K.MOLECULAR)
    pbsb=g.input('pbsb_stock','Actual aggregate PBSB stock allocations for three bead prewashes, PBS+5mg/ml BSA; total volume unassigned',K.MOLECULAR)
    bsa=g.product('pbsb_bsa','BSA molecular component of same actual PBSB wash allocations',K.MOLECULAR);pbs=g.product('pbsb_buffer','PBS component of same actual PBSB wash allocations',K.CONDITION)
    g.react('pbsb_parts','Expose copresent BSA and PBS from same source wash stock',S.GENERIC,((pbsb,R.TEMPLATE),),(bsa,pbs),changes_molecule=False)
    washed=g.product('igg_beads_washed','Actual three-times PBSB-prewashed IgGSepharose; residual BSA carryover unassigned',K.MOLECULAR);washout=g.product('igg_prewash_removed','Actual removed PBSB prewash fractions',K.WASTE)
    g.react('igg_prewash','Three source PBSB prewashes BEFORE chromatin capture',S.CLEANUP,((rawbeads,R.TEMPLATE),(bsa,R.STRUCTURAL),(pbs,R.CONDITION)),(washed,washout));g.discard(washout,'Actual removed prewash fractions; no assertion zero BSA carryover on washed beads')
    b.x=ip
    b.op('tap_capture', 'Bind TAP-associated chromatin to IgG Sepharose for 6 hours at 4 °C with rotation',
         S.BINDING, ((washed, R.STRUCTURAL),),
         product='IgG Sepharose with bound TAP-associated chromatin and unbound material before washing')
    b.clean('ip_wash','TwoFA/two500mMNaClFA/twoRIPA/oneTE washes; retain Sepharose')
    b.clean('ip_elute','Actual100ul50mMTris8/10mMEDTA/1%SDS,65C10min; retained eluate versus beads')
    purified={}
    for fate,stock in [('input',inp),('ip',b.x)]:
        b.x=stock
        b.op(fate + '_deproteinize', 'Treat separately with RNase A and Proteinase K at 50 °C',
             S.DEPROTEINIZATION, (
                 b.stock(fate + '_rnase', 'Source RNase A'),
                 b.stock(fate + '_pk', 'Source Proteinase K'),
                 b.cond(fate + '_te', 'Source TE and one-hour digestion conditions'),
             ), product='DNA and enzymatic digestion products before crosslink reversal')
        b.op(fate + '_reverse_crosslinks', 'Reverse crosslinks overnight at 65 °C',
             S.CHEMICAL_CONVERSION, (b.cond(fate + '_reversal_heat', 'Source crosslink reversal conditions'),),
             product='DNA and released material before column purification')
        b.clean(fate+'_column','QIAquickPCRpurification');purified[fate]=b.x
    products=[]
    for fate,stock in purified.items():
        up=g.product(fate+'_up_template','Selected BC_UP PCR template allocation',K.MOLECULAR);dn=g.product(fate+'_dn_template','Selected BC_DN PCR template allocation',K.MOLECULAR);r=g.product(fate+'_dna_remaining','Untransferred purified '+fate+' DNA',K.MOLECULAR)
        g.react(fate+'_pcr_allocate','Separate UP/DN PCR allocations; quantities unassigned',S.SPLIT,((stock,R.TEMPLATE),),(up,dn,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,'Untransferred DNA'))
        for locus,x in [('UP',up),('DN',dn)]:
            k=fate+'_'+locus.lower();b.x=x
            primers=[b.stock(k+'_'+end,'Actual '+name,K.OLIGO,R.STRUCTURAL,state=oligo(name)) for end,name in [('fw','2B_'+locus+'_Fw'),('rv','2B_'+locus+'_Rv_all')]]
            supplies=(b.stock(k+'_pol','Actual PCR polymerase functional allocation; identity/dose/packaging unassigned'),b.stock(k+'_supplies','Actual PCR nucleotide/buffer supplies aggregate; identities/packaging unassigned',K.MOLECULAR,R.STRUCTURAL))
            b.op(k+'_pcr','Separate '+fate+' BC_'+locus+' PCR; plate-specific six-base index',S.PCR,tuple(primers)+supplies,geometry=reporter_pcr_geometry(locus))
            b.split(k+'_pool_select','Actual equimolar contribution selected from this PCR','Selected PCR pool contribution','Untransferred PCR stock');products.append(b.x)
    pool=g.product('amplicon_pool','Actual equimolar pool of four input/IP UP/DN PCR contributions',K.MOLECULAR);g.react('equimolar_pool','Actual source equimolar PCR pooling',S.POOL,tuple((x,R.TEMPLATE)for x in products),(pool,));b.x=pool
    b.clean('gel','Source100–150bp agarose fraction; recovery/other molecular classes unassigned')
    b.split('master_select','Selected share for indexed sequencing masterpool','Selected sample pool contribution','Untransferred size-selected stock')
    other_pools = g.input('other_pools', 'Other indexed input and ChIP pool contributions; '
                          'sample identities, quantities and count unassigned', K.MOLECULAR)
    masterpool = g.product('masterpool_product', 'Combined indexed sequencing master pool',
                           K.MOLECULAR)
    g.react('masterpool', 'Combine indexed contributions from multiple sample pools',
            S.POOL, ((b.x, R.TEMPLATE), (other_pools, R.TEMPLATE)), (masterpool,),
            changes_molecule=False, source='Published Figure 1B and Barcode data preprocessing.')
    b.x = masterpool
    b.split('load_select','Selected final pooled loading allocation','Actual loading aliquot','Untransferred sequencing masterpool')
    seq=[b.stock('read_'+loc,'Actual custom sequencing primer '+name,K.OLIGO,R.STRUCTURAL,state=oligo(name))for loc,name in [('up','2B_UP_Seq'),('dn','2B_DN_Seq')]]
    lib=g.product('library','Selected barcode library loading mixture; actual complete allele/index geometry unassembled',K.LIBRARY);g.react('load','Custom UP/DN primer mixture; single-end HiSeq2500/MiSeq',S.MAGIC,((b.x,R.TEMPLATE),)+tuple(seq),(lib,),reason='Source custom primers one or mixture; selected mixed UP/DN library uses both. Complete selected genomic insert and landing/read-index allocation unresolved.')
    g.sequence(lib,SequencingPlan(acquired_roles=('Read 1',), limitation='Source single-end >50bp; exact cycle count unassigned; index read-cycle allocation and whole allele remain unassembled. Computational six-index/20barcode extraction is not a physical trim.'))
    declare_page_scope(g)
    g.add_source_item(SourceItem('source_scope',AUTHORITY,'Source-qualified partial graph; barcode identifies clone-linked protein/locus, not a cell or molecular deduplication UMI.'))
    g.add_source_item(SourceItem('run_scope','Source single-end >50bp; exact cycle count unassigned.','No invented integer cycle count or sequencing construct/landing proof.'))
    g.cover_source_item(SourceCoverage('source_scope','modelled','source'))
    g.cover_source_item(SourceCoverage('run_scope','modelled','load'))
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    import zipfile,xml.etree.ElementTree as ET
    c=Check();g=protocol_graph()
    c('Typed publication gate',g.publication_problems(),[])
    c('Actual input and IP allocated before capture',g.producer_of('input100').id,g.producer_of('ip1000').id)
    c('Capture consumes prewashed beads, not fresh PBSB',g.steps['tap_capture'].inputs[1].material,'igg_beads_washed')
    c('BSA wash component from actual PBSB stock',g.producer_of('pbsb_bsa').id,'pbsb_parts')
    c('Removed PBSB wash not carried as fresh capture addition',g.terminals['igg_prewash_removed'].disposition,Disposition.DISCARD)
    c('Only IP stock captured',g.steps['tap_capture'].inputs[0].material,'ip1000')
    c('Four source PCR categories',len([s for s in g.steps.values()if s.kind==S.PCR]),4)
    c('No early input/IP pooling',g.steps['input_deproteinize'].inputs[0].material,'input100')
    c('Only selected PCR contributions pooled',[x.material for x in g.steps['equimolar_pool'].inputs],[f+'_'+l+'_pool_select_selected'for f in ('input','ip')for l in ('up','dn')])
    c('Final loading has stock remainder','load_select_remainder'in g.terminals,True)
    c('Custom primers are suffixes of actual forward orders',all(ORDERS['2B_'+x+'_Fw'].endswith(ORDERS['2B_'+x+'_Seq'])for x in ('UP','DN')),True)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'journal.pbio.2005542_supp_pbio.2005542.s012.xlsx'
    if have(c,Source(p,'https://doi.org/10.1371/journal.pbio.2005542.s012')):
        with zipfile.ZipFile(p)as z:
            ss=ET.fromstring(z.read('xl/sharedStrings.xml'));ns={'m':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'};strings=[''.join(t.itertext())for t in ss.findall('m:si',ns)]
            for name,seq in ORDERS.items():c('Whole original order '+name,seq in strings,True)
    c.report()

# Curator-written inventory: source main170/174/178, S7 whole orders and S1 layout.
# Deliberately independent of runtime graph traversal.
def declare_page_scope(g):
    g.declare_reviewed_scope((
        'source','fix','fix_conditions','crosslink','glycine','quench_time','quench',
        'cells_condition','cells','lysis_supplies','lyse','fa_condition','fa',
        'sonication','sonicate','clarify_condition','clarify','chromatin_allocate',
        'igg_beads_raw','pbsb_stock','pbsb_parts','igg_prewash','tap_capture',
        'ip_wash_condition','ip_wash','ip_elute_condition','ip_elute',
        'input_rnase','input_pk','input_te','input_deproteinize','input_reversal_heat','input_reverse_crosslinks',
        'input_column_condition','input_column','input_pcr_allocate',
        'input_up_fw','input_up_rv','input_up_pol','input_up_supplies',
        'input_up_pcr','input_up_pool_select',
        'input_dn_fw','input_dn_rv','input_dn_pol','input_dn_supplies',
        'input_dn_pcr','input_dn_pool_select',
        'ip_rnase','ip_pk','ip_te','ip_deproteinize','ip_reversal_heat','ip_reverse_crosslinks',
        'ip_column_condition','ip_column','ip_pcr_allocate',
        'ip_up_fw','ip_up_rv','ip_up_pol','ip_up_supplies',
        'ip_up_pcr','ip_up_pool_select',
        'ip_dn_fw','ip_dn_rv','ip_dn_pol','ip_dn_supplies',
        'ip_dn_pcr','ip_dn_pool_select',
        'equimolar_pool','gel_condition','gel','master_select','other_pools',
        'masterpool','load_select','read_up','read_dn','load','library',
    ), AUTHORITY)

PAGE_FILE = 'epi-decoder.html'

def amplicon_parts(locus):
    fw=ORDERS['2B_'+locus+'_Fw'];read=ORDERS['2B_'+locus+'_Seq']
    rv=ORDERS['2B_'+locus+'_Rv_all'];p7,foot=rv.split('N'*6)
    if not fw.endswith(read):raise ValueError('Custom read oligo must be retained as a complete forward-primer suffix')
    return [Segment(locus+' P5-side primer prefix',fw[:-len(read)],inferred=True),
            Segment(locus+' custom sequencing site',read,inferred=True),
            role(locus+' flank, if any',inferred=True),
            role(locus+' reporter barcode',length_bp=20,inferred=True,
                 molecular_feature=genomic_reporter().strands['HO reporter partial context'].segs[0 if locus=='UP'else 2].feature),
            role(locus+' other flank, if any',inferred=True),
            Segment(locus+' reverse genomic foot',revcomp(foot),inferred=True),
            Segment(locus+' reverse-complement sample index','N'*6,inferred=True,
                    feature=feature('epidecoder.sample','sample_index','unknown',note='Source input/IP plate index; selected member unassigned')),
            Segment(locus+' P7-side boundary',revcomp(p7),inferred=True)]


def amplicon_rows():
    sc=Scene()
    for locus in ('UP','DN'):
        sc.strand(locus,amplicon_parts(locus),label='INFERRED BC_'+locus+' PCR')
    return sc.rows()


def read_binding_scene(locus):
    top=amplicon_parts(locus);bottom=complement_segments(top)
    sc=Scene();sc.strand('reference',top,label='INFERRED '+locus+' reference')
    sc.anneal('complement',bottom,to='reference',pair=(bottom[-1].name,top[0].name),
              unpaired=tuple(x.name for x in bottom if x.is_role_token()),label='Intended complement')
    sc.anneal('custom read',[Segment(locus+' supplied custom read primer',ORDERS['2B_'+locus+'_Seq'])],
              to='complement',pair=(locus+' supplied custom read primer',locus+" custom sequencing site'"),
              label='Source custom read primer')
    return sc


def molecular_walkthroughs():
    def reporter():return genomic_reporter().rows()
    common=Workflow(MolecularState('HO/KanMX reporter in the pooled yeast library',tuple(reporter())),track_graph=False)
    common.react('1 · Fix the pooled, TAP-tagged yeast culture and quench',reporter(),
        note='Grow pooled colonies to log phase, OD660 about 0.4. Add one-tenth culture volume of source Fix Solution for 20 min; quench with final 125 mM glycine for 5 min. Source prints 1% formaldehyde in that solution; stock/final convention remains unresolved. Each clone links an endogenous tagged protein to two reporter identities; fixation does not install new DNA barcodes.')
    common.react('2 · Lyse, sonicate and separate input from TAP-ChIP material',reporter(),
        note='Approximately 1.5×10⁹ cells: bead-beat in 200 µl breaking buffer, wash in FA buffer, Bioruptor PICO 10 min at 30 s intervals and clarify. Allocate 100 µl chromatin as INPUT and 1 ml to IP; keep untransferred stock distinct. Sonication changes fragment boundaries, not the clone-linked barcode sequences. The reporter diagram is a source locus reference, not an assertion that both barcodes remain on every sonicated fragment.')
    branches=[]
    for fate in ('INPUT','IP'):
        w=Workflow(MolecularState('Separate '+fate+' chromatin allocation',tuple(reporter())),track_graph=False)
        if fate=='IP':
            w.react('3IP · IgG-Sepharose captures TAP-associated chromatin',reporter(),
                note='Prewash IgG-Sepharose6 FastFlow three times in PBS/BSA. Capture from the separate 1 ml chromatin aliquot for 6 h at 4°C with rotation. Wash twice FA, twice high-salt FA, twice RIPA and once TE; elute in 100 µl SDS-containing buffer, 65°C 10 min. Reporter enrichment reflects protein association and background; this is not DNA barcode ligation or perfect occupancy selection.')
        w.react('4'+fate+' · Recover de-crosslinked DNA independently',reporter(),
            note='For '+fate+': add 0.5 µl RNaseA (10 mg/ml) and 10 µl ProteinaseK (10 mg/ml) in 70 µl TE; 50°C 1 h, then 65°C overnight. QIAquick-purify DNA. INPUT and IP are not pooled at this stage. Crosslink reversal/proteolysis release DNA; no new barcode is generated.')
        w.react("INFERRED — show the two separately allocated PCR primer contacts",
                [row for locus in ("UP", "DN") for row in reporter_pcr_geometry(locus).rows()],
                note="Each panel shows a selected barcode-bearing reporter fragment. "
                     "The index tail does not belong to the incoming genomic template.")
        w.react('5'+fate+' · INFERRED — separate UP and DN PCRs with indexed reverse primers',amplicon_rows(),
            note='Allocate '+fate+' DNA to two separate PCRs: 2B_UP_Fw + 2B_UP_Rv_all and 2B_DN_Fw + 2B_DN_Rv_all. A six-base sample index distinguishes the source input/IP plate. Exact source polymerase, cycle schedule, selected barcode/index members and full genomic amplicons remain unassembled. Intended PCR-reference classes show primer-derived boundaries, not validated whole molecules.')
        branches.append(w)
    finish=Workflow(MolecularState('Four independently generated source PCR stocks',tuple(amplicon_rows())),track_graph=False)
    finish.react('6 · Select equimolar PCR contributions, pool and gel-select',amplicon_rows(),
        note='Mix actual selected PCR contributions equimolarly and select 100–150-bp DNA from an agarose gel. Untransferred stocks and excluded gel fractions remain separate. Indexed sample pools can enter a sequencing masterpool. The two representative UP/DN reference classes do not imply shared input/IP indexes or that only two original PCRs were prepared.')
    finish.react('7 · Supply custom read primers; sequence the indexed reporter pools',amplicon_rows(),
        note='Source HiSeq2500 / MiSeq, single-end longer than 50 bases; no exact integer cycle count is inferred. The mixed UP/DN preparation uses both custom oligos shown below. Local binding is computed against intended primer-derived sites; complete genomic alleles and actual cycle spans remain unassembled. Counting/reporting 20-base barcodes and six-base sample indexes is computational, followed by separate IP/input normalization.')
    return common,*branches,finish


def render_page():
    from page import head,info,caveat,table
    from chemdraw import panel
    from protocol_views import assemble_page,WorkflowSection,PlanLimitationSection
    from chemistry_validation import check_graph,Status
    g=protocol_graph();g.require_publishable()
    overview=(
        '<div class="wrap" data-protocol-complete="true"><h1>Epi-Decoder</h1>'
        '<p>Measure protein binding at one genomic locus by sequencing yeast reporter barcodes. '
        'Each clone carries a tagged protein and two known barcodes around the HO/KanMX reporter. '
        'TAP immunoprecipitation enriches protein-associated reporter DNA; input DNA measures clone abundance.</p>'
        +info('Source: <a href="https://doi.org/10.1371/journal.pbio.2005542">Korthout et al., PLOS Biology (2018)</a>. '
              'Selected HO/KanMX preparation: published Methods, S1 Figure and S7 oligonucleotide table. '
              'The ADE2 construction and validation-qPCR branches are separate.')
        +caveat('The preparation and six whole PCR/read-primer orders are declared. Selected genomic alleles, '
                'barcode values and complete occupied PCR/read-landing geometry remain unassembled. '
                'A passing workflow gate checks source coverage and material fates; it does not establish every molecular reaction.')
        +'<h2>How the assay works</h2>'
        +table(('Stage','Physical preparation','What it preserves'),(
            ('Chromatin','Fix, lyse and sonicate the pooled yeast culture.','Clone-specific reporter DNA and protein-associated chromatin.'),
            ('Input and ChIP','Allocate 100 µl input and 1 ml separately for IgG-Sepharose TAP-ChIP.','Input abundance and protein-associated DNA remain separate.'),
            ('Four PCRs','Amplify UP and DN regions separately from both input and ChIP DNA.','A six-base sample index distinguishes the source input/IP plate.'),
            ('Sequence','Select equimolar PCR contributions, pool and gel-select 100–150 bp DNA.','Reporter counts support a computational ChIP/input comparison.'),
        ))
        +info('The genomic barcodes identify clone-linked protein/locus reporters. They are not single-cell barcodes or deduplication UMIs. '
              'Counting, filtering and normalization are computational analyses, not additional DNA-cleavage steps.')
        +'<h2>Read setup</h2>'
        +table(('Item','Source-defined scope'),(
            ('Platform','HiSeq2500 or MiSeq; single-end, more than 50 bases. No exact integer cycle count is invented.'),
            ('Custom read primers','2B_UP_Seq and 2B_DN_Seq, one or a mixture; this mixed UP/DN model declares both.'),
            ('Reporter/index','The HO analysis extracts 20-base reporter barcodes and six-base sample indices. Exact read-cycle placement and a separate index-read recipe are unassembled.'),
        ))
        +'<h2>Source wording to retain</h2>'
        +caveat('The source adds one-tenth culture volume of Fix Solution, printed as 1% formaldehyde. '
                'The model preserves both the stock wording and volume ratio; it does not silently call 1% the final culture concentration.')
        +'<h2>Known PCR and sequencing oligos</h2>'
        +'<p>Whole source orders from S7 Table. NNNNNN denotes the six-base sample-index window; selected index values are unassigned. '
        'The source S1 Figure places P5–seq–U1/D1 forward primers and P7–index–U2/D2 reverse primers on the two reporter regions.</p>'
    )
    oligos=''.join('<h3>'+name+'</h3>'+panel(oligo(name).rows(),caption='Whole source oligo; complete selected genomic amplicon is not implied.')for name in ORDERS)
    claims=check_graph(g)
    audit=('<h2>Molecular validation scope</h2>'+table(('Claim status','Computed count'),tuple((s.value,str(sum(c.status==s for c in claims)))for s in Status))
           +'<p>Unresolved molecular relations and all side-fraction fates remain visible in the complete source-qualified workflow below.</p>')
    return assemble_page(g,[head('Epi-Decoder — reporter barcodes and TAP-ChIP'),overview,
        '<h2>Step by step</h2><p>INFERRED — source locus references and intended PCR classes distinguish the shared chromatin preparation, separate input/IP branches and four PCRs. Exact occupied fragments, genomic alleles, index members and complete primer/read geometry remain unassembled.</p>',
        *(workflow_panel(w,caption=caption)for w,caption in zip(molecular_walkthroughs(),('Shared chromatin preparation','Input: clone abundance reference','TAP-ChIP: protein-associated reporter DNA','Combine selected PCR contributions for sequencing'))),
        '<h2>How the custom read primers relate to the PCR primers</h2><p>Each source custom read oligo is a complete suffix of its forward PCR primer. These computed local sites explain the primer design; the unknown genomic interval still prevents an exact barcode/read-cycle map.</p>',
        *(panel(read_binding_scene(locus).rows(),caption='INFERRED — '+locus+' PCR reference and local custom-read primer pairing; whole source allele unassembled')for locus in ('UP','DN')),
        oligos,audit,'<details><summary>Complete preparation, allocations and model warnings</summary>',WorkflowSection('Complete preparation and material fates'),'</details>',PlanLimitationSection('library'),'<p><a href="01_epi-decoder.html">Research note and open boundaries</a></p></div>'])

if __name__=='__main__':selftest()
