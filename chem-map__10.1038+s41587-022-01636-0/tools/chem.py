from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Scene,Segment,revcomp,feature,complement_segments,MolecularState,Workflow,workflow_panel
from dataclasses import replace
from protocol_model import role
from illumina import P5,P7
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry, PCRPrimer
import nextera
class B:
    def __init__(self,title,authority,start,kind=K.BIOLOGICAL):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,kind,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source mixture including incomplete/unreacted/off-target classes; occupancy/recovery unassigned',reason=None,state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']=reason or 'Positive source operation; complete occupied molecular inputs/products and historical formulation unassembled, not a missing-information conclusion.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,extra=()):
        y=self.g.product(key+'_kept','Actual source retained physical fraction; yield/carryover unassigned',K.MOLECULAR,state=self.x.state);w=self.g.product(key+'_waste','Actual separated source workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label))+tuple(extra),(y,w));self.g.discard(w,'Actual workup fraction excluded; no perfect specificity or molecular yield claim.');self.x=y
    def split(self,key,label,selected,remainder):
        y=self.g.product(key+'_selected',selected,K.MOLECULAR,state=self.x.state);r=self.g.product(key+'_remainder',remainder,K.MOLECULAR,state=self.x.state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r));self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder));self.x=y;return y

AUTHORITY='Published2023 Chem-map PMC10497411 Methods131–159/actualFig1PDFp2; explicitly delegated ref24 publishedPMC8654944 Methods87 +actualSI1p6–7 lines143–151 for loadedpA-Tn5 component ONLY. Publishedref40Nature2015Table1MOESM36 verifiesindexedprimerfamilies in a boundedfollowup. No G4/scATACcellularrecipe inherited; actualindexmembers/occupiedgenomicproductsunassembled.'
SOURCE_ME={'rev':'CTGTCTCTTATACACATCT','A':'TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG','B':'GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG'}
# The three complete orders are verified in delegated ref24 SI1 p6–7;
# reuse only these matching canonical strings, not a Nextera reaction recipe.
ME={'rev':nextera.ME_RC,'A':nextera.ADAPTOR_S5,'B':nextera.ADAPTOR_S7}

# Chem-map Methods explicitly cites Buenrostro2015 ref40 for these v2 families.
# Published Nature Table1 MOESM36 original XLSX establishes the constant bodies
# and eight-base ordered index windows. Actual Chem-map .x members remain unknown.
PRIMER_FOOT={'1':nextera.S5+nextera.ME[:10],'2':nextera.S7+nextera.ME[:7]}
REF40_URL='https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnature14590/MediaObjects/41586_2015_BFnature14590_MOESM36_ESM.xlsx'


def indexed_primer_scene(end,index=None):
    if end not in {'1','2'}:raise ValueError('Source v2 family is Ad1 or Ad2')
    if index is not None and (len(index)!=8 or any(base not in 'ACGT'for base in index)):
        raise ValueError('A selected source-family ordered index must have eight DNA bases')
    seq=index if index is not None else 'N'*8
    sc=Scene();sc.strand('v2Ad'+end,[Segment('P5'if end=='1'else'P7',P5 if end=='1'else P7),
        Segment('ordered '+('i5'if end=='1'else'i7')+' window',seq,'cbc',placeholder=index is None,
            feature=feature('chemmap.sample.'+end,'sample_index','fixed'if index is not None else'unknown',
                note='Ref40 Table1 eight-base ordered primer index; Chem-map selected member and acquired index-read convention unassigned')),
        Segment('source v2Ad'+end+' foot',PRIMER_FOOT[end])],label='Source v2Ad'+end+'.x family')
    return sc


def indexing_geometry():
    """Compute fixed primer footprints on one conditional, filled A/B duplex."""
    template = Construct([
        Segment('transferred A arm', ME['A'], 'r1', inferred=True),
        role('genomic interior unassembled', inferred=True),
        *complement_segments([Segment('transferred B arm', ME['B'], 'r2', inferred=True)]),
    ], 'INFERRED filled A/B fragment class')
    primers = [
        PCRPrimer('v2Ad'+end+'.x', ''.join(seg.top for seg in indexed_primer_scene(end).strands['v2Ad'+end].segs),
                  anneal_nt=len(PRIMER_FOOT[end]))
        for end in ('1','2')
    ]
    return PCRGeometry.exact(
        template, *primers,
        statement='INFERRED conditional A/B duplex after initial copying within the source PCR. The fixed v2 feet land on the transferred A and B arms. Fragment occupancy and selected index members remain unassigned.',
    )


def indexed_library_scene(interior):
    """Representative successful product of the two published primer classes."""
    left = indexed_primer_scene('1').strands['v2Ad1'].segs
    right = indexed_primer_scene('2').strands['v2Ad2'].segs
    a_inner = Segment('A mosaic-end remainder', ME['A'][len(PRIMER_FOOT['1']):])
    b_inner = Segment('B mosaic-end remainder', ME['B'][len(PRIMER_FOOT['2']):])
    parts = (*left, a_inner, interior,
             *complement_segments((*right, b_inner)))
    view = Scene.duplex([replace(part, inferred=True) for part in parts],
                        label='INFERRED — representative amplicon carrying both index windows')
    view.note('top', 'The ordered indexes retain their physical positions in this product class. '
              'Individual index members, acquisition cycles and occupied founder sites remain open.')
    return view


def adapter(name):
    sc=Scene();sc.strand(name,[Segment(name,ME[name])],mod5='phosphate'if name=='rev'else'');return sc

def duplex(name):
    sc=Scene();s=ME[name];core=revcomp(ME['rev']);sc.strand(name,[Segment(name+' tail',s[:-len(core)]),Segment('ME core',core)]);sc.anneal('rev',[Segment('ME rev',ME['rev'])],to=name,pair=('ME rev','ME core'),mod5='phosphate');return sc

def allocate(g,key,stock,n,label,remaining):
    xs=[g.product(key+'_'+str(i),label+' '+str(i+1),K.MOLECULAR,state=stock.state,chemical_state=stock.chemical_state)for i in range(n)];r=g.product(key+'_remainder',remaining,K.MOLECULAR,state=stock.state,chemical_state=stock.chemical_state);g.react(key,'Actual selected aliquots; no duplicated whole stock',S.SPLIT,((stock,R.TEMPLATE),),tuple(xs)+(r,));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remaining));return xs

def components(g,key,label,classes):
    st=g.input(key+'_stock',label,K.MOLECULAR);xs=[g.product(key+'_'+name,caption,kind)for name,caption,kind,role in classes];g.react(key+'_parts','Copresent components of SAME actual physical stock; no extra fresh doses',S.GENERIC,((st,R.TEMPLATE),),tuple(xs),changes_molecule=False);return tuple((x,row[3])for x,row in zip(xs,classes))

def qc(b,key):
    g=b.g;q=g.product(key+'_qc','Actual TapeStation HSD1000 analytical allocation; amountunassigned',K.QC,state=b.x.state);r=g.product(key+'_stock','Stock remaining after actual QC allocation',K.MOLECULAR,state=b.x.state);g.react(key,'Actual library size/concentration QC allocation',S.SPLIT,((b.x,R.TEMPLATE),),(q,r));g.mark_terminal(Terminal(q.id,Disposition.QC,'Analytical QC allocation'));b.x=r

def prepare_loaded(b):
    g=b.g;dups=[]
    for name in ('A','B'):
        rev=g.input('me_'+name.lower()+'_rev','Actual200ul200uM Tn5MErev /5Phos/ order',K.OLIGO,state=adapter('rev'));long=g.input('me_'+name.lower()+'_long','Actual200ul200uM Tn5ME-'+name,K.OLIGO,state=adapter(name));d=g.product('me_'+name.lower()+'_duplex','Actual400ul preannealed100uM duplex inventory',K.MOLECULAR,state=duplex(name),chemical_state={'whole_long':ME[name],'whole_rev':ME['rev'],'rev_5prime':'phosphate','whole_occupied_transposome':'unassembled'})
        g.react('me_'+name.lower()+'_anneal','Ref24 explicit MEDS oligo annealing in10mMTris8/50mMNaCl/1mMEDTA',S.HYBRIDIZATION,((rev,R.TEMPLATE),(long,R.STRUCTURAL),b.cond('me_'+name.lower()+'_buffer','Source annealing buffer; thermal programme unassigned')),(d,));dups.append(allocate(g,'me_'+name.lower()+'_take',d,1,'Actual8ul100uM duplex allocation','Untransferred annealed duplex, nominal392ul')[0])
    prot=g.input('pa_tn5','Actual100ul purified FLAG-removed pA-Tn5 fusionprotein from explicitly citedref24; upstreamexpression/purification outside selected component scope',K.CATALYST)
    loaded=g.product('loaded_transposome','Actual116ul transposome loading preparation; complete occupancy/end-complex stoichiometry unassembled',K.MOLECULAR,chemical_state={'known_adapters':ME,'rev_5prime':'phosphate','protein':'FLAG-removed pA-Tn5','occupied_molecular_geometry':'unassembled'})
    g.react('load_transposome','Ref24 actual8ul ME-A/rev +8ul ME-B/rev +100ul pA-Tn5,1hRT rotator/store-20C',S.MAGIC,tuple((x,R.TEMPLATE)for x in dups)+((prot,R.CATALYST),),(loaded,),reason='Specific loadedcomponent inheritance explicitly established byChem-mapref24; both duplex components declared, occupiedcomplex/stoichiometry unassembled. No G4 cellular assay/whole library recipe inherited.')
    return allocate(g,'loaded_take',loaded,1,'Actual5ul pA-Tn5 transposome allocation forfiveChem-map samples; main specifies protein2uM','Untransferred loadedtransposome stock; historical concentration-adjustment interface unassembled')[0]

def protocol_graph():
    b=B('Chem-map JQ1-biotin recruitment: five K562 technical samples',AUTHORITY,'ActualK562 sourcecell suspension forfive100ul samples at1500cells/ul; chosen JQ1 sodium-buffer route');g=b.g
    b.op('fix', 'Fix cells in 0.1% formaldehyde in PBS for 2 minutes at room temperature',
         S.CROSS_LINKING,
         (b.cond('formaldehyde', '0.1% formaldehyde in PBS'),),
         product='Fixed cell suspension with residual fixative and unresolved cross-link occupancy')
    b.op('quench', 'Quench fixation with glycine at 75 mM final', S.QUENCHING,
         (b.cond('glycine', 'Added glycine, 75 mM final'),),
         product='Quenched suspension with fixed cells retained for centrifugation')
    b.clean('cells_wash','600g4min; washbuffer20mMHEPES7.5/150mMNaCl/.5mMspermidine/PIC')
    cells=allocate(g,'cell_allocations',b.x,5,'Actual100ul fixedcell sample','Untransferred sourcecell suspension; amountunassigned')
    # Prepared primary complex is a real source batch, with actual BSA-containing buffer.
    probe=g.input('jq1_biotin','Actual20ul10uM JQ1-btn small-molecule probe in antibodybuffer; NOT nucleotide',K.MOLECULAR);ab=g.input('antibiotin','Actual16.7ul~10uM D5A7rabbit anti-biotin5597',K.MOLECULAR)
    primary_bound = g.product('primary_bound', 'Probe and anti-biotin binding mixture',
                              K.MOLECULAR)
    g.react('primary_assemble', 'Incubate the JQ1-biotin probe with anti-biotin antibody on ice',
            S.BINDING, ((probe, R.TEMPLATE), (ab, R.STRUCTURAL),
                        b.cond('primary_buffer', '200 µL antibody buffer, 1 h on ice')),
            (primary_bound,))
    primary = g.product('primary_complex', 'Diluted five-sample probe–antibody preparation; '
                        'binding occupancy unassigned', K.MOLECULAR)
    g.react('primary_dilute', 'Dilute the incubated probe–antibody preparation',
            S.GENERIC, ((primary_bound, R.TEMPLATE),
                        b.cond('primary_dilution_buffer', '300 µL additional antibody buffer')),
            (primary,), changes_molecule=False)
    primaryparts=allocate(g,'primary_allocations',primary,5,'Actual100ul probe-primarycomplex sample allocation','Untransferred preparedprimarycomplex; nominal36.7ul if source additive volumes exhaustive')
    loaded=prepare_loaded(b)
    incubated = g.product('secondary_incubated', 'Incubated secondary-antibody and transposome mixture; occupancy unassigned', K.MOLECULAR)
    g.react('secondary_assemble', 'Preincubate secondary antibody with the loaded transposome',
            S.BINDING, ((loaded, R.TEMPLATE),
                        b.stock('secondary_ab', 'Secondary antibody ABIN101961, 2.5 µL', K.MOLECULAR, R.STRUCTURAL),
                        b.cond('secondary_buffers', '200 µL Dig-300 buffer; ice for 1 h')),
            (incubated,))
    second = g.product('secondary_complex', 'Diluted secondary antibody–transposome preparation; occupancy unassigned',
                       K.MOLECULAR, chemical_state={'known_adapter_orders': ME, 'rev_5prime': 'phosphate',
                                                   'components': 'Both source adapter duplex classes'})
    g.react('secondary_dilute', 'Add antibody buffer to the incubated secondary complex',
            S.GENERIC, ((incubated, R.TEMPLATE),
                        b.cond('secondary_dilution_buffer', '300 µL additional antibody buffer')),
            (second,), changes_molecule=False)
    g.declare_reviewed_scope(('secondary_dilute', 'secondary_dilution_buffer'), g.authority)
    seconds=allocate(g,'secondary_allocations',second,5,'Actual100ul secondaryAb-transposome aliquot','Untransferred preparedsecondarycomplex; nominal7.5ul if additivevolumes exhaustive')
    bead = g.input('con_a', '50 µL ConA bead stock for five JQ1 samples', K.MOLECULAR)
    washed_pellet = g.product('con_a_pellet', 'ConA beads retained after washing', K.MOLECULAR)
    wash = g.product('con_a_waste', 'Separated ConA wash fractions', K.WASTE)
    g.react('bead_prepare', 'Wash ConA beads twice with binding buffer', S.CLEANUP,
            ((bead, R.TEMPLATE), b.cond('bead_buffer', '1 mL per wash: 20 mM HEPES pH 7.5, '
                                       '10 mM KCl, 1 mM CaCl₂ and 1 mM MnCl₂')),
            (washed_pellet, wash))
    g.discard(wash, 'Removed washes; bead recovery unassigned')
    washed = g.product('con_a_washed', 'Resuspended ConA beads ready for aliquoting', K.MOLECULAR)
    g.react('bead_resuspend', 'Resuspend washed beads in binding buffer', S.GENERIC,
            ((washed_pellet, R.TEMPLATE), b.cond('bead_resuspension_buffer', '75 µL binding buffer')),
            (washed,), changes_molecule=False)
    beads=allocate(g,'bead_allocations',washed,5,'Actual10ul prewashedConA allocation','Untransferred washedConAstock; nominal25ul')
    shares=[]
    for i,cell in enumerate(cells):
        k='t'+str(i+1);b.x=cell
        b.op(k+'_con_a', 'Bind 100 µL cells to 10 µL ConA beads at 25 °C for 10 minutes, 600 rpm',
             S.BINDING, ((beads[i], R.STRUCTURAL),),
             product='Bead-bound cells with unbound material still present before the wash')
        b.clean(k+'_cell_wash','Twowashbuffer washes; retainbead-boundcells')
        b.op(k+'_probe_bind', 'Incubate with 100 µL JQ1–biotin–primary antibody complex overnight at 4 °C, 600 rpm',
             S.BINDING, ((primaryparts[i], R.STRUCTURAL),),
             product='Bead-bound cells with the probe–antibody complex recruited through JQ1; individual occupancy unresolved')
        b.clean(k+'_digwash','Three500ulDigwash washes,.05%digitonin')
        b.op(k+'_secondary_bind', 'Recruit loaded pA–Tn5 with 100 µL secondary complex at 25 °C for 1 hour, 600 rpm',
             S.BINDING, ((seconds[i], R.STRUCTURAL),),
             product='Cell-associated secondary-antibody–transposome preparation with unbound complex still present before the wash')
        b.clean(k+'_dig300','Three500ulDig300 washes')
        tissue = g.product(k + '_targeted_cells', 'Washed targeted cell preparation', K.MOLECULAR)
        tn5 = g.product(k + '_retained_tn5', 'pA–Tn5 retained from the secondary complex',
                        K.CATALYST)
        adapters = g.product(k + '_retained_adapters', 'Loaded DNA adapter components of the '
                             'retained transposomes', K.ADAPTER)
        g.react(k + '_tagment_inventory', 'Identify the transposome components carried through washing',
                S.GENERIC, ((b.x, R.TEMPLATE),), (tissue, tn5, adapters), changes_molecule=False)
        b.x = tissue
        core = Segment('Unassigned genomic interior', 'XXXX', placeholder=True, inferred=True)
        end_a = role('Unassigned tagmented end A', inferred=True)
        end_b = role('Unassigned tagmented end B', inferred=True)
        tagged_view = Scene.duplex(
            [end_a, core, end_b], on=core.name, unpaired=(end_a.name+"'", end_b.name+"'"),
            label='INFERRED — tagmented fragment with paired genomic interior',
        )
        b.op(k + '_tagment', 'Activate the retained transposomes to tagment chromatin',
             S.TAGMENTATION, ((tn5, R.CATALYST), (adapters, R.STRUCTURAL),
                              b.cond(k + '_mg', '300 µL Dig-300 with 10 mM MgCl₂, '
                                     '37 °C for 1 h at 600 rpm')),
             product='Tagmented chromatin and residual material; native junctions unassigned',
             state=tagged_view)
        b.clean(k+'_taps','Two500ulTAPS/.2mMEDTA washes')
        pk=components(g,k+'_extraction','Actual150ul extractionbuffer .5mg/mlProteinaseK/.5%SDS/10mMTris8',(('pk','ProteinaseK ofsame150ul extractionbuffer',K.CATALYST,R.CATALYST),('other','ActualSDS/Tris components ofsamebuffer',K.MOLECULAR,R.STRUCTURAL)))
        b.op(k+'_extract','55C1h800rpm extraction',S.DEPROTEINIZATION,pk,state=b.x.state)
        b.clean(k+'_pci','Actual150ulPCI/phase-lock16000g3min; RETAINtopaqueous layer')
        b.clean(k+'_chloroform','Actual150ulchloroform/invert10x/spin; RETAINtopaqueous layer')
        precipitation=b.cond(k+'_precip_supply','6 µl 5 M NaCl and 375 µl cold ethanol, −20 °C overnight')
        b.op(k+'_precipitate','Incubate the salt/ethanol mixture for DNA precipitation',
             S.THERMAL_TREATMENT,(precipitation,),
             product='DNA precipitation mixture before centrifugation; recovery and carryover unassigned',
             state=b.x.state)
        b.clean(k+'_pellet','Centrifuge at 21,130g, 4 °C for 30 min. Retain the DNA pellet and discard the supernatant')
        b.clean(k+'_pellet_rinse','Rinse in 1 ml cold 100% ethanol and centrifuge at 21,130g, 4 °C for 2 min. Remove the wash and air dry')
        rn=components(g,k+'_resuspension','Actual25ul ElutionBuffer1 allocation:Tris8/1mMEDTA/1:400RNaseA',(('rnase','RNaseA component ofsame25ulbuffer',K.CATALYST,R.CATALYST),('buffer','Same25ulTris/EDTA/water inventory',K.MOLECULAR,R.STRUCTURAL)))
        b.op(k+'_rnase','25ulresuspension,37C10min800rpm',S.DIGESTION,rn,state=b.x.state)
        b.split(k+'_pcr_template','Actual21ulof25ulextractedDNA','Actual21ulPCRtemplate','Untransferred4ulextractedDNA')
        q5=components(g,k+'_q5','Actual25ul NEBNextUltraIIQ5 2xmastermixM0544',(('pol','Q5DNApolymerase ofsame25ulmastermix',K.CATALYST,R.CATALYST),('nt','Nucleotide components ofsame25ulmastermix',K.MOLECULAR,R.STRUCTURAL),('buffer','Buffercomponents ofsame25ulmastermix',K.CONDITION,R.CONDITION)))
        ps=[]
        for end in ('1','2'):
            sc=indexed_primer_scene(end);ps.append(b.stock(k+'_ad'+end,'Actual2ul10uMv2Ad'+end+'.x source-defined family; selected8ntmember unassigned',K.OLIGO,R.STRUCTURAL,state=sc))
        program = b.cond(k+'_pcr_program',
                         'Source PCR program: 72 °C for 5 min, then 98 °C for 30 s; '
                         '10 cycles at 98/63 °C, then 72 °C for 1 min')
        b.op(k+'_pcr','INFERRED — representative product of the v2 Ad1/Ad2 library PCR',
             S.PCR,q5+tuple(ps)+(program,), state=indexed_library_scene(b.x.state.strands['top'].segs[1]),
             geometry=PCRGeometry.unavailable(
                 b.x.state, reason='The actual PCR receives an extracted tagmented DNA aliquot. '
                                   'The A/B filled duplex in the comparison is conditional.'))
        b.clean(k+'_pcr_clean','65ul1.3xAMPure10min/two80%EtOH/elute25ul10mMTris5min')
        qc(b,k+'_qc');b.split(k+'_pool_select','Balanced selectedlibrary contribution','Actual balancedpool contribution','Untransferred QCedlibrary stock');shares.append(b.x)
    pooled_state = Scene()
    for sample, share in enumerate(shares, start=1):
        top = share.state.strands['top'].segs
        bottom = share.state.strands['bottom'].segs
        strand = pooled_state.strand(f'PCR tube {sample}', top,
                                     label=f'PCR tube {sample} contribution; index members unassigned')
        pooled_state.anneal(f'PCR tube {sample} complement', bottom, to=strand,
                            pair=(top[0].name + "'", top[0].name))
    pool = g.product('balanced_pool', 'Balanced five-library sample pool', K.MOLECULAR,
                     state=pooled_state, inferred=True)
    g.react('balanced_pool_step', 'Pool the five selected sample-library contributions', S.POOL,
            tuple((share, R.TEMPLATE) for share in shares), (pool,), changes_molecule=False)
    b.x = pool
    # Explicit first supernatant and second bead-bound physical fates.
    y=g.product('first_supernatant','Actual RETAINED0.4xsupernatant',K.MOLECULAR,state=b.x.state);w=g.product('first_beads','Actual excludedfirstbead-boundfraction',K.WASTE);g.react('first_size','0.4xAMPure15minRT; RETAINsupernatant',S.CLEANUP,((b.x,R.TEMPLATE),b.stock('first_ampure','Actual0.4xAMPure allocation',K.SELECTION,R.SELECTION)),(y,w));g.discard(w,'Actualfirstbeadboundfraction excluded');b.x=y
    b.clean('second_size','Add1.3xAMPuretosupernatant15min,RETAINbeads/two80%EtOH/elute40ul10mMTris; ratio-referencevolumeconvention unassigned')
    b.split('pool_load','Selected pooledlibrary loading allocation','Actual finalpooledloadingaliquot','Untransferred40ul pooledlibrarystock afterselectedloadingallocation')
    lib = g.product('library', 'Selected JQ1 Chem-map pooled loading aliquot', K.LIBRARY, state=b.x.state)
    g.react('load', 'Load the NextSeq 500 High Output paired-end run',
            S.GENERIC, ((b.x, R.TEMPLATE),), (lib,), changes_molecule=False)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 36, 'Read 2': 36},
        read_uses={'Read 1': 'Trim low-quality bases before alignment',
                   'Read 2': 'Trim low-quality bases before alignment'},
        limitation='The published library sequencing Methods specify paired 36-base reads. '
                   'Index acquisition, exact index assignments and primer landing sites remain open.',
    ))
    g.add_source_item(SourceItem('ref40_indexed_primers',
        'Chem-map published Methods cites Buenrostro2015(ref40), published Nature Table1 original MOESM36 XLSX.',
        'v2Ad1/v2Ad2 constant bodies and8ntorderedindex windows verified; actualChem-map.x member assignments/read-index masks remain unassembled. Ad2 row names can use the reverse complement of the ordered index; no names are substituted for molecular bases.'))
    g.cover_source_item(SourceCoverage('ref40_indexed_primers','modelled','t1_pcr'))
    declare_page_scope(g)
    g.add_source_item(SourceItem('scope',AUTHORITY,'Source-qualified partial molecular graph. Only source-qualifiedloadedtransposomecomponent inherited, no G4buffer/antibody/cell/10xrecipe.'))
    g.add_source_item(SourceItem('volume_scope','Primaryrecipe536.7ul summedingredients plusstated0.4uM; secondaryrecipe507.5ul; bothforfive100ul samples.','Actual sourcequantities retained, nominalexcessesnotroundedaway; volumeadditivity/nominalconcentration applicabilityunassigned.'))
    g.cover_source_item(SourceCoverage('scope','modelled','source'))
    g.cover_source_item(SourceCoverage('volume_scope','modelled','primary_assemble'))
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Typed publication gate',g.publication_problems(),[])
    c('Canonical component reuse matches independent whole source-order fixture',ME,SOURCE_ME)
    for name in ('A','B'):
        sc=duplex(name);c('Whole '+name+' transferstrand retained',''.join(x.top for x in sc.strands[name].segs),ME[name]);c('Complementary19bp core '+name,revcomp(ME['rev']),ME[name][-19:]);c('Duplex aliquot retains molecular state '+name,g.materials['me_'+name.lower()+'_take_0'].state is g.materials['me_'+name.lower()+'_duplex'].state,True)
    c('Known phosphorylation survives selected load',g.materials['loaded_take_0'].chemical_state['rev_5prime'],'phosphate')
    c('Conditional A/B primer feet orient inward',
      [(hit.strand, hit.free5) for hit in (indexing_geometry().forward_hit, indexing_geometry().reverse_hit)],
      [('bottom', len(P5)+8), ('top', len(P7)+8)])
    c('Five actual PCR categories',len([s for s in g.steps.values()if s.kind==S.PCR]),5)
    c('Five allocated samples use each actual batch once',len(g.steps['primary_allocations'].outputs),6)
    c('Balanced pool uses selected fractions',[x.material for x in g.steps['balanced_pool_step'].inputs],['t'+str(i)+'_pool_select_selected'for i in range(1,6)])
    c('First size fraction keeps supernatant',g.steps['second_size'].inputs[0].material,'first_supernatant')
    c('Whole final sequencingpool not implicitly loaded',g.steps['load'].inputs[0].material,'pool_load_selected')
    c('Actual PE36',g.sequencing['library'].read_lengths,{'Read 1': 36, 'Read 2': 36})
    for i in range(1,6):
        k='t'+str(i);c('PCR uses21ulselectedDNA '+k,g.steps[k+'_pcr'].inputs[0].material,k+'_pcr_template_selected');c('Q5catalyst from samephysicalstock '+k,g.producer_of(k+'_q5_pol').id,k+'_q5_parts');c('ProteinaseK from same150ulextractionbuffer '+k,g.producer_of(k+'_extraction_pk').id,k+'_extraction_parts')
    root=sources_root()/Path(__file__).resolve().parents[1].name;p=root/'s41598-021-02943-3_supp_41598_2021_2943_MOESM1_ESM.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1038/s41598-021-02943-3')):
        t=''.join(p.read_text().split())
        for name,s in ME.items():c('Whole actual ref24 source ordering '+name,s in t,True)
        c('Original explicit phosphorylation','[phos]'+ME['rev']in t,True)
    p=root/'s41587-022-01636-0_PMC10497411.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1038/s41587-022-01636-0')):
        t=p.read_text();c('Source explicit component delegation','pA–Tn5 assembled with DNA adapters were prepared as described in ref. 24' in t,True);c('Actual recipe Q5 master identity','NEBNext Ultra II Q5 2x PCR master mix' in t,True)
    import zipfile,xml.etree.ElementTree as E
    name='nature14590_41586_2015_BFnature14590_MOESM36_ESM.xlsx'
    p=root/name
    if not p.exists():p=sources_root()/'doi_10.1038+nature14590'/name
    if have(c,Source(p,REF40_URL)):
        manifest=p.parent/'MANIFEST.tsv'
        identity=manifest.is_file()and any(row.split('\t')[:2]==[p.name,REF40_URL]for row in manifest.read_text().splitlines())
        c('Ref40 cached file belongs to the exact published source URL',identity,True)
        if identity:
            with zipfile.ZipFile(p)as z:
                ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
                ss=[''.join(x.itertext())for x in E.fromstring(z.read('xl/sharedStrings.xml')).findall('s:si',ns)]
                original={}
                for row in E.fromstring(z.read('xl/worksheets/sheet1.xml')).findall('.//s:row',ns):
                    cells={}
                    for cell in row.findall('s:c',ns):
                        v=cell.find('s:v',ns)
                        if v is not None and cell.get('t')=='s':cells[cell.get('r')[0]]=ss[int(v.text)]
                    if cells.get('A','').startswith(('v2_Ad1.','v2_Ad2.')):original[cells['A']]=cells['B']
            for name,end,index in (('v2_Ad1.1_TAGATCGC','1','TAGATCGC'),('v2_Ad2.1_TAAGGCGA','2','TCGCCTTA')):
                c('Original example row name and ordered index '+name,original[name],''.join(x.top for x in indexed_primer_scene(end,index).strands['v2Ad'+end].segs))
            for end,prefix in (('1',P5),('2',P7)):
                members=[seq for name,seq in original.items()if name.startswith('v2_Ad'+end+'.')]
                c('Original Table1 contains indexed v2Ad'+end+' members',bool(members),True)
                c('All original Table1 v2Ad'+end+' whole orders match declared body/window',
                  all(seq==''.join(x.top for x in indexed_primer_scene(end,seq[len(prefix):len(prefix)+8]).strands['v2Ad'+end].segs)for seq in members),True)
    c.report()

# Curator-authored source inventory. The five values below are the source's
# five-sample preparation, not a traversal of whatever the graph contains.
def declare_page_scope(g):
    g.declare_reviewed_scope((
        'source','formaldehyde','fix','glycine','quench','cells_wash_condition',
        'cells_wash','cell_allocations','jq1_biotin','antibiotin','primary_buffer',
        'primary_assemble','primary_dilution_buffer','primary_dilute','primary_allocations','me_a_rev','me_a_long','me_a_buffer',
        'me_a_anneal','me_a_take','me_b_rev','me_b_long','me_b_buffer','me_b_anneal',
        'me_b_take','pa_tn5','load_transposome','loaded_take','secondary_ab',
        'secondary_buffers','secondary_assemble','secondary_allocations',
        'con_a','bead_buffer','bead_prepare','bead_resuspension_buffer','bead_resuspend','bead_allocations','balanced_pool_step',
        'first_ampure','first_size','second_size_condition','second_size',
        'pool_load','load','library',
    ),AUTHORITY)
    sample_targets=(
        'con_a','cell_wash_condition','cell_wash','probe_bind','digwash_condition',
        'digwash','secondary_bind','dig300_condition','dig300','tagment_inventory','mg','tagment',
        'taps_condition','taps','extraction_stock','extraction_parts','extract',
        'pci_condition','pci','chloroform_condition','chloroform','precip_supply',
        'precipitate','pellet_condition','pellet','pellet_rinse_condition','pellet_rinse','resuspension_stock',
        'resuspension_parts','rnase','pcr_template','q5_stock','q5_parts',
        'ad1','ad2','pcr_program','pcr','pcr_clean_condition','pcr_clean','qc','pool_select',
    )
    for sample in (1,2,3,4,5):
        g.declare_reviewed_scope(tuple(f't{sample}_{target}'for target in sample_targets),
                                'Published Chem-map Methods131–159: each of five actual technical samples; '+AUTHORITY)

PAGE_FILE = 'chem-map.html'

def molecular_walkthrough(graph):
    tagged = graph.materials['t1_tagment_product']
    workflow = Workflow(MolecularState(tagged.label, tuple(tagged.state.rows())), track_graph=False)
    for action, key, note in (
        ('Recover tagged DNA from one sample', 't1_pcr_template_selected',
         'Each of the five samples contributes its own DNA to indexing.'),
        ('INFERRED — attach the indexed boundaries by PCR', 't1_pcr_product',
         'The fixed v2Ad1 and v2Ad2 regions come from the cited primer families. Study index members remain unassigned.'),
    ):
        material = graph.materials[key]
        workflow.react(action, material.state.rows(), name=material.label, note=note)
    loaded = graph.materials['library'].state
    top = loaded.strands['PCR tube 1']
    bottom = loaded.strands['PCR tube 1 complement']
    selected = Scene()
    selected.strand('top', top.segs, label='Representative contribution to the sequenced pool')
    selected.anneal('bottom', bottom.segs, to='top',
                    pair=(bottom.segs[-1].name, top.segs[0].name),
                    label='Complementary strand')
    workflow.react('Retain the selected fraction of the indexed pool', selected.rows(),
                   note='Five cleaned libraries contribute to the pool. The first size '
                        'selection retains the supernatant, and the second retains '
                        'the bead-bound fraction used for sequencing.')
    return workflow


def render_page():
    import seqprimers as sp
    from page import head, info, caveat
    from chemdraw import panel
    from protocol_views import assemble_page, WorkflowSection, PlanLimitationSection

    g = protocol_graph()
    plan = g.sequencing['library']
    parts = [
        head('Chem-map — small-molecule recruitment and DNA library preparation'),
        '<div class="wrap" data-protocol-complete="true"><h1>Chem-map</h1>',
        '<p>Paired reads map genomic fragments tagged near JQ1-associated chromatin '
        'in the selected K562 experiment.</p>',
        info('Defining source: <a href="https://doi.org/10.1038/s41587-022-01636-0">Yu et al., Nature Biotechnology (2023)</a>. '
             'The loaded-adapter component comes from the directly cited '
             '<a href="https://doi.org/10.1038/s41598-021-02943-3">Hui et al. Supplementary Information</a>.'),
        '<section id="sequencing-readout"><h2>Sequencing readout</h2>'
        '<p>The NextSeq 500 High Output run acquired two 36-base genomic mates.</p>',
        sp.read_spec_table(
            [sp.ReadContent(role, str(plan.read_lengths[role]), 'Genomic DNA from the size-selected pool',
                          plan.read_uses[role]) for role in plan.acquired_roles],
            'The fixed v2Ad1 and v2Ad2 families each carry an eight-base physical index window. '
            'Selected index members, index acquisition and exact read entry remain unassigned.',
        ),
        panel(g.materials['t1_pcr_product'].state.rows(), cls='long',
              caption='INFERRED — the representative A/B fragment is bounded by the '
                      'source-supported library primer regions. The mates sample opposite '
                      'ends of genomic DNA. Native read contacts and individual sample '
                      'index members remain open.'),
        PlanLimitationSection('library'),
        caveat('INFERRED — local transfer and indexing classes use source-supported fixed ends. '
               'Occupied transposome/genome junctions and complete end-repair products remain open.'),
        '</section>', '<h2>Retained molecular route</h2>',
        workflow_panel(molecular_walkthrough(g)),
        '<details><summary>Independent ME adapter preparations and transposome loading</summary>',
        '<p>The cited source prepares ME-A and ME-B duplexes independently with phosphorylated MErev. '
        'The diagrams show known strands and computed 19-base-pair cores. Occupied pA–Tn5 complexes remain unresolved.</p>',
        *(panel(duplex(name).rows(), caption='Computed ME-'+name+'/MErev duplex from the source orders')
          for name in ('A','B')),
        '</details>',
        '<details><summary>Index-primer orders and conditional primer contacts</summary>',
        '<p>Chem-map directly cites <a href="https://doi.org/10.1038/nature14590">Buenrostro et al. (2015), Supplementary Table 1</a>. '
        'The two eight-base windows mark fixed, unassigned study indices.</p>',
        *(panel(indexed_primer_scene(end).rows(), caption='Verified ref40 v2Ad'+end+'.x family')
          for end in ('1','2')),
        panel(indexing_geometry().rows(), caption='INFERRED — fixed primer sites on one filled A/B duplex class'),
        '<p>Ref40 names v2_Ad1.1_TAGATCGC and orders TAGATCGC in its index window. '
        'It names v2_Ad2.1_TAAGGCGA and orders the reverse complement TCGCCTTA. '
        'These are family examples with unassigned applicability to the Chem-map samples.</p>',
        '</details>',
        '<details><summary>Full preparation, stock accounting and material outcomes</summary>',
        '<p>The primary and secondary precomplex recipes sum to 536.7 µl and 507.5 µl, respectively. '
        'The source also gives a nominal 0.4 µM primary-probe concentration. '
        'The volume-additivity and concentration conventions remain unassigned.</p>',
        WorkflowSection('Complete preparation and material fates'), '</details>',
        '<p><a href="01_chem-map.html">Research note and source boundaries</a></p></div>',
    ]
    return assemble_page(g, parts)


if __name__ == '__main__':
    selftest()
