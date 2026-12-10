"""Published LISH Plus-slide branch; source RNA2 reporter and opaque amplification."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, revcomp, workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_graph import AnnotationSlot,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,DetailView,SourceItem,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry,PCRPrimer
from protocol_views import render_annotations
from illumina import P5,P7,TRUSEQ_READ2,INDEX1_PRIMER
from seqprimers import custom, diagram, read_spec, read_spec_table
OF='AGATCGGAAGAGCACAC'
OR='GGAGCTGTCGTTCACTC'
LEFT_TARGET_DNA='TAGAACCAGTTCTCATCG'
LEFT_ORDERING=OR+LEFT_TARGET_DNA+'rUrA'
RIGHT_TARGET='GGGAGCAAGCTCTTTGTGCT'
RIGHT_ORDERING='/5Phos/'+RIGHT_TARGET+OF
CUSTOM_R1='ACACTCTTTCCGATCTGGAGCTGTCGTTCACTC'
CUSTOM_I5='GAGTGAACGACAGCTCCAGATCGGAAAGAGTGT'
I7_SP=INDEX1_PRIMER
P5_ORDERING=P5+'B'*8+CUSTOM_R1
P7_ORDERING=P7+'B'*8+TRUSEQ_READ2
AUTHORITY='PublishedPMC5737328Methods76–112; publishedSI AdditionalFig4p6/TableS1p7 hRPS19_2 andTableS3p11.'

def left_scene():
    s=Scene();s.strand('diribo',[Segment('OR handle',OR),Segment('diribo target DNA',LEFT_TARGET_DNA),Segment('terminal RNA2','UA')],mod3='OH; terminal two residues RNA, not DNA');return s

def right_scene():
    s=Scene();s.strand('phospho',[Segment('phospho target DNA',RIGHT_TARGET),Segment('OF same-sense tail',OF)],mod5='P',mod3='OH');return s

def source_primer(seq):
    s=Scene()
    if 'B'*8 in seq:
        prefix,suffix=seq.split('B'*8);which='i5'if seq==P5_ORDERING else'i7'
        segs=[Segment('source 5prime tail',prefix),Segment('source index window','N'*8,placeholder=True,feature=feature('lish.'+which,'sample_index','unknown',group='lish.sample'),note='Source B8 means index nucleotides; actual study value unassigned, not IUPAC B'),Segment('source annealing tail',suffix)]
    else:segs=[Segment('source whole primer',seq)]
    s.strand('primer',segs);return s

def index_reference_geometry():
    """Conditional DNA copy of the ligated reporter for the indexing reaction."""
    reference = Construct([
        Segment('copied OR handle', OR, inferred=True),
        Segment('copied left target arm', LEFT_TARGET_DNA + 'TA', inferred=True),
        Segment('copied right target arm', RIGHT_TARGET, inferred=True),
        Segment('copied OF handle', OF, inferred=True),
    ], name='Conditional DNA copy of the selected reporter')
    return PCRGeometry.exact(
        reference,
        PCRPrimer('Dual_P5_BC 3′ contact', CUSTOM_R1, len(OR)),
        PCRPrimer('Full_RP_BC 3′ contact', TRUSEQ_READ2, len(OF)),
        statement='The published indexing primers face inward on a full DNA copy of the '
                  'selected reporter. The original OF preamplification discrepancy leaves '
                  'the actual indexing input unresolved.',
    )


def indexed_reporter(reference):
    """Conditional amplicon of the two Table S3 primers on a full DNA reporter copy."""
    _, left_arm, right_arm, _ = reference.template.segments
    forward = source_primer(P5_ORDERING).strands['primer'].segs
    reverse = source_primer(P7_ORDERING).strands['primer'].segs
    scene = Scene.duplex(
        [*forward, left_arm, right_arm, *complement_segments(reverse)],
        label='INFERRED — indexed hRPS19_2 DNA reporter',
    )
    scene.note('top', 'This selected class requires a complete DNA reporter copy before indexing. '
                      'The founding preamplification contact remains open.')
    return scene


def unknown_scene():
    s=Scene();s.strand('unassembled',[Segment('whole source products','[unassembled source products]',placeholder=True)]);return s

def reporter_class():
    # Expected sealed subclass, not the complete ligation mixture or a DNA sequence.
    return dict(source_orderings=(LEFT_ORDERING,RIGHT_ORDERING),five_prime_to_three_prime_parts=(OR,LEFT_TARGET_DNA,'rUrA',RIGHT_TARGET,OF),junction='left terminal RNA-A 3OH to right DNA-G 5P',internal_RNA_residues=2,ends=('unassigned left5prime','right3OH'),scope='Source intended hRPS19_2 ligated class; unreacted/off-target probes remain until actual separation')

def reporter_on_rna(*, sealed: bool) -> Scene:
    """Track only the intended hRPS19_2 nick from Fig. 1 and Table S1."""
    left = list(left_scene().strands["diribo"].segs)
    right = list(right_scene().strands["phospho"].segs)
    left_arm = "".join(part.top for part in left[1:])
    right_arm = right[0].top
    scene = Scene()
    scene.strand("rna", [
        Segment("phospho-probe binding site", revcomp(right_arm).replace("T", "U"), inferred=True),
        Segment("diribo-probe binding site", revcomp(left_arm).replace("T", "U"), inferred=True),
    ], label="reconstructed hRPS19_2 target RNA interval", rev=True)
    if sealed:
        scene.anneal("reporter", left + right, to="rna",
                     pair=(left[1].name, "diribo-probe binding site"),
                     label="sealed reporter with two internal RNA residues", above=True,
                     mod3="OH", unpaired=(left[0].name, right[1].name))
        scene.junction("reporter", left[-1].name, right[0].name, "Rnl2 joins RNA-A to DNA-G")
    else:
        scene.anneal("diribo", left, to="rna",
                     pair=(left[1].name, "diribo-probe binding site"),
                     label="3′-diribo probe", mod3="OH", above=True,
                     unpaired=(left[0].name,))
        scene.anneal("phospho", right, to="rna",
                     pair=(right[0].name, "phospho-probe binding site"),
                     label="5′-phospho probe", mod5="P", mod3="OH", above=True,
                     unpaired=(right[1].name,))
        scene.footer("RNA-A 3′OH abuts DNA-G 5′P at the nick", "diribo", left[-1].name)
    scene.rows()
    return scene


def released_reporter():
    left = list(left_scene().strands["diribo"].segs)
    right = list(right_scene().strands["phospho"].segs)
    scene = Scene()
    scene.strand("reporter", left + right,
                 label="INFERRED — intended released hRPS19_2 reporter", mod3="OH")
    scene.junction("reporter", left[-1].name, right[0].name, "Rnl2 joins RNA-A to DNA-G")
    scene.note("reporter", "Selected released class; RNA fragments and other products are omitted.")
    return scene


def protocol_graph():
    g=ProtocolGraph('LISH published Plus-slide Illumina branch',authority=AUTHORITY,representation='published_instance')
    x=g.input('tissue','Source human FFPE tonsil section in the Illumina reporter analysis; native RNA population unassigned',K.BIOLOGICAL,primary=True)
    def inp(k,label,kind=K.CONDITION,role=R.CONDITION,**kw):return(g.input(k,label,kind,**kw),role)
    def op(k,label,kind,inputs=(),product='Source mixture with incomplete/off-target/unreacted classes; occupancy/yield/carryover unassigned',state=None,**kw):
        nonlocal x
        y=g.product(k+'_product',product,K.MOLECULAR,state=state)
        if kind==S.GENERIC:kw['changes_molecule']=False
        g.react(k,label,kind,((x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);x=y
    def wash(k,label,inputs=(),*,state=None):
        nonlocal x
        y=g.product(k+'_kept','Source retained physical fraction, not assumed pure desired molecules',K.MOLECULAR,state=state);w=g.product(k+'_waste','Actual removed wash/workup fraction',K.WASTE)
        g.react(k,label,S.CLEANUP,((x,R.TEMPLATE),inp(k+'_buffer',label))+tuple(inputs),(y,w));g.discard(w,'Physical separation only; exact free/retained classes and recovery unassigned');x=y
    def split(k,label,selected,remainder,*,state=None):
        nonlocal x
        y=g.product(k+'_selected',selected,K.MOLECULAR,state=state);r=g.product(k+'_remainder',remainder,K.MOLECULAR)
        g.react(k,label,S.SPLIT,((x,R.TEMPLATE),),(y,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder));x=y
    def pcr(k,label,forward,reverse,reason,*,state=None):
        bulk=g.input(k+'_stock','Actual prepared sourceHerculase-II PCR stock; internal quantities unassembled',K.MOLECULAR)
        enzyme=g.product(k+'_enzyme','Herculase-II catalyst from same stock',K.CATALYST);nts=g.product(k+'_nt','Nucleotide component of same stock; identities/doses unassembled',K.MOLECULAR)
        f=g.product(k+'_f','Source '+forward,K.OLIGO,state=source_primer(forward),chemical_state={'source_ordering':forward});r=g.product(k+'_r','Source '+reverse,K.OLIGO,state=source_primer(reverse),chemical_state={'source_ordering':reverse})
        buf=g.product(k+'_buffer','Condition component of same PCR stock',K.CONDITION)
        g.react(k+'_components','Same source prepared stock components; no duplicate independent additions',S.GENERIC,((bulk,R.TEMPLATE),),(enzyme,nts,f,r,buf),changes_molecule=False)
        op(k,label,S.PCR,((enzyme,R.CATALYST),(nts,R.NUCLEOTIDES),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(buf,R.CONDITION)),geometry=PCRGeometry.unavailable(x.state if x.state is not None else unknown_scene(),reason=reason),product='Source amplified DNA reporters plus residual chimeric reporters, primers and nucleotides; whole population unassembled',state=state)
    op('bake','Source60C1h bake',S.THERMAL_TREATMENT,(inp('bake_conditions','60C1h'),))
    wash('deparaffinize','SourceTrilogy95C2x30min,4water rinses,3x10minPBS/.1percentTriton,2x5min2xSSC/20percentformamide/.1percentTween')
    left=g.input('diribo_probe','ActualhRPS19_2 3primeDiribo '+LEFT_ORDERING,K.OLIGO,state=left_scene(),chemical_state={'source_ordering':LEFT_ORDERING,'sugar_map':'DNA until terminal two RNA residues','known_end':'3OH'})
    right=g.input('phospho_probe','ActualhRPS19_2 5primePhospho '+RIGHT_ORDERING,K.OLIGO,state=right_scene(),chemical_state={'source_ordering':RIGHT_ORDERING,'sugar':'DNA','five_prime':'P','three_prime':'OH'})
    nicked = reporter_on_rna(sealed=False)
    op('hybridize','INFERRED target interval — hybridize adjacent probes to fixed RNA',S.HYBRIDIZATION,((left,R.STRUCTURAL),(right,R.STRUCTURAL),inp('other_probe_panel','Actualother members ofequimolarmultiplexpanel; completewhole inventory unassembled',K.OLIGO,R.STRUCTURAL),inp('hyb_carrier','Source1mgmlE.colitRNA carrier inhybridizationmix',K.MOLECULAR,R.STRUCTURAL),inp('hyb_conditions','Source 250 µL hybridization mix with 5 pM of each probe, 60 °C 30 min then 45 °C 2 h; 2× SSC, 20% formamide, 0.2 mg/mL BSA, 2 mM vanadyl and 0.1 g/mL dextran sulfate')), state=nicked)
    wash('posthyb','Source45C2xSSC/2mMvanadyl/1mgmltRNA,then37CRnl2buffer', (inp('wash_carrier','Actual1mgmlE.colitRNA suppliedinposthybridizationwash',K.MOLECULAR,R.STRUCTURAL),inp('rnl_buffer_atp','Actual1mMATPcomponentofRnl2bufferwash',K.MOLECULAR,R.STRUCTURAL)), state=nicked)
    sealed = reporter_on_rna(sealed=True)
    op('rnl2','INFERRED target interval — Rnl2 seals the RNA-templated nick',S.NICK_SEALING,(inp('rnl2_enzyme','SourceQiagenRnl2',K.CATALYST,R.CATALYST),inp('ligation_atp','Source1mMATP inactual freshligationreactionmix',K.MOLECULAR,R.STRUCTURAL),inp('ligation_conditions','Source 200 µL Rnl2 at 1.5 U/µL, 37 °C 2 h; 50 mM Tris, 10 mM Mg and 5 mM DTT')),
       state=sealed,product='LISH chimeric reporter classes retain two internal RNA residues; free probes/misligation/RNA/tRNA remain. Expected selected sealed class specified separately.')
    wash('postligation', 'Sourceaspirate200ulreactionmix thenroomtemp2xSSCwash',
         state=sealed)
    released = released_reporter()
    op('rnaseh','Source6URNaseH in150ul50mMTrispH8.3/75mMKCl/3mMMg/fresh10mMDTT37C30min',S.DIGESTION,(inp('rnase_h','SourceInvitrogenRNaseH; exact isoform/activity distribution unassigned',K.CATALYST,R.CATALYST),inp('rnase_conditions','SourceRNaseH conditions')),
       state=released, product='Source release mixture: recovered reporter classes and RNA fragments/residual probes; no forced conversion of internal reporter RNA2 to DNA')
    split('aspirate','SourceaspiratesRNaseHreleasemix','Actualaspirated150ulreleasefraction; recoveryunassigned','Actualretainedslide/tissuefraction; laterfateunassigned', state=released)
    split('clarify','Source20,000g15min4C; collectclearedsupernatant','Sourceclearedsupernatant','Actualpellet/insolublefraction; laterfateunassigned', state=released)
    wash('concentrate','SourceOligoClean&Concentratorcolumn purification; manufacturerinternalprotocolunassembled', state=released)
    pcr('preamp','Source20ulHerculaseII95C2min;20cycles95C20s/59C30s/72C30s;72C3min; routinePlusbranch',OF,OR,
        'The retained reporter named in Table S1 has the Table S3 OF sequence on its exposed '
        '3′ right-probe tail. The printed OF therefore does not pair there in the orientation '
        'drawn by Figure S4. Its reverse complement would pair locally on the retained reporter, '
        'without establishing that the study used that order. The actual founding copy is unresolved; '
        'its copied DNA interval represents two internal RNA residues in the original reporter.',
        state=unknown_scene())
    split('index_input','Source2ulpreampselectedinto20ulindexPCR','Actual2ulpreampaliquot','Remainingnominal18ulpreampstock; exactfateunassigned', state=x.state)
    reference = index_reference_geometry()
    g.annotate(DetailView(x.id, 'INFERRED — indexing contacts on a full reporter copy',
                          reference.statement, state=reference.rows()))
    pcr('index','Source20uldual8merindexPCR10cycles',P5_ORDERING,P7_ORDERING,
        'Whole effective preamplification substrate unresolved. Source indexed primer orderings retained; B8 is unassigned sample index, not IUPAC degeneracy.',
        state=indexed_reporter(reference))
    op('indexed_pool','Pool indexed PCR products',S.POOL,
       (inp('other_indexed_products','Other indexed preparations in the source pool',
            K.MOLECULAR,R.TEMPLATE),),
       product='Pooled indexed products; membership and contributions unassigned',
       changes_molecule=False, state=x.state)
    for pass_number in (1, 2):
        key = f'qiaquick{pass_number}'
        matrix = inp(key+'_matrix','QIAquick PCR Purification silica membrane',
                     K.SELECTION,R.SELECTION)
        wash(key, f'QIAquick cleanup {pass_number}: bind, wash and recover the eluate',
             (matrix,), state=x.state)
    load_source = 'Published Methods, LISH-seq; Additional Table S3, Custom_Read1_SP and i5_SP.'
    platform = inp('illumina_platform', 'Illumina NextSeq 500 or HiSeq 2500; tonsil specimen instrument unassigned',
                   source=load_source)
    lib = g.product('library', 'Selected Plus-slide LISH Illumina preparation',
                    K.LIBRARY, state=x.state)
    g.react('load', 'Submit the recovered library for Illumina sequencing', S.GENERIC,
            ((x, R.TEMPLATE), platform), (lib,), changes_molecule=False, source=load_source)
    primer_view = Scene()
    primer_view.strand('Read 1', source_primer(CUSTOM_R1).strands['primer'].segs)
    primer_view.strand('i5', source_primer(CUSTOM_I5).strands['primer'].segs)
    g.annotate(DetailView('load', 'NextSeq 500 custom sequencing primers',
                          'The source specifies these primers on the NextSeq 500. '
                          'The instrument used for the selected specimen is unassigned.',
                          state=primer_view, slot=AnnotationSlot.SEQUENCING))
    g.declare_reviewed_scope((platform[0].id, 'load', lib.id), load_source)
    g.declare_reviewed_scope(
        ('tissue', 'bake', 'bake_conditions', 'deparaffinize', 'deparaffinize_buffer',
         'diribo_probe', 'phospho_probe', 'other_probe_panel', 'hyb_carrier',
         'hyb_conditions', 'hybridize', 'posthyb', 'posthyb_buffer', 'wash_carrier',
         'rnl_buffer_atp', 'rnl2', 'rnl2_enzyme', 'ligation_atp', 'ligation_conditions',
         'postligation', 'postligation_buffer', 'rnase_h', 'rnase_conditions', 'rnaseh',
         'aspirate', 'clarify', 'concentrate', 'concentrate_buffer'),
        'Published LISH on Plus slides, PMC5737328 Methods, and Additional Table S1.',
    )
    g.declare_reviewed_scope(
        ('preamp', 'preamp_stock', 'preamp_components', 'index_input', 'index', 'index_stock',
         'index_components', 'indexed_pool', 'other_indexed_products', 'qiaquick1',
         'qiaquick1_buffer', 'qiaquick1_matrix', 'qiaquick2', 'qiaquick2_buffer',
         'qiaquick2_matrix'),
        'Published End point PCR and Illumina sequencing Methods and Additional Table S3. '
        'The source covers the stock roles and order of operations. The OF contact remains open.',
    )
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1',), read_lengths={'Read 1': 50},
        read_uses={'Read 1': 'Trim the final ten bases to retain the reporter interval'},
        limitation='The published library has two eight-base indexes. The complete instrument '
                   'index cycle mask, primer landing and pre-amplification geometry remain open. '
                   'Reporter mismatch filtering is computational.'))

    g.add_source_item(SourceItem('discrepancy','Table S1 hRPS19_2 right-probe tail equals the Table S3 OF sequence. Figure S4 depicts opposite-facing amplification. Distinct recovered reporter and unknown preamplification product states remain necessary.',AUTHORITY));return g



PAGE_FILE = 'lish-seq.html'


def render_page():
    graph = protocol_graph()
    duplex = Construct(graph.materials['library'].state.strands['top'].segs,
                       name='Conditional indexed hRPS19_2 DNA reporter')
    primer_source = 'Published Additional Table S3, Custom_Read1_SP, i7_SP and i5_SP'
    readout_primers = (
        custom('Read 1', 'NextSeq custom Read 1', CUSTOM_R1, primer_source),
        custom('Index 1 (i7)', 'NextSeq i7', I7_SP, primer_source),
        custom('Index 2 (i5)', 'NextSeq custom i5', CUSTOM_I5, primer_source),
    )
    initial = graph.materials['hybridize_product']
    workflow = Workflow(MolecularState('Adjacent probes on the selected RNA interval',
                                       tuple(initial.state.rows())), track_graph=False)
    for product, label, name, note in (
        ('rnl2_product', 'Seal the nick between the probes', 'Ligated probe reporter',
         'The terminal RNA bases remain part of the ligated reporter.'),
        ('rnaseh_product', 'Release the tagged reporter', 'Free probe reporter',
         'RNase H removes the RNA template from the selected reporter.'),
        ('preamp_product', 'Pre-amplify the released reporter', 'Pre-amplification product',
         'The right-probe tail and the printed OF primer have the same orientation. The first copying contact remains unresolved.'),
        ('library', 'Add two sample indexes and recover the library', 'Conditional indexed reporter',
         'The conditional duplex shows the two primer-derived indexes around a complete DNA copy of the reporter.'),
    ):
        workflow.react(label, graph.materials[product].state.rows(), name=name, note=note)
    return "\n".join((
        head('LISH-seq'), '<main class="wrap"><h1>LISH-seq</h1>',
        '<p><a href="01_lish-seq.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        read_spec_table((read_spec('Read 1', 50, 'Joined probe arms report the target. Trim '
                                   'the last 10 bases before matching the 40-base reporter.', 'include'),),
                        'Human FFPE tonsil. The study used two 8-base sample indexes and reported '
                        'NextSeq 500 or HiSeq 2500. The tonsil instrument and index cycle mask remain open.'),
        diagram(duplex, readout_primers,
                caption='INFERRED — conditional NextSeq primer contacts on a complete indexed reporter copy'),
        '<p>The founding outside-primer contact remains unresolved. The printed OF primer and '
        'the right-probe tail have the same orientation.</p>',
        '<h2>From the RNA-bound probes to the reporter library</h2>',
        workflow_panel(workflow),
        '<details><summary>Full FFPE preparation and library recovery</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')), '</details>',
        '<details><summary>Primer contacts and the outside-primer discrepancy</summary>',
        info(f'Published Additional Tables S1 and S3 give {OF} for both the hRPS19_2 right-probe '
             'tail and the outside forward primer. Figure S4 depicts opposite-facing primers.'),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        render_annotations(graph, AnnotationSlot.SEQUENCING), '</details>',
        "</main>",
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();rc=reporter_class()
    c('ActualreporterRNAratherthanDNA',rc['internal_RNA_residues'],2)
    from seqprimers import locate
    product = Construct(g.materials['library'].state.strands['top'].segs)
    nextseq_r1 = custom('Read 1', 'NextSeq custom Read 1', CUSTOM_R1, AUTHORITY)
    c('The conditional NextSeq read becomes the reported 40-base reporter after trimming',
      locate(product, nextseq_r1, 50).reads[:40], LEFT_TARGET_DNA + 'TA' + RIGHT_TARGET)
    c('Each conditional index primer encounters the corresponding eight-base window',
      tuple(locate(product, custom(role, role, sequence, AUTHORITY), 8).reads.upper()
            for role, sequence in (('Index 1 (i7)', I7_SP), ('Index 2 (i5)', CUSTOM_I5))),
      ('N' * 8, 'N' * 8))
    c('Primerorientationissuepreserved',RIGHT_ORDERING.endswith(OF),True)
    c('Noimplicitreplacementwithreversecomplement',OF!=revcomp(OF),True)
    c('Indexreverseprimerdoesendinopposedtail',P7_ORDERING.endswith(revcomp(OF)),True)
    c('Indexforwardprimerendmatcheslefthead',P5_ORDERING.endswith(OR),True)
    c('IndexPCRusesactual2ulaliquot',g.steps['index'].inputs[0].material,'index_input_selected')
    c('Preampusescolumnfraction',g.steps['preamp'].inputs[0].material,'concentrate_kept')
    c('RNaseHreleasedfractionnotwholefixedtissue',g.steps['clarify'].inputs[0].material,'aspirate_selected')
    c('Twoactualpooledcolumnpurifications',g.steps['qiaquick2'].inputs[0].material,'qiaquick1_kept')
    c('SourceB8retainedliterally',P5_ORDERING.count('B'),8)
    strand = g.materials['library'].state.strands['top']
    c('Conditional indexed library retains the 40-base reporter and two eight-base indexes',
      (''.join(part.top for part in strand.segs[3:5]),
       tuple(len(part.top) for part in strand.segs if part.feature)),
      (LEFT_TARGET_DNA + 'TA' + RIGHT_TARGET, (8, 8)))
    p=sources_root()/Path(__file__).resolve().parents[1].name/'nar_gkx471_supp_gkx471_supp.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1093/nar/gkx471')):
        t=''.join(p.read_text().split())
        for n,s in [('OF',OF),('OR',OR),('CustomR1',CUSTOM_R1),('Customi5',CUSTOM_I5),('i7_SP',I7_SP),('P5index',P5_ORDERING),('P7index',P7_ORDERING)]:c('Sourcewholeordering '+n,s in t,True)
    c('Partialnotpublicready',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
