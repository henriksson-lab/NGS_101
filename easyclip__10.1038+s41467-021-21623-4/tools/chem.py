"""Published easyCLIP workbook case; source alternatives and full mixtures stay explicit."""
from copy import deepcopy
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
from chemdraw import Construct,Segment,Scene,feature,revcomp
import illumina as il
from protocol_graph import DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry
SOURCE='PublishedPMC7946914 Methods229–231; published SupplementaryData1/MOESM3 workbook LysisToRT/RTtolibraries/L5linkers/Otheroligos; SI/MOESM1 read-processing paragraph. Three originals only.'
L5_PRECURSOR_HANDLE='CTTGTGTGTGTGAAGCGAAGGGTA'
P6_HANDLE='CTTGTGTGTGAAGCGAAGGGTA'
P6=il.P5+'TCTTTCCC'+P6_HANDLE
P3=il.PE_PCR_PRIMER_2
RT=il.PE_READ2_PRIMER[il.PE_READ2_PRIMER.index('GGCATTCCT'):]
L5_MACRO='/5AzideN/'+L5_PRECURSOR_HANDLE+'TTAGGC'+'rN'*7
L3_HANDLE='CTGAGATCGGAAGAGCGGTTCAG'
L3_MACRO=L3_HANDLE+'A'*12+'/iAzideN/'+'A'*12+'/3Bio/-3′'

def precursor_l5():
    """As-written precursor inventory, not the complete dye-conjugated ligation reagent."""
    s=Scene();s.strand('workbook precursor',[Segment('source DNA handle',L5_PRECURSOR_HANDLE),Segment('source L5 sample tag','TTAGGC',feature=feature('easy_l5_3','sample_index','fixed')),Segment('source RNA random window','N'*7,placeholder=True,feature=feature('easy_l5_random','umi','random'),note='Workbook7rN versus SI read-processing hexamer; RNA synthesis pattern, not seven ordinary DNA bases')],mod5='source azide precursor; final fluorophore coupling unassembled');return s

def rt_contact():
    """Conditional primer pairing on the sequence retained from the L3 precursor."""
    leader = Segment('L3 5′ leader', L3_HANDLE[:3], inferred=True)
    target = Segment('L3 RT-binding interval', L3_HANDLE[3:], inferred=True)
    primer = Segment('RT primer 3′ tract', RT[-len(target.top):])
    extra = Segment('RT primer 5′ tract', RT[:-len(target.top)])
    sc = Scene()
    sc.strand('L3 reference', [leader, target], label='INFERRED local L3 precursor-derived interval')
    sc.anneal('RT primer', [extra, primer], to='L3 reference',
              pair=(primer.name, target.name), unpaired=(extra.name,),
              label='P3.tall.V4 RT primer')
    return sc


def p6_footprint_length():
    return max(length for length in range(1, len(P6) + 1)
               if L5_PRECURSOR_HANDLE.endswith(P6[-length:]))


def unknown(label):
    s=Scene();s.strand('mixture',[Segment('unassembled','['+label+']',placeholder=True)]);return s

def prepared_rna_end(*, five_prime=False, ligated_three=False, ligated_five=False, retained=None):
    view = Scene()
    parts = [Segment('RNA interval', '[RNA fragment]', placeholder=True, inferred=True)] if retained is None else list(retained.segs)
    if ligated_three:
        parts.append(Segment('Ligated L3', '[L3]', placeholder=True))
    if ligated_five:
        parts.insert(0, Segment('Ligated L5', '[L5]', placeholder=True))
    view.strand('selected RNA', parts, label='INFERRED — selected on-bead RNA class',
                mod5='P' if five_prime else '', mod3='' if ligated_three else 'OH')
    if ligated_three:
        view.junction('selected RNA', 'RNA interval', 'Ligated L3', 'L3 attached to RNA 3′ end')
    if ligated_five:
        view.junction('selected RNA', 'Ligated L5', 'RNA interval', 'L5 attached to RNA 5′ end')
    return view


def op(g,key,x,label,kind=S.MAGIC,reagent='Source conditions; full mixture unassembled', *, state=None):
    role=R.CATALYST if kind in {S.DEPROTEINIZATION, S.DEPHOSPHORYLATION, S.PHOSPHORYLATION} else R.CONDITION
    stock=g.input(key+'_stock',reagent,K.CATALYST if role==R.CATALYST else K.CONDITION)
    y=g.product(key+'_product',label+'; physical substrate, products and reagent remnants retained until source separation',K.MOLECULAR,state=state)
    kw={'reason':'Source operation known; complete substrate/product/condition inventory unassembled.'}if kind==S.MAGIC else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,role)),(y,),**kw);return y

def clean(g,key,x,label,*,retained_state=None):
    r=g.input(key+'_reagent',label,K.SELECTION);y=g.product(key+'_kept','Source physically retained fraction; no perfect recovery/purity assertion',K.MOLECULAR,state=x.state if retained_state is None else retained_state);w=g.product(key+'_removed','Actual separated source wash/unbound fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(r,R.SELECTION)),(y,w));g.discard(w,'Physical separation only; no molecular classification or perfect selection prediction.');return y

def ligate(g,key,x,label,adapter_label, *, state, reaction_additions):
    source = 'Published Supplementary Data 1, LysisToRT, 3′ and 5′ Ligation Mixes'
    donor = Scene()
    donor.strand('Supplied fluorescent linker', [
        Segment('Dye-conjugated linker with unassigned ligating terminus',
                '[native conjugate end unassigned]', placeholder=True),
    ])
    adapter = g.input(key+'_adapter', adapter_label, K.ADAPTER, state=donor, source=source)
    enzyme = g.input(key+'_enzyme', 'Workbook RNA Ligase I', K.CATALYST, source=source)
    conditions = g.input(key+'_conditions', reaction_additions, K.CONDITION, source=source)
    recipient = x.state.strands['selected RNA']
    state.strand('possible unchanged RNA', recipient.segs,
                 label='Possible unligated on-bead RNA in this reaction',
                 mod5=recipient.mod5, mod3=recipient.mod3)
    product = g.product(key+'_product','Selected adapted RNA among partially ligated and unligated material',
                        K.MOLECULAR, state=state, inferred=True)
    geometry = AdapterLigationGeometry.unavailable(
        'The workbook preserves the on-bead RNA through this ligation. The ordered precursor '
        'inventory does not establish every end group on the supplied dye-conjugated linker.',
        x.state, adapter.state)
    g.react(key,label,S.LIGATION,((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(enzyme,R.CATALYST),
                                 (conditions,R.CONDITION)),(product,),geometry=geometry,source=source)
    return product

def protocol_graph():
    g=ProtocolGraph('easyCLIP — selected published workbook3prime-first path',authority=SOURCE,representation='published_instance')
    x=g.input('cells','Source RBP-expressing cultured cells; exact study sample/amount unassigned',K.BIOLOGICAL,primary=True)
    x=op(g,'uv',x,'Workbook ice/PBS/UV0.3Jcm2; source crosslinked and uncrosslinked populations',S.CROSS_LINKING)
    x=op(g,'lysis',x,'Workbook CLIPlysis/freeze/thaw/sonicate20–30s in7sbursts; main6x5s alternative separate')
    x=clean(g,'clarify',x,'14krcf10min4C; transfer source supernatant')
    x=clean(g,'ip',x,'AntiHA orantibodyProteinG beadIP1h4C;highstringency/highsalt/lowsalt washes')
    nuclease = g.input('rnase','Workbook RNase ONE, 0.01–0.1 U/µL at 30 °C for 3–10 min; main-text conditions differ',K.CATALYST)
    digested_view = Scene()
    digested_view.strand('bead-retained RNA', [
        Segment('RNA interval', '[RNA fragment]', placeholder=True, inferred=True),
    ], label='Representative RNA fragment on the bead-bound protein')
    digest_view = deepcopy(digested_view)
    digest_view.strand('other RNA', [Segment('Released RNA fragments and possible residual RNA',
                                             '[other RNA]', placeholder=True)],
                       label='Co-present material before the RNase wash')
    digested = g.product('digested','Cleaved RNAs and bead-bound protein complexes',
                        K.MOLECULAR,state=digest_view)
    g.react('rnase_digest','Selected workbook on-bead RNA digestion',S.DIGESTION,
            ((x,R.TEMPLATE),(nuclease,R.CATALYST)),(digested,))
    x=clean(g,'rnase_wash',digested,'Remove RNase mixture, add cold HighStr and wash twice with NT2',
            retained_state=digested_view)
    x=op(g,'pnk3',x,'Dephosphorylate the RNA 3′ end with ATP-free PNK',
         S.DEPHOSPHORYLATION, reagent='Workbook ATP-free PNK in pH 6.2–6.8 buffer',
         state=prepared_rna_end(retained=x.state.strands['bead-retained RNA']))
    x=clean(g,'pnk3_remove',x,'Magnetic removalPNKreaction; no extra wash before3ligation')
    x=ligate(g,'lig3',x,'Workbook3prime ligation16C2h-to-overnight','Source L3barcoded/IR800labelled reagent; precursor azide/3biotin inventory known, final conjugate/end state unassembled',
             state=prepared_rna_end(ligated_three=True),
             reaction_additions='3′ mix with ligation buffer, PEG400, DTT and SUPERase-In')
    x=clean(g,'lig3_wash',x,'OneHighSaltorHighStr and2NT2 washes')
    x=op(g,'pnk5',x,'Phosphorylate the RNA 5′ end after 3′ adapter ligation',
         S.PHOSPHORYLATION, reagent='Workbook PNK and ATP', state=prepared_rna_end(five_prime=True, ligated_three=True))
    x=clean(g,'pnk5_wash',x,'Source2NT2 washes')
    x=ligate(g,'lig5',x,'Workbook5prime ligation16C2h','Source L5/IR680labelled chimeric reagent;7rNprecursor window versus hexamerprocessing retained; no precursor-dye equivalence assumed',
             state=prepared_rna_end(ligated_three=True, ligated_five=True),
             reaction_additions='5′ mix with ligation buffer, PEG400, ATP, DTT and SUPERase-In')
    x=clean(g,'postlig_wash',x,'Source1–2NT2 washes;stepdownNT1. Optional10percentWB branch not selected')
    others=g.input('other_samples','Source independent indexed preparations typically combined before gel; identities/amounts unassigned',K.MOLECULAR,primary=True);y=g.product('pooled','Physical indexed-sample pool; not a covalent assembly',K.MOLECULAR);g.react('sample_pool','Main both-ended libraries typically pooled before single gel lane',S.POOL,((x,R.TEMPLATE),(others,R.TEMPLATE)),(y,))
    x=op(g,'lds',y,'Heat the pooled sample in LDS before electrophoresis',
         S.THERMAL_TREATMENT, reagent='Workbook LDS sample buffer and heating')
    x=clean(g,'membrane',x,'NuPAGE180V30–50min/transfernitrocellulose400mA27min;imageandcutselectedminimalbandandhigher. Main200V45min/400–500mA25min alternatives separate')
    x=op(g,'pk',x,'Workbook375ulPKbuffer+25ulProteinaseK50–55C45min',S.DEPROTEINIZATION)
    x=clean(g,'dt_capture',x,'TransferPKextract to20uloligodTbeads/600ulBIB,4C20min;BIB/NT2/PBSwashes. Mainroomtemperature orKCl alternatives unselected')
    elution_source = 'Published Supplementary Data 1, LysisToRT, heat elution.'
    primer = g.input('rt_primer', 'Source P3.tall.V4 RT primer', K.OLIGO,
                     state=Construct([Segment('Source RT primer', RT)]),
                     source=elution_source)
    y = g.product('eluted', '13.3 µL transferred RNA in primer-containing supernatant', K.MOLECULAR)
    carried = g.product('eluted_rt_primer', 'RT primer contribution in the transferred eluate',
                        K.OLIGO, state=primer.state, source=elution_source)
    remainder = g.product('elution_remainder', 'Beads and untransferred source liquid', K.MOLECULAR)
    elution = g.input('elution_condition', '12.4 µL water and 3 µL of 1 µM primer; heat at 95 °C for 3 min, then cool the transferred eluate',
                      K.CONDITION, source=elution_source)
    g.react('elute', 'Heat-elute into the RT primer solution and transfer the supernatant',
            S.STRAND_SEPARATION, ((x, R.TEMPLATE), (primer, R.STRUCTURAL), (elution, R.CONDITION)),
            (y, carried, remainder), source=elution_source)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             'Beads and untransferred liquid remain; exact composition is unassigned.'))
    g.annotate(DetailView(y.id, 'INFERRED — P3.tall.V4 contact on L3',
                          'The workbook sequences support a 20-base 3′ contact on the L3 precursor. '
                          'The rest of the dye-conjugated reagent, primer occupancy and copying extent remain open.',
                          state=rt_contact()))
    g.declare_reviewed_scope((primer.id, elution.id, 'elute'), elution_source)
    rt_source = 'Published Supplementary Data 1, LysisToRT, reverse transcription and annealing mix.'
    rt = g.input('ssiv', 'Workbook SuperScript IV mixture added to the primer-bearing eluate',
                 K.CATALYST, source=rt_source)
    cdna = Scene()
    cdna.strand('cDNA', [Segment('Source RT primer', RT),
                        Segment('Variable copied material', '[cDNA]', placeholder=True)],
                label='Representative first-strand cDNA')
    cdna.strand('L5-complete cDNA',
                [*cdna.strands['cDNA'].segs,
                 Segment('Copied L5 source handle', revcomp(L5_PRECURSOR_HANDLE), inferred=True)],
                label='INFERRED — first strand if RT reaches the L5 handle')
    x=g.product('rt_product','cDNA plus original RNA/primer/RT reagents; directly toPCR',
                K.MOLECULAR,state=cdna)
    g.react('rt', 'Reverse-transcribe the transferred adapter-bearing RNA',
            S.REVERSE_TRANSCRIPTION, ((y,R.TEMPLATE),(carried,R.STRUCTURAL),(rt,R.CATALYST)),
            (x,), source=rt_source)
    g.declare_reviewed_scope((rt.id, 'rt'), rt_source)
    branches=[g.product('pcr_input_'+str(i),'Source PCR aliquot≤3.3ul to47ul mix; exact volumes unassigned',K.MOLECULAR,state=x.state)for i in range(7)];rest=g.product('rt_remainder','Source remainingRT stock; allocation not stoichiometrically assigned',K.MOLECULAR);g.react('pcr_allocate','Workbook7PCRtubes from8reactionmastermix; exact RT allocation unassigned',S.SPLIT,((x,R.TEMPLATE),),(*branches,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Seven upper bounds do not assert seven maximal aliquots from20ul.'))
    pcr_source = 'Published Supplementary Data 1, RT to libraries, PCR and clean-up.'
    primer_stock = g.input('pcr_primer_stock', 'Workbook P3solexa/P6solexa paired primer stock',
                           K.MOLECULAR, source=pcr_source)
    primers = (
        g.product('p6_stock', 'P6solexa contribution', K.OLIGO,
                  state=Construct([Segment('source P6', P6)])),
        g.product('p3_stock', 'P3solexa contribution', K.OLIGO,
                  state=Construct([Segment('source P3', P3)])),
    )
    g.react('pcr_primer_stock_inventory', 'Identify the two primers from the paired stock',
            S.GENERIC, ((primer_stock, R.TEMPLATE),), primers,
            changes_molecule=False, source=pcr_source)
    polymerase_stock = g.input('pcr_2x_stock', 'PrimeSTAR Max DNA polymerase 2× preparation',
                       K.CATALYST, source=pcr_source)
    sybr_stock = g.input('sybr_stock', 'Separate SYBR Green I contribution', K.MOLECULAR,
                        source=pcr_source)
    water = g.input('pcr_water', 'Water added to the master mix', K.CONDITION, source=pcr_source)
    master = g.product('pcr_mastermix', 'Workbook eight-reaction master mix before RT product',
                       K.MOLECULAR)
    g.react('assemble_mastermix', 'Combine PCR reagents before distributing the master mix',
            S.GENERIC, ((polymerase_stock, R.CATALYST), (sybr_stock, R.STRUCTURAL),
                        (water, R.CONDITION), *((primer, R.STRUCTURAL) for primer in primers)),
            (master,), changes_molecule=False, source=pcr_source)
    aliquots = [
        g.product(f'pcr_mix_{i}', 'One 47 µL aliquot of the same PCR mix', K.MOLECULAR)
        for i in range(len(branches))
    ]
    spare = g.product('unused_mastermix', 'Undistributed master mix', K.MOLECULAR)
    g.react('distribute_mastermix', 'Distribute master mix among seven PCR tubes',
            S.SPLIT, ((master, R.TEMPLATE),), (*aliquots, spare),
            changes_molecule=False, source=pcr_source)
    g.mark_terminal(Terminal(spare.id, Disposition.UNRESOLVED, 'The untransferred stock remains separate.'))
    products = []
    for i, (template, aliquot) in enumerate(zip(branches, aliquots)):
        f, r = (g.product(f'{name}_{i}', stock.label, K.OLIGO, state=stock.state)
                for name, stock in zip(('p6', 'p3'), primers))
        enzyme = g.product(f'pcr_enzyme_{i}', 'PrimeSTAR Max activity in this aliquot', K.CATALYST)
        dye = g.product(f'pcr_dye_{i}', 'SYBR contribution in this aliquot', K.MOLECULAR)
        g.react(f'pcr_inventory_{i}', 'Identify co-present primer, enzyme and dye roles',
                S.GENERIC, ((aliquot, R.TEMPLATE),), (f, r, enzyme, dye),
                changes_molecule=False, source=pcr_source)
        founding = StrandPCRGeometry(
            template.state, (PCRStrandContact('L5-complete cDNA', f.id, f.state,
                                             p6_footprint_length()),),
            'The printed P6solexa primer contacts the selected first strand that copied L5. '
            'P3solexa requires a daughter carrying the copy of the RT-primer interval.',
        )
        first, = founding.bindings()
        reciprocal = PrimerExtension(
            first.product('Conditional P6 daughter'), r.state, len(RT),
            'P3solexa can extend if the P6 daughter reaches the copied RT-primer region.',
        )
        expected_copy = reciprocal.product('Conditional P3 daughter')
        expected_duplex = Scene.duplex(
            expected_copy.segments,
            label='INFERRED — duplex after the P6 and P3 copies',
            unpaired=tuple(part.name + "'" for part in expected_copy if part.is_role_token()),
        )
        product = g.product(f'pcr_{i}', 'PCR copies and reaction companions',
                            K.MOLECULAR, state=expected_duplex, inferred=True)
        g.react(f'amplify_{i}', 'Amplify and monitor with SYBR Green; stop during the exponential phase', S.PCR,
                ((template, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL),
                 (enzyme, R.CATALYST), (dye, R.STRUCTURAL)), (product,),
                geometry=founding, source=pcr_source)
        if i == 0:
            g.annotate(DetailView(
                f'amplify_{i}', 'INFERRED — P3solexa contact on the P6 daughter',
                reciprocal.statement, state=reciprocal.rows()))
        products.append(product)
    cleanup_source = ('Published Supplementary Data 1, PCR subsection; '
                      'NucleoSpin Gel and PCR Clean-up Rev. 04, pp. 17–18')
    column = g.input('pcr_cleanup_column', 'Reference NucleoSpin silica column and NTI binding buffer',
                     K.SELECTION, source=cleanup_source)
    representative, *other_tubes = products
    for other in other_tubes:
        g.mark_terminal(Terminal(
            other.id, Disposition.UNRESOLVED,
            'Other workbook PCR tube. Its selection and handling relative to this representative workup remain open.'))
    bound = g.product('column_bound_pcr', 'One representative PCR preparation retained on the membrane',
                      K.MOLECULAR, state=representative.state)
    flow = g.product('column_flow_through', 'Excluded binding flow-through', K.WASTE)
    g.react('bind_pcr_cleanup', 'Bind DNA from a representative PCR tube to the cleanup membrane',
            S.CLEANUP, ((representative, R.TEMPLATE), (column, R.SELECTION)),
            (bound, flow), changes_molecule=False, source=cleanup_source)
    g.discard(flow, 'Separated physical flow-through; recovery by tube is unassigned.')
    wash = g.input('pcr_cleanup_stock', 'Freshly prepared 85% ethanol in place of kit wash buffer',
                   K.SELECTION, source=cleanup_source)
    washed = g.product('column_washed_pcr', 'PCR products retained after the study wash',
                       K.MOLECULAR, state=bound.state)
    removed = g.product('pcr_cleanup_removed', 'Discarded ethanol wash fraction', K.WASTE)
    g.react('wash_pcr_cleanup', 'Wash bound DNA with the study ethanol substitution',
            S.CLEANUP, ((bound, R.TEMPLATE), (wash, R.SELECTION)), (washed, removed),
            changes_molecule=False, source=cleanup_source)
    g.discard(removed, 'Separated wash fraction.')
    lib = g.product('library', 'Representative PCR eluate; submitted tube and pooling assignments open',
                    K.LIBRARY, state=washed.state, inferred=True)
    eluent = g.input('pcr_elution_buffer', 'Reference NE elution buffer; study stock and volume unresolved',
                     K.CONDITION, source=cleanup_source)
    spent = g.product('pcr_cleanup_spent_column', 'Spent column membrane', K.WASTE)
    g.react('library_boundary', 'Elute a representative cleaned PCR collection for quantification and sequencing',
            S.EXTRACTION, ((washed, R.TEMPLATE), (eluent, R.CONDITION)), (lib, spent),
            changes_molecule=False, source=cleanup_source)
    g.discard(spent, 'Separated membrane after elution.')
    g.sequence(lib, SequencingPlan(
        acquisition='unspecified',
        limitation='The workbook ends at cleaned PCR products and leaves the exact submitted '
                   'tubes and acquisition settings open. The separate endogenous hnRNP C HEK293T '
                   'study example GSM3767640/SRR9054559 is a paired HiSeq 2500 deposit with '
                   'variable mate lengths. Its archive record does not establish cycles or '
                   'primer contacts for the generic workbook example. The workbook L5 '
                   'precursor has seven RNA random positions and the reported processing '
                   'uses a six-base UMI. The exact correspondence remains open.'))
    g.add_source_item(SourceItem('pending','Fullfinaldye-conjugate/end geometry,exactPCRpooling/run/coverage anddirectcitedprotocol','Published Methods delegates the full protocol and buffers to Supplementary Data 1. '
        'The separately registered Protocol Exchange revision 10.21203/rs.3.pex-1333/v1 '
        'did not expose a readable body. Exact pooling and historical run assignments remain open.'))
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();c('Source precursor inventory builds',bool(precursor_l5()),True);c('No complete publication contract claimed',bool(g.publication_problems()),True);c('RTremnant explicitly unresolved','rt_remainder'in g.terminals,True);c('Seven distinct physical PCR inputs',len(g.steps['pcr_allocate'].outputs),8);c('RTproduct feeds split without invented cleanup',g.steps['pcr_allocate'].inputs[0].material,'rt_product');c('Source elution residue retained','elution_remainder'in g.terminals,True)
    src=Source(sources_root()/'easyclip__10.1038+s41467-021-21623-4'/'s41467-021-21623-4_supp_41467_2021_21623_MOESM3_ESM.xlsx.txt','get_sources --slugs easyclip__10.1038+s41467-021-21623-4;publishedSupplementaryData1')
    if have(c,src,label='PublishedWorkbook'):
        text=src.path.read_text();c('FullsourceP3P6RTprimertranscription',all(seq in text for seq in (P3,P6,RT)),True);c('WholemodifiedL5precursorrow',L5_MACRO in text,True);c('WholemodifiedL3precursorrow',L3_MACRO in text,True)
    c.report()
if __name__=='__main__':selftest()


PAGE_FILE = 'easyclip.html'


def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations, sequencing_limitation
    from seqprimers import read_spec, read_spec_table

    from chemdraw import MolecularState, Workflow, panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info

    graph = protocol_graph()
    start = graph.materials['rnase_wash_kept']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, note in (
        ('lig3_product', 'Attach the L3 adapter to the RNA 3′ end',
         'The selected product acquires the L3 inline barcode.'),
        ('lig5_product', 'Attach the L5 adapter to the RNA 5′ end',
         'The selected product acquires the L5 barcode and its random positions.'),
        ('rt_product', 'Copy the adapter-bearing RNA into cDNA',
         'The cDNA carries the insert and sequences copied from both adapters.'),
        ('library', 'Amplify the cDNA and recover the library',
         'Follow a representative cleaned PCR collection. The exact submitted tubes remain open.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=note)
    return "\n".join((
        head('easyCLIP'), '<main class="wrap"><h1>easyCLIP</h1>',
        '<p><a href="01_easyclip.html">Research notes</a></p>',
        info('The workbook route follows protein-bound RNA fragments that acquire both '
             'fluorescent adapters and are copied into a sequencing library.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The sequenced cDNA identifies RNA fragments associated with the selected protein. '
        'The reported analysis separates samples by inline L5 and L3 adapter barcodes '
        'and uses a six-base L5 molecular barcode to remove duplicates. The workbook '
        'precursor has seven random positions. Their correspondence to the analyzed six '
        'bases remains open, as do the exact index cycles and mate assignments for the '
        'workbook example.</p>',
        info('The study deposit for endogenous hnRNP C in HEK293T contains paired, '
             'variable-length HiSeq 2500 reads. '
             '<a href="https://www.ncbi.nlm.nih.gov/sra/SRR9054559">SRR9054559</a>'),
        panel(graph.materials['library'].state.rows(),
              caption='INFERRED — a representative cleaned cDNA duplex'),
        '<h2>From RNA adapter attachment to the cleaned cDNA library</h2>',
        info('The model follows a selected adapter-bearing RNA class. The exact '
             'dye-conjugate ends and junction bases remain open.'),
        workflow_panel(retained),
        '<details><summary>On-bead RNA adapter attachment and washes</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'postlig_wash_kept', stop_steps={'rnase_wash'})),
        '</details>',
        '<details><summary>RNA recovery, reverse transcription and library preparation</summary>',
        info('The written reverse-transcription schedule and its adjacent workbook table '
             'give different timings. The native schedule remains open.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'library', stop_steps={'dt_capture'})),
        '</details>',
        '<details><summary>Workbook acquisition limits and modeled primer contacts</summary>',
        read_spec_table((read_spec(
            'Sequencing output', 'Workbook settings open',
            'RNA-derived cDNA with inline L5 and L3 sample barcodes and the L5 molecular barcode',
            'extract_then_include',
        ),), 'The reported analysis extracts both sample barcodes and a six-base UMI. '
             'The workbook leaves their exact mate and cycle assignments open.'),
        sequencing_limitation(graph.sequencing['library']),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '</main>',
    ))
