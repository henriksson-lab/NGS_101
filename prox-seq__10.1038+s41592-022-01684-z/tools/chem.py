"""Published plate-based Prox-seq: actual ssDNA reporters, no assumed RT."""
from copy import deepcopy
from dataclasses import replace
from chemdraw import Construct,Scene,Segment,feature,revcomp,iupac_complement
from protocol_model import role
from protocol_graph import DetailView,MolecularRelation,ProtocolGraph,MaterialKind as M,InputRole as I,StepKind as K,SequencingPlan,SourceClaim,SourceDiscrepancy,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
import seqprimers as sp
TITLE='Prox-seq — plate-based protein proximity reporters'
NOTES='01_prox-seq.html'
SOURCE='<a href="https://doi.org/10.1038/s41592-022-01684-z">Vistain etal.,NatureMethods2022</a>; publishedMOESM1 plateMethods and MOESM3Tables7–10.'
CAVEAT='This graph selects the non-PFA plate implementation. Table 10 gives a constrained probe UMI (H=A/C/T) with fixed AC interruptions. INFERRED — the connector contacts and first-copy register are computed from the printed oligo orders. Azide and antibody attachments remain on the originals. The full mixed PCR and selected index-member geometry remain open.'
READ_LENGTHS = {'Read 1': 75, 'Index 1 (i7)': 8, 'Index 2 (i5)': 8}
READ_USES = {'Read 1': 'extract', 'Index 1 (i7)': 'demultiplex', 'Index 2 (i5)': 'demultiplex'}
READ_SPECS = (
    sp.read_spec('Read 1', READ_LENGTHS['Read 1'],
                 'Probe A UMI, both protein barcodes, and the ligation junction', 'extract'),
    sp.read_spec('Index 1 (i7)', READ_LENGTHS['Index 1 (i7)'], 'Part of the single-cell well index pair', 'demultiplex'),
    sp.read_spec('Index 2 (i5)', READ_LENGTHS['Index 2 (i5)'], 'Other member of the well index pair', 'demultiplex'),
)
SEQUENCING_ENDING = (
    'The published plate libraries use NextSeq mid-output v2.5 with one reporter read and two index reads. '
    'The primer placements are computed on the representative indexed reporter. '
    'The source does not assign a physical i5 length, a well’s exact index pair or native PCR occupancy.'
)
PROBE_A_5_SITE = 'CGCATTGCATCGTCTCGTGGGCTCGGC'
PROBE_A_UMI = 'HHHHACHHHHACHHHN'
PROBE_A_SPACER = 'GCAG'
PROBE_A_LINKER = 'GATCG'
PROBE_A_ARM = 'CTAAATCGTG'
PROBE_B_ARM = 'TCGTGTCGTG'
PROBE_B_LINKER = 'TCTAAAGTCC'
PROBE_B_SPACER = 'AC'
PROBE_B_POLYA = 'A' * 29
BARCODE_LEN = 8
CONNECTOR = 'TTTCACGACACGACACGATTTAGGTC'
PROBE_A_LEN = len(PROBE_A_5_SITE) + len(PROBE_A_UMI) + len(PROBE_A_SPACER) + BARCODE_LEN + len(PROBE_A_LINKER) + len(PROBE_A_ARM)
PROBE_B_LEN = len(PROBE_B_ARM) + len(PROBE_B_LINKER) + BARCODE_LEN + len(PROBE_B_SPACER) + len(PROBE_B_POLYA)
PRODUCT_LEN = PROBE_A_LEN + PROBE_B_LEN
PROBE_A_TABLE = '/5AzideN/' + PROBE_A_5_SITE + PROBE_A_UMI + PROBE_A_SPACER + '[8-nt barcode]' + PROBE_A_LINKER + PROBE_A_ARM
PROBE_B_TABLE = '/5Phos/' + PROBE_B_ARM + PROBE_B_LINKER + '[8-nt barcode]' + PROBE_B_SPACER + PROBE_B_POLYA + '/3AzideN/'
BARCODE_A = feature('protein_barcode_a', 'feature_barcode', 'whitelist',whitelist='publishedTable10antibodybarcodefamily')
BARCODE_B = feature('protein_barcode_b', 'feature_barcode', 'whitelist',whitelist='publishedTable10antibodybarcodefamily')
PLA_UMI = feature('pla_umi', 'umi', 'degenerate', note='SourceHHHHACHHHHACHHHN constrainedwindow: H=A/C/T, N=A/C/G/T; fixedAC interruptions retained')
def probe_a_parts():
    return (Segment('probe-A U_fwd site', PROBE_A_5_SITE), Segment('PLA UMI', PROBE_A_UMI, 'umi', placeholder=True, bottom=iupac_complement(PROBE_A_UMI), feature=PLA_UMI), Segment('probe-A spacer', PROBE_A_SPACER), Segment('antibody A barcode', 'N' * BARCODE_LEN, 'cbc', placeholder=True, feature=BARCODE_A), Segment('probe-A linker', PROBE_A_LINKER), Segment('A connector arm', PROBE_A_ARM))
def probe_b_parts():
    return (Segment('B connector arm', PROBE_B_ARM), Segment('probe-B linker', PROBE_B_LINKER), Segment('antibody B barcode', 'N' * BARCODE_LEN, 'cbc', placeholder=True, feature=BARCODE_B), Segment('probe-B spacer', PROBE_B_SPACER), Segment('poly(A)', PROBE_B_POLYA))
def connector_hybrid(probes, connector):
    """Align the retained Table 10 probes on the separately supplied splint."""
    scene = Scene()
    probe_a = probes.strands['A']
    probe_b = probes.strands['B']
    scene.strand('A', probe_a.segs, label=probe_a.label, mod5=probe_a.mod5, mod3=probe_a.mod3)
    sequence = connector.strands['connector'].segs[0].top
    arms = [Segment('connector 5′ overhang', sequence[:3]),
            Segment('connector B site', sequence[3:13]),
            Segment('connector A site', sequence[13:23]),
            Segment('connector 3′ overhang', sequence[23:])]
    scene.anneal('connector', arms, to='A', pair=('connector A site', 'A connector arm'),
                 label='Universal connector', unpaired=('connector 5′ overhang', 'connector 3′ overhang'))
    scene.anneal('B', probe_b.segs, to='connector', pair=('B connector arm', 'connector B site'),
                 label=probe_b.label, mod5=probe_b.mod5, mod3=probe_b.mod3, above=True,
                 unpaired=('probe-B linker',))
    scene.ligation_end('A', probe_a.segs[-1].name, kind='splinted', polarity='3-prime',
                       owner='substrate', text='3′-OH nick partner')
    scene.ligation_end('B', probe_b.segs[0].name, kind='splinted', polarity='5-prime',
                       owner='adapter', text='5′-phosphate nick partner')
    return scene

RT_HANDLE='AAGCAGTGGTATCAACGCAGAGTAC'
DTGT_PARTS=(Segment('oligo(dT)GT handle',RT_HANDLE),Segment('dT30','T'*30),Segment('GT anchor','GT'))
U_FWD='GCATCGTCTCGTGGGCTC'
P5_ARM='TATTTGGCATCGTCTCGTGGGCTCGG'
P7_ARM='GCCGAAGCAGTGGTATCAACGCAGAGT'
I5=feature('prox.platei5','sample_index','whitelist',whitelist='publishedTable9celllibraryindices')
I7=feature('prox.platei7','sample_index','whitelist',whitelist='publishedTable9celllibraryindices')
# SourceTable8i5family/Table9N701; no claim everywell uses this pair.
P5_PREFIX='AATGATACGGCGACCACCGAGATCTACAC'
P7_PREFIX='CAAGCAGAAGACGGCATACGAGAT'
P5_INDEX='[i5]'
P7_INDEX='TCGCCTTA'
I5_READ_PRIMER = 'CCGAGCCCACGAGACGATGCCAAATA'
I7_READ_PRIMER = 'ACTCTGCGTTGATACCACTGCTTCGGC'
READ_PRIMERS = (
    sp.custom('Read 1', 'SmartPLA_Read1', P5_ARM, 'Supplementary Table 8', ''),
    sp.custom('Index 1 (i7)', 'SmartPLA_i7Read', I7_READ_PRIMER, 'Supplementary Table 8', ''),
    sp.custom('Index 2 (i5)', 'SmartPLA_i5Read', I5_READ_PRIMER, 'Supplementary Table 8', ''),
)


def index_parts(p5):
    if p5:
        return [
            Segment('P5 prefix', P5_PREFIX),
            role('i5 member and length unassigned', molecular_feature=I5),
            Segment('SmartPLA P5 arm', P5_ARM),
        ]
    return [
        Segment('P7 prefix', P7_PREFIX),
        Segment('example N701 i7 index', P7_INDEX, feature=I7),
        Segment('SmartPLA P7 arm', P7_ARM),
    ]
def oligo_state(name,parts,mod5='',mod3=''):
 sc=Scene();sc.strand(name,parts,mod5=mod5,mod3=mod3,label='sourceoligo');return sc

def mix(stage, *, reporter=None):
 sc=Scene()
 if stage in ('cell','bound','joined'):
  sc.strand('RNA',[role('originalcellularRNA; physicalU')],label='independentRNA population')
  sc.strand('genome',[role('originalgenomicDNA')],label='independentgenome')
  sc.strand('proteins',[role('cellular/antibodyproteins; attachmentgeometryunassigned')],label='independentprotein components; no DNA–protein concatenation')
 if stage in ('conjugate','bound'):
  sc.strand('A',probe_a_parts(),mod5='antibody conjugate',label='originalA:5′azide clicked toDBCOantibody')
  sc.strand('B',probe_b_parts(),mod5='p',mod3='antibody conjugate',label='originalB:3′azide clicked toDBCOantibody')
 if stage=='joined':
  sc.strand('reporter', list(reporter), mod5='antibody linkage', mod3='antibody linkage',
            label='Original covalent A–B DNA reporter')
  sc.junction('reporter','A connector arm','B connector arm',text='Sealed A–B junction')
 if stage=='conjugate':sc.strand('proteins',[role('independentDBCOantibody components; DNAendcouplingnotrenderedascovalentproteinsequence')],label='antibodyconjugates')
 if stage not in ('cell','conjugate'):sc.strand('residuals',[role('Possible original reporters, free connector and probes, genomic DNA, RNA, antibodies and earlier copies')],label='independent residualorigins; nonamplification not physicaldiscard')
 for name in tuple(sc.strands)[1:]:
  sc.blank(name)
 return sc


def indexed_reporter(preamp_model, p5_primer, p7_primer):
    """Derive a representative indexing product from the retained PCR founder."""
    p7_copy = PrimerExtension(preamp_model, p7_primer, 23,
                             'The N701 P7 primer uses the confirmed copied Oligo_dTGT contact.')
    p5_copy = PrimerExtension(p7_copy.product(), p5_primer, 20,
                             'The P5 family uses its confirmed contact on the reporter copy.')
    library = Construct(
        [replace(part, name=part.name.split(' / ')[-1].rstrip("'"))
         for part in p5_copy.product()],
        name='Representative indexed plate reporter',
    )
    problems = sp.verify(library, READ_PRIMERS, required_roles=tuple(READ_LENGTHS))
    if problems:
        raise ValueError('Indexed Prox-seq reference: ' + '; '.join(problems))
    return library

def preamp_extensions(original=None):
    if original is None:
        original = Construct([*probe_a_parts(),*probe_b_parts()], name='original A–B reporter')
    first = PrimerExtension(original, Construct(DTGT_PARTS, name='Oligo_dTGT'),
                            len(PROBE_B_SPACER + PROBE_B_POLYA),
                            'Table 8 Oligo_dTGT binds the AC anchor and 29-A tail of the Table 10 reporter.')
    second = PrimerExtension(first.product(), Construct([Segment('U_fwd',U_FWD)], name='U_fwd'),
                             len(U_FWD), 'U_fwd copies the complementary strand made from the original A–B reporter.')
    return first, second


def first_copy_mixture(lysate, first):
    scene = deepcopy(lysate)
    scene.anneal('reporter first copy', first.product().segments, to='reporter',
                 pair=('GT anchor','probe-B spacer'), label='INFERRED — Oligo_dTGT-initiated PCR copy',
                 unpaired=('oligo(dT)GT handle',))
    return scene


def oligos():
 return [f'<b>ProbeA</b>:5′-{PROBE_A_TABLE}-3′',f'<b>ProbeB</b>:5′-{PROBE_B_TABLE}-3′',f'<b>Connector</b>:5′-{CONNECTOR}-3′',f'<b>OligodTGT</b>:5′-{RT_HANDLE+"T"*30+"GT"}-3′',f'<b>U_fwd</b>:5′-{U_FWD}-3′',f'<b>SmartPLA_P5_S5XX</b>:5′-{P5_PREFIX+P5_INDEX+P5_ARM}-3′',f'<b>SmartPLA_P7_N701</b>:5′-{P7_PREFIX+P7_INDEX+P7_ARM}-3′']

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 def inp(i,l,k=M.CONDITION,state=None):return g.input(i,l,k,state=state)
 def clean(i,l,x):
  sel=inp(i+'_selection',l,M.SELECTION)
  y=g.product(i+'_out',l+' retained fraction',M.MOLECULAR,state=x.state,
              chemical_state=x.chemical_state,inferred=x.inferred)
  w=g.product(i+'_waste','Actual nonretained supernatant and washes',M.WASTE)
  g.react(i,l,K.CLEANUP,((x,I.TEMPLATE),(sel,I.SELECTION)),(y,w),changes_molecule=False)
  g.discard(w,'Actual removed fraction; recovery of individual molecular classes remains open.')
  return y

 cell=g.input('cell','non-PFAfixed Jurkat/Raji sourceplate cells',M.BIOLOGICAL,state=mix('cell'),primary=True)
 antibodies=inp('antibodies','DBCO-conjugatedantibodies; sourceDBCO NHSreaction/50kDa cleanup; exactstoichiometryunassigned',M.MOLECULAR)
 conjugation_conditions=inp('conjugation_conditions','source4°Covernight')
 a=inp('probe_a','Table10probeA5′azideDNA',M.OLIGO,oligo_state('A',probe_a_parts(),mod5='azide'))
 b=inp('probe_b','Table10probeB5′P/3′azideDNA',M.OLIGO,oligo_state('B',probe_b_parts(),mod5='p',mod3='azide'))
 conjugates=g.product('conjugates','A/B DNAconjugatedantibodymixture',M.MOLECULAR,state=mix('conjugate'))
 g.react('conjugate','CoupleazideDNA toDBCOantibodies;4°Covernight',K.CHEMICAL_CONVERSION,((a,I.TEMPLATE),(b,I.TEMPLATE),(antibodies,I.STRUCTURAL),(conjugation_conditions,I.CONDITION)),(conjugates,))
 binding=inp('binding_conditions','2.5nMeachA/B;37°C60min',M.CONDITION)
 bound=g.product('bound','probe-boundcells',M.MOLECULAR,state=mix('bound'))
 g.react('bind','BindDNA-conjugatedantibodies',K.BINDING,((cell,I.TEMPLATE),(conjugates,I.STRUCTURAL),(binding,I.CONDITION)),(bound,))
 washed=clean('binding_washes','Threepellet/resuspend1%BSA/PBS washes',bound)
 connector=inp('connector','source26ntuniversalconnector',M.OLIGO,oligo_state('connector',[Segment('sourceconnector',CONNECTOR)]))
 ligation_source = 'Vistain et al., published plate Methods, PMC11289786 JATS §Sample preparation'
 ligase=inp('ligase','T4 DNA ligase in the connector-containing ligation solution',M.CATALYST)
 ready=connector_hybrid(washed.state, connector.state)
 hybrid=g.product('hybrid','Representative connector-annealed A and B probes',
                  M.MOLECULAR,state=ready,inferred=True)
 carried_connector=g.product('hybrid_connector','Connector already present in the ligation mixture',
                             M.OLIGO,state=connector.state,source=ligation_source)
 carried_ligase=g.product('hybrid_ligase','T4 DNA ligase already present in the same mixture',
                          M.CATALYST,source=ligation_source)
 g.react('hybridize','INFERRED — align both A and B probes on the connector',K.HYBRIDIZATION,
         ((washed,I.TEMPLATE),(connector,I.STRUCTURAL),(ligase,I.CATALYST)),
         (hybrid,carried_connector,carried_ligase),source=ligation_source)
 reporter=Construct([*ready.strands['A'].segs,*ready.strands['B'].segs],
                    name='Original A–B reporter')
 joined=g.product('joined','Covalent reporters on cells alongside possible unligated probes',
                  M.MOLECULAR,state=mix('joined',reporter=reporter),chemical_state=reporter)
 g.react('ligate','The A and B probes become one covalent reporter',K.LIGATION,
         ((hybrid,I.TEMPLATE),(carried_connector,I.STRUCTURAL),(carried_ligase,I.CATALYST)),
         (joined,),geometry=AdapterLigationGeometry.known(
             'splinted',hybrid.state,
             statement='The Table 10 probe arms pair with two 10-base intervals of the '
                       '26-base connector. The ligase seals the juxtaposed probe ends. '
                       'The connector remains a separate strand.'),
         source=ligation_source)
 g.annotate(SourceDiscrepancy('ligate','Reported length of the PLA reporter',
     (SourceClaim('Defining Results, probe design (JATS line 53)','The complete PLA product spans 119 bases.'),
      SourceClaim('Supplementary Table 10, paired probe oligo orders',
                  f'The printed A and B strands contain {PROBE_A_LEN} and {PROBE_B_LEN} bases, totaling {PRODUCT_LEN} after ligation.')),
     'The model uses the explicit Table 10 sequences.',
     'The Table 10 count includes the printed poly(A) tail and omits the nonincorporated connector.',
     'The source does not explain the difference between the two lengths.'))
 joined=clean('post_ligation','Pelletandresuspend1%BSA/PBS+PI beforelivesort',joined)
 sort=inp('sort','SinglePI-negativecell per96well;0.1%Tritonlysis/oligodTprimers/dNTPs;72°C3min',M.CONDITION)
 lysate=g.product('lysate','actualsinglecelllysate; independentRNA/DNA/reporter populations',M.MOLECULAR,state=joined.state,chemical_state=joined.chemical_state)
 unallocated=g.product('unallocated','unsorted/nonselectedsourcecells',M.MOLECULAR)
 g.react('sort_lyse','Sortsinglecells andheatlysate',K.PARTITION,((joined,I.TEMPLATE),(sort,I.CONDITION)),(lysate,unallocated));g.mark_terminal(Terminal(unallocated.id,Disposition.UNRESOLVED,'Notselectedsourceallocation; not assumed physicallydestroyed.'))
 used=g.product('preamp_aliquot','2–4µl actualmixedlysate forPLApreamp',M.MOLECULAR,state=lysate.state,
                chemical_state=lysate.chemical_state)
 remainder=g.product('remaining_lysate','remainingmixedlysate; optionalSmartseq2notperformed inselectedexperiment',M.MOLECULAR,state=lysate.state)
 aliquot_rule=inp('aliquot_rule','source2–4µl mixedlysate')
 g.react('allocate','Takeactuallysate aliquot; no modalitypurification',K.SAMPLING,((lysate,I.TEMPLATE),(aliquot_rule,I.CONDITION)),(used,remainder));g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'Paper saysplateexperiment didnotmeasuremRNA; possible optionalroute is not an observedlibrary.'))
 f=inp('u_fwd','0.1µMU_fwd',M.OLIGO,Construct([Segment('U_fwd',U_FWD)]))
 r=inp('dtgt','0.1µMoligodTGT',M.OLIGO,Construct(DTGT_PARTS))
 pol=inp('kapa','KAPAHiFiHotStartReadymix',M.CATALYST)
 first, second = preamp_extensions(used.chemical_state)
 copied=g.product('preamp_first_copy','First Oligo_dTGT copy on a representative reporter in the lysate',M.MOLECULAR,
                  state=first_copy_mixture(used.state, first))
 g.react('preamp_first_extension','INFERRED — Oligo_dTGT copies the reporter from its poly(A) end',
         K.EXTENSION,((used,I.TEMPLATE),(r,I.STRUCTURAL),(pol,I.CATALYST)),(copied,))
 g.annotate(DetailView('preamp_first_extension','INFERRED — Oligo_dTGT priming on the ligated reporter',
                       first.statement,state=first))
 first_strand = second.template
 denatured = Scene()
 denatured.strand('selected first copy', first_strand.segments,
                  label='INFERRED — Oligo_dTGT daughter within the denatured mix')
 denatured.note('selected first copy',
                 'The original reporters and other constituents remain in the same preamplification mixture.')
 first_copy = g.product('preamp_selected_strand','Representative first strand after denaturation',
                        M.MOLECULAR,state=denatured,chemical_state=first_strand,inferred=True)
 denaturation=inp('preamp_denaturation','98 °C for 20 s within the source preamplification program')
 g.react('preamp_denature','INFERRED — the first copy separates from its reporter template',
         K.THERMAL_TREATMENT,((copied,I.TEMPLATE),(denaturation,I.CONDITION)),(first_copy,))
 preamp_model = second.product('representative pre-amplified reporter')
 preamp_scene = Scene()
 preamp_scene.strand('U_fwd daughter', preamp_model.segments)
 preamp_scene.anneal('Oligo_dTGT daughter', first_strand.segments, to='U_fwd daughter',
                     pair=(first_strand.segments[0].name, preamp_model.segments[-1].name))
 preamp_scene.strand('remaining classes',[role('independent original reporters, probes, RNA, genomic DNA, antibodies and free oligos')])
 preamp_scene.blank('remaining classes')
 founding_pair = g.product('preamp_founder','INFERRED — paired PCR founder with co-carried classes',
                            M.MOLECULAR,state=preamp_scene,chemical_state=preamp_model,inferred=True)
 g.react('preamp_second_extension','INFERRED — U_fwd copies the Oligo_dTGT daughter',
         K.EXTENSION,((first_copy,I.TEMPLATE),(f,I.STRUCTURAL),(pol,I.CATALYST)),
         (founding_pair,),geometry=second)
 paired_geometry = PCRGeometry.exact(
     preamp_model, PCRPrimer('U_fwd',U_FWD,anneal_nt=len(U_FWD)),
     PCRPrimer('Oligo_dTGT',''.join(part.top for part in DTGT_PARTS),anneal_nt=sum(len(part) for part in DTGT_PARTS)),
     statement='Both sites are present on the selected founder. The source cycle counts '
               'apply to the whole preamplification, including the displayed founding copies.')
 pre=g.product('preamp','new reporter DNA alongside possible original species',
               M.MOLECULAR,state=preamp_scene,chemical_state=preamp_model,inferred=True)
 g.react('preamp_pcr','Amplify reporter DNA within the same source program: 5 cycles at 55 °C and 17 at 67 °C',
         K.PCR,((founding_pair,I.TEMPLATE),(f,I.STRUCTURAL),(r,I.STRUCTURAL),(pol,I.CATALYST)),(pre,),
         geometry=paired_geometry,relations=(MolecularRelation.PCR_PRODUCT,))
 pre=clean('preamp_cleanup','1.8×AMPurepreampcleanup',pre)
 index_source = 'Published Prox-seq Supplementary Methods, plate-based library preparation, p. 19'
 index_input = g.product('index_input', '2 µL recovered reporter DNA transferred into indexing PCR',
                         M.MOLECULAR, state=pre.state, chemical_state=pre.chemical_state)
 index_reserve = g.product('index_reserve', 'Remaining recovered reporter DNA, if any',
                           M.MOLECULAR, state=pre.state, chemical_state=pre.chemical_state)
 g.react('allocate_index_input', 'Withdraw the indexing-PCR template from the recovered stock',
         K.SPLIT, ((pre, I.TEMPLATE),), (index_input, index_reserve),
         changes_molecule=False, source=index_source)
 g.mark_terminal(Terminal(index_reserve.id, Disposition.UNRESOLVED,
                          'The source does not assign a downstream use.'))
 g.declare_reviewed_scope(('allocate_index_input', index_input.id, index_reserve.id), index_source)
 p5_site = PCRGeometry.single_contact(
     index_input.chemical_state,PCRPrimer('SmartPLA_P5_S5XX 3′ arm',P5_ARM,20),strand='bottom',
     statement='Table 8 P5 arm shares this contact with the U_fwd-initiated strand. '
               'The native i5 member and its physical width remain unassigned.')
 p7_site = PCRGeometry.single_contact(
     index_input.chemical_state,PCRPrimer('SmartPLA_P7_N701',P7_PREFIX+P7_INDEX+P7_ARM,23),strand='top',
     statement='The Table 9 N701 example has a compatible 3′ contact at the copied Oligo_dTGT handle.')
 for geometry in (p5_site,p7_site):
  g.annotate(DetailView(index_input.id,'INFERRED — index-primer contact on a retained reporter class',
                        geometry.statement,state=geometry))
 i5=inp('index_i5','SmartPLA_P5_S5XX;Table8nativei5family;member/physicalwidthunassigned',M.OLIGO,oligo_state('i5',index_parts(True)))
 i7=inp('index_i7','SmartPLA_P7_N7XX;Table9N701example',M.OLIGO,oligo_state('i7',index_parts(False)))
 reporter_model = indexed_reporter(
     index_input.chemical_state,
     Construct(i5.state.strands['i5'].segs, name='SmartPLA_P5_S5XX example'),
     Construct(i7.state.strands['i7'].segs, name='SmartPLA_P7_N701 example'),
 )
 unpaired = tuple(part.name + "'" for part in reporter_model if part.is_role_token())
 indexed_view = Scene.duplex(reporter_model.segments, unpaired=unpaired,
                             label='INFERRED — representative indexed reporter')
 indexed_view.strand('carryover', [role('possible original strands and oligo carryover')])
 indexed_view.blank('carryover')
 indexed=g.product('indexed','Indexed PLA products and possible original strands',
                   M.MOLECULAR,state=indexed_view,chemical_state=reporter_model,inferred=True)
 index_readymix = g.input('index_readymix', 'Fresh KAPA HiFi HotStart ReadyMix for index PCR',
                          M.MOLECULAR, source=index_source)
 index_pol = g.product('index_polymerase', 'Polymerase contribution in that ReadyMix', M.CATALYST)
 index_other = g.product('index_mix_other', 'Other co-present ReadyMix components', M.MOLECULAR)
 g.react('index_mix_inventory', 'Identify the contributions from the indexing ReadyMix',
         K.GENERIC, ((index_readymix,I.TEMPLATE),), (index_pol,index_other),
         changes_molecule=False, source=index_source)
 g.declare_reviewed_scope(('index_readymix','index_mix_inventory'), index_source)
 g.react('index_pcr','INFERRED — indexing PCR adds the outer primer arms and well indexes',K.PCR,
         ((index_input,I.TEMPLATE),(i5,I.STRUCTURAL),(i7,I.STRUCTURAL),(index_pol,I.CATALYST),
          (index_other,I.STRUCTURAL)),(indexed,),geometry=PCRGeometry.unavailable(
              index_input.state,reason='The two supported local contacts yield the representative '
              'N701 library. The actual well’s i5 order and entire occupied pair remain open.'))
 indexed=clean('indexed_cleanup','1.8×AMPureindexedcleanup',indexed)
 other_well_view = oligo_state('other wells', [role('other wells with separate indexed reporter libraries')])
 pool=inp('other_indexed_wells','Other normalized and indexed well libraries',M.MOLECULAR,other_well_view)
 pooled_view = deepcopy(indexed.state)
 pooled_view.strand('other wells', other_well_view.strands['other wells'].segs)
 pooled_view.blank('other wells')
 library=g.product('library','Pooled plate PLA library',M.LIBRARY,state=pooled_view,
                   chemical_state=indexed.chemical_state,inferred=True)
 g.react('pool','Normalizeandpoolequimolarwelllibraries',K.POOL,((indexed,I.TEMPLATE),(pool,I.TEMPLATE)),(library,),changes_molecule=False)
 g.sequence(library,SequencingPlan(library=library.chemical_state,primers=READ_PRIMERS,
                                   read_lengths=READ_LENGTHS,acquired_roles=tuple(READ_LENGTHS),
                                   read_uses=READ_USES,limitation=SEQUENCING_ENDING))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
REVIEWED=('aliquot_rule','conjugation_conditions','cell','antibodies','probe_a','probe_b','conjugate','binding_conditions','bind','binding_washes_selection','binding_washes','connector','hybridize','ligase','ligate','post_ligation_selection','post_ligation','sort','sort_lyse','allocate','u_fwd','dtgt','kapa','preamp_first_extension','preamp_denaturation','preamp_denature','preamp_selected_strand','preamp_second_extension','preamp_founder','preamp_pcr','preamp_cleanup_selection','preamp_cleanup','index_i5','index_i7','index_pcr','indexed_cleanup_selection','indexed_cleanup','other_indexed_wells','pool','library')
