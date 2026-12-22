from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene,Segment,revcomp,feature,complement_segments
from dataclasses import replace
import nextera as nx
from protocol_graph import DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceCoverage,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
PAGE_FILE = 'spatial-atac-hi-c.html'
MOUSE_BRAIN_ARCHIVE = (
    ('R6', 'SRX30428684', ('SRR35327743', 'SRR39414620')),
    ('R8', 'SRX30428685', ('SRR35327742', 'SRR39414621')),
)

class B:
    def __init__(self,title,authority,start,kind=K.BIOLOGICAL):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,kind,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source mixture including incomplete/unreacted/off-target classes; occupancy/recovery unassigned',reason=None,*,state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state,inferred=state is not None);kw={}
        if kind==S.MAGIC:kw['reason']=reason or 'Positive source operation; complete occupied molecular inputs/products and historical formulation unassembled, not a missing-information conclusion.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,extra=()):
        y=self.g.product(key+'_kept','Actual source retained physical fraction; yield/carryover unassigned',K.MOLECULAR,state=self.x.state,inferred=self.x.inferred);w=self.g.product(key+'_waste','Actual separated source workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label))+tuple(extra),(y,w));self.g.discard(w,'Actual workup fraction excluded; no perfect specificity or molecular yield claim.');self.x=y
    def split(self,key,label,selected,remainder, *, state=None):
        y=self.g.product(key+'_selected',selected,K.MOLECULAR,state=state);r=self.g.product(key+'_remainder',remainder,K.MOLECULAR)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r));self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder));self.x=y;return y

def bead_pcr_precursor(*, after_hold=False):
    if after_hold:
        return Scene.duplex(list(pcr_contact_reference().template),
                            label='INFERRED — terminal intervals in the held bead-bound preparation')
    scene = Scene()
    scene.strand("bead-retained DNA", [
        Segment("spatially barcoded contact preparation",
                "[biotin-captured spatial DNA after both barcode ligations]",
                placeholder=True),
    ])
    scene.note("bead-retained DNA", "The selected DNA remains bead-associated before the opening hold. "
               "Fragment ends and barcode junctions remain open.")
    return scene

from nextera import ME,ME_RC,ADAPTOR_S5,S5,S7
from illumina import P5,P7
AUTHORITY='PublishedPMC13645645main243–281/287; same-originalPDFp15; publishedSI1actualTables1–2PDFp11–13 rendered. Two originals; no vendor or predecessor recipe inherited.'
TN5_B_PREFIX='CATCGGCGTACGACT'
A_PREFIX='AGGCCAGAGCATTCG';A_SUFFIX='GTGGCCGATGTTTCG';B_PREFIX='CAAGCGTTGGCTTCTCGCATCT';B_SUFFIX='ATCCACGTGCTTGAG';BARCODE='AACGTGAT'
A1=A_PREFIX+BARCODE+A_SUFFIX;B1=B_PREFIX+BARCODE+B_SUFFIX
N501=P5+'TAGATCGC'+ADAPTOR_S5;N701=P7+'TCGCCTTA'+S7+ME+B_PREFIX
WHOLE_SOURCE={'Tn5ME-A':ADAPTOR_S5,'Tn5MErev':'/5Phos/'+ME_RC,'Tn5ME-B':'/5Phos/'+TN5_B_PREFIX+ME,'N501':N501,'N701':N701,'A1':'/5Phos/'+A1,'B1':B1}
def single(seq,label,mod5=''):
    s=Scene();s.strand('source',[Segment(label,seq)],mod5=mod5);return s

def transposome_duplex(which):
    s=Scene();prefix=S5 if which=='A'else TN5_B_PREFIX
    s.strand('full',[Segment('source prefix',prefix),Segment('source ME',ME)],mod5=''if which=='A'else'P')
    s.anneal('rev',[Segment('source MErev',ME_RC)],to='full',pair=('source MErev','source ME'),mod5='P');return s

def barcode_scene(which):
    s=Scene();prefix,suffix=(A_PREFIX,A_SUFFIX)if which=='A'else(B_PREFIX,B_SUFFIX)
    s.strand('barcode',[Segment('source '+which+' prefix',prefix),Segment('source variable '+which+' spatial axis',BARCODE,feature=feature('spatial_atac_hic.axis_'+which.lower(),'spatial_barcode','fixed',group='spatial_atac_hic.coordinate',part=which.lower(),note='Derived variable window of source50memberfamily; separate orthogonal axis, NOT UMI')),Segment('source '+which+' suffix',suffix)],mod5='P'if which=='A'else'');return s

def pcr_primer(which):
    s=Scene()
    if which=='P5':parts=[Segment('P5',P5),Segment('source N501 sample index','TAGATCGC',feature=feature('spatial_atac_hic.i5','sample_index','fixed',note='Source listed N501 candidate; actual sample assignment unassembled')),Segment('source A extension',ADAPTOR_S5)]
    else:parts=[Segment('P7',P7),Segment('source N701 sample index','TCGCCTTA',feature=feature('spatial_atac_hic.i7','sample_index','fixed',note='Source listed N701 candidate; actual sample assignment unassembled')),Segment('source extension',S7+ME+B_PREFIX)]
    s.strand('primer',parts);return s

def pcr_contact_reference():
    """Check source PCR oligos on the terminal intervals after the 72 °C hold."""
    reference = Construct((
        Segment("Tn5ME-A derived interval", ADAPTOR_S5, inferred=True),
        Segment("Recovered DNA and unresolved barcode junctions", 'N'*16, placeholder=True),
        Segment("Copy of the barcode B constant end", revcomp(B_PREFIX), inferred=True),
    ), name="Conditional spatial ATAC–Hi-C PCR terminal intervals")
    return PCRGeometry.exact(
        reference,
        PCRPrimer("Table 1 N501", N501, len(ADAPTOR_S5), inferred=True),
        PCRPrimer("Table 1 N701", N701, len(B_PREFIX), inferred=True),
        statement="N501 pairs through its Tn5ME-A-derived end. N701 pairs through "
                  "its barcode B constant suffix. The reference leaves the internal "
                  "barcode junctions and selected sample index open.")


def conditional_library_duplex(template=None):
    held = pcr_contact_reference().template if template is None else template
    reverse = Construct(pcr_primer('i7').strands['primer'].segs, name='N701 Table 1 primer')
    forward = Construct(pcr_primer('P5').strands['primer'].segs, name='N501 Table 1 primer')
    first = PrimerExtension(held, reverse, len(B_PREFIX),
                            'INFERRED founding contact on the barcode B constant prefix.')
    second = PrimerExtension(first.product('Conditional N701-initiated strand'),
                             forward, len(ADAPTOR_S5),
                             'INFERRED N501 contact on the copied Tn5ME-A interval.')
    parts = list(second.product())
    # Split the inferred copied reverse arm without changing its order, index or insert.
    for i, part in enumerate(parts):
        fixed = revcomp(B_PREFIX) + revcomp(nx.READ2_PRIMER)
        if part.top == fixed:
            parts[i:i+1] = [
                Segment('Copied barcode B constant prefix', fixed[:len(B_PREFIX)]),
                Segment('Copied Nextera Read 2 arm', fixed[len(B_PREFIX):]),
            ]
            break
    return Scene.duplex([replace(part, inferred=True) for part in parts],
                        label='INFERRED — conditional N501/N701 daughter duplex')


def conditional_sequencing_contacts():
    scene = conditional_library_duplex()
    read1 = Segment('Candidate Nextera Read 1 primer', nx.READ1_PRIMER)
    read2 = Segment('Candidate Nextera Read 2 primer', nx.READ2_PRIMER)
    scene.anneal('Read 1 primer', [read1], to='bottom', pair=(read1.name, "source A extension'"))
    scene.anneal('Read 2 primer', [read2], to='top', pair=(read2.name, 'Copied Nextera Read 2 arm'))
    return scene


def protocol_graph():
    b=B('Spatial-ATAC-Hi-C selected wholeROI contact/accessibility preparation',AUTHORITY,'Actual fresh-frozen7–10um tissue section onPLLslide, upstreamcollection/histology outsidegraph');g=b.g;tissue=b.x
    a=g.input('tn5_a','ActualsourceTn5ME-A oligo',K.OLIGO,state=single(ADAPTOR_S5,'source Tn5ME-A'))
    r=g.input('tn5_rev','ActualsourceTn5MErev',K.OLIGO,state=single(ME_RC,'source Tn5MErev','P'))
    bb=g.input('tn5_b','ActualsourceTn5ME-B',K.OLIGO,state=single(TN5_B_PREFIX+ME,'source Tn5ME-B','P'))
    b.x=a;b.op('transposome_prepare','ActualDiagenodeC01070010 unloadedTn5 assembly perhistoricalvendor instructions',S.MAGIC,((r,R.STRUCTURAL),(bb,R.STRUCTURAL),b.stock('tn5_enzyme','ActualunloadedTn5catalyst'),b.cond('tn5_loading','Completevendorloadingprogramme/stoichiometry/dimerpopulationsunassembled')),reason='The paper names unloaded Diagenode C01070010. The May 2025 datasheet independently confirms unloaded supply. The study-specific assembly revision and actual occupied dimers remain open.')
    b.split('transposome_aliquot','Actual7.5ulselectedfrompreparedtransposomestock','Actual7.5ultransposomeinput','Actualuntransferredtransposomestock, quantity/fateunassembled');transposome=b.x;b.x=tissue
    b.op('fix','ThawRT10min;source2percentFA20min',S.CROSS_LINKING,(b.cond('fa','Actual2percentformaldehyde'),))
    b.op('quench','2.5Mglycinestock to.2Mfinal5min',S.QUENCHING,(b.cond('glycine','Actualsource.2Mfinalglycine'),));b.clean('fix_wash','2x1mlDPBS; retainon-slide tissue')
    b.op('permeabilize','30ullysisbuffer4C20min; PDMSreservoir~200ul',S.PERMEABILIZATION,(b.cond('lysis','Source1ul1MTris8/.2ul5MNaCl/2ul10percentNP40/proteaseinhibitor in30ul'),))
    b.op('sds','Source literal36ul10percentSDS62C10min',S.MAGIC,(b.cond('sds_stock','Same-originalpublishedPDFp15 confirms36ul10percentSDS, no silentnormalization'),))
    b.op('triton','Add30ul1percentTriton37C15min',S.GENERIC,(b.cond('triton_stock','ActualsourceTritonaddition'),))
    b.op('restriction','Source20.5ulDpnII/HinfImix37C1h',S.DIGESTION,(b.stock('dpnii','Actual8ulDpnII'),b.stock('hinfi','Actual1.5ulHinfI'),b.cond('restriction_buffer','11ul10xCutSmart/1ul10percentTriton')))
    b.clean('digest_wash','2x200ulwaterRT2–5min')
    b.op('fill_biotin','Source50ulKlenowbiotinfillRT1h',S.END_REPAIR,(b.stock('klenow','Actual5ul5UulKlenowM0210L'),b.stock('fill_nt','Actual20ul.4mMbiotin14dATP+1uleach10mMdCTP/dGTP/dTTP',K.MOLECULAR,R.STRUCTURAL),b.cond('fill_buffer','5ul10xCutSmart/17ulwater')),product='End-filled contact substrates with biotin-labeled DNA and reaction companions; occupied ends remain open')
    b.op('contact_ligate','Ligate proximal chromatin DNA before transposition (100 µL, 16 °C overnight)',S.PROXIMITY_LIGATION,(b.stock('contact_ligase','Actual10ulT4ligaseM0202L'),b.stock('contact_bsa','Actual1ul20mgmlBSA',K.MOLECULAR,R.STRUCTURAL),b.cond('contact_buffer','10ul10xT4buffer/1ul10percentTriton/78ulwater')),product='On-slide proximity ligation mixture; contact junctions and unreacted ends remain unassembled.')
    b.clean('pre_tn5_wash','200ulpre-tagmentwashRT5min; source1MTris7.4/5MNaCl/1MMgCl2/10percentTween20/5percentBSA/water descriptors; finalformulationunassembled')
    loaded_enzyme = g.product('loaded_transposase', 'Catalytic contribution of the selected transposome',
                              K.CATALYST)
    loaded_oligos = g.product('loaded_oligos', 'Adapter contribution of the same selected stock', K.ADAPTER)
    g.react('transposome_components', 'Identify the enzyme and adapters in the selected transposome',
            S.GENERIC, ((transposome,R.TEMPLATE),), (loaded_enzyme, loaded_oligos),
            changes_molecule=False)
    b.op('tagment','Tagment the ligated chromatin with the selected transposome stock',S.TAGMENTATION,
         ((loaded_enzyme,R.CATALYST),(loaded_oligos,R.STRUCTURAL),
          b.cond('tagment_buffer','Source tagmentation buffer and DPBS/Tween preparation')),
         product='Tagmented contact DNA and co-present components; occupied junctions and end distribution remain open.')
    b.op('tn5_stop','Source100ul40mMEDTART5min',S.QUENCHING,(b.cond('edta','Actualsource40mMEDTAaddedsolution'),));b.clean('tn5_wash','Removeallreservoirliquid;2x500ulNEBuffer3.1/5min')
    for axis in ('A','B'):
        letter=axis.lower();stock=g.input('barcode_'+letter+'_plate','Actual50-channel preparedbarcode'+axis+'stockarray; exactA1/B1representativecomponentdrawn, not50solutionsmixedtogether',K.MOLECULAR,state=barcode_scene(axis),chemical_state={'whole_source_representative':WHOLE_SOURCE[axis+'1'],'source_preanneal':'10ul100uMbarcode+10ul100uMlinker1or2+20ul2xannealbuffer→25uMbarcode','whole_linker':'unassembled','spatial_assignment':'Orthogonal50channels; wholeROI remains physicallyononeslide'})
        b.op('barcode_'+letter,'Actual'+axis+'50channelin-situligation37C30min, alignedbrightfieldimage',S.MAGIC,((stock,R.STRUCTURAL),b.stock('barcode_'+letter+'_ligase','ActualsourceT4ligaseinpreparedchannelmix'),b.cond('barcode_'+letter+'_conditions','Perchannel5ul=2ulligationmix(27ulT4buffer/72.4ulwater/5.4ul5percentTriton/11ulligase)+2ulNEBuffer3.1+1ul25uMpreannealedbarcode')),reason='Source spatial-channel ligation, separate orthogonalA/Bidentities; wholelinkerstrands/occupiedsubstrategeometry/productsunassembled. Notphysicalpixelaliquots or pooled50barcodes inonevessel.')
        b.clean('barcode_'+letter+'_wash','RemovePDMSchip/clamp; waterwash/airdry/imaging; retainwholeROI')
    b.op('roi_lyse', 'Digest proteins and release the whole region-of-interest lysate on the slide',
         S.DEPROTEINIZATION,
         (b.stock('pk', 'Proteinase K in the source reverse-crosslink mixture'),
          b.cond('roi_buffer', '100 µL reverse-crosslink mix with TE pH 8 and 1% SDS; 65 °C, 1 h')),
         product='Whole region-of-interest lysate with spatially barcoded DNA and residual reagents')
    b.op('collect_lysate', 'Transfer the whole region-of-interest lysate to a 1.5 mL tube',
         S.GENERIC, product='Collected lysate in the tube; exact recovery remains open')
    b.op('reverse_crosslink','Incubate the collected lysate at 65 °C overnight',S.THERMAL_TREATMENT,(b.cond('reverse_program','Actualsource65Covernight'),));b.clean('dna_purify','ZymoChIPDNA/elute50ulEB')
    bound=g.product('t1_bound','ActualT1retainedbiotinDNApreparation, occupancy/purityunassigned',K.MOLECULAR);flow=g.product('t1_flow','Actualnonretainedcapturefraction',K.WASTE)
    g.react('biotin_capture','50ulDNA+50ulT1beads/2xB&W1hrotatorUU40',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),b.stock('t1','Actual50ul10mgmlT1stock washed2x200ul1xB&W then50ul2xB&W',K.SELECTION,R.SELECTION),b.cond('capture_buffer','2xB&W10mMTris7.5/1mMEDTA/2MNaCl; actualvolumes50+50')),(bound,flow));g.discard(flow,'Actualnonretainedfraction');b.x=bound;b.clean('t1_wash','2x200ulTWB55C2minmix/magneticdiscard; resuspend30ulEB')
    template = b.split(
        'pcr_beads', 'Select 10 µL from the 30 µL bead suspension',
        'Bead-bound DNA aliquot for PCR', 'Untransferred 20 µL bead suspension',
        state=bead_pcr_precursor(),
    )
    forward_view, reverse_view = pcr_primer('P5'), pcr_primer('i7')
    forward_order = Construct(forward_view.strands['primer'].segs, name='Listed N501 candidate')
    reverse_order = Construct(reverse_view.strands['primer'].segs, name='Listed N701 candidate')
    forward=g.input('p5_primer','Source listed N501 candidate; sample index member unassigned',K.OLIGO,
                    state=forward_view,chemical_state=forward_order)
    reverse=g.input('i7_primer','Source listed N701 candidate; sample index member unassigned',K.OLIGO,
                    state=reverse_view,chemical_state=reverse_order)
    q5stock=g.input('q5_stock','Actual one25ul2xQ5 High-Fidelity master-mix aliquot; whole historical formulation/doses unassembled',K.MOLECULAR)
    q5enzyme=g.product('q5_enzyme','Copresent Q5 DNApolymerase component of SAME25ulmastermix, moleculardoseunassembled',K.CATALYST)
    q5nt=g.product('q5_nucleotides','Copresent dNTP component of SAME25ulmastermix, individualconcentrationsunassembled',K.MOLECULAR)
    q5buffer=g.product('q5_buffer','Copresent reactionbuffer component of SAME25ulmastermix, completeformulationunassembled',K.CONDITION)
    g.react('q5_components','Expose copresent enzyme/nucleotide/buffer in ONE25ulstock, not physical fractions or fresh additions',S.GENERIC,((q5stock,R.TEMPLATE),),(q5enzyme,q5nt,q5buffer),changes_molecule=False)
    pcr_source = 'Published PMC13645645 Methods, spatial-ATAC-Hi-C, line 279'
    water = g.input('pcr_water', '10 µL water added to the on-bead PCR',
                    K.CONDITION, source=pcr_source)
    pcr_supplies = ((forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                    (q5enzyme, R.CATALYST), (q5nt, R.NUCLEOTIDES), (q5buffer, R.CONDITION),
                    (water, R.CONDITION))
    hold = g.input('opening_hold', 'Initial 72 °C hold for five minutes in the assembled PCR', K.CONDITION,
                   source=pcr_source)
    held_view = bead_pcr_precursor(after_hold=True)
    begun = g.product('after_opening_hold', 'Bead-bound DNA preparation after the opening hold',
                     K.MOLECULAR, state=held_view, inferred=True)
    carried = tuple(
        (g.product('after_hold_' + material.id, material.label + ' retained in the same PCR mixture',
                   material.kind, state=material.state, chemical_state=material.chemical_state), role)
        for material, role in pcr_supplies
    )
    g.react('initial_extension', 'Hold the selected bead-bound preparation at 72 °C before cycling',
            S.EXTENSION, ((template, R.TEMPLATE), *pcr_supplies, (hold, R.CONDITION)),
            (begun, *(material for material, _ in carried)), source=pcr_source)
    g.declare_reviewed_scope((water.id, 'opening_hold', 'initial_extension',
                              *(material.id for material, _ in carried)), pcr_source)
    b.x = begun
    geometry = StrandPCRGeometry(
        begun.state, (
            PCRStrandContact('top', carried[1][0].id, reverse_order, len(B_PREFIX)),
            PCRStrandContact('bottom', carried[0][0].id, forward_order, len(ADAPTOR_S5)),
        ), 'INFERRED — on the selected held duplex, the Table 1 candidates contact '
           'the barcode B and Tn5ME-A terminal intervals. The native occupancy remains open.')
    b.op(
        'pcr', 'Cycle the same PCR preparation after the source 72 °C hold',
        S.PCR, carried,
        geometry=geometry,
        product='On-bead PCR preparation with amplified DNA and remaining reaction components',
        state=conditional_library_duplex(geometry.bindings()[0].template),
    )
    reference = pcr_contact_reference()
    g.annotate(DetailView("pcr", "INFERRED — terminal primer contacts after the 72 °C hold",
                          reference.statement, state=reference.rows()))
    b.clean('pcr_clean','Source1xAMPure/elute50ulwater')
    first_beads = g.input('first_size_beads', 'Source 0.55× AMPure bead contribution', K.SELECTION)
    second_beads = g.input('second_size_beads', 'Source 0.15× AMPure bead contribution', K.SELECTION)
    kept = g.product('double_size_product', 'Retained double-size-selected DNA library', K.MOLECULAR,
                     state=b.x.state, inferred=b.x.inferred)
    excluded = g.product('double_size_excluded', 'Material excluded across both selection fractions', K.WASTE)
    g.react('double_size', 'Select the final library by the two reported AMPure ratios', S.SELECTION,
            ((b.x, R.TEMPLATE), (first_beads, R.SELECTION), (second_beads, R.SELECTION)),
            (kept, excluded), source='Published library Methods, PMC13645645 JATS line 279',
            reason='The intermediate physical fraction and bead-transfer schedule remain unresolved.')
    g.discard(excluded, 'Excluded by the two selections; exact boundaries and partition remain open.')
    b.x = kept
    load_source = 'Published spatial ATAC–Hi-C library Methods, PMC13645645 JATS line 279'
    platform = g.input('xplus_instrument', 'Illumina X Plus sequencer',
                       K.CONDITION, source=load_source)
    lib = g.product('joint_library', 'Single spatial DNA library for contact and accessibility analysis',
                    K.LIBRARY, state=kept.state, inferred=kept.inferred)
    g.react('load', 'Submit the recovered joint library for Illumina X Plus sequencing', S.GENERIC,
            ((kept, R.TEMPLATE), (platform, R.CONDITION)), (lib,),
            changes_molecule=False, source=load_source)
    g.declare_reviewed_scope(
        (first_beads.id, second_beads.id, 'double_size', platform.id, 'load', lib.id), load_source)
    g.sequence(lib,SequencingPlan(acquired_roles=("Read 1", "Read 2"), read_lengths={"Read 1": 150, "Read 2": 150},read_uses={'Read 1': 'First genomic mate, carried forward as pipeline Read 3.',
                   'Read 2': 'After trimming and linker filtering, positions 23–30 and 61–68 supply '
                             'spatial barcode A and B (pipeline Read 2). Positions 118 onward '
                             'supply the second genomic mate (pipeline Read 1).'},
        limitation='The Methods describe paired 150-base sequencing. The four mouse-brain '
                   'archive records list SINGLE at experiment level and contain separate R1/R2 '
                   'FASTQ filenames plus two variable-length read entries per run. Fixed deposited '
                   'cycles, native sequencing primer occupancy and sample indexes remain open.'))
    g.annotate(DetailView(
        lib.id, 'INFERRED — candidate sequencing sites on an N501/N701 product',
        'The printed primer pair gives compatible Nextera sequencing sites. The internal '
        'barcode registers and actual sequencing primers remain unassigned.',
        conditional_sequencing_contacts(),
    ))
    g.declare_reviewed_scope(
        ('source', 'fix', 'fa', 'quench', 'glycine', 'fix_wash', 'fix_wash_condition',
         'permeabilize', 'lysis', 'sds', 'sds_stock', 'triton', 'triton_stock',
         'restriction', 'restriction_buffer', 'dpnii', 'hinfi', 'digest_wash',
         'digest_wash_condition', 'fill_biotin', 'fill_buffer', 'fill_nt', 'klenow',
         'contact_ligate', 'contact_ligase', 'contact_bsa', 'contact_buffer'),
        'Published PMC13645645 Methods line 275 and PDF p. 15, tissue preparation and on-slide contact ligation.',
    )
    g.declare_reviewed_scope(
        ('pre_tn5_wash', 'pre_tn5_wash_condition', 'tn5_a', 'tn5_b', 'tn5_rev',
         'tn5_enzyme', 'tn5_loading', 'transposome_prepare', 'transposome_aliquot', 'transposome_components',
         'tagment', 'tagment_buffer', 'tn5_stop', 'edta', 'tn5_wash', 'tn5_wash_condition'),
        'Published Methods and Supplemental Table 1, plus Diagenode C01070010 transposome '
        'assembly guide. Donor 19-mer duplex is supported; historical loaded occupancy remains unresolved.',
    )
    g.declare_reviewed_scope(
        ('barcode_a', 'barcode_a_conditions', 'barcode_a_ligase', 'barcode_a_plate',
         'barcode_a_wash', 'barcode_a_wash_condition', 'barcode_b', 'barcode_b_conditions',
         'barcode_b_ligase', 'barcode_b_plate', 'barcode_b_wash', 'barcode_b_wash_condition',
         'roi_lyse', 'roi_buffer', 'pk', 'collect_lysate', 'reverse_crosslink', 'reverse_program',
         'dna_purify', 'dna_purify_condition', 'biotin_capture', 't1', 'capture_buffer',
         't1_wash', 't1_wash_condition', 'pcr_beads', 'p5_primer', 'i7_primer',
         'pcr', 'pcr_clean', 'pcr_clean_condition', 'q5_stock', 'q5_components'),
        'Published Methods, spatial barcoding and final library preparation, and Supplemental '
        'Tables 1–2. Native barcode junctions, primer contacts and sample indexes remain unresolved.',
    )
    g.add_source_item(SourceItem(
        'printed_reagent_descriptors', 'Native prewash formulation and contact-library geometry',
        'The original PDF p. 15 states 36 µL of 10% SDS. The prewash gives stock '
        'concentrations without component volumes. The assembled transposome population, '
        'barcoded substrate junctions and study-specific primer occupancy remain open.',
    ))
    g.cover_source_item(SourceCoverage('printed_reagent_descriptors', 'modelled', 'pre_tn5_wash', reason=(
        'Reviewed 2026-12-20: Methods line 275 (JATS) and PDF p. 15 both print 36 µL of 10% SDS; no '
        'other authoritative source conflicts, so the printed value is kept without repair. The '
        'prewash lists stock strengths without volumes; it is drawn as a wash with its formulation '
        'stated as open, and it does not change the retained DNA. The Diagenode C01070010 datasheet '
        'and assembly guide, Supplementary Tables 1-2 and the author splitter were read; the '
        'transposome, spatial-barcode junctions and N501/N701 contacts are labelled inferences.')))
    return g

def retained_route(graph):
    from chemdraw import MolecularState, Workflow, workflow_panel

    start = graph.materials['pcr_beads_selected']
    workflow = Workflow(MolecularState('Captured spatially barcoded contact DNA',
                                        tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('after_opening_hold', 'Expose terminal primer contacts on the selected bead-bound duplex',
         'The inferred example retains complementary Tn5ME-A and barcode B intervals. '
         'The internal contact and spatial-barcode junctions remain open.'),
        ('pcr_product', 'Copy the retained contact fragment and add both sequencing arms',
         'The N701-initiated strand supplies the N501 site for the other copy. The terminal '
         'sequence and index regions derive from the two listed primer examples.'),
        ('joint_library', 'Recover one library for contact and accessibility measurements',
         'The retained duplex supplies both genomic segments and the spatial barcodes. '
         'The exact native primer occupancy and sample index remain open.'),
    ):
        output = graph.materials[key]
        workflow.react(title, output.state.rows(), name=title, note=caption)
    return workflow_panel(workflow)


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['joint_library']
    title = "Spatial-ATAC-Hi-C"
    return "\n".join((
        head(title),
        '<main class="wrap"' + (' data-protocol-complete="true"' if graph.publishable else '') + f'><h1>{title}</h1>',
        '<p><a href="01_spatial-atac-hi-c.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>A single paired-end DNA library supplies both contact and accessibility measurements. '
        'The two genomic mates carry the contact information. The accessibility analysis '
        'uses the aligned genomic fragments, assigned to spatial locations by barcodes A and B.</p>',
        read_spec_table(tuple(read_spec(read, plan.read_lengths[read], plan.read_uses[read], 'include')
                              for read in plan.acquired_roles), plan.limitation),
        "<h2>Captured spatial DNA to the joint library</h2>", retained_route(graph),
        '<details><summary>Mouse-brain sequencing archive</summary>',
        '<ul>' + ''.join(f'<li><a href="https://www.ncbi.nlm.nih.gov/sra/{experiment}">'
                         f'Mouse brain {replicate}</a> contains {", ".join(runs)}.</li>'
                         for replicate, experiment, runs in MOUSE_BRAIN_ARCHIVE)
        + '</ul></details>',
        '<details><summary>Spatial ligation, capture and library preparation</summary>',
        info("The 200 µL prewash lists stock concentrations without component volumes. "
             "The final formulation remains open."),
        workflow_panel(workflow_from_protocol_graph(graph, "joint_library",
                                                    stop_steps={"contact_ligate"})), '</details>',
        '<details><summary>Native chromatin fragmentation and contact ligation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "contact_ligate_product")), '</details>',
        '<details><summary>Separate Diagenode transposome preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "transposome_aliquot_selected")), '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</main>',
    ))


def selftest():
    import xml.etree.ElementTree as ET

    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();transposome_duplex('A');transposome_duplex('B')
    c('Contactligationbeforetransposition',g.steps['pre_tn5_wash'].inputs[0].material,'contact_ligate_product');c('Transposition uses both contributions from the same selected stock',
        (tuple(port.material for port in g.steps['tagment'].inputs[1:3]),
         g.steps['transposome_components'].inputs[0].material),
        (('loaded_transposase', 'loaded_oligos'), 'transposome_aliquot_selected'));c('BarcodeBfollowsphysicalAworkup',g.steps['barcode_b'].inputs[0].material,'barcode_a_wash_kept');c('WholeROIlysisfollowsbothaxes',g.steps['roi_lyse'].inputs[0].material,'barcode_b_wash_kept');c('Opening hold uses selected 10 µL',g.steps['initial_extension'].inputs[0].material,'pcr_beads_selected');c('PCR consumes the preparation after the hold',g.steps['pcr'].inputs[0].material,'after_opening_hold');c('Retains20ulstock',g.terminals['pcr_beads_remainder'].disposition,Disposition.UNRESOLVED);c('OneactualQ5physicalstock',g.steps['q5_components'].inputs[0].material,'q5_stock');c('PCR uses all component contributions retained from the opening hold',
        tuple(port.material for port in g.steps['pcr'].inputs[1:]),
        tuple(g.steps['initial_extension'].outputs[1:]));c('Onephysicaljointlibrary',set(g.sequencing),{'joint_library'})
    root=sources_root()/Path(__file__).resolve().parents[1].name;p=root/'s41592-026-03217-4_supp_41592_2026_3217_MOESM1_ESM.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1038/s41592-026-03217-4')):
        t=''.join(p.read_text().split())
        for k,seq in WHOLE_SOURCE.items():c('Originalwholemodifiedordering '+k,seq in t,True)
    p=root/'s41592-026-03217-4_PMC13645645.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1038/s41592-026-03217-4')):
        t=''.join(p.read_text().split());c('Actual30ulbeadstock','resuspendedin30μlofEBbuffer'in t or'resuspendedin30µlofEBbuffer'in t,True)
    geometry = g.steps['pcr'].geometry
    c('Both primer contacts use the actual selected DNA state after the hold',
      (geometry.template is g.materials['after_opening_hold'].state, len(geometry.bindings())),
      (True, 2))
    for replicate, experiment, expected in MOUSE_BRAIN_ARCHIVE:
        archive = Source(root / f'sra-{experiment}-full.xml', f'Official SRA mouse brain {replicate}')
        if have(c, archive):
            record = ET.parse(archive.path)
            runs = record.findall('.//RUN')
            c(f'{replicate} experiment lists the two matched runs in its SINGLE layout',
              (tuple(run.get('accession') for run in runs),
               record.find('.//LIBRARY_LAYOUT/SINGLE') is not None), (expected, True))
            c(f'{replicate} run files and statistics retain both variable mates',
              all(len(run.findall('./Statistics/Read')) == 2 and
                  all(float(stat.get('stdev')) > 0 for stat in run.findall('./Statistics/Read')) and
                  {file.get('filename').rsplit('_', 1)[-1] for file in run.findall('./SRAFiles/SRAFile')
                   if file.get('supertype') == 'Original'} == {'R1.fastq.gz', 'R2.fastq.gz'}
                  for run in runs), True)
    c('Reviewed selected route is publishable',g.publication_problems(),[])
    c('Finished page carries the completion marker','data-protocol-complete="true"' in render_page(),True);c.report()
if __name__=='__main__':selftest()
