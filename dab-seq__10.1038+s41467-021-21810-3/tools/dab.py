"""Published DAb-seq patient branch; source-local capture sites, not a Tapestri recipe."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
import illumina as il
import nextera as nx
from chemdraw import (Construct, Scene, Segment, feature, complement_segments, revcomp,
                     panel, protocol_graph_panels, workflow_from_protocol_graph, workflow_panel)
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SequencingPlan, Terminal, Disposition
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from page import head, info

PAGE_FILE='dab.html'
SOURCE='https://doi.org/10.1038/s41467-021-21810-3; published Methods and Supplementary Tables1/2/6'
ANALYSIS_RELEASE='https://github.com/AbateLab/DAb-seq/tree/d6502b3b5c3634ce6f004d140c72d12c2e4e791f'
TAG_PREFIX='GGCTTGTTGTGATTCGACGA'
TAG_SITE='AAGCTTGTTTCTGTGCACTGAG'
RUNX4_WRITTEN='CTCAGTGCACAGAAACAAG*C*T*T'
RUNX4=RUNX4_WRITTEN.replace('*','')
CAPTURE_WRITTEN='/5Biosg/GGCTTGTTGTGATTCGACGA/3C6/'
TAG_WRITTEN='/5AzideN/GGCTTGTTGTGATTCGACGATNNNNN[barcode]NNNNNAAGCTTGTTTCTGTGCACTGAG'
CD3='AACGCTTC'
READ1='GCCTGTCCGCGGAAGCAGTGGTATCAACGCAGAGTAG'
P5_ARM='GCCTGTCCGCGGAAGCAGTGGTATCAACGCAG'
P5_INDEX1=il.P5+'TAGATCGC'+P5_ARM
AB_P7_INDEX1_WRITTEN=il.P7+'TACTACGC'+'GTGACTGGAGTTCCTTGGCACCCGAGAATTCCAGGCTTGTTGTGATTCG*A*C*G'
AB_P7_INDEX1=AB_P7_INDEX1_WRITTEN.replace('*','')

# Source Table2 splits a single molecular identifier around an antibody barcode.
def tag():
    return Construct([
        Segment('5prime prefix',TAG_PREFIX),Segment('prefix boundary T','T'),
        Segment('left UMI half','N'*5,'umi',placeholder=True,
            feature=feature('dab.umi.left','umi','random',group='dab.umi',part='left')),
        Segment('antibody identity','[barcode]','cbc',placeholder=True,length_bp=8,feature=feature('dab.antibody','feature_barcode','whitelist',whitelist=SOURCE+';Table2')),
        Segment('right UMI half','N'*5,'umi',placeholder=True,
            feature=feature('dab.umi.right','umi','random',group='dab.umi',part='right')),
        Segment('RUNX1 capture site',TAG_SITE)],name='Published Table2 antibody-tag pool pattern; UMI halves unspecified')

def runx_binding():
    sc=Scene();sc.strand('tag',list(tag()),label='input antibody tag')
    primer=[Segment('RUNX1_4 primer site',RUNX4,note=RUNX4_WRITTEN)]
    sc.anneal('primer',primer,to='tag',pair=('RUNX1_4 primer site','RUNX1 capture site'),label='bead primer site')
    sc.note('primer','Binding site only: the full5prime barcode/handle extension is not drawn. Three source phosphorothioate bonds remain in the written oligo record')
    return sc

def capture_binding():
    sc=Scene();sc.strand('copied_tag',complement_segments(list(tag())),label='PCR-copied tag strand')
    sc.anneal('probe',[Segment('capture probe',TAG_PREFIX)],to='copied_tag',
        pair=('capture probe',"5prime prefix'"),label='capture oligo',mod5='biotin',mod3='C6 spacer')
    sc.note('probe','Probe anneals to the synthesized complementary tag strand after denaturation; it is not a PCR primer')
    return sc

# Supplementary Table 1: every reverse panel primer carries this printed 5' adapter
# (it equals the Nextera S7 handle plus mosaic end); RUNX1_3 is a representative
# printed forward/reverse pair whose reverse primer stays in the pool.
REVERSE_ADAPTER='GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG'
RUNX3_FORWARD_WRITTEN='AGTGGGCTCCATCTGGTAC*T*T*A'
RUNX3_FORWARD=RUNX3_FORWARD_WRITTEN.replace('*','')
RUNX3_REVERSE='CCACAATAGGACATCGGCAGAAA'
if REVERSE_ADAPTER != nx.S7 + nx.ME:
    raise AssertionError('printed reverse-primer adapter is no longer Nextera S7 + ME')


def dna_library_template():
    scene = Scene()
    scene.strand('dna',[
        Segment('bead handle and cell barcode',
                '[Tapestri V1 bead handle and cell barcode; not printed by Mission Bio]',
                placeholder=True, feature=feature('dab.cell.dna', 'cell_barcode', 'unknown')),
        Segment('RUNX1_3 forward primer', RUNX3_FORWARD, note=RUNX3_FORWARD_WRITTEN),
        Segment('RUNX1_3 genomic target', 'X' * 20, placeholder=True),
        Segment('RUNX1_3 reverse primer complement', revcomp(RUNX3_REVERSE)),
        Segment('reverse-primer adapter complement', revcomp(REVERSE_ADAPTER), 's7'),
    ], label='Representative barcoded RUNX1_3 panel amplicon (top strand)')
    return scene



def _cleanup(g,key,template,reagent,label,kind=K.MOLECULAR):
    beads=g.input(key+'_reagent',reagent,K.SELECTION)
    retained=g.product(key+'_kept',label,kind,state=template.state)
    waste=g.product(key+'_waste','Unretained '+key.replace('_',' ')+' material',K.WASTE)
    g.react(key,key.replace('_',' '),S.CLEANUP,
        ((template,R.TEMPLATE),(beads,R.SELECTION)),(retained,waste))
    g.discard(waste,'Removed at this source-declared recovery/wash step')
    return retained

def _inventory(g,key,label,items):
    stock=g.input(key,label,K.MOLECULAR)
    components=tuple(g.product(key+'_'+suffix,title,kind) for suffix,title,kind in items)
    g.react(key+'_components','Expose source inventory: '+label,S.GENERIC,((stock,R.TEMPLATE),),components,
        changes_molecule=False,reason='Co-present inventory views of the same actual named supply, not fresh duplicate stocks or a physical separation. Aggregate reaction allocations/whole formulations remain unassigned.')
    return components


def protocol_graph():
    g=ProtocolGraph('DAb-seq — patient DNA and antibody libraries',authority=SOURCE,representation='published_instance')
    cells=g.input('cells','Patient mononuclear cells prepared for staining',K.BIOLOGICAL,primary=True)
    tags=g.input('antibody_conjugates','Prepared antibody-DNA panel; source5azide click chemistry precedes this input, residual adduct geometry unassembled',K.OLIGO,state=tag())
    block=g.input('blocking_supply','Actualseparate10uLFcblocking solution supply',K.MOLECULAR)
    dextran=g.input('blocking_dextran','Actualseparate4uL1percentdextransulfate supply',K.MOLECULAR)
    salmon=g.input('blocking_dna','Actualseparate4uL10mg/mlsalmon spermDNA supply',K.MOLECULAR)
    stained=g.product('stained','Source antibody-DNA-stained patient cells',K.MOLECULAR)
    g.react('stain','Block10min and stain30min on ice',S.BINDING,((cells,R.TEMPLATE),(tags,R.STRUCTURAL),(block,R.STRUCTURAL),(dextran,R.STRUCTURAL),(salmon,R.STRUCTURAL)),(stained,))
    wash=g.input('staining_washes_reagent','ActualPBS5percentFBS washsolution; proteincomposition/carryover unassigned',K.MOLECULAR)
    wash_program=g.input('staining_wash_conditions','Sourcefive rounds5mlwash,400gx4min; finalCellBufferresuspension3Mcells/ml',K.CONDITION)
    washed=g.product('staining_washes_kept','Sourcewashed stainedcells; residualFBS/othermaterial unassigned',K.MOLECULAR)
    wash_waste=g.product('staining_washes_waste','Removed excessantibody/washsolution and pelleting losses',K.WASTE)
    g.react('staining_washes','Sourcefivecellwash rounds and resuspension',S.CLEANUP,((stained,R.TEMPLATE),(wash,R.STRUCTURAL),(wash_program,R.CONDITION)),(washed,wash_waste));g.discard(wash_waste,'Sourcepelleting/washsupernatants, not purification by hypotheticalbeads.')
    protease,detergent,lysisbuffer=_inventory(g,'lysis_supply','Actualsource AMLV1 lysisbuffer supply',(
        ('protease','Protease component of same source lysis supply',K.CATALYST),('detergent','Milddetergent component of same source lysis supply',K.MOLECULAR),('buffer','Other lysisbuffer components unassembled',K.CONDITION)))
    oil1=g.input('lysis_oil','Source first-stage droplet continuous phase; formulation/dose unassembled',K.CONDITION)
    droplet1=g.product('lysis_droplets','Aggregate first-stage cell/lysis droplets; occupancy unassigned',K.MOLECULAR)
    phase1=g.product('lysis_phase','First-stage continuous phase; remains with emulsion through transfer',K.MOLECULAR)
    g.react('encapsulate_lysis','Firstencapsulation: cells and source lysis supplies',S.PARTITION,
        ((washed,R.TEMPLATE),(protease,R.CATALYST),(detergent,R.STRUCTURAL),(lysisbuffer,R.CONDITION),(oil1,R.CONDITION)),(droplet1,phase1),changes_molecule=False)
    lysate=g.product('lysate','Source lysed-cell droplet contents; protein digestion products/copresent material unassembled',K.MOLECULAR)
    g.react('lysis','Digest cellular proteins50C1h within first-stage droplets',S.DEPROTEINIZATION,((droplet1,R.TEMPLATE),(protease,R.CATALYST),(detergent,R.STRUCTURAL)),(lysate,))
    heat=g.input('heat','Source80C10min',K.CONDITION)
    inactive=g.product('inactivated','Lysed-cell droplets with protease heat-inactivated',K.MOLECULAR)
    g.react('heat_inactivate','Heat-inactivate protease before barcoding module',S.THERMAL_TREATMENT,((lysate,R.TEMPLATE),(heat,R.CONDITION)),(inactive,))
    beads=g.input('barcoded_beads','Actual AMLV1 loaded hydrogel-bead stock; sourceforward cores includingRUNX1_4, fullbarcodehandle/wholepolymers unassembled',K.MOLECULAR)
    reverse=g.input('reverse_panel','Supplementary Table 1 reverse primer pool without RUNX1_4 reverse; RUNX1_3 member shown',K.OLIGO,
                    state=Construct((Segment('printed reverse-primer 5′ adapter',REVERSE_ADAPTER,'s7',inferred=True,
                                             note='Printed once above Supplementary Table 1; joined to each listed reverse primer'),
                                     Segment('RUNX1_3 reverse primer',RUNX3_REVERSE)),
                                    name='Representative reverse panel primer (5′ adapter + RUNX1_3)'))
    enzyme,nts,buffer=_inventory(g,'polymerase','Actual MissionBio barcoding polymerasemixture; allocations among source8tubes unassigned',(
        ('enzyme','Polymerase component of same barcoding supply',K.CATALYST),('nt','Nucleotide component of same barcoding supply',K.MOLECULAR),('buffer','Buffer component of same barcoding supply',K.CONDITION)))
    oil2=g.input('barcoding_oil','Source second-stage droplet oil; exact formulation/dose unassigned',K.CONDITION)
    droplet2=g.product('barcoding_droplets','Aggregate source second-stage lysate/bead/PCR droplets',K.MOLECULAR)
    phase2=g.product('barcoding_phase','Co-present second-stage continuous phase',K.MOLECULAR)
    g.react('encapsulate_barcoding','Secondencapsulation: lysed-cell droplets and barcoding supplies',S.PARTITION,
        ((inactive,R.TEMPLATE),(phase1,R.TEMPLATE),(beads,R.STRUCTURAL),(reverse,R.STRUCTURAL),(enzyme,R.CATALYST),(nts,R.STRUCTURAL),(buffer,R.CONDITION),(oil2,R.CONDITION)),(droplet2,phase2),changes_molecule=False,
        reason='Actual second microfluidic stage. Components are co-present views of the same supplies, not fresh additions to sealed tubes. Whole bead/primer designs and occupancy unassembled.')
    # Source has eight technical PCR tubes, not eight invented cells/patients.
    tube_keys=('p1a','p1b','p2a','p2b','p3a','p3b','p4a','p4b')
    tubes={key:g.product(key+'_tube','Anonymous technical PCRtube slot '+key+'; emulsion contents/volume unassigned',K.MOLECULAR) for key in tube_keys}
    g.react('distribute_tubes','Distribute barcoding emulsion into source eight PCRtubes',S.SPLIT,((droplet2,R.TEMPLATE),(phase2,R.TEMPLATE)),tuple(tubes.values()),changes_molecule=False)
    uv=g.input('uv','Source8minUV BlakRayXX15L',K.CONDITION)
    joint_program=g.input('joint_program','Source95C10min;20x95C30s/72C10s/61C4min/72C30s;72C2min;4Chold',K.CONDITION)
    amplified={}
    runx_source = ("Published PMC7952600 Methods, Microfluidic single-cell DNA genotyping and "
                   "antibody capture; Supplementary Tables 1 and 2, RUNX1_4 and reporter order")
    tag_template = Scene()
    tag_template.strand('antibody reporter', tag().segments, label='Selected antibody reporter DNA')
    tag_template.strand('other droplet templates', [
        Segment('Genomic and other template classes', '[other lysate DNA]', placeholder=True),
    ])
    runx_primer = Construct([
        Segment('Unassigned 5′ handle and barcode', '[cell barcode and handle]', placeholder=True,
                feature=feature('dab.cell', 'cell_barcode', 'unknown')),
        Segment('RUNX1_4 3′ arm', RUNX4, note=RUNX4_WRITTEN),
    ], name='One represented RUNX1_4 forward primer in the released panel')
    for key in tube_keys:
        primer=g.product(key+'_released_primers','Co-present released forward primer panel in '+key,
                         K.OLIGO,state=runx_primer,source=runx_source)
        material=g.product(key+'_photoreleased','Copresent lysate/matrix material after primer release in '+key,
                           K.MOLECULAR,state=tag_template,source=runx_source)
        g.react(key+'_photorelease','Light releases the bead primers',S.CHEMICAL_CONVERSION,((tubes[key],R.TEMPLATE),(uv,R.CONDITION)),(primer,material))
        out=g.product(key+'_amplicons','Joint DNA/tag amplicon classes in technicaltube '+key,K.MOLECULAR)
        g.react(key+'_joint_pcr','Genomic amplicons and antibody-tag copies acquire the droplet barcode',S.PCR,
            ((material,R.TEMPLATE),(primer,R.STRUCTURAL),(reverse,R.STRUCTURAL),(enzyme,R.CATALYST),(nts,R.STRUCTURAL),(buffer,R.CONDITION),(joint_program,R.CONDITION)),(out,),
            source=runx_source,geometry=StrandPCRGeometry(
                material.state, (PCRStrandContact('antibody reporter', primer.id, primer.state,
                                                   len(RUNX4)),),
                'The released RUNX1_4 forward 3′ arm pairs to one antibody reporter. The '
                'authors removed the matching RUNX1_4 reverse primer from the reverse pool, '
                'so this forward primer copies the reporter. The other printed panel pairs '
                '(Supplementary Table 1) amplify genomic targets in the same droplet.',
                template_id=material.id))
        amplified[key]=out
    probe_scene=Scene();probe_scene.strand('capture',[Segment('capture probe',TAG_PREFIX)],mod5='biotin',mod3='C6 spacer')
    probe=g.input('capture_probe','Actualsource /5Biosg/.../3C6/ probe supply;0.6uM in antibody fraction before denaturation',K.OLIGO,state=probe_scene)
    streptavidin=g.input('streptavidin','Actual10uLprewashedstreptavidinbeads perrecoverypool; prepared reagent interface, washdetails outside scope',K.SELECTION)
    capture_condition=g.input('capture_condition','Incubate with prewashed beads at room temperature for 15 minutes',K.CONDITION)
    denature=g.input('denature','95 °C for 5 minutes',K.CONDITION)
    p5=g.input('p5','ActualsourcecustomP5primer family; sample memberunassigned',K.OLIGO,state=Construct((Segment('P5',il.P5),Segment('unassignedsourcei5member','N'*8,placeholder=True,feature=feature('dab.sample.i5','sample_index','unknown')),Segment('customP5arm',P5_ARM))))
    dp7=g.input('dna_p7','Nextera N7XX index primer (standard Nextera, inferred; member per library not reported)',K.OLIGO,
                state=Construct((Segment('P7',il.P7,inferred=True),
                                 Segment('N7XX i7 index','N'*8,placeholder=True,inferred=True,
                                         feature=feature('dab.sample.dna.i7','sample_index','unknown')),
                                 Segment('S7 arm',nx.S7,inferred=True))),inferred=True)
    ap7=g.input('antibody_p7','ActualsourceantibodyP7family; samplememberunassigned, terminalPSbonds sourcequalified',K.OLIGO,state=Construct((Segment('P7',il.P7),Segment('unassignedsourceantibodyi7member','N'*8,placeholder=True,feature=feature('dab.sample.antibody.i7','sample_index','unknown')),Segment('AbP7arm',AB_P7_INDEX1[len(il.P7)+8:],note=AB_P7_INDEX1_WRITTEN))))
    amplification_source = 'Published DAb-seq Methods, Recovery and cleanup, PMC7952600 line 164'
    programs = {
        assay: g.input(
            assay + '_library_program',
            f'95 °C for 3 min, then {cycles} cycles of 98 °C for 20 s, 62 °C for 20 s and '
            '72 °C for 45 s, then 72 °C for 2 min and hold at 4 °C',
            K.CONDITION, source=amplification_source,
        )
        for assay, cycles in (('dna', 10), ('antibody', 20))
    }
    g.declare_reviewed_scope(tuple(program.id for program in programs.values()), amplification_source)
    phix=g.input('phix','ActualsourcePhiXcontrolDNA, source20percent sequencing spike-in; fraction convention/allocations unassigned',K.LIBRARY)
    dna_plan=SequencingPlan(acquired_roles=('Read 1','Read 2','Index 1 (i7)','Index 2 (i5)'),read_lengths={'Read 1':150,'Read 2':150},
        read_uses={'Read 1': 'extract_then_include', 'Read 2': 'include',
                   'Index 1 (i7)': 'demultiplex', 'Index 2 (i5)': 'demultiplex'}, limitation='Patient DNA: NovaSeq6000SP2x150, dualindex/customRead1. Terminal streams are library contributions, not a claim of four independent runs; run-grouping, indexmask and fullstrand/landing geometry unassembled.')
    ab_plan=SequencingPlan(acquired_roles=('Read 1','Read 2','Index 1 (i7)','Index 2 (i5)'),read_lengths={'Read 1':38,'Read 2':39},
        read_uses={'Read 1': 'extract', 'Read 2': 'extract',
                   'Index 1 (i7)': 'demultiplex', 'Index 2 (i5)': 'demultiplex'}, limitation='Patient antibody: NextSeq550Read1=38/Read2=39, dualindex/customRead1; CBCinRead1, Ab8/splitUMI10inRead2. Contributions remain distinct from DNAassay; run-grouping/fullprimer/cyclespans unassembled.')
    for pair in ('p1','p2','p3','p4'):
        joined=g.product(pair+'_paired','Sourcepairedtechnicaltube material '+pair,K.MOLECULAR)
        g.react(pair+'_pool','Pool two technical PCRtubes as one source recoverypair',S.POOL,((amplified[pair+'a'],R.TEMPLATE),(amplified[pair+'b'],R.TEMPLATE)),(joined,),changes_molecule=False,
            reason='Anonymous slots are named by pair membership, not patient or experimental tube IDs. Four independent paired pools; no all-eight pooling followed by splitting.')
        extraction_agent = g.input(pair + '_recover_reagent', 'Mission Bio Extraction Agent',
                                   K.CONDITION)
        extracted = g.product(pair + '_extraction_mix', 'Paired material treated with Extraction Agent',
                              K.MOLECULAR)
        g.react(pair + '_treat_emulsion', 'Treat pooled barcoding droplets with Extraction Agent',
                S.EXTRACTION, ((joined, R.TEMPLATE), (extraction_agent, R.CONDITION)),
                (extracted,), changes_molecule=False)
        water = g.input(pair + '_recovery_water', 'Water added after Extraction Agent', K.CONDITION)
        rec = g.product(pair + '_recover_kept', 'Transferred aqueous DNA and antibody-tag fraction',
                        K.MOLECULAR)
        residue = g.product(pair + '_recover_waste', 'Material left in the extraction tube', K.WASTE)
        g.react(pair + '_recover', 'Add water and transfer the aqueous fraction to a LoBind tube',
                S.EXTRACTION, ((extracted, R.TEMPLATE), (water, R.CONDITION)), (rec, residue),
                changes_molecule=False)
        g.discard(residue, 'Excluded by aqueous-phase transfer; composition unassigned.')
        selection=g.input(pair+'_size_beads','Actual0.75xAMPureXP perrecoveredpair',K.SELECTION)
        dna=g.product(pair+'_dna_beads','SourceDNApanel fraction bound to beads',K.MOLECULAR)
        protein=g.product(pair+'_protein_supernatant','Source short antibody fraction retained in supernatant',K.MOLECULAR)
        g.react(pair+'_size_split','Genomic products bind beads and short tags remain in the supernatant',S.SPLIT,((rec,R.TEMPLATE),(selection,R.SELECTION)),(dna,protein))
        dna=_cleanup(g,pair+'_dna_wash',dna,'Source two80percentEtOHwashes, elute30uLwater','Source30uL DNApanel eluate')
        dna_qc_scope = ('DAb-seq detailed protocol v2, DOI 10.17504/protocols.io.bn4ymgxw, '
                        'step 27; published Methods, DNA-panel library PCR input')
        dna_measurement = g.product(pair + '_dna_input_qc',
                                    'Pre-PCR DNA panel aliquot for Qubit dsDNA HS quantification',
                                    K.QC)
        measured_dna = g.product(pair + '_measured_dna_stock',
                                 'Unassayed DNA panel eluate after quantification allocation',
                                 K.MOLECULAR)
        g.react(pair + '_allocate_dna_input_qc', 'Reserve a DNA panel aliquot for Qubit before library PCR',
                S.SPLIT, ((dna, R.TEMPLATE),), (dna_measurement, measured_dna),
                changes_molecule=False, source=dna_qc_scope)
        qubit = g.input(pair + '_dna_input_qubit', 'Qubit dsDNA HS assay', K.CONDITION,
                        source=dna_qc_scope)
        measured = g.product(pair + '_dna_input_assayed', 'Independent analyzed DNA input aliquot', K.QC)
        concentration = g.product(pair + '_dna_input_concentration', 'Measured DNA eluate concentration',
                                  K.CONDITION)
        g.react(pair + '_measure_dna_input_qc', 'Measure DNA concentration for indexing input allocation',
                S.GENERIC, ((dna_measurement,R.TEMPLATE),(qubit,R.CONDITION)), (measured,concentration),
                changes_molecule=False, source=dna_qc_scope)
        g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Independent analytical material.'))
        dna = measured_dna
        g.declare_reviewed_scope((pair + '_allocate_dna_input_qc',qubit.id,pair + '_measure_dna_input_qc'),
                                 dna_qc_scope)
        capture_source = 'Published Methods, single-cell DNA amplicon and antibody tag sequencing library preparation'
        premix = g.product(pair + '_probe_mix', 'Antibody-fraction material after capture probe addition',
                           K.MOLECULAR)
        mixed_probe = g.product(pair + '_mixed_probe', 'Capture oligo present in this antibody fraction',
                                K.OLIGO, state=probe.state)
        g.react(pair + '_add_probe', 'Add capture probe to the retained antibody fraction', S.GENERIC,
                ((protein, R.TEMPLATE), (probe, R.STRUCTURAL)), (premix, mixed_probe),
                changes_molecule=False, source=capture_source)
        single = g.product(pair + '_denatured', 'Denatured antibody products', K.MOLECULAR)
        heated_probe = g.product(pair + '_heated_probe', 'Capture oligo carried through denaturation',
                                 K.OLIGO, state=mixed_probe.state)
        g.react(pair + '_denature', 'Heat the antibody products and capture probe', S.THERMAL_TREATMENT,
                ((premix, R.TEMPLATE), (mixed_probe, R.STRUCTURAL), (denature, R.CONDITION)),
                (single, heated_probe), source=capture_source)
        hybrid = g.product(pair + '_hybrid', 'Capture interface on complementary tag copy',
                           K.MOLECULAR, state=capture_binding())
        g.react(pair + '_hybridize', 'The capture probe binds the complementary tag strand',
                S.HYBRIDIZATION, ((single, R.TEMPLATE), (heated_probe, R.STRUCTURAL)),
                (hybrid,), source=capture_source)
        bound=g.product(pair+'_captured', 'Magnetically isolated bead-bound antibody products',
                        K.MOLECULAR, state=hybrid.state)
        reject=g.product(pair+'_capture_waste', 'Unbound antibody-fraction liquid',K.WASTE)
        g.react(pair+'_capture', 'Streptavidin beads retain the probe-bound antibody tags',
                S.AFFINITY_CAPTURE,
                ((hybrid,R.TEMPLATE),(streptavidin,R.SELECTION),(capture_condition,R.CONDITION)),
                (bound,reject))
        g.discard(reject, 'Removed during magnetic isolation')
        wash=g.input(pair+'_capture_wash', 'Two PBS washes followed by resuspension in water', K.CONDITION)
        ab=g.product(pair+'_washed_capture', 'Washed bead-bound antibody products resuspended in 30 µL water',
                     K.MOLECULAR, state=bound.state)
        wash_waste=g.product(pair+'_capture_wash_waste', 'Removed PBS washes and released material',K.WASTE)
        g.react(pair+'_wash_capture', 'Wash and resuspend the captured antibody products', S.CLEANUP,
                ((bound,R.TEMPLATE),(wash,R.CONDITION)),(ab,wash_waste),changes_molecule=False)
        g.discard(wash_waste, 'Removed during the two PBS washes')
        for assay,stock,primer,plan in (('dna',dna,dp7,dna_plan),('antibody',ab,ap7,ab_plan)):
            key=pair+'_'+assay
            template=g.product(key+'_template','Selected4ngDNA; template+water15uL, sourceeluateallocationvolumeunassigned' if assay=='dna' else 'Actual15uL beadbound antibodytemplate selectedfrom30uL',K.MOLECULAR,
                               state=dna_library_template() if assay=='dna' else stock.state)
            remainder=g.product(key+'_template_remainder','UntransferredDNAeluate; amount/volumeunassigned' if assay=='dna' else 'Untransferred15uL beadbound antibody stock',K.MOLECULAR)
            selection_inputs = ((stock,R.TEMPLATE),)
            if assay == 'dna':
                selection_inputs += ((concentration,R.CONDITION),)
            g.react(key+'_select_template','Select actualsource libraryPCRtemplate contribution',S.SPLIT,
                    selection_inputs,(template,remainder),changes_molecule=False)
            g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'DNA4ng in15uL does not mean15uLof30uLeluate. Antibody explicitly uses15uLof30uLbeadsuspension; retainedstockfateunassigned.'))
            libenz, libnts, libbuf = _inventory(
                g, key + '_library_mix', '25 µL Mission Bio Library Mix for this reaction', (
                    ('enzyme', 'Polymerase contribution in this Library Mix', K.CATALYST),
                    ('nt', 'Nucleotide contribution in this Library Mix', K.MOLECULAR),
                    ('buffer', 'Buffer contribution in this Library Mix', K.CONDITION),
                ))
            product_view = None
            if assay == 'antibody':
                product_view = Scene()
                product_view.strand(
                    'selected antibody tag interval', template.state.strands['copied_tag'].segs,
                    label='INFERRED — reporter-derived interval retained in an indexed antibody product',
                )
                product_view.note('selected antibody tag interval',
                                  'The source amplifies the captured tag before cleanup. '
                                  'The opposing P5 contact, actual selected indexes and complete product remain open.')
            product=g.product(key+'_pcr_product','Indexed '+assay+'PCRproduct for source recoverypair '+pair,
                              K.MOLECULAR,state=product_view)
            geometry = StrandPCRGeometry(
                template.state,
                (PCRStrandContact('dna', primer.id, primer.state, len(nx.S7)),),
                'INFERRED — the N7XX S7 arm pairs with the printed reverse-primer adapter carried '
                'by every panel amplicon. The custom P5 primer binds the Tapestri bead handle, '
                'whose sequence Mission Bio does not print.',
                template_id=template.id) if assay == 'dna' else None
            if assay == 'antibody':
                geometry = StrandPCRGeometry(
                    template.state,
                    (PCRStrandContact('copied_tag', primer.id, primer.state,
                                      len(TAG_PREFIX) - 1),),
                    'After PCR denaturation, the fixed antibody P7 3′ arm can prime the '
                    'captured complementary tag. The initial capture probe overlaps this '
                    'site. Its occupancy during PCR, the opposing P5 contact and the '
                    'selected index member remain open.',
                )
            g.react(key+'_library_pcr',f'Library PCR adds sample indexes to the {assay} products',S.PCR,
                ((template,R.TEMPLATE),(p5,R.STRUCTURAL),(primer,R.STRUCTURAL),(libenz,R.CATALYST),(libnts,R.STRUCTURAL),(libbuf,R.CONDITION),(programs[assay],R.CONDITION)),(product,),
                geometry=geometry)
            lib=_cleanup(g,key+'_final_cleanup',product,'Actual0.7xAMPureXP; elute12uLwater','Source12uL '+assay+'library eluate',K.LIBRARY)
            qc_source = 'Demaree et al. 2021, published library QC and sequencing, PMC7952600 JATS line 168'
            size_aliquot = g.product(key + '_size_aliquot', 'Bioanalyzer High Sensitivity DNA aliquot',
                                     K.QC, state=lib.state)
            quantity_aliquot = g.product(key + '_quantity_aliquot', 'Qubit quantification aliquot',
                                         K.QC, state=lib.state)
            retained = g.product(key + '_retained', 'Library stock retained after QC allocation',
                                 K.LIBRARY, state=lib.state)
            g.react(key + '_select_qc', 'Reserve separate sizing and quantification aliquots',
                    S.SPLIT, ((lib, R.TEMPLATE),), (size_aliquot, quantity_aliquot, retained),
                    changes_molecule=False)
            for name, aliquot, assay_supply, action, result in (
                ('size', size_aliquot, 'Agilent High Sensitivity DNA chip',
                 'Check the library size profile for primer dimers', 'Analytical size profile'),
                ('quantity', quantity_aliquot, 'Qubit 3.0 fluorometer',
                 'Quantify the library DNA', 'Analytical library quantity'),
            ):
                instrument = g.input(key + '_' + name + '_assay', assay_supply,
                                     K.CONDITION, source=qc_source)
                measured = g.product(key + '_' + name + '_qc', result, K.QC,
                                     state=aliquot.state)
                measure_step = key + '_measure_' + name
                g.react(measure_step, action, S.GENERIC,
                        ((aliquot, R.TEMPLATE), (instrument, R.CONDITION)), (measured,),
                        changes_molecule=False, source=qc_source)
                g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Separate analytical material.'))
                g.declare_reviewed_scope((instrument.id, measure_step), qc_source)
            contribution=g.product(key+'_contribution','Selected library-to-run contribution; volume/run-groupingunassigned',K.LIBRARY,state=retained.state)
            stock_rest=g.product(key+'_library_remainder','Untransferred library stock; amountunassigned',K.LIBRARY)
            g.react(key+'_select_contribution','Select library contribution for source assay run',S.SPLIT,((retained,R.TEMPLATE),),(contribution,stock_rest),changes_molecule=False)
            g.mark_terminal(Terminal(stock_rest.id,Disposition.UNRESOLVED,'Run-grouping across technical/patient libraries is unassigned; no whole-library consumption asserted.'))
            control_mix=g.product(key+'_control_mixture','Source20percentPhiX sequencing-mixture interface for selectedlibrary contribution',K.LIBRARY,state=contribution.state)
            g.react(key+'_control_mix','Include actualsourcePhiX control contribution',S.POOL,((contribution,R.TEMPLATE),(phix,R.TEMPLATE)),(control_mix,),changes_molecule=False,
                reason='Source20percentPhiX; fractionconvention/doses and groupingofsame-assaylibraries unassigned. Each terminal is acontributioninterface, not oneflowcell. PatientDNA/antibodyassays are never combined.')
            loading=g.product(key+'_loading','Selected final sequencing loadingaliquot',K.LIBRARY,state=control_mix.state)
            mix_rest=g.product(key+'_loading_remainder','Untransferred selected sequencingmixture; amountunassigned',K.LIBRARY)
            g.react(key+'_select_loading','Select loadingaliquot without consuming entire mixture',S.SPLIT,((control_mix,R.TEMPLATE),),(loading,mix_rest),changes_molecule=False)
            g.mark_terminal(Terminal(mix_rest.id,Disposition.UNRESOLVED,'Loading/residual volumes unassigned.'))
            g.sequence(loading,plan)
    # Independently curated source inventory: exact technical counts, not graph enumeration.
    g.declare_reviewed_scope((
        'blocking_dextran','blocking_dna','staining_wash_conditions','joint_program','cells','antibody_conjugates','blocking_supply','stain','staining_washes_reagent','staining_washes',
        'lysis_supply','lysis_supply_components','lysis_oil','encapsulate_lysis','lysis','heat','heat_inactivate',
        'barcoded_beads','reverse_panel','polymerase','polymerase_components','barcoding_oil','encapsulate_barcoding','distribute_tubes','uv',
        'capture_probe','streptavidin','capture_condition','denature','p5','dna_p7','antibody_p7','phix',
    )+tuple(key+suffix for key in ('p1a','p1b','p2a','p2b','p3a','p3b','p4a','p4b') for suffix in ('_photorelease','_joint_pcr'))
     +tuple(pair+suffix for pair in ('p1','p2','p3','p4') for suffix in ('_pool','_recover_reagent','_treat_emulsion','_recovery_water','_recover','_size_beads','_size_split','_dna_wash_reagent','_dna_wash','_add_probe','_denature','_hybridize','_capture','_capture_wash','_wash_capture'))
     +tuple(pair+'_'+assay+suffix for pair in ('p1','p2','p3','p4') for assay in ('dna','antibody') for suffix in ('_select_template','_template_remainder','_library_mix','_library_mix_components','_library_pcr','_final_cleanup_reagent','_final_cleanup','_select_qc','_size_qc','_quantity_qc','_select_contribution','_library_remainder','_control_mix','_select_loading','_loading_remainder','_loading')),SOURCE)
    return g.require_publishable()

def render_page():
    from protocol_views import assemble_page, OligoSection, OligoEntry
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    dna_plan = graph.sequencing['p1_dna_loading']
    antibody_plan = graph.sequencing['p1_antibody_loading']
    dna_content = {'Read 1': 'First mate and cell barcode', 'Read 2': 'Second genomic mate',
                   'Index 1 (i7)': 'Sample indexing', 'Index 2 (i5)': 'Sample indexing'}
    antibody_content = {**dna_content, 'Read 1': 'Cell barcode',
                        'Read 2': 'Antibody identity between two halves of one UMI'}

    def readout(plan, roles, instrument):
        return read_spec_table(
            (read_spec(role, plan.read_lengths.get(role), roles[role], plan.read_uses[role])
             for role in plan.acquired_roles), instrument,
        )

    antibody_library = graph.materials['p1_antibody_loading'].state
    return assemble_page(graph, (
        head('DAb-seq — patient DNA and antibody tags'),
        '<div class="wrap" data-protocol-complete="true"><h1>DAb-seq</h1>',
        '<p class="research-notes"><a href="01_dab_seq.html">Research notes</a></p>',
        info('<a href="https://doi.org/10.1038/s41467-021-21810-3">'
             'Published DAb-seq patient preparation and Supplementary Tables 1, 2 and 6</a>'),
        '<h2>Sequencing readout</h2>',
        '<p>Separate DNA and antibody-tag libraries use the same droplet cell barcode '
        'to connect genotypes and protein measurements in a cell.</p>',
        '<h3>Genomic DNA library</h3>',
        readout(dna_plan, dna_content, 'Patient DNA libraries on NovaSeq 6000 SP.'),
        '<h3>Antibody-tag library</h3>',
        readout(antibody_plan, antibody_content, 'Patient antibody-tag libraries on NextSeq 550.'),
        panel(antibody_library.rows(), caption='INFERRED — reporter-derived interval in the selected antibody library'),
        '<p>In the authors’ release, the antibody identity is at bases 6–13 of the '
        'handle-trimmed DAb-seq tag. Bases 1–5 and 14–18 form one UMI. '
        'The full library ends, exact raw-read offsets and index-cycle counts remain open. '
        f'<a href="{ANALYSIS_RELEASE}">Authors’ final analysis release</a></p>',
        '<h2>Shared barcoding, then separate library preparation</h2>',
        '<p>Cells lyse in the first droplet. In the barcoding droplets, the released '
        'RUNX1_4 forward primer can copy the antibody tag. Size selection places '
        'genomic products on beads and short antibody tags in the supernatant. '
        'Two technical PCR tubes feed each recovery.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'p1_antibody_pcr_product', stop_steps={'distribute_tubes'},
            omit_unchanged={'p1_wash_capture', 'p1_antibody_select_template'}),
            caption='From droplet barcoding through capture and indexed antibody-library PCR'),
        '<details><summary>Genomic library from the bead-bound fraction</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'p1_dna_pcr_product', stop_steps={'p1_size_split'}),
            caption='From the bead-bound fraction to the indexed genomic library'),
        '</details>',
        info('The detailed protocol labels its Mission Bio attachment PN 3354A1. The linked PDF '
             'prints PN 3354 C1 on p. 2. This page uses the published article and oligo tables '
             'for its depicted reaction settings. The A1-specific instructions remain open.'),
        '<details><summary>Full preparation, technical tube recoveries and QC</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '<details><summary>Tube allocation, reaction settings and read processing</summary>',
        '<p>The source distributes barcoded droplets into eight PCR tubes and pools them as '
        'four independent pairs. Slot names indicate pair membership. The eight sequencing '
        'contributions go to the two assays with the grouping of runs unassigned. Both assays '
        'use dual indexing, the custom Read 1 primer and the reported PhiX spike-in.</p>',
        '<p>A pre-PCR Qubit aliquot comes from each DNA eluate. The remaining eluate supplies '
        '4 ng of template for ten cycles of PCR. The reported 15 µL template volume includes '
        'water. The antibody PCR uses 15 µL of the bead-bound suspension and runs for twenty cycles.</p>',
        '<p>DNA analysis sorts the trimmed paired reads into per-cell FASTQs after barcode correction '
        'and aligns the genomic mates. The V1 parser extracts two eight-base pieces from the ends '
        'of the trimmed cell-barcode region. The published Methods specify Q20 for all UMI bases. '
        'The release’s example configuration uses Q15. The patient-run setting is unverified.</p>',
        '</details>',
        '<details><summary>Capture interfaces and source primer orders</summary>',
        panel(runx_binding().rows(), caption='RUNX1_4 3′ arm paired to the antibody reporter'),
        panel(capture_binding().rows(), caption='Biotinylated, C6-blocked probe bound to the copied tag'),
        OligoSection('Printed library-primer Index 1 examples', (
            OligoEntry('P5 Index 1 reference', (Segment('P5Index1', P5_INDEX1),)),
            OligoEntry('Antibody P7 Index 1 reference',
                       (Segment('AbP7Index1', AB_P7_INDEX1, note=AB_P7_INDEX1_WRITTEN),),
                       mods='last three phosphorothioate bonds, source orders in the notes'),
            OligoEntry('Custom Read 1', (Segment('CustomRead1', READ1),)),
        ), note_html='Supplementary Table 6 prints 16 P5 and 4 antibody P7 index primers but does not '
                     'map members to patient libraries. Mission Bio does not print the Tapestri V1 '
                     'bead handle and cell-barcode oligo.'),
        '</details></div>',
    ))


def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('Four actual paired recoveries retain separate DNA and antibody contributions',len(g.sequencing),8)
    c('Tag capture selects complementary copy, not input polarity',revcomp(RUNX4),TAG_SITE)
    c('C6-blocked capture oligo is not a library-PCR primer',any(p.material=='capture_probe' and p.role is R.STRUCTURAL
        for key in (pair+'_'+assay+'_library_pcr' for pair in ('p1','p2','p3','p4') for assay in ('dna','antibody')) for p in g.steps[key].inputs),False)
    c('Two UMI components share molecular identity',[(s.feature.group,s.feature.part) for s in tag() if s.feature and s.feature.role=='umi'],[('dab.umi','left'),('dab.umi','right')])
    from storage import sources_root
    folder=sources_root()/Path(__file__).resolve().parents[1].name
    f=folder/'s41467-021-21810-3_supp_41467_2021_21810_MOESM1_ESM.pdf.txt'
    if f.exists():
        text=''.join(f.read_text().split())
        for seq in (TAG_WRITTEN,RUNX4_WRITTEN,P5_INDEX1,AB_P7_INDEX1_WRITTEN):c('Source-written sequence/modifications '+seq,seq in text)
    else:c.skip('Published supplement transcription','External supplement unavailable')
    f=folder/'s41467-021-21810-3_PMC7952600.xml.txt'
    if f.exists():
        text=''.join(f.read_text().split())
        for seq in (CAPTURE_WRITTEN,READ1):c('Published Methods transcription '+seq,seq in text)
    else:c.skip('Published Methods transcription','External article unavailable')
    c('first and second encapsulations remain distinct',[(g.steps[k].kind)for k in ('encapsulate_lysis','encapsulate_barcoding')],[S.PARTITION,S.PARTITION])
    c('technical emulsion is allocated into eight real PCRtube slots',len(g.steps['distribute_tubes'].outputs),8)
    c('each source pair pools only its two actual technicalslots',[[p.material for p in g.steps[pair+'_pool'].inputs]for pair in ('p1','p2','p3','p4')],[[pair+'a_amplicons',pair+'b_amplicons']for pair in ('p1','p2','p3','p4')])
    c('probe is introduced before thermaldenaturation',g.steps['p1_denature'].inputs[0].material,'p1_probe_mix')
    c('Sixteen post-PCR analytical aliquots terminate in QC',
      sum(t.disposition is Disposition.QC for key, t in g.terminals.items()
          if key.endswith(('_size_qc', '_quantity_qc'))), 16)
    c('DNA indexing samples the unassayed stock from each pre-PCR quantification allocation',
      tuple(g.steps[f'p{i}_dna_select_template'].inputs[0].material for i in range(1, 5)),
      tuple(f'p{i}_measured_dna_stock' for i in range(1, 5)))
    c('source patient assay runplans stay separate',len({id(p)for p in g.sequencing.values()}),2)
    c('Each library PCR consumes the catalyst from its own Library Mix',
      tuple(next(port.material for port in g.steps[key + '_library_pcr'].inputs
                 if port.role is R.CATALYST)
            for key in ('p1_dna', 'p1_antibody', 'p2_dna', 'p2_antibody',
                        'p3_dna', 'p3_antibody', 'p4_dna', 'p4_antibody')),
      tuple(f'p{i}_{assay}_library_mix_enzyme' for i in range(1, 5)
            for assay in ('dna', 'antibody')))
    c.report(exit_on_fail=True)
