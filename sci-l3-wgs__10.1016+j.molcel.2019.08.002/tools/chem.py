"""Published selected preparation; private partial molecular model, not a complete audit."""
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import SourceCoverage,SourceClaim,SourceDiscrepancy,AnnotationSlot,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,DepositedReadLayout,SequencingPlan,Terminal,Disposition
from chemdraw import (Construct, MolecularState, Scene, Segment, complement_segments, feature,
                      panel, workflow_from_protocol_graph, workflow_panel, Workflow)
from endprep import (EndPreparedDuplex, ThreePrimeOverhangAdapter, cohesive_ligation_geometry,
                     dA_tailed_scene, repair_and_dA_tail)
from protocol_model import role, molecule
import illumina as il
import seqprimers as sp
from chemdraw import revcomp
from pcr import PCRPrimer
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry

TITLE='sci-L3-WGS selected cultured-cell DNA route'
AUTHORITY = (
    'Published Molecular Cell STAR Methods and Table S5, doi:10.1016/j.molcel.2019.08.002.'
)
INITIAL='Cultured mouse and human cell preparation for the published species-mixing WGS proof of concept'
READOUT='SourceIlluminaWGS library with threecellbarcode rounds; third-roundUMI tags individualIVTtranscripts ratherthanoriginalgenomicmolecules. SourcepairedendadapterorientationcanreverseP5/P7duetosymmetricligation; exactrunlengths/primerlandingunassembled. Transcript/germlineanalysisneverphysicalDNAremoval.'
DEFERRED = (
    'Study well and archive barcode assignments and historical kit finish. RNA primer/foldback RT and '
    'one- versus two-sided ligation remain explicit unassembled substrate classes.'
)
BC1_WIDTH = 8  # Version-of-record STAR Methods, design and read processing.
TABLE_S5 = 'https://ars.els-cdn.com/content/image/1-s2.0-S1097276519306185-mmc4.xls'
BARCODE_EXAMPLES = (
    ('First round', 'lianti_v2_bc1_1', 'TGATATTG'),
    ('Second round', 'lianti_v2_bc2_1', 'GCCACCT'),
    ('Third round', 'liantSSS_bc1', 'ACGCGA'),
)

def inventory_state(label):return None
def inventory_chemistry(label):return None

from nextera import ME,ME_RC
SP2='GGGATGCAGCTCGCTCCTG'
RNA_PRIMER=ME.replace('T','U')
def inventory_chemistry(label):
    if label=='SourceTn5short5P-MErc':return {'polymer':'DNA','five_prime':'P','sequence':ME_RC}
    if label.startswith('SourceTn5long'):return {'polymer':'DNA','five_prime':'P','bc1_width':BC1_WIDTH}
    if label=='SourceexternalRNA RTprimer ME-as-RNA':return {'polymer':'RNA','sequence':RNA_PRIMER}
    return None
def inventory_state(label):
    sc=Scene()
    if label=='SourceTn5short5P-MErc':sc.strand('ME_rc',[Segment('source short mosaic end',ME_RC)],mod5='P');return sc
    if label.startswith('SourceTn5long'):sc.strand('bc1_Tn5',[Segment('ligation pad','GTCTTG'),Segment('bc1','N' * BC1_WIDTH,placeholder=True,feature=feature('sci_bc1','cell_barcode','unknown')),Segment('mosaic end',ME)],mod5='P');return sc
    if label=='Sourcebc2hairpin T7loop inventory':
        sc.strand('hairpin',[Segment('ligationoverhang','CAAGAC'),Segment('bc2 reverse','n'*7,placeholder=True,feature=feature('sci_bc2','cell_barcode','unknown')),Segment('sp2reverse','CAGGAGCGAGCTGCATCCC'),Segment('sourceT7loop','AATTTAATACGACTCACTATA'),Segment('sp2',SP2),Segment('bc2','N'*7,placeholder=True,feature=feature('sci_bc2','cell_barcode','unknown'))]);return sc
    if label=='SourceexternalRNA RTprimer ME-as-RNA':sc.strand('RNAprimer',[Segment('RNA RT primer',RNA_PRIMER,note='RNA, not DNA; source explicitrA/rU/rG/rC ordering')]);return sc
    if label=='SourceSSSprimer N4UMI N6bc3 sp2':sc.strand('SSS',[Segment('IVTtranscriptUMI','N'*4,placeholder=True,feature=feature('sci_umi','umi','random')),Segment('bc3','N'*6,placeholder=True,feature=feature('sci_bc3','cell_barcode','unknown')),Segment('sp2',SP2)]);return sc
    return None

SOURCE_ORDERINGS={
'bc2_ligate_oligo_0':{'source':'j.molcel.2019.08.002_PMC6874760.xml.txt:288','raw':'1. CAAGAC 2. Y’Y’Y’Y’Y’Y’Y’ [reverse complement of 2nd round barcode] 3. CAGGAGCGAGCTGCATCCC 4. AATTTAATACGACTCACTATA 5. GGGATGCAGCTCGCTCCTG 6. YYYYYYY [2nd round barcode]','modifications':'No extra hairpin end modification asserted; full reaction ends unassembled.'},
'sss_oligo_0':{'source':'j.molcel.2019.08.002_PMC6874760.xml.txt:296','raw':'NNNN [UMI] ZZZZZZ [3rd round barcode] GGGATGCAGCTCGCTCCTG','modifications':'No extra modification stated in this ordering; N4 tags IVTtranscripts, Z6 represents cellbarcode. Concrete codes unassigned.'}}
SOURCE_OLIGO_EXCEPTIONS={
    'bc1_oligo_1': (
        'The cached JATS truncates the barcode placeholder as xrefXX. The typeset version '
        'of record gives XXXXXXXX in STAR Methods p. e4, confirmed by the 8 nt demultiplexing '
        'specification on p. e7. The source-order check in selftest covers both fixed flanks '
        'and the eight-position placeholder.'
    ),
    'bc2_ligate_oligo_0':'Associatedmain288 prints six numbered hairpin components with annotations, not one contiguous oligo; sourcepart fixture checked locally, wholeligationgeometryunassembled.','sss_oligo_0':'Associatedmain296 prints adjacent N4UMI and Z6bc3 with bracket annotations; local fullpattern fixture preserves each distinctfeature andsp2.'}
NEB_SCOPE = ('INFERRED — standard NEBNext Ultra II library chemistry (NEBNext Adaptor for Illumina hairpin, USER, '
             'NEBNext index primers). Yin et al. 2019 STAR Methods p. e6 name "NEBNext Ultra II" as an example kit with '
             'a minimal 3 PCR cycles; they print no adapter, index primer or catalogue number (user rule 2026-12-20).')
NEB_STEM = 12
NEB_R1_TAIL = len(il.NEBNEXT_ARM_READ1) - NEB_STEM - 1
# Window of the hairpin stem: 3' strand GCTCTTCCGATC+T pairs with the 5'-phosphorylated GATCGGAAGAGC strand.
NEB_ADAPTER = ThreePrimeOverhangAdapter('NEBNext hairpin stem window', il.STEM_COMPLEMENT + 'T', il.STEM)


def adapted_scene(body, *, opened, label):
    """Both NEBNext hairpin adapters on a dA-tailed insert; loops closed (dU intact) or USER-opened."""
    def arms(prefix):
        return ([Segment(prefix + ' Read 1 arm tail', il.NEBNEXT_ARM_READ1[:NEB_R1_TAIL], 'r1', inferred=True),
                 Segment(prefix + ' Read 1 stem + T', il.NEBNEXT_ARM_READ1[NEB_R1_TAIL:], 'r1', inferred=True)],
                [Segment(prefix + ' Read 2 stem', il.NEBNEXT_ARM_READ2[:NEB_STEM], 'r2', inferred=True),
                 Segment(prefix + ' Read 2 arm tail', il.NEBNEXT_ARM_READ2[NEB_STEM:], 'r2', inferred=True)])
    top_r1, top_r2 = arms('upper')
    bottom_r1, bottom_r2 = arms('lower')
    junction = Segment('insert 3′ dA', 'A', inferred=True)
    scene = Scene()
    scene.strand('top', [*top_r1, *body, junction, *top_r2], label=label)
    scene.anneal('bottom', [*bottom_r1, *complement_segments(body),
                            Segment('lower insert dA', 'A', inferred=True), *bottom_r2],
                 to='top', pair=(body[1].name + "'", body[1].name),
                 unpaired=('lower Read 1 arm tail', 'lower Read 2 arm tail',
                           'upper Read 1 arm tail', 'upper Read 2 arm tail'))
    if not opened:
        scene.note('top', 'Each hairpin loop runs from the Read 2 arm tail of one strand through a dU into the '
                          'Read 1 arm tail of the other strand; the drawn arm ends are joined through those loops.')
    return scene


def pcr_template(body):
    return Construct([Segment('NEBNext Read 1 arm', il.NEBNEXT_ARM_READ1, 'r1', inferred=True), *body,
                      Segment('insert dA and NEBNext Read 2 arm', 'A' + il.NEBNEXT_ARM_READ2, 'r2', inferred=True)],
                     name='USER-opened WGS duplex')


def final_library(body):
    return Construct([
        Segment('P5', il.P5, 'p5', inferred=True),
        Segment('i5 index', 'N' * 8, 'cbc', placeholder=True, inferred=True,
                feature=feature('sci_l3.i5', 'sample_index', 'unknown')),
        Segment('Read 1 site', il.TRUSEQ_READ1, 'r1', inferred=True),
        *body,
        Segment('Read 2 site', revcomp(il.TRUSEQ_READ2), 'r2', inferred=True),
        Segment('i7 index', 'N' * 8, 'cbc', placeholder=True, inferred=True,
                feature=feature('sci_l3.i7', 'sample_index', 'unknown')),
        Segment('P7', il.P7_RC, 'p7', inferred=True),
    ], name='INFERRED — sci-L3-WGS library')


def unknown_scene():
    sc=Scene();sc.strand('unassembled',[Segment('geometry','[source geometry unassembled]',placeholder=True)]);return sc

def bc2_ligation_views():
    """Representative local junction before Bst gap extension."""
    pad = Segment('transposon sp1', 'GTCTTG')
    tip = Segment('hairpin 5′ overhang', 'CAAGAC')
    bc1 = Segment('transposon bc1', 'N' * BC1_WIDTH, placeholder=True,
                         feature=feature('sci_bc1', 'cell_barcode', 'unknown'))
    flank = Segment('ME and genomic flank outside this window', '[ME and genomic flank]', placeholder=True)
    hairpin = Segment('hairpin bc2 terminus', 'N'*7, placeholder=True,
                      feature=feature('sci_bc2', 'cell_barcode', 'unknown'))
    ready = Scene()
    ready.strand('transposon window', [pad, bc1, flank], mod5='P')
    ready.anneal('hairpin 5′ window', [tip], to='transposon window',
                 pair=(tip.name, pad.name))
    ready.ligation_end('transposon window', pad.name, kind='cohesive',
                       polarity='5-prime', owner='substrate')
    ready.ligation_end('hairpin 5′ window', tip.name, kind='cohesive', polarity='5-prime')
    geometry = AdapterLigationGeometry.known(
        'cohesive', ready,
        statement='STAR Methods and Fig. 2B identify the complementary landing pad and hairpin overhang. '
                  'Only the reacting terminal windows are shown.')
    joined = Scene()
    joined.strand('locally ligated strand', [hairpin, pad, bc1, flank],
                  label='INFERRED representative hairpin-to-transposon covalent strand')
    joined.junction('locally ligated strand', hairpin.name, pad.name,
                    'hairpin 3′ end to phosphorylated transposon 5′ end')
    return geometry, joined


def gap_extension_view(hairpin):
    """Local promoter duplex formed wherever the hairpin was successfully joined."""
    promoter = next(part for part in hairpin.strands['hairpin'].segs if part.name == 'sourceT7loop')
    scene = Scene.duplex([promoter], label='INFERRED — copied T7 promoter interval')
    scene.note('top', 'One local promoter window. Figure 2C supports promoter duplexes at both '
               'ends after two successful joins and at one end after one successful join.')
    scene.strand('other precursors',
                 [role('Unligated or incompletely extended material; exact inventory undeclared')],
                 label='Independent co-present material')
    return scene


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('input',INITIAL,K.BIOLOGICAL,primary=True)
    def op(key,label,kind,reagent,product,oligos=(), *, geometry=None, state=None):
        nonlocal x
        enzyme=kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.LIGATION,S.PCR,S.DEPROTEINIZATION,S.TAGMENTATION,S.TRANSCRIPTION,S.REVERSE_TRANSCRIPTION,S.CHEMICAL_CONVERSION}
        c=g.input(key+'_stock',reagent,K.CATALYST if enzyme else K.CONDITION)
        inputs=[(x,R.TEMPLATE),(c,R.CATALYST if enzyme else R.CONDITION)]
        for i,a in enumerate(oligos):
            o=g.input(key+'_oligo_'+str(i),a,K.OLIGO,state=inventory_state(a),chemical_state=inventory_chemistry(a));inputs.append((o,R.STRUCTURAL))
        kw={'changes_molecule':False} if kind==S.GENERIC else {}
        if kind==S.MAGIC:kw['reason']='Actual published component; full source-specific molecular transition unassembled.'
        if kind==S.LIGATION:kw['geometry']=geometry
        if kind==S.PCR:kw['geometry']=PCRGeometry.unavailable(x.state or unknown_scene(),reason='Exact WGS sequencing-adapter primer orders and binding sites on this ligated preparation remain open.')
        y=g.product(key+'_product',product,K.MOLECULAR,state=state,inferred=state is not None);g.react(key,label,kind,inputs,(y,),**kw);x=y
    def clean(key,label,cond=None):
        nonlocal x
        c=g.input(key+'_condition',cond or label,K.CONDITION);y=g.product(key+'_kept','Physical source recovered preparation; carryover and recovery unquantified',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual source physically separated fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Physical workup, not a perfect molecular specificity assertion.');x=y
    def aliquot(key,label):
        nonlocal x
        y=g.product(key+'_used',label,K.MOLECULAR,state=x.state);r=g.product(key+'_rest','Physicalsource remainder; mass/fateunassigned',K.MOLECULAR,state=x.state);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,'Not implicitly discarded or counted as sequenced.'));x=y
    def qc(key,label):
        nonlocal x
        y=g.product(key+'_retained','Production preparation retained after independent analytical allocation',K.MOLECULAR);q=g.product(key+'_assay',label,K.QC);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,q));g.mark_terminal(Terminal(q.id,Disposition.QC,'Analytical aliquot; not returned to production.'));x=y
    op('fix','Crosslink the cultured cells with formaldehyde',S.CROSS_LINKING,'1.5% formaldehyde (10 mL DMEM, 406 µL 37% formaldehyde), room temperature, 10 min','SourcefixedcellswithDNA/chromatin/proteins; crosslinkoccupancyunassigned')
    op('quench','Quench the crosslinking with glycine',S.QUENCHING,'800 µL 2.5 M glycine, on ice, 5 min','Quenchedcellpreparation')
    clean('cell_wash','Pellet and wash the crosslinked cells in lysis buffer','Pellet; wash with 1 mL lysis buffer (60 mM Tris-Ac pH 8.3, 2 mM EDTA, 15 mM DTT)')
    op('nuclei', 'Release nuclei from the fixed cell pellet in IGEPAL lysis buffer',
       S.GENERIC, '1 mL lysis buffer with 0.1% IGEPAL, 20 min on ice',
       'Whole lysate containing nuclei and other cell material')
    clean('nuclei_wash', 'Pellet the nuclei and wash with 1× NEBuffer 2.1')
    op('xsds', 'Heat the recovered nuclei in SDS for nucleosome depletion',
       S.THERMAL_TREATMENT, '800 µL 1× NEBuffer 2.1 with 0.3% SDS, 42 °C at 500 rpm for 30 min',
       'Nuclei and other material in the SDS mixture; nucleosome occupancy remains unresolved')
    op('triton','Quench the SDS with Triton X-100',S.QUENCHING,'180 µL 10% Triton X-100, 42 °C, 30 min, 500 rpm','SourcequenchedSDStreatednuclei')
    clean('post_xsds','Wash the permeabilized nuclei in lysis buffer','Two washes in 1 mL lysis buffer; resuspend at 20,000 nuclei per µL')
    tn5_source = 'Yin et al., STAR Methods, Transposome design and assembly and Tagmentation'
    short_label = 'SourceTn5short5P-MErc'
    long_label = 'SourceTn5long5P-GTCTTG-bc1-ME'
    short = g.input('bc1_oligo_0', short_label, K.OLIGO, state=inventory_state(short_label),
                    chemical_state=inventory_chemistry(short_label))
    long = g.input('bc1_oligo_1', long_label, K.OLIGO, state=inventory_state(long_label),
                   chemical_state=inventory_chemistry(long_label))
    short_strand = short.state.strands['ME_rc']
    long_strand = long.state.strands['bc1_Tn5']
    adapter = Scene()
    adapter.strand('bc1_Tn5', long_strand.segs, label='Barcoded transposon strand', mod5=long_strand.mod5)
    adapter.anneal('ME_rc', short_strand.segs, to='bc1_Tn5',
                   pair=('source short mosaic end', 'mosaic end'),
                   label='Short mosaic-end strand', mod5=short_strand.mod5)
    adapter.mark('bc1_Tn5', 'ligation pad', 'Single-stranded 5′ pad and barcode', through='bc1')
    anneal_buffer = g.input('bc1_anneal_buffer', 'Transposon annealing buffer', K.CONDITION)
    duplex = g.product('bc1_duplex', 'Phosphorylated barcoded transposon duplex', K.MOLECULAR,
                       state=adapter)
    g.react('bc1_anneal', 'Pair the two phosphorylated mosaic-end strands', S.HYBRIDIZATION,
            ((long, R.TEMPLATE), (short, R.STRUCTURAL), (anneal_buffer, R.CONDITION)),
            (duplex,), source=tn5_source)
    tn5 = g.input('bc1_stock', 'Diluted Lucigen Tn5 transposase stock', K.MOLECULAR)
    loaded_view = deepcopy(adapter)
    loaded_view.note('bc1_Tn5', 'One local duplex in the assembled Tn5 transposome.')
    transposome = g.product('bc1_transposome', 'Loaded transposome for a first-round well',
                            K.MOLECULAR, state=loaded_view)
    g.react('bc1_load', 'Bind annealed transposons to Tn5', S.BINDING,
            ((duplex, R.TEMPLATE), (tn5, R.STRUCTURAL)), (transposome,),
            changes_molecule=False, source=tn5_source)
    cargo = g.product('bc1_loaded_adapter', 'DNA component of the loaded transposome',
                      K.ADAPTER, state=loaded_view)
    catalyst = g.product('bc1_loaded_tn5', 'Catalytic component of the same transposome', K.CATALYST)
    g.react('bc1_transposome_inventory', 'Identify the two components of the loaded transposome',
            S.GENERIC, ((transposome, R.TEMPLATE),), (cargo, catalyst),
            changes_molecule=False, source=tn5_source)
    bc1_buffer = g.input('bc1_reaction_conditions', 'Source tagmentation magnesium and buffer', K.CONDITION)
    tagged = g.product('bc1_product', 'First-barcode tagmented DNA and unprocessed nuclear material',
                       K.MOLECULAR)
    g.react('bc1', 'Tagment nuclei with the loaded first-round transposome', S.TAGMENTATION,
            ((x, R.TEMPLATE), (cargo, R.STRUCTURAL), (catalyst, R.CATALYST),
             (bc1_buffer, R.CONDITION)),
            (tagged,), source=tn5_source)
    g.declare_reviewed_scope(('bc1_oligo_0', 'bc1_oligo_1', 'bc1_anneal_buffer', 'bc1_anneal',
                              'bc1_stock', 'bc1_load', 'bc1_transposome_inventory',
                              'bc1_reaction_conditions', 'bc1'), tn5_source)
    x = tagged
    op('stop1','Stop the first-round tagmentation',S.QUENCHING,'5 µL stop solution (40 mM EDTA, 1 mM spermidine)','Stoppedbc1nucleipreparation')
    def pool_round(key, label):
        peers = g.input(key + '_other_wells', 'Other stopped wells in this indexing round', K.MOLECULAR)
        pooled = g.product(key + '_out', 'Combined nuclei from the stopped wells',
                           K.MOLECULAR, state=x.state)
        g.react(key, label, S.POOL, ((x, R.TEMPLATE), (peers, R.TEMPLATE)), (pooled,),
                changes_molecule=False)
        return pooled

    x = pool_round('pool1', 'Pool the stopped first-round wells in a trough')
    clean('pool1_wash','Pellet the pooled nuclei and resuspend them for ligation','Add 1 mL lysis buffer, pellet; resuspend in 312 µL (24 µL 10 mM dNTP, 48 µL 10x tagmentation buffer, 96 µL water, 144 µL lysis buffer)')
    second_round_source = 'Associated STAR Methods, Methods and molecular design of sci-L3-WGS, line 288'
    selected = g.product('redistribute_product', 'Nuclei aliquot in one second-round well',
                         K.MOLECULAR, state=x.state)
    rest = g.product('redistribute_other', 'Other second-round wells and any unused suspension',
                     K.MOLECULAR, state=x.state)
    g.react('redistribute', 'Distribute the nuclei suspension for second-round hairpin ligation',
            S.PARTITION, ((x, R.TEMPLATE),), (selected, rest),
            changes_molecule=False, source=second_round_source)
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                             'Other parallel preparations and unallocated material are outside this selected-well view.'))
    g.declare_reviewed_scope(('redistribute',), second_round_source)
    x = selected
    bc2_geometry, bc2_joined = bc2_ligation_views()
    op('bc2_ligate','Ligate the T7-promoter hairpin carrying the second barcode',S.LIGATION,'1.18 µL ligation mix (0.6 µL 10x T4 ligase buffer, 0.48 µL PEG-4000, 0.1 µL T4 DNA ligase), 20 °C, 30 min','Sourcebc2-hairpinligatedDNAclasses;one-sided/two-sided/unligatedclassesremain',('Sourcebc2hairpin T7loop inventory',),
       geometry=bc2_geometry, state=bc2_joined)
    g.declare_reviewed_scope(('bc2_ligate_oligo_0', 'bc2_ligate_stock', 'bc2_ligate'),
                             'Published sci-L3-WGS STAR Methods, p. e5, and Table S5')
    op('stop2','Stop the second-round ligation',S.QUENCHING,'4 µL stop solution (EDTA, spermidine)','Stoppedligationpreparation',state=x.state)
    x = pool_round('pool2', 'Pool the stopped second-round wells in a new trough')
    stain = g.input('dapi', 'DAPI for nuclear sorting', K.CONDITION)
    stained = g.product('stained_nuclear_pool', 'Pooled nuclei stained for sorting',
                        K.MOLECULAR, state=x.state)
    g.react('stain_for_sort', 'Stain the pooled nuclei with DAPI', S.GENERIC,
            ((x, R.TEMPLATE), (stain, R.CONDITION)), (stained,), changes_molecule=False)
    sorter = g.input('nuclei_sort', 'FACS allocation into wells containing lysis buffer', K.SELECTION)
    sorted_wells = g.product('sorted_well_collection', 'Sorted wells with 100–300 nuclei per well',
                             K.MOLECULAR, state=stained.state)
    unallocated = g.product('unallocated_nuclear_pool', 'Nuclei outside the collected wells',
                             K.MOLECULAR)
    g.react('pool2_sort', 'Sort nuclei into final-round wells', S.SELECTION,
            ((stained, R.TEMPLATE), (sorter, R.SELECTION)), (sorted_wells, unallocated),
            changes_molecule=False)
    g.mark_terminal(Terminal(unallocated.id, Disposition.UNRESOLVED,
                             'The source does not assign a downstream fate to uncollected nuclei.'))
    x = sorted_wells
    aliquot('chosen_sorted_well','One sorted well of 100–300 nuclei; the other wells are not followed')
    op('lysis','Lyse the sorted nuclei and digest protein',S.DEPROTEINIZATION,'75 °C 45 min, then QIAGEN protease 2 mg/mL at 55 °C for 8 h, heat-inactivated at 75 °C for 30 min','SourceDNAlysateandprotein/RNAremnants; optional-80Cstorage',state=x.state)
    gap_source = 'Yin et al., version-of-record Figure 2C and STAR Methods p. e6, Gap Extension'
    hairpin = g.materials['bc2_ligate_oligo_0'].state
    op('gap', 'Copy the T7 promoter interval on hairpin-bearing fragments', S.EXTENSION,
       'Bst WarmStart 2.0 (0.35 µL) with dNTPs and tagmentation buffer, 68 °C for 5 min',
       'Gap-extension preparation with representative promoter duplex and other retained species',
       state=gap_extension_view(hairpin))
    g.declare_reviewed_scope(('gap', 'gap_stock'), gap_source)
    local_join = g.materials['bc2_ligate_product'].state.strands['locally ligated strand'].segs
    sp2 = hairpin.strands['hairpin'].segs[-2]
    transcript_interval = [
        sp2, *local_join[:3], Segment('Mosaic end', ME),
        Segment('Selected cultured-cell genomic interval', 'X' * 16, placeholder=True),
    ]
    rna = Scene()
    rna.strand('T7 RNA copy', [
        Segment(part.name, part.top.replace('T', 'U'), placeholder=part.placeholder,
                inferred=True, feature=part.feature)
        for part in transcript_interval
    ], label='INFERRED — tagged RNA copy, shown with physical U')
    rna.note('T7 RNA copy', 'Regional view downstream of T7. Transcript boundaries and distal '
                            'end occupancy remain open.')
    rna.strand('original DNA templates', [role('Promoter-bearing DNA remains in the IVT mixture')])
    rna.blank(before='original DNA templates')
    op('ivt', 'Transcribe RNA from the copied T7 promoter', S.TRANSCRIPTION,
       'Source HiScribe T7 transcription kit', 'Tagged RNA and original DNA templates',
       state=rna)
    op('stop_ivt','Stop the transcription',S.QUENCHING,'2.2 µL 0.5 M EDTA','StoppedRNA/DNAreactionmixture')
    clean('rna_clean','Purify the RNA on a silica column','Zymo RCC-5; elute in 18 µL 0.1x TE')
    rp=g.input('rna_rt_primer','SourceexternalRNA RTprimer ME-as-RNA',K.OLIGO,state=inventory_state('SourceexternalRNA RTprimer ME-as-RNA'),chemical_state=inventory_chemistry('SourceexternalRNA RTprimer ME-as-RNA'))
    heat=g.input('rna_primer_anneal','0.6 µL RNA primer, dNTPs, SUPERase-In; 70 °C 1 min, 90 °C 20 s, then ice',K.CONDITION)
    annealed=g.product('rt_anneal_product','Source RNA template component after thermal annealing; co-retained external RNA primer tracked separately in same tube; exact substrate classes unassembled',K.MOLECULAR)
    retained=g.product('retained_rna_rt_primer','Same-tube external RNA primer component retained after annealing; not a physical fraction or new primer addition',K.OLIGO,state=inventory_state('SourceexternalRNA RTprimer ME-as-RNA'),chemical_state=inventory_chemistry('SourceexternalRNA RTprimer ME-as-RNA'))
    g.react('rt_anneal','Anneal the RNA primer to the RNA',S.THERMAL_TREATMENT,((x,R.TEMPLATE),(rp,R.STRUCTURAL),(heat,R.CONDITION)),(annealed,retained))
    x=annealed
    e=g.input('ssiv','SuperScript IV with buffer, DTT and SUPERase-In; 55 °C 15 min, 60 °C 10 min, 65 °C 12 min, 70 °C 8 min, 75 °C 5 min, 80 °C 10 min',K.CATALYST)
    rt=g.product('rt_product','Source cDNA/RNA hybrids and earlier substrates; external-primer and possible foldback substrate classes remain unassembled',K.MOLECULAR)
    g.react('rt','Reverse transcribe the RNA from the added RNA primer',S.REVERSE_TRANSCRIPTION,((x,R.TEMPLATE),(retained,R.STRUCTURAL),(e,R.CATALYST)),(rt,))
    x=rt
    cDNA = Scene()
    opposing = complement_segments(transcript_interval)
    cDNA.strand('cDNA template', opposing,
                label='INFERRED — complementary cDNA window after RNase treatment')
    cDNA.note('cDNA template', 'Both early barcodes remain on the cDNA. Native primer remnants '
                                'and complete molecular ends remain open.')
    op('rna_digest', 'Degrade the RNA in the reverse-transcribed mixture', S.DIGESTION,
       'Source RNase H and RNase A', 'Selected cDNA window and RNA fragments', state=cDNA)
    sss_order = inventory_state('SourceSSSprimer N4UMI N6bc3 sp2').strands['SSS'].segs
    tracked_window = [*sss_order, *transcript_interval[1:]]
    double_stranded = Scene()
    double_stranded.strand('top', tracked_window, label='INFERRED — successful SSS daughter')
    double_stranded.anneal('companion', opposing, to='top', pair=(opposing[-1].name, sp2.name),
                           label='Paired cDNA window. The BC3 and UMI tail is unpaired here.')
    double_stranded.note('top', 'The published SSS primer contributes barcode 3 and the IVT transcript UMI '
                         'to the selected successful copy. Its occupied native start site remains open.')
    op('sss','Synthesize the second strand with the third-barcode primer',S.EXTENSION,'Q5 polymerase (1 µL) in 5x Q5 buffer with GC enhancer; cycling program not printed','Sourcebc3/UMI-taggeddsDNAclassesandRNA/reagentremnants',('SourceSSSprimer N4UMI N6bc3 sp2',),state=double_stranded)
    clean('sss_clean','Purify the double-stranded DNA on a silica column','Zymo DCC-5')
    g.declare_reviewed_scope(('sss_oligo_0', 'sss_stock', 'sss', 'sss_clean_condition', 'sss_clean'),
                             'Published sci-L3-WGS STAR Methods, p. e6, and Table S5')
    representative = Construct(x.state.strands['top'].segs)
    kit_source = NEB_SCOPE
    prep_kit = g.input('wgs_end_prep_kit', 'NEBNext Ultra II End Prep enzyme mix and reaction buffer', K.CATALYST,
                       source=kit_source, inferred=True)
    prepared_product = repair_and_dA_tail(representative, inferred=True)
    tailed = g.product('library_tail_product', 'Selected end-repaired, 5′-phosphorylated, dA-tailed WGS duplex',
                       K.MOLECULAR, state=dA_tailed_scene(prepared_product, label='INFERRED — end-prepared WGS duplex with opposed 3′ dA ends'),
                       inferred=True, source=kit_source)
    g.react('library_tail', 'INFERRED — end-repair, phosphorylate and dA-tail the duplex', S.END_REPAIR,
            ((x, R.TEMPLATE), (prep_kit, R.CATALYST)), (tailed,), source=kit_source,
            reason='STAR Methods name NEBNext Ultra II only as an example kit; end preparation is the standard kit step. '
                   'The native duplex ends before preparation are not described.')
    x = tailed
    wgs_source = 'Published STAR Methods p. e6 and Fig. 1B'
    adapter = g.input('wgs_adapter', 'NEBNext Adaptor for Illumina (hairpin with a dU)', K.ADAPTER,
                      state=NEB_ADAPTER.scene(), source=NEB_SCOPE, inferred=True)
    ligase = g.input('wgs_ligase', 'NEBNext Ultra II Ligation Master Mix and enhancer', K.CATALYST,
                     source=NEB_SCOPE, inferred=True)
    capped = g.product('library_kit_product', 'WGS duplex with a hairpin adapter at each end',
                       K.MOLECULAR, state=adapted_scene(list(representative), opened=False,
                       label='INFERRED — hairpin-capped WGS duplex, loops closed'), inferred=True, source=NEB_SCOPE)
    g.react('library_kit', 'INFERRED — ligate NEBNext hairpin adapters to both dA-tailed ends', S.LIGATION,
            ((x, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)), (capped,),
            geometry=cohesive_ligation_geometry(prepared_product, NEB_ADAPTER,
                statement='The NEBNext adapter carries a 3′ dT overhang against the 3′ dA of the end-prepared duplex. '
                          'Only the paired stem window is drawn; the hairpin loop lies outside it.'),
            source=NEB_SCOPE)
    user = g.input('wgs_user', 'USER enzyme (uracil-DNA glycosylase and endonuclease VIII)', K.CATALYST,
                   source=NEB_SCOPE, inferred=True)
    opened = g.product('user_product', 'WGS duplex with forked adapter ends after USER cleavage',
                       K.MOLECULAR, state=adapted_scene(list(representative), opened=True,
                       label='INFERRED — USER-opened adapter forks'), inferred=True, source=NEB_SCOPE)
    g.react('user_open', 'INFERRED — USER cleaves each hairpin at its dU and opens the loop', S.DIGESTION,
            ((capped, R.TEMPLATE), (user, R.CATALYST)), (opened,), source=NEB_SCOPE)
    x = opened
    forward = g.input('pcr_forward', 'NEBNext i5 index primer (P5, i5 index, Read 1 site)', K.OLIGO,
                      state=molecule('i5 primer', (Segment('P5', il.P5, 'p5', inferred=True),
                                                    Segment('i5 index', 'N' * 8, 'cbc', placeholder=True, inferred=True,
                                                            feature=feature('sci_l3.i5', 'sample_index', 'unknown')),
                                                    Segment('Read 1 site', il.TRUSEQ_READ1, 'r1', inferred=True))),
                      source=NEB_SCOPE, inferred=True)
    reverse = g.input('pcr_reverse', 'NEBNext i7 index primer (P7, i7 index, Read 2 site)', K.OLIGO,
                      state=molecule('i7 primer', (Segment('P7', il.P7, 'p7', inferred=True),
                                                    Segment('i7 index', 'N' * 8, 'cbc', placeholder=True, inferred=True,
                                                            feature=feature('sci_l3.i7', 'sample_index', 'unknown')),
                                                    Segment('Read 2 site', il.TRUSEQ_READ2, 'r2', inferred=True))),
                      source=NEB_SCOPE, inferred=True)
    polymerase = g.input('pcr_polymerase', 'NEBNext Ultra II Q5 Master Mix', K.CATALYST, source=NEB_SCOPE, inferred=True)
    program = g.input('pcr_program', 'Minimal 3 PCR cycles (cycle conditions not printed)', K.CONDITION,
                      source='Published STAR Methods p. e6, RNA purification, RT and SSS')
    library = g.product('library', 'Indexed WGS library; P5/P7 orientation relative to the barcode end is not fixed',
                        K.LIBRARY, state=Scene.duplex(list(final_library(representative)), label='INFERRED — WGS library, one of two possible orientations'),
                        inferred=True)
    g.react('pcr', 'INFERRED — three PCR cycles complete the adapters and add P5/i5 and P7/i7', S.PCR,
            ((x, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL), (polymerase, R.CATALYST), (program, R.CONDITION)),
            (library,), geometry=PCRGeometry.exact(
                pcr_template(representative), PCRPrimer('i5 primer', il.nebnext_i5_primer('N' * 8)),
                PCRPrimer('i7 primer', il.nebnext_i7_primer('N' * 8)),
                statement='The i5 primer matches the Read 1 arm and the i7 primer pairs with the opened Read 2 arm. '
                          'Index members are not reported.'), source=NEB_SCOPE)
    read_use = ('Process the mate pair to reorder the reads and assign the three cell barcodes '
                'before alignment and variant analysis.')
    g.sequence(library, SequencingPlan(
        library=final_library(representative),
        primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['R2']),
        acquired_roles=('Read 1', 'Read 2'),
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        deposited_reads=(
            DepositedReadLayout('SRR8369762', (('Field 1', 9), ('Field 2', 150), ('Field 3', 150)),
                                'https://www.ncbi.nlm.nih.gov/sra/SRR8369762'),
            DepositedReadLayout('SRR8369763', (('Field 1', 6), ('Field 2', 150), ('Field 3', 162)),
                                'https://www.ncbi.nlm.nih.gov/sra/SRR8369763'),
        ),
        limitation=READOUT + ' The published pipeline reorders the paired reads before extracting '
                   'the three cell-barcode tracts. ' + read_use))
    vor = 'Yin et al., Mol Cell 76:676 version of record, STAR Methods '
    g.declare_reviewed_scope(('input', 'fix', 'fix_stock', 'quench', 'quench_stock', 'cell_wash', 'cell_wash_condition',
                              'nuclei', 'nuclei_stock', 'nuclei_wash', 'nuclei_wash_condition', 'xsds', 'xsds_stock',
                              'triton', 'triton_stock', 'post_xsds', 'post_xsds_condition'),
                             vor + 'p. e4, Single Cell Preparation and Nucleosome Depletion (full recipe printed; the xSDS and LIANTI citations are attribution)')
    g.declare_reviewed_scope(('stop1', 'stop1_stock', 'pool1', 'pool1_other_wells', 'pool1_wash', 'pool1_wash_condition',
                              'stop2', 'stop2_stock', 'pool2', 'pool2_other_wells', 'dapi', 'stain_for_sort', 'nuclei_sort',
                              'pool2_sort', 'chosen_sorted_well', 'lysis', 'lysis_stock'),
                             vor + 'pp. e4-e5, Tagmentation and ligation; p. e6, Cell lysis')
    g.declare_reviewed_scope(('ivt', 'ivt_stock', 'stop_ivt', 'stop_ivt_stock', 'rna_clean', 'rna_clean_condition',
                              'rna_rt_primer', 'rna_primer_anneal', 'rt_anneal', 'ssiv', 'rt', 'rna_digest', 'rna_digest_stock'),
                             vor + 'p. e6, Linear amplification by in vitro transcription; RNA purification, RT and SSS; Table S5 RT primer')
    g.declare_reviewed_scope(('wgs_end_prep_kit', 'library_tail', 'wgs_adapter', 'wgs_ligase', 'library_kit', 'wgs_user',
                              'user_open', 'pcr_forward', 'pcr_reverse', 'pcr_polymerase', 'pcr_program', 'pcr', 'library'),
                             vor + 'p. e6 (NEBNext Ultra II as example kit, minimal 3 PCR cycles) and Fig. 1B; standard vendor chemistry drawn as inferred')
    return g


PAGE_FILE = 'sci-l3-wgs.html'


def render_page():
    import html
    from page import head, info
    from protocol_views import SequencingReadout, render_annotations

    graph = protocol_graph()
    terminal = 'library'
    plan = graph.sequencing[terminal]
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    readout = SequencingReadout(terminal, caption='INFERRED — sci-L3-WGS library; the barcode end can carry P5 or P7')
    return '\n'.join((
        head('sci-L3-WGS'), '<main class="wrap"' + complete + '><h1>sci-L3-WGS</h1>',
        '<p><a href="01_sci-l3-wgs.html">Research notes</a> · <a href="#sequencing-readout">Jump to the sequencing readout</a></p>',
        info('Cultured mouse and human nuclei are tagmented with a barcoded Tn5 (round 1), ligated to a T7-promoter hairpin '
             'carrying a second barcode (round 2), sorted into wells, linearly amplified by T7 transcription, reverse '
             'transcribed and second-strand primed with a primer that adds a transcript UMI and the third barcode, then finished '
             'as a whole-genome library. The barcode example sequences come from Table S5; which barcode belongs to which '
             'archived cell is not reported. Native duplex ends, the RNA-primer versus fold-back RT mechanism and the kit '
             'used for finishing are scoped below.'),
        info('INFERRED — the library finish. The STAR Methods name "NEBNext Ultra II" only as an example kit with a minimal '
             '3 PCR cycles, so the adapters, USER step and index primers are drawn from the standard NEBNext chemistry. '
             'Figure 1B states that P5 and P7 can end up at either end because ligation is symmetric.'),
        '<h2>Retained molecular route</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, terminal), cls='long'),
        readout.render(graph),
        render_annotations(graph, AnnotationSlot.SEQUENCING),
        '<h2>Read assignments</h2>',
        info('The published pipeline reorders each read pair so that all three cell barcodes are in Read 1 before '
             'demultiplexing (third barcode first, then the first and second barcodes with cutadapt). The processed Read 1 name '
             'therefore does not identify an instrument-side mate. Index reads are not described in the STAR Methods.'),
        '<details><summary>Published barcode examples by round</summary>',
        '<p>Table S5 supplies these examples in their listed oligo orientation. The archived '
        'sample and well assignments remain open.</p>',
        '<ul>' + ''.join(f'<li>{round_name}, <code>{oligo}</code> contains <code>{bases}</code>.</li>'
                         for round_name, oligo, bases in BARCODE_EXAMPLES) + '</ul>',
        f'<p><a href="{TABLE_S5}">Published Table S5</a></p></details>',
        '<details><summary>Archived sequencing run examples</summary>',
        *(info(f'<a href="{run.source_url}">{run.accession}</a>: fixed archived field lengths '
               f'{", ".join(str(length) for _, length in run.reads)} bases on NextSeq 550. '
               'The archive record does not assign physical sequencing roles to these fields.')
          for run in plan.deposited_reads), '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check
    from storage import sources_root

    c=Check();g=protocol_graph()
    oligo_table = (sources_root() / Path(__file__).resolve().parents[1].name
                   / '1-s2.0-S1097276519306185-mmc4.xls.txt')
    if oligo_table.is_file():
        orders = {name: order.split() for name, order, *_ in (
            line.split('\t') for line in oligo_table.read_text().splitlines() if '\t' in line
        )}
        bc1, bc2, bc3 = (orders[name] for _, name, _ in BARCODE_EXAMPLES)
        c('Displayed WGS barcode examples occupy the published oligo windows',
          (bc1[1], bc2[-1], bc3[1]), tuple(bases for _, _, bases in BARCODE_EXAMPLES))
    else:
        c.skip('Published Table S5 barcode examples', 'External original absent')
    c('Hairpinligation followsactualredistribution',g.steps['bc2_ligate'].inputs[0].material,'redistribute_product')
    c('IVTafterBstgapextension',g.steps['ivt'].inputs[0].material,'gap_product')
    promoter = g.materials['gap_product'].state
    stock = g.materials['bc2_ligate_oligo_0'].state
    c('Gap extension copies the source hairpin promoter interval',
      tuple(''.join(segment.top for segment in promoter.strands[side].segs)
            for side in ('top', 'bottom')),
      (stock.strands['hairpin'].segs[3].top,
       complement_segments(stock.strands['hairpin'].segs[3:4])[0].top))
    c('RNAcleavageafterRT',g.steps['rna_digest'].inputs[0].material,'rt_product')
    daughter = g.materials['sss_product'].state.strands['top'].segs
    c('WGS daughter retains the transcript UMI and three barcode regions',
      [part.name for part in daughter if part.feature],
      ['IVTtranscriptUMI', 'bc3', 'hairpin bc2 terminus', 'transposon bc1'])
    c('ThirdbarcodeaddedafterRNAcleavage',g.steps['sss'].inputs[0].material,'rna_digest_product')
    c('Index PCR follows USER opening of the ligated adapters',g.steps['pcr'].inputs[0].material,'user_product')
    c('RNAprimer remains RNA notDNA',inventory_chemistry('SourceexternalRNA RTprimer ME-as-RNA')['polymer'],'RNA')
    c('RNAprimer introduced beforeheating',g.steps['rt_anneal'].inputs[1].material,'rna_rt_primer')
    barcode_adapter = g.materials['bc1_oligo_1'].state.strands['bc1_Tn5']
    c('Published first-round adapter pattern', ''.join(seg.top for seg in barcode_adapter.segs),
      'GTCTTGNNNNNNNNAGATGTGTATAAGAGACAG')
    duplex = g.materials['bc1_duplex'].state
    c('Both strands of the annealed transposon retain their source 5′ phosphate',
      tuple(strand.mod5 for strand in duplex.strands.values()), ('P', 'P'))
    c('Only the mosaic end is occupied by the short phosphorylated strand',
      sorted(duplex.strands['ME_rc'].cells()),
      list(range(*duplex.strands['bc1_Tn5'].span('mosaic end'))))
    c('Tagmentation takes the loaded transposome produced from the annealed stock',
      (g.steps['bc1_load'].inputs[0].material, g.steps['bc1_transposome_inventory'].inputs[0].material,
       tuple(port.material for port in g.steps['bc1'].inputs[1:3])),
      ('bc1_duplex', 'bc1_transposome', ('bc1_loaded_adapter', 'bc1_loaded_tn5')))
    c('SourceSSSfixedarmtranscription',SP2,'GGGATGCAGCTCGCTCCTG')
    c('SourceSSSwholepatterntranscription',''.join(seg.top for seg in inventory_state('SourceSSSprimer N4UMI N6bc3 sp2').strands['SSS'].segs),'NNNNNNNNNNGGGATGCAGCTCGCTCCTG')
    c('Sourcehairpinwholepatterntranscription',''.join(seg.top.upper() for seg in inventory_state('Sourcebc2hairpin T7loop inventory').strands['hairpin'].segs),'CAAGACNNNNNNNCAGGAGCGAGCTGCATCCCAATTTAATACGACTCACTATAGGGATGCAGCTCGCTCCTGNNNNNNN')
    c('Selectedsortedwellleavesremainder',g.terminals['chosen_sorted_well_rest'].disposition,Disposition.UNRESOLVED)
    c('OnlyoneexternalRNAprimerstockaddition',sum(i.material=='rna_rt_primer' for st in g.steps.values() for i in st.inputs),1)
    c('RT uses produced external primer as structural component',[(i.material,i.role) for i in g.steps['rt'].inputs if i.role in {R.STRUCTURAL,R.SELF_PRIMER}],[('retained_rna_rt_primer',R.STRUCTURAL)])
    c('Retained primer produced by same-tube annealing','retained_rna_rt_primer' in g.steps['rt_anneal'].outputs,True)
    c('Graph is publishable',g.publishable,True)
    c('Page carries the finished marker','data-protocol-complete="true"' in render_page(),True)
    c.report()
if __name__=='__main__':selftest()
