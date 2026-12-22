from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, panel,
                      revcomp, strand_row, workflow_from_protocol_graph, workflow_panel)
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SourceItem, SourceCoverage, SequencingPlan
from page import head,info
PAGE_FILE='chem.html'

def operations(g):
    def op(key,x,label,reagent=None,state=None,kind=S.GENERIC,reagent_kind=K.CONDITION,reagent_role=R.CONDITION,output_kind=K.MOLECULAR):
        inputs=[(x,R.TEMPLATE)]
        if reagent:
            z=g.input(key+'_reagent',reagent,reagent_kind);inputs.append((z,reagent_role))
        y=g.product(key+'_product',label+'; preparation includes unremoved reaction components',output_kind,state=state)
        reason = ('The source delegates this molecular workflow to the historical Multiome guide. '
                  'The actual stock and product boundaries remain open.' if kind is S.MAGIC else '')
        g.react(key,label,kind,inputs,(y,),reason=reason);return y
    def clean(key,x,label,*,output_kind=K.MOLECULAR):
        z=g.input(key+'_selection',label,K.SELECTION)
        y=g.product(key+'_kept','Physically retained source fraction: '+label,output_kind,state=x.state)
        w=g.product(key+'_removed','Physically removed fractions: '+label,K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(z,R.SELECTION)),(y,w));g.discard(w,'Source physical workup only; no perfect specificity or purity assertion.');return y
    return op,clean

def end(g,x,label):g.sequence(x,SequencingPlan(acquisition='unspecified',limitation=label))
def incomplete(g):
    g.add_source_item(SourceItem('unassembled','Unreviewed linked originals and full molecular geometry',LIMIT))
    # Not covered: the published version of record (Nature Methods 2022, doi:10.1038/s41592-022-01461-y)
    # main text has not been read; only the PMC accepted manuscript is cached (2026-12-20).
    return g

from dataclasses import dataclass, replace
from pcr import PCRGeometry, PCRPrimer
import illumina as il
import nextera as nx
from protocol_graph import Terminal,Disposition
TITLE='NEAT-seq — published protocol v1.0 nuclear protein, ATAC and RNA recovery'
SOURCE='PublishedSI MOESM1 NEAT-seqprotocolv1.0 andOligosequencespp4–6/10;publishedMOESM3TableS4;acceptedPMC11192021Methods separatelyidentified'
LIMIT='Private partial model. Published protocolv1.0 uses22uL preamp product,not35uL fromacceptedmanuscript. PublishedSIHTONexterahandle andantibody-type-specificrecipesnotmergedwithacceptedbarnyardTruseqHTOs. Complete historical Multiome Rev A products, read geometry and final main applicability remain open.'
ADT_HEAD=il.TRUSEQ_READ2[12:]
HTO_HEAD=nx.ADAPTOR_S7[8:]
PRE_ADT=il.TRUSEQ_READ2[12:-1]
PRE_HTO=HTO_HEAD
@dataclass(frozen=True)
class ModifiedDNA:
    parts:tuple
    source_notation:str
    ps_links:tuple=()
    terminal3:str=''
    terminal_base:str=''
    def scene(self):
        sc=Scene();sc.strand('oligo',list(self.parts),label=self.source_notation,mod3=self.terminal3)
        sc.note('oligo','Physical sourceDNA: '+self.source_notation+';phosphorothioatelink positions='+str(self.ps_links)+'. Endpointmodificationsbelongto suppliedpolymer,not automaticallytoPCRcopies.')
        sc.physical_dna=self;return sc

@dataclass(frozen=True)
class ProteinAssociatedDNA:
    dna:ModifiedDNA
    protein:str='EcoSSB'
    def scene(self):
        sc=self.dna.scene();sc.note('oligo','Source qualitative association with '+self.protein+';unbound protein and buffer remain,no stoichiometry or perfect occupancy asserted.')
        sc.protein_association=self;return sc

def blocking_oligo():
    return ModifiedDNA((Segment('source randomblock extent','[random DNA extent;source calls30mer,ddC count convention unresolved]',placeholder=True),Segment('terminal dideoxycytidine nucleotide','C')),'source30merDNA block withterminalddC',terminal3='ddC sugar;no3primeOH',terminal_base='C')

def tag(which,member=''):
    if which not in ('adt','hto'):raise ValueError(which)
    head=ADT_HEAD if which=='adt' else HTO_HEAD
    role='feature_barcode' if which=='adt' else 'sample_index'
    return ModifiedDNA((Segment('source handle',head),Segment('source reporter UMI','N'*12,placeholder=True,feature=feature('neat.'+which+'_umi','umi','random')),Segment('source antibody orhashidentity','N'*36,placeholder=True,feature=feature('neat.'+which+'_identity'+member,role,'unknown')),Segment('polyA','A'*25)),head+'[12bp UMI][36bp Barcode]'+'A'*23+'*A*A',(-2,-1))

def index_primer(which):
    if which not in ('p5','adt_p7','hto_p7'):raise ValueError(which)
    if which=='p5':prefix=il.P5;arm='ACACTCTTTCCCTACACGACGCTCTTCCGATCT';role='neat.library_i5'
    else:prefix=il.P7;arm=('GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT' if which=='adt_p7' else nx.ADAPTOR_S7);role='neat.library_i7'
    return ModifiedDNA((Segment('source flowcellpart',prefix),Segment('8bpindex','N'*8,placeholder=True,feature=feature(role,'sample_index','unknown')),Segment('source PCRarm',arm)),prefix+'[8bp index]'+arm[:-2]+'*'+arm[-2]+'*'+arm[-1],(-2,-1))

BEAD_PARTIAL_R1 = il.TRUSEQ_READ1[-22:]
MULTIOME_GUIDE = ('10x CG000338 Rev A Appendix p. 81 (gel-bead primer: partial Read 1, 16-nt barcode, '
                  '12-nt UMI, 30-nt poly(dT)VN); delegated by NEAT-seq Protocol v1.0 step 10')


def reporter_precursor(which):
    """Bead-primed copy of the reporter, drawn in P5 orientation (bead strand on top).

    The gel-bead dT30VN pairs with the reporter A25; its VN anchor pairs with the last two
    identity positions, so the copied identity is drawn as one 36-position interval."""
    handle, umi, identity, _ = tag(which).parts
    return Construct([
        Segment("Bead partial Read 1", BEAD_PARTIAL_R1, "r1", inferred=True),
        Segment("10x cell barcode", "N" * 16, "cbc", placeholder=True, inferred=True,
                feature=feature("neat." + which + "_cell", "cell_barcode", "unknown")),
        Segment("10x UMI", "N" * 12, "umi", placeholder=True, inferred=True,
                feature=feature("neat." + which + "_bead_umi", "umi", "random")),
        Segment("Bead dT30VN (pairs with the reporter poly(A))", "T" * 30, inferred=True),
        replace(identity, name="copied reporter identity", inferred=True),
        replace(umi, name="copied reporter UMI", inferred=True),
        Segment("copied reporter handle", revcomp(handle.top), inferred=True),
    ], name=f"Inferred {which.upper()} bead-primed reporter copy")


def p5_primer_construct():
    return Construct([replace(x, inferred=True) for x in index_primer('p5').parts], name='P5 index primer')


def p7_primer_construct(which):
    return Construct([replace(x, inferred=True) for x in index_primer(which + '_p7').parts],
                     name=which.upper() + ' P7 index primer')


def reporter_pcr_geometry(which, precursor):
    from pcr import PCRGeometry as G
    return G.exact(
        precursor, PCRPrimer("P5 indexing primer", p5_primer_construct().top(), anneal_nt=len(BEAD_PARTIAL_R1)),
        PCRPrimer(which.upper() + " P7 indexing primer", p7_primer_construct(which).top(),
                  anneal_nt=len(tag(which).parts[0].top)),
        statement="Appendix IV prints both indexing primers. The P5 primer 3′ end matches the gel-bead "
                  "partial Read 1 (Rev A Appendix); the P7 primer 3′ end matches the reporter handle. "
                  "Index members are unassigned.", amplicon_id=which + "_pcr_product")


def reporter_indexed_copy(which, precursor, geometry):
    """Indexed reporter library derived from both primer polymers and their sites."""
    from assembly_geometry import pcr_product
    return pcr_product(geometry, p5_primer_construct(), p7_primer_construct(which),
                       name=f'INFERRED — {which.upper()} reporter library', whole_placeholders=True)


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE);op,clean=operations(g)
    cells=g.input('cells','Source protocol cell preparation;not assigned a particularacceptedmanuscript sample',K.BIOLOGICAL,primary=True)
    x=op('fix',cells,'Fix cells and quench the fixative','Source fixation/quench conditions',kind=S.CROSS_LINKING)
    x=clean('fix_wash',x,'TwoPBS/3%BSA/0.1%Tweenwashes;retainpellet')
    x=op('perm',x,'Permeabilize fixed cells','PublishedSITris/NaCl/Mg/NP40/Tween/digitonin/RNaseinhibitor/DTT',kind=S.PERMEABILIZATION)
    x=clean('perm_wash',x,'Source800gpelleting andwashbuffer/Tweenwashes')
    block=g.input('blocker','Published source randomDNAblock withactualterminalddC nucleotide',K.OLIGO,state=blocking_oligo().scene())
    blocked=g.product('blocked','Blockednuclei plusfree blocker/buffer components',K.MOLECULAR)
    g.react('block','Apply the published oligo block',S.BINDING,((x,R.TEMPLATE),(block,R.STRUCTURAL)),(blocked,))
    x=clean('block_wash',blocked,'Tweenpelleting/twowashes;omitDTTsecondwash;no freshssDNAblockafterthisstep')
    coated={}
    for key in ('adt','hto_1','hto_2','hto_3','hto_4','hto_5'):
        which='adt' if key=='adt' else 'hto'
        member='' if key=='adt' else key[-1]
        dna=g.input(key+'_oligo','Source '+key.upper()+' antibody-linkedDNA;distincthashmember,attachmentposition/chemistryunassembled',K.MOLECULAR,state=tag(which,member).scene())
        ssb=g.input(key+'_ssb','Source EcoSSB protein;no computed occupancy/resistanceguarantee',K.MOLECULAR)
        c=g.product(key+'_coated','Antibody-linkedDNA qualitativelyEcoSSB-associated;unboundSSB/bufferalso remain',K.MOLECULAR,state=ProteinAssociatedDNA(tag(which,member)).scene())
        g.react(key+'_ssb_bind','Associate EcoSSB with the antibody reporter',S.BINDING,((dna,R.TEMPLATE),(ssb,R.STRUCTURAL)),(c,));coated[key]=c
    # Source5tubes carrydistincthasholigos,notfivecopiesofeveryoriginalnucleus.
    tubes=[g.product('tube_'+str(i),'Disjointsource nuclei aliquot '+str(i)+' fordistinctNPChash',K.MOLECULAR) for i in range(1,6)]
    g.react('hash_allocation','Split source nucleipopulationinto5tubes',S.SPLIT,((x,R.TEMPLATE),),tuple(tubes))
    washed=[]
    for i,tube in enumerate(tubes,1):
        y=g.product('hashed_'+str(i),'NPChashed nuclei aliquot '+str(i)+' plusunboundreagents',K.MOLECULAR)
        g.react('hash_'+str(i),'Bind a distinct anti-NPC hashtag antibody',S.BINDING,((tube,R.TEMPLATE),(coated['hto_'+str(i)],R.STRUCTURAL)),(y,))
        washed.append(clean('hash_wash_'+str(i),y,'Two stainingbuffer/Tweenwashes;retainhashednuclei'))
    x=g.product('hash_pool','PooledsourceNPChashednuclei;cellallocationsnotduplicated',K.MOLECULAR)
    g.react('pool_hashes','Poolwashedhashednuclei',S.POOL,tuple((y,R.TEMPLATE) for y in washed),(x,))
    y=g.product('tf_stained','TF-stainednuclei plusunboundantibody/reagents',K.MOLECULAR)
    g.react('tf_stain','Bind transcription-factor antibody reporters',S.BINDING,((x,R.TEMPLATE),(coated['adt'],R.STRUCTURAL)),(y,))
    x=clean('tf_wash',y,'Two stainingbuffer/Tweenwashes;resuspend1xNucleibuffer,40umFlowmifilter')
    x=op('tagment',x,'Historical Multiome tagmentation','HistoricalMultiomeRevA componentsunreviewed',kind=S.MAGIC)
    x=op('multiome',x,'Historical Multiome partitioning, RT and recovery','SourceMultiomeRevA reagents',kind=S.MAGIC)
    pre_mix=g.input('preamp_primer_mix','Actual1ul20uM prepared ADT/HTO preamplification primer mixture',K.MOLECULAR)
    preadt=g.product('pre_adt','ADT primer component of same actual1ul mixture',K.OLIGO,state=Construct([Segment('sourceADTpreamp',PRE_ADT)]))
    prehto=g.product('pre_hto','HTO primer component of same actual1ul mixture',K.OLIGO,state=Construct([Segment('sourceHTOpreamp',PRE_HTO)]))
    g.react('preamp_primer_components','Expose both copresent source primers; no separate extra1ul additions',S.GENERIC,((pre_mix,R.STRUCTURAL),),(preadt,prehto),changes_molecule=False)
    primer_source = 'Published NEAT-seq Supplementary Protocol v1.0, step 10'
    g.declare_reviewed_scope(('preamp_primer_mix', 'preamp_primer_components'), primer_source)
    kit_preamp = g.input('multiome_preamp_mix', 'Rev A Multiome Pre-Amp Mix (PN 2000270/2000274)',
                         K.CATALYST)
    kit_primers = g.input('multiome_preamp_primers', 'Rev A Multiome Pre-Amp Primers (PN 2000271)',
                          K.OLIGO)
    pre = g.product('preamp_product', 'Pre-amplification mixture with genomic, cDNA and reporter products',
                    K.MOLECULAR)
    preamp_geometry = PCRGeometry.unavailable(
        Scene(), reason='Supplementary Protocol step 10 adds one ADT/HTO primer mix to the Rev A '
                        'Multiome preamplification. The actual input is the mixed partition recovery. '
                        'The reporter orders and generic kit roles do not locate its founding contacts.')
    g.react('preamp', 'Pre-amplify with the Rev A Multiome stocks and added ADT/HTO primer mix',
            S.PCR, ((x, R.TEMPLATE), (kit_preamp, R.CATALYST), (kit_primers, R.STRUCTURAL),
                    (preadt, R.STRUCTURAL), (prehto, R.STRUCTURAL)),
            (pre,), geometry=preamp_geometry,
            source='NEAT-seq Supplementary Protocol v1.0 step 10 and 10x CG000338 Rev A §4.1–4.2')
    gene=g.product('gene_library_input','Sourcegeneexpressionlibraryallocation;exactvolumeunassigned',K.MOLECULAR)
    atac=g.product('atac_library_input','SourceATACsequencinglibraryallocation;exactvolumeunassigned',K.MOLECULAR)
    adt=g.product('adt_aliquot','22uL preamp aliquotforADTindexPCR',K.MOLECULAR,
                  state=reporter_precursor('adt'),inferred=True,source=SOURCE)
    hto=g.product('hto_aliquot','22uL preamp aliquotforHTOindexPCR',K.MOLECULAR,
                  state=reporter_precursor('hto'),inferred=True,source=SOURCE)
    remain=g.product('preamp_remaining','Other unallocatedpreampmaterial;notpresumeddiscarded',K.MOLECULAR)
    g.react('library_allocations','Separate manufacturerGEX/ATACcontinuationsand22uLreporterlibraryaliquots;geometryunassembled',S.SPLIT,((pre,R.TEMPLATE),),(gene,atac,adt,hto,remain))
    g.mark_terminal(Terminal(remain.id,Disposition.UNRESOLVED,'Exact totalpreampvolume/remainderfatenotassignedfrominspectedSI.'))
    gene_guide = ('10x CG000338 Rev A, §7.1–7.6, sequencing recommendations '
                  'and Appendix p. 81; delegated by NEAT-seq Protocol v1.0 step 10')
    gene_adapted = op('gene_library', gene, 'Prepare adapter-bearing gene-expression cDNA',
                      'Rev A Gene Expression cDNA finishing before sample index PCR',
                      kind=S.MAGIC)
    gene_indexed_state = Scene.duplex((
        Segment('P5', 'AATGATACGGCGACCACCGAGATCT'),
        Segment('i5 sample index', 'N' * 10, placeholder=True),
        Segment('Read 1 arm', il.TRUSEQ_READ1),
        Segment('Gene-expression cell barcode', 'N' * 16, placeholder=True),
        Segment('Transcript UMI', 'N' * 12, placeholder=True),
        Segment('Poly(dT)', 'T' * 30),
        Segment('Anchoring VN', 'VN', placeholder=True),
        Segment('Transcript cDNA', 'X' * 20, placeholder=True),
        Segment('Read 2 arm complement', revcomp(il.TRUSEQ_READ2)),
        Segment('i7 sample index', 'N' * 10, placeholder=True),
        Segment('P7 complement', il.P7_RC),
    ), label='INFERRED — Rev A gene-expression library architecture')
    gene_indices = g.input('gene_index_mix', 'Rev A Dual Index TT Set A paired sample-index stock',
                           K.OLIGO, source=gene_guide)
    gene_forward = g.product('gene_index_forward', 'Forward member of the paired index stock', K.OLIGO)
    gene_reverse = g.product('gene_index_reverse', 'Reverse member of the paired index stock', K.OLIGO)
    g.react('gene_index_components', 'Represent both primers of the same selected index stock',
            S.GENERIC, ((gene_indices, R.TEMPLATE),), (gene_forward, gene_reverse),
            changes_molecule=False, source=gene_guide)
    gene_amp = g.input('gene_amp_mix', 'Rev A Gene Expression Amp Mix', K.CATALYST, source=gene_guide)
    gene_indexed = g.product('gene_indexed', 'Indexed gene-expression library', K.MOLECULAR,
                             state=gene_indexed_state, inferred=True)
    g.react('gene_index_pcr', 'Amplify and index the gene-expression library', S.PCR,
            ((gene_adapted, R.TEMPLATE), (gene_forward, R.STRUCTURAL),
             (gene_reverse, R.STRUCTURAL), (gene_amp, R.CATALYST)), (gene_indexed,),
            geometry=PCRGeometry.unavailable(Scene(), reason='The guide supplies the final architecture. '
                                             'Native upstream ends and primer footprints remain open.'),
            source=gene_guide)
    gene_small = clean('gene_remove_large', gene_indexed,
                       'Rev A first SPRIselect separation, retain supernatant')
    gene_library = clean('gene_recover_library', gene_small,
                         'Rev A second SPRIselect separation, recover DNA from beads',
                         output_kind=K.LIBRARY)
    g.declare_reviewed_scope(
        ('gene_index_mix', 'gene_index_components', 'gene_amp_mix', 'gene_index_pcr',
         'gene_remove_large', 'gene_remove_large_selection', 'gene_recover_library',
         'gene_recover_library_selection', gene_library.id), gene_guide)
    g.sequence(gene_library, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2', 'Index 1 (i7)', 'Index 2 (i5)'),
        read_uses={'Read 1': 'Extract the 16-base cell barcode and 12-base UMI.',
                   'Read 2': 'Sequence the transcript cDNA insert.',
                   'Index 1 (i7)': 'Identify the sample.',
                   'Index 2 (i5)': 'Identify the sample.'},
        limitation='The associated Methods use the recommended Multiome RNA configuration. '
                   'Rev A recommends 28-base Read 1, 90-base Read 2 and two 10-base '
                   'sample indexes. Exact primer occupancy and index members remain open.',
    ))
    atac_guide = '10x CG000338 Rev A, §5.1–5.2 and Appendix p. 80; delegated by NEAT-seq Step 10'
    atac_amp = g.input('atac_amp_mix', 'Rev A Amp Mix', K.CATALYST, source=atac_guide)
    atac_p5 = g.input('atac_primer_b', 'Rev A SI-PCR Primer B', K.OLIGO, source=atac_guide)
    atac_p7 = g.input('atac_sample_index', 'Selected index from the Rev A ATAC sample-index plate',
                      K.OLIGO, source=atac_guide)
    atac_state = Scene.duplex((
        Segment('P5', 'AATGATACGGCGACCACCGAGATCTACAC'),
        Segment('10x cell barcode', 'N' * 16, placeholder=True),
        Segment('Spacer', 'CGCGTCTG'),
        Segment('Read 1N arm', 'TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG'),
        Segment('Genomic insert', 'X' * 20, placeholder=True),
        Segment('Read 2N arm', 'CTGTCTCTTATACACATCTCCGAGCCCACGAGAC'),
        Segment('i7 sample index', 'N' * 8, placeholder=True),
        Segment('P7 complement', 'ATCTCGTATGCCGTCTTCTGCTTG'),
    ), label='Rev A ATAC library architecture')
    atac_amplified = g.product('atac_indexed', 'Indexed ATAC library and PCR companions',
                               K.MOLECULAR, state=atac_state, inferred=True)
    g.react('atac_index_pcr', 'Amplify and index the ATAC library', S.PCR,
            ((atac, R.TEMPLATE), (atac_p5, R.STRUCTURAL), (atac_p7, R.STRUCTURAL),
             (atac_amp, R.CATALYST)), (atac_amplified,),
            geometry=PCRGeometry.unavailable(
                Scene(), reason='Rev A gives the final library architecture and primer roles. '
                                'The modified NEAT pre-amplification mixture leaves the exact '
                                'ATAC precursor contacts and sample index open.'),
            source=atac_guide)
    atac_small = clean('atac_remove_large', atac_amplified,
                       'Rev A SPRIselect first separation, retain supernatant')
    atac_library = clean('atac_recover_library', atac_small,
                         'Rev A SPRIselect second separation, recover DNA from beads',
                         output_kind=K.LIBRARY)
    g.declare_reviewed_scope(
        (atac_amp.id, atac_p5.id, atac_p7.id, 'atac_index_pcr',
         'atac_remove_large_selection', 'atac_remove_large',
         'atac_recover_library_selection', 'atac_recover_library', atac_library.id),
        atac_guide)
    g.sequence(atac_library, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2', 'Index 1 (i7)', 'Index 2 (i5)'),
        read_uses={'Read 1': 'Sequence one end of the accessible DNA fragment.',
                   'Read 2': 'Sequence the opposite end of the accessible DNA fragment.',
                   'Index 1 (i7)': 'Identify the sample.',
                   'Index 2 (i5)': 'Identify the cell barcode.'},
        limitation='Rev A recommends 50-base Read 1, 49-base Read 2, an 8-base i7 sample '
                   'index and a 16-base i5 cell barcode. On NextSeq 550 the guide specifies '
                   'eight dark cycles before the i5 barcode. The associated study Methods '
                   'report the recommended configuration. The selected CD4 memory ATAC lane '
                   'GSM5396332 (SRR14882988) reports a rounded mean of 59 deposited bases per spot. '
                   'The deposited extent does not identify individual acquired read cycles.'))
    import seqprimers as sp
    for which,x in (('adt',adt),('hto',hto)):
        primers=g.input(which+'_primer_mix','Actual3ul25uM prepared F+R primer mix for this source reporter PCR',K.MOLECULAR)
        p5=g.product(which+'_p5','Source PS-modified P5 primer in actual3ul F+R mix',K.OLIGO,state=index_primer('p5').scene())
        p7=g.product(which+'_p7','Source PS-modified P7 primer in same actual3ul F+R mix',K.OLIGO,state=index_primer(which+'_p7').scene())
        g.react(which+'_primer_components','Expose copresent F/R primers, not fresh separate doses',S.GENERIC,((primers,R.STRUCTURAL),),(p5,p7),changes_molecule=False)
        master = g.input(which+'_master_mix', '25 µL 2× NEBNext HiFi Master Mix M0541S',
                         K.MOLECULAR, source=SOURCE + '; published protocol v1.0, Step 10')
        polymerase=g.product(which+'_polymerase','Polymerase co-present in actual25ulNEBNextHiFi stock',K.CATALYST)
        nts=g.product(which+'_nts','dNTPs co-present in same actual master stock; exact composition unassembled',K.MOLECULAR)
        buffer=g.product(which+'_pcr_buffer','Buffer co-present in same actual master stock',K.CONDITION)
        g.react(which+'_master_components','Expose actual master-stock components; no fresh duplicate additions',S.GENERIC,((master,R.STRUCTURAL),),(polymerase,nts,buffer),changes_molecule=False)
        geometry = reporter_pcr_geometry(which, x.state)
        indexed = reporter_indexed_copy(which, x.state, geometry)
        y=g.product(which+'_pcr_product','Indexed reporter library',K.MOLECULAR,
                    state=indexed, chemical_state=indexed, inferred=True)
        g.react(which+'_index_pcr','INFERRED — index PCR adds P5/i5 at the bead side and P7/i7 at the reporter handle',
                S.PCR, ((x,R.TEMPLATE),(p5,R.STRUCTURAL),(p7,R.STRUCTURAL),
                        (polymerase,R.CATALYST),(nts,R.NUCLEOTIDES),(buffer,R.CONDITION)),
                (y,),geometry=geometry)
        sel=g.input(which+'_spri06','0.6xSPRI30uL',K.SELECTION)
        sup=g.product(which+'_supernatant','Source0.6xSPRI supernatant includingreporterproducts',K.MOLECULAR,state=y.state)
        beads=g.product(which+'_large_beads','NonretainedlargefragmentSPRIbeadfraction;compositionnotpure',K.WASTE)
        g.react(which+'_size06','FirstSPRIselection;retainsupernatant',S.CLEANUP,((y,R.TEMPLATE),(sel,R.SELECTION)),(sup,beads));g.discard(beads,'Source transferssupernatanttoanother tube.')
        used=g.product(which+'_used75','Source75uLsupernatanttransferred',K.MOLECULAR,state=sup.state)
        left=g.product(which+'_leftover','Untransferredsupernatantvolumeunassembled',K.MOLECULAR,state=sup.state)
        g.react(which+'_take75','Transfer75uLselectedsupernatant;noassumedquantitativerecovery',S.SPLIT,((sup,R.TEMPLATE),),(used,left));g.mark_terminal(Terminal(left.id,Disposition.UNRESOLVED,'Sourceuntransferredsupernatantnotassignedtolibraryordisposal.'))
        selection = g.input(which+'_size12_selection', '28 µL SPRI added to reach reported 1.2×',
                            K.SELECTION)
        bound = g.product(which+'_size12_bound', 'Second-cut DNA retained on SPRI beads',
                          K.MOLECULAR, state=used.state)
        unbound = g.product(which+'_size12_unbound', 'Second-cut excluded liquid', K.WASTE)
        g.react(which+'_size12_bind', 'Retain the bead-bound fraction of the second cut',
                S.CLEANUP, ((used, R.TEMPLATE), (selection, R.SELECTION)), (bound, unbound),
                changes_molecule=False)
        g.discard(unbound, 'Excluded before Buffer EB recovery; exact composition unassigned.')
        eluent = g.input(which+'_size12_eluent', 'Buffer EB for reported 20 µL recovery', K.CONDITION)
        y = g.product(which+'_size12_kept', '20 µL reporter library eluate',
                      K.MOLECULAR, state=bound.state)
        residue = g.product(which+'_size12_removed', 'Residual second-cut bead fraction', K.WASTE)
        g.react(which+'_size12', 'Recover reporter DNA after the reported SPRI workup',
                S.CLEANUP, ((bound, R.TEMPLATE), (eluent, R.CONDITION)), (y, residue),
                changes_molecule=False)
        g.discard(residue, 'Excluded from the recovered reporter library; carryover unassigned.')
        qa=g.product(which+'_qc_material','Source TapeStation/Bioanalyzer analytical allocation; amount and assay internals unassembled',K.QC,state=y.state)
        production=g.product(which+'_production','Remaining source reporter DNA library; whole molecules, stock/loading amounts unassembled',K.LIBRARY,state=y.state)
        g.react(which+'_qc_allocation','Separate source analytical aliquot from retained production library',S.SPLIT,((y,R.TEMPLATE),),(qa,production))
        g.mark_terminal(Terminal(qa.id,Disposition.QC,'Source analytical library assessment, not production sequencing material.'))
        y=production
        r2 = sp.TRUSEQ['R2'] if which == 'adt' else sp.NEXTERA['R2']
        i1 = sp.TRUSEQ['I1'] if which == 'adt' else sp.NEXTERA['I1']
        g.sequence(y, SequencingPlan(
            library=g.materials[which + '_pcr_product'].state,
            primers=(sp.TRUSEQ['R1'], r2, i1, sp.TRUSEQ['I2']), acquisition='unspecified',
            limitation=('Published v1.0 ' + which.upper() + ' reporter library. Read 1 starts at the '
                        '10x cell barcode and UMI; Read 2 reads the reporter UMI and 36-base identity. '
                        'The 8-base i7 and i5 indexes identify the library. The generic protocol reports '
                        'no run; the associated manuscript’s barnyard ADT MiSeq run used 28/48/8/8.')))
    g.declare_reviewed_scope(
        ('cells', 'fix', 'fix_reagent', 'fix_wash', 'fix_wash_selection', 'perm', 'perm_reagent',
         'perm_wash', 'perm_wash_selection', 'blocker', 'block', 'block_wash', 'block_wash_selection'),
        'Published NEAT-seq Supplementary Protocol v1.0, steps 2–5 and Oligo Sequences. '
        'This scope covers fixation, nuclear preparation and the named oligo block.',
    )
    for key in ('adt', 'hto_1', 'hto_2', 'hto_3', 'hto_4', 'hto_5'):
        g.declare_reviewed_scope(
            (key+'_oligo', key+'_ssb', key+'_ssb_bind'),
            'Published Supplementary Protocol v1.0, Antibody prep with EcoSSB and Appendix IV. '
            'This covers stocks and association. Exact conjugation and occupancy remain open.',
        )
    for number in range(1, 6):
        g.declare_reviewed_scope(
            (f'hash_{number}', f'hash_wash_{number}', f'hash_wash_{number}_selection'),
            'Published Supplementary Protocol v1.0, steps 6–7, distinct NPC hash and washes '
            'before physical pooling.',
        )
    g.declare_reviewed_scope(
        ('hash_allocation', 'pool_hashes', 'tf_stain', 'tf_wash', 'tf_wash_selection',
         'tagment', 'tagment_reagent', 'multiome', 'multiome_reagent', 'library_allocations',
         'gene_library', 'gene_library_reagent', 'gene_library_product',
         'atac_library_input'),
        'Published Supplementary Protocol v1.0, steps 6–10. Multiome stages are delegated '
        'and represented only at the source-stated handoff.',
    )
    g.declare_reviewed_scope(('multiome_preamp_mix', 'multiome_preamp_primers', 'preamp'),
                             'Published Supplementary Protocol v1.0 step 10 and 10x CG000338 Rev A §4.1.')
    for which in ('adt', 'hto'):
        g.declare_reviewed_scope(
            tuple(f'{which}_{step}' for step in (
                'primer_mix', 'primer_components', 'master_mix', 'master_components', 'index_pcr',
                'spri06', 'size06', 'take75', 'size12_bind', 'size12', 'size12_selection',
                'size12_eluent', 'qc_allocation', 'production',
            )),
            'Published Supplementary Protocol v1.0, steps 10–11 and Appendix IV, reporter '
            'PCR, physical SPRI workflow and separate analytical assessment.',
        )
    return incomplete(g)
def render_page():
    from model_completeness import markup
    import seqprimers as sp

    graph = protocol_graph()
    atac = graph.sequencing['atac_recover_library_kept']
    gene = graph.sequencing['gene_recover_library_kept']
    precursor = graph.materials['adt_aliquot']
    reporter = Workflow(MolecularState('Antibody tag cDNA from Multiome pre-amplification',
                                       (strand_row(precursor.state),)), track_graph=False)
    reporter.react('Add P5/i5 and P7/i7 by index PCR',
                   (strand_row(graph.materials['adt_pcr_product'].state),),
                   name='INFERRED — indexed antibody-tag copy',
                   note='The P5 primer lands on the gel-bead partial Read 1 and the printed P7 primer '
                        'on the reporter handle. The sample index members remain open.')
    reporter.react('Select and recover the reporter library',
                   (strand_row(graph.materials['adt_production'].state),),
                   name='Retained antibody-tag library interval',
                   note='The two-sided bead selection retains the reporter size range for sequencing.')
    return "\n".join((
        head(TITLE), '<main class="wrap">', f"<h1>{TITLE}</h1>",
        '<p><a href="01_neat.html">Research notes</a></p>',
        '<p>NEAT-seq measures nuclear protein reporters, chromatin accessibility and gene '
        'expression from the same cells in separate libraries.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<h3>Antibody tags and hashtags</h3>',
        '<p>The antibody tag identifies the measured protein reporter. The hashtag identifies '
        'the labeled cell sample. The tag oligos carry a 12-base molecular identifier and '
        '36-base reporter identity. The sample indexes on the sequencing library are separate.</p>',
        panel((strand_row(graph.materials['adt_production'].state),), cls='long',
              caption='INFERRED — supplementary v1.0 antibody tag library'),
        sp.read_spec_table((
            sp.read_spec('Read 1', 28, 'Cell identity is inferred from the Multiome-side read.', 'extract'),
            sp.read_spec('Read 2', 48, 'Reporter UMI and identity are inferred from the reporter-side read.', 'extract'),
            sp.read_spec('Index 1 (i7)', 8, 'Sample index', 'demultiplex'),
            sp.read_spec('Index 2 (i5)', 8, 'Sample index', 'demultiplex'),
        ), 'Separate barnyard antibody-tag MiSeq run from the associated manuscript Methods. '
           'The reported lengths and printed reporter order support the inferred mate assignments. '
           'This run mask does not establish cycles for the generic protocol v1.0 or CD4-memory libraries.'),
        '<h3>Accessibility</h3>',
        '<p>Read 1 and Read 2 report the genomic fragment in the recommended Multiome '
        'layout. i7 identifies the sample and i5 carries the cell barcode.</p>',
        '<h3>Gene expression</h3>',
        '<p>In the recommended Multiome layout, Read 1 reports a 16-base cell barcode and '
        '12-base UMI. Read 2 reports transcript cDNA. Both 10-base indexes identify the sample.</p>',
        '<h2>From antibody-tag cDNA to an indexed reporter library</h2>',
        workflow_panel(reporter),
        '<details><summary>Accessibility library and read layout</summary>',
        panel(graph.materials['atac_recover_library_kept'].state.rows(), cls='long',
              caption='INFERRED — Multiome ATAC library architecture'),
        sp.read_spec_table(
            (sp.read_spec(role, cycles, atac.read_uses[role], use)
             for role, cycles, use in (
                 ('Read 1', 50, 'include'), ('Read 2', 49, 'include'),
                 ('Index 1 (i7)', 8, 'demultiplex'), ('Index 2 (i5)', 16, 'extract'))),
            atac.limitation),
        workflow_panel(workflow_from_protocol_graph(
            graph, 'atac_recover_library_kept', stop_steps={'library_allocations'})),
        '</details>',
        '<details><summary>Gene-expression library and read layout</summary>',
        panel(graph.materials['gene_recover_library_kept'].state.rows(), cls='long',
              caption='INFERRED — separate Multiome gene-expression library architecture'),
        sp.read_spec_table(
            (sp.read_spec(role, cycles, gene.read_uses[role], use)
             for role, cycles, use in (
                 ('Read 1', 28, 'extract'), ('Read 2', 90, 'include'),
                 ('Index 1 (i7)', 10, 'demultiplex'), ('Index 2 (i5)', 10, 'demultiplex'))),
            gene.limitation),
        workflow_panel(workflow_from_protocol_graph(
            graph, 'gene_recover_library_kept', stop_steps={'gene_library'})),
        '</details>',
        '<details><summary>Antibody-derived tag workflow</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "adt_production")), '</details>',
        '<details><summary>Separate hashtag workflow</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "hto_production")), '</details>',
        '<details><summary>Scope and unresolved chemistry</summary>', info(LIMIT), markup(graph),
        '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check
    from storage import sources_root
    c=Check();g=protocol_graph();block=blocking_oligo()
    c('Block retains actualterminalcytidine',block.terminal_base,'C')
    c('Blockactualstrand hasddCend',g.materials['blocker'].state.strands['oligo'].mod3,'ddC sugar;no3primeOH')
    c('Coatedstate retains sourceprotein association',g.materials['adt_coated'].state.protein_association.protein,'EcoSSB')
    c('No postSSB purification invented',g.steps['tf_stain'].inputs[1].material,'adt_coated')
    c('Hash aliquots receive distinct prepared source antibodies',len({g.steps['hash_'+str(i)].inputs[1].material for i in range(1,6)}),5)
    c('Five disjointsourcehashaliquots',len(g.steps['hash_allocation'].outputs),5)
    c('Reporter premix supplements rather than replaces the vendor pre-amplification stocks',
      tuple(port.material for port in g.steps['preamp'].inputs[1:]),
      ('multiome_preamp_mix', 'multiome_preamp_primers', 'pre_adt', 'pre_hto'))
    c('ReporterPCRsource22uLallocation',g.steps['adt_index_pcr'].inputs[0].material,'adt_aliquot')
    for which in ("adt", "hto"):
        geometry = g.steps[which + "_index_pcr"].geometry
        c(which.upper() + " P5 primer lands on the bead partial Read 1",
          geometry.forward_hit.covers, ("Bead partial Read 1",))
        c(which.upper() + " P7 primer lands on the copied reporter handle",
          geometry.reverse_hit.covers, ("copied reporter handle",))
    c('Secondselection usestransferredsupernatant',g.steps['adt_size12_bind'].inputs[0].material,'adt_used75')
    c('TransferredSPRIremainder accounted',g.terminals['adt_leftover'].disposition,Disposition.UNRESOLVED)
    c('Antibody-DNA is a molecular conjugate, not plain oligo',g.materials['adt_oligo'].kind,K.MOLECULAR)
    c('Preamp primer components share one actual stock',tuple(g.producer_of(k).id for k in ('pre_adt','pre_hto')),('preamp_primer_components','preamp_primer_components'))
    c('Reporter F/R components share prepared primer mixture',g.producer_of('adt_p5').id,g.producer_of('adt_p7').id)
    c('Reporter master supplies share actual stock provenance',tuple(g.producer_of(k).id for k in ('adt_polymerase','adt_nts','adt_pcr_buffer')),('adt_master_components',)*3)
    c('Source analytical reporter fractions terminate as QC',tuple(g.terminals[k+'_qc_material'].disposition for k in ('adt','hto')),(Disposition.QC,Disposition.QC))
    c('Privatepartialgraph',g.publishable,False)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'s41592-022-01461-y_41592_2022_1461_MOESM1_ESM.pdf.txt'
    if p.exists():
        t=p.read_text();c('PublishedreporterhandleandPSnotation',ADT_HEAD in t and 'AAAAAAAAAAAAAAAAAAAAAAA*A*A' in t,True);c('PublishedterminalddCblockwording','dideoxy' in t and 'cytosine' in t,True)
    else:c.skip('PublishedSItranscription','Externaloriginalabsent')
    c.report()
