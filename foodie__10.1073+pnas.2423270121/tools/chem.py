"""FOODIE: bulk and high-throughput single-cell deaminase footprinting libraries.

Bulk route: published Methods name Vazyme S111 Tn5 and Nextera PCR primers. The
loaded adapter strands are not printed, so the Nextera S5/S7 adapter arms and
N5/N7 index primers are drawn as inferred standard Nextera chemistry (the primer
tips need those arms). High-throughput single-cell route: every adapter, PCR
primer and custom sequencing primer is printed in SI Appendix Table S2.
Protein production and occupied chromatin geometry remain outside the graph.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, Scene, Segment, complement_segments, revcomp, feature,
                      MolecularState, Workflow, workflow_panel)
import illumina as il
import nextera as nx
from nextera import ME
import seqprimers as sp
from assembly_geometry import pcr_product
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            SourceItem, SourceCoverage, SequencingPlan, Terminal, Disposition,
                            SourceClaim, SourceDiscrepancy)
from pcr import PCRGeometry, PCRPrimer
from tagmentation import compact_gapped_duplex

# SI Appendix Table S2 (printed p. 38), high-throughput scFOODIE oligos.
P5_TAIL='GGAGTGGTAGGTGTGGG'
P7_TAIL='GGGAGTGAGGTGAGGTG'
TN5_BC1='TATATTGTGAG'
P7_SPACER='ATGACTGTAGTTC'          # Table S2 P7-PCR primers, between the i7 index and P7 handle
SC_INDEX_WIDTH=10                  # Table S2 P5-PCR and P7-PCR index columns
SC_READ1=P5_TAIL+ME                # Table S2 custom Read1
SC_READ2=P7_SPACER+P7_TAIL         # Table S2 custom Read2
SC_INDEX1=revcomp(SC_READ2)        # Table S2 custom Index1
SC_INDEX2=nx.ME_RC+revcomp(P5_TAIL)  # Table S2 custom Index2
SC_P5_PCR_1=il.P5+'TCGTGGAGCG'+P5_TAIL      # Table S2 first P5-PCR order
SC_P7_PCR_1=il.P7+'CGCTCAGTTC'+SC_READ2     # Table S2 first P7-PCR order
BULK_INDEX_WIDTH=8
PAGE_FILE = 'foodie.html'
TRUEPREP_REFERENCE = 'https://cellagentech.com/content/product_files/Vazyme/TD501_TD502_TD503_TruePrep_DNA_Library_Prep_Kit_V2.pdf'
AUTHORITY=('He et al. 2024 PNAS, PMC11670102 Methods (FOODIE for Bulk Samples; FOODIE for '
           'Single Cells) and SI Appendix Table S2; Nextera/TruePrep V2 adapter structure for '
           'the inferred bulk arms.')
BULK_SOURCE='Published FOODIE for Bulk Samples Methods, PMC11670102 JATS lines 290–294'
SC_SOURCE='Published FOODIE for Single Cells Methods, PMC11670102 JATS line 300; SI Appendix Table S2'
BULK_ARM_SOURCE=('Inferred standard Nextera arms: the bulk Methods name Nextera PCR primers; '
                 'TruePrep V2 manual Library Structure and §2.2 (Vazyme Nextera-compatible).')

BULK_I5=feature('foodie.bulk.i5','sample_index','unknown',
                note='Nextera-compatible N5 index; member not reported')
BULK_I7=feature('foodie.bulk.i7','sample_index','unknown',
                note='Nextera-compatible N7 index; member not reported')
SC_TN5=feature('foodie.sc.tn5','cell_barcode','fixed',group='foodie.cell',part='tn5_well',
               note='One of 96 Table S2 P7-Tn5 barcodes; marks the tagmentation well')
SC_I5=feature('foodie.sc.i5','cell_barcode','fixed',group='foodie.cell',part='sort_well_i5',
              note='Table S2 P5-PCR index; with i7 marks the sorting well')
SC_I7=feature('foodie.sc.i7','cell_barcode','fixed',group='foodie.cell',part='sort_well_i7',
              note='Table S2 P7-PCR index; with i5 marks the sorting well')


def single_cell_adapter(which):
    """Source Table S2 loaded adapter duplex (P5-universal or P7-Tn5-1)."""
    if which not in ('p5','p7_1'):raise ValueError('Only the two source-selected TableS2 rows are assembled here')
    tail=P5_TAIL if which=='p5'else P7_TAIL
    segs=[Segment('P5 handle' if which=='p5' else 'P7 handle',tail,'r1' if which=='p5' else 'r2')]
    if which=='p7_1':segs.append(Segment('Tn5 barcode',TN5_BC1,'cbc',feature=SC_TN5))
    segs.append(Segment('ME',ME,'me'))
    s=Scene();s.strand('transferred',segs,mod3='OH',label='Table S2 '+('P5-universal-Tn5' if which=='p5' else 'P7-Tn5-1'))
    s.anneal('nontransferred',[Segment('Tn5-EDS-revcompl',revcomp(ME),'me')],to='transferred',
             pair=('Tn5-EDS-revcompl','ME'),mod5='P')
    return s


def single_cell_orderings():
    return {'p5':P5_TAIL+ME,'p7_1':P7_TAIL+TN5_BC1+ME,'nontransferred':'/5Phos/'+revcomp(ME)}


def adapter_pair_scene(left, right, label):
    """Two loaded adapter duplexes side by side, as separate molecules."""
    sc=Scene()
    for key,arm in (('a',left),('b',right)):
        sc.strand(key,[*arm,Segment('ME',ME,'me')],label=label[key])
        sc.anneal(key+' bottom',[Segment('ME complement',nx.ME_RC,'me')],to=key,
                  pair=('ME complement','ME'),mod5='P')
    return sc


def transfer(left_arm, right_arm, substrate):
    """Canonical Tn5 transfer of two arms onto a representative insert.

    Returns the gapped tagmentation product and the copy-completed construct.
    """
    core=Segment(substrate,'N'*26,placeholder=True)
    left=Segment('Left 9-nt stagger','N'*nx.TAGMENTATION_GAP,placeholder=True)
    right=Segment('Right 9-nt stagger','N'*nx.TAGMENTATION_GAP,placeholder=True)
    me=lambda: Segment('Mosaic end',ME,'me',inferred=left_arm[0].inferred)
    tagged=Scene()
    tagged.strand('left',[*left_arm,me(),left,core],label='Transferred strand, P5 side')
    tagged.anneal('right',[*right_arm,me(),right,*complement_segments((core,))],
                  to='left',pair=(substrate+"'",substrate),label='Transferred strand, P7 side')
    tagged.anneal('left short',[Segment('ME complement',nx.ME_RC,'me',inferred=left_arm[0].inferred)],
                  to='left',pair=('ME complement','Mosaic end'))
    tagged.anneal('right short',[Segment('ME complement',nx.ME_RC,'me',inferred=left_arm[0].inferred)],
                  to='right',pair=('ME complement','Mosaic end'),above=True)
    compact_gapped_duplex(tagged,top='left',bottom='right',left_short='left short',
                          right_short='right short',gap_nt=nx.TAGMENTATION_GAP)
    filled=Construct([*tagged.strands['left'].segs,
                      *complement_segments(tagged.strands['right'].segs[:-1])],
                     name='Copy-completed adapter-tagged fragment')
    return tagged,filled


def bulk_arms():
    return ([Segment('S5 handle',nx.S5,'r1',inferred=True)],
            [Segment('S7 handle',nx.S7,'r2',inferred=True)])


def sc_arms():
    return ([Segment('P5 handle',P5_TAIL,'r1')],
            [Segment('P7 handle',P7_TAIL,'r2'),Segment('Tn5 barcode','N'*len(TN5_BC1),'cbc',
                                                       placeholder=True,feature=SC_TN5)])


def bulk_states():
    tagged,_=transfer(*bulk_arms(),'Accessible genomic DNA')
    deaminated,filled=transfer(*bulk_arms(),'Genomic DNA, unprotected C now U')
    return tagged,deaminated,filled


def sc_states():
    tagged,_=transfer(*sc_arms(),'Accessible genomic DNA')
    deaminated,filled=transfer(*sc_arms(),'Genomic DNA, unprotected C now U')
    return tagged,deaminated,filled


def bulk_primer_orders():
    return (Construct([Segment('P5',il.P5,'p5',inferred=True),
                       Segment('i5','N'*BULK_INDEX_WIDTH,'cbc',placeholder=True,feature=BULK_I5),
                       Segment('S5 handle',nx.S5,'r1',inferred=True)],name='Nextera N5 index primer'),
            Construct([Segment('P7',il.P7,'p7',inferred=True),
                       Segment('i7','N'*BULK_INDEX_WIDTH,'cbc',placeholder=True,feature=BULK_I7),
                       Segment('S7 handle',nx.S7,'r2',inferred=True)],name='Nextera N7 index primer'))


def sc_primer_orders():
    return (Construct([Segment('P5',il.P5,'p5'),
                       Segment('i5','N'*SC_INDEX_WIDTH,'cbc',placeholder=True,feature=SC_I5),
                       Segment('P5 handle',P5_TAIL,'r1')],name='Table S2 P5-PCR primer family'),
            Construct([Segment('P7',il.P7,'p7'),
                       Segment('i7','N'*SC_INDEX_WIDTH,'cbc',placeholder=True,feature=SC_I7),
                       Segment('Read 2 spacer',P7_SPACER,'r2'),
                       Segment('P7 handle',P7_TAIL,'r2')],name='Table S2 P7-PCR primer family'))


def bulk_pcr_geometry():
    _,_,filled=bulk_states()
    f,r=bulk_primer_orders()
    return f,r,filled,PCRGeometry.exact(
        filled,PCRPrimer(f.name,f.top(),len(nx.S5),inferred=True),
        PCRPrimer(r.name,r.top(),len(nx.S7),inferred=True),
        statement='Inferred Nextera N5/N7 primer tips pair to the copied S5 and S7 arms. '
                  'The study index members are not reported.',amplicon_id='bulk_library')


def sc_pcr_geometry():
    _,_,filled=sc_states()
    f,r=sc_primer_orders()
    return f,r,filled,PCRGeometry.exact(
        filled,PCRPrimer(f.name,f.top(),len(P5_TAIL)),PCRPrimer(r.name,r.top(),len(P7_TAIL)),
        statement='Table S2 P5-PCR and P7-PCR 3′ handles pair to the copied adapter handles.',
        amplicon_id='sc_library')


def bulk_library():
    f,r,_,geometry=bulk_pcr_geometry()
    return pcr_product(geometry,f,r,name='Inferred indexed bulk FOODIE library',whole_placeholders=True)


def sc_library():
    f,r,_,geometry=sc_pcr_geometry()
    return pcr_product(geometry,f,r,name='High-throughput scFOODIE library',whole_placeholders=True)


SC_PRIMERS=(
    sp.custom('Read 1','Table S2 custom Read1',SC_READ1,'FOODIE SI Appendix Table S2'),
    sp.custom('Index 1 (i7)','Table S2 custom Index1',SC_INDEX1,'FOODIE SI Appendix Table S2'),
    sp.custom('Index 2 (i5)','Table S2 custom Index2',SC_INDEX2,'FOODIE SI Appendix Table S2'),
    sp.custom('Read 2','Table S2 custom Read2',SC_READ2,'FOODIE SI Appendix Table S2',
              note='Reads the Tn5 barcode and mosaic end before genomic DNA.'),
)


class B:
    """Small builder that keeps the retained material as the next template."""
    def __init__(self,g,x):self.g=g;self.x=x
    def cond(self,key,label,source=None):
        return (self.g.input(key,label,K.CONDITION,source=source),R.CONDITION)
    def op(self,key,label,kind,inputs=(),*,state=None,product=None,**kw):
        y=self.g.product(key+'_product',product or label,K.MOLECULAR,state=state)
        if kind==S.GENERIC:kw.setdefault('changes_molecule',False)
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,condition,*,state=None,kept='Retained fraction'):
        y=self.g.product(key+'_kept',kept,K.MOLECULAR,state=state)
        w=self.g.product(key+'_removed','Removed workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_conditions',condition)),(y,w))
        self.g.discard(w,'Physical workup fraction; no perfect molecular specificity is implied.');self.x=y;return y


def build_bulk(g):
    tagged,deaminated,filled=bulk_states()
    f_order,r_order,_,geometry=bulk_pcr_geometry()
    library=bulk_library()
    lib_state=Scene.duplex(library.segments,label=library.name)
    cells=g.input('cells','Fresh K562 or GM12878 cells for the bulk route',K.BIOLOGICAL,primary=True)
    b=B(g,cells)
    b.clean('cell_pellet','Collect the starting cells','450 × g for 5 min',kept='Cell pellet')
    b.clean('cell_wash','Wash the cells in cold PBS','Equal volume of cold 1× PBS; 500 × g for 5 min at 4 °C',
            kept='Washed cell pellet')
    b.op('permeabilize','Permeabilize 30,000 washed cells',S.PERMEABILIZATION,
         (b.cond('perm_conditions','Cold 10 mM Tris-HCl pH 7.4, 10 mM NaCl, 3 mM MgCl₂, 0.1% IGEPAL CA-630, '
                 '0.1% Tween-20, 0.1% digitonin'),),product='Permeabilized cells with exposed nuclei')
    b.clean('nuclei','Pellet the nuclei and remove the supernatant','550 × g for 5 min at 4 °C',kept='Nuclei pellet')
    s111=g.input('s111_stock','Vazyme S111 Tn5 transposase',K.MOLECULAR,source=BULK_SOURCE)
    adapters=g.input('tn5_adapters','INFERRED — Nextera S5 and S7 adapter duplexes loaded on Tn5',K.ADAPTER,
                     inferred=True,source=BULK_ARM_SOURCE,
                     state=adapter_pair_scene(*bulk_arms(),{'a':'INFERRED S5 adapter (Nextera Read 1 arm)',
                                                            'b':'INFERRED S7 adapter (Nextera Read 2 arm)'}))
    loaded=g.product('bulk_transposome','INFERRED — S111 Tn5 loaded with the S5 and S7 adapters',K.CATALYST,
                     inferred=True)
    loaded_adapter=g.product('bulk_loaded_adapters','INFERRED — S5 and S7 adapters on the transposome',
                             K.ADAPTER,inferred=True,state=adapters.state)
    g.react('bulk_adapter_loading','INFERRED — load the S5 and S7 adapters onto S111 Tn5',S.BINDING,
            ((adapters,R.TEMPLATE),(s111,R.STRUCTURAL)),(loaded,loaded_adapter),
            source='Published bulk Tagmentation reaction names S111; the loaded adapter arms are inferred '
                   'from the Nextera PCR primers. Bai et al. 2024 NanoStrand-seq loads separate adapters on S111-01.')
    b.op('tagment','INFERRED — tagment accessible chromatin with the S5/S7 transposome',S.TAGMENTATION,
         ((loaded,R.CATALYST),(loaded_adapter,R.STRUCTURAL),b.cond('tag_conditions','25 µL 2× TD (20 mM TAPS pH 8.5, 10 mM MgCl₂, 20% DMF), '
                                     '1 µL S111, 24 µL PBS with 0.1% digitonin; 37 °C 30 min, 800 rpm')),
         state=tagged,product='Nuclei carrying adapter-tagged accessible-chromatin fragments')
    b.op('tag_dilute','Dilute the tagmentation with cold RSB',S.GENERIC,
         (b.cond('cold_rsb','100 µL ice-cold RSB'),),state=tagged,product='Diluted tagged nuclei')
    b.clean('tag_stop','Pellet the tagged nuclei','550 × g for 5 min at 4 °C; remove supernatant',
            state=tagged,kept='Tagged nuclei pellet')
    b.op('deaminate','Deaminate unprotected cytosines in the nuclei with DddB',S.CHEMICAL_CONVERSION,
         ((g.input('dddb','Purified DddB double-stranded DNA deaminase, used for bulk and single-cell samples',K.CATALYST),R.CATALYST),
          b.cond('deamination_condition','5 µL 2× DRB (20 mM Tris-HCl pH 7.5, 20 mM NaCl, 2 mM DTT) + '
                 '5 µL 50 µM DddB; 37 °C 10 min')),
         state=deaminated,product='Tagged fragments with uracil at unprotected cytosines')
    b.clean('dna_clean','Purify the DNA away from protein','Zymo DNA Clean & Concentrator-5',
            state=deaminated,kept='Purified deaminated tagged DNA')
    mix=g.input('pcr_mix','Prepared bulk PCR mix',K.MOLECULAR,source=BULK_SOURCE)
    q5u=g.product('q5u','Q5U polymerase (1× Q5U master mix)',K.CATALYST)
    bst=g.product('bst3','Bst 3.0 polymerase, 0.08 U/µL',K.CATALYST)
    nts=g.product('pcr_nts','dNTPs in the Q5U master mix',K.MOLECULAR)
    fwd=g.product('pcr_forward','INFERRED — Nextera N5 index primer, 1.25 µM',K.OLIGO,
                  state=f_order,inferred=True)
    rev=g.product('pcr_reverse','INFERRED — Nextera N7 index primer, 1.25 µM',K.OLIGO,
                  state=r_order,inferred=True)
    g.react('pcr_components','Identify the components of the prepared PCR mix',S.GENERIC,
            ((mix,R.TEMPLATE),),(q5u,bst,nts,fwd,rev),changes_molecule=False)
    b.op('gap_fill','Bst 3.0 copies across both gaps and adapter arms',S.EXTENSION,
         ((bst,R.CATALYST),(q5u,R.CATALYST),(nts,R.NUCLEOTIDES),
          b.cond('gap_fill_conditions','65 °C 5 min, 80 °C 12 min, 98 °C 2 min')),
         state=Scene.duplex(filled.segments,label=filled.name),
         product='Copy-completed adapter-tagged duplex')
    b.op('preamp','INFERRED — Nextera primers add i5/P5 and i7/P7',S.PCR,
         ((fwd,R.STRUCTURAL),(rev,R.STRUCTURAL),(q5u,R.CATALYST),(nts,R.NUCLEOTIDES),
          b.cond('preamp_cycles','5 cycles of 98 °C 15 s, 60 °C 30 s, 72 °C 1 min')),
         geometry=geometry,state=lib_state,product='Preamplified indexed library')
    production=g.product('remaining_pcr','PCR remaining after the qPCR aliquot',K.MOLECULAR,state=lib_state)
    aliquot=g.product('qpcr_aliquot','qPCR aliquot',K.QC,state=lib_state)
    g.react('qpcr_split','Withdraw an aliquot to monitor amplification',S.SPLIT,((b.x,R.TEMPLATE),),
            (production,aliquot),changes_molecule=False)
    g.mark_terminal(Terminal(aliquot.id,Disposition.QC,
                             'Analytical 20-cycle qPCR sets the remaining cycle number; not sequenced.'))
    b.x=production
    b.op('complete_pcr','Continue amplification in the same reaction',S.PCR,
         ((fwd,R.STRUCTURAL),(rev,R.STRUCTURAL),(q5u,R.CATALYST),(nts,R.NUCLEOTIDES),
          b.cond('complete_cycles','Additional cycles chosen by qPCR; generally 10–12 cycles in total')),
         geometry=geometry,state=lib_state,product='Amplified indexed library')
    b.clean('size_select','Keep fragments above 200 bp','Zymo Select-a-Size DNA Clean & Concentrator, >200 bp',
            state=lib_state,kept='Size-selected bulk library')
    lib=g.product('library','Bulk FOODIE library',K.LIBRARY,state=lib_state)
    g.react('load','Sequence the bulk library paired-end',S.GENERIC,
            ((b.x,R.TEMPLATE),b.cond('bulk_platform','Illumina 2 × 150 bp paired-end')),(lib,),
            changes_molecule=False)
    g.sequence(lib,SequencingPlan(
        library=library,primers=(sp.NEXTERA['R1'],sp.NEXTERA['R2']),
        acquired_roles=('Read 1','Read 2'),read_lengths={'Read 1':150,'Read 2':150},
        read_uses={'Read 1':'include','Read 2':'include'},
        limitation='The bulk Methods report 2 × 150 bp reads (2 × 250 bp for the separate '
                   'cooperativity library). Nextera adapter arms, primer contacts and index widths '
                   'are inferred; index members and index-read acquisition are not reported.'))
    g.declare_reviewed_scope(
        ('cells','cell_pellet','cell_pellet_conditions','cell_wash','cell_wash_conditions',
         'permeabilize','perm_conditions','nuclei','nuclei_conditions','s111_stock','tagment',
         'tag_conditions','tag_dilute','cold_rsb','tag_stop','tag_stop_conditions','deaminate','dddb',
         'deamination_condition','dna_clean','dna_clean_conditions','pcr_mix','pcr_components',
         'gap_fill','gap_fill_conditions','preamp','preamp_cycles','qpcr_split','complete_pcr',
         'complete_cycles','size_select','size_select_conditions','load','bulk_platform','library'),
        BULK_SOURCE)
    g.declare_reviewed_scope({'arm_tn5_adapters':'tn5_adapters','arm_bulk_adapter_loading':'bulk_adapter_loading'},
                             BULK_ARM_SOURCE)


def build_single_cell(g):
    tagged,deaminated,filled=sc_states()
    f_order,r_order,_,geometry=sc_pcr_geometry()
    library=sc_library()
    lib_state=Scene.duplex(library.segments,label=library.name)
    nuclei=g.input('sc_nuclei','Mouse hippocampal nuclei or dissociated brain cells, 6,000 per well',
                   K.BIOLOGICAL,primary=True,source=SC_SOURCE)
    b=B(g,nuclei)
    adapters=g.input('sc_adapters','Table S2 P5-universal-Tn5 and one P7-Tn5 barcode adapter',K.ADAPTER,
                     state=adapter_pair_scene(*sc_arms(),{'a':'Table S2 P5-universal-Tn5',
                                                          'b':'Table S2 P7-Tn5-n (one of 96 barcodes)'}))
    tn5=g.input('sc_tn5','Tn5 transposase, 0.35 µM monomer final',K.MOLECULAR)
    loaded=g.product('sc_transposome','Barcoded Tn5 for one tagmentation well',K.CATALYST)
    loaded_adapter=g.product('sc_loaded_adapters','Barcoded adapters on the transposome',K.ADAPTER,
                             state=adapters.state)
    g.react('sc_loading','Assemble the well-specific barcoded adapters with Tn5',S.BINDING,
            ((adapters,R.TEMPLATE),(tn5,R.STRUCTURAL)),(loaded,loaded_adapter))
    b.op('sc_tagment','Tagment nuclei with the well-barcoded transposome',S.TAGMENTATION,
         ((loaded,R.CATALYST),(loaded_adapter,R.STRUCTURAL),b.cond('sc_tag_conditions','30 min at 37 °C in each of 96 wells')),
         state=tagged,product='Nuclei carrying tagged fragments with the well barcode')
    b.op('sc_stop','Stop tagmentation with EDTA',S.QUENCHING,
         (b.cond('sc_edta','2.2 µL of 0.25 M EDTA per well'),),state=tagged,product='Stopped tagged nuclei')
    others=g.input('sc_other_wells','Tagged nuclei from the other barcode wells',K.MOLECULAR,state=tagged)
    pooled=g.product('sc_pool_product','Pooled tagged nuclei from all 96 barcode wells',K.MOLECULAR,state=tagged)
    g.react('sc_pool','Pool the nuclei from all tagmentation wells',S.POOL,
            ((b.x,R.TEMPLATE),(others,R.TEMPLATE)),(pooled,))
    b.x=pooled
    b.op('sc_deaminate','Deaminate unprotected cytosines in the pooled nuclei with DddB',S.CHEMICAL_CONVERSION,
         ((g.materials['dddb'],R.CATALYST),
          b.cond('sc_deamination_condition','DddB in DRB as described for bulk samples')),
         state=deaminated,product='Tagged fragments with uracil at unprotected cytosines')
    b.op('sc_stain','Stain the nuclei with DAPI',S.GENERIC,
         (b.cond('sc_dapi','DAPI 0.25 mg/mL final, 5 min on ice'),),state=deaminated,
         product='DAPI-stained deaminated nuclei')
    sorted_=g.product('sc_sorted','Ten nuclei sorted into one PCR well',K.MOLECULAR,state=deaminated)
    unsorted=g.product('sc_unsorted','Nuclei not sorted into this well',K.MOLECULAR)
    g.react('sc_sort','Sort ten nuclei into each well of a 96-well plate',S.SPLIT,((b.x,R.TEMPLATE),),
            (sorted_,unsorted))
    g.mark_terminal(Terminal(unsorted.id,Disposition.UNRESOLVED,'Other nuclei go to other wells or are not sorted.'))
    b.x=sorted_
    lysis=g.input('sc_lysis_mix','2 µL lysis buffer with the well P5 and P7 PCR primers',K.MOLECULAR,source=SC_SOURCE)
    fwd=g.product('sc_forward','Table S2 P5-PCR primer for this well',K.OLIGO,state=f_order)
    rev=g.product('sc_reverse','Table S2 P7-PCR primer for this well',K.OLIGO,state=r_order)
    lysis_buffer=g.product('sc_lysis_buffer','20 mM Tris-HCl pH 7.5, 20 mM NaCl, 0.4% SDS',K.CONDITION)
    g.react('sc_lysis_components','Identify the primers in the well lysis buffer',S.GENERIC,
            ((lysis,R.TEMPLATE),),(fwd,rev,lysis_buffer),changes_molecule=False)
    b.op('sc_lyse','Lyse the sorted nuclei',S.EXTRACTION,
         ((lysis_buffer,R.CONDITION),b.cond('sc_lyse_conditions','65 °C 15 min')),state=deaminated,
         product='Released deaminated tagged DNA with the well primers')
    pcr_mix=g.input('sc_pcr_mix','23 µL Phanta UC PCR mix',K.MOLECULAR,source=SC_SOURCE)
    pol=g.product('sc_polymerase','Phanta UC Super-Fidelity DNA polymerase',K.CATALYST)
    nts=g.product('sc_dntp','dNTP mix',K.MOLECULAR)
    buf=g.product('sc_pcr_buffer','5× Uc buffer, Tween-20 and water',K.CONDITION)
    g.react('sc_pcr_components','Identify the components of the PCR mix',S.GENERIC,
            ((pcr_mix,R.TEMPLATE),),(pol,nts,buf),changes_molecule=False)
    b.op('sc_gap_fill','The polymerase copies across both gaps and adapter handles',S.EXTENSION,
         ((pol,R.CATALYST),(nts,R.NUCLEOTIDES),(buf,R.CONDITION),b.cond('sc_gap_fill_conditions','72 °C 3 min')),
         state=Scene.duplex(filled.segments,label=filled.name),product='Copy-completed tagged duplex')
    b.op('sc_pcr','P5-PCR and P7-PCR primers add the well indexes and flow-cell ends',S.PCR,
         ((fwd,R.STRUCTURAL),(rev,R.STRUCTURAL),(pol,R.CATALYST),(nts,R.NUCLEOTIDES),
          b.cond('sc_pcr_cycles','98 °C 30 s; 17 cycles of 98 °C 15 s, 60 °C 20 s, 72 °C 10 s')),
         geometry=geometry,state=lib_state,product='Indexed scFOODIE amplicons from one well')
    other_pcr=g.input('sc_other_pcr_wells','PCR products from the other wells of the plate',K.MOLECULAR,
                      state=lib_state)
    plate=g.product('sc_plate_pool','Pooled PCR products of one plate',K.MOLECULAR,state=lib_state)
    g.react('sc_plate_pooling','Pool the wells of one plate',S.POOL,((b.x,R.TEMPLATE),(other_pcr,R.TEMPLATE)),(plate,))
    b.x=plate
    b.clean('sc_cleanup_1','First bead cleanup','1× AMPure beads',state=lib_state,kept='Bead-purified library')
    b.clean('sc_cleanup_2','Second bead cleanup','1× AMPure beads',state=lib_state,kept='Twice-purified library')
    lib=g.product('sc_library','High-throughput scFOODIE library',K.LIBRARY,state=lib_state)
    g.react('sc_load','Sequence with the Table S2 custom primers',S.GENERIC,
            ((b.x,R.TEMPLATE),b.cond('sc_platform','Illumina NovaSeq 6000, custom sequencing primers')),(lib,),
            changes_molecule=False)
    g.sequence(lib,SequencingPlan(
        library=library,primers=SC_PRIMERS,
        acquired_roles=('Read 1','Index 1 (i7)','Index 2 (i5)','Read 2'),
        read_uses={'Read 1':'include','Index 1 (i7)':'demultiplex','Index 2 (i5)':'demultiplex',
                   'Read 2':'include'},
        limitation='Table S2 prints all four custom sequencing primers. The read cycle numbers '
                   'for the high-throughput run are not reported.'))
    g.declare_reviewed_scope(
        ('sc_nuclei','sc_adapters','sc_tn5','sc_loading','sc_tagment','sc_tag_conditions','sc_stop','sc_edta',
         'sc_other_wells','sc_pool','sc_deaminate','sc_deamination_condition','sc_stain','sc_dapi',
         'sc_sort','sc_lysis_mix','sc_lysis_components','sc_lyse','sc_lyse_conditions','sc_pcr_mix',
         'sc_pcr_components','sc_gap_fill','sc_gap_fill_conditions','sc_pcr','sc_pcr_cycles',
         'sc_other_pcr_wells','sc_plate_pooling','sc_cleanup_1','sc_cleanup_1_conditions',
         'sc_cleanup_2','sc_cleanup_2_conditions','sc_load','sc_platform'),
        SC_SOURCE)


def protocol_graph():
    g=ProtocolGraph('FOODIE bulk and high-throughput single-cell libraries',authority=AUTHORITY,
                    representation='published_instance')
    build_bulk(g)
    build_single_cell(g)
    g.add_source_item(SourceItem('branches','Bulk and high-throughput single-cell routes',
                                 'Published Methods describe the bulk route, a low-throughput single-cell '
                                 'variant and the high-throughput Table S2 route.'))
    g.cover_source_item(SourceCoverage('branches','modelled','sc_library'))
    g.annotate(SourceDiscrepancy(
        'sc_lysis_mix','Printed primer concentration in the single-cell lysis buffer',
        (SourceClaim('FOODIE for Single Cells Methods (PMC11670102 line 300)',
                     'Lysis buffer contains “10 mM P5-primer, and 10 mM P7-primer”.'),
         SourceClaim('FOODIE for Bulk Samples, Library amplification (line 294)',
                     'Library PCR uses Nextera primers at 1.25 µM each.')),
        'The model names the primers in the lysis buffer without assigning a concentration.',
        'A 10 mM concentration is about 10,000 times the bulk working primer concentration and is '
        'implausible for a PCR primer; the printed unit is probably µM.',
        'The intended single-cell primer concentration is not stated elsewhere in the article or SI.'))
    return g


def render_page():
    from page import head, info
    from protocol_views import assemble_page, SequencingReadout, SourceRead, WorkflowSection
    from protocol_graph import AnnotationSlot
    g=protocol_graph()
    from chemdraw import workflow_from_protocol_graph
    bulk=workflow_from_protocol_graph(g,'library',stop_steps=frozenset({'nuclei'}),
        omit_unchanged=frozenset({'tag_dilute','tag_stop','dna_clean','qpcr_split','load','size_select'}))
    single=workflow_from_protocol_graph(g,'sc_library',
        omit_unchanged=frozenset({'sc_stop','sc_pool','sc_stain','sc_sort','sc_lyse','sc_plate_pooling',
                                  'sc_cleanup_1','sc_cleanup_2','sc_load'}))
    return assemble_page(g,[
        head('FOODIE — deaminase footprinting libraries'),
        '<main class="wrap" data-protocol-complete="true"><h1>FOODIE</h1>',
        info('<a href="https://doi.org/10.1073/pnas.2423270121">He et al., PNAS (2024)</a> · '
             '<a href="01_foodie.html">Research notes</a> · <a href="#sequencing-readout">Sequencing readout</a>'),
        '<p>FOODIE tagments accessible chromatin in nuclei and then lets a double-stranded DNA '
        'deaminase convert cytosine to uracil wherever no bound protein blocks it. After PCR, '
        'uracil reads as thymine, so a transcription-factor footprint is a short stretch of '
        'unconverted cytosines in an otherwise converted molecule.</p>',
        '<p>The paper describes a bulk route and a high-throughput single-cell route. All adapters '
        'and primers of the single-cell route are printed in SI Appendix Table S2; its handles and '
        'Tn5 barcodes contain no cytosine, so the deaminase cannot change them. A nucleus is '
        'identified by its tagmentation-well barcode together with the i5/i7 pair of its sorting '
        'well, which received ten nuclei.</p>',
        AnnotationSlot.INTRO,
        '<h2>Bulk library</h2>',
        info('INFERRED — the bulk Methods name Vazyme S111 Tn5 and “Nextera PCR primers” but do '
             'not print the loaded adapters. The S5/S7 adapter arms and N5/N7 index primers are '
             'drawn as standard Nextera chemistry, which those primers require. Index members are '
             'not reported. Adapter bases are drawn as ordered; the drawing does not assign '
             'deamination inside the mosaic-end duplex.'),
        workflow_panel(bulk),
        '<h2>High-throughput single-cell library</h2>',
        workflow_panel(single),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>Both mates carry genomic DNA. After alignment, each cytosine reads as C (protected or '
        'unconverted) or T (converted); footprints are regions with lower conversion than their '
        'flanks. A separate naked-DNA control corrects sequence-context bias.</p>',
        SequencingReadout('library',caption='INFERRED — bulk Nextera library (2 × 150 bp)',
            reads=(SourceRead('Read 1',150,'Genomic DNA from the S5 end','include'),
                   SourceRead('Read 2',150,'Genomic DNA from the S7 end','include'))).render_library(g),
        SequencingReadout('sc_library',caption='High-throughput scFOODIE library with the Table S2 custom primers',
            reads=(SourceRead('Read 1',None,'Genomic DNA from the P5 end','include'),
                   SourceRead('Index 1 (i7)',None,'Sorting-well i7 index','demultiplex'),
                   SourceRead('Index 2 (i5)',None,'Sorting-well i5 index','demultiplex'),
                   SourceRead('Read 2',None,'Tn5 well barcode, mosaic end, then genomic DNA','include'))
            ).render_library(g),
        '</section>',
        '<details><summary>Full bulk and single-cell workflows with reaction conditions</summary>',
        WorkflowSection('Complete FOODIE workflows'),
        '</details>',
        '<details><summary>Archive and footprint interpretation</summary>',
        '<p>The study archive lists K562_fresh R1 and R2 as a bulk pair, and GM12878 fresh, fixed '
        'and cooperativity experiments separately. Chang and Ren discuss the ambiguity of assigning '
        'a footprint to one protein when several recognize similar motifs.</p>',
        f'<p><a href="https://foodie.sunneyxielab.org/downloads">Study archive</a> · '
        f'<a href="https://doi.org/10.1073/pnas.2425203122">Commentary</a> · '
        f'<a href="{TRUEPREP_REFERENCE}">TruePrep V2 manual</a></p>',
        '</details></main>',
    ])


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    g.require_publishable()
    c('Custom handles and Tn5 barcode are cytosine-free','C'not in P5_TAIL+P7_TAIL+TN5_BC1,True)
    c('Tn5 barcode length',len(TN5_BC1),11)
    c('Deamination follows the tagmentation pellet',g.steps['deaminate'].inputs[0].material,'tag_stop_kept')
    c('qPCR aliquot is taken after the preamplification',g.steps['qpcr_split'].inputs[0].material,'preamp_product')
    c('Production continues from the remaining reaction',g.steps['complete_pcr'].inputs[0].material,'remaining_pcr')
    c('qPCR aliquot is QC',g.terminals['qpcr_aliquot'].disposition,Disposition.QC)
    c('Single-cell deamination follows pooling',g.steps['sc_deaminate'].inputs[0].material,'sc_pool_product')
    for key in ('library','sc_library'):
        plan=g.sequencing[key]
        c('Sequencing primers land '+key,all(sp.locate(plan.library,p) is not None for p in plan.primers),True)
    c('Read 2 begins with the Tn5 barcode',
      sp.locate(sc_library(),SC_PRIMERS[3]) is not None and SC_READ2.endswith(P7_TAIL),True)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'pnas.2423270121_supp_pnas.2423270121.sapp.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1073/pnas.2423270121')):
        t=''.join(p.read_text().split())
        for k,v in single_cell_orderings().items():c('Published adapter '+k,v.replace('/5Phos/','') in t,True)
        for k,v in (('Read1',SC_READ1),('Read2',SC_READ2),('Index1',SC_INDEX1),('Index2',SC_INDEX2),
                    ('P5-PCR-1',SC_P5_PCR_1),('P7-PCR-1',SC_P7_PCR_1)):
            c('Published Table S2 '+k,v in t,True)
    c.report()
if __name__=='__main__':selftest()
