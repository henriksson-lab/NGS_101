from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import MolecularState, Scene, Segment, Workflow, complement_segments, revcomp, feature
from protocol_graph import (DepositedReadLayout, Disposition, InputRole as R, MaterialKind as K, SourceCoverage, SourceDiscrepancy, SourceClaim, AnnotationSlot,
                            ProtocolGraph, SequencingPlan, SourceItem, StepKind as S, Terminal)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
class B:
    def __init__(self,title,authority,start,kind=K.BIOLOGICAL):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,kind,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Mixture including incomplete, unreacted and off-target classes; occupancy and recovery unassigned',reason=None,state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']=reason or 'Positive source operation; complete occupied molecular inputs/products and historical formulation unassembled, not a missing-information conclusion.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,condition=None,extra=()):
        y=self.g.product(key+'_kept','Retained fraction; yield and carryover unassigned',K.MOLECULAR);w=self.g.product(key+'_waste','Separated workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',condition or label))+tuple(extra),(y,w));self.g.discard(w,'Actual workup fraction excluded; no perfect specificity or molecular yield claim.');self.x=y
    def split(self,key,label,selected,remainder,disposition=Disposition.UNRESOLVED):
        y=self.g.product(key+'_selected',selected,K.MOLECULAR,state=self.x.state)
        remainder_kind = K.QC if disposition is Disposition.QC else K.MOLECULAR
        r=self.g.product(key+'_remainder',remainder,remainder_kind,state=self.x.state)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r));self.g.mark_terminal(Terminal(r.id,disposition,remainder));self.x=y;return y

import re
from illumina import P5,P7,TRUSEQ_READ1,TRUSEQ_READ2
from nextera import ME,ME_RC,ADAPTOR_S5
SOURCE_ORDERS={'21.068C-8N': 'ACACTCTTTCCCTACACGACGCTCTTCCGATCTGCTANNNNNNNN',
 '22tn5.003A': 'A*C*ACTCTTTCCCTACACGACGCTCTTCCGATCTGCTACACATAGATGTGTATAAGAGACAG',
 '22tn5.MOS-3p': 'CTGTCTCTTATACACATCT/3Phos/',
 '22tn5.005': '/5Phos/NNNNNNATGTGTAAATCCATTCGAGACACTGAGAGT*C*A/3Phos/',
 '22tn5.006': '/5Phos/NNNNNNATGTGTAAATCCATAGCAGCGTAAGTGGTA*G*G/3Phos/',
 '21.006G1': '/5Phos/GTTCAGACGTGTGCTCTTCCGATCTTAGCTNWWNNNNWWSWNNNWSWNNNWSWWNNNNWWNTGACTCTCAGTGTCTCGAGGACCATAATACGACTCACTATAGCAAATT',
 '21.007G1': '/5Phos/GCTCTTCCGATCTTAGCTNWWNNNNWWSWNNNWSWNNNWSWWNNNNWWNCCTACCACTTACGCTGCTTCTACTGGACCATAATACGACTCACTATAGCAATACGACCAC',
 'splint6F5': 'GTCTGAACAATTTGCT',
 'splint7F5': 'GGAAGAGCGTGGTCGT',
 '21.004G1-BC': '/5Phos/CCTACCACTTACGCNWNNNWWSWNNNWSWNNNWSWWNNNNWNCTGTCTCTTATACACATCTGACGCTGCCGACGAXXXXXXGTGACTGGAGTTCAGACGTGTGC*T*C',
 '21.004G2-BC': '/5Phos/CCTACCACTTACGCATNNWWWNNWSNNNSWNWNWNWSNWNNNNWCTGTCTCTTATACACATCTGACGCTGCCGACGAXXXXXXGTGACTGGAGTTCAGACGTGTGC*T*C',
 '21.073pt': 'CAATACGACCACGCT*C*T',
 '21.074B': '/5Phos/TGACTCTCAGTGTCTCGAGGTTGCTATAGTGAGTCGTATTAT*A*T/3Phos/',
 '21.075': 'GCTATAATACGACTCACTATAGCAA/3Phos/',
 '21.077': 'CAAGCAGAAGACGGCATACGAGATGCAATACGACCACGCTCT',
 '21.085': 'ACACTCTTTCCCTACACG',
 '21.077-G1': 'CAAGCAGAAGACGGCATACGAGATGCAATACGACCACGCTCTTCCGATCTTAGCT',
 '21.076BB': 'AATGATACGGCGACCACCGAGATCTACACTGCAACCTCGAGACACTGAGAGTCA',
 '4E4.interf1': 'TTTTTTTTTTCCTACCACTTACGC/3Phos/',
 '4E.interf2': 'TTTTTTTTTTGAGCACACGTCTGAACTC/3Phos/',
 '21.081b': 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCTGCTA',
 '21.046G1-BC': 'CAAGCAGAAGACGGCATACGAGATXXXXXXGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCTTAGCT',
 'SBS3B': 'TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG'}
AUTHORITY='PublishedPMC12339006.2main40–76/190–240 +publishedSI1S2/S3/S4actualPDFp6–8 +publishedTable3MOESM5actualXLSXZIP/XML;3originals. RNAmodality, no 2019/companionrecipe inheritance.'
ARCHIVES = {
    'cdna': DepositedReadLayout('SRR32360557', (('Read 1', 112), ('Read 2', 44)),
                               'https://www.ncbi.nlm.nih.gov/sra/SRR32360557'),
    'uei': DepositedReadLayout('SRR32360591', (('Read 1', 112), ('Read 2', 44)),
                              'https://www.ncbi.nlm.nih.gov/sra/SRR32360591'),
}
CIRCLES={'21.006G1':'splint6F5','21.007G1':'splint7F5'}
UEI_NAMES={'21.004G1-BC','21.004G2-BC'}
def parsed(name):
    order=SOURCE_ORDERS[name];body=re.sub(r'/[^/]+/','',order);ps=tuple(len(body[:i].replace('*',''))for i,c in enumerate(body)if c=='*');return body.replace('*',''),('P'if order.startswith('/5Phos/')else''),('P'if order.endswith('/3Phos/')else''),ps

def oligo_scene(name):
    seq,m5,m3,ps=parsed(name);parts=[]
    for i,block in enumerate(re.findall('[ACGT]+|[NWSRYKMBDHV]+|X+',seq)):
        kw={};placeholder=bool(set(block)-set('ACGT'))
        if placeholder and not block.startswith('X') and name in CIRCLES:kw['feature']=feature('volumetric.umi_'+('i'if name=='21.006G1'else'ii'),'umi','degenerate')
        elif placeholder and not block.startswith('X') and name in UEI_NAMES:kw['feature']=feature('volumetric.event','molecular_complex_barcode','degenerate',note='UEI identifies joining event, not cell or sample')
        elif block.startswith('X'):kw['feature']=feature('volumetric.sample','sample_index','unknown',note='SI1S3 arbitrary6ntsamplebarcode; actualvalueunassigned')
        # Reuse exact canonical bases when a source block equals a canonical sequence.
        block=next((x for x in (P5,P7,TRUSEQ_READ1,TRUSEQ_READ2,ME,ME_RC,ADAPTOR_S5)if x==block),block)
        parts.append(Segment(name+' block'+str(i),block,placeholder=placeholder,**kw))
    s=Scene();s.strand('oligo',parts,mod5=m5,mod3=m3)
    if ps:s.note('oligo','Source phosphorothioate bonds after nucleotide '+','.join(map(str,ps)))
    if name in ('22tn5.005','22tn5.006'):s.ligation_end('oligo',parts[0].name,kind='splinted',polarity='5-prime',owner='adapter',text='Source5P/N6RNA-splintedend; occupiedRNA/junctionunassembled')
    return s

def local_circle_window(name):
    seq,_,_,_=parsed(name);splint=parsed(CIRCLES[name])[0];window=seq[-8:]+seq[:8]
    if revcomp(splint)!=window:raise ValueError('Sourcecircle/splintterminalwindow doesnotpair')
    s=Scene();s.strand('ends',[Segment('source terminal window',window)]);s.anneal('splint',[Segment('source short splint',splint)],to='ends',pair=('source short splint','source terminal window'));s.note('ends','Local last8+first8 closure window only; fullcircle/occupiedligationproduct unassembled');return s

def tn5_duplex():
    seq,_,_,ps=parsed('22tn5.003A');short=parsed('22tn5.MOS-3p')[0]
    if not seq.endswith(ME)or short!=ME_RC:raise ValueError('SourceMEinterface mismatch')
    s=Scene();s.strand('long',[Segment('source prefix',seq[:-len(ME)]),Segment('source ME',ME)]);s.anneal('short',[Segment('source reverse ME',ME_RC)],to='long',pair=('source reverse ME','source ME'),mod3='P');s.note('long','SourcePSafter '+','.join(map(str,ps))+'; shortstrand3P retained, not changedto5P');return s

def oligo_input(b,key,name,label):
    seq,m5,m3,ps=parsed(name);return b.g.input(key,label,K.OLIGO,state=oligo_scene(name),chemical_state={'source_ordering':SOURCE_ORDERS[name],'phosphorothioate_after':ps,'five_prime':m5,'three_prime':m3})
def pcr_inputs(b,key,kind):
    names=('21.046G1-BC','21.081b')if kind=='cdna'else('21.077-G1','21.076BB','4E4.interf1','4E.interf2')
    stock=b.g.input(key+'_master','One prepared '+kind+' PCR stock: Platinum Taq HiFi (0.02 U/µl), 200 µM dNTP, 2 mM MgSO4, 1× HiFi buffer, 300 nM of each primer'+('; 3.3 µM of each 3′-phosphate-capped interference oligo and 5% DMSO'if kind=='uei'else''),K.MOLECULAR);out=[];ins=[]
    for suffix,k,r in [('enzyme',K.CATALYST,R.CATALYST),('nt',K.MOLECULAR,R.NUCLEOTIDES),('buffer',K.CONDITION,R.CONDITION)]:
        x=b.g.product(key+'_'+suffix,'Co-present '+suffix+' of the same PCR stock',k);out.append(x);ins.append((x,r))
    for i,name in enumerate(names):
        x=b.g.product(key+'_oligo'+str(i),('3′-phosphate-capped interference oligo, not a PCR primer: 'if i>=2 else'PCR primer ')+name,K.OLIGO,state=oligo_scene(name),chemical_state={'source_ordering':SOURCE_ORDERS[name],'three_prime':parsed(name)[2]});out.append(x);ins.append((x,R.STRUCTURAL))
    b.g.react(key+'_components','Draw the enzyme, nucleotides, buffer and oligos from one prepared PCR stock',S.GENERIC,((stock,R.TEMPLATE),),tuple(out),changes_molecule=False);return tuple(ins)
def oligo_parts(name):
    return oligo_scene(name).strands['oligo'].segs


def identifier_region(name, label):
    part, = (part for part in oligo_parts(name) if part.feature and part.feature.role != 'sample_index')
    return Segment(label, 'N' * len(part.top), placeholder=True, inferred=True, feature=part.feature)


def library_amplicons():
    """Conditional regions from published Fig. S1 and the Table S3 primer orders."""
    umi_i = identifier_region('21.006G1', 'Type I UMI')
    umi_ii = identifier_region('21.007G1', 'Type II UMI')
    event = identifier_region('21.004G1-BC', 'Proximity-event identifier')
    cdna = Scene.duplex([
        *oligo_parts('21.046G1-BC'),
        Segment('Unassigned intervening adapter region', 'X' * 8, placeholder=True),
        umi_i,
        Segment('Transcript-derived insert and unassigned flanks', 'N' * 24, placeholder=True),
        *complement_segments(oligo_parts('21.081b')),
    ], label='INFERRED — cDNA duplex with one representative type I UMI region')
    uei = Scene.duplex([
        *oligo_parts('21.077-G1'),
        Segment('Unassigned intervening adapter region', 'X' * 8, placeholder=True),
        umi_ii,
        Segment('Unassigned linker region before the event code', 'X' * 8, placeholder=True),
        event,
        Segment('Unassigned linker region after the event code', 'X' * 8, placeholder=True),
        umi_i,
        Segment('Unassigned distal adapter region', 'X' * 8, placeholder=True),
        *complement_segments(oligo_parts('21.076BB')),
    ], label='INFERRED — UEI duplex with both UMI regions and one event-code region')
    return {'cdna': cdna, 'uei': uei}


def recovered_rt_intervals():
    scene = Scene()
    for kind, primer in (('cDNA', '21.085'), ('UEI', '21.077')):
        scene.strand(kind, [
            *oligo_parts(primer),
            Segment('Copied IVT-derived nucleotides; full interval unassigned', 'N' * 24,
                    placeholder=True),
        ], label=f'INFERRED — selected {kind} copy after extension of {primer}')
    return scene


def protocol_graph():
    b=B('Volumetric DNA microscopy enhanced-preRCA embryo RNA/proximity preparation',AUTHORITY,'24 hpf zebrafish embryo; upstream culture outside the graph');g=b.g
    # --- embryo preparation (Methods: Preparation of zebrafish embryos) ---
    b.op('prepare','Dechorionate the embryos',S.GENERIC,(b.stock('pronase','Pronase, 1 mg/ml'),b.cond('prep_conditions','28 °C for 5 min')),product='Dechorionated embryos')
    b.op('fix_embryos','Fix the embryos',S.CROSS_LINKING,(b.cond('fix_conditions','4% paraformaldehyde in 1× PBS at 4 °C overnight'),),product='Fixed embryos; crosslink distribution unassigned')
    b.op('dehydrate','Dehydrate in methanol and store frozen',S.GENERIC,(b.cond('dehydrate_conditions','100% methanol for 15–30 min at room temperature; at least 2 h at −80 °C'),),product='Dehydrated embryos')
    b.op('rehydrate','Rehydrate and wash the embryos',S.GENERIC,(b.cond('rehydrate_conditions','75%, 50% and 25% methanol in 1× PBS, 5 min each; four PBST washes of 5 min'),),product='Rehydrated embryos')
    b.op('permeabilize','Permeabilize with thermolabile proteinase K',S.PERMEABILIZATION,(b.stock('thermo_pk','Thermolabile proteinase K, 5 × 10−5 U/µl'),b.cond('pk_program','12 min at room temperature, then 55 °C for 15 min')));b.clean('pk_wash','Wash the embryos','Four PBST washes of 5 min')
    # --- in situ RT (Methods: In situ RT) ---
    b.op('pre_rt','Denature RNA before reverse transcription',S.THERMAL_TREATMENT,(b.stock('pre_rt_carriers','Superase-In, recombinant albumin and DTT in the pre-RT buffer',K.MOLECULAR,R.STRUCTURAL),b.cond('pre_rt_buffer','20% formamide, 0.5 U/µl Superase-In, 4.4 mM DTT, 0.5 µg/µl albumin, 1× PBS; 4 °C for 1 h at 10 rpm, 65 °C for 10 min, then 4 °C')));b.clean('pre_rt_rinse','Rinse the embryos','One water rinse')
    primer=oligo_input(b,'initial_rt_primer','21.068C-8N','RT primer 21.068C-8N; its N8 window primes at random and is not a molecular UMI')
    b.op('initial_rt','Reverse transcribe RNA in situ, marking cDNA with aminoallyl-dU',S.MAGIC,((primer,R.STRUCTURAL),b.stock('ssiii_initial','SuperScript III, 10 U/µl'),b.stock('initial_nt','dNTPs (400 µM) with aminoallyl-dUTP (32 µM)',K.MOLECULAR,R.STRUCTURAL),b.stock('initial_carriers','Albumin, Superase-In and DTT',K.MOLECULAR,R.STRUCTURAL),b.cond('initial_rt_buffer','1× FS buffer, 1 µM primer; 4 °C for 1 h, 60 °C for 3 min, 37 °C overnight, 50 °C for 1 h')),reason='The Methods give the RT mix; the occupied RNA, the cDNA ends, the aminoallyl-dU positions and anchoring yields are not assigned.')
    b.clean('rt_wash','Wash the embryos','Three PBST washes and one water wash')
    b.op('initial_exo','Digest residual RT primer and displaced cDNA with exonuclease I',S.DIGESTION,(b.stock('exo_initial','Exonuclease I, 1.43 U/µl'),b.cond('exo_initial_buffer','1× Exo I buffer; 4 °C for 1 h, then 37 °C for 1 h')));b.clean('exo_initial_wash','Wash the embryos','Three PBST washes and one water wash');tissue=b.x
    # --- transposome and tagmentation (Methods: Tagmentation) ---
    long=oligo_input(b,'tn5_long','22tn5.003A','Oligo 22tn5.003A with two 5′ phosphorothioate bonds (100 µM)');short=oligo_input(b,'tn5_short','22tn5.MOS-3p','Oligo 22tn5.MOS-3p, the reverse mosaic end with a 3′ phosphate (100 µM)')
    duplex = g.product('tn5_adapter_duplex', 'Annealed source adapter duplex', K.ADAPTER,
                       state=tn5_duplex())
    g.react('tn5_anneal', 'Anneal the long adapter and phosphorylated mosaic-end strand',
            S.HYBRIDIZATION, ((long, R.TEMPLATE), (short, R.STRUCTURAL),
            b.cond('tn5_anneal_conditions', '40 mM Tris-HCl pH 8 and 50 mM NaCl; 95 °C for 2 min, then 1 °C per min for 70 min')),
            (duplex,))
    b.x = duplex
    b.op('tn5_prepare', 'Load the adapter duplex onto the transposase',
         S.BINDING, (b.stock('tagmentase', 'Tagmentase, 1 µg/µl', K.MOLECULAR, R.STRUCTURAL),
                     b.cond('tn5_loading', '25 µM duplex with tagmentase, 23 °C for 30 min; 50% glycerol, stored at −20 °C')),
         product='Prepared transposome mixture; adapter occupancy remains unassigned')
    b.split('tn5_working','Dilute the transposome stock for the reaction','Transposome input to the reaction','Undiluted transposome stock');tn5=b.x;b.x=tissue
    b.op('tagment','Tagment the RNA–cDNA hybrids in situ',S.MAGIC,((tn5,R.STRUCTURAL),b.cond('tagment_buffer','Stock diluted 3:10, then 1:50 into 5 mM MgCl2, 10 mM Tris-HCl pH 7.5, 10% DMF, 9% PEG8000, 850 µM ATP; 4 °C for 1 h, then 55 °C for 1 h')),reason='The modified transposome acts on the RNA/cDNA of the fixed embryo; the target distribution, the ends and the gaps are not assigned.');b.clean('tagment_wash','Wash the embryos','Two PBST washes and one 1× PBS wash')
    b.op('anchor','Crosslink the aminoallyl-bearing cDNA with BS(PEG)5',S.CROSS_LINKING,(b.stock('bspeg','BS(PEG)5, 5 mM in 1× PBS',K.MOLECULAR,R.STRUCTURAL),b.cond('anchor_condition','Room temperature for 1 h at slow rotation')),product='Crosslinked embryos; crosslink positions and yield unassigned')
    b.op('anchor_quench','Quench the crosslinker with Tris',S.QUENCHING,(b.cond('anchor_tris','1 M Tris pH 8, rinse and 30 min at room temperature'),),product='Quenched embryos')
    b.op('tn5_ssc_heat', 'Wash the transposase off with SSC and heat',
         S.THERMAL_TREATMENT,
         (b.cond('ssc_heat_conditions', '4× SSC at 4 °C for 10 min with slow rotation, then 70 °C for 15 min'),),product='Heat-treated embryos; transposase removal is not quantified')
    b.op('tn5_denature', 'Treat with formamide in SSC',
         S.THERMAL_TREATMENT,
         (b.cond('denature_program', '10% formamide in 2× SSC, 4 °C for 10 min with slow rotation, '
                 'then 50 °C for 10 min'),),
         product='Treated anchored sample; exact strand and recovery distributions unassigned')
    b.clean('denature_wash', 'Wash the embryos', 'Three PBST washes of 5 min')
    # --- 3' adaptor ligation (Methods: 3' adaptor ligation and circDNA annealing) ---
    ad1=oligo_input(b,'adapter_i','22tn5.005','Type I 3′ adaptor 22tn5.005 (500 nM): 5′ phosphate, N6 RNA-binding window, 3′ phosphate');ad2=oligo_input(b,'adapter_ii','22tn5.006','Type II 3′ adaptor 22tn5.006 (500 nM): 5′ phosphate, N6 RNA-binding window, 3′ phosphate')
    b.op('adapters','Ligate the 3′ adaptors on the RNA splint with SplintR ligase',S.MAGIC,((ad1,R.STRUCTURAL),(ad2,R.STRUCTURAL),b.stock('splintr','SplintR ligase, 1.25 U/µl'),b.cond('splintr_buffer','1× SplintR buffer with ATP; 4 °C for 1 h, then 23 °C overnight')),geometry=AdapterLigationGeometry.known('splinted',oligo_scene('22tn5.005'),oligo_scene('22tn5.006'),statement='Local source 5′ phosphate and N6 RNA-splint interfaces only; 3′ phosphates and phosphorothioates retained, the occupied RNA and target DNA junction are not assembled.'),reason='Source 3′ adaptor ligation; the N6 binding window is not an identifier and the whole products are not assembled.');b.clean('adapter_wash','Wash the embryos','Three PBST washes of 5 min, then water')
    b.op('cip','Remove the 3′ phosphates of ligated adaptors with Quick CIP',S.DEPHOSPHORYLATION,(b.stock('quick_cip','Quick CIP, 0.5 U/µl'),b.cond('cip_buffer','1× rCutSmart; 4 °C for 1 h at slow rotation, then 37 °C for 1 h')),product='Intended adaptor 3′ hydroxyl class plus residual and unreacted classes; the 5′ junction and end distribution are unassigned');b.clean('cip_wash','Wash the embryos','Three 2× SSCT washes of 5 min');anchored=b.x
    circle_inputs=[]
    for i,(linear,splint)in enumerate(CIRCLES.items()):
        key='circle'+str(i+1);local_circle_window(linear);b.x=oligo_input(b,key+'_linear',linear,'Linear 5′-phosphorylated UMI circle precursor '+linear);sp=oligo_input(b,key+'_splint',splint,'Short 16-nt splint '+splint)
        b.op(key+'_ligate','Circularize '+linear+' on its splint with T4 DNA ligase',S.MAGIC,((sp,R.STRUCTURAL),b.stock(key+'_ligase','T4 DNA ligase'),b.cond(key+'_conditions','Circle ligation dose and programme are not given in the Methods')),reason='Table 3 maps the precursor and its splint to circ6G1 and circ7G1; the local 8+8 window pairs, and the occupied product and the 24 versus 21 name alias are not assembled.')
        b.clean(key + '_clean', 'Purify the circles on the Zymo Oligo Concentrator column')
        b.split(key + '_qc', 'Check circle size and purity by TBE–urea gel',
                'Retained circle stock', 'Analytical gel portion; amount unassigned', Disposition.QC)
        b.split(key + '_anneal_input', 'Select the circle contribution for hybridization',
                'Circle input for the 100 nM hybridization mixture', 'Untransferred circle stock')
        g.declare_reviewed_scope(
            (key + '_clean_condition', key + '_clean', key + '_qc', key + '_anneal_input'),
            'Published PMC12339006 Methods line 214, circle purification, gel assay and '
            'hybridization. The amount used for the gel remains unassigned.',
        )
        circle_inputs.append(b.x)
    b.x=anchored;b.op('circle_anneal','Hybridize the circDNAs to the adaptors',S.HYBRIDIZATION,tuple((x,R.STRUCTURAL)for x in circle_inputs)+(b.cond('circle_hyb','100 nM each circ6G1 and circ7G1 in 2× SSC, 10% formamide, 0.1% Tween-20; 40 °C overnight at slow rotation'),));b.clean('circle_wash','Wash off unbound circles','Hybridization buffer at 40 °C for 30 min, then 2× SSCT, 1× SSCT and PBST for 5 min each')
    # --- nanoballs (Methods: Generation of cDNA-anchored DNA nanoballs) ---
    b.op('pre_rca','Extend each 3′ adaptor once around its circle with T4 DNA polymerase',S.MAGIC,(b.stock('pre_rca_pol','T4 DNA polymerase, 0.04 U/µl'),b.stock('pre_rca_nt','dNTPs, 1 mM',K.MOLECULAR,R.STRUCTURAL),b.stock('pre_rca_g32','T4 gene 32 protein, 25 ng/µl',K.MOLECULAR,R.STRUCTURAL),b.cond('pre_rca_buffer','1× NEBuffer 2.1; enhanced condition (the normal 100 µM dNTP condition is described but not drawn)')),reason='The strand-displacement-free polymerase copies each UMI once before RCA; the heterogeneous occupied products are not assembled.')
    b.op('rca','Roll the circles into dU-containing DNA nanoballs with phi29 polymerase',S.MAGIC,(b.stock('phi29','phi29 polymerase, 0.2 U/µl'),b.stock('rca_nt','d(AUGC)TP, 250 µM, with dU in place of dT',K.MOLECULAR,R.STRUCTURAL),b.stock('rca_carriers','T4 gene 32 protein and recombinant albumin',K.MOLECULAR,R.STRUCTURAL),b.cond('rca_buffer','1× phi29 buffer; 4 °C for 1 h, then 30 °C overnight; the optional fluorescein-12-dUTP imaging addition is not used')),reason='The anchored tandem UMI nanoballs; the concatemer length, size, diffusion and yield are not assigned.');b.clean('rca_wash','Wash the embryos','Three 2× SSCT washes')
    # --- UEI formation (Methods: UEI oligo annealing and T4 DNA extension and ligation) ---
    uei=[oligo_input(b,'uei_'+str(i),name,'UEI oligo '+name+(' (100 nM)' if i<2 else ' (100 nM)'))for i,name in enumerate(('21.004G1-BC','21.004G2-BC','21.073pt','21.074B'))]
    b.op('uei_anneal','Anneal the UEI oligos to the nanoballs',S.HYBRIDIZATION,tuple((x,R.STRUCTURAL)for x in uei)+(b.cond('uei_hyb','2× SSC, 5% formamide, 0.1% Tween-20; 4 °C for 1 h at slow rotation, then 50 °C for 2 h'),));b.clean('uei_wash','Wash off unbound UEI oligos','UEI hybridization buffer at 50 °C for 1 h, then 2× SSCT, 1× SSCT, PBST and water')
    b.op('uei_extend_ligate','Extend and ligate the annealed oligos into UEIs',S.MAGIC,(b.stock('uei_pol','T4 DNA polymerase, 0.15 U/µl'),b.stock('uei_ligase','T4 DNA ligase, 20 U/µl'),b.stock('uei_nt','dNTPs, 1 mM, and ATP',K.MOLECULAR,R.STRUCTURAL),b.cond('uei_buffer','1× T4 ligase buffer with ATP; 4 °C for 1 h at slow rotation, then room temperature for 40 min')),reason='Source RCA-UEI, intermediate and cDNA-UMI classes; the heterogeneous ligation and extension products and the proximity fidelity are not assembled.');b.clean('uei_post_wash','Wash the embryos','Three PBST washes and one water rinse')
    # --- IVT (Methods: IVT) ---
    promoter=oligo_input(b,'promoter','21.075','T7 promoter oligo 21.075 (100 nM) with a 3′ phosphate, not an extendable primer')
    b.op('ivt','Release templates with USER and transcribe in a PEG hydrogel with T7 polymerase',S.MAGIC,((promoter,R.STRUCTURAL),b.stock('user','USER enzyme, 0.05 U/µl'),b.stock('t7','T7 Enzyme Mix, 10%'),b.stock('ivt_rntp','rNTP mix, 7.5 mM',K.MOLECULAR,R.STRUCTURAL),b.stock('ivt_g32','T4 gene 32 protein, 100 ng/µl',K.MOLECULAR,R.STRUCTURAL),b.stock('hydrogel','THIOCURE ETTMP 1300 (6.4 µg/µl) and 4arm-PEG20K-vinylsulfone (73.6 µg/µl)',K.MOLECULAR,R.STRUCTURAL),b.cond('ivt_buffer','1× reaction buffer in 30 µl per embryo; gel formation 2 h at room temperature, then 37 °C for 20 h')),reason='USER digests the dU nanoballs, releasing RCA-UEI, intermediate and UMI-cDNA templates; T7 transcription and unanchored aRNA extension create IVT-UEIs. Release, diffusion and recombination yields and the spatial outcome are not assigned.',product='Mixture of RCA-UEI aRNAs, intermediate UEI aRNAs, UMI-cDNA aRNAs and IVT-UEI aRNAs; intended T7 RNA 5′ triphosphate class (Fig. S4); the full products are not assembled')
    b.op('gel_denature','Denature hydrogels with KOH, EDTA and DTT',S.CHEMICAL_CONVERSION,(b.cond('gel_denature_buffer','12 µL stock containing 457.5 mM KOH, 100 mM EDTA and 42.5 mM DTT, 4 °C for 2 h'),))
    b.op('gel_stop','Neutralize the denatured hydrogel',S.QUENCHING,(b.cond('gel_stop_buffer','12 µl of 600 mM Tris-HCl pH 7.5 and 0.4 N HCl, giving 54 µl'),))
    b.op('post_gel_pk','Digest protein with proteinase K',S.DEPROTEINIZATION,(b.stock('post_gel_pk_stock','Proteinase K, 0.09 U/µl'),b.cond('post_gel_pk_buffer','30 µl of 0.28% Tween-20 and 8.6 mM Tris-HCl pH 7.5 added for 84 µl; 50 °C for 1 h')));b.clean('rna_isolate','Purify the IVT RNA','1.2× RNAClean XP beads; elute in water')
    b.op('dnase','Digest DNA with DNase I',S.DIGESTION,(b.stock('dnase_stock','DNase I, 0.1 U/µl'),b.cond('dnase_buffer','0.8 U/µl Superase-In, 1× DNase I buffer; 37 °C for 30 min')));b.clean('rna_reclean','Purify the RNA again','1.2× RNAClean XP beads; elute in water')
    rt1=oligo_input(b,'ivt_rt_uei','21.077','RT primer 21.077 for UEI RNA (500 nM)');rt2=oligo_input(b,'ivt_rt_cdna','21.085','RT primer 21.085 for UMI-cDNA RNA (500 nM)')
    b.op('ivt_rt_anneal','Anneal the RT primers to the RNA',S.THERMAL_TREATMENT,((rt1,R.STRUCTURAL),(rt2,R.STRUCTURAL),b.stock('ivt_rt_nt','dNTPs, 500 µM',K.MOLECULAR,R.STRUCTURAL),b.cond('ivt_rt_anneal_condition','Primers and dNTPs added to the RNA first; 65 °C for 5 min, then ice')))
    b.op('ivt_rt','Reverse transcribe the IVT RNA',S.MAGIC,(b.stock('ivt_ssiii','SuperScript III, 10 U/µl'),b.stock('ivt_rt_inhibitor','Superase-In, 1 U/µl',K.MOLECULAR,R.STRUCTURAL),b.cond('ivt_rt_buffer','1× FS buffer, 5 mM DTT; 50 °C for 1 h, then 70 °C for 15 min')),reason='The RNA carries the primers and dNTPs from the annealing step; no fresh primer or nucleotide is added. The whole products are not assembled.')
    b.op('ivt_exo','Digest the RT primers with exonuclease I',S.DIGESTION,(b.stock('ivt_exo_stock','Exonuclease I, 3.3 U/µl'),b.cond('ivt_exo_condition','Added directly to the RT product; 37 °C for 30 min, then 80 °C for 20 min')))
    g.declare_reviewed_scope(
        ('gel_denature_buffer', 'gel_denature', 'gel_stop_buffer', 'gel_stop',
         'post_gel_pk_stock', 'post_gel_pk_buffer', 'post_gel_pk'),
        'Published PMC12339006 Methods line 226, post-IVT hydrogel denaturation and recovery.',
    )
    g.declare_reviewed_scope(
        ('rna_isolate_condition', 'rna_isolate', 'dnase_stock', 'dnase_buffer', 'dnase',
         'rna_reclean_condition', 'rna_reclean', 'ivt_rt_uei', 'ivt_rt_cdna', 'ivt_rt_nt',
         'ivt_rt_anneal_condition', 'ivt_rt_anneal', 'ivt_ssiii', 'ivt_rt_inhibitor',
         'ivt_rt_buffer', 'ivt_rt', 'ivt_exo_stock', 'ivt_exo_condition', 'ivt_exo'),
        'Published PMC12339006 Methods line 230, IVT RNA isolation and cDNA synthesis. '
        'The source supplies addition order and workup; occupied RT sites remain open.',
    )
    recovered_state = recovered_rt_intervals()
    recovered = g.product('post_rt_pcr_stock','Post-RT and exonuclease-treated stock for PCR',
                          K.MOLECULAR,state=recovered_state)
    g.react('identify_post_rt_pcr_stock','Represent the actual post-RT stock allocated to PCR',
            S.GENERIC,((b.x,R.TEMPLATE),),(recovered,),changes_molecule=False,
            source='Published Methods PMC12339006 line 234, native transcript-derived library')
    b.x=recovered
    allocations=[g.product('cdna_template_'+str(i),'Post-RT stock aliquot for cDNA PCR '+str(i+1)+', final 1:80 dilution',K.MOLECULAR,state=recovered_state)for i in range(4)]+[g.product('uei_template_'+str(i),'Post-RT stock aliquot for UEI PCR '+str(i+1)+', final 1:40 dilution',K.MOLECULAR,state=recovered_state)for i in range(2)]
    rem=g.product('template_stock_remaining','Post-RT stock not transferred to a PCR; amount and fate unassigned',K.MOLECULAR);g.react('allocate_pcr_templates','Allocate four cDNA and two UEI PCR templates from the post-RT stock',S.SPLIT,((b.x,R.TEMPLATE),),tuple(allocations)+(rem,));g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'The untransferred stock is not copied into the six PCRs.'))
    amplicons = library_amplicons()
    pcr_source = 'Published PMC12339006 Methods line 234, cDNA and UEI library preparation.'
    g.declare_reviewed_scope(
        ('identify_post_rt_pcr_stock', 'allocate_pcr_templates'), pcr_source,
    )
    products=[]
    for i,template in enumerate(allocations):
        kind='cdna'if i<4 else'uei';key=kind+'_pcr'+str(i if i<4 else i-4);b.x=template
        program='95 °C 2 min; 5 cycles of 95 °C 30 s, 56 °C 30 s, 68 °C 2 min; 20 cycles of 95 °C 30 s, 68 °C 2 min; 68 °C 5 min'if kind=='cdna'else'95 °C 2 min; 1 cycle of 95 °C 30 s, 66 °C 30 s, 68 °C 2 min; 18 cycles of 95 °C 30 s, 68 °C 2 min; 68 °C 5 min'
        b.op(key,('Amplify the cDNA library, reaction ' if kind=='cdna' else 'Amplify the UEI library, reaction ')+str((i if i<4 else i-4)+1),S.PCR,pcr_inputs(b,key,kind)+(b.cond(key+'_program',program),),geometry=PCRGeometry.unavailable(template.state,reason='The occupied primer landing and the heterogeneous amplicon products are not assembled; the whole primers and interference oligos are retained.'),
             state=amplicons[kind]);products.append(b.x)
        g.declare_reviewed_scope((key + '_master', key + '_components', key, key + '_program'), pcr_source)
    cleaned = {}
    for family, family_products in (('cdna', products[:4]), ('uei', products[4:])):
        key = family + '_pcr_cleanup'
        kept = g.product('clean_' + family + '_library_stock',
                         'Recovered ' + family + ' PCR products; cleanup vessel assignments open',
                         K.MOLECULAR, state=family_products[0].state)
        excluded = g.product(key + '_excluded', 'Removed ' + family + ' cleanup fractions', K.WASTE)
        beads = b.stock(key + '_beads', 'Source 0.75× AMPure XP cleanup supplies',
                        K.SELECTION, R.SELECTION)
        g.react(key, 'Clean up the ' + family + ' PCR products', S.CLEANUP,
                (*((product, R.TEMPLATE) for product in family_products), beads),
                (kept, excluded))
        g.discard(excluded, 'Physical cleanup fractions excluded from the library')
        g.declare_reviewed_scope((key + '_beads', key), pcr_source)
        cleaned[family] = kept
    run_source = 'Published PMC12339006 Methods line 234, embryo library acquisition'
    custom = oligo_input(b, 'custom_sbs3b_stock', 'SBS3B', 'Reported SBS3B custom spike-in stock')
    platform = g.input('embryo_nextseq_500', 'Illumina NextSeq 500', K.CONDITION,
                       source=run_source)
    configuration = g.product('nextseq_run_context', 'Reported NextSeq 500 acquisition with SBS3B',
                              K.CONDITION, source=run_source)
    unallocated = g.product('sbs3b_allocation_open', 'SBS3B stock with physical run allocation open',
                            K.OLIGO, state=custom.state, source=run_source)
    g.react('record_sbs3b', 'Record the sequencing configuration for the reported runs',
            S.GENERIC, ((custom, R.TEMPLATE), (platform, R.CONDITION)),
            (configuration, unallocated), changes_molecule=False, source=run_source)
    g.mark_terminal(Terminal(unallocated.id, Disposition.UNRESOLVED,
                             'The paper does not assign physical primer volumes or pooling to these two libraries.'))
    for kind, stock in cleaned.items():
        b.x = stock
        b.op(kind + '_quant', 'Quantify purified library before acquisition',
             S.GENERIC, state=stock.state,
             product='Quantified library; sampling and measurement method unassigned')
        library = g.product(kind + '_library', kind + ' sequencing library', K.LIBRARY,
                            state=b.x.state)
        g.react(kind + '_load', 'Select library for NextSeq 500', S.GENERIC,
                ((b.x, R.TEMPLATE), (configuration, R.CONDITION)), (library,),
                changes_molecule=False, source=run_source)
        g.declare_reviewed_scope((kind + '_quant', kind + '_load', library.id), run_source)
        g.sequence(library, SequencingPlan(
            acquired_roles=('Read 1', 'Read 2'),
            read_lengths={'Read 1': 112, 'Read 2': 44},
            deposited_reads=(ARCHIVES[kind],),
            limitation='The published Methods specify a 150-cycle kit, the reported read lengths '
                       'and an SBS3B custom primer spike. Supplementary Table 2 lists both '
                       'Mid and High Output v2.5 reagents. Their allocation to these libraries, '
                       'primer landing, index acquisition and pooling remain open.',
        ))
    g.declare_reviewed_scope((custom.id, platform.id, 'record_sbs3b'), run_source)
    M='Published PMC12339006 Methods, '
    reviewed={
     'Preparation of zebrafish embryos':('source','pronase','prep_conditions','prepare','fix_conditions','fix_embryos','dehydrate_conditions','dehydrate','rehydrate_conditions','rehydrate','thermo_pk','pk_program','permeabilize','pk_wash_condition','pk_wash'),
     'In situ RT':('pre_rt_carriers','pre_rt_buffer','pre_rt','pre_rt_rinse_condition','pre_rt_rinse','initial_rt_primer','ssiii_initial','initial_nt','initial_carriers','initial_rt_buffer','initial_rt','rt_wash_condition','rt_wash','exo_initial','exo_initial_buffer','initial_exo','exo_initial_wash_condition','exo_initial_wash'),
     'Tagmentation':('tn5_long','tn5_short','tn5_anneal_conditions','tn5_anneal','tagmentase','tn5_loading','tn5_prepare','tn5_working','tagment_buffer','tagment','tagment_wash_condition','tagment_wash'),
     'Crosslinking and transposome denaturation':('bspeg','anchor_condition','anchor','anchor_tris','anchor_quench','ssc_heat_conditions','tn5_ssc_heat','denature_program','tn5_denature','denature_wash_condition','denature_wash'),
     '3′ adaptor ligation and circDNA annealing':('adapter_i','adapter_ii','splintr','splintr_buffer','adapters','adapter_wash_condition','adapter_wash','quick_cip','cip_buffer','cip','cip_wash_condition','cip_wash','circle1_linear','circle1_splint','circle1_ligase','circle1_conditions','circle1_ligate','circle2_linear','circle2_splint','circle2_ligase','circle2_conditions','circle2_ligate','circle_hyb','circle_anneal','circle_wash_condition','circle_wash'),
     'Generation of cDNA-anchored DNA nanoballs':('pre_rca_pol','pre_rca_nt','pre_rca_g32','pre_rca_buffer','pre_rca','phi29','rca_nt','rca_carriers','rca_buffer','rca','rca_wash_condition','rca_wash'),
     'UEI oligo annealing and T4 DNA extension and ligation':('uei_0','uei_1','uei_2','uei_3','uei_hyb','uei_anneal','uei_wash_condition','uei_wash','uei_pol','uei_ligase','uei_nt','uei_buffer','uei_extend_ligate','uei_post_wash_condition','uei_post_wash'),
     'IVT':('promoter','user','t7','ivt_rntp','ivt_g32','hydrogel','ivt_buffer','ivt'),
    }
    for section,ids in reviewed.items():
        todo=tuple(x for x in ids if 'source_'+x not in g.source_items)
        g.declare_reviewed_scope(todo,M+section+' (read line by line against the graph on 2026-12-21); the occupied molecular geometry stays unassigned where the step says so.')
    g.add_source_item(SourceItem('context_and_names','Aminoallyl-dUTP amount and circle precursor names',
        'Published PMC12339006 Methods (In situ RT; Summary of protocol optimization), Supplementary Information 1 Figs. S1-S2 and Supplementary Table 3'))
    g.cover_source_item(SourceCoverage('context_and_names','modelled',target='initial_rt'))
    g.annotate(SourceDiscrepancy('initial_rt','Aminoallyl-dUTP in the RT mix: 32 µM in the Methods, 32 nM in the optimization summary',
        (SourceClaim('Methods, In situ RT','The RT mix contains 32 μM aminoallyl-dUTP'),
         SourceClaim('Methods, Summary of protocol optimization','Including 32 nM aminoallyl-dUTP during in situ RT immobilized fragmented RNA and cDNA')),
        'The graph uses the 32 µM of the end-to-end embryo protocol.',
        'The summary describes the initial cultured-cell optimization, so the two values may belong to different experiments and need not be an error.',
        'Only the Methods RT mix states the embryo condition; the summary value is not reconciled with it.'))
    g.annotate(SourceDiscrepancy('circle1_ligate','Circle precursor names: 24.006G1 and 24.007G1 in the Supplementary Information, 21.006G1 and 21.007G1 in Table 3',
        (SourceClaim('Supplementary Information 1, Figs. S1-S2 and oligo lists','Splint6 and splint7 pair with the 3′ and 5′ ends of 24.006G1 and 24.007G1'),
         SourceClaim('Supplementary Table 3, rows for Circ6G1 and Circ7G1','The linear oligos for Circ6G1 and Circ7G1 are named 21.006G1 and 21.007G1')),
        'The graph uses the Table 3 orders under their Table 3 names, and checks that the terminal 8+8 windows pair with splint6F5 and splint7F5.',
        'The prefix may be a version or lot label for the same design, but the sources do not say so, so the oligos are not asserted to be identical.',
        'Whether the Information figures drew the same order as Table 3 is not stated.'))
    return g
PAGE_FILE = 'volumetric-dna-microscopy.html'
_XXXXXX = ('Table 3 prints the 6-base arbitrary sample barcode of 21.046G1-BC as XXXXXX (Supplementary Information S3 caption), '
           'which the primer audit does not read as a sequence; the whole ordering is checked against the Table 3 workbook in selftest() '
           'and shown on the page with the barcode as an unassigned identifier.')
PCR_PRIMER_EXCEPTIONS = {f'cdna_pcr{i}': _XXXXXX for i in range(4)}


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head
    from protocol_views import deposited_read_layouts
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph().require_publishable()
    title = 'Volumetric DNA microscopy cDNA library'
    plan = graph.sequencing['cdna_library']
    from protocol_views import assemble_page
    return assemble_page(graph, [
        head(title),
        '<main class="wrap" data-protocol-complete="true"><h1>' + title + '</h1>',
        '<p><a href="01_volumetric-dna-microscopy.html">Research notes</a> · '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a></p>',
        '<p>Volumetric DNA microscopy reads where RNA molecules sit relative to each other inside a fixed zebrafish embryo. '
        'Reverse transcription, tagmentation and crosslinking anchor cDNA in situ; 3′ adaptors and circular UMI templates '
        'are built into DNA nanoballs; unique event identifiers (UEIs) form where nanoballs meet; and in vitro transcription '
        'releases everything for ex situ PCR. The zebrafish embryo cDNA library identifies transcripts. A separate library '
        'reports proximity events between molecular UMIs.</p>',
        AnnotationSlot.INTRO,
        '<h2>From the recovered cDNA to the transcript library</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'cdna_library', stop_steps={'ivt_exo'})),
        '<details><summary>Independent proximity-event library</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'uei_library', stop_steps={'ivt_exo'})),
        '</details>',
        '<details><summary>Earlier embryo preparation and reporter formation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'cdna_library')),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        read_spec_table(tuple(
            read_spec(read, plan.read_lengths[read], 'One mate of the transcript-derived or proximity-event amplicon', 'extract_then_include')
            for read in plan.acquired_roles
        ), 'The Methods describe a NextSeq 500 150-cycle kit, 112 and 44 acquired bases, and a custom SBS3B spike-in. '
           'Native primer placement and index cycles remain open.'),
        '<p>The transcript library carries a type I UMI and transcript sequence. The independent '
        'UEI library carries type I and type II UMIs plus a proximity-event identifier. '
        'The paper leaves the exact mate span of each feature open.</p>',
        '<p>The matched zebrafish set A cDNA and UEI records each store 112 and 44 bases on NextSeq 500.</p>',
        '<details><summary>Matched zebrafish cDNA and UEI archives</summary>',
        deposited_read_layouts(plan, label='Transcript-derived library'),
        deposited_read_layouts(graph.sequencing['uei_library'], label='Proximity-event library'),
        '</details></section>',
        '</main>',
    ])


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    import zipfile,xml.etree.ElementTree as ET
    c=Check();g=protocol_graph()
    for kind, forward, reverse, roles in (
        ('cdna', '21.046G1-BC', '21.081b', ('sample_index', 'umi')),
        ('uei', '21.077-G1', '21.076BB', ('umi', 'molecular_complex_barcode', 'umi')),
    ):
        parts = g.materials[kind + '_library'].state.strands['top'].segs
        top = ''.join(part.top for part in parts)
        c(kind + ' duplex preserves exact primer order and orientations',
          (top.startswith(parsed(forward)[0]), top.endswith(revcomp(parsed(reverse)[0]))),
          (True, True))
        c(kind + ' library retains its own identifier roles', tuple(
            part.feature.role for part in parts if part.feature), roles)
    c('Pronaseexplicitphysicalsourceport',g.steps['prepare'].inputs[1].material,'pronase');c('Adapterlocalendskind',g.steps['adapters'].geometry.kind,'splinted');c('Tn5short3P',g.materials['tn5_short'].chemical_state['three_prime'],'P');c('Tn5PSpositions',g.materials['tn5_long'].chemical_state['phosphorothioate_after'],(1,2));c('CIPafterligation',g.steps['cip'].inputs[0].material,'adapter_wash_kept');c('RCAafteroncecopy',g.steps['rca'].inputs[0].material,'pre_rca_product');c('USERIVTafterUEIassembly',g.steps['ivt'].inputs[0].material,'uei_post_wash_kept');c('PostRTafterDNasecleanup',g.steps['ivt_rt_anneal'].inputs[0].material,'rna_reclean_kept');c('Actual4plus2allocations',len(g.steps['allocate_pcr_templates'].outputs),7);c('SixphysicalPCRs',sum(x.kind==S.PCR for x in g.steps.values()),6);c('OneactualPCRstock',g.steps['cdna_pcr0_components'].inputs[0].material,'cdna_pcr0_master');c('Interference3Pretained',g.materials['uei_pcr0_oligo2'].chemical_state['three_prime'],'P');c('TwoactualNGSclasses',set(g.sequencing),{'cdna_library','uei_library'})
    c('Library branches share the reported SBS3B context with physical allocation open',
      (tuple(g.steps[kind + '_load'].inputs[1].material for kind in ('cdna', 'uei')),
       g.terminals['sbs3b_allocation_open'].disposition),
      (('nextseq_run_context', 'nextseq_run_context'), Disposition.UNRESOLVED))
    c('The six PCRs use their own nucleotide supplies',
      tuple(tuple(port.material for port in step.inputs if port.role is R.NUCLEOTIDES)
            for step in g.steps.values() if step.kind is S.PCR),
      tuple((f'{kind}_pcr{index}_nt',) for kind, count in (('cdna', 4), ('uei', 2))
            for index in range(count)))
    p=sources_root()/Path(__file__).resolve().parents[1].name/'s41587-025-02613-z_supp_41587_2025_2613_MOESM5_ESM.xlsx'
    if have(c,Source(p,'https://doi.org/10.1038/s41587-025-02613-z')):
        z=zipfile.ZipFile(p);ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'};ss=[''.join(e.itertext())for e in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('s:si',ns)];actual={}
        for row in ET.fromstring(z.read('xl/worksheets/sheet1.xml')).findall('.//s:row',ns):
            cells={}
            for cell in row.findall('s:c',ns):
                v=cell.find('s:v',ns)
                if v is not None and cell.attrib.get('t')=='s':cells[''.join(x for x in cell.attrib['r']if x.isalpha())]=ss[int(v.text)]
            if cells.get('B')in SOURCE_ORDERS:actual[cells['B']]=''.join(cells.get('C','').split())
        for name,order in SOURCE_ORDERS.items():c('Originalwholeordering '+name,actual.get(name),''.join(order.split()))
    for kind, experiment in (('cdna', 'SRX27695193'), ('uei', 'SRX27695159')):
        archive = Source(p.parent / f'sra-{experiment}-full.xml', f'Official SRA XML for zebrafish {kind}')
        if have(c, archive):
            record = ET.parse(archive.path)
            layout = ARCHIVES[kind]
            reads = record.findall(f".//RUN[@accession='{layout.accession}']/Statistics/Read")
            c(f'Matched zebrafish {kind} archive stores both reported mate lengths',
              [(read.get('average'), read.get('stdev')) for read in reads],
              [(str(length), '0') for _, length in layout.reads])
    c('Publication gate accounts for every source item',g.publication_problems(),[]);c('Finished page carries the completion marker','data-protocol-complete="true"' in render_page(),True);c.report()
if __name__=='__main__':selftest()
