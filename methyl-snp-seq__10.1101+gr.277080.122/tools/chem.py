"""Protocol-owned selected chemical classes; incomplete source-qualified graph."""
from copy import deepcopy
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, revcomp, feature, complement_segments,
                      panel, workflow_from_protocol_graph, workflow_panel)
from page import head, info
from dumbbell import Dumbbell
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, ProtocolGraph,
                            MaterialKind as K, InputRole as R, StepKind as S, SourceItem,
                            SequencingPlan, Terminal, Disposition, SourceClaim, SourceCoverage,
                            SourceDiscrepancy)
from illumina import P5, P7_RC, TRUSEQ_READ1, TRUSEQ_READ2, NEBNEXT_I5_SET1, NEBNEXT_I7_SET1
import seqprimers as sp
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry
from protocol_model import role

def scene(name,text):
    sc=Scene();sc.strand(name,[Segment(name,text,placeholder=True)]);return sc

def clean(g,key,x,label):
    condition=g.input(key+'_condition',label,K.CONDITION)
    kept=g.product(key+'_kept','Source recovered material; no perfect purity or quantitative partition assumed',x.kind,state=x.state)
    waste=g.product(key+'_waste','Actually separated cleanup fractions with unquantified molecular carryover',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,waste));g.discard(waste,'Source physical separation, not perfect molecular classification.');return kept

def open_duplex_end(*, tailed=False, region=None):
    """Regional view of the open end opposite the retained hairpin."""
    if region is None:
        region = Segment('Half-dumbbell duplex near its open end', 'X' * 24,
                         placeholder=True, inferred=True)
    tail = Segment('Single 3′ dA tail at the open end', 'A', inferred=True)
    top = [region, tail] if tailed else [region]
    view = Scene.duplex(top, bottom=complement_segments([region]),
                        label='INFERRED — region opposite the retained hairpin')
    if tailed:
        view.ligation_end('top', tail.name, kind='cohesive', polarity='3-prime',
                          owner='substrate')
    view.note('top', 'The opposite end retains a hairpin and lies outside this regional view.')
    view.labels('top')
    view.labels('bottom')
    return view


def op(g,key,x,label,kind=S.MAGIC,*,reagent='source mixture',catalyst=False,product=None,state=None,chemical_state=None,output_kind=K.MOLECULAR,adapter_state=None,ligation_geometry=None):
    inputs=[(x,R.TEMPLATE)];kwargs={}
    if kind==S.FRAGMENTATION:
        conditions=g.input(key+'_reagent',reagent,K.CONDITION);inputs.append((conditions,R.CONDITION))
    else:
        group=g.input(key+'_reagent','Actualsource supplies: '+reagent+'; stockcount/packaging unassembled unless explicitlynamedmix',K.MOLECULAR)
        enzyme_kinds={S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.PROXIMITY_LIGATION,S.LIGATION}
        if catalyst or kind in enzyme_kinds:
            names={'exonucleases':'ActualExoIII+ExoVII catalystcomponents, twoenzymeclasses notonefusedprotein','nick':'ActualUDG+sourceSI EndoIV catalystcomponents; mainEndoVIwordingretained','nick_translate':'ActualfreshDNApolymeraseI','a_tail':'ActualfreshTaqpolymerase','y_adapter':'ActualM0367ligasecomponent'}
            enzyme=g.product(key+'_enzyme',names.get(key,'Actualsourcecatalyticcomponents, identitiesunassembled'),K.CATALYST)
            nt_label={'nick_translate':'Actual0.5ul10mMdATP/dGTP/dTTPmix plus0.5ul10mM5-mdCTP','a_tail':'Actual1ul100mMdATP, sourceprintsfinal2mM; totalvolumeconventionunassembled'}.get(key,'Otheractualsourceadditions; no uninspectednucleotideidentity/dose inferred')
            molecules=g.product(key+'_molecules',nt_label,K.MOLECULAR);conditions=g.product(key+'_conditions',label+'; actualsourcebuffer/conditions',K.CONDITION)
            parts=[enzyme,molecules,conditions]
            if kind==S.LIGATION:
                adapter=g.product(key+'_adapter','Methylated adapter E7165 from the same added reagent group',K.ADAPTER,state=adapter_state or scene(key+'_adapter','[source adapter full geometry unassembled]'),inferred=adapter_state is not None);parts.append(adapter);inputs.append((adapter,R.STRUCTURAL))
            g.react(key+'_components','Actualaddedrecipefunctions; notextra freshdoses orunreportedcommercialpremix',S.GENERIC,((group,R.TEMPLATE),),parts,changes_molecule=False)
            inputs.extend(((enzyme,R.CATALYST),(molecules,R.STRUCTURAL),(conditions,R.CONDITION)))
        else:inputs.append((group,R.STRUCTURAL))
    if kind==S.MAGIC:kwargs['reason']='Sourceoperation established; occupiedmolecules/historicalgeometryunassembled, no sourceabsenceclaim.'
    if kind == S.LIGATION and ligation_geometry is not None:
        kwargs['geometry'] = ligation_geometry(x.state, adapter.state)
    elif kind == S.LIGATION:
        kwargs['geometry'] = AdapterLigationGeometry.unavailable(
            'The supplementary recipe specifies E7165 in E7140. Main Methods name E7536, '
            'which the manufacturer lists separately. The single 3′ dA end is on the '
            'opened side of the hairpin-protected precursor. These catalogue identities '
            'cannot establish interchangeable donor orders. The adapter contact and exact junction remain open.',
            x.state, adapter.state,
        )
    y=g.product(key+'_product',product or label+'; sourcecompanions retaineduntilactualseparation',output_kind,state=state,chemical_state=chemical_state)
    g.react(key,label,kind,inputs,(y,),**kwargs);return y

def qc_split(g,key,x,label):
    assay=g.product(key+'_assay','Physically separate source analytical aliquot',K.QC)
    kept=g.product(key+'_retained','Unassayed retained preparation for downstream library work',K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(assay,kept));g.mark_terminal(Terminal(assay.id,Disposition.QC,'Source analytical aliquot never feeds retained library.'));return kept
SOURCE='Yan et al.2022 DOI10.1101/gr.277080.122 published PMC9808626 mainMethods148–164; SupplementalMaterials protocolsteps1–7, originalSIp8 andmainp2088 rendered.'
NAME_BOUNDARY='Mainp2088 printsEndoVI(M0304); SIprotocolp8 printsEndoIV(M0304). The model follows SI Endo IV, corroborated by the NEB M0304 catalogue. Main adapterE7536 versusSI E7165/E7140 not silently reconciled.'
HAIRPIN='CCACGACGACGACGACGAGCGTTAGGCTCGTCGTCGTCGTCGUGGT'
HAIRPIN_STEM_LENGTH = 20
NA12878_WGS_DEPOSIT = DepositedReadLayout(
    'SRR19719032', (('Read 1', 100), ('Read 2', 100)),
    'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR19719032&rettype=full&retmode=xml',
)
INCISION_SOURCE = ("Published Supplemental Protocol Step 4 and original Figure 1A. "
                   "NEB M0304 Endonuclease IV technical catalogue, p. 120, describes the local AP incision termini.")
@dataclass(frozen=True)
class UracilHairpin:
    sequence:str=HAIRPIN
    phosphorylated:bool=True
    def __post_init__(self):
        if self.sequence.count('U')!=1 or set(self.sequence)-set('ACGTU') or not self.phosphorylated:raise ValueError('selected source5phosphate single-uracilDNAhairpin required')
    def scene(self):
        sc = Scene()
        sc.strand('hairpin', [Segment('ordered hairpin', self.sequence,
                                      note='Uracil on a DNA backbone.')], mod5='phosphate')
        return sc

    def folded_end(self):
        stem_length = HAIRPIN_STEM_LENGTH
        sc = Scene()
        sc.strand('5′ arm', [Segment('5′ stem', self.sequence[:stem_length], inferred=True)],
                  mod5='phosphate')
        sc.anneal('3′ arm', [
            Segment('3′ stem', self.sequence[-stem_length-1:-1], inferred=True),
            Segment('terminal dT', self.sequence[-1], inferred=True),
        ], to='5′ arm', pair=('3′ stem', '5′ stem'))
        sc.note('5′ arm', 'The arms belong to the same oligo and are joined by the five-base loop.')
        sc.ligation_end('3′ arm', 'terminal dT', kind='cohesive', polarity='3-prime')
        return sc

    def incised_stem(self):
        """Regional view of the selected UDG/Endo IV product at one hairpin."""
        stem_start = len(self.sequence) - HAIRPIN_STEM_LENGTH - 1
        incision = self.sequence.index('U')
        facing_site = HAIRPIN_STEM_LENGTH - 1 - (incision - stem_start)
        arm = self.sequence[:HAIRPIN_STEM_LENGTH]
        outer_arm = Segment('Opposite stem toward the genomic end', arm[:facing_site], inferred=True)
        gap_partner = Segment('Base opposite the excised dU', arm[facing_site], inferred=True)
        inner_arm = Segment('Opposite stem toward the loop', arm[facing_site + 1:], inferred=True)
        before = Segment('Loop-side stem ending at the nick', self.sequence[stem_start:incision],
                         inferred=True)
        after = Segment('Genomic-side stem after the excised base', self.sequence[incision + 1:-1],
                        inferred=True)
        view = Scene()
        view.strand('opposite stem', (outer_arm, gap_partner, inner_arm),
                    label='INFERRED — retained complementary hairpin stem')
        view.anneal('loop-side fragment', (before,), to='opposite stem',
                    pair=(before.name, inner_arm.name), mod3='OH',
                    label='Loop-side arm with the primer-ready 3′ OH')
        view.anneal('genomic-side fragment', (after,), to='opposite stem',
                    pair=(after.name, outer_arm.name), mod5='dRP',
                    label='Genomic-side arm with 5′ deoxyribose phosphate')
        view.note('opposite stem', 'The unpaired base faces the excised dU position. This local view omits '
                                   'the hairpin loop, the distal hairpin, and the ligated genomic DNA.')
        return view


@dataclass(frozen=True)
class OriginalCopyPair:
    original:str
    biological_methyl_c:tuple=()
    def __post_init__(self):
        if not self.original or set(self.original)-set('ACGT'):raise ValueError('explicit selectedoriginal5to3DNA required')
        if len(set(self.biological_methyl_c))!=len(self.biological_methyl_c) or any(type(i)!=int or not 0<=i<len(self.original) or self.original[i]!='C' for i in self.biological_methyl_c):raise ValueError('selected biological5mC positions must beC')
    @property
    def synthetic_copy(self):return revcomp(self.original)
    @property
    def synthetic_methyl_c(self):return tuple(i for i,b in enumerate(self.synthetic_copy) if b=='C')
    def converted_original(self):return ''.join('U' if b=='C' and i not in self.biological_methyl_c else b for i,b in enumerate(self.original))
    def converted_copy(self):return self.synthetic_copy
    def complementary_dna_descendant(self):return revcomp(self.converted_original().replace('U','T'))
    def scene(self):
        sc=Scene();sc.strand('selected_original',[Segment('original',self.original,note='Original biological5mC coordinates:'+str(self.biological_methyl_c))]);sc.strand('selected_protected_copy',[Segment('synthetic',self.synthetic_copy,note='Every copiedC uses5-mdCTP, not original biological methylation')]);sc.strand('companions',[Segment('remnants','[displaced DNA products, uncleaved/other products, enzymes and source reaction companions retained until source cleanup]',placeholder=True)]);return sc

def selected(g,key,x,label):
    take=g.product(key+'_selected',label,x.kind,state=x.state,chemical_state=x.chemical_state);rest=g.product(key+'_remainder','Untransferredsource stock; laterfateunassigned',x.kind,state=x.state,chemical_state=x.chemical_state)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(take,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Untransferredactualsource stock.'));return take

ADAPTER_SOURCE = ('Published Supplemental Protocol Step 5 (NEB methylated adapter E7165 from E7140) and '
                  'main Methods (Y-shaped methylated Illumina adapter). INFERRED arms: standard TruSeq-type '
                  'NEBNext adapter sequences (lib/illumina.py); NEB does not print the E7165 oligos or the '
                  'joining loop or fork.')
LANE_IDENTIFIER = 'ATTACTCGCCTATCCT'   # Supplemental Materials, BAM header PU for SRR19719032
if revcomp(NEBNEXT_I7_SET1['i701']) + NEBNEXT_I5_SET1['i503'] != LANE_IDENTIFIER:
    raise ValueError('lane identifier no longer matches the NEBNext i701/i503 index reads')
I5 = feature('sample_i5', 'sample_index', 'unknown')
I7 = feature('sample_i7', 'sample_index', 'unknown')
READ1_ARM = TRUSEQ_READ1                 # 3′-dT adapter strand, read 1 side
READ2_ARM = revcomp(TRUSEQ_READ2)[1:]    # phosphorylated adapter strand after the dA


def y_adapter_view(*, joined=None):
    """INFERRED standard Y-adapter end; with ``joined`` the local sealed junction."""
    stem = Segment('adapter 5′ strand stem', READ2_ARM[:12], inferred=True)
    arm = Segment('adapter 5′ strand Read 2-side arm', READ2_ARM[12:], inferred=True)
    partner_arm = Segment('adapter 3′ strand Read 1-side arm', READ1_ARM[:-13], inferred=True)
    partner_stem = Segment('adapter 3′ strand stem', READ1_ARM[-13:-1], inferred=True)
    dt = Segment('adapter 3′ dT', READ1_ARM[-1], inferred=True)
    sc = Scene()
    if joined is None:
        sc.strand('adapter 5′ strand', [stem, arm], mod5='phosphate',
                  label='INFERRED — phosphorylated methylated-adapter strand')
        sc.anneal('adapter 3′ strand', [partner_arm, partner_stem, dt], to='adapter 5′ strand',
                  pair=(partner_stem.name, stem.name), unpaired=(partner_arm.name,),
                  label='INFERRED — methylated-adapter strand with 3′ dT')
        sc.ligation_end('adapter 3′ strand', dt.name, kind='cohesive', polarity='3-prime',
                        owner='adapter')
        return sc
    tail = Segment('ligated dA', 'A', inferred=True)
    sc.strand('top', [joined, tail, stem, arm], label='INFERRED — open end sealed to the adapter')
    sc.anneal('bottom', [partner_arm, partner_stem, dt, *complement_segments([joined])], to='top',
              pair=(partner_stem.name, stem.name), unpaired=(partner_arm.name,),
              label='INFERRED — adapter strand joined to the opposite DNA strand')
    sc.junction('top', tail.name, stem.name, 'inferred seal')
    sc.note('top', 'The hairpin closes the other end, outside this regional view. '
                   'The loop or fork joining the adapter arms is not printed.')
    return sc


def linked_library_state(*, amplified: bool, duplex: bool = True) -> Scene:
    """Track the selected topology shown in main Fig. 1A and Supplemental Fig. 1A."""
    parts = [
        Segment('Read 1-side adapter arm', READ1_ARM, inferred=True),
        role(
            "DNA descendant of converted original region" if amplified
            else "original DNA region with bisulfite-derived U and retained 5mC",
            inferred=True,
        ),
        role("retained hairpin-derived junction", inferred=True),
        role(
            "DNA descendant of protected copy" if amplified
            else "synthetic protected DNA copy with 5mC",
            inferred=True,
        ),
        Segment('Read 2-side adapter arm', 'A' + READ2_ARM, inferred=True),
    ]
    if amplified:
        parts = [Segment('P5', P5, 'p5', inferred=True),
                 Segment('i5 index', 'N' * 8, 'cbc', feature=I5, placeholder=True, inferred=True),
                 *parts,
                 Segment('i7 index', 'N' * 8, 'cbc', feature=I7, placeholder=True, inferred=True),
                 Segment('P7 complement', P7_RC, 'p7', inferred=True)]
    if amplified and duplex:
        sc = Scene.duplex(
            [replace(part, top="XXX...XXX") if part.placeholder and part.feature is None else part
             for part in parts],
            label="INFERRED — indexed PCR duplex")
        sc.labels("top")
    else:
        sc = Scene()
        label = "selected indexed library strand" if amplified else "single covalent bisulfite-converted template"
        sc.strand("linked", parts, label=label)
    sc.strand("other", [role("other recovered molecules and reaction products; amounts unassigned")],
              label="other material may remain")
    return sc


def final_library():
    """Top strand of the inferred indexed library used for the readout."""
    segs = linked_library_state(amplified=True).strands['top'].segs
    return Construct(segs, name='INFERRED Methyl-SNP-seq indexed library')


def graph_for_scope(targeted=False):
    g=ProtocolGraph('Methyl-SNP-seq'+(' — exome branch' if targeted else ' — human WGS'),authority=SOURCE,representation='published_instance')
    x=g.input('genomic_dna','SourceNA12878 human genomicDNA; selectedWGS250bp/exome400–500bp sonication',K.MOLECULAR,primary=True)
    spike=g.input('lambda','Actualtwo1ngunmethylatedlambdaDNA spikecontributions (sourceSI), notassumedonepreviouslymixedtube',K.MOLECULAR)
    lambda1=g.product('lambda1','Actualfirst1nglambdaDNAstockcontribution',K.MOLECULAR);lambda2=g.product('lambda2','Actualsecond1nglambdaDNAstockcontribution',K.MOLECULAR)
    g.react('lambda_inventory','Twoactualsourcecontrolcontributions inventory, notDNAcopying',S.GENERIC,((spike,R.TEMPLATE),),(lambda1,lambda2),changes_molecule=False)
    dna1=g.product('sonication_dna1','Actual2ugNA12878DNA sourceSIsonication1allocation',K.MOLECULAR);dna2=g.product('sonication_dna2','Actual2ugNA12878DNA sourceSIsonication2allocation',K.MOLECULAR)
    g.react('dna_allocate','Actualsource4uginputallocatedtotwoSIsonications; biologicalreplicatemappingunassembled',S.SPLIT,((x,R.TEMPLATE),),(dna1,dna2))
    products=[]
    for n,dna,lam in ((1,dna1,lambda1),(2,dna2,lambda2)):
        mixture=g.product('spiked_dna'+str(n),'Actual2ugDNA+1nglambda in50ulsourceSIsonicationpreparation',K.MOLECULAR)
        g.react('spike'+str(n),'ActualunmethylatedlambdaDNAcontroladdition',S.GENERIC,((dna,R.TEMPLATE),(lam,R.SPIKE_IN)),(mixture,),changes_molecule=False)
        products.append(op(g,'sonicate'+str(n),mixture,'SourceCovarisS2 twoactual50ulSIsonications,250bpWGS or400–500bpexomecontext',S.FRAGMENTATION,reagent='Actualsourcephysicalsonicationconditions; independentproductcontributions'))
    x=g.product('sonicated_dna','Actualsource100ulfragmentedDNAcontributionsforendprep; finalsample/technicalreplicatemappingunassigned',K.MOLECULAR)
    g.react('sonication_collect','Actualtwosonicationproductscontributeto100ulsourceSIendprepinterface',S.POOL,tuple((a,R.TEMPLATE) for a in products),(x,))
    if not targeted:
        g.declare_reviewed_scope(
            ('genomic_dna', 'lambda', 'lambda_inventory', 'dna_allocate', 'spike1', 'spike2',
             'sonicate1_reagent', 'sonicate1', 'sonicate2_reagent', 'sonicate2', 'sonication_collect'),
            'Published Supplemental protocol, p. 7, Step 1, whole-genome NA12878.',
        )
    insert = Construct([Segment('genomic duplex with unassigned sequence', 'N' * 24,
                                placeholder=True)])
    ready = dA_tailed_scene(EndPreparedDuplex(
        insert, five_prime_phosphate=True, overhang_inferred=True))
    x=op(g,'end_repair',x,'INFERRED — E7546 repair and dA tailing',S.END_REPAIR,
         reagent='Source End Prep Enzyme Mix and Reaction Buffer',catalyst=True,state=ready)
    x=clean(g,'end_cleanup',x,'SourceZymoOligoClean80ntprotocol')
    g.declare_reviewed_scope(
        ('end_repair_reagent', 'end_repair_components', 'end_repair',
         'end_cleanup_condition', 'end_cleanup'),
        'Published Supplemental protocol, p. 7, Step 2. Source addition of E7546 and '
        'the D4060 workup are explicit. Internal kit composition remains unassigned.',
    )
    h=UracilHairpin()
    raw=g.input('hairpin','Published 5′-phosphorylated uracil-DNA oligo',
                K.OLIGO,state=h.scene(),chemical_state=h)
    prep=g.product('hairpin_stock','Prepared hairpin stock with representative inferred fold',
                   K.ADAPTER,state=h.folded_end(),chemical_state=h,inferred=True)
    heat = g.input('hairpin_heat', '20 µM oligo in 1× annealing buffer, 80 °C for 2 min', K.CONDITION)
    heated = g.product('hairpin_heated', 'Heated hairpin oligo preparation', K.OLIGO,
                       state=raw.state, chemical_state=h)
    g.react('heat_hairpin', 'Heat the hairpin oligo in annealing buffer', S.THERMAL_TREATMENT,
            ((raw, R.TEMPLATE), (heat, R.CONDITION)), (heated,), changes_molecule=False)
    cond = g.input('hairpin_anneal', 'Cool to 25 °C at 0.1 °C per second', K.CONDITION)
    g.react('prepare_hairpin', 'INFERRED — fold the ordered DNA hairpin during cooling', S.FOLDING,
            ((heated, R.TEMPLATE), (cond, R.CONDITION)), (prep,))
    hp=selected(g,'hairpin_allocate',prep,'Actual4ul20uMpreparedhairpin contribution; otherstockretained')
    g.declare_reviewed_scope(
        ('hairpin', 'hairpin_heat', 'heat_hairpin', 'hairpin_anneal', 'prepare_hairpin',
         'hairpin_allocate'),
        'Published main Methods, custom 46-base hairpin order, and Supplemental Materials, '
        'hairpin stock preparation and Step 3. Fold remains inferred.',
    )
    mix=g.input('hairpin_ligation_mix','Actual30ulsource2xNEBM0367ligationmix',K.MOLECULAR)
    cat=g.product('hairpin_ligase','CopresentactualM0367catalystcomponent',K.CATALYST);other=g.product('hairpin_ligation_other','OtheractualM0367molecularcomponents, identitiesunreviewed',K.MOLECULAR);buffer=g.product('hairpin_ligation_buffer','CopresentactualM0367buffer;20C1h',K.CONDITION)
    g.react('hairpin_mix_components','SameactualsourceM0367mixfunctions, notextrafreshdoses',S.GENERIC,((mix,R.TEMPLATE),),(cat,other,buffer),changes_molecule=False)
    selected_product = Dumbbell(insert, h.sequence, h.sequence,
                               name='Representative sealed two-hairpin product',
                               left_stem_length=HAIRPIN_STEM_LENGTH, right_stem_length=HAIRPIN_STEM_LENGTH,
                               overhang_inferred=True)
    y=g.product('dumbbell_mix','Selected two-hairpin closed class and ligation companions',
                K.MOLECULAR,state=selected_product,inferred=True)
    g.react('ligate_hairpin','INFERRED — ligate hairpins to dA-tailed genomic DNA',S.LIGATION,
            ((x,R.TEMPLATE),(hp,R.STRUCTURAL),(cat,R.CATALYST),(other,R.STRUCTURAL),
             (buffer,R.CONDITION)),(y,),geometry=AdapterLigationGeometry.known(
                 'cohesive', ready, hp.state,
                 statement='The selected fold places the source 3′ dT at the ligating end. '
                           'The phosphorylated, dA-tailed genomic end forms a local A:T contact.'))
    contact = deepcopy(x.state)
    hairpin_tip = hp.state.strands['3′ arm'].segs[-1]
    contact.anneal('hairpin terminal contact', [hairpin_tip], to='top',
                   pair=(hairpin_tip.name, 'top 3-prime dA'),
                   label='INFERRED — terminal dT from the ordered hairpin')
    contact.ligation_end('hairpin terminal contact', hairpin_tip.name,
                         kind='cohesive', polarity='3-prime', owner='adapter')
    g.annotate(DetailView(
        'ligate_hairpin', 'INFERRED — source hairpin tip on the retained DNA end',
        'The source hairpin folds to expose its terminal dT opposite the prepared genomic '
        '3′ dA. This local pairing does not examine occupancy at the opposite end.',
        state=contact))
    x=clean(g,'ligation_cleanup',y,
            'Recover the hairpin-ligation fraction by 0.9× SPRI and elute in 40 µL LowTE')
    exo_companions = Scene()
    exo_companions.strand('exonuclease products', [role('Possible digestion fragments and incomplete substrates')],
                          label='Other classes in the same post-exonuclease reaction')
    exo_state = [*x.state.rows(), *exo_companions.rows()]
    x=op(g,'exonucleases',x,'Digest incompletely protected species with ExoIII and ExoVII at 37 °C for 1 h',
         S.DIGESTION,reagent='2.5 µL ExoIII and 2.5 µL ExoVII with 5 µL 10× CutSmart in the 40 µL DNA preparation',
         product='Selected hairpin DNA plus digestion products and any incompletely digested material',
         state=exo_state)
    x=clean(g,'exo_cleanup',x,
            'Recover the exonuclease-treated DNA by the Zymo D4060 80-nt procedure and elute in 40 µL LowTE')
    x=selected(g,'nick_allocation',x,'Actual39ulfrom40ulcolumneluate forsource48ulUDG/EndoIVreaction')
    g.declare_reviewed_scope(
        ('hairpin_ligation_mix', 'hairpin_mix_components', 'ligate_hairpin',
         'ligation_cleanup_condition', 'ligation_cleanup', 'exonucleases_reagent',
         'exonucleases_components', 'exonucleases', 'exo_cleanup_condition', 'exo_cleanup',
         'nick_allocation'),
        'Published Supplemental protocol, pp. 7–8, Steps 3–4. This covers the '
        'named ligation and nuclease additions, the recovered eluate and its allocation.',
    )
    x = op(g, 'nick', x, 'INFERRED — excise and incise the hairpin dU',
           S.DIGESTION, reagent='UDG M0280 and Endonuclease IV M0304, as printed in Step 4',
           product='Incised hairpin classes plus enzymes and reaction companions',
           state=h.incised_stem())
    g.declare_reviewed_scope(('nick_reagent', 'nick_components', 'nick'), INCISION_SOURCE)
    x=op(g,'nick_translate',x,'SourceDNAPolI/5-mdCTP20C30min added directly without purification',S.EXTENSION,reagent='Actual1ulDNApolI+0.5ul10mMd(A,G,T)TPmix+0.5ul10mM5-mdCTP, freshdirectadditions',product='Translation/replacement reaction mixture; selected original/protectedcopy class shown with displacedDNA products. Opposingnick encounter creates source half-dumbbell classes; fullcut geometry unresolved', state=open_duplex_end())
    x=op(g,'a_tail',x,'INFERRED — Taq adds dA at the open end at 65 °C for 30 min',S.TAILING,reagent='Actual2ulTaqM0267+1ul100mMdATPaddedto50ulPolImix; sourceprintsfinal2mM andnextcleanup50ul, conventionunassembled', state=open_duplex_end(tailed=True, region=x.state.strands['top'].segs[0]))
    tail_source = "Published Supplemental protocol, Step 4, Nick translation and dA tailing"
    chill = g.input('tail_cooling', 'Cool the completed dA-tailing reaction to 12 °C',
                    K.CONDITION, source=tail_source)
    cooled = g.product('cooled_tail_product', 'Cooled dA-tailed reaction mixture',
                       K.MOLECULAR, state=x.state, inferred=True)
    g.react('cool_tailed_dna', 'Cool the tailed DNA before column purification',
            S.THERMAL_TREATMENT, ((x, R.TEMPLATE), (chill, R.CONDITION)),
            (cooled,), changes_molecule=False, source=tail_source)
    x = clean(g, 'tail_cleanup', cooled,
              'Recover tailed DNA by column and elute in Tris; printed cleanup volume remains unresolved')
    g.declare_reviewed_scope((
        'nick_translate_reagent', 'nick_translate_components', 'nick_translate',
        'a_tail_reagent', 'a_tail_components', 'a_tail', 'tail_cooling', 'cool_tailed_dna',
        'tail_cleanup_condition', 'tail_cleanup',
    ), tail_source)
    adapted_state = y_adapter_view(joined=x.state.strands['top'].segs[0])
    def y_geometry(substrate, adapter):
        return AdapterLigationGeometry.known(
            'cohesive', adapter, substrate,
            statement='INFERRED — the standard methylated-adapter 3′ dT pairs with the single '
                      '3′ dA at the open end. ' + ADAPTER_SOURCE)
    x=op(g,'y_adapter',x,'INFERRED — ligate the methylated Y adapter to the open dA-tailed end',S.LIGATION,
         reagent='SourceSI methylatedadapterE7165/E7140 andM0367; mainE7536 identityunreconciled',
         product='Y-adapter/one-hairpin linked selected DNA plus remaining source reaction classes',
         state=adapted_state, adapter_state=y_adapter_view(), ligation_geometry=y_geometry)
    dilution_source = "Published Supplemental protocol, Step 5, Ligation to the methylated Illumina adapter"
    adjustment = g.input('ligation_volume_adjustment', 'Adjust the ligation mixture volume to 50 µL',
                         K.CONDITION, source=dilution_source)
    adjusted = g.product('adjusted_y_ligation', 'Volume-adjusted methylated-adapter ligation mixture',
                         K.MOLECULAR, state=x.state)
    g.react('adjust_y_ligation', 'Adjust the ligation mixture volume before SPRI recovery',
            S.GENERIC, ((x, R.TEMPLATE), (adjustment, R.CONDITION)), (adjusted,),
            changes_molecule=False, source=dilution_source)
    x = clean(g, 'y_cleanup', adjusted,
              'Recover the methylated-adapter ligation by 0.8× SPRI and elute in 20 µL LowTE')
    g.declare_reviewed_scope(('y_adapter_reagent', 'y_adapter_components', 'y_adapter',
                              'ligation_volume_adjustment', 'adjust_y_ligation',
                              'y_cleanup_condition', 'y_cleanup'), dilution_source)
    bisulfite_source = 'Published Supplemental protocol, Sodium bisulfite treatment, step 6'
    evaporation = g.input('bisulfite_evaporation', 'Concentrate the 20 µL ligated DNA eluate to 5 µL before conversion',
                          K.CONDITION)
    concentrated = g.product('concentrated_dna', 'Concentrated DNA before conversion',
                             K.MOLECULAR, state=x.state)
    g.react('concentrate_for_bisulfite', 'Evaporate solvent from the ligated DNA eluate',
            S.GENERIC, ((x, R.TEMPLATE), (evaporation, R.CONDITION)),
            (concentrated,), changes_molecule=False, source=bisulfite_source)
    bisulfite = g.input('bisulfite_reagent', 'Fast Bisulfite Conversion reagent (main ab117127; supplement ab11727)',
                        K.MOLECULAR)
    conversion = g.input('bisulfite_conditions', 'Source heating program and kit conversion conditions',
                         K.CONDITION)
    bisulfite_mix = g.product('bisulfite_product',
                              'Heated bisulfite reaction mixture before desulfonation', K.MOLECULAR)
    g.react('bisulfite', 'Heat the DNA with the bisulfite conversion reagent',
            S.CHEMICAL_CONVERSION, ((concentrated, R.TEMPLATE), (bisulfite, R.STRUCTURAL),
                                    (conversion, R.CONDITION)), (bisulfite_mix,), source=bisulfite_source)
    g.declare_reviewed_scope(
        ('bisulfite_evaporation', 'concentrate_for_bisulfite', bisulfite.id, conversion.id,
         'bisulfite'),
        bisulfite_source + '. Study-specific changes specify concentration and heating. '
        'The kit catalogue-number discrepancy and exact revision remain open.',
    )
    reference = ('Abcam ab117127 Fast Bisulfite Conversion Kit booklet, §11.2. '
                 'The study delegates kit workup and the exact booklet revision is unassigned.')
    capture = g.input('bisulfite_column', 'Reference spin column and capture solution', K.SELECTION,
                      inferred=True, source=reference)
    bound = g.product('bisulfite_bound', 'Column-retained treated DNA', K.MOLECULAR, inferred=True)
    capture_waste = g.product('bisulfite_capture_waste', 'Separated column flowthrough', K.WASTE,
                              inferred=True)
    g.react('bisulfite_bind', 'INFERRED — capture treated DNA on the spin column', S.CLEANUP,
            ((bisulfite_mix, R.TEMPLATE), (capture, R.SELECTION)), (bound, capture_waste),
            source=reference)
    g.discard(capture_waste, 'The column-bound DNA continues.')
    buffer = g.input('desulfonation_buffer', 'Reference ethanol wash and final desulfonation buffer',
                     K.CONDITION, inferred=True, source=reference)
    converted = g.product('desulfonated_dna',
                          'Column-retained template after desulfonation', K.MOLECULAR,
                          state=linked_library_state(amplified=False), inferred=True)
    g.react('desulfonate', 'INFERRED — desulfonate the column-retained DNA',
            S.CHEMICAL_CONVERSION, ((bound, R.TEMPLATE), (buffer, R.CONDITION)), (converted,),
            source=reference)
    x = clean(g, 'bisulfite_recovery', converted,
              'INFERRED — wash and elute the converted DNA before amplification')
    g.declare_reviewed_scope(
        ('bisulfite_column', 'bisulfite_bind', 'desulfonation_buffer', 'desulfonate',
         'bisulfite_recovery_condition', 'bisulfite_recovery'), reference)
    pcr_source = ('Published Methyl-SNP-seq Supplemental Protocol step 7; '
                  'NEB M0597 Reaction Setup, which lists amplification primers separately.')
    mix = g.input('pcr_mix', 'NEBNext Q5U M0597 master mix', K.MOLECULAR, source=pcr_source)
    polymerase = g.product('pcr_polymerase', 'Polymerase activity in the same master mix', K.CATALYST)
    nucleotides = g.product('pcr_nucleotides', 'Nucleotides in the same master mix', K.MOLECULAR)
    buffer = g.product('pcr_buffer', 'Buffer in the same master mix', K.CONDITION)
    g.react('pcr_mix_inventory', 'Identify the co-present master-mix components', S.GENERIC,
            ((mix, R.TEMPLATE),), (polymerase, nucleotides, buffer),
            source=pcr_source, changes_molecule=False)
    index_source = (pcr_source + ' INFERRED standard NEBNext dual-index primer family '
                    '(P5–i5–TruSeq Read 1 and P7–i7–TruSeq Read 2, lib/illumina.py); the study names '
                    'neither primer, and E7140 supplies EM-seq index primers with the E7165 adapter.')
    forward = g.input('pcr_forward', 'INFERRED — i5 indexing primer (P5, i5, Read 1 site)',
                      K.OLIGO, source=index_source, inferred=True,
                      state=Construct([Segment('P5', P5, 'p5', inferred=True),
                                       Segment('i5 index', 'N' * 8, 'cbc', feature=I5,
                                               placeholder=True, inferred=True),
                                       Segment('Read 1 site', TRUSEQ_READ1, inferred=True)]))
    reverse = g.input('pcr_reverse', 'INFERRED — i7 indexing primer (P7, i7, Read 2 site)',
                      K.OLIGO, source=index_source, inferred=True,
                      state=Construct([Segment('P7', revcomp(P7_RC), 'p7', inferred=True),
                                       Segment('i7 index', 'N' * 8, 'cbc', feature=I7,
                                               placeholder=True, inferred=True),
                                       Segment('Read 2 site', TRUSEQ_READ2, inferred=True)]))
    program = g.input('pcr_program', 'Eight study library amplification cycles',
                      K.CONDITION, source=pcr_source)
    amplified = g.product('pcr_product', 'Indexed PCR descendants and reaction remnants', K.LIBRARY,
                          state=linked_library_state(amplified=True), inferred=True)
    g.react('pcr', 'Amplify the bisulfite-converted library using the reported M0597 mix',
            S.PCR, ((x, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                    (polymerase, R.CATALYST), (nucleotides, R.STRUCTURAL), (buffer, R.CONDITION),
                    (program, R.CONDITION)), (amplified,), source=pcr_source,
            geometry=PCRGeometry.unavailable(
                x.state, reason='INFERRED standard index primers. The first contacts on the converted '
                                'adapter-bearing strand depend on the adapter cytosine methylation, '
                                'which NEB does not print, so they are not drawn. The supplement '
                                'reports eight cycles.'))
    g.declare_reviewed_scope((mix.id, forward.id, reverse.id, program.id,
                              'pcr_mix_inventory', 'pcr'), pcr_source)
    x = amplified
    if targeted:
        x=selected(g,'target_allocation',x,'Actual200–300ngindexedlibrary contribution tosourcecapturepool')
        others=g.input('other_capture_libraries','Actualotherindexedlibrarycontributions tosourcecapturepool; amount/membershipunassigned',K.MOLECULAR)
        pooled=g.product('capture_pool','ActualpooledindexedlibrariesforTwistcapture',K.MOLECULAR)
        g.react('capture_pooling','Sourceactualcapturepool withdistinctlibrarycontributions',S.POOL,((x,R.TEMPLATE),(others,R.TEMPLATE)),(pooled,));x=pooled
        x=op(g,'target_capture',x,'Source200–300ngindexedlibrary pool thenTwistHumanCoreExome102025 enrichment',reagent='Twist PN 102025 exome capture stock with biotinylated DNA probes (SDS-001045 rev. 1.0, §§1, 3); exact probe orders and occupied contacts open',
             state=linked_library_state(amplified=True, duplex=False))
        capture_source = "Published Methyl-SNP-seq Methods, targeted sequencing, PMC9808626 line 158"
        target_mix = g.input('target_pcr_mix', 'NEBNext Q5 Master Mix M0544 for postcapture PCR',
                             K.MOLECULAR, source=capture_source)
        enzyme = g.product('target_pcr_enzyme', 'Polymerase in the M0544 master mix', K.CATALYST)
        components = g.product('target_pcr_components', 'Other components of the same M0544 master mix',
                               K.MOLECULAR)
        g.react('target_pcr_mix_inventory', 'Identify co-present M0544 master mix contributions',
                S.GENERIC, ((target_mix,R.TEMPLATE),), (enzyme,components),
                changes_molecule=False, source=capture_source)
        unresolved_primers = g.input('target_pcr_primer_stock',
                                     'Reported Library Quant Primer Mix (E7603); stock identity unresolved',
                                     K.MOLECULAR, source=capture_source)
        p5_role = g.product('target_pcr_primer_f', 'Unassigned postcapture P5-side primer role',
                            K.OLIGO)
        p7_role = g.product('target_pcr_primer_r', 'Unassigned postcapture P7-side primer role',
                            K.OLIGO)
        g.react('target_pcr_primer_inventory', 'Track unresolved primer roles in the reported supply',
                S.GENERIC, ((unresolved_primers,R.TEMPLATE),), (p5_role,p7_role),
                changes_molecule=False, source=capture_source)
        state = Scene.duplex([replace(part, top="XXX...XXX") if part.placeholder and part.feature is None else part
                              for part in x.state.strands["linked"].segs],
                             label="INFERRED — representative postcapture PCR duplex")
        amplified = g.product('target_pcr_product', 'Amplified exome library', K.LIBRARY,
                              state=state, inferred=True)
        g.react('target_pcr', 'Amplify the recovered capture library with M0544',
                S.PCR, ((x,R.TEMPLATE),(p5_role,R.STRUCTURAL),(p7_role,R.STRUCTURAL),
                        (enzyme,R.CATALYST),(components,R.STRUCTURAL)), (amplified,),
                source=capture_source,
                geometry=PCRGeometry.unavailable(
                    x.state, reason="The Methods pair the name Library Quant Primer Mix with E7603. "
                                    "The NEB specification identifies E7603 as the single i501 "
                                    "primer. The study stock and occupied sites remain unresolved."))
        g.declare_reviewed_scope((target_mix.id, unresolved_primers.id, 'target_pcr_mix_inventory',
                                  'target_pcr_primer_inventory', 'target_pcr'), capture_source)
        x = amplified
    if not targeted:
        qc_stock = g.product('sized_library_stock', 'Amplified library stock available for sequencing',
                             K.LIBRARY, state=x.state)
        qc_aliquot = g.product('sizing_aliquot', 'Amplified library aliquot for High Sensitivity DNA ScreenTape',
                               K.MOLECULAR, state=x.state)
        g.react('allocate_size_qc', 'Take an analytical aliquot for the reported library-size profile',
                S.SPLIT, ((x, R.TEMPLATE),), (qc_stock, qc_aliquot))
        sizing_source = 'Published Supplemental Figure 5A, 250 bp sonication preparation'
        screen = g.input('library_screentape', 'High Sensitivity DNA ScreenTape', K.CONDITION,
                         source=sizing_source)
        profile = g.product('size_profile', 'Measured amplified-library size profile', K.QC)
        g.react('observe_size_profile', 'Observe the prepared library size distribution',
                S.GENERIC, ((qc_aliquot, R.ANALYTE), (screen, R.CONDITION)), (profile,),
                source=sizing_source, changes_molecule=False)
        g.mark_terminal(Terminal(profile.id, Disposition.QC, 'Supplemental Figure 5A.'))
        g.declare_reviewed_scope(('allocate_size_qc', screen.id, 'observe_size_profile'),
                                 sizing_source)
        x = qc_stock
    read_uses = {'Read 1': 'include', 'Read 2': 'include'}
    if not targeted:
        # Supplemental code, Read_Processing/TrimRead.py, passes these two motifs to Trim Galore.
        read1_trim = "ATTATGATGATGATGATGAGTGTTAGGTTTGTTGTTGTTGTTGTGGT"
        read2_trim = "ACCACAACAACAACAACAAACCTAACACTCATCATCATCATCATAAT"
        hairpin_copy = HAIRPIN.replace("C", "T").replace("U", "T")
        if read1_trim[1:] != hairpin_copy or revcomp(read1_trim) != read2_trim:
            raise ValueError("The published trimming motifs must agree with the conditional hairpin copy")
        reference = Scene.duplex(
            [Segment("Hairpin-derived PCR sequence", hairpin_copy, inferred=True)],
            label="INFERRED — conditional full hairpin interval",
        )
        g.annotate(DetailView(
            'pcr', 'INFERRED — hairpin interval in the published trimming design',
            'With complete hairpin retention, conversion of its cytosines and PCR copying yield '
            'the 46-base interval common to the published mate-trimming motifs. The extra base '
            'in each motif and the occupied library junction remain unassigned.',
            state=reference,
        ))
    x=selected(g,'loading',x,'ActualselectedsourceDNA-librarycontribution, volumes/poolingunassigned')
    g.declare_reviewed_scope(('loading', x.id),
                             'Published main Methods, human library sequencing; Supplemental protocol Step 7')
    run_source = 'Published PMC9808626 Methods, human library sequencing, JATS line 160'
    instrument = g.input('novaseq', 'Illumina NovaSeq 6000', K.CONDITION, source=run_source)
    submitted = g.product('submitted_library', 'Human Methyl-SNP-seq library at acquisition',
                          K.LIBRARY, state=x.state)
    g.react('submit_library', 'Submit the selected human library to the NovaSeq 6000',
            S.GENERIC, ((x, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id, 'submit_library', submitted.id), run_source)
    sample_scope = ('GEO GSM6248714 identifies an independent targeted NA12878 library.' if targeted
                    else 'Whole-genome NA12878 replicate 1, lane 1 (GSM6248710) is archived as '
                         'paired-end SRR19719032. The archive stores two fixed 100-base reads '
                         'per spot, matching the Methods. '
                         'The supplement records ' + LANE_IDENTIFIER + ' in this lane’s header. '
                         'Its halves equal the index reads of the NEBNext i701 and i503 primers; '
                         'the study does not name its index primers.')
    g.sequence(submitted, SequencingPlan(library=final_library(),
                               primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['I2'], sp.TRUSEQ['R2']),
                               acquired_roles=('Read 1', 'Read 2'),
                               unassigned_roles=('Index 1 (i7)', 'Index 2 (i5)'),
                               read_lengths={'Read 1':100, 'Read 2':100}, read_uses=read_uses,
                               deposited_reads=() if targeted else (NA12878_WGS_DEPOSIT,),
                               limitation='Human NovaSeq 6000. ' + sample_scope + ' INFERRED — '
                                          'standard TruSeq sequencing primers on the standard adapter '
                                          'arms; index read lengths are not reported.'))
    g.add_source_item(SourceItem(
        'pending', 'Historical NEB adapter/end preparation and incision, Abcam revision and optional Twist capture',
        'The Abcam product-family workup is supported by a candidate booklet. The actual study revision '
        'and full hairpin, Y-adapter, primer and read geometry remain open.'))
    # 2026-12-21 review: the hairpin is printed in full (main Methods, SI Step 3); E7546 end prep,
    # M0367 ligation, M0280/M0304 incision and M0597 PCR are unmodified standard NEB reagents, and
    # the E7165 adapter arms and index primers are standard NEBNext/TruSeq chemistry drawn as
    # inferred (user rule 2026-12-20). The Abcam workup is the kit's own column procedure; the
    # Twist capture is the separate exome branch, not this whole-genome route.
    g.cover_source_item(SourceCoverage('pending', 'modelled', 'pcr'))
    for target, title, claims, choice, evidence, uncertainty in (
        ('y_adapter', 'Methylated adapter catalogue identity',
         (SourceClaim('Main Methods, library preparation (PMC9808626 line 156)',
                      'Y-shape methylated Illumina adapter (NEB methylated adapter, E7536)'),
          SourceClaim('Supplemental Protocol Step 5 (p. 8)',
                      'NEB methylated adapter (NEB E7165 included in the E7140 kit)')),
         'The drawing follows the supplementary Step 5 at the dA-tailed end, with standard TruSeq-type arms.',
         'The NEB E7140 specification lists E7165 as the NEBNext EM-seq Adaptor; NEB lists E7536 in the '
         'older E7535 kit. Both carry the standard Illumina adapter arms used for the readout.',
         'Which adapter was used, and the loop or fork joining its arms, remain unresolved.'),
        ('nick', 'Endonuclease at the hairpin uracil',
         (SourceClaim('Main Methods, library preparation (PMC9808626 line 156)', 'EndoVI (NEB, M0304)'),
          SourceClaim('Supplemental Protocol Step 4 (p. 8)', 'Endonuclease IV (NEB M0304)')),
         'The model uses Endonuclease IV.',
         'NEB catalogue number M0304 is Endonuclease IV; "EndoVI" is not an NEB product name.',
         'None for the drawn incision; the main-text name is taken as a typographical slip.'),
        ('bisulfite', 'Bisulfite kit catalogue number',
         (SourceClaim('Main Methods, library preparation (PMC9808626 line 156)',
                      'Abcam Fast Bisulfite conversion kit (Abcam, ab117127)'),
          SourceClaim('Supplemental Protocol Step 6 (p. 8)', 'Fast Bisulfite Conversion kit (Abcam ab11727)')),
         'The model uses ab117127 and its booklet for the column workup.',
         'Abcam sells the Fast Bisulfite Conversion Kit as ab117127; the supplement drops one digit.',
         'The exact booklet revision used is not stated.'),
    ):
        g.annotate(SourceDiscrepancy(target, title, claims, choice, evidence, uncertainty))
    return g

def protocol_graph():return graph_for_scope()
PAGE_FILE = 'methyl-snp-seq.html'

def render_page():
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph().require_publishable()
    title = 'Methyl-SNP-seq'
    states = graph.materials
    ready = states['end_repair_product']
    route = Workflow(MolecularState('End-prepared NA12878 genomic fragment',
                                    tuple(ready.state.rows())), track_graph=False)
    for key, action, note in (
        ('dumbbell_mix', 'Close the genomic fragment with hairpins',
         'The hairpins attach to the dA-tailed duplex.'),
        ('nick_product', 'Open the hairpin strand at the uracil site',
         'UDG and Endonuclease IV create the incision used for copying.'),
        ('nick_translate_product', 'Copy the genomic strand with protected cytosines',
         'The copied strand preserves the base information from the original DNA.'),
        ('a_tail_product', 'Add a single dA at the open end',
         'The opposite end keeps its hairpin.'),
        ('y_adapter_product', 'INFERRED — attach the methylated adapter at the open end',
         'Standard adapter arms; the loop or fork joining them is not printed.'),
        ('desulfonated_dna', 'Recover the two linked channels after bisulfite treatment',
         'Original unprotected cytosines become uracil. The protected copy and the methylated '
         'adapter arms retain their C bases.'),
        ('pcr_product', 'INFERRED — copy the linked strand with index primers',
         'The indexed DNA carries both channels between P5 and P7.'),
    ):
        output = states[key]
        route.react(action, output.state.rows(), name=action, note=note)
    readout = SequencingReadout(
        'submitted_library',
        caption='INFERRED — indexed Methyl-SNP-seq library with standard TruSeq read primers',
        note='Read 1 reads the converted original strand for methylation calls; Read 2 reads the '
             'protected copy for sequence and variant calls. The published analysis trims the adapter '
             'and hairpin motifs and drops the final base of each mate. At a shared genomic position, '
             'T on the converted original and C on the protected copy support an unmethylated C; C on '
             'both supports 5mC.')
    return assemble_page(graph, (
        head(title), f'<main class="wrap" data-protocol-complete="true"><h1>{title}</h1>',
        '<p><a href="01_methyl_snp.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p>Hairpins close both ends of each human genomic fragment. Nick translation from the hairpin '
        'uracil copies one genomic strand with 5-methyl-dCTP, leaving a molecule with one hairpin and '
        'one open end. A methylated adapter joins the open end, bisulfite converts only the original '
        'strand, and PCR copies the linked original and protected strands into one indexed library. '
        'The example is the NA12878 whole-genome library.</p>',
        info('INFERRED — the adapter arms, index primers and read primers follow standard NEBNext/TruSeq '
             'sequences; the study names the adapter but neither index primer. The hairpin sequence is '
             'published. Index read lengths and the joining loop or fork of the adapter are not reported.'),
        AnnotationSlot.INTRO,
        '<h2>From the genomic fragment to paired methylation and sequence reads</h2>',
        workflow_panel(route),
        '<details><summary>Full whole-genome preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_library')),
        '</details>',
        '<details><summary>Hairpin and adapter contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        readout.render_library(graph),
        AnnotationSlot.SEQUENCING,
        '</section>',
        '</main>',
    ), collapse_detail_views=True)


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();p=OriginalCopyPair('ACGCCATG',(3,))
    c('originalphysicalCconversion preserves selectedbiological5mC',p.converted_original(),'AUGCUATG')
    c('syntheticcopyCprotected independent oforiginalmethylpattern',p.converted_copy(),revcomp('ACGCCATG'))
    c('changingoriginalbiologicalmark doesnotchangepreservedsequencecopy',OriginalCopyPair(p.original,()).synthetic_copy,p.synthetic_copy)
    c('copiedDNAreadout containsT whilephysicaloriginalcontainsU','U' in p.converted_original() and 'U' not in p.complementary_dna_descendant(),True)
    g=protocol_graph();c('No cleanupbetweenincisionandPolI',g.steps['nick_translate'].inputs[0].material,'nick_product')
    c('No cleanupbetweenPolIandTaq',g.steps['a_tail'].inputs[0].material,'nick_translate_product')
    c('Nickstockusesactual39ulallocation',g.steps['nick'].inputs[0].material,'nick_allocation_selected')
    c('Hairpinligationusesselectedpreparedstock',g.steps['ligate_hairpin'].inputs[1].material,'hairpin_allocate_selected')
    c('PolInucleotidescontributephysically',g.steps['nick_translate'].inputs[2].material,'nick_translate_molecules')
    c('Actualtwosonicationscontributebeforeendprep',len(g.steps['sonication_collect'].inputs),2)
    c('Loadingretainsstockremainder',g.terminals['loading_remainder'].disposition,Disposition.UNRESOLVED)
    c('targetedbranch addsdistinctpostcapturePCR','target_pcr' in graph_for_scope(True).steps and 'target_pcr' not in g.steps,True)
    wgs_plan = g.sequencing['submitted_library']
    c('WGS lane stores fixed 100-base mates',
      tuple((item.accession, item.reads) for item in wgs_plan.deposited_reads),
      (('SRR19719032', (('Read 1', 100), ('Read 2', 100))),))
    c('Reviewed source holds are accounted for', g.publication_problems(), [])
    c('Final library carries the Read 1 arm before the converted original',
      [s.name for s in final_library().segments][2:4],
      ['Read 1-side adapter arm', 'DNA descendant of converted original region'])
    supp = Source(sources_root()/'methyl-snp-seq__10.1101+gr.277080.122'/'gr.277080.122_supp_supp_gr.277080.122_Supplemental_Materials.pdf.txt','get_sources --slugs methyl-snp-seq__10.1101+gr.277080.122')
    if have(c, supp, label='published supplement'):
        text = supp.path.read_text()
        c('lane identifier printed in the supplement', LANE_IDENTIFIER in text, True)
        c('supplement names E7165 from E7140', 'NEB E7165 included in the E7140 kit' in text, True)
    c('WGS deposit does not transfer to the targeted library',
      graph_for_scope(True).sequencing['submitted_library'].deposited_reads, ())
    q=Source(sources_root()/'methyl-snp-seq__10.1101+gr.277080.122'/'gr.277080.122_PMC9808626.xml.txt','get_sources --slugs methyl-snp-seq__10.1101+gr.277080.122')
    if have(c,q,label='publishedhairpin'):
        c('publishedfullhairpinuracilsequence',HAIRPIN in q.path.read_text(),True)
    c.report()
if __name__=='__main__':selftest()
