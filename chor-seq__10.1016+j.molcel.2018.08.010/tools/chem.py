"""Source-qualified EdU/qChOR H3K4me3 preparation and sequencing handoff."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from copy import deepcopy
from dataclasses import replace
from chemdraw import Construct, Row, Scene,Segment,complement_segments,feature,revcomp
from endprep import dA_tailed_scene, repair_and_dA_tail
from illumina import P5,P7
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition,SourceCoverage
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from protocol_model import Drawing
class B:
    def __init__(self,title,authority,start,kind=K.BIOLOGICAL):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,kind,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source mixture including incomplete/unreacted/off-target classes; occupancy/recovery unassigned',state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,extra=(),state=None):
        y=self.g.product(key+'_kept','Actual source retained physical fraction; yield/carryover unassigned',K.MOLECULAR,state=state);w=self.g.product(key+'_waste','Actual separated source workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label))+tuple(extra),(y,w));self.g.discard(w,'Actual workup fraction excluded; no perfect specificity or molecular yield claim.');self.x=y
    def split(self,key,label,selected,remainder):
        y=self.g.product(key+'_selected',selected,K.MOLECULAR,state=self.x.state);r=self.g.product(key+'_remainder',remainder,K.MOLECULAR)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r));self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder));self.x=y;return y

AUTHORITY = "Published ChOR-seq, DOI 10.1016/j.molcel.2018.08.010, PMC6202308."
PAGE_FILE = "chor-seq.html"
# Only outer 20-base windows of the TruSeq flow-cell intervals are assigned.
P5_WINDOW = Segment("P5 outer interval", revcomp(P5[:20]), inferred=True)
P7_WINDOW = Segment("P7 outer interval", P7[:20], inferred=True)
PCR_SOURCE = ("Illumina TruSeq adapter sequences; KAPA HyperPrep KR0961 (June 2016), "
              "library amplification; Petryk et al. 2021, ChOR-seq step 134")

# The inventories follow the selected published branch and exclude parallel assays.
REVIEWED_SCOPE = (
    ("Methods 381: synchronization and EdU pulse", (
        "source", "edu_pulse", "edu", "pulse_conditions",
    )),
    ("Methods 385 and 389: reference chromatin and chromatin preparation", (
        "s2_chromatin", "fix_t0", "formaldehyde", "quench", "glycine", "lyse",
        "lysis_preparation", "lysis_conditions", "sonicate", "sonication",
        "clarify", "clarify_conditions", "spike_mix",
    )),
    ("Methods 391 and 393: histone immunoprecipitation and DNA recovery", (
        "chip_input", "preclear", "preclear_beads", "preclear_conditions",
        "antibody", "h3k4me3_ab", "antibody_conditions", "chip_capture",
        "protein_a_blocked", "capture_conditions", "chip_ripa", "chip_ripa_condition",
        "chip_high_salt", "chip_high_salt_condition", "chip_licl", "chip_licl_condition",
        "chip_te", "chip_te_condition",
        "rnase", "rnase_a", "rnase_conditions", "proteinase", "proteinase_k",
        "pk_conditions", "reverse_crosslink", "reverse_conditions", "minelute",
        "minelute_condition",
    )),
    ("Methods 393: library end preparation, indexed ligation and pooling", (
        "library_input", "kapa_end_preparation", "end_prep",
        "indexed_adapters", "indexed_ligate", "kapa_ligase", "ligation_conditions",
        "postligation", "postligation_condition", "postligation_beads", "own_pool_input",
        "other_indexed_timepoints", "pool_timepoints",
    )),
    ("Methods 393: click reaction, size selection and affinity capture", (
        "click_input", "click", "biotin_teg_azide", "click_copper", "click_thpta",
        "click_aminoguanidine", "click_ascorbate", "click_conditions",
        "postclick_size", "postclick_size_condition", "postclick_resuspend", "postclick_te",
        "t1_bead_stock", "t1_prewash", "t1_bw_stock", "t1_prepare", "t1_2x_bw",
        "t1_capture", "t1_beads",
        "bw_conditions", "t1_bw_wash", "t1_bw_wash_condition",
        "t1_te_wash", "t1_te_wash_condition", "t1_tris_wash",
        "t1_tris_wash_condition", "t1_resuspend", "t1_water",
    )),
    ("Methods 393: bead-bound PCR and cleanup", (
        "pcr_stock", "pcr_components", "pcr_primer_stock", "pcr_primer_components", "onbead_pcr", "postpcr_magnetic_rack", "postpcr_magnet",
        "final_ampure", "final_ampure_condition",
    )),
    ("Methods 399: library loading and single-end sequencing", (
        "load_aliquot", "sequencing_instrument", "load", "library",
    )),
)

def indexed_fragment(index, insert, *, clicked=False, copied=False, captured=False):
    """Regional library view with symbolic arms and an unplaced sample index."""
    label = "PCR copy of selected library DNA" if copied else "Representative indexed DNA fragment"
    if copied:
        insert = replace(insert, name="genomic DNA copy")
    s = Scene()
    regions = [
        Segment("indexed end", "[indexed adapter]", placeholder=True, feature=index),
        insert,
        Segment("opposite end", "[adapter region]", placeholder=True),
    ]
    if copied:
        regions = [P7_WINDOW, *regions, P5_WINDOW]
    s.strand("indexed DNA", regions, label=label)
    s.junction('indexed DNA', 'indexed end', insert.name)
    other, = complement_segments([insert])
    s.anneal("insert complement", [other],
             to="indexed DNA", pair=(other.name, insert.name),
             label="Paired genomic insert interval")
    s.note("insert complement", "Display width is schematic. Adapter pairing and ends remain unresolved.")
    if clicked:
        s.note("indexed DNA", "A representative EdU residue carries the biotin click label. "
               "Its position within the genomic insert remains unassigned.")
    if captured:
        s.note("indexed DNA", "Biotin links the representative DNA to a streptavidin T1 bead. "
               "The residue position and contact geometry remain unresolved.")
    return s

def protocol_graph():
    b=B('ChOR-seq — EdU/qChOR H3K4me3 time course',AUTHORITY,'Synchronized HeLa S3 cells, 2 h 15 min after release from thymidine block');g=b.g
    b.op('edu_pulse','Label nascent DNA with an EdU pulse',S.CHEMICAL_CONVERSION,(b.stock('edu','EdU nucleoside, 10 µM in the medium',K.MOLECULAR,R.STRUCTURAL),b.cond('pulse_conditions','Early S phase, 10 min pulse in medium with 24 µM deoxycytidine')),
       product='Cells with nascent EdU-labeled DNA and other cellular material')
    b.op('fix_t0','Fix the nascent T0 sample immediately with formaldehyde',S.CROSS_LINKING,(b.cond('formaldehyde','1% formaldehyde'),))
    b.op('quench','Quench with glycine for 5 min at room temperature',S.QUENCHING,(b.cond('glycine','0.125 M glycine'),))
    b.op('lyse','Lyse on ice, then pass the lysate through a 21G needle',S.EXTRACTION,(b.stock('lysis_preparation','Lysis buffer with NaCl, Tris, EDTA, SDS, Triton X-100 and protease inhibitors',K.MOLECULAR,R.STRUCTURAL),b.cond('lysis_conditions','20 min on ice, followed by 21G needle passage')))
    b.op('sonicate','Sonicate chromatin using 20 cycles of 30 s on and 30 s off',S.FRAGMENTATION,(b.cond('sonication','Bioruptor high-intensity shearing'),))
    clear=g.product('hela_chromatin','Clarified HeLa chromatin supernatant',K.MOLECULAR);pel=g.product('hela_pellet','Clarification pellet, subsequent fate unassigned',K.MOLECULAR)
    g.react('clarify','Centrifuge and retain the chromatin supernatant',S.SPLIT,((b.x,R.TEMPLATE),b.cond('clarify_conditions','14,000 rpm, 4 °C, 10 min')),(clear,pel));g.mark_terminal(Terminal(pel.id,Disposition.UNRESOLVED,'Nonretainedinsolublefraction.'))
    s2=g.input('s2_chromatin','Separately prepared Drosophila S2 reference chromatin, labeled with 10 µM EdU for 39 h',K.MOLECULAR,primary=True,chemical_state={'source_role':'physicalexogenousreferencespike','species':'DrosophilaS2','EdU':'10uM39h'})
    mix=g.product('mixed_chromatin','HeLa and S2 chromatin mixture',K.MOLECULAR)
    g.react('spike_mix','Add the S2 reference to the sonicated HeLa chromatin',S.POOL,((clear,R.TEMPLATE),(s2,R.TEMPLATE)),(mix,));b.x=mix
    b.split('chip_input','Allocate 30 µg of mixed chromatin to ChIP','30 µg of mixed chromatin for ChIP','Remaining chromatin stock, with amount and fate unassigned')
    sn=g.product('preclear_sn','Precleared chromatin supernatant',K.MOLECULAR);pc=g.product('preclear_bound','Material retained by the preclear beads',K.MOLECULAR)
    g.react('preclear','Preclear with Protein A agarose',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),b.stock('preclear_beads','Protein A agarose for preclearing',K.SELECTION,R.SELECTION),b.cond('preclear_conditions','Dialysis buffer and incubation buffer with protease inhibitors, 4 °C for 1 h')),(pc,sn));g.mark_terminal(Terminal(pc.id,Disposition.UNRESOLVED,'Preclearboundfractionexcluded, notassumednonspecificpureclass.'));b.x=sn
    b.op('antibody','Incubate with H3K4me3 antibody overnight at 4 °C',S.BINDING,(b.stock('h3k4me3_ab','Anti-H3K4me3 antibody C42D8',K.MOLECULAR,R.STRUCTURAL),b.cond('antibody_conditions','Overnight at 4 °C')))
    bound=g.product('chip_bound','Protein A and antibody-bound chromatin',K.MOLECULAR);flow=g.product('chip_unbound','Unbound ChIP fraction',K.MOLECULAR)
    g.react('chip_capture','Capture antibody-bound chromatin with Protein A agarose',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),b.stock('protein_a_blocked','Protein A agarose preblocked overnight with 1 mg/mL BSA in RIPA',K.SELECTION,R.SELECTION,chemical_state={'co_present_carrier':'Source1mgmlBSAovernightpreblocking; notjustacondition'}),b.cond('capture_conditions','3 h capture incubation')),(bound,flow));g.mark_terminal(Terminal(flow.id,Disposition.UNRESOLVED,'UnboundChIPmaterialnotsequencedinselectedroute.'));b.x=bound
    b.clean('chip_ripa', 'Wash the captured chromatin three times with RIPA')
    b.clean('chip_high_salt', 'Wash once with RIPA containing 0.5 M NaCl')
    b.clean('chip_licl', 'Wash once with LiCl buffer')
    b.clean('chip_te', 'Wash twice with TE')
    b.op('rnase','Digest RNA with RNase A',S.DIGESTION,(b.stock('rnase_a','RNase A',K.CATALYST,R.CATALYST),b.cond('rnase_conditions','37 °C for 30 min')))
    b.op('proteinase','Digest protein with Proteinase K in SDS',S.DEPROTEINIZATION,(b.stock('proteinase_k','1 mg/mL Proteinase K',K.CATALYST,R.CATALYST),b.cond('pk_conditions','0.5% SDS, 37 °C for 10 h')))
    b.op('reverse_crosslink','Reverse crosslinks before DNA purification',S.CHEMICAL_CONVERSION,(b.cond('reverse_conditions','65 °C for 6 h'),))
    b.clean('minelute','Purify the recovered ChIP DNA with MinElute')
    b.split('library_input','Allocate 100 ng of ChIP DNA to library preparation','100 ng of purified ChIP DNA','Remaining purified ChIP DNA')
    end_prep=b.stock('kapa_end_preparation','Source KAPA HyperPrep end-prep enzyme mix')
    insert = Segment("genomic insert", "XXXXXXXX", placeholder=True,
                     note="Schematic width; fragment sizes vary.")
    tailed = dA_tailed_scene(repair_and_dA_tail(Construct([insert])),
                             label="dA-tailed ChIP DNA")
    b.op('end_prep', 'Repair, phosphorylate and dA-tail the DNA in one HyperPrep reaction',
         S.END_REPAIR, (end_prep,), state=tailed,
         product='End-repaired ChIP DNA with opposed 3′ dA tails')
    index = feature('chor.sample','sample_index','unknown')
    donor = Scene()
    donor.strand('PentAdapter stock', [
        Segment('PentAdapters SKU 310; native bodies and ligating ends unassigned',
                '[indexed adapter stock]', placeholder=True),
    ])
    ligation_source = 'ChOR-seq published STAR Methods, Library preparation for sequencing'
    adapters=g.input('indexed_adapters','PentaBase indexed PentAdapters, SKU 310',K.ADAPTER,
                     state=donor, source=ligation_source,
                     chemical_state={'sample_index_feature':index,'whole_adapter':'unassembled'})
    ready = deepcopy(b.x.state)
    retained_chromatin, retained_tail = b.x.state.strands["top"].segs
    ready.anneal('indexed adapter end', [Segment('Pentabase adapter body', '[adapter]', placeholder=True),
                                        Segment('complementary dT', 'T', inferred=True)],
                 to='top', pair=('complementary dT', 'top 3-prime dA'),
                 label='INFERRED complementary ligating end')
    ready.ligation_end('indexed adapter end', 'complementary dT', kind='cohesive',
                       polarity='3-prime', owner='adapter')
    ready.note('indexed adapter end', 'Candidate complementary overhang on the recovered dA-tailed '
                                      'substrate. The native PentAdapter end remains unresolved.')
    geom = AdapterLigationGeometry.unavailable(
        'The source establishes the dA-tailed ChIP substrate. The companion dA:dT panel '
        'shows a conditional complementary end; the exact Pentabase donor is unresolved.',
        b.x.state, donor)
    ligase = b.stock('kapa_ligase', 'KAPA HyperPrep ligation enzyme component',
                     K.CATALYST, R.CATALYST, source=ligation_source)
    conditions = b.cond('ligation_conditions', '1.25 µM indexed adapters, 20 °C for 60 min')
    b.op('indexed_ligate', 'INFERRED contact — ligate the indexed Pentabase adapter',
         S.LIGATION, ((adapters, R.STRUCTURAL), ligase, conditions),
         geometry=geom, state=indexed_fragment(index, retained_chromatin))
    g.annotate(DetailView('indexed_ligate','INFERRED — compatible dA:dT contact',
                          'The dA acceptor comes from the source-defined end-prep step. '
                          'The complementary dT donor is conditional on the PentAdapter stock.',
                          state=ready))
    candidate = Scene()
    recipient_arm = Segment("reference adapter paired window", "XXXXXX",
                             placeholder=True, inferred=True)
    candidate.strand("conditional sealed strand", [retained_chromatin, retained_tail, recipient_arm])
    candidate.anneal("conditional opposite", complement_segments([retained_chromatin, retained_tail, recipient_arm]),
                     to="conditional sealed strand", pair=(recipient_arm.name + "'", recipient_arm.name))
    candidate.junction("conditional sealed strand", retained_tail.name, recipient_arm.name,
                       "Conditional seal at ChIP DNA 3′ dA")
    g.annotate(DetailView("indexed_ligate", "INFERRED — compatible product-side ligation window",
                          "The paired window reuses the dA-tailed ChIP interval. "
                          "The native PentAdapter backbone and seals remain unresolved.",
                          state=candidate))
    b.clean('postligation', 'Recover ligated indexed DNA with AMPure XP beads',
            (b.stock('postligation_beads', 'Agencourt AMPure XP beads', K.SELECTION, R.SELECTION),),
            state=b.x.state)
    own=b.split('own_pool_input','Allocate the indexed nascent sample to the time-course pool','Indexed T0 library aliquot','Remaining T0 library stock')
    timecourse_source = "Published ChOR-seq STAR Methods, ChOR-seq experiments (PMC6202308 line 393)"
    other_view = Scene()
    other_view.strand("other time points", [
        Segment("Separately indexed T1, T6 and T12 libraries", "[independent time-point libraries]",
                placeholder=True)
    ], label="Other libraries with their own time-point indexes")
    others=g.input('other_indexed_timepoints','Separately prepared indexed T1, T6 and T12 samples',
                   K.MOLECULAR,state=other_view,source=timecourse_source)
    pool_view = Drawing((*own.state.rows(), Row(), *others.state.rows()))
    pool=g.product('indexed_timecourse_pool','Indexed time-course DNA pool before click labeling',
                   K.MOLECULAR,state=pool_view)
    g.react('pool_timepoints','Pool the indexed libraries before the click reaction',S.POOL,
            ((own,R.TEMPLATE),(others,R.TEMPLATE)),(pool,),changes_molecule=False,source=timecourse_source)
    b.x=pool
    b.split('click_input','Allocate 200 ng of pooled indexed DNA to click labeling','200 ng of pooled indexed DNA','Remaining indexed DNA pool')
    b.op('click', 'Click-label EdU in the indexed DNA pool', S.CHEMICAL_CONVERSION, (
        b.stock('biotin_teg_azide', 'Biotin-TEG azide label donor', K.MOLECULAR, R.STRUCTURAL),
        b.stock('click_copper', 'Copper sulfate catalyst supply', K.CATALYST, R.CATALYST),
        b.stock('click_thpta', 'THPTA copper ligand', K.MOLECULAR, R.STRUCTURAL),
        b.stock('click_aminoguanidine', 'Aminoguanidine additive', K.MOLECULAR, R.STRUCTURAL),
        b.stock('click_ascorbate', 'Sodium ascorbate reductant', K.MOLECULAR, R.STRUCTURAL),
        b.cond('click_conditions', 'Source Click-iT buffer and room-temperature incubation'),
    ), product='Biotin-tagged EdU DNA and unreacted companion material',
        state=Drawing((*indexed_fragment(index, retained_chromatin, clicked=True).rows(), Row(),
                       *others.state.rows())))
    size_beads = g.input('postclick_size_condition', 'Agencourt AMPure XP beads for 200–700 bp selection',
                         K.SELECTION)
    selected = g.product('postclick_size_kept', 'Recovered post-click size fraction',
                         K.MOLECULAR, state=b.x.state)
    excluded = g.product('postclick_size_waste', 'Fragments outside the recovered fraction', K.WASTE)
    g.react('postclick_size', 'Select the 200–700 bp fraction after click labeling', S.SELECTION,
            ((b.x, R.TEMPLATE), (size_beads, R.SELECTION)), (selected, excluded),
            changes_molecule=False)
    g.discard(excluded, 'Bead workup excludes the nonretained fractions.')
    b.x = selected
    b.op('postclick_resuspend', 'Resuspend the size-selected DNA in TE', S.GENERIC,
         (b.cond('postclick_te', 'TE buffer'),), product='Size-selected DNA in TE', state=selected.state)
    captured_peer_view = Scene()
    captured_peer_view.strand("other retained time points", [
        Segment("Possible captured library fractions from other time points",
                "[captured T1, T6 and T12 fractions]", placeholder=True)
    ], label="Independent indexed material in the captured size fraction")
    on_bead = Drawing((*indexed_fragment(index, retained_chromatin, clicked=True, captured=True).rows(),
                       Row(), *captured_peer_view.rows()))
    bead_stock = g.input('t1_bead_stock', 'MyOne streptavidin T1 bead stock', K.MOLECULAR)
    washed_stock = g.product('t1_prewash_kept', 'Washed T1 beads', K.MOLECULAR)
    prewash_waste = g.product('t1_prewash_waste', 'Separated T1 bead prewash fractions', K.WASTE)
    g.react('t1_prewash', 'Wash the T1 bead stock three times with 1× B&W buffer', S.CLEANUP,
            ((bead_stock, R.TEMPLATE), b.cond('t1_bw_stock', '1× B&W buffer')),
            (washed_stock, prewash_waste))
    g.discard(prewash_waste, 'Separated bead prewash fractions.')
    beads = g.product('t1_beads', 'Prepared T1 bead suspension', K.SELECTION)
    g.react('t1_prepare', 'Resuspend T1 beads in 2× B&W buffer', S.GENERIC,
            ((washed_stock, R.TEMPLATE),
             b.cond('t1_2x_bw', '2× B&W buffer in a volume equal to the DNA suspension')),
            (beads,), changes_molecule=False)
    captured = g.product('t1_bound', 'Indexed EdU DNA captured on T1 beads', K.MOLECULAR, state=on_bead)
    unbound = g.product('t1_unbound', 'Unbound streptavidin capture fraction', K.MOLECULAR)
    g.react('t1_capture', 'Capture biotin-labeled DNA on the prepared T1 beads', S.AFFINITY_CAPTURE,
            ((b.x, R.TEMPLATE), (beads, R.SELECTION),
             b.cond('bw_conditions', 'Rotate for 30 min at room temperature')), (captured, unbound))
    g.mark_terminal(Terminal(unbound.id, Disposition.UNRESOLVED, 'DNA in the unbound fraction leaves the selected route.'))
    b.x = captured
    b.clean('t1_bw_wash', 'Wash the captured beads four times with 1× B&W buffer', state=on_bead)
    b.clean('t1_te_wash', 'Wash twice with 1× TE containing Tween 20', state=on_bead)
    b.clean('t1_tris_wash', 'Wash once with Tris-HCl', state=on_bead)
    b.op('t1_resuspend', 'Resuspend washed beads in double-distilled water', S.GENERIC,
         (b.cond('t1_water', 'Double-distilled water'),),
         product='Washed bead suspension bearing indexed DNA', state=on_bead)
    kit_source = 'ChOR-seq Key Resources Table, KK8504; KAPA HyperPrep KR0961 v5.16, kit components'
    bulk = g.input('pcr_stock', 'KAPA HiFi HotStart ReadyMix from the KK8504 kit',
                   K.MOLECULAR, source=kit_source)
    e = g.product('pcr_enzyme', 'Polymerase in the ReadyMix', K.CATALYST)
    nt = g.product('pcr_nt', 'Nucleotides in the ReadyMix', K.MOLECULAR)
    buf = g.product('pcr_buffer', 'Buffer in the ReadyMix', K.CONDITION)
    g.react('pcr_components', 'Account for components of the ReadyMix', S.GENERIC,
            ((bulk, R.TEMPLATE),), (e, nt, buf), changes_molecule=False, source=kit_source)
    primer_mix = g.input('pcr_primer_stock',
                         'KAPA Library Amplification Primer Mix from KK8504 (10×, 20 µM each in the supplier guide)',
                         K.MOLECULAR, source=kit_source)
    f = g.product('pcr_forward', 'P5-side oligo in the supplied primer mix', K.OLIGO)
    r = g.product('pcr_reverse', 'P7-side oligo in the supplied primer mix', K.OLIGO)
    g.react('pcr_primer_components', 'Account for the two oligos in the supplied primer mix', S.GENERIC,
            ((primer_mix, R.TEMPLATE),), (f, r), changes_molecule=False, source=kit_source)
    peer_copies = Scene()
    peer_copies.strand("other time-point copies", [
        Segment("Possible PCR products from other indexed time points",
                "[T1, T6 and T12 product classes]", placeholder=True)
    ], label="Independent PCR product populations")
    copies = Drawing((*indexed_fragment(index, retained_chromatin, copied=True).rows(),
                      Row(), *peer_copies.rows()))
    pcr_suspension = Drawing((*on_bead.rows(), Row(), *copies.rows()))
    b.op('onbead_pcr', 'INFERRED P5/P7 intervals — amplify captured DNA from the washed beads for 10–15 cycles',
         S.PCR, ((e, R.CATALYST), (nt, R.STRUCTURAL), (f, R.STRUCTURAL),
                 (r, R.STRUCTURAL), (buf, R.CONDITION)),
         product='PCR suspension containing copied DNA and original bead-associated templates',
         geometry=PCRGeometry.unavailable(
             b.x.state,
             reason='The washed beads supply captured DNA with study-indexed adapter regions. '
                    'The inferred P5/P7 outer intervals are derived on the copy, while original bead-bound DNA remains in suspension. '
                    'Native SKU 310 end structure and occupied contacts for the KAPA '
                    'primers on the bead-bound precursor remain open. ' + PCR_SOURCE),
         state=pcr_suspension)
    sup = g.product('pcr_supernatant', 'PCR supernatant retained after magnetic separation',
                    K.MOLECULAR, state=copies)
    beads = g.product('pcr_beads', 'Magnet-retained bead residue; template carryover unassigned',
                      K.MOLECULAR, state=on_bead)
    magnet = g.input('postpcr_magnetic_rack', 'Source magnetic rack for streptavidin bead removal',
                     K.SELECTION)
    g.react('postpcr_magnet', 'Remove the beads and retain the PCR supernatant', S.SPLIT,
            ((b.x, R.TEMPLATE), (magnet, R.SELECTION)), (sup, beads), changes_molecule=False)
    g.mark_terminal(Terminal(beads.id, Disposition.UNRESOLVED,
                             'Bead residue is outside the recovered supernatant. '
                             'The fraction of original templates retained is unassigned.'))
    b.x = sup
    b.clean('final_ampure','Purify the retained PCR supernatant',state=b.x.state)
    b.split('load_aliquot','Allocate a portion of the cleaned library for sequencing','qChOR loading aliquot','Remaining cleaned library stock')
    instrument = g.input('sequencing_instrument', 'HiSeq 4000 or NextSeq 500; assignment unreported',
                         K.CONDITION, source=AUTHORITY + ' Methods 399')
    lib = g.product('library', 'Indexed qChOR H3K4me3 library at single-end acquisition',
                    K.LIBRARY, state=b.x.state)
    g.react('load', 'Submit the recovered indexed library for single-end sequencing', S.GENERIC,
            ((b.x, R.TEMPLATE), (instrument, R.CONDITION)), (lib,), changes_molecule=False,
            source=AUTHORITY + ' Methods 399')
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1',),
        limitation='The published route acquired single-end inserts at 50 bp on HiSeq 4000 '
                   'or 75 bp on NextSeq 500. The selected sample’s instrument, acquired cycle '
                   'count, native primer contact and index acquisition remain open.'))
    g.add_source_item(SourceItem(
        'selected_route', 'The EdU-labeled qChOR H3K4me3 preparation through sequencing',
        AUTHORITY + ' Methods 381–399 and Supplementary Figures S1 and S2.',
    ))
    g.cover_source_item(SourceCoverage('selected_route', 'modelled', 'library'))
    for location, targets in REVIEWED_SCOPE:
        g.declare_reviewed_scope(targets, AUTHORITY + ' ' + location)
    return g.require_publishable()

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('NascentT0fixedimmediatelyafterpulse',g.steps['fix_t0'].inputs[0].material,'edu_pulse_product')
    c('SpikeactualphysicalDNAcontribution',len(g.steps['spike_mix'].inputs),2)
    c('ChIPDNApurifiedbeforeindexedlibrary',g.steps['library_input'].inputs[0].material,'minelute_kept')
    c('Timecoursepoolphysicallybeforeclick',list(g.steps).index('pool_timepoints')<list(g.steps).index('click'),True)
    c('Clickusesactual200ngpooledaliquot',g.steps['click'].inputs[0].material,'click_input_selected')
    c('PCRusesbeadboundwashedDNA',g.steps['onbead_pcr'].inputs[0].material,'t1_resuspend_product')
    c('FinalcleanupusesactualPCRsupernatant',g.steps['final_ampure'].inputs[0].material,'pcr_supernatant')
    c('No directbiotindUTPbranchimport',all('biotin_dutp'not in x for x in g.materials),True)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'j.molcel.2018.08.010_PMC6202308.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1016/j.molcel.2018.08.010')):
        t=p.read_text();c('Publishedpoolbeforeclicksequence','indexed DNA from all time points in the same time course were then mixed together. Then, Click-IT' in t,True);c('PublishedpostPCRsupernatant','the supernatant was cleaned-up with Agencourt AMPure XP beads' in t,True)
    c('Selected source scope satisfies publication requirements',g.publication_problems(),[]);c.report()
def render_page():
    from chemdraw import panel, protocol_graph_panels
    from page import head, info
    from protocol_views import HandoffSection, assemble_page
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    return assemble_page(graph, [
        head("ChOR-seq — chromatin occupancy after DNA replication"),
        '<main class="wrap" data-protocol-complete="true"><h1>ChOR-seq</h1>',
        '<p>The EdU-based qChOR time course measures H3K4me3 on newly replicated '
        'DNA. The diagram follows the nascent T0 sample. Independently indexed '
        'time points contribute to the same pool before click capture.</p>',
        info('<a href="https://doi.org/10.1016/j.molcel.2018.08.010">'
             'Reverón-Gómez et al. (2018)</a>. Inferred dA:dT contact and KAPA '
             'P5/P7 intervals are shown locally. Exact adapter stock, index '
             'sequences and primer sites remain open.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The single genomic read maps H3K4me3-associated nascent DNA '
        'in the selected T0 library. Independent time-point indexes '
        'distinguish the pooled fractions. Drosophila reads supply '
        'the normalization reference.</p>',
        read_spec_table([
            read_spec("Read 1", "50 (HiSeq 4000) or 75 (NextSeq 500)",
                      "H3K4me3-associated DNA. Drosophila reads normalize the library.", "include"),
        ], "The selected sample’s instrument, loaded primer and index acquisition remain unassigned."),
        panel(graph.materials["library"].state.rows(), cls="long",
              caption="Regional T0 copy and independent time-point product classes. "
                      "Outer P5/P7 intervals are inferred. Exact end and index sequences remain open."),
        AnnotationSlot.BEFORE_WORKFLOW,
        '<h2>From pulse labeling to the captured nascent library</h2>',
        '<p>EdU marks newly synthesized DNA, and ChIP selects the H3K4me3-associated '
        'fraction. Indexing comes before pooling and click labeling. Streptavidin '
        'retains the biotin-tagged DNA, and the PCR copies proceed in the '
        'recovered supernatant.</p>',
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("edu_pulse_product", "source"), ("chip_bound", "preclear_sn"),
            ("indexed_ligate_product", "library_input_selected"),
            ("indexed_timecourse_pool", "own_pool_input_selected"),
            ("click_product", "click_input_selected"), ("t1_bound", "postclick_resuspend_product"),
            ("pcr_supernatant", "t1_resuspend_product"),
        )),
        '<details><summary>Additional ligation diagrams and analysis</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '<p>After alignment, duplicates are removed computationally and '
        'uniquely mapped H3K4me3 reads are extended to 250 bp for analysis. '
        'The direct biotin-dUTP capture route uses a different order of '
        'library preparation and capture.</p>',
        HandoffSection(), '</details>',
        '<p><a href="01_chor-seq.html">Research notes and source scope</a></p></main>',
    ], collapse_detail_views=True)


if __name__=='__main__':selftest()
