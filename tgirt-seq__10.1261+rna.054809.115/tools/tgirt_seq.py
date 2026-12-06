"""Source-owned Qin2016 TGIRT-seq ligation architecture (original Fig. S1)."""
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / 'lib')]
import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, feature, revcomp
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import DetailView, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import molecule, role

TITLE = 'TGIRT-seq — Qin 2016 RNA-adapter / cDNA-ligation method'
NOTES = '01_tgirt-seq.html'
SOURCE = '<a href="https://doi.org/10.1261/rna.054809.115">Qin et al., <i>RNA</i> (2016)</a>, Methods, Figure 1 and original Supplemental Figure S1.'
SUMMARY = 'A blocked R2 RNA/R2R DNA starter initiates TGIRT template switching. RNA hydrolysis leaves single-stranded cDNA; a preadenylated R1R adapter is ligated to its 3′ end before single-index PCR.'
CAVEAT = ('This page represents the original 2016 method. Its starter and PCR oligos differ '
          'from the later 2021 UMI/dual-index protocol. The source prints ordered R1R '
          'with 5′ phosphate but describes the ligating input as 5′ adenylated; preparation '
          'of that activated input is outside the documented reaction sequence. '
          'No selected barcode, barcode width or loaded instrument-primer reagent is assigned.')

# Source assignment is local; the shared Illumina constants supply only canonical bases.
R2_RNA = revcomp(il.TRUSEQ_READ2).replace('T', 'U')
R2_RNA_WRITTEN = ''.join('r' + base for base in R2_RNA) + '/3SpC3/'
R2R_DNA = il.TRUSEQ_READ2 + 'N'
R1R_DNA = 'GATCGTCGGACTGTAGAACTCTGAACGTGTAG'
R1R_WRITTEN = '/5Phos/' + R1R_DNA + '/3SpC3/'
R1_SITE = revcomp(R1R_DNA)
R2_SITE = revcomp(il.TRUSEQ_READ2)
P5_PRIMER = il.P5 + il.TRUSEQ_SMALL_RNA_RA5
if il.P5[:23] + R1_SITE != P5_PRIMER:
    raise ValueError('Original R1R does not supply the source P5-primer annealing arm')
INDEX_FEATURE = feature('sample_index_i7', 'sample_index', 'unknown')
INDEX = role('sample index; width unassigned', tag='cbc', molecular_feature=INDEX_FEATURE)
INDEX_RC = role('sample-index reverse complement; width unassigned', tag='cbc', molecular_feature=INDEX_FEATURE)
P7_PARTS = (Segment('P7 PCR tail', il.P7, 'p7'), INDEX,
            Segment('P7-primer annealing arm', il.TRUSEQ_READ2, 'r2'))

# The overhang is the first base of the cDNA, paired to the target RNA's 3′ base.
# It must not be discarded or treated as a UMI/extra adapter base.
CDNA_PARTS = (Segment('R2R complementary core', il.TRUSEQ_READ2, 'r2'),
              Segment('initiating target-complementary base', 'N'),
              role('copied target cDNA beyond initiating base'))
ADAPTER_CDNA = Construct(CDNA_PARTS, name='single-stranded R2R-linked cDNA')
TWO_ADAPTER_CDNA = Construct((*CDNA_PARTS, Segment('3-prime R1R adapter', R1R_DNA, 'r1')),
                             name='5-prime R2R / cDNA / R1R 3-prime')
FINAL_LIBRARY = Construct((Segment('P5 PCR tail', il.P5[:23], 'p5'),
    Segment('source R1R reverse complement', R1_SITE, 'r1'),
    role('RNA-derived insert, including starter-paired terminal base'),
    Segment('R2R reverse complement', R2_SITE, 'r2'), INDEX_RC,
    Segment('P7 reverse complement', il.P7_RC, 'p7')), name='Qin2016 single-index library')
FINAL_CAPTION = 'PCR-derived strand orientation: P5 — R1R reverse complement — RNA-derived insert — R2R reverse complement — sample-index reverse complement — P7 reverse complement. Selected index and width remain unassigned.'
SEQ_PRIMERS = ()
READ_LENGTHS = None
SEQUENCING_ENDING = 'The original plasma libraries were sequenced with paired 100-nt HiSeq2500 reads or paired 75-/150-nt NextSeq500 reads. Table1/FigureS4 distinguish datasets; no single run is silently chosen.'
SEQUENCING_UNAVAILABLE = 'The loaded sequencing-primer oligos and selected index are not declared in this model. PCR-binding sites are known; this limitation is not a claim that all linked sources omit instrument-primer bases.'
READ_SPECS = (
    sp.read_spec('Read 1', '100 HiSeq; 75 or 150 NextSeq', 'RNA-derived insert, source paired-end plasma libraries; no UMI is assigned to this original branch', 'include'),
    sp.read_spec('Read 2', '100 HiSeq; 75 or 150 NextSeq', 'opposite end of RNA-derived insert, source paired-end plasma libraries', 'include'),
)
READ_SPECS_NOTE = ("Supplemental Figure S1 places a sample index on the P7 side and shows no i5 "
                   "sample-index window on P5. The selected index sequence and technical "
                   "index acquisition are unassigned.")

def oligos():
    return ('R2 RNA (Fig. S1; 3′ spacer) — 5′-' + R2_RNA_WRITTEN + '-3′',
            'R2R DNA (equimolar single-base overhang) — 5′-' + R2R_DNA + '-3′',
            'R1R as ordered in Fig. S1 — 5′-' + R1R_WRITTEN + '-3′',
            'Illumina multiplex PCR primer — 5′-' + P5_PRIMER + '-3′',
            'Illumina barcode PCR primer — 5′-' + il.P7 + '[BARCODE]' + il.TRUSEQ_READ2 + '-3′')

def starter_scene(*, extended=False):
    if len(R2R_DNA) != len(R2_RNA) + 1 or revcomp(R2R_DNA[:-1]) != R2_RNA.replace('U', 'T'):
        raise ValueError('Original R2/R2R must form a full duplex with exactly one DNA 3-prime overhang')
    sc = Scene()
    sc.strand('rna', [Segment('R2 RNA', R2_RNA, 'rna')], label='blocked R2 RNA', mod3='/3SpC3/')
    parts = CDNA_PARTS if extended else CDNA_PARTS[:2]
    sc.anneal('dna', list(parts), to='rna', pair=('R2R complementary core', 'R2 RNA'),
              label='extended R2R DNA' if extended else 'R2R DNA primer')
    sc.note('dna', 'N is the target-pairing initiating base; not a UMI')
    return sc

def adapter_scene():
    sc = Scene()
    sc.strand('adapter', [Segment('R1R adapter', R1R_DNA, 'r1')],
              label='ligation-ready R1R', mod5='/5App/', mod3='/3SpC3/')
    sc.ligation_end('adapter', 'R1R adapter', kind='single-strand',
                    polarity='5-prime', owner='adapter')
    return sc


def ligated_scene():
    sc = Scene()
    sc.strand('cdna', list(TWO_ADAPTER_CDNA), label='5′ R2R — cDNA — R1R 3′', mod3='/3SpC3/')
    sc.junction('cdna', CDNA_PARTS[-1].name, '3-prime R1R adapter', 'sealed cDNA 3′–R1R 5′ junction')
    return sc

def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    target = graph.input('target_rna', 'plasma RNA with accessible 3-prime hydroxyl', MaterialKind.BIOLOGICAL,
                          state=molecule('target RNA', (role('target RNA'),)), primary=True)
    starter = graph.input('starter_duplex', 'original R2 RNA / R2R DNA starter', MaterialKind.OLIGO,
                           state=starter_scene())
    tgirt = graph.input('tgirt', 'source dataset-specific TeI4c or GsI-IIC/TGIRT-III RT', MaterialKind.CATALYST)
    preincubation = graph.input('preincubation_buffer', 'RT reaction medium before dNTP addition',
                                MaterialKind.CONDITION)
    rt_starter = graph.product('prepared_starter', 'Co-present starter duplex',
                               MaterialKind.OLIGO, state=starter.state)
    rt_enzyme = graph.product('prepared_tgirt', 'Co-present TGIRT enzyme', MaterialKind.CATALYST)
    rt_template = graph.product('prepared_target', 'Target RNA in the preincubated reaction',
                                MaterialKind.MOLECULAR, state=target.state)
    graph.react('preincubate_rt', 'Add TGIRT last and preincubate for 30 min at room temperature',
                StepKind.GENERIC, ((target, InputRole.TEMPLATE), (starter, InputRole.STRUCTURAL),
                                   (tgirt, InputRole.CATALYST), (preincubation, InputRole.CONDITION)),
                (rt_template, rt_starter, rt_enzyme), changes_molecule=False)
    nucleotides = graph.input('rt_dntps', 'dNTPs added to initiate reverse transcription',
                              MaterialKind.MOLECULAR)
    extended = graph.product('extended_dna', 'extended R2R DNA with RNA still present', MaterialKind.MOLECULAR,
                              state=starter_scene(extended=True))
    graph.react('template_switch', 'Template-switch and extend at 60°C for 15 min', StepKind.TEMPLATE_SWITCHING,
                ((rt_template, InputRole.TEMPLATE), (rt_starter, InputRole.STRUCTURAL),
                 (rt_enzyme, InputRole.CATALYST), (nucleotides, InputRole.STRUCTURAL)), (extended,))
    alkali = graph.input('alkali', 'NaOH, final concentration 0.25 M', MaterialKind.MOLECULAR)
    hydrolysis_heat = graph.input('hydrolysis_heat', '95 °C for 3 min', MaterialKind.CONDITION)
    hydrolysate = graph.product('alkaline_cdna', 'Single-stranded cDNA in the alkaline hydrolysate',
                                MaterialKind.MOLECULAR, state=ADAPTER_CDNA)
    graph.react('remove_rna', 'Hydrolyze RNA after template switching', StepKind.CHEMICAL_CONVERSION,
                ((extended, InputRole.TEMPLATE), (alkali, InputRole.STRUCTURAL),
                 (hydrolysis_heat, InputRole.CONDITION)), (hydrolysate,))
    acid = graph.input('neutralizing_acid', 'HCl for neutralization', MaterialKind.CONDITION)
    neutral = graph.product('neutralized_cdna', 'Neutralized cDNA mixture with hydrolysis products',
                            MaterialKind.MOLECULAR, state=ADAPTER_CDNA)
    graph.react('neutralize_cdna', 'Neutralize the hydrolysate with HCl', StepKind.QUENCHING,
                ((hydrolysate, InputRole.TEMPLATE), (acid, InputRole.CONDITION)),
                (neutral,), changes_molecule=False)
    column = graph.input('preligation_minelute', 'MinElute Reaction Cleanup Kit', MaterialKind.SELECTION)
    cdna = graph.product('completed_cdna', 'purified single-stranded R2R-linked cDNA', MaterialKind.MOLECULAR, state=ADAPTER_CDNA)
    waste = graph.product('preligation_waste', 'Fractions excluded by MinElute', MaterialKind.WASTE)
    graph.react('purify_cdna', 'Purify cDNA before adapter ligation', StepKind.CLEANUP,
                ((neutral, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (cdna, waste), changes_molecule=False)
    graph.discard(waste, 'Physically excluded by the column; composition unresolved.')
    adapter = graph.input('activated_r1r', 'Methods ligation-ready 5-prime-adenylated R1R',
                          MaterialKind.ADAPTER, state=adapter_scene())
    ligase = graph.input('app_ligase', 'Thermostable 5-prime AppDNA/RNA Ligase (NEB)', MaterialKind.CATALYST)
    dual = graph.product('two_adapter_cdna', 'R2R–cDNA–R1R ligation product', MaterialKind.MOLECULAR, state=ligated_scene())
    graph.react('ligate_r1r', 'Ligate R1R 5-prime end to cDNA 3-prime hydroxyl', StepKind.LIGATION,
                ((cdna, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)), (dual,),
                geometry=AdapterLigationGeometry.known('single-strand', adapter_scene(),
                    statement='Original Methods and Fig.1 specify a 5-prime-adenylated, 3-prime-blocked R1R donor ligated to the cDNA 3-prime end.'))
    column = graph.input('minelute', 'MinElute column', MaterialKind.SELECTION)
    recovered_ref = Construct(dual.state.strands['cdna'].segs, name='Recovered R2R–cDNA–R1R single strand')
    cleaned = graph.product('cleaned_ligation', 'MinElute-purified ligated cDNA',
                            MaterialKind.MOLECULAR, state=dual.state, chemical_state=recovered_ref)
    ligation_waste = graph.product('ligation_waste', 'Separated column fractions',
                                  MaterialKind.WASTE)
    graph.react('clean_ligation', 'Repurify ligated cDNA on the MinElute column',
                StepKind.CLEANUP, ((dual, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (cleaned, ligation_waste))
    graph.discard(ligation_waste, 'The physically separated column fractions are excluded.')
    p5 = graph.input('p5_primer', 'original unindexed P5 PCR primer', MaterialKind.OLIGO,
                      state=Construct((Segment('P5 PCR primer', P5_PRIMER),), name='original P5 primer'))
    p7 = graph.input('p7_primer', 'original indexed P7 PCR primer; barcode unassigned', MaterialKind.OLIGO,
                      state=molecule('P7 indexed primer', P7_PARTS), chemical_state=Construct(P7_PARTS))
    polymerase = graph.input('pcr_polymerase', 'Phusion High-Fidelity DNA polymerase', MaterialKind.CATALYST)
    first = PrimerExtension(cleaned.chemical_state,
                            p5.state, len(R1_SITE),
                            'The P5 primer copies purified, R1R-ligated cDNA; the P7 arm can bind its complementary daughter.',
                            template_mod3=cleaned.state.strands['cdna'].mod3)
    pcr_source = "Qin et al. 2016, plasma RNA-seq Methods and Supplemental Fig. S1"
    first_ref = first.product("Representative P5-initiated strand")
    first_scene = Scene()
    first_scene.strand("P5 daughter", list(first_ref), label=first_ref.name)
    first_product = graph.product("p5_first_copy", first_ref.name, MaterialKind.MOLECULAR,
                                  state=first_scene, chemical_state=first_ref, inferred=True)
    p5_carried = graph.product("p5_carried", p5.label, p5.kind, state=p5.state)
    p7_carried = graph.product("p7_carried", p7.label, p7.kind, state=p7.state, chemical_state=p7.chemical_state)
    pol_carried = graph.product("pol_carried", polymerase.label, polymerase.kind)
    graph.react("copy_p5", "INFERRED — P5 primer copies recovered ligation product", StepKind.EXTENSION,
                ((cleaned, InputRole.TEMPLATE),(p5, InputRole.STRUCTURAL),
                 (p7, InputRole.STRUCTURAL),(polymerase, InputRole.CATALYST)),
                (first_product,p5_carried,p7_carried,pol_carried), geometry=first, source=pcr_source)
    second = PrimerExtension(first_ref, Construct(P7_PARTS), len(il.TRUSEQ_READ2),
                             "The indexed P7 primer pairs to the copied R2R arm.")
    second_ref = second.product("Representative P7-initiated strand")
    paired = Scene()
    paired.strand("P7 daughter", list(second_ref), label=second_ref.name)
    paired.anneal("P5 daughter", list(first_ref), to="P7 daughter",
                  pair=(first_ref.segments[-1].name, P7_PARTS[-1].name),
                  unpaired=tuple(part.name for part in first_ref if part.is_role_token()),
                  label=first_ref.name)
    founder = graph.product("founding_duplex","Representative paired PCR founders",
                            MaterialKind.MOLECULAR,state=paired,chemical_state=second_ref,inferred=True)
    p5_after = graph.product("p5_after_copy", p5.label, p5.kind, state=p5.state)
    p7_after = graph.product("p7_after_copy", p7.label, p7.kind, state=p7.state, chemical_state=p7.chemical_state)
    pol_after = graph.product("pol_after_copy", polymerase.label, polymerase.kind)
    graph.react("copy_p7", "INFERRED — indexed P7 primer copies the P5 daughter", StepKind.EXTENSION,
                ((first_product,InputRole.TEMPLATE),(p5_carried,InputRole.STRUCTURAL),
                 (p7_carried,InputRole.STRUCTURAL),(pol_carried,InputRole.CATALYST)),
                (founder,p5_after,p7_after,pol_after),geometry=second,source=pcr_source)
    amplified = graph.product('amplified', 'Unpurified amplified DNA',
                              MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    graph.react('index_pcr', 'Amplify the paired descendants in the original Phusion PCR', StepKind.PCR,
                ((founder, InputRole.TEMPLATE),(p5_after,InputRole.STRUCTURAL),
                 (p7_after,InputRole.STRUCTURAL),(pol_after,InputRole.CATALYST)),(amplified,),
                geometry=PCRGeometry.unavailable(
                    founder.state,
                    reason="Both source primer footprints are checked in the founding copies. "
                           "The complete indexed P7 primer and exact product span depend on the "
                           "unassigned width of the selected index. The displayed founder is an "
                           "asymmetric two-strand Scene, so treating it as a symmetric template "
                           "would supply an unobserved complementary tract."), source=pcr_source)
    # The initial P5 copy and its indexed daughter retain distinct physical ends.
    # Trace the available sites on those actual strands without making either
    # whole strand the asserted full complement of the other.
    p5_repeat = PrimerExtension(
        second_ref, p5_after.state, len(P5_PRIMER),
        "The indexed P7 daughter copied the P5 primer end in full.")
    graph.annotate(DetailView(
        'index_pcr', 'INFERRED — P5 primer contact on the indexed founder',
        "This contact is computed on the P7-initiated strand in the paired founder. "
        "The index itself and the complete symmetric PCR span remain unassigned.",
        state=p5_repeat.rows()))
    graph.annotate(DetailView(
        'index_pcr', 'INFERRED — P7 primer contact on the P5 founder',
        "The printed P7 annealing arm contacts the complementary R2R tract on "
        "the P5-initiated strand in the paired founder.",
        state=second.rows()))
    beads = graph.input('ampure', 'AMPure XP beads', MaterialKind.SELECTION)
    library = graph.product('library', FINAL_LIBRARY.name, MaterialKind.LIBRARY,
                            state=amplified.state)
    pcr_waste = graph.product('pcr_waste', 'Separated bead cleanup fractions',
                             MaterialKind.WASTE)
    graph.react('clean_pcr', 'Purify PCR products with AMPure XP', StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (library, pcr_waste))
    graph.discard(pcr_waste, 'The physically separated PCR cleanup fractions are excluded.')
    graph.sequence(library, SequencingPlan(
        library=FINAL_LIBRARY, acquired_roles=("Read 1", "Read 2"),
        read_uses={"Read 1": "include", "Read 2": "include"},
        limitation=SEQUENCING_ENDING + " " + SEQUENCING_UNAVAILABLE))
    graph.declare_reviewed_scope(tuple(graph.materials) + tuple(graph.steps), SOURCE)
    return graph.require_publishable()
