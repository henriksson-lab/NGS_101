"""SLIC-CAGE carrier removal after a source-qualified nAnT-iCAGE boundary."""
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
import illumina as il
from chemdraw import (Construct, MolecularState, Segment, Scene, Workflow, panel, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_graph import (ProtocolGraph,MaterialKind as K,InputRole as R,
    StepKind as S,SequencingPlan,DepositedReadLayout,SourceItem,Terminal,Disposition,DetailView)
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_model import role
from adapter_ligation import AdapterLigationGeometry

SOURCE='Published PMC6280763 Methods 169–201; Supplemental Material Tables S1/2/5/6 and Fig. S20; Murata 2014 §§2.3 and 3.21, Fig. 1.'
FWD=il.P5[:20]
REV=il.P7[:21]
MURATA_3_LINKER_DOWN = 'CAAGCAGAAGACGGCATACGAGATCGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGA'
MURATA_3_LINKER_UP = 'NNNAGAUCGGAAGAGCGGUUCAGCAGGAAUGCCGAGACCGAUCUCGUAUGCCGUCUUCUGCUUG'
RT_ANCHOR = Segment('RT primer 5′ anchor', 'TCT')
RT_RANDOM = Segment('Random RT primer hexamer', 'NNNNNN', placeholder=True)


def murata_three_prime_donor():
    prefix = Segment('Unpaired Murata linker overhang', MURATA_3_LINKER_UP[:6], inferred=True)
    paired = Segment('Printed upper paired tract', MURATA_3_LINKER_UP[6:], inferred=True)
    lower = Segment('Printed lower tract', MURATA_3_LINKER_DOWN)
    donor = Scene()
    donor.strand('upper', [prefix, paired], label='Murata 3′ linker upper strand')
    donor.anneal('lower', [lower], to='upper', pair=(lower.name, paired.name),
                 label='Murata 3′ linker lower strand')
    donor.note('upper', 'Murata §2.3 writes U on the upper strand. The paired interval is computed '
               'from the printed strands. The overhang register on study cDNA remains unassigned.')
    return donor


CARRIER_F='GCGGCAGCGTTCGCTATAAC'
SITES=('TAGGGATAACAGGGTAAT','TAACTATAACGGTCCTAAGGTAGCGAA')

@dataclass(frozen=True)
class CarrierInventory:
    origin:str='Manufactured carrier RNA, distinct from biological RNA of interest'
    cap_mix:str='Main nominal90percentuncapped/10percentcapped; TableS5approximately44ug+5ug,not exact molecule fractions'
    template_range_bp:tuple=(386,1034)
    motifs:tuple=SITES
    random_ends:str='Source PCR templates have5random5prime and6random3prime nucleotides;identifier function unassigned,not UMI by default'
    geometry:str='Full pJ241/template/IVT/cap/RT/library molecules unassembled; PCR-template bp are not asserted RNA transcript lengths'

@dataclass(frozen=True)
class SelectedCuts:
    """Explicit selected strand cuts; no enzyme offsets, recognition or yield defaults."""
    sequence:str
    positions:tuple
    inferred:bool=True
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGT') or tuple(sorted(set(self.positions)))!=self.positions or any(type(i)is not int or not 0<i<len(self.sequence) for i in self.positions):
            raise ValueError('ExplicitDNA and sorted unique internal cut coordinates required')
    @property
    def pieces(self):
        points=(0,)+self.positions+(len(self.sequence),)
        return tuple(self.sequence[a:b] for a,b in zip(points,points[1:]))

def oligo(name,seq):return Construct([Segment(name,seq)])
def primer_template(carrier_only=False):
    """Regional library view using the source's diagnostic primer targets."""
    scene = Scene()
    region = 'carrier 5′ primer target' if carrier_only else '5′ linker primer target'
    scene.strand('representative DNA', [
        Segment('upstream target', '[' + region + ']', placeholder=True),
        Segment('library insert', '[retained insert]', placeholder=True),
        Segment('downstream target', '[3′ linker primer target]', placeholder=True),
    ])
    return scene


def murata_linker_reference():
    """Selected linker targets on the nAnT-iCAGE reference duplex."""
    template = Construct([
        Segment('Murata second-strand oligo', il.TRUSEQ_P5_FULL, inferred=True),
        Segment('Unmodeled cDNA and linker junctions', 'X' * 24, placeholder=True),
        Segment('Copied Murata 3′ linker downstream strand',
                revcomp(MURATA_3_LINKER_DOWN), inferred=True),
    ], name='Murata source duplex reference')
    return PCRGeometry.exact(
        template, PCRPrimer('adapter_f1', FWD), PCRPrimer('adapter_r1', REV),
        statement='Both Table S6 primers face inward on the reference. The linker-to-insert '
                  'junctions and complete post-depletion precursor remain unassembled.',
    )


def retained_linker_reference():
    view = Scene()
    view.strand('linker-ligated cDNA', [
        Segment('Retained distal linker interval', MURATA_3_LINKER_DOWN, inferred=True),
        RT_ANCHOR, RT_RANDOM,
        Segment('cDNA, barcode and linker junctions', 'X' * 15, placeholder=True),
        Segment('Common 5′-linker target', 'AGATCGGAAGAGCGTCG', inferred=True),
    ], label='INFERRED — regional first strand remaining after USER')
    return view


def second_strand_contact(retained, *, extended=False):
    """Place the reference contact on the selected retained linker interval."""
    template = retained.strands['linker-ligated cDNA']
    target = template.segs[-1]
    primer_contact = revcomp(target.top)
    if not il.TRUSEQ_P5_FULL.endswith(primer_contact):
        raise ValueError('Murata second-strand oligo must match the common linker end')
    contact = Segment('Second-strand primer 3′ contact', primer_contact)
    tail = Segment('Second-strand primer 5′ tail', il.TRUSEQ_P5_FULL[:-len(contact)])
    view = Scene()
    view.strand('linker-ligated cDNA', template.segs, label=template.label)
    extension = []
    if extended:
        extension = [
            Segment('Copied cDNA and linker junction', 'X' * 15, placeholder=True, inferred=True),
            Segment('Copied random RT primer hexamer', revcomp(RT_RANDOM.top), placeholder=True),
            Segment('Copied RT anchor', revcomp(RT_ANCHOR.top), inferred=True),
            Segment('Copied distal linker interval', revcomp(template.segs[0].top), inferred=True),
        ]
    view.anneal('second strand', [tail, contact, *extension], to='linker-ligated cDNA',
                pair=(contact.name, target.name), unpaired=(tail.name,),
                label='INFERRED — regional second strand extending through the distal linker' if extended
                else 'INFERRED — second-strand primer on the common linker end')
    return view


def physical_treatment(g, key, material, label):
    program = g.input(key + '_condition', label, K.CONDITION)
    out = g.product(key + '_product', material.label, K.MOLECULAR, state=material.state)
    g.react(key, label, S.THERMAL_TREATMENT,
            ((material, R.TEMPLATE), (program, R.CONDITION)), (out,),
            changes_molecule=False)
    return out


def opaque(g,key,x,label,measurement=None,*,state=None):
    y=g.product(key+'_product',label+'; molecular inventory and companions remain unassembled',
                K.MOLECULAR,state=state)
    inputs = ((x,R.TEMPLATE),)
    reason = 'Source-known continuation; complete source component chemistry and geometry remain open.'
    if measurement is not None:
        inputs += ((measurement,R.CONDITION),)
        reason = 'The assay drives cleanup, but this unresolved branch has no assigned assay result.'
    g.react(key,label,S.MAGIC,inputs,(y,),reason=reason)
    return y
def cleanup(g,key,x,label,measurement=None,*,source=None):
    z=g.input(key+'_selection',label,K.SELECTION)
    kept=g.product(key+'_kept','Actual source-retained DNA preparation; purity/yield not predicted',K.MOLECULAR,state=x.state)
    waste=g.product(key+'_removed','Source physically separated fractions; carrier/target purity not assumed',K.WASTE)
    inputs = ((x,R.TEMPLATE),(z,R.SELECTION))
    if measurement is not None:
        inputs += ((measurement,R.CONDITION),)
    g.react(key,label,S.CLEANUP,inputs,(kept,waste),source=source);g.discard(waste,'Actual source workup only; no perfect selectivity claim.');return kept
def digest(g,key,x):
    enzymes=g.input(key+'_enzymes','Source I-SceI5U/I-CeuI5U/CutSmart; genomic off-target sites and carrier copy distribution unassigned',K.CATALYST)
    mixture = deepcopy(x.state)
    mixture.strand(key + ' site-bearing fragments', [role('Cleaved carrier and other site-bearing DNA fragments')],
                   label='Fragment recovery after bead selection is unassigned')
    mixture.strand(key + ' residual DNA', [role('Possible uncut or partly cut carrier DNA')],
                   label='Residual carrier can remain; abundance unassigned')
    y=g.product(key+'_mixture','Library DNA, restriction fragments and possible uncut material',
                K.MOLECULAR,state=mixture)
    g.react(key,'Source carrier digestion37C3h',S.DIGESTION,((x,R.TEMPLATE),(enzymes,R.CATALYST)),(y,))
    y=physical_treatment(g,key+'_heat',y,'Heat-inactivate the restriction enzymes; retain the DNA mixture')
    return y
def diagnostic(g,key,x,label):
    keep = g.product(key+'_production', 'Source production preparation retained separately from the assay',
                     K.MOLECULAR, state=x.state, chemical_state=x.chemical_state)
    assay = g.product(key+'_assay', label, K.QC)
    g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (keep, assay), changes_molecule=False)
    g.mark_terminal(Terminal(assay.id,Disposition.QC,'Analytical material does not become the preparative DNA.'));return keep

def qpcr_assay(g, key, substrate, forward, result=None):
    source = ('SLIC-CAGE Methods and Tables S6–7; KAPA SYBR FAST KR0389 v10.16 '
              'Universal reference, exact study configuration unresolved')
    qf = g.input(key + '_f', 'Table S6 diagnostic forward primer', K.OLIGO,
                 state=oligo('source forward', forward))
    qr = g.input(key + '_r', 'Table S6 diagnostic adapter_r1 aliquot', K.OLIGO,
                 state=oligo('source reverse', REV))
    mix = g.input(key + '_kapa', 'KAPA SYBR FAST qPCR mix', K.CATALYST, source=source)
    assay = g.product(key + '_assay', 'Analytical qPCR products', K.QC)
    outputs = (assay,) if result is None else (assay, result)
    target = 'carrier-selective' if forward == CARRIER_F else 'whole-library'
    g.react(key + '_qpcr', f'Amplify the allocated aliquot for {target} qPCR',
            S.PCR, ((substrate, R.TEMPLATE), (qf, R.STRUCTURAL),
                    (qr, R.STRUCTURAL), (mix, R.CATALYST)),
            outputs, source=source, geometry=PCRGeometry.unavailable(
                substrate.state, reason='Table S6 identifies the supplied primers. '
                                        'Exact pairing on the retained assay molecules remains open.'))
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Separate analytical products.'))


def graph_for_cleanup(short_fragments=None):
    if short_fragments is not None and type(short_fragments)is not bool:raise ValueError('Explicit QC outcome or unassigned outcome required')
    g=ProtocolGraph('SLIC-CAGE — source10ngrecipe and conditional carrier depletion',authority=SOURCE,representation='published_instance')
    target=g.input('target_rna','Illustrative 10 ng S. cerevisiae RNA input; exact sample and transcript composition unassigned',K.MOLECULAR,primary=True)
    carrier=g.input('carrier_rna','Source4990ng carrier mix for total5ug RNA; upstream PCR/T7/partialcapping/diagnostic preparation unassembled',K.MOLECULAR,chemical_state=CarrierInventory())
    x=g.product('mixed_rna','Physical target+manufactured carrier RNA, not a covalent assembly',K.MOLECULAR)
    g.react('mix','Source10ng+4990ng illustrative input recipe',S.POOL,((target,R.TEMPLATE),(carrier,R.TEMPLATE)),(x,))
    linker_source = 'Murata et al. 2014 Fig. 1 and §§3.15–3.18 as delegated in SLIC-CAGE Methods'
    cdna = Segment('cDNA interval', 'XXXXXXXX', placeholder=True)
    released_cdna = Scene()
    released_cdna.strand('selected first-strand cDNA', [RT_ANCHOR, RT_RANDOM, cdna],
                         label='Released single-stranded cDNA entering first linker ligation', mod5='P')
    capture_source = ('SLIC-CAGE Methods line 185 delegates Murata et al. 2014 '
                      '§§3.1–3.13, pp. 73–77; sample separation and no complete drying')
    rna_window = Segment('Retained RNA interval', 'XXXXXXXX', placeholder=True)
    site = Segment('RNA site selected by the random hexamer', 'XXXXXX', placeholder=True)

    def hybrid_view(rna_label):
        scene = Scene()
        scene.strand('RNA', [rna_window, site], label=rna_label)
        scene.anneal('cDNA', [RT_ANCHOR, RT_RANDOM, cdna], to='RNA',
                     pair=(RT_RANDOM.name, site.name), unpaired=(RT_ANCHOR.name,),
                     label='First-strand cDNA with retained primer', mod5='P')
        return scene

    hybrid_state = hybrid_view('RNA paired to the newly copied cDNA')
    rt_primer_view = Scene()
    rt_primer_view.strand('RT primer', [RT_ANCHOR, RT_RANDOM], mod5='P')
    rt_primer = g.input('cage_rt_primer', 'Murata 5′-phosphorylated random-anchor RT primer',
                        K.OLIGO, state=rt_primer_view,
                        source='Murata et al. 2014, §2.3 pp. 72–73 and §3.1 p. 74; SLIC-CAGE Methods line 185')
    rt_enzyme = g.input('cage_rt_enzyme', 'SuperScript III in the Murata RT mixture',
                        K.CATALYST, source=capture_source)
    rt_mix = g.input('cage_rt_conditions', 'Murata first-strand buffer, DTT, dNTPs and trehalose/sorbitol',
                     K.CONDITION, source=capture_source)
    copied = g.product('cage_first_strand', 'RNA:cDNA hybrids in the retained target and carrier mixture',
                       K.MOLECULAR, state=hybrid_state)
    g.react('cage_reverse_transcription', 'Copy the mixed RNA using the delegated Murata RT step',
            S.REVERSE_TRANSCRIPTION, ((x,R.TEMPLATE),(rt_primer,R.STRUCTURAL),(rt_enzyme,R.CATALYST),
                                      (rt_mix,R.CONDITION)),(copied,),source=capture_source)
    recovered = cleanup(g, 'cage_recover_hybrids', copied,
                        'Recover RNA:cDNA hybrids using RNAClean XP')
    periodate = g.input('cage_periodate', 'Sodium periodate for RNA diol oxidation',
                        K.MOLECULAR, source=capture_source)
    oxidation_buffer = g.input('cage_oxidation_buffer', 'Sodium acetate in the oxidation reaction',
                               K.CONDITION, source=capture_source)
    oxidized = g.product('cage_oxidized_hybrids', 'Hybrids with oxidized RNA diols',
                         K.MOLECULAR, state=hybrid_view('RNA with oxidized available diols'))
    g.react('cage_oxidize', 'Oxidize available RNA diols in the recovered hybrids',
            S.CHEMICAL_CONVERSION, ((recovered,R.TEMPLATE),(periodate,R.STRUCTURAL),
                                     (oxidation_buffer,R.CONDITION)),
            (oxidized,),source=capture_source)
    glycerol = g.input('cage_glycerol', 'Glycerol for stopping oxidation', K.CONDITION)
    tris = g.input('cage_tris', 'Tris–HCl for pH adjustment', K.CONDITION)
    quenched = g.product('cage_oxidation_stopped', 'Quenched oxidized hybrid preparation',
                         K.MOLECULAR, state=oxidized.state)
    g.react('cage_stop_oxidation', 'Stop oxidation with glycerol and adjust pH with Tris–HCl',
            S.QUENCHING, ((oxidized,R.TEMPLATE),(glycerol,R.CONDITION),(tris,R.CONDITION)),
            (quenched,),changes_molecule=False,source=capture_source)
    cleaned = cleanup(g, 'cage_recover_oxidized', quenched, 'Recover oxidized hybrids by RNAClean XP')
    hydrazide = g.input('cage_biotin_hydrazide', 'Biotin hydrazide for oxidized RNA diols',
                        K.MOLECULAR,source=capture_source)
    tagging_buffer = g.input('cage_tagging_buffer', 'Sodium acetate in the biotinylation reaction',
                             K.CONDITION, source=capture_source)
    tagged_hybrids = hybrid_view('RNA carrying a cap-associated biotin tag in the selected class')
    tagged = g.product('cage_tagged_hybrids', 'Biotin-treated hybrid preparation',
                       K.MOLECULAR,state=tagged_hybrids)
    g.react('cage_tag_diols', 'Tag oxidized RNA diols in the recovered preparation',
            S.CHEMICAL_CONVERSION, ((cleaned,R.TEMPLATE),(hydrazide,R.STRUCTURAL),
                                     (tagging_buffer,R.CONDITION)),
            (tagged,),source=capture_source)
    purified = cleanup(g, 'cage_recover_tagged', tagged,
                       'Recover biotin-treated hybrids using RNAClean XP and 2-propanol')
    rnase = g.input('cage_pre_capture_rnase', 'RNase ONE for digestion of exposed RNA',
                    K.CATALYST,source=capture_source)
    hybrids = hybrid_view('Selected cap-associated RNA:cDNA hybrid after digestion')
    x = g.product('cage_out', 'RNase-treated hybrid preparation for cap capture',
                  K.MOLECULAR,state=hybrids)
    g.react('cage', 'Digest exposed RNA before cap capture', S.DIGESTION,
            ((purified,R.TEMPLATE),(rnase,R.CATALYST)),(x,),source=capture_source)
    g.declare_reviewed_scope(
        (rt_primer.id,rt_enzyme.id,rt_mix.id,'cage_reverse_transcription','cage_recover_hybrids',
         'cage_recover_hybrids_selection',periodate.id,oxidation_buffer.id,'cage_oxidize',glycerol.id,tris.id,
         'cage_stop_oxidation','cage_recover_oxidized','cage_recover_oxidized_selection',
         hydrazide.id,tagging_buffer.id,'cage_tag_diols','cage_recover_tagged','cage_recover_tagged_selection',
         rnase.id,'cage'),
        'Cvetesic et al. Methods line 185 and delegated Murata et al. 2014 §§3.1–3.8, pp. 73–76.')
    beads = g.input('cage_capture_beads', 'Murata tRNA-blocked streptavidin M-270 beads',
                    K.SELECTION, source=capture_source)
    bound = g.product('cage_bound_hybrids', 'Bead-retained cap-associated hybrid fraction',
                      K.MOLECULAR, state=hybrids)
    other = g.product('cage_unbound', 'Unbound hybrid preparation and discarded washes', K.WASTE)
    g.react('cage_capture', 'Capture and wash the bead-associated cap-trapping fraction',
            S.AFFINITY_CAPTURE, ((x, R.TEMPLATE), (beads, R.SELECTION)), (bound, other),
            source=capture_source)
    g.discard(other, 'The protocol removes the cleared supernatant and washes.')
    release_source = ('SLIC-CAGE Methods line 185 and delegated Murata et al. 2014 '
                      '§§3.9–3.14, pp. 76–79; no complete drying in SLIC-CAGE')
    x = cleanup(g, 'cage_release', bound, 'Pool the two cDNA release supernatants from the beads',
                source=release_source)
    release_rnase_h = g.input('cage_release_rnase_h', 'RNase H', K.CATALYST, source=release_source)
    release_rnase_one = g.input('cage_release_rnase_one', 'RNase ONE', K.CATALYST,
                                source=release_source)
    digested = g.product('cage_release_digested', 'Released cDNA and digested RNA material',
                         K.MOLECULAR, state=released_cdna)
    g.react('cage_release_digest', 'Digest residual RNA in the released fraction', S.DIGESTION,
            ((x, R.TEMPLATE), (release_rnase_h, R.CATALYST), (release_rnase_one, R.CATALYST)),
            (digested,), source=release_source)
    x = cleanup(g, 'cage_release_recovery', digested, 'Recover cDNA with AMPure XP',
                source=release_source)
    second_rnase = g.input('cage_residual_rnase_one', 'Fresh RNase ONE', K.CATALYST,
                           source=release_source)
    processed = g.product('cage_residual_rna_digested', 'Further RNA-depleted cDNA preparation',
                          K.MOLECULAR, state=released_cdna)
    g.react('cage_residual_digest', 'Digest remaining RNA after cDNA recovery', S.DIGESTION,
            ((x, R.TEMPLATE), (second_rnase, R.CATALYST)), (processed,), source=release_source)
    x = cleanup(g, 'cage_ligation_recovery', processed,
                'Recover the single-stranded cDNA for linker ligation', source=release_source)
    g.declare_reviewed_scope((beads.id, 'cage_capture'), capture_source)
    g.declare_reviewed_scope(
        ('cage_release', 'cage_release_selection', release_rnase_h.id, release_rnase_one.id,
         'cage_release_digest', 'cage_release_recovery', 'cage_release_recovery_selection',
         second_rnase.id, 'cage_residual_digest', 'cage_ligation_recovery',
         'cage_ligation_recovery_selection'),
        release_source)
    five_linker = Segment('5′ CAGE linker', '[cap-proximal linker]', placeholder=True)
    three_linker = Segment('3′ CAGE linker', '[opposite linker]', placeholder=True)
    for side, cleanup_label in (
        ('5', 'Recover 5′-linker cDNA in the first AMPure cleanup'),
        ('3', 'Recover dual-linker cDNA after AMPure cleanup'),
    ):
        key = 'cage_linker_' + side
        donor = Scene()
        segment = five_linker if side == '5' else three_linker
        donor.strand('linker-bearing strand', [segment], label=f'{side}′ CAGE linker contribution')
        donor.note('linker-bearing strand', 'Linker segment carried into the selected cDNA product. '
                   'Companion strands and their occupied register remain unassigned.')
        linker = g.input(key + '_stock', f'Murata {side}′ CAGE linker', K.ADAPTER,
                         state=donor, source=linker_source)
        ligase = g.input(key + '_ligase', 'DNA Ligation Mighty Mix aliquot for this linker', K.CATALYST,
                         source=linker_source)
        sealed = Scene()
        parts = [RT_ANCHOR, RT_RANDOM, cdna, five_linker]
        if side == '3':
            parts.insert(0, three_linker)
        sealed.strand('selected first-strand cDNA', parts,
                      label='Selected linker-bearing first-strand cDNA', mod5='P' if side == '5' else '')
        sealed.junction('selected first-strand cDNA', cdna.name, five_linker.name,
                        'Cap-proximal linker junction')
        if side == '3':
            sealed.junction('selected first-strand cDNA', three_linker.name, RT_ANCHOR.name,
                            'Opposite-end linker junction')
        ligated = g.product(key + '_product',
                            f'cDNA bearing the {side}′ CAGE linker and residual reagents',
                            K.MOLECULAR, state=sealed)
        g.react(key, f'Ligate the {side}′ CAGE linker to the recovered cDNA', S.LIGATION,
                ((x, R.TEMPLATE), (linker, R.STRUCTURAL), (ligase, R.CATALYST)), (ligated,),
                geometry=AdapterLigationGeometry.unavailable(
                    'The source establishes the ordered ligations and recoveries; '
                    'the complete ligation-ready pairing and junction bases remain open.',
                    x.state, linker.state),
                source=linker_source)
        if side == '3':
            g.annotate(DetailView(
                key, 'INFERRED — paired tracts in the Murata 3′ linker reference',
                'The two orders are printed in Murata §2.3, p. 73. The donor duplex '
                'does not establish the study insert contact or native covalent junction.',
                state=murata_three_prime_donor()))
        x = cleanup(g, key + '_cleanup', ligated, cleanup_label)
        if side == '5':
            x = cleanup(g, key + '_second_cleanup', x,
                        'Recover 5′-linker cDNA in the second AMPure cleanup')
    inherited = 'Murata et al. 2014 §§2.3, 3.19–3.23 as delegated in SLIC-CAGE Methods'
    sap = g.input('cage_sap', 'Shrimp alkaline phosphatase', K.CATALYST, source=inherited)
    phosphate_treated = g.product('cage_sap_product', 'Linker-ligated cDNA following phosphatase treatment',
                                  K.MOLECULAR, state=x.state)
    g.react('cage_phosphatase', 'Treat the linker-ligated cDNA preparation with phosphatase',
            S.DEPHOSPHORYLATION, ((x, R.TEMPLATE), (sap, R.CATALYST)), (phosphate_treated,),
            source=inherited)
    user = g.input('cage_user', 'USER enzyme added to the treated preparation', K.CATALYST,
                   source=inherited)
    linker_treated = g.product('cage_user_product', 'Treated cDNA and linker cleavage products',
                               K.MOLECULAR, state=retained_linker_reference(), inferred=True)
    g.react('cage_user_digest', 'Treat the phosphatase-reaction mixture with USER enzyme',
            S.DIGESTION, ((phosphate_treated, R.TEMPLATE), (user, R.CATALYST)), (linker_treated,),
            source=inherited)
    x = cleanup(g, 'cage_linker_cleanup', linker_treated,
                'Recover the cDNA by AMPure purification while retaining separate samples')
    primer = g.input('cage_second_primer', 'Inferred Murata nAnT-iCAGE second-strand oligo',
                     K.OLIGO,
                     state=Construct([Segment('Murata second-strand oligo', il.TRUSEQ_P5_FULL,
                                              inferred=True)]),
                     inferred=True, source=inherited)
    polymerase = g.input('cage_polymerase', 'DeepVent (exo−) DNA polymerase', K.CATALYST,
                         source=inherited)
    primed = g.product('cage_primed', 'Selected cDNA with second-strand primer bound',
                       K.MOLECULAR, state=second_strand_contact(x.state), inferred=True)
    g.react('cage_primer_anneal', 'INFERRED — place the second-strand oligo on the common linker end',
            S.HYBRIDIZATION, ((x, R.TEMPLATE), (primer, R.STRUCTURAL)), (primed,), source=inherited)
    selected_copy = second_strand_contact(primed.state, extended=True)
    second = g.product('cage_duplex', 'Second-strand products and residual priming reagents',
                       K.MOLECULAR, state=selected_copy, inferred=True)
    g.react('cage_second_strand', 'INFERRED — show the oligo retained on second-strand cDNA',
            S.EXTENSION, ((primed, R.TEMPLATE), (primed, R.SELF_PRIMER), (polymerase, R.CATALYST)),
            (second,), source=inherited)
    exo = g.input('cage_exonuclease', 'Exonuclease I for residual primer digestion', K.CATALYST,
                  source=inherited)
    digested = g.product('cage_primer_digested', 'cDNA and products of primer digestion',
                         K.MOLECULAR, state=selected_copy, inferred=True)
    g.react('cage_primer_digest', 'Digest residual primer before bead purification', S.DIGESTION,
            ((second, R.TEMPLATE), (exo, R.CATALYST)), (digested,), source=inherited)
    recovered = cleanup(g, 'cage_clean', digested, 'Recover cDNA in the final nAnT-iCAGE AMPure cleanup')
    initial_qc_source = 'Published SLIC-CAGE Methods, PMC6280763 lines 185–189.'
    concentration = g.input('cage_concentrator', 'Centrifugal concentration without drying',
                            K.CONDITION, source=initial_qc_source)
    concentrated = g.product('cage_concentrated', 'Concentrated library with liquid remaining',
                             K.MOLECULAR, state=recovered.state, inferred=True)
    g.react('cage_concentrate', 'Concentrate the recovered sample while monitoring residual volume',
            S.GENERIC, ((recovered, R.TEMPLATE), (concentration, R.CONDITION)),
            (concentrated,), changes_molecule=False, source=initial_qc_source)
    water = g.input('cage_volume_water', 'Water for the study-specific volume adjustment',
                    K.CONDITION, source=initial_qc_source)
    x = g.product('cage_concentrate_product', 'Recovered library adjusted to 15 µL without drying',
                  K.MOLECULAR, state=concentrated.state, inferred=True)
    g.react('cage_adjust_volume', 'Adjust the remaining sample to 15 µL with water',
            S.GENERIC, ((concentrated, R.TEMPLATE), (water, R.CONDITION)), (x,),
            changes_molecule=False, source=initial_qc_source)
    g.declare_reviewed_scope(
        ('cage_sap', 'cage_phosphatase', 'cage_user', 'cage_user_digest', 'cage_linker_cleanup_selection',
         'cage_linker_cleanup', 'cage_second_primer', 'cage_polymerase', 'cage_primer_anneal',
         'cage_second_strand', 'cage_exonuclease',
         'cage_primer_digest', 'cage_clean_selection', 'cage_clean'), inherited)
    g.declare_reviewed_scope((concentration.id, 'cage_concentrate', water.id, 'cage_adjust_volume'),
                             initial_qc_source)
    assay = g.product('initial_bioanalyzer_assay', 'One µL of the recovered sample for QC',
                      K.QC, state=x.state)
    retained = g.product('initial_bioanalyzer_production', 'Remaining 14 µL for carrier digestion',
                         K.MOLECULAR, state=x.state)
    g.react('initial_bioanalyzer', 'Withdraw the Bioanalyzer aliquot before carrier digestion',
            S.SPLIT, ((x, R.TEMPLATE),), (retained, assay),
            changes_molecule=False, source=initial_qc_source)
    chip = g.input('initial_bioanalyzer_chip', 'Agilent Bioanalyzer HS DNA chip',
                   K.CONDITION, source=initial_qc_source)
    assayed = g.product('initial_bioanalyzer_assayed', 'Measured aliquot outside production', K.QC)
    g.react('measure_initial_bioanalyzer', 'Check the recovered library on the Bioanalyzer',
            S.GENERIC, ((assay, R.TEMPLATE), (chip, R.CONDITION)), (assayed,),
            changes_molecule=False, source=initial_qc_source)
    g.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Separate analytical aliquot.'))
    g.declare_reviewed_scope(('initial_bioanalyzer', chip.id, 'measure_initial_bioanalyzer'),
                             initial_qc_source)
    x = retained
    x=digest(g,'digest1',x)
    x = cleanup(g, 'clean1', x, 'Recover the first digested library with 1.8× AMPure and elute in 42 µL water')
    depletion_source = 'Published PMC6280763 Methods lines 189–195, first carrier depletion'
    concentrator = g.input('first_carrier_concentrator', 'Centrifugal concentrator',
                           K.CONDITION, source=depletion_source)
    concentrated = g.product('first_carrier_concentrated', 'Recovered library concentrated to 20 µL',
                             K.MOLECULAR, state=x.state, chemical_state=x.chemical_state)
    g.react('concentrate_clean1', 'Concentrate the first depleted eluate before allocation',
            S.GENERIC, ((x, R.TEMPLATE), (concentrator, R.CONDITION)), (concentrated,),
            changes_molecule=False, source=depletion_source)
    g.declare_reviewed_scope((concentrator.id, 'concentrate_clean1'), depletion_source)
    x = concentrated
    # Separate diagnostic reactions; never place all three primers in one tube.
    prod=g.product('pcr_input','Source18ul production DNA allocated to100ul amplification',K.MOLECULAR,state=x.state)
    sample=g.product('qpcr_input','Source analytical DNA allocation;1ul per qPCR, whole-library and carrier-selective assays; technical replicates/scaling unassigned',K.QC)
    g.react('qpcr_allocate','Source20ul preparation/qPCR/18ul PCR allocation; no invented replicate count',S.SPLIT,((x,R.TEMPLATE),),(prod,sample))
    assay_inputs=[g.product(k+'_input','Source separate1ul '+k+'qPCR input; technical replicate counts/scaling unassigned',K.QC,state=x.state) for k in ('whole','carrier')]
    g.react('diagnostic_allocate','Allocate separate whole-library and carrier-selective qPCR aliquots',S.SPLIT,((sample,R.TEMPLATE),),tuple(assay_inputs))
    production_cycles = g.product('production_cycles',
        'Production PCR cycle setting derived from the whole-library Ct', K.CONDITION)
    remaining_carrier_estimate = g.product('remaining_carrier_estimate',
        'Residual carrier estimate from the carrier-selective qPCR', K.QC)
    qpcr_assay(g, 'whole', assay_inputs[0], FWD, production_cycles)
    qpcr_assay(g, 'carrier', assay_inputs[1], CARRIER_F, remaining_carrier_estimate)
    reference = murata_linker_reference()
    g.annotate(DetailView('whole_qpcr', 'INFERRED — cycle-selection contacts on the linker reference',
                          reference.statement, state=reference.rows()))
    g.mark_terminal(Terminal(remaining_carrier_estimate.id, Disposition.QC,
                             'Analytical carrier estimate; only the whole-library Ct sets production PCR cycles.'))
    f=g.input('pcr_f','Publishedadapter_f1 production primer, separate stock aliquot',K.OLIGO,state=oligo('adapter_f1',FWD));r=g.input('pcr_r','Publishedadapter_r1 production primer, separate stock aliquot',K.OLIGO,state=oligo('adapter_r1',REV))
    pcr_source = 'Published SLIC-CAGE Methods lines 189–195 and Supplemental Tables S6–S9'
    mix_source = pcr_source + '; KAPA HiFi HotStart ReadyMix KR0370 v5.13 common reagent roles'
    ready = g.input('kapa', 'Source KAPA HiFi HotStart ReadyMix', K.MOLECULAR, source=mix_source)
    enz = g.product('kapa_polymerase', 'Polymerase supplied in the same ReadyMix', K.CATALYST)
    nts = g.product('kapa_nucleotides', 'Nucleotides supplied in the same ReadyMix', K.MOLECULAR)
    buffer = g.product('kapa_buffer', 'Buffer supplied in the same ReadyMix', K.CONDITION)
    g.react('kapa_components', 'Identify the co-present ReadyMix components', S.GENERIC,
            ((ready, R.TEMPLATE),), (enz, nts, buffer), changes_molecule=False, source=mix_source)
    g.declare_reviewed_scope((ready.id, 'kapa_components'), mix_source)
    amplified = deepcopy(prod.state)
    amplified.strand('PCR product class', [role('Amplified target and residual carrier DNA')],
                     label='Native end geometry and product distribution remain open')
    x = g.product('pcr_product', 'New DNA copies and possible original templates from the production aliquot',
                  K.MOLECULAR, state=amplified)
    g.react('pcr','Amplify the 18 µL preparative aliquot using cycles from the whole-library Ct',
            S.PCR, ((prod,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(enz,R.CATALYST),
                    (nts,R.NUCLEOTIDES),(buffer,R.CONDITION),
                    (production_cycles,R.CONDITION)), (x,), source=pcr_source,
            geometry=StrandPCRGeometry(
                prod.state, (PCRStrandContact('second strand', r.id, r.state, len(REV)),),
                'INFERRED — adapter_r1 pairs with the inherited distal linker interval on '
                'a second strand copied through that linker and retained after carrier depletion. '
                'The opposite native site and full precursor assembly remain open.'))
    reference = murata_linker_reference()
    g.annotate(DetailView('pcr', 'INFERRED — primer contacts on the Murata linker reference',
                          reference.statement, state=reference.rows()))
    concentrator = g.input('post_pcr_concentrator', 'Centrifugal concentrator',
                           K.CONDITION, source=pcr_source)
    x = cleanup(g, 'pcr_clean', x, 'Recover the PCR library using 1.8× AMPure and elute in 42 µL water')
    concentrated = g.product('pcr_concentrated', 'Amplified library concentrated to 14 µL',
                             K.MOLECULAR, state=x.state)
    g.react('pcr_concentrate', 'Concentrate the amplified eluate before the second carrier digest',
            S.GENERIC, ((x, R.TEMPLATE), (concentrator, R.CONDITION)), (concentrated,),
            changes_molecule=False, source=pcr_source)
    x = digest(g, 'digest2', concentrated)
    eluate = cleanup(g, 'clean2', x, 'Recover the digested library using 1× AMPure and elute in 42 µL water')
    x = g.product('clean2_concentrated', 'Recovered eluate concentrated to 12 µL for size assessment',
                  K.MOLECULAR, state=eluate.state)
    g.react('clean2_concentrate', 'Concentrate the second depleted eluate before fragment sizing',
            S.GENERIC, ((eluate, R.TEMPLATE), (concentrator, R.CONDITION)), (x,),
            changes_molecule=False, source=pcr_source)
    g.declare_reviewed_scope((
        'digest1_enzymes', 'digest1', 'digest1_heat_condition', 'digest1_heat',
        'clean1_selection', 'clean1', 'qpcr_allocate', 'diagnostic_allocate', f.id, r.id,
        enz.id, 'pcr', 'pcr_clean_selection', 'pcr_clean', 'digest2_enzymes', 'digest2',
        'digest2_heat_condition', 'digest2_heat', 'clean2_selection', 'clean2',
        concentrator.id, 'pcr_concentrate', 'clean2_concentrate',
    ), pcr_source)
    qc_input = g.product('second_bioanalyzer_assay', 'Separate analytical aliquot',
                         K.QC, state=x.state)
    production = g.product('second_bioanalyzer_production', 'Reserved production DNA',
                           K.MOLECULAR, state=x.state, chemical_state=x.chemical_state)
    g.react('second_bioanalyzer', 'Allocate DNA for sizing and reserve the production DNA',
            S.SPLIT, ((x,R.TEMPLATE),), (production,qc_input))
    measurement = g.product('optional_size_observation', 'Short-fragment presence by HS DNA Bioanalyzer',
                             K.CONDITION)
    qc_spent = g.product('optional_size_qc_spent', 'Analyzed sizing aliquot',
                         K.QC, state=qc_input.state)
    g.react('measure_optional_size', 'Measure whether fragments below 300 bp remain',
            S.GENERIC, ((qc_input,R.TEMPLATE),), (measurement,qc_spent), changes_molecule=False,
            source='Published Methods, carrier depletion and sequencing, JATS lines 195–199')
    g.mark_terminal(Terminal(qc_spent.id,Disposition.QC,'Separate sizing aliquot.'))
    x=production
    if short_fragments is True:
        x = cleanup(g, 'optional_size', x,
                    'Adjust to 30 µL, select with 0.8× AMPure, and elute in 42 µL water', measurement)
        sizing_source = 'Published PMC6280763 Methods line 197, optional size selection'
        concentrator = g.input('optional_size_concentrator', 'Centrifugal concentrator',
                               K.CONDITION, source=sizing_source)
        concentrated = g.product('optional_size_concentrated', 'Selected DNA concentrated to 12 µL',
                                 K.MOLECULAR, state=x.state, chemical_state=x.chemical_state)
        g.react('concentrate_optional_size', 'Concentrate the recovered eluate before repeat sizing',
                S.GENERIC, ((x, R.TEMPLATE), (concentrator, R.CONDITION)), (concentrated,),
                changes_molecule=False, source=sizing_source)
        g.declare_reviewed_scope((concentrator.id, 'concentrate_optional_size'), sizing_source)
        x = concentrated
        x=diagnostic(g,'repeat_bioanalyzer',x,'Source repeatBioanalyzer analytical aliquot after optional size selection')
    elif short_fragments is None:
        x = opaque(g, 'optional_size', x,
                   'Conditional AMPure size selection and Bioanalyzer recheck if short fragments are present; '
                   'the QC decision and fraction recovery remain unassigned', measurement, state=x.state)
    final_source = 'SLIC-CAGE final carrier assessment in Methods and Supplemental Fig. S20'
    retained = g.product('final_qc_production', 'Production stock after final analytical allocation',
                         K.MOLECULAR, state=x.state, chemical_state=x.chemical_state)
    whole_final = g.product('final_whole_input', 'Final whole-library qPCR aliquot',
                            K.QC, state=primer_template())
    carrier_final = g.product('final_carrier_input', 'Final carrier-selective qPCR aliquot',
                              K.QC, state=primer_template(True))
    fluorometry = g.product('final_picogreen_input', 'Final PicoGreen concentration aliquot',
                            K.QC, state=x.state)
    g.react('final_qc', 'Allocate final qPCR and concentration assays separately',
            S.SPLIT, ((x, R.TEMPLATE),), (retained, whole_final, carrier_final, fluorometry),
            changes_molecule=False, source=final_source)
    qpcr_assay(g, 'final_whole', whole_final, FWD)
    qpcr_assay(g, 'final_carrier', carrier_final, CARRIER_F)
    reagent = g.input('picogreen_reagent', 'PicoGreen concentration assay', K.CONDITION,
                      source=final_source)
    measured = g.product('picogreen_assay', 'Concentration assay material', K.QC,
                         state=fluorometry.state)
    g.react('measure_picogreen', 'Measure final library concentration on the allocated aliquot',
            S.GENERIC, ((fluorometry, R.TEMPLATE), (reagent, R.CONDITION)), (measured,),
            changes_molecule=False, source=final_source)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Separate concentration assay.'))
    x = retained
    others = g.input('other_libraries', 'Other independently prepared and QC-checked yeast '
                     'library contributions; exact batch membership and amounts unassigned',
                     K.LIBRARY, source='Published SLIC-CAGE Methods, PMC6280763 lines 185 and 201')
    acquisition_source = ('SLIC-CAGE Methods, PMC6280763 JATS lines 185 and 201; '
                          'E-MTAB-6519 SDRF, ERX2372893 and ERX2372895 experiment records')
    pool = g.product('sequencing_pool', 'Source sequencing pool showing the selected library contribution',
                     K.LIBRARY, state=x.state, chemical_state=x.chemical_state)
    g.react('pool', 'Pool individually prepared libraries immediately before sequencing', S.POOL,
            ((x, R.TEMPLATE), (others, R.TEMPLATE)), (pool,),
            changes_molecule=False, source=acquisition_source)
    platform=g.input('miseq','Illumina MiSeq, selected S. cerevisiae single-end branch',
                     K.CONDITION,source=acquisition_source)
    loaded=g.product('loaded_pool','Individually QC-checked production libraries presented for acquisition',
                     K.LIBRARY, state=pool.state, chemical_state=pool.chemical_state)
    g.react('load_pool','Present the pooled libraries for single-end sequencing',S.GENERIC,
            ((pool,R.TEMPLATE),(platform,R.CONDITION)),(loaded,),
            changes_molecule=False,source=acquisition_source)
    g.declare_reviewed_scope((others.id, 'pool', platform.id, 'load_pool', loaded.id),
                             acquisition_source)
    g.sequence(loaded, SequencingPlan(
        acquired_roles=('Read 1',),
        read_lengths={'Read 1': 50},
        deposited_reads=tuple(DepositedReadLayout(
            run, (('Read 1', 48),), 'https://www.ebi.ac.uk/ena/browser/view/' + run,
        ) for run in ('ERR2321827', 'ERR2321829')),
        read_uses={'Read 1': 'Locate the cap-proximal genomic start after accounting for extra 5′ G.'},
        limitation=(
            'The selected yeast pool uses MiSeq single-end 50 bp in the published Methods. '
            'E-MTAB-6519 matches ERX2372893 and ERX2372895 to 10 ng yeast SLIC-CAGE samples '
            'and MiSeq acquisition. The corresponding runs are ERR2321827 and ERR2321829. '
            'The archive construction notes report single-end 50 bp. The exact run XMLs each '
            'store one populated, fixed 48-base field. The reason for the difference and the selected '
            'pool membership remain open. Mouse libraries use a separate HiSeq 2500 route. '
            'The linker, index and read-primer geometry and batch QC results remain open. '
            'Carrier qPCR uses a separate physical aliquot. CAGEr handles extra 5′ G bases and '
            'the analysis retains uniquely mapped reads. The carrier digestions are physical '
            'library-preparation steps.'
        ),
    ))
    g.declare_reviewed_scope(
        ('target_rna', 'carrier_rna', 'mix'),
        'Published SLIC-CAGE Methods, PMC6280763 lines 177 and 181–185, supplied carrier and yeast RNA blend.')
    g.declare_reviewed_scope(
        ('whole_f', 'whole_r', 'whole_kapa', 'whole_qpcr',
         'carrier_f', 'carrier_r', 'carrier_kapa', 'carrier_qpcr'),
        'Published Methods, PMC6280763 line 191 and Tables S6–S7, separate first diagnostic assays.')
    g.declare_reviewed_scope(
        ('second_bioanalyzer', 'measure_optional_size'),
        'Published Methods, PMC6280763 line 197, fragment sizing for the below-300-bp decision.')
    if short_fragments is not False:
        g.declare_reviewed_scope(
            ('optional_size',),
            'Published Methods, PMC6280763 line 197, conditional cleanup when fragments below 300 bp remain.')
    g.declare_reviewed_scope(
        ('final_whole_f', 'final_whole_r', 'final_whole_kapa', 'final_whole_qpcr',
         'final_carrier_f', 'final_carrier_r', 'final_carrier_kapa', 'final_carrier_qpcr'),
        'Published Methods, PMC6280763 lines 191 and 199 and Tables S6–S7, final diagnostic assays.')
    g.declare_reviewed_scope(
        ('cage_linker_5', 'cage_linker_5_stock', 'cage_linker_5_ligase',
         'cage_linker_5_cleanup', 'cage_linker_5_cleanup_selection',
         'cage_linker_5_second_cleanup', 'cage_linker_5_second_cleanup_selection',
         'cage_linker_3', 'cage_linker_3_stock', 'cage_linker_3_ligase',
         'cage_linker_3_cleanup', 'cage_linker_3_cleanup_selection'),
        'SLIC-CAGE Methods line 185 and delegated Murata et al. 2014 §§3.15–3.18, '
        'cDNA input, ordered linker ligations and three recoveries. Coverage of the '
        'incoming cDNA boundary does not assert full RT/cap-trapping construction. '
        'The child keeps samples separate and avoids complete centrifugal drying.')
    g.declare_reviewed_scope(
        ('final_qc', 'measure_picogreen', 'picogreen_reagent'),
        'SLIC-CAGE Methods line 199 and Supplemental Fig. S20, '
        'separate carrier assessment and library concentration measurements.')
    g.add_source_item(SourceItem(
        'pending', 'Native carrier, cap, RT and library geometry',
        'Murata et al. 2014 §§3.9–3.14 establish cap-capture workup and the two '
        'successive RNA digestions before linker ligation. The RT primer order and its retained '
        'anchor are known. The selected carrier production, specific RT register, full linker '
        'contact geometry and acquisition primer remain open. The Murata '
        'precursor QC assay and drying instructions are outside the modeled release steps. '
        'Rechecked 2026-12-20: the chapter is not in the local source store, and the Springer PDF route '
        'returned a challenge page. Chapter sections not recorded as read (§§3.2–3.8 and any '
        'sequencing section after §3.23) could not be checked for the carrier, linker and '
        'acquisition-primer questions.'))
    return g
def protocol_graph():return graph_for_cleanup()

PAGE_FILE = 'slic-cage.html'


def render_page():
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import assemble_page
    from seqprimers import read_spec, read_spec_table

    title = 'SLIC-CAGE — yeast library'
    graph = protocol_graph()
    plan = graph.sequencing['loaded_pool']
    states = graph.materials
    route = Workflow(MolecularState('First-strand cDNA paired to RNA',
                                   tuple(states['cage_first_strand'].state.rows())), track_graph=False)
    route.react('Select cap-associated hybrids and release first-strand cDNA',
                states['cage_ligation_recovery_kept'].state.rows(), name='Recovered first-strand cDNA',
                note='Cap tagging and affinity selection favor cDNA that reaches the transcript’s cap. '
                     'Two RNA digestions precede the selected single-strand handoff.')
    route.react('Ligate linkers and copy the second strand', states['cage_duplex'].state.rows(),
                name='INFERRED — linker-bearing library precursor',
                note='Both linkers are added before the second-strand oligo copies the inherited '
                     'linker interval and the first-strand RT anchor.')
    for key, action, note in (
        ('clean1_kept', 'Digest carrier-derived DNA and recover the library',
         'Bead cleanup separates some cut material. The preparation can still contain carrier-derived DNA.'),
        ('pcr_product', 'Amplify the retained production aliquot',
         'The separate whole-library qPCR informs cycle selection. The conditional inherited '
         'reverse-primer contact remains on the representative target library.'),
        ('clean2_kept', 'Digest carrier-derived DNA again after PCR',
         'The second digest and cleanup further select the target library before final QC and pooling.'),
    ):
        output = states[key]
        route.react(action, output.state.rows(), name=output.label, note=note)
    return assemble_page(graph, (
        head(title), f'<main class="wrap"><h1>{title}</h1>',
        '<p><a href="01_slic_cage.html">Research notes</a></p>',
        info('Private schematic of the native yeast library after carrier depletion.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec('Read 1', plan.read_lengths['Read 1'],
                                   'Cap-proximal cDNA for transcription start site mapping', 'include'),),
                        plan.limitation),
        panel(states['clean2_kept'].state.rows(), caption='Regional yeast library interval after the second '
              'carrier depletion. Exact sequencing-primer geometry remains open.'),
        '<h2>Retained molecular route</h2>',
        workflow_panel(route),
        '<details><summary>Full cap trapping, library preparation and carrier depletion</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'loaded_pool')), '</details>',
        '<details><summary>Cycle-selection qPCR</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'whole_assay',
                                                    stop_steps={'diagnostic_allocate'}), reference=True),
        '</details>',
        '<details><summary>Independent carrier-selective qPCR</summary>',
        info('This separate assay estimates residual carrier. The whole-library assay supplies the cycle decision.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'carrier_assay',
                                                    stop_steps={'diagnostic_allocate'}), reference=True),
        '</details>',
        '<details><summary>Final library quality checks</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'final_whole_assay',
                                                    stop_steps={'final_qc'}), reference=True),
        workflow_panel(workflow_from_protocol_graph(graph, 'final_carrier_assay',
                                                    stop_steps={'final_qc'}), reference=True),
        workflow_panel(workflow_from_protocol_graph(graph, 'picogreen_assay',
                                                    stop_steps={'final_qc'}), reference=True),
        '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();cut=SelectedCuts('ACGTACGTACGT',(2,9))
    c('Selected digestion conserves all source bases',''.join(cut.pieces),cut.sequence)
    c('Reference not presented as source genomic prediction',cut.inferred,True)
    c.raises('Duplicate cut coordinates rejected',lambda:SelectedCuts('ACGT',(2,2)))
    c.raises('Terminal cuts cannot create nominal empty fragments',lambda:SelectedCuts('ACGT',(0,)))
    g=protocol_graph()
    c('Biological RNA distinct from independent carrier stock',{i.material for i in g.steps['mix'].inputs},{'target_rna','carrier_rna'})
    ordered = g.materials['cage_rt_primer'].state.strands['RT primer']
    c('RT primer matches the published phosphate, anchor and random hexamer',
      (ordered.mod5, ''.join(seg.top for seg in ordered.segs)), ('P', 'TCTNNNNNN'))
    c('First-strand phosphate remains free until the distal linker joins',
      tuple(g.materials[key].state.strands['selected first-strand cDNA'].mod5
            for key in ('cage_ligation_recovery_kept', 'cage_linker_5_product', 'cage_linker_3_product')),
      ('P', 'P', ''))
    c('Copied RT anchor is complementary to the inherited primer',
      next(segment.top for segment in g.materials['cage_duplex'].state.strands['second strand'].segs
           if segment.name == 'Copied RT anchor'), 'AGA')
    c('Production PCR excludes analytical qPCR DNA',g.steps['pcr'].inputs[0].material,'pcr_input')
    c('Whole and carrier qPCR have separate physical templates',(g.steps['whole_qpcr'].inputs[0].material,g.steps['carrier_qpcr'].inputs[0].material),('whole_input','carrier_input'))
    c('Carrier fragments remain through first heat treatment',g.steps['digest1_heat'].inputs[0].material,'digest1_mixture')
    c('Second digestion consumes the concentrated PCR cleanup eluate',g.steps['digest2'].inputs[0].material,'pcr_concentrated')
    c('Unknown QC outcome remains unassigned',g.steps['optional_size'].kind,S.MAGIC)
    c('Positive QC branch has actual size-selection fractions',graph_for_cleanup(True).steps['optional_size'].kind,S.CLEANUP)
    c('Negative QC branch does not invent size selection','optional_size' in graph_for_cleanup(False).steps,False)
    c('Unassembled predecessor geometry prevents promotion',bool(g.publication_problems()),True)
    src=Source(sources_root()/'slic-cage__10.1101+gr.235937.118'/'gr.235937.118_supp_supp_gr.235937.118_Supplemental_Material.pdf.txt','PublishedTableS6p8original rendered;sameprimersusedforproductionPCR')
    if have(c,src,label='Published primer inventory'):
        t=src.path.read_text();c('Whole three source primer bodies transcribed',all(x in t for x in (FWD,REV,CARRIER_F)),True)
        c('Both source rare-cutter motifs retained',all(x in t for x in SITES),True)
    c.report()
if __name__=='__main__':selftest()
