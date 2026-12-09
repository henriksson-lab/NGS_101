"""Source-owned AlkAniline cleavage selection; historical kit geometry stays explicit."""
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, revcomp
import illumina as il
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)
from protocol_model import molecule, role

TITLE = 'AlkAniline-Seq — positive selection of modification-derived RNA cleavage'
NOTES = '01_alkaniline_seq.html'
METHOD_SOURCE = "https://doi.org/10.1016/bs.mie.2021.06.001"
KIT_SOURCE = "https://s3.amazonaws.com/pr-journal/77pfw26.pdf"
SUPPLEMENT = "https://www.lafontainelab.com/wp-content/uploads/Marchand2018Supplemental.pdf"
RUN_AUTHORITY = "Marchand et al. (2018), Supporting Information, p. 2, lines 35–53"
KIT_AUTHORITY = "Marchand et al. 2021 §5.4; NEB E7300S/L vendor manual v5.0 (May 2018), pp. 18–20"
SOURCE = (
    '<a href="https://doi.org/10.1002/anie.201810946">Marchand et al. (2018)</a>, Figure 1. '
    f'<a href="{SUPPLEMENT}">Published Supporting Information</a>, p. 2. '
    f'<a href="{METHOD_SOURCE}">Marchand et al. (2021)</a>, §5.4. '
    f'<a href="{KIT_SOURCE}">NEB E7300 v5.0 (May 2018)</a>, pp. 18–20.'
)
SUMMARY = 'Alkaline treatment creates abasic sites at susceptible RNA modifications; background dephosphorylation precedes aniline cleavage, whose new 5′ phosphates select RNA beginning at N+1 for library conversion.'
CAVEAT = (
    "Figure 1 of the 2018 article establishes selective 5′ attachment at N+1. "
    "The authors’ detailed 2021 protocol and a 2018 NEB kit manual support the inferred "
    "3′ adapter and RT-primer body and the order of the library steps. The original "
    "Supporting Information specifies NEB E7330S or an Illumina equivalent. The kit branch "
    "for the depicted RNA sample, its actual 5′ adapter, and its PCR primers remain open."
)
RNA = role("RNA starting at N+1")
BACKGROUND = role("RNA without a newly exposed 5′ phosphate")
ADAPTER_5 = role("Historical 5′ RNA adapter; body open")
ADAPTER_3 = Segment("NEBNext 3′ SR adapter", "AGATCGGAAGAGCACACGTCT", inferred=True)
RT_PRIMER = Segment("NEBNext SR RT primer", revcomp(ADAPTER_3.top), inferred=True)
FINAL_LIBRARY = Construct([
    role("Historical Illumina left library end"),
    role("cDNA beginning at N+1"),
    ADAPTER_3,
    role("Historical index and outer PCR end"),
], name="AlkAniline source-qualified library endpoint")
FINAL_CAPTION = 'The informative read 5′ coordinate is one nucleotide downstream of the susceptible position.'
SEQ_PRIMERS = ()
READ_LENGTHS = {'Read 1': 50}
SEQUENCING_INTRO = (
    'Read 1 starts at N+1, the first nucleotide of the selected downstream RNA fragment. '
    'The study maps reads end to end and counts those 5′ starts as evidence of cleavage at N.'
)
SEQUENCING_ENDING = SEQUENCING_INTRO
SEQUENCING_UNAVAILABLE = (
    'The Supporting Information reports single-end 50-base reads on HiSeq 1000 or MiSeq. '
    'The instrument for the illustrated sample, loaded primer and index read remain unassigned.'
)

def _rna(label, parts, *, mod5='', mod3=''):
    scene = Scene()
    scene.strand('RNA', list(parts), label=label, mod5=mod5, mod3=mod3)
    return scene

def three_prime_geometry(*templates):
    ends = _rna("Cleavage-product RNA", [RNA], mod3="OH")
    ends.strand("adapter", [ADAPTER_3], label="Inferred NEBNext 3′ adapter", mod5="rApp", mod3="NH2")
    ends.ligation_end("RNA", RNA.name, kind="single-strand", polarity="3-prime", owner="substrate")
    ends.ligation_end("adapter", ADAPTER_3.name, kind="single-strand", polarity="5-prime", owner="adapter")
    return AdapterLigationGeometry.known(
        "single-strand", *templates, ends, statement="The kit adapter 5′ adenylate supports ligation to RNA 3′ hydroxyl. "
                                        "A new RNA 5′ phosphate is unnecessary at this stage.",
    )


def selective_five_prime_geometry(*templates):
    ends = _rna("Cleavage product at N+1 bearing the 3′ adapter", [RNA, ADAPTER_3],
                mod5="P", mod3="NH2")
    ends.strand("5′ adapter", [ADAPTER_5], mod3="OH",
                label="Ligating terminus of the historical 5′ adapter")
    ends.ligation_end("RNA", RNA.name, kind="single-strand", polarity="5-prime",
                      owner="substrate", text="New 5′ phosphate")
    ends.ligation_end("5′ adapter", ADAPTER_5.name, kind="single-strand",
                      owner="adapter", polarity="3-prime", text="Adapter 3′ hydroxyl")
    return AdapterLigationGeometry.known(
        "single-strand", *templates, ends,
        statement="Figure 1a identifies selective attachment at the RNA N+1 5′ phosphate. "
                  "The accepting adapter hydroxyl follows from that bond.",
    )


def adapter_state(*, primed=False, five_prime=False):
    parts = [ADAPTER_5, RNA, ADAPTER_3] if five_prime else [RNA, ADAPTER_3]
    scene = _rna("Cleavage-selected RNA" if five_prime else "Cleavage-product RNA",
                 parts, mod5="" if five_prime else "P", mod3="NH2")
    scene.junction("RNA", RNA.name, ADAPTER_3.name, "3′ adapter ligation")
    if five_prime:
        scene.junction("RNA", ADAPTER_5.name, RNA.name, "5′ adapter ligation")
    if primed:
        scene.anneal("retained primer", [RT_PRIMER], to="RNA",
                     pair=(RT_PRIMER.name, ADAPTER_3.name))
    scene.strand("free adapter", [ADAPTER_3], label="Excess 3′ adapter", mod5="rApp", mod3="NH2")
    if primed:
        scene.anneal("blocking primer", [RT_PRIMER], to="free adapter",
                     pair=(RT_PRIMER.name, ADAPTER_3.name))
    if not five_prime:
        scene.strand("background", [BACKGROUND, ADAPTER_3],
                     label="Potential 3′-adapted RNA still lacking 5′ phosphate", mod5="OH", mod3="NH2")
    return scene


def oligos():
    return (
        "Inferred NEBNext 3′ SR adapter — 5′-rApp" + ADAPTER_3.top + "-NH2-3′",
        "Inferred NEBNext SR RT primer — 5′-" + RT_PRIMER.top + "-3′",
    )


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    start = g.input('input', 'total or enriched RNA', MaterialKind.BIOLOGICAL,
        state=_rna('input RNA', [role('RNA containing labile modified positions')]), primary=True)
    alkali = g.input('alkaline_condition', 'bicarbonate pH 9.2 at 96 °C (Figure 1a)', MaterialKind.CONDITION)
    fragmented = g.product('alkali_rna', 'fragmented RNA with abasic intermediates', MaterialKind.MOLECULAR,
        state=_rna('alkali-treated RNA', [role('RNA fragments containing abasic positions')]))
    g.react('hydrolyse', 'Partially hydrolyse RNA and generate modification-derived abasic sites', StepKind.CHEMICAL_CONVERSION,
        ((start, InputRole.TEMPLATE), (alkali, InputRole.CONDITION)), (fragmented,))
    phosphatase = g.input('phosphatase', 'alkaline phosphatase (Figure 1a; exact historical preparation unassigned)', MaterialKind.CATALYST)
    reset = g.product('dephosphorylated', 'RNA fragments reset to 5′-OH/3′-OH ends', MaterialKind.MOLECULAR,
        state=_rna('background-dephosphorylated RNA', [role('RNA with abasic positions')], mod5='OH', mod3='OH'))
    g.react('dephosphorylate', 'Remove pre-existing 5′ and 3′ phosphates', StepKind.DEPHOSPHORYLATION,
        ((fragmented, InputRole.TEMPLATE), (phosphatase, InputRole.CATALYST)), (reset,))
    aniline = g.input('aniline_condition', 'aniline abasic-site cleavage condition', MaterialKind.CONDITION)
    downstream = g.product('cleaved', 'downstream cleavage fragments with new 5′ phosphate at N+1', MaterialKind.MOLECULAR,
        state=_rna('ligation-competent downstream RNA', [role('RNA starting at originalN+1')], mod5='P', mod3='OH'))
    other = g.product('other_cleavage_products', 'upstream cleavage products and fragments lacking a new 5′ phosphate', MaterialKind.MOLECULAR,
        state=_rna('other RNA outcomes', [role('upstream or uncleaved RNA; separate molecules')], mod5='OH'))
    g.react('aniline', 'Cleave abasic sites and expose the N+1 fragment 5′ phosphate', StepKind.CHEMICAL_CONVERSION,
        ((reset, InputRole.TEMPLATE), (aniline, InputRole.CONDITION)), (downstream, other))
    adapter3 = g.input("adapter3", "Inferred NEBNext 3′ SR adapter, 5′ rApp and 3′ amine",
                       MaterialKind.ADAPTER, inferred=True, source=KIT_AUTHORITY)
    ligase3 = g.input("ligase3", "NEBNext 3′ ligation enzyme mix", MaterialKind.CATALYST)
    ligated3 = g.product("ligated3", "3′-adapted RNA and co-present adapter material",
                         MaterialKind.MOLECULAR, state=adapter_state())
    g.react("ligate3", "INFERRED — attach the 3′ adapter before selective 5′ ligation",
            StepKind.LIGATION, ((downstream, InputRole.TEMPLATE), (other, InputRole.TEMPLATE),
                                (adapter3, InputRole.STRUCTURAL), (ligase3, InputRole.CATALYST)),
            (ligated3,), geometry=three_prime_geometry(downstream.state, other.state), source=KIT_AUTHORITY)
    rt_primer = g.input("rt_primer", "Inferred NEBNext SR RT primer", MaterialKind.OLIGO,
                        state=Construct([RT_PRIMER]), inferred=True, source=KIT_AUTHORITY)
    primed = g.product("primed", "Primer-bound 3′-adapted RNA and blocked excess adapter",
                       MaterialKind.MOLECULAR, state=adapter_state(primed=True))
    g.react("prime", "INFERRED — anneal RT primer and block excess 3′ adapter", StepKind.HYBRIDIZATION,
            ((ligated3, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL)), (primed,),
            source=KIT_AUTHORITY)
    adapter5 = g.input("adapter5", "Historical 5′ RNA adapter, ordered sequence open", MaterialKind.ADAPTER)
    ligase5 = g.input("ligase5", "NEBNext 5′ ligation enzyme mix", MaterialKind.CATALYST)
    ligated = g.product("selected_rna", "Primer-bound RNA carrying both adapters", MaterialKind.MOLECULAR,
                        state=adapter_state(primed=True, five_prime=True))
    other_ligation = g.product("other_ligation", "Background RNA without selective 5′ attachment",
                               MaterialKind.MOLECULAR)
    g.react("ligate", "Select the N+1 5′ phosphate by ligating the 5′ adapter", StepKind.LIGATION,
            ((primed, InputRole.TEMPLATE), (adapter5, InputRole.STRUCTURAL), (ligase5, InputRole.CATALYST)),
            (ligated, other_ligation), geometry=selective_five_prime_geometry(primed.state))
    g.mark_terminal(Terminal(other_ligation.id, Disposition.UNRESOLVED,
                             "Background molecules can remain in the tube. Failure to acquire the 5′ adapter "
                             "does not establish physical removal."))
    rt = g.input("rt_enzyme", "NEBNext kit reverse transcriptase, exact 2018 formulation open",
                 MaterialKind.CATALYST)
    cdna = g.product("cdna", "Cleavage-selected first-strand cDNA", MaterialKind.MOLECULAR,
                     state=molecule("cDNA strand entering amplification", (
                         RT_PRIMER, role("Cleavage-selected cDNA"), role("Copy of 5′ RNA adapter"))))
    g.react("rt", "INFERRED — extend the retained adapter-bound RT primer",
            StepKind.REVERSE_TRANSCRIPTION,
            ((ligated, InputRole.TEMPLATE), (ligated, InputRole.SELF_PRIMER), (rt, InputRole.CATALYST)),
            (cdna,), source=KIT_AUTHORITY)
    template = Construct((
        RT_PRIMER,
        role("Cleavage-selected cDNA"),
        Segment("Copy of reference NEBNext 5′ SR adapter",
                revcomp(il.TRUSEQ_SMALL_RNA_RA5), inferred=True),
    ), name="cDNA from the NEB E7300 v5.0 reference 5′ adapter")
    anneal = il.TRUSEQ_SMALL_RNA_RA5[:21]
    sr_primer = Construct((Segment("NEBNext SR primer P5 arm", il.P5, inferred=True),
                           Segment("NEBNext SR primer 3′ end", anneal, inferred=True,
                                   note="Terminal phosphorothioate bond in vendor order")))
    copy = PrimerExtension(template, sr_primer, len(anneal),
                           "The SR primer printed in the NEB v5.0 reference can copy through the RNA-derived interval "
                           "if the study used the reference 5′ adapter and reverse transcription "
                           "copied that adapter interval.")
    g.annotate(DetailView(cdna.id, "INFERRED — SR primer contact for the kit reference",
                          copy.statement, state=copy))
    forward = g.input('library_forward', 'historical library forward primer; identity unassigned', MaterialKind.OLIGO)
    reverse = g.input('library_reverse', 'historical library opposite-end primer; identity unassigned', MaterialKind.OLIGO)
    pcr_source = KIT_AUTHORITY + ", §5.1 amplification setup (kit reference)"
    mix = g.input('library_pcr_mix', 'Reference LongAmp Taq 2× Master Mix',
                  MaterialKind.MOLECULAR, inferred=True, source=pcr_source)
    pol = g.product('library_polymerase', 'Polymerase role in the reference master mix',
                    MaterialKind.CATALYST, inferred=True)
    components = g.product('library_mix_components', 'Other components of the reference master mix',
                           MaterialKind.MOLECULAR, inferred=True)
    g.react('library_mix_inventory', 'INFERRED — identify PCR master-mix contributions',
            StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (pol, components),
            changes_molecule=False, source=pcr_source)
    water = g.input('library_pcr_water', 'Water added separately in the kit reference',
                    MaterialKind.CONDITION, inferred=True, source=pcr_source)
    library = g.product('library', 'AlkAniline dsDNA library', MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    g.react('library_pcr', 'Amplify cleavage-selected cDNA into the source dsDNA library', StepKind.PCR,
        ((cdna, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL), (pol, InputRole.CATALYST),
         (components, InputRole.STRUCTURAL), (water, InputRole.CONDITION)),
        (library,), geometry=PCRGeometry.unavailable(cdna.state, reason=
            'The shown precursor includes the RT-primer region. Actual 2018 PCR primer sequences and first-copy pairing remain open.'))
    g.declare_reviewed_scope((mix.id, 'library_mix_inventory', water.id), pcr_source)
    instrument = g.input('instrument', 'Illumina HiSeq 1000 or MiSeq',
                         MaterialKind.CONDITION, source=RUN_AUTHORITY)
    loaded = g.product('loaded_library', 'Derived DNA library submitted for sequencing',
                       MaterialKind.LIBRARY, state=library.state)
    g.react('load_library', 'Submit the recovered library to single-end sequencing',
            StepKind.GENERIC, ((library, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
            (loaded,), changes_molecule=False, source=RUN_AUTHORITY)
    g.declare_reviewed_scope((instrument.id, 'load_library', loaded.id), RUN_AUTHORITY)
    g.sequence(loaded, SequencingPlan(library=loaded.state, acquired_roles=('Read 1',),
        read_lengths=READ_LENGTHS, read_uses={'Read 1': 'Count mapped fragment starts'},
        limitation=SEQUENCING_UNAVAILABLE))
    g.declare_reviewed_scope(('input','alkaline_condition','hydrolyse','phosphatase','dephosphorylate',
        'aniline_condition','aniline','adapter5','adapter3','ligase3','ligate3','ligated3','rt_primer','prime','primed','ligase5','ligate','rt_enzyme','rt',
        'library_forward','library_reverse','library_polymerase','library_pcr','library'), SOURCE)
    return g.require_publishable()
