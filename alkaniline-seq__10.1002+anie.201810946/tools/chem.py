"""Source-owned AlkAniline cleavage selection; historical kit geometry stays explicit."""
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
import illumina as il
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)
from protocol_model import role
import seqprimers as sp

TITLE = 'AlkAniline-Seq — positive selection of modification-derived RNA cleavage'
NOTES = '01_alkaniline_seq.html'
METHOD_SOURCE = "https://doi.org/10.1016/bs.mie.2021.06.001"
KIT_SOURCE = "https://s3.amazonaws.com/pr-journal/77pfw26.pdf"
SUPPLEMENT = "https://www.lafontainelab.com/wp-content/uploads/Marchand2018Supplemental.pdf"
RUN_AUTHORITY = "Marchand et al. (2018), Supporting Information, p. 2, lines 35–53"
KIT_AUTHORITY = "NEB E7300S/L vendor manual v5.0 (May 2018), pp. 6–9, 18–20; Marchand et al. 2021 §5.4"
SOURCE = (
    '<a href="https://doi.org/10.1002/anie.201810946">Marchand et al. (2018)</a>, Figure 1. '
    f'<a href="{SUPPLEMENT}">Published Supporting Information</a>, p. 2. '
    f'<a href="{METHOD_SOURCE}">Marchand et al. (2021)</a>, §5.4. '
    f'<a href="{KIT_SOURCE}">NEB E7300 v5.0 (May 2018)</a>, pp. 6–9, 18–20.'
)
CAVEAT = (
    "The published Supporting Information names E7330S or an Illumina equivalent. "
    "The diagram represents the inferred NEBNext branch, using the contemporaneous E7300 companion "
    "kit's oligo table and the authors' later NEBNext workflow. "
    "The Supporting Information (p. 2) does not report which kit each sample used, which of the "
    "48 NEBNext i7 index primers it carried, or the sequencing primer loaded on the instrument."
)
RNA = role("RNA starting at N+1")
CDNA = role("cDNA beginning at N+1")
BACKGROUND = role("RNA without a newly exposed 5′ phosphate")
ADAPTER_5_DNA = "GTTCAGAGTTCTACAGTCCGACGATC"
ADAPTER_5 = Segment("NEBNext 5′ SR RNA adapter", ADAPTER_5_DNA.replace("T", "U"), inferred=True)
ADAPTER_3 = Segment("NEBNext 3′ SR adapter", "AGATCGGAAGAGCACACGTCT", inferred=True)
RT_PRIMER = Segment("NEBNext SR RT primer", "AGACGTGTGCTCTTCCGATCT", inferred=True)
FORWARD_FOOTPRINT = ADAPTER_5_DNA[:21]
SAMPLE_INDEX = Segment("i7 sample index", "N" * 6, "cbc", inferred=True, placeholder=True,
                       feature=feature("alkaniline.nebnext.sample_index", "sample_index", "fixed"))
SR_PRIMER = Construct((
    Segment("P5", il.P5, "p5", inferred=True),
    Segment("SR primer footprint", FORWARD_FOOTPRINT, inferred=True,
            note="The terminal internucleotide bond is phosphorothioate."),
), name="NEBNext SR PCR primer")
INDEX_PRIMER = Construct((
    Segment("P7", il.P7, "p7", inferred=True),
    SAMPLE_INDEX,
    Segment("Index PCR primer arm", il.TRUSEQ_READ2, "r2", inferred=True,
            note="The terminal internucleotide bond is phosphorothioate."),
), name="NEBNext index PCR primer family")
READ_PRIMER = sp.custom("Read 1", "Inferred insert-adjacent 5′ SR contact", ADAPTER_5_DNA,
                        KIT_AUTHORITY, "Neither the study nor the NEB E7300 manual prints the loaded Read 1 "
                        "sequencing primer; the contact shown is the 5′ SR adapter copy it must anneal to.")
READ_LENGTHS = {"Read 1": 50}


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
                label="Inferred NEBNext 5′ SR RNA adapter")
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
        "Inferred NEBNext 5′ SR adapter — 5′-" + "".join("r" + base for base in ADAPTER_5.top) + "-3′",
        "Inferred NEBNext SR RT primer — 5′-" + RT_PRIMER.top + "-3′",
        "Inferred NEBNext SR PCR primer — 5′-" + SR_PRIMER.top()[:-1] + "*" + SR_PRIMER.top()[-1] + "-3′",
        "Inferred NEBNext index PCR primer family — 5′-" + INDEX_PRIMER.top()[:-1] + "*" + INDEX_PRIMER.top()[-1] + "-3′",
        "Each * marks a phosphorothioate bond. NNNNNN represents one fixed i7 member per sample.",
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
    phosphatase = g.input('phosphatase', 'NEB Antarctic Phosphatase', MaterialKind.CATALYST,
                          source="Published Supporting Information, p. 2, extensive dephosphorylation")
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
                       MaterialKind.ADAPTER, inferred=True, source=KIT_AUTHORITY,
                       state=_rna("NEBNext 3′ SR adapter", [ADAPTER_3], mod5="rApp", mod3="NH2"))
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
    adapter5 = g.input("adapter5", "Inferred NEBNext 5′ SR RNA adapter", MaterialKind.ADAPTER,
                       state=_rna("NEBNext 5′ SR RNA adapter", [ADAPTER_5], mod3="OH"),
                       source=KIT_AUTHORITY, inferred=True)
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
    rt = g.input("rt_enzyme", "NEBNext kit ProtoScript II reverse transcriptase",
                 MaterialKind.CATALYST)
    adapted_rna = ligated.state.strands["RNA"]
    first_strand = Construct((
        ligated.state.strands["retained primer"].segs[0],
        CDNA,
        Segment("Copy of 5′ SR RNA adapter", revcomp(adapted_rna.segs[0].top), inferred=True),
    ), name="Inferred cleavage-selected first-strand cDNA")
    cdna_state = Scene()
    cdna_state.strand("first strand", list(first_strand), label=first_strand.name)
    cdna_state.strand("adapted RNA", adapted_rna.segs, mod3=adapted_rna.mod3,
                      label="RNA template in the same RT mixture")
    cdna = g.product("cdna", "Cleavage-selected first-strand cDNA", MaterialKind.MOLECULAR,
                     state=cdna_state, inferred=True)
    g.react("rt", "INFERRED — extend the retained adapter-bound RT primer",
            StepKind.REVERSE_TRANSCRIPTION,
            ((ligated, InputRole.TEMPLATE), (ligated, InputRole.SELF_PRIMER), (rt, InputRole.CATALYST)),
            (cdna,), source=KIT_AUTHORITY)
    forward = g.input("library_forward", "Inferred NEBNext SR PCR primer", MaterialKind.OLIGO,
                      state=SR_PRIMER, inferred=True, source=KIT_AUTHORITY)
    reverse = g.input("library_reverse", "Inferred NEBNext index PCR primer family", MaterialKind.OLIGO,
                      state=INDEX_PRIMER, inferred=True, source=KIT_AUTHORITY)
    pcr_source = KIT_AUTHORITY + ", section 5.1 amplification setup (kit branch)"
    forward_copy = PrimerExtension(
        first_strand, SR_PRIMER, len(FORWARD_FOOTPRINT),
        "The SR primer supplies P5 and copies the remainder of the 5′ adapter, the selected "
        "RNA-derived interval, and the SR RT-primer interval.",
    )
    indexed_copy = PrimerExtension(
        forward_copy.product("SR-primer daughter"), INDEX_PRIMER, len(RT_PRIMER.top),
        "The index primer binds the copied RT-primer interval and supplies the i7 index and P7.",
    )
    final_library = Construct((
        SR_PRIMER.segments[0],
        Segment("5′ SR adapter copy", ADAPTER_5_DNA, "r1", inferred=True),
        CDNA,
        ADAPTER_3,
        Segment("Index primer extension", revcomp(il.TRUSEQ_READ2[:-len(RT_PRIMER.top)]),
                "r2", inferred=True),
        SAMPLE_INDEX,
        Segment("P7 copy", revcomp(il.P7), "p7", inferred=True),
    ), name="Inferred AlkAniline-seq NEBNext library")
    indexed_daughter = indexed_copy.product("Index-primer daughter")
    if Construct(complement_segments(indexed_daughter.segments)).top().upper() != final_library.top().upper():
        raise ValueError("The indexed copy must reproduce the selected library")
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
    library_state = Scene.duplex(final_library.segments, label=final_library.name,
                                 unpaired=(CDNA.name + "'",))
    library = g.product('library', 'AlkAniline dsDNA library', MaterialKind.LIBRARY,
                        state=library_state, inferred=True)
    g.react('library_pcr', 'Amplify cleavage-selected cDNA into the source dsDNA library', StepKind.PCR,
        ((cdna, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL), (pol, InputRole.CATALYST),
         (components, InputRole.STRUCTURAL), (water, InputRole.CONDITION)),
        (library,), geometry=StrandPCRGeometry(
            cdna.state, (PCRStrandContact("first strand", "library_forward", SR_PRIMER,
                                        len(FORWARD_FOOTPRINT)),),
            "The SR primer binds first-strand cDNA. Its daughter provides the indexing-primer contact."),
        source=pcr_source)
    g.annotate(DetailView("library_pcr", "SR primer contact on first-strand cDNA",
                          forward_copy.statement, state=forward_copy))
    g.annotate(DetailView("library_pcr", "Index primer contact on the SR-primer daughter",
                          indexed_copy.statement, state=indexed_copy))
    g.declare_reviewed_scope((mix.id, 'library_mix_inventory', water.id), pcr_source)
    peers = g.input("peer_libraries", "Other libraries in the reported multiplexed pool",
                    MaterialKind.LIBRARY, source=RUN_AUTHORITY)
    pool = g.product("multiplexed_library", "Multiplexed pool carrying the selected library",
                     MaterialKind.LIBRARY, state=library_state, inferred=True)
    g.react("pool_libraries", "Pool the indexed libraries for multiplexed sequencing", StepKind.POOL,
            ((library, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)), (pool,),
            changes_molecule=False, source=RUN_AUTHORITY)
    instrument = g.input('instrument', 'Illumina HiSeq 1000 or MiSeq',
                         MaterialKind.CONDITION, source=RUN_AUTHORITY)
    loaded = g.product('loaded_library', 'Derived DNA library submitted for sequencing',
                       MaterialKind.LIBRARY, state=pool.state)
    g.react('load_library', 'Submit the recovered library to single-end sequencing',
            StepKind.GENERIC, ((pool, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
            (loaded,), changes_molecule=False, source=RUN_AUTHORITY)
    g.declare_reviewed_scope((peers.id, "pool_libraries", pool.id, instrument.id, 'load_library', loaded.id),
                             RUN_AUTHORITY)
    g.sequence(loaded, SequencingPlan(
        library=final_library, primers=(READ_PRIMER,), acquired_roles=("Read 1",),
        read_lengths=READ_LENGTHS, read_uses={"Read 1": "include"},
        limitation="The study reports 50-base single-end sequencing on HiSeq 1000 or MiSeq. "
                   "The sequence diagram shows the named NEBNext branch. The study does not report "
                   "which instrument or i7 index primer each sample used, the loaded Read 1 primer "
                   "or whether an index read was acquired."))
    g.declare_reviewed_scope(('input','alkaline_condition','hydrolyse','phosphatase','dephosphorylate',
        'aniline_condition','aniline','adapter5','adapter3','ligase3','ligate3','ligated3','rt_primer','prime','primed','ligase5','ligate','rt_enzyme','rt',
        'library_forward','library_reverse','library_polymerase','library_pcr','library'), SOURCE)
    return g.require_publishable()
