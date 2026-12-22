"""Two-level sci-Plex pilot from the published Supplementary Materials and oligo orders."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment, complement_segments, feature, oligo, revcomp
import illumina as il
import nextera as nx
from pcr import PCRStrandContact, StrandPCRGeometry
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import role
import seqprimers as sp
from tagmentation import loaded_tn5_adapter

TITLE = "sci-Plex — nuclear hashing before combinatorial RNA indexing"
NOTES = "01_sci-plex.html"
METHODS = "Srivatsan et al. Science 2020, Supplementary Materials pp. 4–5, Preparation of sci-RNA-seq2 libraries"
PRIMER_SOURCE = METHODS + "; cited Cao et al. 2017 supplementary methods pp. 37–39, two-level indexing"
HASH_SOURCE = "Srivatsan Supplementary Materials p. 4 and Fig. S1B; authors’ IDT hash order plate 1, well A1"
HASH_HANDLE = "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG"
HASH_BARCODE = "TTCTCGCATG"
RT_HANDLE = "ACGACGCTCTTCCGATCT"

HASH_FEATURE = feature("sciplex_hash", "sample_index", "whitelist",
                       whitelist="author IDT hash oligo plates 1–12")
CELL_FEATURE = feature("sciplex_cell", "cell_barcode", "combinatorial", group="cell",
                       part="RT well index")
UMI_FEATURE = feature("sciplex_umi", "umi", "random")
I5_FEATURE = feature("sciplex_i5", "sample_index", "unknown", note="i5 component of the second-well PCR index pair")
I7_FEATURE = feature("sciplex_i7", "sample_index", "unknown", note="i7 component of the second-well PCR index pair")

S7 = Segment("S7 PCR footprint", nx.S7, "r2", inferred=True)
ME = Segment("Mosaic end", nx.ME, "r2", inferred=True)
RT_SITE = Segment("RT handle", RT_HANDLE, "r1", inferred=True)
P5 = Construct([
    Segment("P5", il.P5, "p5", inferred=True),
    Segment("i5", "N" * 10, "cbc", placeholder=True, inferred=True, feature=I5_FEATURE),
    Segment("Read 1 upstream arm", il.TRUSEQ_READ1.removesuffix(RT_HANDLE), "r1", inferred=True),
    RT_SITE,
], name="P5 primer family")
P7 = Construct([
    Segment("P7", il.P7, "p7", inferred=True),
    Segment("i7", "N" * 10, "cbc", placeholder=True, inferred=True, feature=I7_FEATURE),
    S7,
], name="P7 primer family")
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.NEXTERA["I1"], sp.TRUSEQ["I2"], sp.NEXTERA["R2"])
READ_LENGTHS = dict(zip(sp.ROLES, (18, 10, 10, 52), strict=True))
READ_USES = dict(zip(sp.ROLES, ("extract", "demultiplex", "demultiplex", "extract_then_include"), strict=True))


def hash_oligo():
    return [
        Segment("Nextera Read 2 handle", HASH_HANDLE, "r2"),
        Segment("10-base hash", HASH_BARCODE, "cbc", feature=HASH_FEATURE),
        Segment("B as printed in IDT form", "B", placeholder=True),
        Segment("poly(A)32", "A" * 32),
    ]


def rt_parts(*, on_hash=False):
    return [
        RT_SITE,
        Segment("UMI", "N" * 8, "umi", placeholder=True, inferred=True, feature=UMI_FEATURE),
        Segment("RT well barcode", "N" * 10, "cbc", placeholder=True, inferred=True, feature=CELL_FEATURE),
        Segment("dT30", "T" * 30, inferred=True),
        Segment("V anchor", "V", placeholder=True, inferred=True),
        Segment("N anchor", revcomp(HASH_BARCODE[-1]) if on_hash else "N",
                placeholder=not on_hash, inferred=True, feature=HASH_FEATURE if on_hash else None),
    ]


def hash_capture_scene():
    handle, barcode, anchor, tail = hash_oligo()
    scene = Scene()
    scene.strand("hash", [handle, Segment("First nine hash bases", barcode.top[:-1], "cbc"),
                          Segment("Last hash base", barcode.top[-1], "cbc"), anchor, tail],
                 label="Ordered sciPlex_0")
    scene.anneal("RT primer", rt_parts(on_hash=True), to="hash",
                 pair=("N anchor", "Last hash base"), label="Indexed RT primer")
    scene.arrow("RT primer", "Copy toward the hash 5′ end")
    return scene


def copy_parts(kind):
    if kind == "hash":
        return [
            *rt_parts(on_hash=True),
            Segment("Remaining nine copied hash bases", revcomp(HASH_BARCODE[:-1]), "cbc",
                    inferred=True, feature=HASH_FEATURE),
            *complement_segments([S7, ME]),
        ]
    return [*rt_parts(), role("Endogenous transcript cDNA")]


def distal_gap():
    return Segment("Nine-base distal transcript tract", "N" * nx.TAGMENTATION_GAP,
                   placeholder=True, inferred=True)


def final_library(kind):
    parts = copy_parts(kind)
    if kind == "transcript":
        parts.extend([distal_gap(), *complement_segments([S7, ME])])
    return Construct([*P5, *parts[1:], *complement_segments(list(P7)[:-1])],
                     name=f"Inferred indexed {kind} library")


FINAL_LIBRARY = final_library("hash")


def duplex(scene, key, parts, label):
    bottom = complement_segments(parts)
    scene.strand(key, parts, label=label)
    scene.anneal(key + " complement", bottom, to=key,
                 pair=(parts[0].name + "'", parts[0].name),
                 unpaired=tuple(part.name for part in bottom if part.is_role_token()))


def selected_populations(stage):
    scene = Scene()
    for kind in ("transcript", "hash"):
        parts = copy_parts(kind)
        if stage == "first":
            scene.strand(kind, parts, label=f"First {kind} copy")
        elif stage == "indexed":
            duplex(scene, kind, list(final_library(kind)), f"Indexed {kind} duplex")
        elif kind == "hash" or stage == "duplex":
            duplex(scene, kind, parts, f"{kind.capitalize()} duplex")
        elif stage == "filled":
            duplex(scene, kind, [*parts, distal_gap(), *complement_segments([S7, ME])],
                   "Transcript with filled S7 end")
        else:
            opposite = complement_segments([*parts, distal_gap()])
            scene.strand(kind, parts, label="RT end to recessed transcript 3′ end")
            scene.anneal("transcript complement", [S7, ME, *opposite], to=kind,
                         pair=(opposite[-1].name, parts[0].name),
                         unpaired=(parts[-1].name + "'",), label="Transferred S7 on transcript complement")
            scene.anneal("short ME strand", [Segment("Non-transferred ME complement", nx.ME_RC,
                                                     "r2", inferred=True)],
                         to="transcript complement", pair=("Non-transferred ME complement", ME.name),
                         above=True)
            scene.stack(kind, "short ME strand", "transcript complement")
            scene.same_line(kind, "short ME strand", inner_ends=False)
            scene.footer("Nine-base gap at the recessed transcript end", "transcript complement",
                         distal_gap().name + "'")
    return scene


def oligos():
    yield oligo("Representative sciPlex_0 nuclear hash", hash_oligo())
    yield oligo("Cited indexed RT primer family", rt_parts())
    yield oligo("Cited P5 PCR family", P5)
    yield oligo("Cited P7 PCR family", P7)


def protocol_graph():
    graph = ProtocolGraph("sci-Plex", authority=METHODS)

    def stock(key, label, kind, state=None, *, source=METHODS, inferred=False):
        return graph.input(key, label, kind, state=state, source=source, inferred=inferred)

    def product(key, label, state, kind=MaterialKind.MOLECULAR):
        return graph.product(key, label, kind, state=state)

    def recover(key, label, material, condition):
        retained = product(key, label, material.state, material.kind)
        removed = graph.product(key + "_waste", "Removed fraction", MaterialKind.WASTE)
        graph.react(key + "_recovery", label, StepKind.CLEANUP,
                    ((material, InputRole.TEMPLATE), (condition, InputRole.SELECTION)),
                    (retained, removed), source=METHODS, changes_molecule=False)
        graph.discard(removed, "The removed fraction does not enter the retained route.")
        return retained

    nuclei = graph.input("nuclei", "One representative mammalian culture well from the species-mixing pilot",
                         MaterialKind.BIOLOGICAL, primary=True)
    hash_input = stock("hash_oligo", "Well-specific ssDNA hash, representative sciPlex_0",
                       MaterialKind.OLIGO, tuple(hash_oligo()), source=HASH_SOURCE)
    fixation = stock("paraformaldehyde", "Lysis buffer and paraformaldehyde fixation",
                     MaterialKind.CONDITION, source=HASH_SOURCE)
    native = Scene()
    native.strand("hash", hash_oligo(), label="Polyadenylated hash associated with fixed nuclei")
    native.strand("transcripts", [role("Endogenous polyadenylated RNA")], label="Separate RNA templates")
    hashed = product("hashed_nuclei", "Hash-labelled fixed nuclei", native, MaterialKind.BIOLOGICAL)
    graph.react("hash_lysis_fixation", "Release nuclei in the presence of the well hash, then fix them",
                StepKind.BINDING, ((nuclei, InputRole.TEMPLATE), (hash_input, InputRole.STRUCTURAL),
                                   (fixation, InputRole.CONDITION)), (hashed,), source=HASH_SOURCE)
    peer = stock("other_fixed_wells", "Separately labelled pilot nuclei", MaterialKind.BIOLOGICAL)
    pooled = product("pooled_nuclei", "Pooled fixed nuclei", native, MaterialKind.BIOLOGICAL)
    graph.react("pool_fixed_nuclei", "Pool the separately labelled wells", StepKind.POOL,
                ((hashed, InputRole.TEMPLATE), (peer, InputRole.TEMPLATE)), (pooled,),
                source=HASH_SOURCE, changes_molecule=False)
    pellet_conditions = stock("pellet_conditions", "Pellet the nuclei and resuspend before freezing",
                              MaterialKind.SELECTION, source=HASH_SOURCE)
    pellet = recover("nuclei_pellet", "Recover the pooled nucleus pellet", pooled, pellet_conditions)
    freezing = stock("pilot_pellet_storage_condition", "Flash-freeze pooled aliquots in suspension buffer",
                     MaterialKind.CONDITION, source=HASH_SOURCE)
    frozen = product("stored_pilot_pellet", "Stored nucleus aliquot", native, MaterialKind.BIOLOGICAL)
    graph.react("hold_pilot_pellet", "Flash-freeze the pooled nucleus preparation", StepKind.THERMAL_TREATMENT,
                ((pellet, InputRole.TEMPLATE), (freezing, InputRole.CONDITION)), (frozen,),
                source=HASH_SOURCE, changes_molecule=False)
    permeabilizer = stock("pilot_permeabilizer", "Thaw, permeabilize and wash the stored nuclei",
                          MaterialKind.CONDITION)
    prepared = product("rt_nuclei", "Prepared nuclei in a representative RT well", native, MaterialKind.BIOLOGICAL)
    graph.react("prepare_rt_nuclei", "Prepare nuclei for first-index RT", StepKind.PERMEABILIZATION,
                ((frozen, InputRole.TEMPLATE), (permeabilizer, InputRole.CONDITION)), (prepared,), source=METHODS)
    primer = stock("rt_primer", "Indexed anchored oligo(dT) primer family", MaterialKind.OLIGO,
                   Construct(rt_parts()), source=PRIMER_SOURCE, inferred=True)
    rt = stock("rt_enzyme", "SuperScript IV", MaterialKind.CATALYST)
    copied = product("first_index_copies", "First-indexed transcript and hash copies", selected_populations("first"))
    graph.react("sci_rna_rt", "Copy endogenous RNA and the separate DNA hash with the indexed RT primer",
                StepKind.REVERSE_TRANSCRIPTION,
                ((prepared, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)),
                (copied,), source=PRIMER_SOURCE)
    sorting = stock("second_well_sort", "Stop RT, pool and sort nuclei into second-round wells",
                    MaterialKind.SELECTION)
    redistributed = product("second_round_wells", "First-indexed copies in the selected second-round well", copied.state)
    other_nuclei = graph.product("not_redistributed", "Other nuclei from the first-index pool", MaterialKind.MOLECULAR)
    graph.react("redistribute_after_rt", "Pool the first-index wells and redistribute the nuclei",
                StepKind.PARTITION, ((copied, InputRole.TEMPLATE), (sorting, InputRole.SELECTION)),
                (redistributed, other_nuclei), source=METHODS, changes_molecule=False)
    graph.mark_terminal(Terminal(other_nuclei.id, Disposition.UNRESOLVED,
                                 "Other nuclei are outside the selected second-round well."))
    second_mix = stock("pilot_second_strand_mix", "NEB mRNA second-strand enzyme mixture", MaterialKind.CATALYST)
    double = product("pilot_duplexes", "Endogenous transcript and intact hash duplexes", selected_populations("duplex"))
    graph.react("make_pilot_duplexes", "Copy the complementary DNA strands",
                StepKind.EXTENSION, ((redistributed, InputRole.TEMPLATE), (second_mix, InputRole.CATALYST)),
                (double,), source=METHODS)
    transposase = stock("pilot_tn5", "Custom TDE1", MaterialKind.CATALYST)
    adaptor = stock("pilot_tn5_adapter", "Compatible S7-transferred arm",
                    MaterialKind.ADAPTER, loaded_tn5_adapter([S7, ME], mosaic_end=ME.name,
                                                            label="Compatible transferred S7 arm", mod5=""),
                    source=PRIMER_SOURCE, inferred=True)
    tagged = product("pilot_tagged_duplexes", "S7-tagged transcript and compatible intact hash copy",
                     selected_populations("tagged"))
    other_fragments = graph.product("other_tagged_duplexes", "Other tagmentation products", MaterialKind.MOLECULAR)
    graph.react("tagment_pilot_cdna", "Tagment duplex DNA and track the productive classes",
                StepKind.TAGMENTATION, ((double, InputRole.TEMPLATE), (transposase, InputRole.CATALYST),
                                       (adaptor, InputRole.STRUCTURAL)), (tagged, other_fragments), source=METHODS)
    stop = stock("pilot_tagment_stop_buffer", "Zymo DNA-binding buffer", MaterialKind.CONDITION)
    stopped = product("pilot_stopped_tagmentation", "Stopped tagmentation mixture", tagged.state)
    graph.react("stop_pilot_tagmentation", "Stop custom TDE1 tagmentation", StepKind.QUENCHING,
                ((tagged, InputRole.TEMPLATE), (other_fragments, InputRole.TEMPLATE),
                 (stop, InputRole.CONDITION)), (stopped,), source=METHODS, changes_molecule=False)
    beads = stock("pilot_pcr_cleanup_beads", "AMPure XP cleanup and elution into the PCR plate", MaterialKind.SELECTION)
    recovered = recover("pilot_pcr_input", "Recover tagmented material for indexing PCR", stopped, beads)
    p5 = stock("pilot_pcr_rt_side", "Indexed P5 primer family", MaterialKind.OLIGO,
               P5, source=PRIMER_SOURCE, inferred=True)
    p7 = stock("pilot_pcr_tn5_side", "Indexed P7 primer family", MaterialKind.OLIGO,
               P7, source=PRIMER_SOURCE, inferred=True)
    polymerase = stock("pilot_pcr_polymerase", "NEBNext High-Fidelity polymerase mixture", MaterialKind.CATALYST)
    filled = product("pilot_filled_duplexes", "DNA after the initial PCR extension", selected_populations("filled"))
    carried = tuple(product(p.id + "_carried", p.label, p.state, p.kind) for p in (p5, p7, polymerase))
    graph.react("fill_pilot_tagged_end", "Extend the recessed transcript strand during the initial PCR hold",
                StepKind.EXTENSION, ((recovered, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
                                     (p7, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (filled, *carried), source=METHODS)
    p5, p7, polymerase = carried
    geometry = StrandPCRGeometry(
        filled.state,
        tuple(contact for kind in ("transcript", "hash") for contact in (
            PCRStrandContact(kind + " complement", p5.id, P5, len(RT_HANDLE)),
            PCRStrandContact(kind, p7.id, P7, len(S7)),
        )),
        "The P5 family uses the copied RT handle. The P7 family uses the transferred transcript "
        "S7 arm or the original S7 arm carried by the intact hash duplex.",
    )
    amp = product("indexed_pilot_well", "Indexed transcript and hash duplexes from one well",
                  selected_populations("indexed"), MaterialKind.LIBRARY)
    graph.react("sci_rna_indexing", "Add flow-cell arms and paired second-well indices", StepKind.PCR,
                ((filled, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL), (p7, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST)), (amp,), geometry=geometry, source=PRIMER_SOURCE)
    others = stock("other_indexed_pilot_wells", "Independently indexed well products",
                   MaterialKind.LIBRARY, amp.state)
    indexed_pool = product("pooled_pilot_library", "Pooled transcript and hash libraries",
                           amp.state, MaterialKind.LIBRARY)
    graph.react("pool_indexed_pilot", "Pool the indexed pilot-well libraries", StepKind.POOL,
                ((amp, InputRole.TEMPLATE), (others, InputRole.TEMPLATE)), (indexed_pool,),
                source=METHODS, changes_molecule=False)
    column = stock("pilot_post_pcr_column", "Zymo DNA Clean & Concentrator", MaterialKind.SELECTION)
    concentrate = recover("concentrated_library", "Concentrate the indexed pool", indexed_pool, column)
    final_beads = stock("pilot_final_beads", "0.8× AMPure XP", MaterialKind.SELECTION)
    library = recover("library", "Recover the sequencing library after 0.8× cleanup", concentrate, final_beads)
    graph.sequence(library, SequencingPlan(
        library=FINAL_LIBRARY, primers=SEQ_PRIMERS, acquired_roles=sp.ROLES,
        read_lengths=READ_LENGTHS, read_uses=READ_USES,
        limitation="The study reports these cycles on a NextSeq 500. The depicted primer contacts "
                   "are compatible with the inherited families. Exact index members and the loaded "
                   "custom TDE1 strands remain open.",
    ))
    graph.declare_reviewed_scope(
        tuple(key for key, material in graph.materials.items()
              if material.kind != MaterialKind.WASTE) + tuple(graph.steps), METHODS,
    )
    return graph.require_publishable()
