"""Local source and reaction model for miracl-seq."""
from chemdraw import Construct, Scene, Segment, Workflow, complement_segments, feature, revcomp
from adapter_ligation import AdapterLigationGeometry
import rt
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import role
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
import illumina as il
import seqprimers as sp
from rare_cell_and_affinity import _scene, _workflow
from types import SimpleNamespace

TRANSCRIPT = role("transcript-derived insert")
CELL_BARCODE = feature("cell_barcode", "cell_barcode", "whitelist",
                       whitelist="10x GemCode v2")
UMI = feature("umi", "umi", "random")
SAMPLE_INDEX = feature("sample_index_i7", "sample_index", "unknown")

from dataclasses import dataclass

@dataclass(frozen=True)
class MiraclLoading:
    coefficient: int

    def __post_init__(self) -> None:
        if self.coefficient < 2:
            raise ValueError("MIRACL-seq is defined by deliberate droplet overloading")

    def partition(self) -> Scene:
        return _scene(f"{self.coefficient}× overloaded GEM",
                      role("one 10x gel bead"), role("multiple RAISIN nuclei"),
                      role("oil-emulsion partition"))

def raisin_particle() -> Scene:
    sc = Scene()
    sc.strand("nucleus", [role("intact nucleus")], label="RAISIN")
    sc.strand("ribosome", [role("rough ER / attached ribosomes"),
                            role("ribosome-bound poly(A) RNA")], label="retained exterior RNA")
    sc.note("ribosome", "CHAPS/salt extraction retains nucleus-associated ribosomes and mRNA")
    return sc

V2_GUIDE = (
    "CG00052 Rev D Steps 1.5, 2.2, and 3.1–3.5; CG000108 Rev A Fig. 4. "
    "PN-120237 matches study Key Resources; its working guide revision is unassigned."
)


def v2_adapter_geometry():
    scene = Scene()
    scene.strand("long", [Segment("Read 2 adapter", il.INDEX1_PRIMER, "r2")])
    scene.anneal("short", [Segment("stem complement", il.STEM_COMPLEMENT),
                            Segment("3′ dT", "T")], to="long",
                 pair=("stem complement", "Read 2 adapter"))
    scene.ligation_end("short", "3′ dT", kind="cohesive", polarity="3-prime")
    return AdapterLigationGeometry.known(
        "cohesive", scene,
        statement="CG000108 Rev A Fig. 4 shows PN-220026 with 12 paired bases and a 3′ dT tip.")

def gemcode_v2_library() -> tuple[Construct, tuple]:
    """The standard 10x v2 endpoint used by droplet RAISIN and MIRACL-seq."""
    lib = Construct([
        Segment("P5", il.P5, "p5"),
        Segment("Read 1 arm", il.TRUSEQ_READ1[4:], "r1"),
        Segment("cell barcode", "B" * 16, "cbc", placeholder=True,
                feature=CELL_BARCODE),
        Segment("UMI", "U" * 10, "umi", placeholder=True, feature=UMI),
        Segment("poly(dT)30", "T" * 30),
        Segment("V", "V", placeholder=True), Segment("N", "N", placeholder=True),
        Segment("RAISIN transcript-derived insert", "X" * 36, placeholder=True),
        Segment("dA junction", "A"),
        Segment("Index 1 / Read 2 arm", il.INDEX1_PRIMER, "r2"),
        Segment("i7 reverse complement", "I" * 8, "cbc", placeholder=True,
                feature=SAMPLE_INDEX),
        Segment("P7 reverse complement", il.P7_RC, "p7"),
    ], name="GemCode v2 RAISIN library")
    primers = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
    problems = sp.verify(lib, primers, required_roles=tuple(p.role for p in primers))
    if problems:
        raise ValueError("invalid GemCode v2 endpoint: " + "; ".join(problems))
    return lib, primers

def miracl_workflow(coefficient: int = 2) -> Workflow:
    loading = MiraclLoading(coefficient)
    final, _ = gemcode_v2_library()
    barcoded = _scene("barcoded first strand", role("10x Read 1 handle"),
                      role("16-nt cell barcode", molecular_feature=CELL_BARCODE),
                      role("10-nt UMI", molecular_feature=UMI), TRANSCRIPT)
    return _workflow(raisin_particle(), (
        (f"Overload the GemCode v2 channel ({coefficient}× shown)", loading.partition(),
         "The defining experiments tested 2×–8× loading; rare-cell homotypic multiplets remain unlikely."),
        ("Lyse in GEMs and perform barcoded reverse transcription", barcoded,
         "One bead barcode labels cDNA from every nucleus sharing that partition."),
        ("Amplify, shear, attach the 5′ adapter and sample index",
         Scene.duplex(list(final), label="MIRACL-seq library"),
         "This is the standard GemCode v2 molecular endpoint; heterotypic multiplets are removed computationally."),
    ))

final, primers = gemcode_v2_library()
SPEC = SimpleNamespace(
    TITLE="MIRACL-seq — droplet overloading for rare-cell RNA-seq",
    NOTES="01_miracl_seq.html",
    SOURCE='Defining source: <a href="https://doi.org/10.1016/j.cell.2020.08.003">Drokhlyansky et al., Cell (2020)</a>.',
    SUMMARY="MIRACL-seq deliberately overloads GemCode v2 droplets with unsorted RAISIN nuclei, increasing rare-cell recovery while computationally removing heterotypic multiplets.",
    CAVEAT=("INFERRED — the catalog-linked CG00052 Rev D stages and CG000108 Rev A layouts "
            "illustrate the reported v2 kit handoff. The working revision, selected sample-index "
            "members and acquired read lengths remain unassigned."),
    FINAL_LIBRARY=final,
    SEQ_PRIMERS=primers,
    # The defining paper prints NextSeq 500 and Cell Ranger v2.0 for the droplet arm but
    # no acquired read configuration, so no cycle counts are declared here.
    READ_LENGTHS=None,
    FINAL_CAPTION="GemCode v2 3′ gene-expression library from overloaded RAISIN partitions.",
    SEQUENCING_INTRO="Read 1 records the 16-nt bead barcode and 10-nt UMI; Read 2 interrogates the transcript-derived insert.",
    SEQUENCING_ENDING="",
    SEQUENCING_UNAVAILABLE="",
    workflow=miracl_workflow,
    oligos=lambda: (),
)

def _miracl_graph(spec):
    source = spec.SOURCE
    graph = ProtocolGraph(spec.TITLE, authority=source)
    particles = graph.input("raisin_particles", "unsorted RAISIN nuclei",
                            MaterialKind.BIOLOGICAL, state=raisin_particle(), primary=True)
    droplets = graph.input("overload_condition", "deliberately overloaded GemCode-v2 partition condition",
                           MaterialKind.CONDITION)
    occupied = graph.product("occupied_gems", "overloaded GEMs containing one bead and multiple RAISIN nuclei",
                             MaterialKind.MOLECULAR, state=MiraclLoading(2).partition())
    unresolved = graph.product("unresolved_gems", "empty or uninterpretable GEMs",
                               MaterialKind.WASTE)
    graph.react("partition", "Overload RAISIN nuclei into GemCode-v2 partitions",
                StepKind.PARTITION,
                ((particles, InputRole.TEMPLATE), (droplets, InputRole.CONDITION)),
                (occupied, unresolved), changes_molecule=False)
    graph.discard(unresolved, "does not yield a usable gel-bead barcode partition")
    partial_r1 = Segment("partial Read 1 handle", il.TRUSEQ_READ1[-22:], "r1")
    bead_parts = [partial_r1, Segment("16-nt cell barcode", "B" * 16, "cbc", placeholder=True,
                                     feature=CELL_BARCODE),
                  Segment("10-nt UMI", "U" * 10, "umi", placeholder=True, feature=UMI),
                  Segment("poly(dT)30", "T" * 30), Segment("V", "V", placeholder=True),
                  Segment("N", "N", placeholder=True)]
    bead_primer = graph.input("bead_primer", "v2 barcode/UMI oligo(dT) bead primer",
                              MaterialKind.OLIGO, state=Construct(bead_parts), inferred=True, source=V2_GUIDE)
    rtase = graph.input("reverse_transcriptase", "droplet reverse transcriptase",
                        MaterialKind.CATALYST)
    fragment_parts = [*bead_parts, Segment("transcript-derived insert", "X" * 36, placeholder=True)]
    first_parts = [*fragment_parts, Segment("terminal C tract", "CCC", inferred=True)]
    cdna = graph.product("barcoded_cdna", "representative partition-barcoded first strand",
                         MaterialKind.MOLECULAR, state=_scene("first strand", *first_parts), inferred=True)
    graph.react("reverse_transcribe", "Lyse in GEMs and perform barcoded reverse transcription",
                StepKind.REVERSE_TRANSCRIPTION,
                ((occupied, InputRole.TEMPLATE), (bead_primer, InputRole.STRUCTURAL),
                 (rtase, InputRole.CATALYST)), (cdna,))
    switch_dna = rt.SMART_HANDLE + "ACAT"
    tso = graph.input("template_switch_oligo", "TSO PN-310354", MaterialKind.OLIGO,
                      state=Construct([Segment("TSO", switch_dna + "GGG")]),
                      inferred=True, source=V2_GUIDE)
    switched_parts = [*first_parts, Segment("copied TSO", revcomp(switch_dna), inferred=True)]
    switched = graph.product("switched_cdna", "representative switched first strand",
                             MaterialKind.MOLECULAR, state=_scene("switched strand", *switched_parts),
                             inferred=True)
    graph.react("template_switch", "INFERRED — copy the opposite handle during GEM-RT",
                StepKind.TEMPLATE_SWITCHING,
                ((cdna, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL),
                 (rtase, InputRole.CATALYST)), (switched,), source=V2_GUIDE)
    gem_recovery = graph.input("gem_recovery", "GEM break and post-GEM-RT recovery",
                               MaterialKind.CONDITION, source=V2_GUIDE)
    recovered_strand = Construct(switched_parts, name="Recovered switched cDNA")
    recovered = graph.product("recovered_cdna", "pooled barcoded first strands",
                              MaterialKind.MOLECULAR, state=switched.state,
                              chemical_state=recovered_strand)
    graph.react("recover_cdna", "Recover pooled barcoded cDNA from GEMs", StepKind.EXTRACTION,
                ((switched, InputRole.TEMPLATE), (gem_recovery, InputRole.CONDITION)),
                (recovered,), changes_molecule=False)
    cdna_f = graph.input("cdna_forward", "v2 cDNA forward primer", MaterialKind.OLIGO,
                         state=Construct([partial_r1]), inferred=True, source=V2_GUIDE)
    cdna_r = graph.input("cdna_reverse", "v2 cDNA reverse primer", MaterialKind.OLIGO,
                         state=Construct([Segment("cDNA reverse", switch_dna)]), inferred=True, source=V2_GUIDE)
    cdna_pol = graph.input("cdna_polymerase", "v2 cDNA amplification mix", MaterialKind.CATALYST)
    amplified = graph.product("amplified_cdna", "representative duplex after cDNA amplification",
                              MaterialKind.MOLECULAR,
                              state=Scene.duplex(switched_parts, label="Amplified barcoded cDNA"),
                              inferred=True)
    first_extension = PrimerExtension(
        recovered_strand, cdna_r.state, len(switch_dna),
        statement="CG000108 Rev A step 2.2 prints the reverse primer and its "
                  "fully complementary copied TSO on the recovered first strand.")
    copied = first_extension.product("Selected reverse-primer first copy")
    expected_copy = Construct(complement_segments(list(recovered_strand)))
    if not first_extension.matches_reference(copied, expected_copy):
        raise ValueError("the displayed duplex must preserve the first copy and its identifiers")
    initial_primer = graph.product(
        "cdna_reverse_first", "Reverse primer contribution to the representative first copy",
        MaterialKind.OLIGO, state=cdna_r.state)
    remaining_primer = graph.product(
        "cdna_reverse_remaining", "Reverse primer remaining in the same reaction",
        MaterialKind.OLIGO, state=cdna_r.state)
    graph.react("cdna_primer_allocation", "Account for primer contributions within the cDNA PCR",
                StepKind.SPLIT, ((cdna_r, InputRole.TEMPLATE),),
                (initial_primer, remaining_primer), source=V2_GUIDE)
    paired = graph.product(
        "paired_cdna", "Representative cDNA duplex when the first copy reaches the bead-derived end",
        MaterialKind.MOLECULAR, state=recovered_strand, chemical_state=copied, inferred=True)
    graph.react("first_cdna_copy", "INFERRED — make the first copy within cDNA amplification",
                StepKind.EXTENSION,
                ((recovered, InputRole.TEMPLATE), (initial_primer, InputRole.STRUCTURAL),
                 (cdna_pol, InputRole.CATALYST)), (paired,), geometry=first_extension,
                source=V2_GUIDE)
    geometry = PCRGeometry.exact(
        paired.state, PCRPrimer("v2 forward", cdna_f.state.top(), len(cdna_f.state)),
        PCRPrimer("v2 reverse", cdna_r.state.top(), len(cdna_r.state)),
        statement="Both primer footprints on the representative duplex whose first copy "
                  "reached the bead-derived end. Occupancy of the study's cDNA pool remains open.")
    graph.react("amplify_cdna", "INFERRED — amplify the representative full-length barcoded duplex",
                StepKind.PCR,
                ((paired, InputRole.TEMPLATE), (cdna_f, InputRole.STRUCTURAL),
                 (remaining_primer, InputRole.STRUCTURAL), (cdna_pol, InputRole.CATALYST)),
                (amplified,), geometry=geometry, source=V2_GUIDE)
    fragmentase = graph.input("fragmentase", "v2 Fragmentation Enzyme Blend",
                              MaterialKind.CATALYST, source=V2_GUIDE)
    fragmented = graph.product("fragmented_cdna", "representative barcode-bearing cDNA fragment",
                               MaterialKind.MOLECULAR,
                               state=Scene.duplex(fragment_parts, label="Fragment retaining bead identifiers"),
                               inferred=True)
    graph.react("fragment_cdna", "Fragment amplified cDNA", StepKind.FRAGMENTATION,
                ((amplified, InputRole.TEMPLATE), (fragmentase, InputRole.CATALYST)),
                (fragmented,), source=V2_GUIDE)
    end_mix = graph.input("end_prep_mix", "end repair and dA-tailing reaction components",
                          MaterialKind.CATALYST, source=V2_GUIDE)
    dA = Segment("3′ dA", "A", inferred=True)
    tailed = graph.product("tailed_cdna", "representative end-prepared fragment",
                           MaterialKind.MOLECULAR,
                           state=Scene.duplex([*fragment_parts, dA], label="dA-tailed fragment",
                                              bottom=complement_segments(fragment_parts)),
                           inferred=True)
    graph.react("prepare_ends", "INFERRED — end-repair and dA-tail in the fragmentation reaction",
                StepKind.END_REPAIR,
                ((fragmented, InputRole.TEMPLATE), (end_mix, InputRole.CATALYST)),
                (tailed,), source=V2_GUIDE)
    beads = graph.input("size_selection_beads", "guide double-sided SPRIselect size selection",
                        MaterialKind.SELECTION, source=V2_GUIDE)
    selected = graph.product("selected_cdna", "size-selected ligation substrate", MaterialKind.MOLECULAR,
                             state=tailed.state)
    rejected = graph.product("size_selection_rejects", "fragment classes outside the guide selection",
                             MaterialKind.WASTE)
    graph.react("select_cdna", "Size-select end-prepared fragments", StepKind.SELECTION,
                ((tailed, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (selected, rejected), changes_molecule=False, source=V2_GUIDE)
    graph.discard(rejected, "Excluded by the reference SPRIselect workflow.")
    ligation = v2_adapter_geometry()
    adapter = graph.input("read2_adapter", "v2 Read 2 adapter PN-220026",
                          MaterialKind.ADAPTER, state=ligation.scenes[0], inferred=True, source=V2_GUIDE)
    ligase = graph.input("adapter_ligase", "v2 ligation mix", MaterialKind.CATALYST)
    ready = Scene()
    adapter_arm = Segment("Read 2 adapter", il.INDEX1_PRIMER, "r2")
    ready.strand("barcode-bearing strand", [*fragment_parts, dA, adapter_arm],
                 label="Representative adaptor-ligated barcode-bearing strand")
    ready.junction("barcode-bearing strand", dA.name, adapter_arm.name, "reported ligation junction")
    ligated = graph.product("adapter_ligated", "representative adapter-ligated cDNA before indexing",
                            MaterialKind.MOLECULAR, state=ready, inferred=True)
    graph.react("ligate_read2", "INFERRED — ligate the dT Read 2 adaptor to dA-tailed cDNA",
                StepKind.LIGATION, ((selected, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                                    (ligase, InputRole.CATALYST)),
                (ligated,), geometry=ligation, source=V2_GUIDE)
    forward = graph.input("library_forward", "P5 – partial Read 1 sample-index PCR primer (vendor kit)",
                          MaterialKind.OLIGO)
    reverse = graph.input("library_reverse", "P7 – sample index – partial Read 2 primer (study member unassigned)",
                          MaterialKind.OLIGO)
    polymerase = graph.input("library_polymerase", "sample-index PCR polymerase (vendor kit)",
                             MaterialKind.CATALYST)
    library = graph.product("library_library", "MIRACL-seq GemCode-v2 sequencing library",
                            MaterialKind.LIBRARY, state=spec.FINAL_LIBRARY)
    graph.react("library_pcr", "Sample-index PCR adds P5, P7 and the i7 sample index", StepKind.PCR,
                ((ligated, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (library,), geometry=PCRGeometry.unavailable(
                    ready, reason="The representative post-ligation strand is shown. Exact initial paired "
                    "index landings and the study member remain unassigned."))
    graph.sequence(library, SequencingPlan(library=spec.FINAL_LIBRARY, primers=tuple(spec.SEQ_PRIMERS)))
    reviewed = ["raisin_particles", "overload_condition", "partition", "bead_primer",
                "reverse_transcriptase", "reverse_transcribe", "template_switch_oligo", "template_switch",
                "gem_recovery", "recover_cdna", "cdna_forward", "cdna_reverse", "cdna_polymerase",
                "cdna_primer_allocation", "first_cdna_copy", "amplify_cdna", "fragmentase", "fragment_cdna", "end_prep_mix", "prepare_ends",
                "size_selection_beads", "select_cdna", "read2_adapter", "adapter_ligase", "ligate_read2",
                "library_forward", "library_reverse", "library_polymerase", "library_pcr",
                "library_library"]
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()

def protocol_graph():
    return _miracl_graph(SPEC)

SPEC.protocol_graph = protocol_graph
