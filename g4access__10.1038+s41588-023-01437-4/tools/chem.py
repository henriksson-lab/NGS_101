"""Private G4access Raji library preparation from size-selected DNA."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import reported_adapter_end
from chemdraw import Construct, Scene, Segment
from endprep import dA_tailed_scene, repair_and_dA_tail
from pcr import PCRGeometry
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, StepKind


ARTICLE = "Esnault et al. 2023, doi:10.1038/s41588-023-01437-4, Methods: G4access library preparation"
KIT = "NEB E7645/E7103 manual, Version 6.1_5/20, Fig. 1 and §§1–4"


def protocol_graph():
    graph = ProtocolGraph("G4access Raji workflow — size-selected DNA to paired reads",
                          authority=ARTICLE, representation="published_instance")
    size_selected = graph.input(
        "size_selected", "50 ng of purified 0–100 bp Raji MNase fragments",
        MaterialKind.MOLECULAR, source=ARTICLE, primary=True)
    kit = graph.input("kit", "NEBNext Ultra II DNA E7645S End Prep Enzyme Mix",
                      MaterialKind.CATALYST, source=KIT)
    insert = Construct([Segment("size-selected genomic duplex", "NNN...NNN", placeholder=True)])
    product = graph.product(
        "end_prepped", "Polished genomic duplex with opposed 3′ dA overhangs",
        MaterialKind.MOLECULAR,
        state=dA_tailed_scene(repair_and_dA_tail(insert)),
        source=KIT)
    graph.react(
        "end_prep", "Repair the DNA ends and add 3′ dA in the E7645S end-prep reaction",
        StepKind.END_REPAIR,
        ((size_selected, InputRole.TEMPLATE), (kit, InputRole.CATALYST)),
        (product,), source=ARTICLE)
    geometry = reported_adapter_end(
        "Compatible Illumina adapter", kind="cohesive", polarity="3-prime", terminal_sequence="T",
        substrate_scenes=(product.state,), inferred=True,
        statement="The published Methods ligate Illumina-compatible adapters after dA-tailing. "
                  "The named kit guide illustrates a matching 3′ dT donor end. Exact study adapter "
                  "bodies and any requirement for USER opening remain unresolved.")
    adapter = graph.input("adapter", "Study Illumina-compatible ligation adapter; stock unassigned",
                          MaterialKind.ADAPTER, source=ARTICLE, inferred=True, state=geometry.scenes[0])
    ligase = graph.input("ligase", "E7645S ligation catalyst role",
                         MaterialKind.CATALYST, source=KIT)
    ligated_state = Scene()
    ligated_state.strand("ligated class", [
        Segment("Adapter-ligated DNA; complete junction and strand geometry unresolved",
                "[adapter-ligated genomic fragments]", placeholder=True)])
    ligated = graph.product("ligated", "Adapter-ligated genomic DNA and possible unligated material",
                            MaterialKind.MOLECULAR, state=ligated_state, source=ARTICLE)
    graph.react("ligate", "INFERRED — ligate compatible adapters to the prepared DNA",
                StepKind.LIGATION,
                ((product, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (ligated,), source=ARTICLE, geometry=geometry)
    beads = graph.input("cleanngs", "CleanNGS beads at the source 2:1 bead:DNA ratio",
                        MaterialKind.SELECTION, source=ARTICLE)
    recovered = graph.product("recovered", "Recovered adapter-ligated DNA for library PCR",
                              MaterialKind.MOLECULAR, state=ligated_state, source=ARTICLE)
    waste = graph.product("ligation_cleanup_waste", "Physically separated CleanNGS fractions",
                          MaterialKind.WASTE, source=ARTICLE)
    graph.react("ligation_cleanup", "Clean up adapter-ligated DNA before PCR", StepKind.CLEANUP,
                ((ligated, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (recovered, waste), source=ARTICLE)
    graph.discard(waste, "Source physical cleanup. Exact molecule classes and recovery remain open.")
    master = graph.input("pcr_master", "Ultra II Q5 Master Mix specified by the named kit",
                         MaterialKind.CATALYST, source=KIT, inferred=True)
    forward = graph.input("forward", "PCR forward primer contribution; stock unassigned",
                          MaterialKind.OLIGO)
    reverse = graph.input("reverse", "PCR reverse primer contribution; stock unassigned",
                          MaterialKind.OLIGO)
    amplified = graph.product("amplified", "Amplified DNA and PCR reaction companions",
                              MaterialKind.MOLECULAR)
    graph.react("pcr", "Amplify the recovered adapter-ligated DNA (eight cycles)", StepKind.PCR,
                ((recovered, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (master, InputRole.CATALYST)),
                (amplified,), source=ARTICLE,
                geometry=PCRGeometry.unavailable(
                    recovered.state, reason="The recovered ligation is the study PCR template. "
                    "The kit guide uses two primer roles. The selected oligo kit, adapter "
                    "opening, occupied sites and index geometry remain unresolved."))
    final_beads = graph.input("final_beads", "Post-PCR bead cleanup at 0.8:1",
                              MaterialKind.SELECTION, source=ARTICLE)
    library = graph.product("library", "Final cleaned Raji G4access DNA library",
                            MaterialKind.LIBRARY)
    excluded = graph.product("final_cleanup_waste", "Physically excluded post-PCR fraction",
                             MaterialKind.WASTE)
    graph.react("final_cleanup", "Recover the library after the 0.8:1 cleanup",
                StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE),
                                   (final_beads, InputRole.SELECTION)),
                (library, excluded), source=ARTICLE)
    graph.discard(excluded, "Study cleanup removes free adapters; exact carryover remains open.")
    graph.sequence(library, SequencingPlan(
        acquired_roles=("Read 1", "Read 2"),
        read_lengths={"Read 1": 75, "Read 2": 75},
        limitation="Published Raji NextSeq 500 paired 75-base acquisition. Exact sequencing primer "
                   "landings and index acquisition remain unresolved."))
    graph.add_source_item(SourceItem(
        "open", "Study adapter and PCR oligo choice",
        "Named E7645S kit has separate oligo packs. Exact ligating arms, primer contacts, "
        "index acquisition and the upstream MNase preparation remain open."))
    return graph


def selftest():
    from checks import Check

    check = Check()
    graph = protocol_graph()
    prepared = graph.materials["end_prepped"].state
    check("Both physical strands carry an opposed 3′ dA overhang",
          {(end.strand, end.polarity, prepared.strands[end.strand].segs[-1].top) for end in prepared.ligation_ends},
          {("top", "3-prime", "A"), ("bottom", "3-prime", "A")})
    check("PCR uses the recovered ligation", graph.steps["pcr"].inputs[0].material, "recovered")
    check("Acquisition uses the post-PCR cleanup output", graph.producer_of("library").id, "final_cleanup")
    check("Selected library model remains private", bool(graph.publication_problems()), True)
    check.report()


if __name__ == "__main__":
    selftest()
