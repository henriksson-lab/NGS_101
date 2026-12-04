"""Private Raji G4access library-preparation fragment through ligation cleanup."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import reported_adapter_end
from chemdraw import Construct, Scene, Segment
from endprep import dA_tailed_scene, repair_and_dA_tail
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, StepKind, Terminal


ARTICLE = "Esnault et al. 2023, doi:10.1038/s41588-023-01437-4, Methods: G4access library preparation"
KIT = "NEB E7645/E7103 manual, Version 6.1_5/20, Fig. 1 and §§1–3"
SCOPE = (
    "This precursor ends after the source 2:1 post-ligation cleanup. Study-specific "
    "adapter choice, any adapter-opening treatment, index PCR, and sequencing-primer "
    "landing are unresolved."
)


def protocol_graph():
    graph = ProtocolGraph("G4access Raji workflow — recovered ligation precursor",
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
    graph.mark_terminal(Terminal(recovered.id, Disposition.UNRESOLVED, SCOPE))
    return graph


def selftest():
    from checks import Check

    check = Check()
    graph = protocol_graph()
    prepared = graph.materials["end_prepped"].state
    check("Both physical strands carry an opposed 3′ dA overhang",
          {(end.strand, end.polarity, prepared.strands[end.strand].segs[-1].top) for end in prepared.ligation_ends},
          {("top", "3-prime", "A"), ("bottom", "3-prime", "A")})
    check("Selected molecular precursor remains private", bool(graph.publication_problems()), True)
    check.report()


if __name__ == "__main__":
    selftest()
