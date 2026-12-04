"""Private reference for the Squires RNA-BS-seq SOLiD library handoff."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, revcomp
from pcr import PCRGeometry
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceItem, StepKind)
from protocol_model import molecule, role

SOURCE = "Squires et al. 2012, doi:10.1093/nar/gks144, Materials and Methods"
KIT = "Applied Biosystems SOLiD Whole Transcriptome Analysis Kit, PN 4409491 Rev. F"
P1 = "CCACTACGCCTCCGCTTTCCTCTCTATGGGCAGTCGGTGAT"
P2 = "CTGCCCCGGGTTCCTCATTCTCTGTGTAAGAGGCTGCTGTACGGCCAAGGCG"


def recover(graph, name, label, material, *, selection=False, kind=MaterialKind.MOLECULAR):
    reagent = graph.input(name + "_method", label, MaterialKind.SELECTION)
    kept = graph.product(name, "Retained " + material.label, kind,
                         state=material.state, inferred=material.inferred, source=material.source)
    waste = graph.product(name + "_waste", "Separated workup fraction", MaterialKind.WASTE)
    graph.react(name + "_step", label, StepKind.SELECTION if selection else StepKind.CLEANUP,
                ((material, InputRole.TEMPLATE), (reagent, InputRole.SELECTION)),
                (kept, waste), changes_molecule=False)
    graph.discard(waste, "The retained fraction proceeds to the next preparation step.")
    return kept


def protocol_graph():
    graph = ProtocolGraph("Squires RNA-BS-seq SOLiD library handoff", authority=SOURCE)
    converted = graph.input("converted_rna", "500 ng of bisulfite-converted HeLa RNA fragments",
                            MaterialKind.MOLECULAR, primary=True)
    tap = graph.input("tap", "Tobacco acid pyrophosphatase", MaterialKind.CATALYST)
    decapped = graph.product("decapped", "Decapped RNA fragment preparation", MaterialKind.MOLECULAR)
    graph.react("decap", "Decap bisulfite-converted RNA",
                StepKind.CHEMICAL_CONVERSION,
                ((converted, InputRole.TEMPLATE), (tap, InputRole.CATALYST)), (decapped,))
    decapped = recover(graph, "decap_recovery", "Phenol/chloroform workup after decapping", decapped)

    pnk = graph.input("pnk", "T4 polynucleotide kinase", MaterialKind.CATALYST)
    phosphorylated = graph.product("phosphorylated", "RNA prepared for kit adapter ligation",
                                    MaterialKind.MOLECULAR)
    graph.react("phosphorylate", "Prepare 5′-phosphorylated RNA ends",
                StepKind.PHOSPHORYLATION,
                ((decapped, InputRole.TEMPLATE), (pnk, InputRole.CATALYST)), (phosphorylated,))
    ready = recover(graph, "ready", "Phenol/chloroform workup after kinase treatment", phosphorylated)

    adapters = graph.input("adapters", "SOLiD kit RNA adapter mix",
                           MaterialKind.ADAPTER)
    hybrid = graph.product("hybrid", "Mixed adapter and RNA hybridization preparation",
                           MaterialKind.MOLECULAR)
    retained_adapters = graph.product("retained_adapters", "Adapter component of the existing hybridization mix",
                                      MaterialKind.ADAPTER)
    graph.react("hybridize", "Hybridize the prepared RNA with kit adapters",
                StepKind.HYBRIDIZATION,
                ((ready, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL)),
                (hybrid, retained_adapters))
    ligase = graph.input("ligase", "SOLiD kit ligation enzyme mix", MaterialKind.CATALYST)
    ligated = graph.product("ligated", "RNA fragments with kit adapters",
                            MaterialKind.MOLECULAR)
    graph.react("ligate", "Ligate adapters to the already fragmented RNA", StepKind.LIGATION,
                ((hybrid, InputRole.TEMPLATE), (retained_adapters, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (ligated,),
                geometry=AdapterLigationGeometry(
                    "unavailable", "unavailable",
                    (molecule("Adapter/RNA hybrid reference", (
                        role("RNA fragment"), role("Kit adapter end"))),),
                    "The study omits fragmentation. Historical kit adapter class and "
                    "study-specific ligation geometry remain unresolved."))

    reverse_transcriptase = graph.input("rt_enzyme", "Reference ArrayScript reverse transcriptase",
                                        MaterialKind.CATALYST, inferred=True, source=KIT)
    cdna = graph.product(
        "cdna", "Single-stranded cDNA from adapter-ligated RNA",
        MaterialKind.MOLECULAR, inferred=True, source=KIT,
        state=molecule("Reference cDNA strand", (role("copied RNA and adapter regions"),)))
    graph.react("copy", "Copy the adapter-ligated RNA to cDNA", StepKind.MAGIC,
                ((ligated, InputRole.TEMPLATE), (reverse_transcriptase, InputRole.CATALYST)),
                (cdna,), reason="Kit protocol supplies reaction order; the exact incorporated "
                "priming oligo and full copy geometry remain open.")
    purified = recover(graph, "purified_cdna", "Reference MinElute cleanup of cDNA", cdna)
    selected = recover(graph, "selected_cdna", "PAGE-select cDNA with 50–120 nt inserts",
                       purified, selection=True)
    p1 = graph.input("p1", "Rev. F SOLiD 5′ PCR primer P1", MaterialKind.OLIGO,
                     state=Construct([Segment("P1",P1,inferred=True)]),source=KIT,inferred=True)
    p2 = graph.input("p2", "Rev. F SOLiD 3′ PCR primer", MaterialKind.OLIGO,
                     state=Construct([Segment("3′ PCR primer",P2,inferred=True)]),source=KIT,inferred=True)
    polymerase = graph.input("pcr_polymerase", "Reference AmpliTaq DNA polymerase",
                             MaterialKind.CATALYST)
    reference = Scene.duplex([
        Segment("P1-derived end",P1,inferred=True),
        Segment("Insert and unresolved inner adapter intervals","XXXX...XXXX",placeholder=True),
        Segment("Opposing primer-derived end",revcomp(P2),inferred=True),
    ],label="INFERRED — product of the Rev. F kit primer pair")
    amplified = graph.product("amplified", "Amplified SOLiD cDNA library", MaterialKind.LIBRARY,
                              state=reference,source=KIT,inferred=True)
    graph.react("amplify", "Amplify the selected cDNA with SOLiD kit PCR primers",
                StepKind.PCR, ((selected, InputRole.TEMPLATE), (p1, InputRole.STRUCTURAL),
                               (p2, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (amplified,), geometry=PCRGeometry.unavailable(
                    selected.state, reason="Rev. F lists the nonmultiplexed primer pair. "
                    "The study's adapter mix, first-strand primer footprints and actual use "
                    "of that pair remain unresolved."))
    library = recover(graph, "library", "Reference PureLink cleanup of amplified cDNA",
                      amplified,kind=MaterialKind.LIBRARY)
    graph.sequence(library, SequencingPlan(
        acquisition="unspecified", limitation="The study reports SOLiD v3 templated beads "
        "and 50-nt color-space reads. The exact study bead and sequencing primer "
        "geometry remains open."))
    graph.add_source_item(SourceItem(
        "open", "Study-specific adapter and bead workflow",
        "The historical Rev. F kit manual is a reference. Squires et al. names the kit "
        "without recording the adapter mix or revision."))
    return graph


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Prepared RNA moves into adapter hybridization without another fragmentation",
          graph.steps["hybridize"].inputs[0].material, "ready")
    check("PCR geometry uses the gel-selected cDNA state",
          graph.steps["amplify"].geometry.template is graph.materials["selected_cdna"].state, True)
    check("Source-limited model does not pass publication",
          graph.publishable, False)
    check.report()


if __name__ == "__main__":
    selftest()
