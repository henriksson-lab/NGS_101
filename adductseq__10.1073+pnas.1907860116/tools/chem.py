"""Private adductSeq preview of the human CPD-derived library handoff."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Scene, Segment, complement_segments, workflow_from_protocol_graph, workflow_panel
from page import head, info
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, StepKind
from protocol_model import molecule, role

PAGE_FILE = "adductseq.html"
TITLE = "adductSeq — lesion-derived DNA ends"
SOURCE = "Premi et al., PNAS 2019, Figure 1B–E and Methods, doi:10.1073/pnas.1907860116"


def material_state(label):
    return molecule(label, (role("genomic DNA fragment population; positions unassigned"),))


def copied_end(*, tailed=False):
    paired_region = Segment("lesion-adjacent duplex", "XXXX", placeholder=True)
    extension = Segment("terminal A extension", "A")
    scene = Scene()
    copied = [paired_region, extension] if tailed else [paired_region]
    scene.strand("copied strand", copied, label="Local copied end")
    opposite = complement_segments((paired_region,))
    scene.anneal("opposite strand", opposite, to="copied strand",
                 pair=(opposite[0].name, paired_region.name), mod5="p",
                 label="Native strand, lesion-derived 5′ phosphate")
    if tailed:
        scene.overhang("copied strand", extension.name, polarity="3-prime", owner="substrate",
                       text="3′ A extension")
    scene.note("copied strand", "The selected lesion end is shown. "
               "The duplex length and opposite end remain open.")
    return scene


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    genomic = graph.input("genomic_dna", "Isolated human genomic DNA",
                          MaterialKind.MOLECULAR, state=material_state("Isolated DNA"), primary=True)
    user_mix = graph.input("user_mix", "USER enzyme mix from Figure 1A",
                           MaterialKind.CATALYST, source=SOURCE)
    pretreated = graph.product("user_pretreated_dna", "DNA with pre-existing and USER-generated nicks",
                               MaterialKind.MOLECULAR,
                               state=material_state("Background nick classes before phosphate removal"))
    graph.react("incise_background_damage", "Generate background nicks before phosphatase treatment",
                StepKind.DIGESTION, ((genomic, InputRole.TEMPLATE), (user_mix, InputRole.CATALYST)),
                (pretreated,), source=SOURCE)
    graph.declare_reviewed_scope((user_mix.id, "incise_background_damage"),
                                  SOURCE + ", Figure 1A. Exact end inventory remains open.")
    phosphatase = graph.input("background_phosphatase",
                              "Background-end dephosphorylation reagent; formulation unresolved",
                              MaterialKind.CATALYST, source=SOURCE)
    source = graph.product("prepared_dna", "DNA after suppression of pre-existing 5′ ends",
                           MaterialKind.MOLECULAR, state=material_state("Background ends treated"))
    graph.react("suppress_background_ends", "Dephosphorylate pre-existing nicks and shear breaks",
                StepKind.DEPHOSPHORYLATION,
                ((pretreated, InputRole.TEMPLATE), (phosphatase, InputRole.CATALYST)),
                (source,), source=SOURCE)
    nuclease = graph.input("endonuclease", "T4 endonuclease V", MaterialKind.CATALYST)
    nicked = graph.product("nicked", "Lesion-derived nicks and remaining genomic DNA",
                           MaterialKind.MOLECULAR,
                           state=material_state("Nick with a 5′ phosphate before the downstream pyrimidine"))
    graph.react("nick", "Incise the selected CPD-derived site", StepKind.DIGESTION,
                ((source, InputRole.TEMPLATE), (nuclease, InputRole.CATALYST)), (nicked,))
    photolyase = graph.input("photolyase", "Photolyase", MaterialKind.CATALYST)
    opened = graph.product("opened", "Reverted downstream pyrimidine at the incised site",
                           MaterialKind.MOLECULAR, state=material_state("Reverted lesion-derived end"))
    graph.react("revert", "Reverse the residual cyclobutane adduct without sealing the nick",
                StepKind.CHEMICAL_CONVERSION, ((nicked, InputRole.TEMPLATE),
                                                (photolyase, InputRole.CATALYST)), (opened,))
    primers = graph.input("primers", "Source semirandom primer family", MaterialKind.OLIGO)
    copying = graph.input("copy_reagents", "Source primer extension reagents", MaterialKind.CATALYST)
    duplex = graph.product("duplex_end", "Source double-stranded end before A extension",
                           MaterialKind.MOLECULAR, state=copied_end())
    graph.react("copy_end", "Prime and extend to produce a duplex end at the lesion",
                StepKind.EXTENSION, ((opened, InputRole.TEMPLATE), (primers, InputRole.STRUCTURAL),
                                     (copying, InputRole.CATALYST)), (duplex,))
    tailing = graph.input("a_extension_reagents", "A-extension reagents; exact formulation open",
                          MaterialKind.CATALYST)
    tailed = graph.product("tailed_end", "A-extended duplex prepared for linker ligation",
                           MaterialKind.MOLECULAR, state=copied_end(tailed=True))
    graph.react("add_a_extension", "Add the ligation A extension at the copied lesion end",
                StepKind.TAILING, ((duplex, InputRole.TEMPLATE), (tailing, InputRole.CATALYST)),
                (tailed,), source=SOURCE)
    linker_view = molecule("Biotinylated linker stock", (role("strand composition and joining end open"),))
    linker = graph.input("linker", "Source biotinylated linker", MaterialKind.ADAPTER,
                         state=linker_view)
    ligation = graph.input("ligase", "Source linker ligation reagents", MaterialKind.CATALYST)
    tagged = graph.product("tagged", "Linker-bearing DNA with other DNA products",
                           MaterialKind.MOLECULAR, state=material_state("Linker-tagged lesion-derived ends"))
    graph.react("mark", "Mark the copied end before shearing", StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (linker, InputRole.STRUCTURAL),
                 (ligation, InputRole.CATALYST)), (tagged,),
                geometry=AdapterLigationGeometry.unavailable(
                    "Figure 1C–D and Methods establish the A-extended duplex and biotinylated linker. "
                    "The stock strands, joining end and sealed junction remain open.",
                    tailed.state, linker.state))
    covaris = graph.input("covaris", "Covaris shearing", MaterialKind.CONDITION)
    sheared = graph.product("sheared", "Sheared tagged and untagged DNA",
                            MaterialKind.MOLECULAR, state=material_state("Sheared fragments"))
    graph.react("shear", "Fragment DNA after the source linker attachment", StepKind.FRAGMENTATION,
                ((tagged, InputRole.TEMPLATE), (covaris, InputRole.CONDITION)), (sheared,))
    beads = graph.input("capture", "Biotin affinity purification", MaterialKind.SELECTION)
    kept = graph.product("recovered", "Linker-enriched DNA for library preparation",
                         MaterialKind.MOLECULAR, state=molecule("Recovered linker-bearing fragments", (
                             role("Biotinylated lesion-end tag retained for mapping"),
                             role("Sheared genomic DNA fragment; distal end geometry unassigned"),
                         )))
    removed = graph.product("removed", "Unretained fraction", MaterialKind.WASTE)
    graph.react("recover", "Enrich the post-shear linker-bearing fragments", StepKind.AFFINITY_CAPTURE,
                ((sheared, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (kept, removed))
    graph.discard(removed, "Outside the selected retained fraction. Molecular partition is unresolved.")
    library = graph.product("library", "Illumina library from affinity-enriched human fragments",
                            MaterialKind.LIBRARY)
    graph.react("prepare_library", "Prepare the retained material for Illumina sequencing",
                StepKind.MAGIC, ((kept, InputRole.TEMPLATE),), (library,),
                reason="The published Methods and results support the handoff to sequencing. "
                       "The linked Supplementary Methods are needed for the physical library steps.")
    graph.sequence(library, SequencingPlan(
        acquired_roles=("Read 1", "Read 2"),
        limitation="Paired-end acquisition is documented for the primary human fibroblast route. "
                   "Read lengths, orientation and primer contacts remain open.",
    ))
    graph.add_source_item(SourceItem(
        "supplement", "Original pnas.1907860116.sapp.pdf, Supplementary Methods",
        "The publisher and PMC list the same named PDF. Its Supplementary Methods are needed for exact native primer and linker orders, local end preparation and library completion. The paper’s paired-end fibroblast result supports the acquisition boundary.",
    ))
    return graph


def render_page():
    graph = protocol_graph()
    return "".join((head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
                    info(SOURCE), '<p><a href="01_adductseq.html">Research notes</a></p>',
                    info("Private preview of the source-defined material handoff."),
                    workflow_panel(workflow_from_protocol_graph(graph, "library")), "</main>"))


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Shearing starts after lesion-end marking", graph.steps["shear"].inputs[0].material, "tagged")
    check("Affinity purification consumes the sheared preparation", graph.steps["recover"].inputs[0].material,
          "sheared")
    check("Retained fragments feed the downstream library preparation",
          graph.steps["prepare_library"].inputs[0].material, "recovered")
    check.report()
