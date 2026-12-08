"""Private adductSeq preview of the human CPD-derived library handoff."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Scene, Segment, complement_segments, workflow_from_protocol_graph, workflow_panel
from pcr import PCRGeometry
from page import head, info
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, StepKind, Terminal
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
    linker = graph.input("linker", "Biotinylated linker L17 in the selected fibroblast deposits",
                         MaterialKind.ADAPTER, state=linker_view,
                         source="GEO GSM4073616 and GSM4073634, sample characteristics")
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
    graph.declare_reviewed_scope((
        genomic.id, phosphatase.id, "suppress_background_ends", nuclease.id, "nick",
        photolyase.id, "revert", primers.id, copying.id, "copy_end", tailing.id,
        "add_a_extension", ligation.id, "mark", covaris.id, "shear", beads.id, "recover",
    ), SOURCE + ", Figure 1 and AdductSeq Methods. Occupied sites and reagent orders remain open.")
    graph.declare_reviewed_scope((linker.id,), "GEO GSM4073616 and GSM4073634, sample characteristics")
    archive = "GEO GSM4073616 and GSM4073634, Extraction protocol and Data processing"
    sizing = graph.input("bioanalyzer", "Bioanalyzer sizing", MaterialKind.CONDITION, source=archive)
    examined = graph.product("size_profile", "Measured enriched-fragment size profile", MaterialKind.QC)
    assessed = graph.product("assessed", "Retained DNA following size assessment",
                             MaterialKind.MOLECULAR, state=kept.state)
    graph.react("assess_size", "Assess fragment size before selection", StepKind.GENERIC,
                ((kept, InputRole.TEMPLATE), (sizing, InputRole.CONDITION)), (assessed, examined),
                changes_molecule=False, source=archive)
    graph.mark_terminal(Terminal(examined.id, Disposition.QC, "The original identifies the sizing assay."))
    size_filter = graph.input("size_filter", "Reported size selection with cutoffs open",
                              MaterialKind.SELECTION, source=archive)
    selected = graph.product("selected", "Size-selected enriched DNA",
                             MaterialKind.MOLECULAR, state=assessed.state)
    excluded = graph.product("excluded_sizes", "Fragments outside the selected size class",
                             MaterialKind.MOLECULAR)
    graph.react("size_select", "Select the retained fragment-size class", StepKind.SELECTION,
                ((assessed, InputRole.TEMPLATE), (size_filter, InputRole.SELECTION)),
                (selected, excluded), source=archive)
    graph.mark_terminal(Terminal(excluded.id, Disposition.UNRESOLVED,
                                 "These fragments are outside the selected library."))
    end_repair = graph.input("end_repair_enzyme", "Reported end-repair enzyme contribution",
                             MaterialKind.CATALYST, source=archive)
    repaired = graph.product("repaired", "End-repaired genomic fragments",
                             MaterialKind.MOLECULAR, state=material_state("Library ends unassigned"))
    graph.react("repair_library_ends", "Prepare the selected DNA ends for library ligation",
                StepKind.END_REPAIR, ((selected, InputRole.TEMPLATE), (end_repair, InputRole.CATALYST)),
                (repaired,), source=archive)
    adapters = graph.input("library_adapters", "Barcoded Illumina adapters",
                           MaterialKind.ADAPTER, state=material_state("Study adapter stock"), source=archive)
    ligase = graph.input("library_ligase", "Sequencing adapter ligation activity",
                         MaterialKind.CATALYST, source=archive)
    adapted = graph.product("adapted", "Adapter-ligated genomic fragments",
                            MaterialKind.MOLECULAR, state=material_state("Adapter junctions unassigned"))
    graph.react("ligate_library_adapters", "Ligate the reported barcoded sequencing adapters",
                StepKind.LIGATION, ((repaired, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
                                    (ligase, InputRole.CATALYST)), (adapted,),
                geometry=AdapterLigationGeometry.unavailable(
                    "The deposit identifies barcoded Illumina adapters. The ordered strands, "
                    "prepared end chemistry and sealed joins remain open.",
                    repaired.state, adapters.state), source=archive)
    polymerase = graph.input("library_pcr_enzyme", "Reported PCR polymerase contribution",
                             MaterialKind.CATALYST, source=archive)
    forward = graph.input("library_pcr_forward", "Primer role at one library end",
                          MaterialKind.OLIGO, inferred=True, source=archive)
    reverse = graph.input("library_pcr_reverse", "Primer role at the opposite library end",
                          MaterialKind.OLIGO, inferred=True, source=archive)
    library = graph.product("library", "Amplified Illumina library from the selected human fragments",
                            MaterialKind.LIBRARY, state=adapted.state)
    graph.react("library_pcr", "Amplify the source adapter-bearing library",
                StepKind.PCR, ((adapted, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                               (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (library,), geometry=PCRGeometry.unavailable(
                    adapted.state, reason="The deposit reports PCR. Native primer identities, both "
                    "contacts and the full product geometry are unassigned."), source=archive)
    graph.declare_reviewed_scope((
        sizing.id, "assess_size", size_filter.id, "size_select", end_repair.id,
        "repair_library_ends", adapters.id, ligase.id, "ligate_library_adapters",
        polymerase.id, forward.id, reverse.id, "library_pcr", library.id), archive)
    graph.sequence(library, SequencingPlan(
        acquired_roles=("Read 1", "Read 2"),
        limitation="Primary fibroblast runs SRR10096344 and SRR10096362 are paired HiSeq 2500 "
                   "deposits with a mean of 152 bases per spot. The parser clips the linker "
                   "and renames the lesion-end mate Read 1 and its distal mate Read 2. "
                   "Instrument mate order, per-mate cycles and occupied primer sites remain open.",
    ))
    graph.add_source_item(SourceItem(
        "supplement", "Original pnas.1907860116.sapp.pdf, Supplementary Methods",
        "The publisher and PMC list the same named PDF. Its Supplementary Methods are needed for exact native primer and linker orders, local end preparation and library completion. The paper’s paired-end fibroblast result supports the acquisition boundary.",
    ))
    return graph


def render_page():
    from protocol_views import PlanLimitationSection

    graph = protocol_graph()
    return "".join((head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
                    info(SOURCE), '<p><a href="01_adductseq.html">Research notes</a></p>',
                    '<h2>Sequencing readout</h2>',
                    PlanLimitationSection("library").render(graph),
                    '<h2>From the copied lesion end to the sequenced library</h2>',
                    workflow_panel(workflow_from_protocol_graph(
                        graph, "library", stop_steps=frozenset({"copy_end"}))),
                    '<details><summary>Full lesion detection and library preparation</summary>',
                    workflow_panel(workflow_from_protocol_graph(graph, "library")),
                    '</details></main>'))


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Shearing starts after lesion-end marking", graph.steps["shear"].inputs[0].material, "tagged")
    check("Affinity purification consumes the sheared preparation", graph.steps["recover"].inputs[0].material,
          "sheared")
    check("Sizing preserves the recovered DNA and feeds the library size selection",
          (graph.steps["assess_size"].inputs[0].material, graph.steps["size_select"].inputs[0].material),
          ("recovered", "assessed"))
    check("Library PCR consumes the sequencing-adapter product",
          graph.steps["library_pcr"].inputs[0].material, "adapted")
    check.report()
