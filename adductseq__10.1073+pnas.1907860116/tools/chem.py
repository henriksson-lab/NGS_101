"""Private adductSeq preview of the human CPD-derived library handoff."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from chemdraw import (MolecularState, Scene, Segment, Workflow, complement_segments, panel, workflow_from_protocol_graph,
                      workflow_panel)
from pcr import PCRGeometry
from page import head, info
from protocol_graph import (DepositedReadLayout, Disposition, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, SourceItem, StepKind, Terminal)
from protocol_model import molecule, role

PAGE_FILE = "adductseq.html"
TITLE = "adductSeq — lesion-derived DNA ends"
SOURCE = "Premi et al., PNAS 2019, Figure 1B–E and Methods, doi:10.1073/pnas.1907860116"
LESION_BASE = "Former 3′ pyrimidine of the CPD"
FIBROBLAST_RUNS = ("SRR10096344", "SRR10096362")
NOTI_SITE = "GCGGCCGC"


def material_state(label):
    return molecule(label, (role("genomic DNA fragment population; positions unassigned"),))


def copied_end(*, tailed=False):
    paired_region = Segment("lesion-adjacent duplex", "XXXX", placeholder=True)
    opposite_region = Segment("native genomic continuation", "xxxx", placeholder=True)
    pyrimidine = Segment(LESION_BASE, "Y", placeholder=True, inferred=True, bottom="R",
                         note="Pyrimidine class from Figure 1B")
    copied_base = Segment("Copied complement of the pyrimidine", "R", placeholder=True, inferred=True)
    extension = Segment("terminal A extension", "A")
    scene = Scene()
    copied = [paired_region, copied_base, extension] if tailed else [paired_region, copied_base]
    scene.strand("copied strand", copied, label="Local copied end")
    scene.anneal("opposite strand", [pyrimidine, opposite_region], to="copied strand",
                 pair=(pyrimidine.name, copied_base.name), mod5="p",
                 label="Native strand, lesion-derived 5′ phosphate")
    if tailed:
        scene.overhang("copied strand", extension.name, polarity="3-prime", owner="substrate",
                       text="3′ A extension")
    scene.note("copied strand", "The selected lesion end is shown. "
               "The duplex length and opposite end remain open.")
    return scene


def tagged_end(tailed):
    copied = tailed.strands["copied strand"].segs
    lesion = tailed.strands["opposite strand"].segs
    linker = role("Biotinylated linker arm, complete order unassigned")
    site = Segment("Figure 1 NotI site", NOTI_SITE, inferred=True)
    spacer = Segment("Unresolved linker flank toward the join", "XXXX", placeholder=True)
    tip = Segment("Linker T at the recovered junction", "T", inferred=True)
    scene = Scene()
    scene.strand("copied strand", copied, label="Copied genomic end")
    scene.anneal("tagged native strand", [linker, site, spacer, tip, *lesion], to="copied strand",
                 pair=(tip.name, copied[-1].name), unpaired=(linker.name,),
                 label="INFERRED — linker joined to the lesion-derived 5′ end")
    opposing = complement_segments((site, spacer))
    scene.anneal("opposing linker arm", opposing, to="tagged native strand",
                 pair=(opposing[-1].name, site.name),
                 label="INFERRED paired linker region")
    scene.junction("tagged native strand", tip.name, lesion[0].name,
                   "Inferred seal at the phosphorylated native strand")
    scene.note("opposing linker arm", "Figure 1D labels the NotI site and depicts a blocked opposing end. "
               "The position of the site within the linker and the chemistry of the block remain open.")
    return scene


def retained_lesion_boundary(tagged, *, amplified=False, capture_site=False):
    view = Scene()
    strands = tagged.strands["tagged native strand"].segs
    tip = next(part for part in strands if part.name == "Linker T at the recovered junction")
    tip_pos = strands.index(tip)
    distal_parts = strands[1:tip_pos] if capture_site else ()
    retained = [strands[0], *distal_parts, *strands[tip_pos:]]
    if amplified:
        daughter = [role("Copied linker-derived interval"),
                    Segment("Copy of the linker junction T", tip.top, inferred=True),
                    *strands[tip_pos + 1:]]
        view.strand("PCR daughter", daughter, label="INFERRED — duplex carrying the copied tag boundary")
        reciprocal = complement_segments(daughter)
        view.anneal("PCR reciprocal copy", reciprocal, to="PCR daughter",
                    pair=(reciprocal[1].name, LESION_BASE), unpaired=(reciprocal[-1].name,),
                    label="Reciprocal copy of the resolved library interval")
        view.junction("PCR daughter", daughter[1].name, LESION_BASE, "Copied lesion boundary")
    view.strand("tagged native strand", retained,
                label="Possible original tagged template carryover" if amplified
                else "Lesion-end sequence retained from the tagged native strand")
    if capture_site:
        opposing = tagged.strands["opposing linker arm"].segs
        copied = tagged.strands["copied strand"].segs
        view.anneal("opposing linker arm", opposing, to="tagged native strand",
                    pair=(opposing[-1].name, distal_parts[0].name),
                    label="Paired linker interval shown at capture")
        view.anneal("copied strand", copied, to="tagged native strand",
                    pair=(copied[-1].name, tip.name),
                    label="Local copied genomic strand")
    view.junction("tagged native strand", tip.name, LESION_BASE,
                  "Tag boundary used to locate the first native pyrimidine")
    view.note("PCR daughter" if amplified else "tagged native strand",
              "Sequencing-adapter junctions and the full amplicon remain unresolved.")
    return view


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
    linker_geometry = reported_adapter_end(
        "Biotinylated lesion linker", kind="cohesive", polarity="3-prime", terminal_sequence="T",
        substrate_scenes=(tailed.state,), inferred=True,
        statement="Published Figure 1C–D depicts a copied genomic 3′ A and the opposing linker T. "
                  "The native 5′ phosphate supports one seal. Complete linker strands and the "
                  "blocked opposing end chemistry remain open.",
    )
    linker_view = linker_geometry.scenes[0]
    linker = graph.input("linker", "Biotinylated linker L17 in the selected fibroblast deposits",
                         MaterialKind.ADAPTER, state=linker_view,
                         source="GEO GSM4073616 and GSM4073634, sample characteristics")
    ligation = graph.input("ligase", "Source linker ligation reagents", MaterialKind.CATALYST)
    tagged = graph.product("tagged", "Linker-bearing DNA with other DNA products",
                           MaterialKind.MOLECULAR, state=tagged_end(tailed.state), inferred=True, source=SOURCE)
    graph.react("mark", "Mark the copied end before shearing", StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (linker, InputRole.STRUCTURAL),
                 (ligation, InputRole.CATALYST)), (tagged,),
                geometry=linker_geometry)
    covaris = graph.input("covaris", "Covaris shearing", MaterialKind.CONDITION)
    sheared = graph.product("sheared", "Sheared tagged and untagged DNA",
                            MaterialKind.MOLECULAR, state=tagged.state)
    graph.react("shear", "Fragment DNA after the source linker attachment", StepKind.FRAGMENTATION,
                ((tagged, InputRole.TEMPLATE), (covaris, InputRole.CONDITION)), (sheared,))
    beads = graph.input("capture", "Biotin affinity purification", MaterialKind.SELECTION)
    kept = graph.product("recovered", "Linker-enriched DNA for library preparation",
                         MaterialKind.MOLECULAR,
                         state=retained_lesion_boundary(sheared.state, capture_site=True))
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
                             MaterialKind.MOLECULAR,
                             state=retained_lesion_boundary(selected.state))
    graph.react("repair_library_ends", "Prepare the selected DNA ends for library ligation",
                StepKind.END_REPAIR, ((selected, InputRole.TEMPLATE), (end_repair, InputRole.CATALYST)),
                (repaired,), source=archive)
    adapters = graph.input("library_adapters", "Barcoded Illumina adapters",
                           MaterialKind.ADAPTER, state=material_state("Study adapter stock"), source=archive)
    ligase = graph.input("library_ligase", "Sequencing adapter ligation activity",
                         MaterialKind.CATALYST, source=archive)
    adapted = graph.product("adapted", "Adapter-ligated genomic fragments",
                            MaterialKind.MOLECULAR, state=repaired.state)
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
                            MaterialKind.LIBRARY, state=retained_lesion_boundary(adapted.state, amplified=True))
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
        deposited_reads=tuple(DepositedReadLayout(
            run, (("Read 1", 76), ("Read 2", 76)), "https://www.ncbi.nlm.nih.gov/sra/" + run,
        ) for run in FIBROBLAST_RUNS),
        limitation="The two primary fibroblast HiSeq 2500 deposits each contain two fixed "
                   "76-base reads. Processing clips the linker and renames the lesion-end "
                   "mate Read 1 and the distal mate Read 2. The instrument's lesion-end "
                   "mate, cycle settings and occupied primer sites remain open.",
    ))
    graph.add_source_item(SourceItem(
        "supplement", "Original pnas.1907860116.sapp.pdf, Supplementary Methods",
        "The publisher and PMC list the same named PDF. Its Supplementary Methods are needed for exact native primer and linker orders, local end preparation and library completion. The paper’s paired-end fibroblast result supports the acquisition boundary.",
    ))
    return graph


def render_page():
    from protocol_views import deposited_read_layouts
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    states = graph.materials
    plan = graph.sequencing["library"]
    route = Workflow(MolecularState("Selected lesion-associated duplex before linker ligation",
                                    tuple(states["duplex_end"].state.rows())),
                     track_graph=False)
    route.react("Add the complementary A/T ligation contact",
                states["tailed_end"].state.rows(), name="Copied lesion end with a 3′ A extension")
    route.react("Join the linker to the lesion-derived 5′ phosphate",
                states["tagged"].state.rows(), name="INFERRED — linker-marked native strand",
                note="Figure 1D labels NotI in the linker and depicts a linker T opposite the copied A.")
    route.react("Shear and enrich for linker-bearing fragments",
                states["recovered"].state.rows(), name="Recovered lesion-associated tag boundary")
    route.react("Prepare the recovered DNA for paired sequencing",
                states["library"].state.rows(), name="Retained tag boundary in the library",
                note="Archive preparation describes size selection, sequencing adapter ligation and PCR. "
                     "Retention of the complete NotI motif, adapter locations and primer positions remain open.")
    return "".join((head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
                    '<p>Private preview of the human fibroblast genomic DNA lesion readout.</p>',
                    '<h2 id="sequencing-readout">Sequencing readout</h2>',
                    '<p>Both mates provide sequence for alignment. The mate carrying the linker '
                    'identifies the lesion boundary.</p>',
                    read_spec_table((
                        read_spec("Read 1", "76 deposited", "One end of the selected genomic fragment", "include"),
                        read_spec("Read 2", "76 deposited", "Opposite end of the same fragment", "include"),
                    ), "Both matched fibroblast runs store fixed 76-base mates on HiSeq 2500."),
                    panel(states["library"].state.rows(), cls="long",
                          caption="Regional native DNA and linker boundary in the selected library."),
                    '<p>The processed lesion-end mate begins at the restored 3′ pyrimidine. '
                    'The adjacent 5′ pyrimidine is assigned from the aligned reference. '
                    'These processed read names do not establish the order of the acquired mates.</p>',
                    '<h2>Retained molecular route</h2>',
                    workflow_panel(route, cls="long"),
                    '<details><summary>Mate assignments and archive evidence</summary>',
                    info(plan.limitation),
                    deposited_read_layouts(plan),
                    '</details>',
                    '<details><summary>Full lesion detection and library preparation</summary>',
                    workflow_panel(workflow_from_protocol_graph(graph, "library")),
                    '</details><p><a href="01_adductseq.html">Research notes</a></p></main>'))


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
    linker = graph.materials["tagged"].state.strands["tagged native strand"].segs
    check("The inferred linker T is joined to the surviving pyrimidine class",
          (linker[-3].top, linker[-2].top), ("T", "Y"))
    check("The inferred NotI interval remains at capture",
          graph.materials["recovered"].state.strands["tagged native strand"].segs[1].top,
          NOTI_SITE)
    final = graph.materials["library"].state
    daughter = final.strands["PCR daughter"].segs
    original = final.strands["tagged native strand"].segs
    check("PCR preserves the local sequence boundary with a separate parental tag",
          ([part.top for part in daughter[1:]], [part.top for part in original[1:]],
           daughter[0].name, original[0].name),
          (["T", "Y", "xxxx"], ["T", "Y", "xxxx"],
           "Copied linker-derived interval", "Biotinylated linker arm, complete order unassigned"))
    check("The amplified library duplex pairs the linker junction and retained lesion base",
          ([part.top for part in final.strands["PCR reciprocal copy"].segs[1:3]],
           final.strands["tagged native strand"].partner),
          (["R", "A"], None))
    check.report()
