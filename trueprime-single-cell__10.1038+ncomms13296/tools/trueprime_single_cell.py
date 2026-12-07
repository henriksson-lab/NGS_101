"""Source-owned TruePrime Single Cell WGA workflow from Picher 2016."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[1] / "lib")]

from batch_page import render
from chemdraw import Construct, Scene, Segment
from checks import Check
from protocol_model import molecule, role
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceItem, StepKind, Terminal)


PAGE_FILE = "trueprime-single-cell.html"
TITLE = "TruePrime Single Cell WGA"
NOTES = "01_trueprime_single_cell.html"
SOURCE = '<a href="https://doi.org/10.1038/ncomms13296">Picher et al., <i>Nature Communications</i> (2016)</a>.'
SUMMARY = ("An intact HEK293 cell is lysed in Buffer L2, neutralized, then TthPrimPol makes short DNA primers "
           "that phi29 polymerase extends by strand displacement.")
CAVEAT = ("The model follows Picher et al., Methods ‘Single-cell WGA’: 10 min on ice with L2, then "
          "3 or 6 h amplification at 30 °C. The inferred priming diagram shows a local "
          "paired interval of schematic width. The contemporaneous SYGNIS "
          "<a href=\"https://www.pacificscience.co.th/userfiles2/fckeditor/121912/file/Sygnis-TruePrime-Single-Cell-WGA-Handbook(1).pdf\"><i>TruePrime Single Cell WGA Kit v2.0 Handbook</i></a>, "
          "p. 11, instead gives 5 min at room temperature plus 1 min at 95 °C "
          "after L2, then 3 h with 6 h optional. The paper does not state which handbook revision "
          "was used, so the difference remains unresolved. The downstream NEBNext kit and adapter "
          "sequence are not resolved in this model. The <a href=\"../trueprime__10.1038+ncomms13296/trueprime.html\">purified-DNA WGA branch</a> "
          "starts instead with Buffer D alkaline denaturation.")
FINAL_LIBRARY = Construct([role("TruePrime-amplified single-cell genomic DNA")],
                          name="single-cell WGA product")
FINAL_CAPTION = "Amplified single-cell genomic DNA, before sequencing adapters."
SEQ_PRIMERS = ()
READ_LENGTHS = None
SEQUENCING_INTRO = ""
SEQUENCING_ENDING = "The paper reports ethanol precipitation, Covaris fragmentation, NEBNext library preparation and paired-end HiSeq 2500 v4 sequencing (125 bp reads) at GATC Biotech."
SEQUENCING_UNAVAILABLE = "The NEBNext kit generation, adapter bases and sequencing-primer landing sites are unresolved."


def oligos():
    return ()


# Source-owned Picher 2016 amplification and downstream experiment.
def add_amplification(graph, template, *, authority: str, duration: str):
    """Prime exposed DNA de novo, then extend it by strand displacement."""
    primpol = graph.input("tth_primpol", "TthPrimPol (Enzyme 1)", MaterialKind.CATALYST)
    phi29 = graph.input("phi29", "phi29 DNA polymerase (Enzyme 2)", MaterialKind.CATALYST)
    nucleotides = graph.input("wga_dntps", "dNTPs in the shared WGA reaction mix",
                              MaterialKind.MOLECULAR)
    water = graph.input("wga_water", "Water in the WGA mix", MaterialKind.CONDITION)
    buffer = graph.input("wga_buffer", "TruePrime reaction buffer", MaterialKind.CONDITION)
    combined = graph.product("wga_reaction_input", "Neutralized lysate with the complete WGA mix",
                             MaterialKind.MOLECULAR, state=template.state)
    graph.react("add_wga_mix", "Add the complete WGA mix to the neutralized lysate",
                StepKind.GENERIC,
                ((template, InputRole.TEMPLATE), (water, InputRole.CONDITION),
                 (buffer, InputRole.CONDITION), (nucleotides, InputRole.STRUCTURAL),
                 (primpol, InputRole.CATALYST), (phi29, InputRole.CATALYST)),
                (combined,), changes_molecule=False, source=authority)
    site = Segment("genomic priming interval", "N" * 8, placeholder=True,
                   note="Schematic width; native site and primer length are unassigned")
    primer = Segment("new DNA primer", "N" * len(site.top), placeholder=True)
    priming_view = Scene()
    priming_view.strand("exposed genomic DNA", [site], label="INFERRED representative local template interval")
    priming_view.anneal("de novo primer", [primer], to="exposed genomic DNA",
                        pair=(primer.name, site.name))
    priming_view.note("de novo primer", "Other genomic sites and unconsumed dNTPs remain in the reaction.")
    primed = graph.product(
        "primed", "templates bearing de novo short DNA primers in the same reaction mix",
        MaterialKind.MOLECULAR, state=priming_view, inferred=True,
    )
    graph.react("prime", "Synthesize short DNA primers directly from dNTPs",
                StepKind.EXTENSION,
                ((combined, InputRole.TEMPLATE), (primpol, InputRole.CATALYST),
                 (nucleotides, InputRole.STRUCTURAL)),
                (primed,), source=authority)
    amplified = graph.product(
        "amplified", "branched multiple-displacement WGA product",
        MaterialKind.MOLECULAR,
        state=molecule("TruePrime-amplified genomic DNA", (
            role("long genomic copies"), role("displaced single strands"))),
    )
    graph.react("amplify", f"Reprime and extend by strand displacement at 30 °C for {duration}",
                StepKind.EXTENSION,
                ((primed, InputRole.TEMPLATE), (nucleotides, InputRole.STRUCTURAL),
                 (primpol, InputRole.CATALYST),
                 (phi29, InputRole.CATALYST)),
                (amplified,), source=authority)
    heat = graph.input("inactivation_condition", "65 °C for 10 min", MaterialKind.CONDITION)
    product = graph.product(
        "inactivated_wga", "TruePrime-amplified genomic DNA after phi29 inactivation",
        MaterialKind.MOLECULAR, state=amplified.state)
    graph.react("inactivate", "Inactivate phi29 at 65 °C for 10 min",
                StepKind.THERMAL_TREATMENT,
                ((amplified, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (product,), source=authority)
    return product


def add_reported_sequencing(graph, amplified, *, authority: str):
    """Methods 'Sequencing': precipitation, Covaris and NEBNext at GATC; unknown oligos stay unassigned."""
    seq_src = authority + " Methods, Sequencing"
    ethanol = graph.input("ethanol_precipitation", "ethanol precipitation (conditions not reported)",
                          MaterialKind.SELECTION, source=seq_src)
    precipitated = graph.product("precipitated_wga", "ethanol-precipitated TruePrime-amplified DNA",
                                 MaterialKind.MOLECULAR, state=amplified.state, source=seq_src)
    supernatant = graph.product("precipitation_supernatant",
                                "ethanol supernatant (buffer components, unincorporated dNTPs)",
                                MaterialKind.WASTE, inferred=True, source=seq_src)
    graph.react("precipitate", "Ethanol-precipitate the amplified DNA", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (ethanol, InputRole.SELECTION)),
                (precipitated, supernatant), changes_molecule=False, source=seq_src)
    graph.discard(supernatant, "supernatant removed from the DNA pellet")
    condition = graph.input("fragmentation_condition", "Covaris shearing (settings not reported)",
                            MaterialKind.CONDITION, source=seq_src)
    fragments = graph.product("fragments", "Covaris-fragmented TruePrime-amplified DNA",
                              MaterialKind.MOLECULAR,
                              state=Scene.duplex(
                                  [Segment("Amplified genomic DNA interior", "X" * 24, placeholder=True)],
                                  label="Representative duplex fragment; physical ends unresolved"),
                              source=seq_src)
    graph.react("fragment", "Fragment the amplified DNA (Covaris) at GATC Biotech",
                StepKind.FRAGMENTATION,
                ((precipitated, InputRole.TEMPLATE), (condition, InputRole.CONDITION)),
                (fragments,), source=seq_src)
    library_view = Scene.duplex(
        fragments.state.strands["top"].segs,
        label="INFERRED — retained amplified DNA interior in the library",
    )
    library_view.note("top", "Library-facing junctions are outside the assigned window. "
                      "The vendor kit and occupied ends remain unresolved.")
    library = graph.product("sequencing_library", "NEBNext library with unresolved kit identity",
                            MaterialKind.LIBRARY, state=library_view, inferred=True, source=seq_src)
    graph.react("library_prep", "Prepare the reported NEBNext sequencing library",
                StepKind.MAGIC, ((fragments, InputRole.TEMPLATE),), (library,),
                reason="The selected Picher Methods name NEBNext at GATC Biotech. Deleye et al. "
                       "(2016, srep31825) uses NEBNext Ultra and a distinct TruSeq PCR-free route "
                       "for independent TruePrime specimens at another facility. The GATC kit "
                       "catalogue code, library primer stocks and adapter geometry remain open.",
                source=seq_src)
    graph.add_source_item(SourceItem(
        "gatc_library_preparation",
        "GATC Biotech's study-specific NEBNext kit, library oligos and reaction boundaries",
        seq_src + ". The exact GATC service/purchase record or run-specific original library "
        "preparation sheet is needed to assign the NEBNext generation and local exceptions."))
    instrument = graph.input("sequencer", "GATC Biotech Illumina HiSeq 2500 v4",
                             MaterialKind.CONDITION, source=seq_src)
    submitted = graph.product("submitted_library", "NEBNext library at paired-end acquisition",
                              MaterialKind.LIBRARY, state=library.state)
    graph.react("submit_library", "Send the NEBNext library to HiSeq acquisition",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=seq_src)
    graph.declare_reviewed_scope(("sequencer", "submit_library", "submitted_library"), seq_src)
    graph.sequence(submitted, SequencingPlan(
        acquired_roles=("Read 1", "Read 2"), read_lengths={"Read 1": 125, "Read 2": 125},
        limitation=("The article reports paired 125-base reads on HiSeq 2500 v4. "
                    "The matched TruePrime run SRR4159313 reports paired reads and a mean "
                    "of 250 deposited bases per spot. The NEBNext kit version, adapter "
                    "bases and primer sites remain unresolved.")))
    return submitted


def protocol_graph() -> ProtocolGraph:
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    preparation = SOURCE + " Methods, Single-cell WGA"
    culture = graph.input("cultured_cells", "Cultured HEK293 cells", MaterialKind.BIOLOGICAL,
                          primary=True)
    pbs = graph.input("cell_pbs", "1× PBS for washing and dilution", MaterialKind.CONDITION)
    rinsed = graph.product("rinsed_cells", "PBS-washed HEK293 cells", MaterialKind.BIOLOGICAL)
    first_wash = graph.product("initial_pbs_waste", "Removed initial PBS wash", MaterialKind.WASTE)
    graph.react("rinse_cells", "Rinse the HEK293 cells in PBS", StepKind.CLEANUP,
                ((culture, InputRole.TEMPLATE), (pbs, InputRole.CONDITION)),
                (rinsed, first_wash), source=preparation, changes_molecule=False)
    graph.discard(first_wash, "The initial rinse leaves the cells for detachment.")
    trypsin = graph.input("cell_trypsin", "Trypsin-EDTA", MaterialKind.CATALYST)
    suspended = graph.product("detached_cells", "Detached cells in the preparation",
                              MaterialKind.BIOLOGICAL)
    graph.react("detach_cells", "Detach cells with trypsin-EDTA", StepKind.DIGESTION,
                ((rinsed, InputRole.TEMPLATE), (trypsin, InputRole.CATALYST)),
                (suspended,), source=preparation)
    medium = graph.input("cell_resuspension_medium", "Culture medium for resuspension",
                         MaterialKind.CONDITION)
    pellet = graph.product("cell_pellet", "Cell pellet after resuspension in medium and spinning down",
                           MaterialKind.BIOLOGICAL)
    spent_medium = graph.product("removed_cell_medium", "Removed culture medium", MaterialKind.WASTE)
    graph.react("pellet_detached_cells", "Resuspend in culture medium and pellet the cells",
                StepKind.CLEANUP, ((suspended, InputRole.TEMPLATE), (medium, InputRole.CONDITION)),
                (pellet, spent_medium), changes_molecule=False, source=preparation)
    graph.discard(spent_medium, "The cell pellet is retained for the PBS wash.")
    washed = graph.product("washed_cell_suspension", "PBS-washed cell suspension",
                           MaterialKind.BIOLOGICAL)
    wash_waste = graph.product("cell_pellet_waste", "Removed PBS wash liquid", MaterialKind.WASTE)
    graph.react("wash_detached_cells", "Wash the recovered cells with PBS", StepKind.CLEANUP,
                ((pellet, InputRole.TEMPLATE), (pbs, InputRole.CONDITION)), (washed, wash_waste),
                changes_molecule=False, source=preparation)
    graph.discard(wash_waste, "Removed while the cells are retained.")
    graph.declare_reviewed_scope(("pellet_detached_cells",), preparation)
    diluted = graph.product("diluted_cells", "Counted, diluted cell suspension for dispensing",
                            MaterialKind.BIOLOGICAL)
    graph.react("prepare_cell_dilution", "Serially dilute in PBS, count cells and adjust the suspension",
                StepKind.GENERIC, ((washed, InputRole.TEMPLATE), (pbs, InputRole.CONDITION)),
                (diluted,), changes_molecule=False, source=preparation)
    inspection = graph.input("cell_inspection", "Visual inspection of the dispensed wells",
                             MaterialKind.CONDITION)
    dispensed = graph.product("dispensed_cells", "Separate clear-well allocations of the diluted cells",
                              MaterialKind.BIOLOGICAL)
    graph.react("dispense_cells", "Dispense the counted suspension into 2.5 µL wells",
                StepKind.GENERIC, ((diluted, InputRole.TEMPLATE),), (dispensed,),
                source=preparation, changes_molecule=False)
    graph.declare_reviewed_scope(("dispense_cells",), preparation)
    cell = graph.product("single_cell", "Visually inspected single HEK293 cell in 2.5 µl PBS",
                         MaterialKind.BIOLOGICAL,
                         state=molecule("intact HEK293 cell", (role("genomic DNA in intact cell"),)))
    other = graph.product("other_cell_allocations", "Material outside the illustrated single-cell well",
                          MaterialKind.BIOLOGICAL)
    graph.react("allocate_single_cell", "Select an inspected single-cell well for lysis",
                StepKind.SAMPLING,
                ((dispensed, InputRole.TEMPLATE), (inspection, InputRole.CONDITION)),
                (cell, other), source=preparation, changes_molecule=False)
    graph.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED,
                                 "The schematic follows one selected well."))
    l2 = graph.input("buffer_l2", "2.5 µl lysis Buffer L2", MaterialKind.CONDITION)
    lysate = graph.product("cell_lysate", "lysed single cell", MaterialKind.MOLECULAR,
                           state=molecule("single-cell lysate", (role("released genomic DNA"),)))
    graph.react("lyse", "Lyse the cell for 10 min on ice with Buffer L2",
                StepKind.EXTRACTION,
                ((cell, InputRole.TEMPLATE), (l2, InputRole.CONDITION)), (lysate,), source=SOURCE)
    neutralizer = graph.input("buffer_n", "2.5 µl neutralization Buffer N", MaterialKind.CONDITION)
    template = graph.product("neutralized_template", "neutralized single-cell DNA",
                             MaterialKind.MOLECULAR,
                             state=molecule("neutralized cell lysate", (role("exposed genomic template"),)))
    graph.react("neutralize", "Neutralize the lysate with Buffer N",
                StepKind.QUENCHING,
                ((lysate, InputRole.TEMPLATE), (neutralizer, InputRole.CONDITION)),
                (template,), source=SOURCE)
    amplified = add_amplification(graph, template, authority=preparation, duration="3 or 6 h")
    add_reported_sequencing(graph, amplified, authority=SOURCE)
    graph.declare_reviewed_scope([
        "cultured_cells", "cell_pbs", "rinse_cells", "cell_trypsin", "detach_cells",
        "cell_resuspension_medium", "wash_detached_cells", "prepare_cell_dilution",
        "cell_inspection", "allocate_single_cell", "buffer_l2", "lyse", "buffer_n", "neutralize",
        "tth_primpol", "wga_dntps", "wga_water", "wga_buffer", "add_wga_mix", "prime", "phi29", "amplify", "inactivation_condition", "inactivate",
        "ethanol_precipitation", "precipitate", "precipitated_wga", "precipitation_supernatant", "fragmentation_condition",
        "fragment", "library_prep",
        "sequencing_library"], SOURCE)
    return graph


def render_page():
    return render(sys.modules[__name__], private_preview=True)


def selftest():
    c = Check()
    graph = protocol_graph()
    c("single-cell input and L2 lysis, without purified-DNA Buffer D",
      ("single_cell" in graph.materials, "buffer_l2" in graph.materials,
       "denaturation_condition" in graph.materials), (True, True, False))
    c("Unresolved GATC library preparation blocks publication",
      any("gatc_library_preparation" in problem for problem in graph.publication_problems()))
    c.report()
