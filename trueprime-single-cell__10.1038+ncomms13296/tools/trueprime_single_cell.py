"""Source-owned TruePrime Single Cell WGA workflow from Picher 2016."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[1] / "lib")]

from chemdraw import Construct, Scene, Segment, revcomp, workflow_from_protocol_graph, workflow_panel
from checks import Check
from illumina import TRUSEQ_READ1, TRUSEQ_READ2
from protocol_model import molecule, role
from protocol_graph import (DepositedReadLayout, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceItem, StepKind, Terminal)
import seqprimers as sp


PAGE_FILE = "trueprime-single-cell.html"
TITLE = "TruePrime Single Cell WGA"
NOTES = "01_trueprime_single_cell.html"
SOURCE = '<a href="https://doi.org/10.1038/ncomms13296">Picher et al., <i>Nature Communications</i> (2016)</a>.'
HANDBOOK = ('The paper describes L2 incubation on ice. The SYGNIS '
            '<a href="https://www.pacificscience.co.th/userfiles2/fckeditor/121912/file/Sygnis-TruePrime-Single-Cell-WGA-Handbook(1).pdf">'
            'version 2.0 handbook</a> describes room-temperature and heated lysis. '
            'The study does not identify its handbook revision.')
NEB_REFERENCE = "NEB E7335 oligo manual, v3.1 (April 2016), pp. 2, 5 and 7–8"
NEB_PRIMERS = (
    sp.SeqPrimer("Read 1", "Compatible NEBNext Read 1 footprint", TRUSEQ_READ1, source=NEB_REFERENCE),
    sp.SeqPrimer("Read 2", "Compatible NEBNext Read 2 footprint", TRUSEQ_READ2, source=NEB_REFERENCE),
)
TRUEPRIME_ARCHIVE = DepositedReadLayout(
    "SRR4159313", (("Read 1", 125), ("Read 2", 125)),
    "https://www.ncbi.nlm.nih.gov/sra/SRR4159313",
)


# Source-owned Picher 2016 amplification and downstream experiment.
def add_amplification(graph, template, *, authority: str):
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
                 (buffer, InputRole.CONDITION), (nucleotides, InputRole.NUCLEOTIDES),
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
                 (nucleotides, InputRole.NUCLEOTIDES)),
                (primed,), source=authority)
    span = Segment("Adjacent genomic template", "N" * 16, placeholder=True)
    daughter = Segment("New strand-displacement copy", "N" * len(span), placeholder=True)
    local_copy = Scene()
    local_copy.strand("template", [span, site], label="Representative genomic template window")
    local_copy.anneal("extended_primer", [primer, daughter], to="template",
                       pair=(primer.name, site.name), label="INFERRED — extended de novo primer")
    local_copy.note("extended_primer", "The view follows one daughter interval within branched WGA DNA.")
    amplified = graph.product(
        "amplified", "branched multiple-displacement WGA product",
        MaterialKind.MOLECULAR, state=local_copy, inferred=True,
    )
    graph.react("amplify", "Strand displacement extends the primer and exposes new template strands",
                StepKind.EXTENSION,
                ((primed, InputRole.TEMPLATE), (nucleotides, InputRole.NUCLEOTIDES),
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
    reference = Construct([
        Segment("NEBNext reference Read 1 arm", TRUSEQ_READ1, inferred=True),
        *fragments.state.strands["top"].segs,
        Segment("NEBNext reference Read 2 arm", revcomp(TRUSEQ_READ2), inferred=True),
    ], name="Conditional NEBNext genomic library interval")
    library_view = Scene.duplex(list(reference), label="INFERRED — compatible NEBNext library interval")
    library = graph.product("sequencing_library", "NEBNext library with unresolved kit identity",
                            MaterialKind.LIBRARY, state=library_view, chemical_state=reference,
                            inferred=True, source=seq_src)
    graph.react("library_prep", "INFERRED — the library carries compatible sequencing flanks",
                StepKind.MAGIC, ((fragments, InputRole.TEMPLATE),), (library,),
                reason="Picher names NEBNext at GATC Biotech. The conditional interval uses "
                       "compatible period NEB E7335 primer arms. The GATC kit catalogue code, "
                       "library primer stocks, junctions and index layout remain open.",
                source=seq_src)
    graph.add_source_item(SourceItem(
        "gatc_library_preparation",
        "GATC Biotech's study-specific NEBNext kit, library oligos and reaction boundaries",
        seq_src + ". The exact GATC service/purchase record or run-specific original library "
        "preparation sheet is needed to assign the NEBNext generation and local exceptions."))
    instrument = graph.input("sequencer", "GATC Biotech Illumina HiSeq 2500 v4",
                             MaterialKind.CONDITION, source=seq_src)
    submitted = graph.product("submitted_library", "NEBNext library at paired-end acquisition",
                              MaterialKind.LIBRARY, state=library.state, chemical_state=reference,
                              inferred=True)
    graph.react("submit_library", "Send the NEBNext library to HiSeq acquisition",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=seq_src)
    graph.declare_reviewed_scope(("sequencer", "submit_library", "submitted_library"), seq_src)
    graph.sequence(submitted, SequencingPlan(
        acquired_roles=("Read 1", "Read 2"), read_lengths={"Read 1": 125, "Read 2": 125},
        deposited_reads=(TRUEPRIME_ARCHIVE,),
        read_uses={"Read 1": "Map one end of the amplified HEK293 genomic fragment",
                   "Read 2": "Map the opposite end of the fragment"},
        limitation=("The article reports paired 125-base reads on HiSeq 2500 v4. "
                    "The matched TruePrime run SRR4159313 stores two fixed 125-base reads per spot. "
                    "The exact NEBNext kit, occupied primer sites and index acquisition remain open.")))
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
    amplified = add_amplification(graph, template, authority=preparation)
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
    from page import head

    graph = protocol_graph()
    library = graph.materials["submitted_library"].chemical_state
    plan = graph.sequencing["submitted_library"]
    route = workflow_from_protocol_graph(
        graph, "sequencing_library", stop_steps=frozenset({"add_wga_mix"}),
        omit_unchanged=frozenset({"precipitate"}),
    )
    return "\n".join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        f'<p><a href="{NOTES}">Research notes</a> · {SOURCE}</p>',
        '<p>TruePrime makes DNA primers on the genome of one HEK293 cell. '
        'The amplified fragments supply a paired-end whole-genome library.</p>',
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table((
            sp.read_spec("Read 1", plan.read_lengths["Read 1"], "One end of the copied genomic fragment", "include"),
            sp.read_spec("Read 2", plan.read_lengths["Read 2"], "Opposite end of the copied fragment", "include"),
        ), plan.limitation),
        sp.diagram(library, NEB_PRIMERS, "INFERRED — read footprints in a compatible 2016 NEBNext library"),
        '<p>The period E7335 sheet supplies a compatible pair of library flanks. '
        'The study names the NEBNext family and leaves the exact library kit, '
        'native end junctions and index layout open.</p>',
        '<h2>From the neutralized single-cell DNA to the sequencing library</h2>',
        workflow_panel(route),
        '<details><summary>Single-cell isolation, lysis and complete preparation</summary>',
        '<p>' + HANDBOOK + ' The source gives a 3- or 6-hour amplification at 30 °C.</p>',
        workflow_panel(workflow_from_protocol_graph(graph, "submitted_library")), '</details>',
        '</main>',
    ))


def selftest():
    import re
    import xml.etree.ElementTree as ET
    from storage import sources_root

    c = Check()
    graph = protocol_graph()
    c("single-cell input and L2 lysis, without purified-DNA Buffer D",
      ("single_cell" in graph.materials, "buffer_l2" in graph.materials,
       "denaturation_condition" in graph.materials), (True, True, False))
    c("Unresolved GATC library preparation blocks publication",
      any("gatc_library_preparation" in problem for problem in graph.publication_problems()))
    c("The extension retains the same modeled de novo primer",
      graph.materials["amplified"].state.strands["extended_primer"].segs[0] is
      graph.materials["primed"].state.strands["de novo primer"].segs[0], True)
    c("The reference read footprints face into the retained Covaris fragment",
      tuple(sp.locate(graph.materials["submitted_library"].chemical_state, p).strand
            for p in NEB_PRIMERS), ("bottom", "top"))
    c("The experimental read lengths remain distinct from deposited statistics",
      graph.sequencing["submitted_library"].deposited_reads, (TRUEPRIME_ARCHIVE,))
    cache = sources_root() / HERE.parent.name
    sheet = cache / "manuale7335.pdf.txt"
    if sheet.is_file():
        original = sheet.read_text()
        orders = re.sub(r"[^A-Z]", "", original)
        c("The manufacturer oligo sheet independently prints both reference flanks",
          "Version 8.0_6/24" in original and all(p.seq in orders for p in NEB_PRIMERS), True)
    else:
        c.skip("Manufacturer oligo transcription", "cached NEB original unavailable")
    archive = cache / "sra-SRR4159313-full.xml"
    if archive.is_file():
        record = ET.parse(archive)
        run = record.find(".//RUN[@accession='SRR4159313']")
        c("The matched archive stores two fixed 125-base application reads",
          (record.findtext(".//INSTRUMENT_MODEL"), tuple(
              (row.get("average"), row.get("stdev")) for row in run.findall("Statistics/Read")
          )), ("Illumina HiSeq 2500", (("125", "0"), ("125", "0"))))
    else:
        c.skip("Matched archival read statistics", "cached SRA original unavailable")
    c.report()
