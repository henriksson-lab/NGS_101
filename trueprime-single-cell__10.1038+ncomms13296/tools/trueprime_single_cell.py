"""Source-owned TruePrime Single Cell WGA workflow from Picher 2016."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[1] / "lib")]

from chemdraw import feature, MolecularState, Workflow, Construct, Scene, Segment, revcomp, workflow_from_protocol_graph, workflow_panel
from checks import Check
from illumina import P7, P7_RC, TRUSEQ_P5_FULL, TRUSEQ_READ1, TRUSEQ_READ2
from adapter_ligation import reported_adapter_end
from endprep import dA_tailed_scene, ligation_product_scene, repair_and_dA_tail
from pcr import PCRGeometry
from protocol_model import molecule, role
from protocol_graph import (DepositedReadLayout, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceCoverage, SourceDiscrepancy, SourceItem, StepKind, Terminal, AnnotationSlot)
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
NEB_LIBRARY = "NEBNext DNA library preparation (study kit generation unnamed; standard workflow, inferred)"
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
    insert = fragments.state.strands["top"].segs
    end_mix = graph.input("nebnext_end_prep", "NEBNext end repair and dA-tailing enzymes",
                          MaterialKind.CATALYST, inferred=True, source=NEB_LIBRARY)
    tailed = graph.product("tailed_fragments", "End-repaired, 5′-phosphorylated, dA-tailed fragments",
                           MaterialKind.MOLECULAR, inferred=True, source=NEB_LIBRARY,
                           state=dA_tailed_scene(repair_and_dA_tail(Construct(insert), inferred=True),
                                                 label="INFERRED — dA-tailed fragment"))
    graph.react("end_prep", "INFERRED — repair the fragment ends and add one 3′ dA",
                StepKind.END_REPAIR, ((fragments, InputRole.TEMPLATE), (end_mix, InputRole.CATALYST)),
                (tailed,), source=NEB_LIBRARY)
    stem = Segment("NEBNext adapter paired stem", TRUSEQ_P5_FULL[-13:-1], inferred=True)
    d_t = Segment("Adapter 3′ dT", "T", inferred=True)
    d_a = tailed.state.strands["top"].segs[-1]
    opposite = Segment("NEBNext adapter paired stem (opposite end)", revcomp(TRUSEQ_READ2)[1:13],
                       inferred=True)
    window = ligation_product_scene(Construct((stem, d_t, *insert, d_a, opposite)), insert[0].name,
                                    d_a.name, label="INFERRED — NEBNext adapter stems joined to the fragment")
    window.note("top", "Window on the paired adapter stems; the hairpin loops lie outside.")
    geometry = reported_adapter_end(
        "NEBNext hairpin adapter", kind="cohesive", polarity="3-prime", terminal_sequence="T",
        substrate_scenes=(tailed.state,), inferred=True,
        statement="NEBNext adapters carry a 3′ dT that pairs with the fragment dA.")
    adapter = graph.input("nebnext_adapter", "NEBNext hairpin adapter (uracil in the loop)",
                          MaterialKind.ADAPTER, state=geometry.scenes[0], inferred=True, source=NEB_REFERENCE)
    ligase = graph.input("nebnext_ligase", "NEBNext ligation enzyme mix", MaterialKind.CATALYST,
                         inferred=True, source=NEB_LIBRARY)
    ligated = graph.product("ligated_fragments", "Adapter-ligated fragments", MaterialKind.MOLECULAR,
                            state=window, inferred=True, source=NEB_LIBRARY)
    graph.react("ligate", "INFERRED — ligate the NEBNext adapter to both dA ends", StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (ligated,), geometry=geometry, source=NEB_LIBRARY)
    user = graph.input("user_enzyme", "USER enzyme", MaterialKind.CATALYST, inferred=True,
                       source=NEB_REFERENCE)
    opened = graph.product("opened_fragments", "Adapter-ligated fragments with the loops cut",
                           MaterialKind.MOLECULAR, state=window, inferred=True, source=NEB_REFERENCE)
    graph.react("user", "INFERRED — cut the adapter loops at the uracil", StepKind.DIGESTION,
                ((ligated, InputRole.TEMPLATE), (user, InputRole.CATALYST)), (opened,),
                source=NEB_REFERENCE)
    universal = graph.input("universal_primer", "NEBNext Universal PCR Primer", MaterialKind.OLIGO,
                            state=Construct([Segment("NEBNext Universal PCR Primer", TRUSEQ_P5_FULL,
                                                     inferred=True)]), inferred=True, source=NEB_REFERENCE)
    index_feature = feature("trueprime.i7", "sample_index", "unknown")
    index_primer = graph.input("index_primer", "NEBNext index primer (member unassigned)", MaterialKind.OLIGO,
                               state=Construct([Segment("P7 arm", P7, inferred=True),
                                                Segment("i7 index (unassigned)", "N" * 6, placeholder=True,
                                                        inferred=True, feature=index_feature),
                                                Segment("Read 2 arm", TRUSEQ_READ2, inferred=True)]),
                               inferred=True, source=NEB_REFERENCE)
    polymerase = graph.input("library_pcr_mix", "NEBNext high-fidelity PCR master mix",
                             MaterialKind.CATALYST, inferred=True, source=NEB_LIBRARY)
    reference = Construct([
        Segment("P5 and Read 1 arm", TRUSEQ_P5_FULL[:-13], inferred=True),
        stem, d_t, *insert, d_a, opposite,
        Segment("Read 2 arm", revcomp(TRUSEQ_READ2)[13:], inferred=True),
        Segment("i7 index (unassigned)", "N" * 6, placeholder=True, inferred=True, feature=index_feature),
        Segment("P7 arm", P7_RC, inferred=True),
    ], name="INFERRED — NEBNext genomic library")
    library_view = Scene.duplex(list(reference), label="INFERRED — NEBNext single-index library")
    amplified = graph.product("amplified_library", "Indexed NEBNext library after PCR",
                              MaterialKind.MOLECULAR, state=library_view, chemical_state=reference,
                              inferred=True, source=NEB_LIBRARY)
    graph.react("library_pcr", "INFERRED — PCR adds P5, P7 and the sample index", StepKind.PCR,
                ((opened, InputRole.TEMPLATE), (universal, InputRole.STRUCTURAL),
                 (index_primer, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (amplified,), source=NEB_LIBRARY,
                geometry=PCRGeometry.unavailable(opened.state, reason=(
                    "The opened adapter arms lie outside the drawn stem window; the primers pair with "
                    "those arms in the standard NEBNext design.")))
    beads = graph.input("library_beads", "Bead cleanup of the amplified library", MaterialKind.SELECTION,
                        inferred=True, source=NEB_LIBRARY)
    library = graph.product("sequencing_library", "NEBNext library (standard chemistry, inferred)",
                            MaterialKind.LIBRARY, state=library_view, chemical_state=reference,
                            inferred=True, source=seq_src)
    removed = graph.product("library_cleanup_waste", "Removed primers and cleanup liquid", MaterialKind.WASTE)
    graph.react("library_cleanup", "INFERRED — recover the amplified library", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (library, removed),
                changes_molecule=False, source=NEB_LIBRARY)
    graph.discard(removed, "Removed during the library cleanup.")
    graph.declare_reviewed_scope(("nebnext_end_prep", "end_prep", "nebnext_adapter", "nebnext_ligase",
                                  "ligate", "user_enzyme", "user", "universal_primer", "index_primer",
                                  "library_pcr_mix", "library_pcr", "library_beads", "library_cleanup"),
                                 NEB_LIBRARY + "; " + NEB_REFERENCE)
    graph.add_source_item(SourceItem(
        "gatc_library_preparation",
        "GATC Biotech's study-specific NEBNext kit, library oligos and reaction boundaries",
        seq_src + ". The exact GATC service/purchase record or run-specific original library "
        "preparation sheet is needed to assign the NEBNext generation and local exceptions."))
    graph.cover_source_item(SourceCoverage(
        "gatc_library_preparation", "modelled", "sequencing_library",
        reason="Reviewed 2026-12-20 under the standard-vendor-chemistry rule: the Methods name NEBNext "
               "library preparation at GATC Biotech; the NEBNext hairpin adapter, USER cleavage, Universal "
               "and index PCR primers are standard vendor chemistry drawn as inferred from NEB E7335 v3.1 "
               "with the kit family named. No GATC service record is needed; the index member stays unassigned."))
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
        library=reference, primers=tuple(sp.TRUSEQ[key] for key in ("R1", "I1", "R2")),
        acquired_roles=("Read 1", "Read 2"), unassigned_roles=("Index 1 (i7)",),
        read_lengths={"Read 1": 125, "Read 2": 125},
        deposited_reads=(TRUEPRIME_ARCHIVE,),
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
    graph.annotate(SourceDiscrepancy(
        "lyse", "Lysis temperature differs between the paper and the kit handbook",
        (SourceClaim("Picher et al. 2016, Methods, Single-cell WGA", "Buffer L2 lysis for 10 min on ice."),
         SourceClaim("SYGNIS TruePrime Single Cell WGA Handbook, version 2.0",
                     "Buffer L2 for 5 min at room temperature, then 1 min at 95 °C (section B.3).")),
        model_choice="The graph follows the paper's lysis on ice.",
        evidence="The paper describes the preparation it sequenced; the handbook revision it used is not stated.",
        uncertainty="Whether the handbook version 2.0 conditions postdate the study kit.",
        slot=AnnotationSlot.AFTER_WORKFLOW))
    add_reported_sequencing(graph, amplified, authority=SOURCE)
    graph.declare_reviewed_scope([
        "cultured_cells", "cell_pbs", "rinse_cells", "cell_trypsin", "detach_cells",
        "cell_resuspension_medium", "wash_detached_cells", "prepare_cell_dilution",
        "cell_inspection", "allocate_single_cell", "buffer_l2", "lyse", "buffer_n", "neutralize",
        "tth_primpol", "wga_dntps", "wga_water", "wga_buffer", "add_wga_mix", "prime", "phi29", "amplify", "inactivation_condition", "inactivate",
        "ethanol_precipitation", "precipitate", "precipitated_wga", "precipitation_supernatant", "fragmentation_condition",
        "fragment"], SOURCE)
    return graph


def render_page():
    from page import head, info
    from protocol_views import assemble_page, SequencingReadout, SourceRead

    graph = protocol_graph()
    graph.require_publishable()
    wga = workflow_from_protocol_graph(
        graph, "fragments", stop_steps=frozenset({"add_wga_mix"}),
        omit_unchanged=frozenset({"precipitate"}),
    )
    start = graph.materials["tailed_fragments"]
    route = Workflow(MolecularState("dA-tailed fragment of the amplified genome",
                                    tuple(start.state.rows())), track_graph=False)
    for key, action, note in (
        ("ligated_fragments", "Join the NEBNext adapter to both fragment ends",
         "INFERRED — the adapter 3′ dT meets the fragment 3′ dA. The window shows the paired adapter stems."),
        ("opened_fragments", "Cut the adapter loops at the uracil",
         "INFERRED — USER enzyme opens each hairpin loop outside the window, leaving two adapter arms."),
        ("sequencing_library", "Add P5, P7 and the sample index by PCR",
         "INFERRED — the Universal and index primers extend the arms to the full library."),
    ):
        route.react(action, graph.materials[key].state.rows(), name=action, note=note)
    return assemble_page(graph, (
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        '<p>TruePrime makes DNA primers on the genome of one HEK293 cell with the primase-polymerase '
        'TthPrimPol, and phi29 polymerase copies the genome by strand displacement. The amplified DNA '
        'is sheared and made into a paired-end whole-genome library. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        f'<p>{SOURCE}</p>',
        info('INFERRED — the study names NEBNext library preparation at GATC Biotech. The adapter, '
             'USER cleavage and PCR primers are standard NEBNext chemistry (NEB E7335 oligo manual); '
             'the kit generation and sample-index member are unassigned.'),
        '<details><summary>Primer synthesis and strand-displacement amplification</summary>',
        workflow_panel(wga), '</details>',
        '<h2>From the amplified genome to the sequencing library</h2>',
        '<p>The amplified DNA is ethanol-precipitated and sheared with a Covaris instrument; each '
        'fragment is end-repaired and dA-tailed before adapter ligation.</p>',
        workflow_panel(route),
        '<details><summary>Single-cell isolation, lysis and complete preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "submitted_library")), '</details>',
        SequencingReadout(
            "submitted_library",
            caption="INFERRED — NEBNext library with read and index primer contacts.",
            note="Each read pair maps both ends of one amplified HEK293 genomic fragment.",
            reads=(SourceRead("Read 1", 125, "One end of the copied genomic fragment", "include"),
                   SourceRead("Read 2", 125, "Opposite end of the copied fragment", "include"))),
        AnnotationSlot.AFTER_WORKFLOW,
        f'<p class="research-notes"><a href="{NOTES}">Research notes</a></p></main>',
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
    c("Selected route is publishable", graph.publication_problems(), [])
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
