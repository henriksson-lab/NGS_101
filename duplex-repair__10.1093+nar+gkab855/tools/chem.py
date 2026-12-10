"""Protocol-owned source, oligos, workflow and reaction graph."""
from copy import deepcopy

from adapter_ligation import AdapterLigationGeometry
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, panel, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from page import head, info
from protocol_model import molecule, role
from pcr import PCRGeometry
from protocol_graph import (AnnotationSlot, DetailView, Disposition, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, SourceItem, StepKind, Terminal)
from protocol_views import render_annotations
from seqprimers import read_spec, read_spec_table

# Supplementary Figures S9–S10 report tag lengths for the capillary assays.
# The Clinical specimens Methods identify custom dual-index duplex-UMI adapters
# without establishing that those test adapters were the clinical orders.
_UMI_NOTE = ("The clinical adapters carry duplex UMIs. Exact position, bases, length and "
             "encoding remain unassigned for these orders.")


def _umi(side):
    return feature(f"duplex_umi_{side}", "umi", "unknown", note=_UMI_NOTE)


def _restricted_fill_in_duplex() -> Scene:
    scene = blunt_duplex_scene(REPAIRED_INSERT, label="Blunt repaired duplex after restricted fill-in")
    scene.note("top", "Residual internal nick locations are unassigned.")
    return scene


def workflow(graph: ProtocolGraph | None = None) -> Workflow:
    graph = protocol_graph() if graph is None else graph
    start = graph.materials["damaged_dna"]
    route = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, note in (
        ("excised_dna", "Excise damaged bases and trim unpaired ends", None),
        ("blunt_dna", "Blunt the duplex with restricted fill-in", "Short gaps and overhangs are filled."),
        ("sealed_dna", "Seal internal nicks before tailing", None),
        ("tailed_dna", "Add opposing 3′ dA tails", "The insert remains double-stranded."),
        ("ligation_cleanup_kept", "Attach custom duplex-UMI adapters",
         "Exact junction geometry remains open."),
        ("amplified_library", "Copy the adapter-bearing library",
         "The selected copy retains the paired insert and both adapter regions."),
        ("post_capture_amplified", "Amplify the DNA retained after two hybrid selections",
         "Selected genomic fragments enter the sequencing pool."),
    ):
        output = graph.materials[key]
        route.react(title, output.state.rows(), name=output.label, note=note)
    return route


FINAL_LIBRARY = Construct([
    role("custom left duplex-UMI adapter", tag="umi", molecular_feature=_umi("a")),
    role("repaired insert"),
    role("custom right duplex-UMI adapter", tag="umi", molecular_feature=_umi("b")),
], name="Duplex-Repair sequencing library")
SEQ_PRIMERS = ()
TITLE = 'Duplex-Repair — damage-aware end repair for duplex sequencing'
NOTES = '01_duplex_repair.html'
SOURCE = '<a href="https://doi.org/10.1093/nar/gkab855">Xiong et al., <i>Nucleic Acids Research</i> (2022)</a>.'
SUMMARY = 'Lesion excision, controlled blunting, nick sealing and dATP-only tailing are separated to minimize copying of one-strand damage into an apparent duplex mutation.'
CAVEAT = ('The repaired duplex has paired unknown insert bases and one 3′ dA tail at each end. '
          'INFERRED — the ligation detail shows how 5′-deadenylase can recover a 5′ phosphate '
          'from an abortive ligation intermediate. The separate conversion assay shows inferred '
          'local primer footprints. The clinical adapter orders, UMI positions '
          'and library-PCR binding sites remain open.')
FINAL_CAPTION = 'Published roles of the custom duplex-UMI library; exact adapter bases are unavailable.'
READ_LENGTHS = None
SEQUENCING_INTRO = ''
SEQUENCING_ENDING = 'After two rounds of hybrid selection and amplification, the authors sequenced custom duplex-UMI libraries on a HiSeq 2500 rapid run (100 bp paired-end) or HiSeq X (151 bp paired-end).'
SEQUENCING_UNAVAILABLE = 'The custom dual-index duplex-UMI adapter and clinical-library primer orders remain unresolved.'
def oligos():
    return ()

REPAIRED_INSERT = Construct([Segment("unassigned repaired duplex interior", "X" * 24,
                                     placeholder=True)])

# Published Supplementary Text, Quantification of library conversion efficiency by ddPCR.
DDPCR_ASSAY_PRIMERS = ("CACTCTTTCCCTACACGACG", "AGTTCAGACGTGTGCTCTTC")
DEADENYLASE_SOURCE = "https://www.neb.com/en-us/products/m0331-5-deadenylase"


def _deadenylation_reference(tailed):
    """Illustrate M0331 chemistry at one possible end of the actual tailed DNA."""
    before = deepcopy(tailed)
    before.strands["top"].mod5 = "App"
    before.note("top", "Possible adenylated 5′ end during ligation, with the opposite terminal dA preserved.")
    after = deepcopy(tailed)
    after.strands["top"].mod5 = "P"
    after.note("top", "AMP release leaves this terminal phosphate on the same tailed fragment.")
    return before, after


def ddpcr_contact_scene(index):
    """Illustrate one inferred local target footprint of the conversion assay."""
    sequence = DDPCR_ASSAY_PRIMERS[index - 1]
    scene = Scene()
    primer = Segment(f"Published assay primer {index}", sequence)
    site = Segment(f"Inferred complementary footprint {index}", revcomp(sequence), inferred=True)
    scene.strand("primer", [primer])
    scene.anneal("footprint", [site], to="primer", pair=(site.name, primer.name))
    return scene


def _ddpcr_assay_panel():
    return "".join(
        panel(ddpcr_contact_scene(i).rows(),
              caption=f"INFERRED — local contact for published ddPCR primer {i}. "
                      "Placement on the full adapter is unassigned.")
        for i in (1, 2)
    )


TOPOLOGY_PANELS = (("Library conversion assay (separate ddPCR experiment)", _ddpcr_assay_panel()),)


def _cleanup(graph, ident, label, material, kept_label, reviewed, *, state=None):
    """A source-named AMPure cleanup; the article does not itemize removed species."""
    beads = graph.input(ident + "_beads", "Ampure beads", MaterialKind.SELECTION)
    kept = graph.product(ident + "_kept", kept_label, MaterialKind.MOLECULAR,
                         state=material.state if state is None else state)
    waste = graph.product(ident + "_waste", "Bead supernatant and washes", MaterialKind.WASTE)
    graph.react(ident, label, StepKind.CLEANUP,
                ((material, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (kept, waste), changes_molecule=False)
    graph.discard(waste, "Removed from the bead-bound DNA; the source does not list the removed species.")
    reviewed.extend((beads.id, ident, kept.id, waste.id))
    return kept


def protocol_graph():
    source = "Xiong et al., Nucleic Acids Research (2022); doi:10.1093/nar/gkab855"
    graph = ProtocolGraph("Duplex-Repair", authority=source)
    reviewed = []
    damaged_view = Scene.duplex(list(REPAIRED_INSERT), label="Paired region of damaged input DNA")
    damaged_view.note("top", "Lesion positions, nicks and ragged ends are unassigned.")
    damaged = graph.input(
        "damaged_dna", "10–20 ng cfDNA or sheared FFPE/buffy-coat gDNA (damaged or nicked duplexes)",
        MaterialKind.BIOLOGICAL, state=damaged_view, primary=True)
    lesion_enzymes = graph.input(
        "lesion_enzymes", "EndoIV/Fpg/UDG/T4-PDG/EndoVIII/ExoVII cocktail in NEBuffer 2 + BSA, 37°C 30 min",
        MaterialKind.CATALYST)
    excised_view = Scene.duplex(list(REPAIRED_INSERT), label="Paired region after lesion excision")
    excised_view.note("top", "Short gaps and trimmed overhang coordinates are unassigned.")
    excised = graph.product(
        "excised_dna", "lesion-excised duplex with trimmed overhangs",
        MaterialKind.MOLECULAR, state=excised_view)
    graph.react(
        "lesion_excision", "Step 1: excise damaged bases and remove single-stranded overhangs",
        StepKind.CHEMICAL_CONVERSION,
        ((damaged, InputRole.TEMPLATE), (lesion_enzymes, InputRole.CATALYST)),
        (excised,))
    blunting = graph.input("blunting_enzymes", "T4 PNK and T4 DNA polymerase (added to step 1 mix)",
                           MaterialKind.CATALYST)
    fill_atp = graph.input("fill_atp", "ATP contribution to the step 2 reaction",
                           MaterialKind.MOLECULAR)
    fill_dntps = graph.input("fill_dntps", "dNTP mix contribution to the step 2 reaction",
                             MaterialKind.MOLECULAR)
    blunt = graph.product(
        "blunt_dna", "blunt repaired duplex with restricted fill-in",
        MaterialKind.MOLECULAR,
        state=_restricted_fill_in_duplex())
    graph.react("blunt_ends", "Step 2: blunt ends and fill remaining short gaps/overhangs", StepKind.END_REPAIR,
                ((excised, InputRole.TEMPLATE), (blunting, InputRole.CATALYST),
                 (fill_atp, InputRole.STRUCTURAL), (fill_dntps, InputRole.STRUCTURAL)),
                (blunt,), source=source + ", Duplex-Repair steps 1–3")
    nick_ligase = graph.input("nick_ligase", "HiFi Taq DNA ligase + buffer (added to step 2 mix), 35→65°C over 45 min",
                              MaterialKind.CATALYST)
    sealed = graph.product(
        "sealed_dna", "nick-sealed repaired duplex", MaterialKind.MOLECULAR,
        state=Scene.duplex(list(REPAIRED_INSERT), label="nick-sealed repaired duplex"))
    graph.react("seal_nicks", "Step 3: seal nicks before tailing", StepKind.NICK_SEALING,
                ((blunt, InputRole.TEMPLATE), (nick_ligase, InputRole.CATALYST)),
                (sealed,))
    sealed_clean = _cleanup(graph, "sealed_cleanup", "3X Ampure cleanup; elute in 17 µL 10 mM Tris",
                            sealed, "purified nick-sealed duplex", reviewed)
    tailing = graph.input(
        "restricted_tailing_enzyme", "Klenow fragment exo-minus and Taq polymerase in NEBuffer 2",
        MaterialKind.CATALYST)
    datp = graph.input("datp_only", "0.2 mM dATP as the only nucleotide; RT 30 min then 65°C 30 min",
                       MaterialKind.MOLECULAR)
    tailed = graph.product(
        "tailed_dna", "restricted dA-tailed repaired duplex",
        MaterialKind.MOLECULAR,
        state=dA_tailed_scene(EndPreparedDuplex(REPAIRED_INSERT),
                              label="repaired DNA with opposed 3′ dA tails"))
    graph.react("restricted_a_tail", "Step 4: restricted dA-tail with dATP only",
                StepKind.TAILING,
                ((sealed_clean, InputRole.TEMPLATE), (datp, InputRole.STRUCTURAL),
                 (tailing, InputRole.CATALYST)), (tailed,))
    stock = molecule("Custom IDT duplex-UMI adapter stock", (role("native strands and ends unassigned"),))
    adapters = graph.input("duplex_umi_adapters", "custom dual-index duplex-UMI adapters (IDT)",
                           MaterialKind.ADAPTER, state=stock)
    adapter_ligase = graph.input("adapter_ligase", "T4 DNA ligase (NEB M0202L, 1000 U)",
                                 MaterialKind.CATALYST)
    deadenylase = graph.input("deadenylase", "5′-deadenylase (NEB M0331S)",
                              MaterialKind.CATALYST, source=DEADENYLASE_SOURCE)
    peg = graph.input("ligation_peg", "10% (w/v) PEG 8000 in the step 4 mix (55 µL), RT 1 h",
                      MaterialKind.CONDITION)
    precursor = Scene()
    insert, _ = tailed.state.strands["top"].segs
    opposite, _ = tailed.state.strands["bottom"].segs
    precursor.strand("ligated fragment", (FINAL_LIBRARY.segments[0], insert, FINAL_LIBRARY.segments[-1]),
                     label="Adapter-bearing clinical fragment before PCR")
    precursor.anneal("insert complement", (opposite,), to="ligated fragment",
                     pair=(opposite.name, insert.name), label="Paired insert window")
    precursor.note("insert complement", "Only the insert duplex is shown. Both adapter ends remain unresolved.")
    ligation_mix = deepcopy(precursor)
    ligation_mix.strand("reaction companions", [
        Segment("Unassigned companion material", "[free adapter, unligated DNA and reaction material]",
                placeholder=True),
    ])
    adapted = graph.product("adapted_dna", "Duplex-UMI adapter-ligated DNA in the reaction mixture",
                            MaterialKind.MOLECULAR, state=ligation_mix)
    graph.react("adapter_ligation", "Ligate custom duplex-UMI adapters in the step 4 mix",
                StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
                 (adapter_ligase, InputRole.CATALYST), (deadenylase, InputRole.CATALYST),
                 (peg, InputRole.CONDITION)), (adapted,),
                geometry=AdapterLigationGeometry.unavailable(
                    "T4 ligase and 5′-deadenylase are added together to the dA-tailed duplex and "
                    "custom IDT stock. The deadenylase can regenerate a ligatable 5′ phosphate "
                    "if an adenylated DNA intermediate accumulates. Stock strands, intermediate "
                    "occupancy and sealed junctions remain open. The adapter-flank primers in the "
                    "supplement support a separate analytical ddPCR.", tailed.state, adapters.state))
    before, after = _deadenylation_reference(tailed.state)
    graph.annotate(DetailView("adapter_ligation", "INFERRED — DNA end before 5′-deadenylation",
        "NEB M0331 can remove AMP from 5′-adenylated DNA. This is a possible end within the "
        "ligation mixture; the study does not identify which strand carries the adduct.",
        state=before))
    graph.annotate(DetailView("adapter_ligation", "INFERRED — DNA end after 5′-deadenylation",
        "AMP release leaves a 5′ monophosphate available for ligation. The 3′ dA tail is a "
        "separate end modification carried by the repaired fragment.",
        state=after))
    adapted_clean = _cleanup(graph, "ligation_cleanup", "1.2X Ampure cleanup after ligation",
                             adapted, "purified adapter-ligated DNA", reviewed, state=precursor)
    final = deepcopy(adapted_clean.state)
    final.strands["ligated fragment"].label = "Representative adapter-bearing library copy"
    forward = graph.input("pcr_forward", "custom duplex-library PCR forward primer (sequence unassigned)",
                          MaterialKind.OLIGO)
    reverse = graph.input("pcr_reverse", "custom duplex-library PCR reverse primer (sequence unassigned)",
                          MaterialKind.OLIGO)
    polymerase = graph.input("pcr_polymerase", "library PCR polymerase (not specified in this article)",
                             MaterialKind.CATALYST)
    amplified = graph.product("amplified_library", "amplified pre-capture duplex-UMI library",
                              MaterialKind.MOLECULAR, state=final)
    graph.react("library_pcr", "PCR-amplify the duplex-UMI library", StepKind.PCR,
                ((adapted_clean, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (amplified,), geometry=PCRGeometry.unavailable(
                    adapted_clean.state,
                    reason="The input is the AMPure-retained adapter-ligation product. The ddPCR primers "
                           "in the supplement belong to a separate conversion assay; clinical library PCR "
                           "primer orders and contacts remain open."))
    captured = amplified
    for capture_round in (1, 2):
        suffix = "" if capture_round == 2 else "_first"
        panel = graph.input(
            "capture_panel" + suffix,
            f"Round {capture_round} IDT pan-cancer panel and xGen hybridization, wash and blocker supplies",
            MaterialKind.SELECTION)
        selected = graph.product(
            "captured_library" + suffix, f"Library retained after hybrid selection round {capture_round}",
            MaterialKind.MOLECULAR, state=captured.state)
        off_target = graph.product("off_target" + suffix, "Uncaptured library molecules", MaterialKind.WASTE)
        step = "hybrid_selection" + suffix
        caption = f"Hybrid selection round {capture_round}"
        if capture_round == 2:
            caption += " (between-round processing unresolved)"
        graph.react(step, caption, StepKind.AFFINITY_CAPTURE,
                    ((captured, InputRole.TEMPLATE), (panel, InputRole.SELECTION)), (selected, off_target))
        graph.discard(off_target, "Molecules excluded from the respective hybrid selection.")
        reviewed.extend((panel.id, step))
        captured = selected
    post_forward = graph.input("post_capture_forward", "post-capture PCR forward primer (not specified in this article)",
                               MaterialKind.OLIGO)
    post_reverse = graph.input("post_capture_reverse", "post-capture PCR reverse primer (not specified in this article)",
                               MaterialKind.OLIGO)
    post_polymerase = graph.input("post_capture_pcr", "post-capture PCR polymerase (not specified in this article)",
                                  MaterialKind.CATALYST)
    post_capture = graph.product("post_capture_amplified", "Amplified post-capture library",
                                 MaterialKind.LIBRARY, state=final)
    graph.react("post_capture_pcr_step", "Amplify after the second hybrid selection", StepKind.PCR,
                ((captured, InputRole.TEMPLATE), (post_forward, InputRole.STRUCTURAL),
                 (post_reverse, InputRole.STRUCTURAL), (post_polymerase, InputRole.CATALYST)),
                (post_capture,), geometry=PCRGeometry.unavailable(
                    captured.state,
                    reason="The 2020 xGen guide uses xGen Library Amplification Primer and KAPA HiFi "
                           "HotStart ReadyMix for its post-capture reaction. The study names the xGen "
                           "capture kit and reports PCR after round two. It leaves PCR reagent selection "
                           "and contacts on the custom adapters open."))
    quantification = graph.product("quantification_aliquot", "Library aliquot for quantification",
                                   MaterialKind.MOLECULAR, state=post_capture.state)
    quantified = graph.product("quantified_library", "Retained post-capture library stock",
                                MaterialKind.LIBRARY, state=post_capture.state)
    graph.react("quantify", "Allocate a reference aliquot for post-capture quantification", StepKind.SPLIT,
                ((post_capture, InputRole.TEMPLATE),), (quantified, quantification), changes_molecule=False)
    measured = graph.product("quantification_result", "Measured post-capture library quantity",
                             MaterialKind.CONDITION)
    assayed = graph.product("quantification_material", "Post-capture analytical material",
                            MaterialKind.QC)
    clinical_source = "Published Clinical specimens Methods, PMC8755016 JATS line 103"
    graph.react("measure_post_capture", "Quantify the amplified post-capture library",
                StepKind.GENERIC, ((quantification, InputRole.TEMPLATE),), (assayed, measured),
                source=clinical_source, changes_molecule=False)
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, "Study assay method and aliquot volume remain open."))
    contribution = graph.product("pool_contribution", "Clinical library contribution to the pool",
                                 MaterialKind.LIBRARY, state=final)
    remainder = graph.product("quantified_remainder", "Untransferred quantified library",
                              MaterialKind.LIBRARY, state=final)
    graph.react("pool_allocation", "Allocate quantified stock to the sequencing pool", StepKind.SPLIT,
                ((quantified, InputRole.TEMPLATE), (measured, InputRole.CONDITION)),
                (contribution, remainder), changes_molecule=False, source=clinical_source)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, "Amount and fate unassigned."))
    other_libraries = graph.input("other_libraries", "Other quantified clinical libraries in the sequencing pool",
                                  MaterialKind.LIBRARY)
    library = graph.product("sequencing_library", "Pooled duplex-UMI sequencing library",
                            MaterialKind.LIBRARY, state=final)
    graph.react("pool", "Pool quantified libraries for sequencing", StepKind.POOL,
                ((contribution, InputRole.TEMPLATE), (other_libraries, InputRole.TEMPLATE)),
                (library,), changes_molecule=False)
    platform = graph.input(
        "clinical_run_program", "HiSeq 2500 rapid 100 bp paired-end or HiSeq X 151 bp paired-end",
        MaterialKind.CONDITION, source=clinical_source)
    submitted = graph.product("submitted_library", "Clinical library pool at sequencing submission",
                              MaterialKind.LIBRARY, state=library.state, source=clinical_source)
    graph.react("submit_clinical_pool", "Submit the clinical library pool for paired-end sequencing",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (platform, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=clinical_source)
    graph.declare_reviewed_scope((platform.id, "submit_clinical_pool", submitted.id), clinical_source)
    graph.sequence(submitted, SequencingPlan(acquired_roles=("Read 1", "Read 2"),
        limitation="The Clinical specimens Methods report HiSeq 2500 rapid 2 × 100 or HiSeq X 2 × 151. "
                   "Clinical specimens are not assigned to a run here. The custom adapters carry dual sample "
                   "indexes and duplex UMIs. Index acquisition, UMI cycles and native primer contacts remain open."))
    graph.declare_reviewed_scope((
        "damaged_dna", "lesion_enzymes", "lesion_excision", "blunting_enzymes", "fill_atp", "fill_dntps",
        "blunt_ends", "nick_ligase", "seal_nicks", "restricted_tailing_enzyme",
        "datp_only", "restricted_a_tail", "duplex_umi_adapters", "adapter_ligase", "deadenylase", "ligation_peg",
        "adapter_ligation", "pcr_forward", "pcr_reverse", "pcr_polymerase", "amplified_library",
        "library_pcr", "post_capture_forward", "post_capture_reverse", "post_capture_pcr",
        "post_capture_pcr_step", "quantify", "measure_post_capture", "pool_allocation", "other_libraries", "pool",
        "sequencing_library", *reviewed,
    ), source)
    graph.add_source_item(SourceItem(
        "native_adapters_and_pcr", "Clinical adapter and amplification geometry",
        "The defining clinical Methods name the custom IDT duplex-UMI adapter class. "
        "They leave the native adapter strands and library PCR contacts unspecified. "
        "Supplementary ddPCR primers describe an independent analytical assay.",
    ))
    return graph


def render_page():
    graph = protocol_graph()
    return "\n".join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>', info(SOURCE),
        f'<p><a href="{NOTES}">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec("Read 1", "100 or 151 reported", "Genomic insert from one end", "include"),
            read_spec("Read 2", "100 or 151 reported", "Genomic insert from the opposite end", "include"),
        ), SEQUENCING_ENDING),
        info('Duplex UMIs link observations of both original DNA strands for consensus. '
             'Dual sample indexes identify libraries. The acquired index and UMI positions '
             'and a particular specimen-to-run assignment remain open.'),
        panel(graph.materials["submitted_library"].state.rows(),
              caption="Representative paired insert with unresolved adapter ends."),
        '<h2>Repair damage and preserve the original duplex through library preparation</h2>',
        workflow_panel(workflow(graph)),
        '<details><summary>Clinical data access and adapter limits</summary>',
        '<p>The article points to a controlled clinical study without assigning the pictured '
        'library to a public run. <a href="https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs001977.v1.p1">dbGaP study record</a></p>',
        info(CAVEAT), '</details>',
        '<details><summary>Full library preparation, capture and material outcomes</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "submitted_library")), '</details>',
        '<details><summary>Possible abortive ligation intermediate</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        '<details><summary>Independent ddPCR conversion assay</summary>',
        _ddpcr_assay_panel(), '</details>',
        '</main>',
    ))
