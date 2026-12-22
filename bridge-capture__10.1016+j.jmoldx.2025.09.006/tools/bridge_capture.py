"""Private molecular trace for the published human colorectal DNA benchmark."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Segment, Scene, feature, revcomp, workflow_from_protocol_graph, workflow_panel
from page import head, info
from pcr import PCRGeometry
from protocol_graph import (InputRole as R, MaterialKind as K, ProtocolGraph,
                            Disposition, SequencingPlan, SourceItem, StepKind as S, Terminal)
from protocol_model import Drawing, closed_circle, molecule, role
from seqprimers import read_spec, read_spec_table


PAGE_FILE = "bridge-capture.html"
TITLE = "Bridge Capture — human colorectal DNA"
PAPER = "https://doi.org/10.1016/j.jmoldx.2025.09.006"
SOURCE = "Adamusová et al. (2026), Figure 1A–B, library preparation Methods and Results"
PATENT = "US11486003B2, description of Figure 2B, limited to the two gap templates"
PCR_LIMIT = ("The PCR input is the restriction-released copy of the human capture unit. "
             "Its bridge-derived ends and probe-carried primer regions remain unresolved "
             "at base level, so the dual-index primer footprints cannot be located.")
KRAS_REGION = "Adamusová et al. Figure 2 and Results, colorectal specimen 1; human RefSeq NM_004985.5 c.37–39 and ClinVar 12580"
KRAS_CODON = "GAC"


def probe(name):
    primer_site = role(f"{name} probe primer-binding region")
    umi = role(f"{name} probe UMI", molecular_feature=feature(
        f"bridge_capture_{name}_umi", "umi", "unknown"))
    target = role(f"{name} probe target-binding region")
    return (primer_site, umi, target) if name == "left" else (target, umi, primer_site)



def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    left_parts, right_parts = probe("left"), probe("right")
    target = Segment("KRAS p.Gly13Asp coding-oriented codon", KRAS_CODON, inferred=True)
    genome = g.input("human_dna", "Fragmented human genomic DNA", K.MOLECULAR,
                     state=Scene.duplex((
                         Segment("Unknown flanking sequence", "X" * 10, placeholder=True),
                         target,
                         Segment("Other unknown flanking sequence", "X" * 10, placeholder=True),
                     ), label="INFERRED — representative specimen 1 target interval"),
                     primary=True, source=KRAS_REGION)
    left = g.input("left_probe", "Left target probe", K.OLIGO,
                   state=molecule("Left probe", left_parts))
    right = g.input("right_probe", "Right target probe", K.OLIGO,
                    state=molecule("Right probe", right_parts))
    bridge_state = molecule("Bridge oligomer", (role("unassigned bridge sequence"),))
    bridge = g.input("bridge", "Bridge oligomer supplies the restriction-site region", K.OLIGO,
                     state=bridge_state)
    annealed = g.product("annealed_probe_pair", "One annealed left probe, bridge and right probe complex",
                         K.MOLECULAR)
    g.react("assemble_panel", "Anneal the left and right probes with the bridge in a well",
            S.HYBRIDIZATION,
            ((bridge, R.TEMPLATE), (left, R.STRUCTURAL), (right, R.STRUCTURAL)), (annealed,))
    other_pairs = g.input("other_probe_pairs", "Other independently annealed complexes in the 282-probe panel",
                          K.MOLECULAR)
    panel = g.product("panel", "Pooled 282-probe panel stock", K.MOLECULAR)
    g.react("pool_panel", "Pool the separately annealed probe complexes with the Opentrons OT-2",
            S.POOL, ((annealed, R.TEMPLATE), (other_pairs, R.TEMPLATE)), (panel,),
            changes_molecule=False, source=SOURCE + "; Preparation of Bridge Capture Probe Panels")

    complex_ = g.product("target_complex", "Probe complex annealed across a human target", K.MOLECULAR)
    g.react("hybridize_target", "Hybridize the prepared probe complex across a target",
            S.HYBRIDIZATION, ((genome, R.TEMPLATE), (panel, R.STRUCTURAL)), (complex_,))
    polymerase = g.input("fill_polymerase", "Gap-filling DNA polymerase", K.CATALYST)
    filled = g.product("gap_filled", "Two extended probe strands with unsealed joins", K.MOLECULAR)
    g.react("fill", "Copy the genomic target gap and the bridge gap", S.EXTENSION,
            ((complex_, R.TEMPLATE), (polymerase, R.CATALYST)), (filled,),
            source=SOURCE + "; " + PATENT,
            reason="Exact probe sequence, gap lengths and annealing contacts remain unassigned.")
    ligase = g.input("ligase", "DNA ligase", K.CATALYST)
    circle_parts = (*left_parts, role("unplaced genomic gap flanks"), target, *right_parts,
                    role("copied bridge gap"))
    circle_state = closed_circle("Capture strand", circle_parts)
    bridge_primed_state = Drawing((*circle_state.rows(), *bridge_state.rows()))
    circle = g.product("circle", "Covalently closed capture strand with its associated bridge",
                       K.MOLECULAR, state=bridge_primed_state)
    g.react("seal", "Seal the two joins to close the capture strand", S.NICK_SEALING,
            ((filled, R.TEMPLATE), (ligase, R.CATALYST)), (circle,))

    exo = g.input("exonuclease", "Exonuclease treatment", K.CATALYST)
    cleaned_circle = g.product("clean_circle", "Surviving circular capture construct with associated bridge",
                               K.MOLECULAR, state=circle.state)
    digested = g.product("linear_waste", "Digested linear material", K.WASTE)
    g.react("remove_linear", "Remove residual linear DNA by exonuclease digestion", S.DIGESTION,
            ((circle, R.TEMPLATE), (exo, R.CATALYST)), (cleaned_circle, digested))
    g.discard(digested, "Linear digestion products are outside the amplified capture route.")

    rca_pol = g.input("rca_polymerase", "Rolling-circle DNA polymerase", K.CATALYST)
    # RCA reads the capture circle in its complementary orientation. Keep one
    # traversal expanded so the same two UMI intervals can be followed to PCR.
    copied_circle_parts = tuple(
        Segment("Complementary KRAS codon", revcomp(part.top), inferred=True)
        if part is target else
        role(f"copy of {part.name}", molecular_feature=part.feature, inferred=True)
        for part in reversed(circle_parts)
    )
    concatemer_view = molecule("INFERRED repeat layout", (
        role("earlier capture-unit copies"),
        *copied_circle_parts,
        role("later capture-unit copies"),
    ))
    concatemer = g.product("concatemer", "Single-stranded concatemer of capture-unit copies",
                           K.MOLECULAR, state=concatemer_view)
    g.react("copy_circle", "Extend from the bridge around the circle repeatedly", S.EXTENSION,
            ((cleaned_circle, R.TEMPLATE), (rca_pol, R.CATALYST)), (concatemer,),
            source=SOURCE + "; Figure 1B step 4 and Results (page 56)",
            reason="The original bridge oligomer primes from its own 3′ end within the retained "
                   "construct. The precise contact and exonuclease protection are unassigned.")
    enzyme = g.input("restriction_enzyme", "Study restriction endonuclease", K.CATALYST)
    # Cleavage is within the copied bridge region. The cut register is open.
    monomer_parts = (
        role("bridge-derived terminal interval", inferred=True),
        *copied_circle_parts[1:],
        role("opposite bridge-derived terminal interval", inferred=True),
    )
    monomer_view = molecule("INFERRED released capture-unit copy", monomer_parts)
    monomers = g.product("monomers", "Restriction-released monomers", K.MOLECULAR, state=monomer_view, inferred=True)
    g.react("release_units", "INFERRED geometry — cleave the concatemer at repeated restriction sites", S.DIGESTION,
            ((concatemer, R.TEMPLATE), (enzyme, R.CATALYST)), (monomers,),
            reason="The article gives the cleavage route. The kit enzyme and any complementary "
                   "oligo are open.")
    forward = g.input("forward", "Forward dual-index PCR primer contribution", K.OLIGO)
    reverse = g.input("reverse", "Reverse dual-index PCR primer contribution", K.OLIGO)
    pcr_pol = g.input("pcr_polymerase", "Index PCR DNA polymerase", K.CATALYST)
    indexed_view = molecule("INFERRED single-strand view of the indexed copy", (
        role("first adapter and sample-index region", inferred=True),
        *monomer_parts,
        role("second adapter and sample-index region", inferred=True),
    ))
    indexed = g.product("indexed", "Adapter-bearing dual-index PCR product", K.LIBRARY,
                        state=indexed_view, inferred=True)
    g.react("index", "Add sequencing adapters and sample indexes to the released units", S.PCR,
            ((monomers, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (pcr_pol, R.CATALYST)), (indexed,),
            geometry=PCRGeometry.unavailable(monomers.state, reason=PCR_LIMIT), source=SOURCE)
    beads = g.input("beads", "0.9× AMPure XP cleanup", K.SELECTION)
    library = g.product("library", "Purified Bridge Capture library", K.LIBRARY, state=indexed.state)
    cleanup_waste = g.product("cleanup_waste", "Material removed by bead cleanup", K.WASTE)
    g.react("clean_library", "Purify the indexed libraries before pooling", S.CLEANUP,
            ((indexed, R.TEMPLATE), (beads, R.SELECTION)), (library, cleanup_waste),
            changes_molecule=False)
    g.discard(cleanup_waste, "Removed by AMPure XP library purification.")
    qubit = g.input("qubit_assay", "Qubit dsDNA HS analytical assay", K.CONDITION)
    qc_sample = g.product("qc_aliquot", "Library aliquot for Qubit quantification", K.LIBRARY,
                          state=library.state)
    available = g.product("sequencing_stock", "Purified library stock after the QC aliquot",
                          K.LIBRARY, state=library.state)
    g.react("sample_for_qc", "Take an aliquot for library quantification", S.SPLIT,
            ((library, R.TEMPLATE),), (available, qc_sample))
    measured = g.product("qubit_result", "Qubit analytical material", K.QC)
    g.react("quantify", "Quantify the analytical aliquot by Qubit", S.GENERIC,
            ((qc_sample, R.TEMPLATE), (qubit, R.CONDITION)), (measured,),
            changes_molecule=False)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, "Analytical material stays outside the library stock."))
    other_libraries = g.input("other_indexed_libraries", "Other purified libraries in the sequencing pool",
                              K.LIBRARY)
    pooled = g.product("sequencing_pool", "Pool of separately indexed libraries for NextSeq",
                       K.LIBRARY, state=available.state)
    g.react("pool_libraries", "Pool the purified, quantified libraries for NextSeq",
            S.POOL, ((available, R.TEMPLATE), (other_libraries, R.TEMPLATE)), (pooled,),
            changes_molecule=False, source=SOURCE)
    g.sequence(pooled, SequencingPlan(
        acquired_roles=("Read 1", "Read 2"),
        read_lengths={"Read 1": 151, "Read 2": 151},
        read_uses={"Read 1": "Merge with Read 2 before target-specific analysis",
                   "Read 2": "Merge with Read 1 before target-specific analysis"},
        limitation=PCR_LIMIT + " The technology comparison used NextSeq 550. The "
         "interlaboratory comparison used separately prepared libraries and MiSeq 2 × 300 bp. "
        "The article restricts public access to the human-specimen raw reads.",
    ))

    g.declare_reviewed_scope((
        "human_dna", "left_probe", "right_probe", "bridge", "assemble_panel",
        "other_probe_pairs", "pool_panel",
        "hybridize_target", "fill_polymerase", "fill", "ligase", "seal", "exonuclease",
        "remove_linear", "rca_polymerase", "copy_circle", "restriction_enzyme", "release_units",
        "forward", "reverse", "pcr_polymerase", "index", "beads", "clean_library", "library",
        "sample_for_qc", "qc_aliquot", "sequencing_stock", "qubit_assay", "quantify", "qubit_result",
        "other_indexed_libraries", "pool_libraries", "sequencing_pool",
    ), SOURCE)
    g.add_source_item(SourceItem(
        "panel_and_run", "Study probe-panel supplement and assay oligos",
        "The article links Supplemental Tables S1–S3. Exact study probe, primer and index "
        "orders and the selected monomer and index-read geometry remain unresolved. "
        "Tables S1–S3 (read 2026-12-21) list panel genes, probe counts and sample design only."))
    return g


def render_page():
    graph = protocol_graph()
    return "\n".join((
        head(TITLE), '<div class="wrap">', f"<h1>{TITLE}</h1>",
        '<p class="research-notes"><a href="01_source_pending.html">Research notes</a></p>',
        info(f'<a href="{PAPER}">Adamusová et al. (2026)</a>. This working trace covers the '
             'study’s endogenous human DNA workflow. The drawings show the capture circle '
             'and the path to the indexed library. The released monomer layout is inferred from the source topology. Exact kit oligos remain open.'),
        '<h2>Sequencing readout</h2>',
        '<p>The technology comparison used two 151-base NextSeq 550 mates. The analysis merges '
        'the mates before UMI-based error correction. '
        'The monomer carries two probe UMIs. The indexing PCR adds the sample indexes.</p>',
        '<h2>Copy, release and index the captured human DNA</h2>',
        '<p>The inferred drawing follows the reported KRAS p.Gly13Asp codon in specimen 1. '
        'Its orientation is chosen for illustration. The study probe sites and gap boundaries remain open.</p>',
        workflow_panel(workflow_from_protocol_graph(graph, "indexed", stop_steps={"seal"})),
        '<details><summary>Mate assignments and acquisition scope</summary>',
        read_spec_table(tuple(read_spec(role, 151, "Merge the captured target with its mate", "include")
                              for role in ("Read 1", "Read 2")),
                        graph.sequencing["sequencing_pool"].limitation),
        '</details>',
        '<details><summary>Probe preparation and capture-circle formation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "panel")),
        workflow_panel(workflow_from_protocol_graph(graph, "circle")),
        '</details>',
        '<details><summary>Library cleanup, quantification and pooling</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "sequencing_pool", stop_steps={"index"})),
        workflow_panel(workflow_from_protocol_graph(graph, "qubit_result",
                                                   stop_steps={"sample_for_qc"})),
        '</details>',
        "</div>",
    ))


def selftest():
    from checks import Check

    check = Check()
    graph = protocol_graph()
    check("restriction releases the direct input to index PCR",
          graph.steps["index"].inputs[0].material, "monomers")
    library = graph.materials["sequencing_pool"].state
    monomer = graph.materials["monomers"].state
    check("the retained indexed strand preserves the released monomer",
          next(iter(library.strands.values())).segs[1:-1],
          next(iter(monomer.strands.values())).segs)
    check("the private trace renders the distinct gap and seal operations",
          all(action in render_page() for action in ("Copy the genomic target gap",
                                                    "Seal the two joins")), True)
    check.report()
