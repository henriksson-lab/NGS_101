"""Oxford Nanopore SQK-RAD114 rapid genomic-DNA workflow."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Row, Scene, Segment, annotation_rows, complement_segments
import nanopore_library as ont
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind)
from protocol_model import molecule, role as molecular_role


def role(name: str, text: str, tag: str | None = None) -> Segment:
    return Segment(name, text, tag, placeholder=True)


TITLE = "Oxford Nanopore Rapid Sequencing V14 — SQK-RAD114"
NOTES = "01_rapid-sequencing-v14.html"
SOURCE = ('Commercial defining source: Oxford Nanopore '
          '<a href="https://nanoporetech.com/document/rapid-sequencing-sqk-rad114">'
          'Rapid Sequencing Kit V14 — gDNA, RSE_9177_v114 Rev Q</a>.')
SUMMARY = ("A transposase fragments high-molecular-weight genomic DNA while installing "
           "rapid-attachment tags; the motor-loaded Rapid Adapter then attaches without "
           "ligase and presents one tagged strand to a nanopore.")
CAVEAT = ("The attachment view shows the published Rapid Adapter strand and the tagged DNA "
          "as components of the adapted library. INFERRED — the tag bases come from ONT's Dorado "
          "RAD114 template read after the adapter; their 3′ 50 nt are the MuA transposon end. "
          "ONT does not publish the Rapid Adapter–tag attachment chemistry, the motor or the "
          "tag's complementary strand. The kit loads the reaction directly "
          "after adapter attachment, with potential carryover from tagmentation.")
# Explicit local assignment from the ONT Chemistry Technical Document,
# CHTD_500 v1 rev AV (24 July 2026), section 15, Rapid Adapter top strand.
# Sequence identity with another kit's strand does not assign that kit's assembly.
RAPID_ADAPTER = "CCTGTACTTCGTTCAGTTACGTATTGCT"
CHEMISTRY_SOURCE = "https://nanoporetech.com/document/chemistry-technical-document#adapter-sequences"


def rapid_adapter_strand() -> Construct:
    return Construct([Segment("published RA top strand", RAPID_ADAPTER, "r2")],
                     name="Rapid Adapter: source-printed strand only")
# INFERRED FRA tag (ref/concepts/ont_adapter_disclosure.md): Dorado v0.7.0 searches for
# GCTTGGGTGTTTAACC + the MuA transposon end directly after the adapter in RAD114/ULK114 reads
# (class b).  The MuA end's transferred 3'-CA joins the genomic DNA (class d).  The tag's
# complementary strand and the attachment joint are not published (class e).
TAG = ont.rapid_tag_segments("SQK-RAD114", prefix="FRA tag")
GENOMIC = role("genomic DNA", "[genomic DNA fragment]")
TAGGED = Construct([*TAG, GENOMIC], name="transposase-tagged genomic DNA (one tagged strand)")
JOINT = role("RA–tag joint", ont.RAPID_JOINT_NOT_PUBLISHED, "r2")
FINAL_LIBRARY = Construct([
    Segment("published RA top strand", RAPID_ADAPTER, "r2"),
    JOINT, *TAG, GENOMIC,
], name="SQK-RAD114 logical sequencing endpoint")
SEQ_PRIMERS = ()
SEQUENCING_MECHANISM = "nanopore_motor"
MOTOR_ADAPTER_NAME = "Rapid Adapter"
SEQUENCING_ENDING = ("After adapter attachment, the reaction enters the loading mix. "
                     "The motor feeds one tagged genomic strand through the pore from its "
                     "adapter-bearing end. The first base retained after processing is unassigned.")
ATTACHMENT_LIMITATION = ("ONT prints the Rapid Adapter top strand (CHTD_500 rev AV section 15). "
                          "INFERRED — Dorado's RAD114 template places GCTTGGGTGTTTAACC and the MuA "
                          "end after it in reads. ONT does not publish the attachment chemistry, "
                          "which RA and tag bases meet at the joint, or the motor.")
FINAL_CAPTION = ("Rapid Adapter top strand (printed by ONT) and one INFERRED FRA-tagged genomic strand "
                 "in the adapted library. ONT does not publish the attachment joint, the motor or "
                 "the tag's complementary strand.")
FRAGMENTATION_PROGRAM = ((30, 2), (80, 2))
RAPID_ATTACHMENT_MIN = 5
# RSE_9177_v114 Rev Q section 3: 1.5 ul RA + 3.5 ul ADB, then 1 ul of that dilution
# is added to the 11 ul tagmentation reaction (10 ul DNA + 1 ul FRA).
RA_DILUTION_UL = (1.5, 3.5)


def sections():
    sc = tagged_scene()
    return [
        ("Fragment and tag genomic DNA", sc.rows(),
         "Fragmentation Mix cuts the input and transfers transposase tags in the same "
         "30 °C reaction; 80 °C ends the two-minute tagmentation."),
        ("Attach the Rapid Adapter", [
            Row(chunks=[("Rapid Adapter reagent attaches to the tagged DNA; physical junction not modeled.", None, False)]),
        ], "Diluted RA attaches to a transposase-tagged end for five minutes at room "
           "temperature without a ligation enzyme."),
        ("Enter the nanopore", [
            Row(chunks=[("membrane ─ pore | motor ─ adapter ─ tagged DNA  ─────────>",
                        None, False)]),
            Row(chunks=[("                     no sequencing primer", "r1", False)]),
        ], "The motor, rather than a polymerase primer, controls strand motion through "
           "the R10.4.1 nanopore."),
    ]


def tagged_scene() -> Scene:
    """Both strands of a tagged fragment; each carries the INFERRED tag at its 5' end."""
    right_tag = ont.rapid_tag_segments("SQK-RAD114", prefix="opposite FRA tag")
    sc = Scene()
    sc.strand("tagged genomic DNA", list(TAGGED),
              label="INFERRED — FRA tag joined to the genomic 5′ end")
    sc.anneal("opposite tagged strand", [*right_tag, *complement_segments([GENOMIC])],
              to="tagged genomic DNA", pair=("genomic DNA'", "genomic DNA"),
              unpaired=("genomic DNA'",),
              label="opposite strand with its own tag (tag complement not published)")
    sc.junction("tagged genomic DNA", "FRA tag MuA transposon end", "genomic DNA",
                "INFERRED MuA 3′-CA transfer")
    return sc


def adapted_components() -> Scene:
    """Show the known adapter region without drawing bonds at the unknown junction."""
    scene = Scene()
    scene.strand("rapid adapter", list(rapid_adapter_strand()),
                 label="Published Rapid Adapter strand in the adapted component",
                 mod5=ont.MOTOR_NOT_PUBLISHED, mod3=ont.RAPID_JOINT_NOT_PUBLISHED)
    scene.strand("tagged genomic DNA", list(TAGGED),
                 label="INFERRED — FRA-tagged genomic strand; attachment joint not published")
    return scene


def final_rows():
    return protocol_graph().materials["loaded_library"].state.rows()


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    dna = g.input("dna", "high-molecular-weight genomic DNA", MaterialKind.MOLECULAR,
                  state=molecule("HMW genomic DNA", (molecular_role("genomic DNA"),)),
                  primary=True)
    qc_source = "ONT SQK-RAD114, How to QC your input DNA; Input DNA/RNA QC IDI_S1006_v1_revD_10Oct2025"
    retained = g.product("input_stock", "Genomic DNA retained after analytical sampling",
                         MaterialKind.MOLECULAR, state=dna.state)
    aliquot = g.product("input_quant_aliquot", "Separate DNA for recommended mass measurement",
                        MaterialKind.QC, state=dna.state)
    g.react("allocate_input_quant", "Separate an input DNA sample for quantification", StepKind.SPLIT,
            ((dna, InputRole.TEMPLATE),), (retained, aliquot), changes_molecule=False, source=qc_source)
    fluorometer = g.input("input_qubit", "Qubit dsDNA Broad Range quantification assay",
                         MaterialKind.CONDITION, source=qc_source)
    measured = g.product("input_quant_result", "Measured DNA amount for input allocation",
                         MaterialKind.CONDITION)
    assayed = g.product("input_quant_assayed", "Assayed input aliquot", MaterialKind.QC)
    g.react("measure_input", "Measure the separate analytical aliquot", StepKind.GENERIC,
            ((aliquot, InputRole.TEMPLATE), (fluorometer, InputRole.CONDITION)), (assayed, measured),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(assayed.id, Disposition.QC, "The quantified aliquot stays outside production."))
    selected = g.product("dna_for_tag", "100–150 ng high-molecular-weight DNA for tagmentation",
                         MaterialKind.MOLECULAR, state=retained.state)
    remainder = g.product("unallocated_input", "Any DNA stock outside the reaction",
                          MaterialKind.MOLECULAR, state=retained.state)
    g.react("select_input_dna", "Transfer the source-defined DNA mass to the reaction",
            StepKind.SPLIT, ((retained, InputRole.TEMPLATE), (measured, InputRole.CONDITION)),
            (selected, remainder), changes_molecule=False, source=SOURCE)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, "Remainder amount and fate unassigned."))
    g.declare_reviewed_scope(("allocate_input_quant", "input_qubit", "measure_input", "select_input_dna"), qc_source)
    tags = g.input("tag_complex", "Fragmentation Mix loaded tagging complex (MuA-type tag inferred)",
                   MaterialKind.ADAPTER, inferred=True,
                   state=molecule("FRA transferred tag strand", tuple(TAG)),
                   source=SOURCE + "; tag bases INFERRED from " + ont.RAD_TAG_LOCATOR)
    transposase = g.input("transposase", "Fragmentation Mix transposase",
                          MaterialKind.CATALYST)
    tagged = g.product("tagged", "transposase-tagged genomic fragments",
                       MaterialKind.MOLECULAR, state=tagged_scene(), inferred=True,
                       source=SOURCE + "; tag bases INFERRED from " + ont.RAD_TAG_LOCATOR)
    off_products = g.product("off_products",
                             "candidate tagmentation products without a productive attachment end",
                             MaterialKind.MOLECULAR, inferred=True)
    g.react("tag", "Fragment and tag genomic DNA", StepKind.TAGMENTATION,
            ((selected, InputRole.TEMPLATE), (tags, InputRole.STRUCTURAL),
             (transposase, InputRole.CATALYST)), (tagged, off_products))
    rapid = g.input("rapid_adapter", "motor-loaded Rapid Adapter",
                    MaterialKind.ADAPTER, state=rapid_adapter_strand(),
                    source=CHEMISTRY_SOURCE + "; source-printed strand only; complete reagent assembly not modeled")
    adb = g.input("adapter_buffer", "Adapter Buffer (ADB) for RA dilution",
                  MaterialKind.CONDITION, source=SOURCE + " (1.5 µl RA + 3.5 µl ADB; 1 µl added)")
    diluted = g.product("diluted_rapid_adapter", "Prepared 5 µL Rapid Adapter dilution",
                        MaterialKind.ADAPTER, state=rapid.state)
    g.react("dilute_rapid_adapter", "Dilute 1.5 µL Rapid Adapter with 3.5 µL Adapter Buffer",
            StepKind.GENERIC, ((rapid, InputRole.TEMPLATE),(adb, InputRole.CONDITION)), (diluted,),
            changes_molecule=False, source=SOURCE)
    addition = g.product("rapid_adapter_aliquot", "1 µL of diluted Rapid Adapter",
                         MaterialKind.ADAPTER, state=diluted.state)
    remainder = g.product("rapid_adapter_remainder", "Remaining diluted Rapid Adapter",
                          MaterialKind.ADAPTER, state=diluted.state)
    g.react("allocate_rapid_adapter", "Select the adapter aliquot for attachment",
            StepKind.SPLIT, ((diluted, InputRole.TEMPLATE),), (addition,remainder),
            changes_molecule=False, source=SOURCE)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, "Remainder stays outside this preparation."))
    library = g.product("library", "motor-adapted Nanopore library",
                        MaterialKind.LIBRARY, state=adapted_components(),
                        source=CHEMISTRY_SOURCE + "; RA attachment and motor role in Kit reagents")
    g.react("attach", "Attach the motor-loaded Rapid Adapter",
            StepKind.ADAPTER_ATTACHMENT,
            ((tagged, InputRole.TEMPLATE), (addition, InputRole.STRUCTURAL)),
            (library,))
    load_buffer = g.input("loading_buffer", "Sequencing Buffer and Library Beads or Library Solution",
                          MaterialKind.CONDITION)
    loading_mix = g.product("loading_mix", "75 µL library mixture including possible carried products",
                            MaterialKind.MOLECULAR, state=library.state)
    g.react("assemble_loading_mix", "Mix the entire rapid preparation with loading reagents",
            StepKind.GENERIC,
            ((library, InputRole.TEMPLATE),(off_products, InputRole.TEMPLATE),
             (load_buffer, InputRole.CONDITION)),
            (loading_mix,), changes_molecule=False)
    flow_cell = g.input("flow_cell", "R10.4.1 FLO-MIN114 flow cell", MaterialKind.CONDITION)
    priming_mix = g.input("priming_mix", "Flow Cell Flush, Flow Cell Tether and recommended BSA",
                          MaterialKind.CONDITION)
    primed = g.product("primed_flow_cell", "Flow cell primed with the separate tether-containing mixture",
                       MaterialKind.CONDITION)
    g.react("prime_flow_cell", "Prime the flow cell through its priming port",
            StepKind.GENERIC, ((flow_cell, InputRole.CONDITION),(priming_mix, InputRole.CONDITION)),
            (primed,), changes_molecule=False)
    loaded = g.product("loaded_library", "Rapid library mixture loaded onto the flow cell",
                       MaterialKind.LIBRARY, state=loading_mix.state)
    g.react("load_spoton", "Load the library mixture through the SpotON sample port",
            StepKind.GENERIC, ((loading_mix, InputRole.TEMPLATE),(primed, InputRole.CONDITION)),
            (loaded,), changes_molecule=False)
    g.sequence(loaded, SequencingPlan(
        library=FINAL_LIBRARY, primers=(), acquired_roles=("Nanopore strand",),
        read_uses={"Nanopore strand": "include"}, limitation=ATTACHMENT_LIMITATION))
    g.declare_reviewed_scope(("dna", "tag_complex", "transposase", "tag",
                              "rapid_adapter", "adapter_buffer", "dilute_rapid_adapter", "allocate_rapid_adapter", "attach", "library",
                              "loading_buffer", "assemble_loading_mix", "flow_cell", "priming_mix",
                              "prime_flow_cell", "load_spoton", "loaded_library"),
                             SOURCE)
    return g.require_publishable()


def oligos():
    return [f"Rapid Adapter strand: 5′-{RAPID_ADAPTER}-3′ (CHTD_500 rev AV section 15)",
            f"INFERRED FRA tag strand read after the adapter: 5′-{ont.RB_LEADER}{ont.MUA_END}-3′ "
            "(Dorado v0.7.0 RAD template; 3′ 50 nt = MuA transposon end)"]
