"""Molecular model for Oxford Nanopore SQK-ULK114 ultra-long preparation."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment
import nanopore_library as ont
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)
from protocol_model import molecule, role as molecular_role


def role(name: str, text: str, tag: str | None = None) -> Segment:
    return Segment(name, text, tag, placeholder=True)


def single_strand_rows(construct: Construct, label: str = "component roles"):
    sc = Scene()
    sc.strand(construct.name, list(construct), label=label)
    return sc.rows()

TITLE = "Oxford Nanopore Ultra-Long DNA Sequencing V14 — SQK-ULK114"
NOTES = "01_ultra-long-v14.html"
SOURCE = ('Commercial defining source: Oxford Nanopore '
          '<a href="https://nanoporetech.com/document/ultra-long-dna-sequencing-kit-sqk-ulk114">'
          'ULK_9177_v114 Rev Q, 6 November 2025</a>.')
SUMMARY = ("Diluted transposase chemistry introduces very few tags into uHMW DNA, a "
           "motor-loaded Rapid Adapter attaches, and precipitation recovers sequenceable "
           "molecules while minimizing mechanical breakage.")
CAVEAT = ("The attachment reaction displays the Rapid Adapter top strand that ONT prints "
          "in CHTD_500 §15 as a component of the motor-loaded reagent. INFERRED — the FRA tag "
          "bases are the sequence ONT's Dorado looks for directly after the adapter in ULK114 "
          "reads; their 3′ 50 nt are the MuA transposon end. ONT does not publish any second RA "
          "strand, the motor protein, the tag's complementary strand or the enzyme-free chemistry "
          "joining RA to the tag, so the adapter strand is not placed against the tagged DNA.")
# Explicit local assignment from the ONT Chemistry Technical Document,
# CHTD_500 v1 rev AV (24 July 2026), section 15, Rapid Adapter (RA) top strand.
# The ULK114 protocol names the RA reagent; sequence identity with another kit's
# strand does not assign that kit's bottom strand, end geometry or motor assembly.
RAPID_ADAPTER = "CCTGTACTTCGTTCAGTTACGTATTGCT"
CHEMISTRY_SOURCE = "https://oxfordnanoporedx.com/document/chemistry-technical-document"


def rapid_adapter_strand() -> Construct:
    return Construct([Segment("published RA top strand", RAPID_ADAPTER, "r2")],
                     name="Rapid Adapter: source-printed strand only")


# INFERRED FRA tag strand (ref/concepts/ont_adapter_disclosure.md): Dorado v0.7.0 RAD
# template, applied to ULK114 (class b); 3' 50 nt = MuA transposon end (class d).
TAG = ont.rapid_tag_segments("SQK-ULK114", prefix="FRA tag")
GENOMIC = role("ultra-long genomic DNA", "[ultra-long genomic DNA]")
TAGGED = Construct([*TAG, GENOMIC], name="sparsely tagged uHMW DNA")
FINAL_LIBRARY = Construct([
    Segment("published RA top strand", RAPID_ADAPTER, "r2"),
    role("RA–tag joint", ont.RAPID_JOINT_NOT_PUBLISHED, "r2"),
    *TAG, GENOMIC,
], name="SQK-ULK114 logical sequencing endpoint")
def adapted_library_view() -> Scene:
    # Separate strands expose the disclosed RA component without assigning a
    # covalent or base-paired junction to the target.
    scene = Scene()
    scene.strand("tagged_dna", list(TAGGED), label="INFERRED — FRA-tagged uHMW DNA strand")
    scene.junction("tagged_dna", "FRA tag MuA transposon end", "ultra-long genomic DNA",
                   "INFERRED MuA 3′-CA transfer")
    scene.strand("ra_component", list(rapid_adapter_strand()), label="Published RA top strand",
                 mod5=ont.MOTOR_NOT_PUBLISHED, mod3=ont.RAPID_JOINT_NOT_PUBLISHED)
    scene.note("ra_component", "The motor-loaded Rapid Adapter attaches to the FRA tag. "
                               "ONT does not publish the joining chemistry.")
    return scene


SEQ_PRIMERS = ()
SEQUENCING_MECHANISM = "nanopore_motor"
MOTOR_ADAPTER_NAME = "Rapid Adapter"
SEQUENCING_ENDING = ("The recovered ultra-long library supplies a PromethION loading portion. "
                     "The motor feeds a tagged strand through the pore from its adapter-bearing end. "
                     "Read length depends on the individual molecule.")
ATTACHMENT_LIMITATION = ("ONT prints the Rapid Adapter top strand (CHTD_500 §15). INFERRED — "
                          "Dorado's RAD template places GCTTGGGTGTTTAACC and the MuA end after it "
                          "in ULK114 reads. ONT does not publish a second RA strand or the "
                          "enzyme-free attachment chemistry, so the adapter–tag junction is "
                          "not drawn.")
FINAL_CAPTION = ("Components retained in the loading mixture. The ONT-printed Rapid Adapter "
                 "top strand and the INFERRED FRA-tagged strand are drawn apart: ONT does not "
                 "publish the chemistry that joins the two.")
FRA_DILUTION_UL = (6, 244)
TAGMENTATION_PROGRAM = (("room temperature", 10), (75, 10), ("ice", 10))
RAPID_ADAPTER_MIN = 30


def final_rows():
    return protocol_graph().materials["loaded_library"].state.rows()


def sections():
    return [
        ("Extract and preserve ultra-high-molecular-weight DNA", [
            *single_strand_rows(Construct([role("uHMW genomic DNA", "[ultra-long genomic DNA]")],
                                         name="uHMW genomic DNA"))],
         "Extract DNA from six million cells and handle it with wide-bore tips and slow mixing."),
        ("Tagment with highly diluted Fragmentation Mix", single_strand_rows(TAGGED),
         "Mix 6 µl FRA with 244 µl dilution buffer, add to 750 µl DNA, then incubate 10 min at room temperature, 10 min at 75 °C and at least 10 min on ice."),
        ("Attach Rapid Adapter", final_rows(),
         "Add 5 µl Rapid Adapter and incubate 30 min at room temperature; ONT describes enzyme-free attachment to the transposase tag, without resolving the exact junction."),
        ("Precipitate and elute without shearing", final_rows(),
         "Precipitation Buffer and a Precipitation Star recover the viscous library; elute overnight before loading."),
    ]


def protocol_graph(*, quantify_input=True):
    g = ProtocolGraph(TITLE, authority=SOURCE)
    dna = g.input("dna", "ultra-high-molecular-weight genomic DNA",
                  MaterialKind.MOLECULAR,
                  state=molecule("uHMW DNA", (molecular_role("ultra-long genomic DNA"),)),
                  primary=True)
    input_dna = dna
    if quantify_input:
        qc_source = SOURCE + " §6, optional gDNA quantification"
        retained = g.product("input_dna_retained", "Unsheared uHMW stock reserved for tagmentation",
                             MaterialKind.MOLECULAR, state=dna.state)
        aliquot = g.product("input_quant_aliquot", "10 µL uHMW DNA for the optional assay",
                            MaterialKind.QC, state=dna.state)
        g.react("allocate_input_quant", "Separate the optional input-quantification aliquot",
                StepKind.SPLIT, ((dna, InputRole.TEMPLATE),), (retained, aliquot),
                changes_molecule=False, source=qc_source)
        shear = g.input("assay_shear", "Monarch bead and mechanical shearing for the assay aliquot",
                        MaterialKind.CONDITION, source=qc_source)
        sheared = g.product("quant_fragmented", "Mechanically sheared assay DNA",
                            MaterialKind.QC)
        g.react("shear_assay", "Shear only the analytical aliquot and transfer it off the bead",
                StepKind.FRAGMENTATION, ((aliquot, InputRole.TEMPLATE), (shear, InputRole.CONDITION)),
                (sheared,), source=qc_source)
        fluorometer = g.input("input_qubit", "Qubit dsDNA BR assay", MaterialKind.CONDITION,
                             source=qc_source)
        measured = g.product("input_quant_result", "Optional DNA quantification result", MaterialKind.QC)
        g.react("quantify_input", "Measure the sheared analytical sample", StepKind.GENERIC,
                ((sheared, InputRole.TEMPLATE), (fluorometer, InputRole.CONDITION)), (measured,),
                changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(measured.id, Disposition.QC, "The remaining uHMW stock supplies tagmentation."))
        g.declare_reviewed_scope(("allocate_input_quant", "assay_shear", "shear_assay",
                                  "input_qubit", "quantify_input"), qc_source)
        input_dna = retained
    tags = g.input("tag_complex", "highly diluted Fragmentation Mix tagging complex (MuA-type tag inferred)",
                   MaterialKind.ADAPTER, inferred=True,
                   state=molecule("FRA transferred tag strand", tuple(TAG)),
                   source=SOURCE + "; tag bases INFERRED from " + ont.RAD_TAG_LOCATOR)
    transposase = g.input("transposase", "Fragmentation Mix transposase",
                          MaterialKind.CATALYST)
    tagged = g.product("tagged", "sparsely tagged uHMW DNA",
                       MaterialKind.MOLECULAR, state=TAGGED, inferred=True,
                       source=SOURCE + "; tag bases INFERRED from " + ont.RAD_TAG_LOCATOR)
    fdb = g.input("fra_dilution_buffer", "FRA Dilution Buffer (FDB)",
                  MaterialKind.CONDITION, source=SOURCE + " (6 µl FRA + 244 µl FDB)")
    off_products = g.product("off_products",
                             "candidate tagmentation products without a productive attachment end",
                             MaterialKind.MOLECULAR, inferred=True)
    g.react("tag", "Sparsely tagment ultra-long DNA", StepKind.TAGMENTATION,
            ((input_dna, InputRole.TEMPLATE), (tags, InputRole.STRUCTURAL),
             (transposase, InputRole.CATALYST), (fdb, InputRole.CONDITION)),
            (tagged, off_products))
    g.mark_terminal(Terminal(off_products.id, Disposition.UNRESOLVED,
        "Candidate class, not an observed population. Precipitation recovers DNA without "
        "an adapter-specific selection, so unadapted DNA is not shown as physically removed."))
    rapid = g.input("rapid_adapter", "motor-loaded Rapid Adapter",
                    MaterialKind.ADAPTER, state=rapid_adapter_strand(),
                    source=CHEMISTRY_SOURCE + "; source-printed strand only; complete reagent assembly not modelled")
    adapted_view = adapted_library_view()
    adapted = g.product("adapted", "motor-adapted ultra-long library",
                        MaterialKind.MOLECULAR, state=adapted_view, inferred=True,
                        source=SOURCE + " (motor-bearing assembly not published by ONT)")
    g.react("attach", "Attach the motor-loaded Rapid Adapter",
            StepKind.ADAPTER_ATTACHMENT,
            ((tagged, InputRole.TEMPLATE), (rapid, InputRole.STRUCTURAL)), (adapted,))
    precipitant = g.input("precipitant", "Precipitation Buffer (PTB) and Precipitation Star (PS)",
                          MaterialKind.SELECTION)
    elution = g.input("elution_buffer", "Elution Buffer (EB), overnight elution",
                      MaterialKind.CONDITION, source=SOURCE + " (300 µl EB, ≥12 h at room temperature)")
    library = g.product("library", "recovered ultra-long Nanopore library",
                        MaterialKind.LIBRARY, state=adapted_view, inferred=True,
                        source=SOURCE + " (motor-bearing assembly not published by ONT)")
    rejected = g.product("rejected", "removed supernatant (unprecipitated material)",
                         MaterialKind.WASTE)
    g.react("recover", "Precipitate on the star and elute overnight",
            StepKind.CLEANUP,
            ((adapted, InputRole.TEMPLATE), (precipitant, InputRole.SELECTION),
             (elution, InputRole.CONDITION)),
            (library, rejected), changes_molecule=False)
    g.discard(rejected, "supernatant aspirated after DNA precipitates around the Precipitation Star")
    aliquot = g.product("load_aliquot", "90 µL of freshly eluted library for one PromethION load",
                        MaterialKind.LIBRARY, state=library.state)
    reserve = g.product("library_reserve", "Remaining eluted library",
                         MaterialKind.LIBRARY, state=library.state)
    g.react("allocate_loading", "Allocate one PromethION loading portion",
            StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (aliquot, reserve))
    g.mark_terminal(Terminal(
        reserve.id, Disposition.UNRESOLVED, "Available for later loads or storage as applicable.",
    ))
    sequencing_buffer = g.input("sequencing_buffer_ul", "100 µL Sequencing Buffer UL",
                                MaterialKind.CONDITION)
    loading_solution = g.input("loading_solution_ul", "10 µL Loading Solution UL",
                               MaterialKind.CONDITION)
    load = g.product("loading_mix", "200 µL PromethION loading mixture",
                      MaterialKind.LIBRARY, state=library.state)
    g.react("prepare_loading", "Mix the library with loading reagents and equilibrate for 30 min",
            StepKind.GENERIC, ((aliquot, InputRole.TEMPLATE),
                               (sequencing_buffer, InputRole.CONDITION),
                               (loading_solution, InputRole.CONDITION)),
            (load,), changes_molecule=False)
    loading_source = "ONT ULK_9177_v114 Rev Q, §9 Priming and loading the PromethION Flow Cell"
    flowcell = g.input("primed_flowcell", "Primed PromethION flow cell", MaterialKind.CONDITION,
                       source=loading_source)
    loaded = g.product("loaded_library", "Ultra-long library in the PromethION flow cell",
                       MaterialKind.LIBRARY, state=load.state)
    g.react("load_flowcell", "Transfer the prepared library through the inlet port",
            StepKind.GENERIC, ((load, InputRole.TEMPLATE), (flowcell, InputRole.CONDITION)),
            (loaded,), changes_molecule=False, source=loading_source)
    g.declare_reviewed_scope(("primed_flowcell", "load_flowcell", "loaded_library"), loading_source)
    g.sequence(loaded, SequencingPlan(
        library=FINAL_LIBRARY, primers=(), acquired_roles=("Nanopore strand",),
        read_uses={"Nanopore strand": "include"}, limitation=ATTACHMENT_LIMITATION))
    g.declare_reviewed_scope(("dna", "tag_complex", "transposase", "fra_dilution_buffer",
                              "tag", "rapid_adapter", "attach", "precipitant",
                              "elution_buffer", "recover", "library", "allocate_loading",
                              "sequencing_buffer_ul", "loading_solution_ul", "prepare_loading",
                              "loading_mix"), SOURCE)
    return g.require_publishable()


def oligos():
    return [f"Rapid Adapter strand: 5′-{RAPID_ADAPTER}-3′ (CHTD_500 rev AV section 15)",
            f"INFERRED FRA tag strand read after the adapter: 5′-{ont.RB_LEADER}{ont.MUA_END}-3′ "
            "(Dorado v0.7.0 RAD template; 3′ 50 nt = MuA transposon end)"]
