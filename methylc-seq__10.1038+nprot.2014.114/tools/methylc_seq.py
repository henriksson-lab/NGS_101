"""Conventional ligation-first MethylC-seq / WGBS model."""
from pathlib import Path
from dataclasses import replace
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import illumina as il
import seqprimers as sp
from adapter_ligation import reported_adapter_end
from chemdraw import Construct, MolecularState, Row, Scene, Segment, Workflow, feature
from endprep import blunt_duplex_scene
from pcr import PCRGeometry
from protocol_graph import (Disposition, Input, InputRole, Material, MaterialKind,
                            ProtocolGraph, SequencingPlan, Step, StepKind, Terminal)

TITLE = "MethylC-seq — conventional whole-genome bisulfite sequencing"
NOTES = "01_methylc-seq.html"
SOURCE = 'Protocol source: <a href="https://doi.org/10.1038/nprot.2014.114">Urich et al., <i>Nature Protocols</i> (2015)</a>.'
SUMMARY = "Fragment genomic DNA, repair and dA-tail it, ligate fully methylated adapters, then denature and bisulfite-convert before limited uracil-tolerant PCR."
CAVEAT = ("The paper specifies NEXTflex Bisulfite-Seq Barcodes–12 (Bioo Scientific, "
          "cat. 511912), not an unspecified adapter. It is a single-index, 6-nt i7, "
          "TruSeq-compatible library: standard Read 1, Index 1 and Read 2 sequencing "
          "primers bind; there is no i5 index. The illustrated 3′ dT donor end is inferred "
          "from the paper’s dA-tailed substrate and the historical Bioo NEXTflex "
          "Bisulfite-Seq family manual. The 511912 adapter lot and full arm geometry "
          "remain unresolved.")

# The 12 six-base indices supplied with the product family.  They are kept as data rather
# than collapsed to an 8-base generic barcode so the library constructor enforces the
# actual single-index geometry used by this protocol.
NEXTFLEX_I7 = (
    "CGATGT", "TGACCA", "ACAGTG", "GCCAAT", "CAGATC", "CTTGTA",
    "ATCACG", "TTAGGC", "ACTTGA", "GATCAG", "TAGCTT", "GGCTAC",
)


SAMPLE_INDEX = feature("sample_i7", "sample_index", "whitelist",
                       whitelist="NEXTflex Bisulfite-Seq Barcodes-12")


def nextflex_library(index: str = NEXTFLEX_I7[0], *,
                     insert_label: str = "C→T-converted genomic insert",
                     insert: Segment | None = None,
                     junction: Segment = Segment("dA junction / Read 2 site start", "A")) -> tuple[Construct, tuple]:
    """Exact NEXTflex/TruSeq-compatible single-index endpoint used by MethylC-seq.

    P5 and the Read 1 site share their terminal/initial ACAC.  Modelling that overlap
    explicitly avoids inventing four bases, while the dA junction supplies the leading A
    of the reverse-complemented Read 2 site on the opposite adapter arm.
    """
    if index not in NEXTFLEX_I7:
        raise ValueError("index is not one of the 12 NEXTflex Bisulfite-Seq barcodes")
    lib = Construct([
        Segment("P5 before shared ACAC", il.P5[:-4], "p5"),
        Segment("Read 1 site (shares ACAC with P5)", il.TRUSEQ_READ1, "r1"),
        insert if insert is not None else Segment(insert_label, "X" * 36, placeholder=True),
        junction,
        Segment("Index 1 / Read 2 arm", il.INDEX1_PRIMER, "r2"),
        Segment("6-nt i7", index, "cbc",
                feature=SAMPLE_INDEX),
        Segment("P7 reverse complement", il.P7_RC, "p7"),
    ], name="NEXTflex MethylC-seq library")
    primers = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
    problems = sp.verify(lib, primers, required_roles=tuple(p.role for p in primers))
    if problems:
        raise ValueError("invalid NEXTflex MethylC-seq endpoint: " + "; ".join(problems))
    return lib, primers


FINAL_LIBRARY, SEQ_PRIMERS = nextflex_library()
FINAL_CAPTION = ("PCR-restored NEXTflex library: a single 6-nt i7 and the standard "
                 "TruSeq-compatible sequencing-primer sites. Unmethylated genomic C is "
                 "read as T; protected adapter 5mC remains C through bisulfite treatment.")
SEQUENCING_INTRO = ("Standard TruSeq Read 1, Index 1 and Read 2 primers bind to the "
                    "NEXTflex library. There is no Index 2 read. Paired reads traverse "
                    "the converted insert, whose C/T outcome is compared with the "
                    "unconverted reference sequence.")


def da_tailed_scene(core=None) -> Scene:
    """The paired genomic interval is unknown, with an opposing 3′ dA on each strand."""
    if core is None:
        core = Segment("genomic duplex", "X" * 36, placeholder=True)
    tail = Segment("3′ dA", "A")
    scene = Scene()
    scene.strand("top", [core, tail], label="dA-tailed genomic DNA", mod5="phosphate")
    scene.anneal("bottom", [core, tail], to="top", pair=(core.name, core.name),
                 label="", mod5="phosphate")
    for name in ("top", "bottom"):
        scene.ligation_end(name, tail.name, kind="cohesive", polarity="3-prime", owner="substrate")
    return scene


def nextflex_ligation_geometry(substrate=None):
    return reported_adapter_end(
        "NEXTflex methylated adapter", kind="cohesive", polarity="3-prime",
        terminal_sequence="T", substrate_scenes=(da_tailed_scene() if substrate is None else substrate,), inferred=True,
        statement="INFERRED — the source ligates methylated Y adapters to 3′ dA inserts. "
                  "Historical Bioo Step D1 covers both 511911 and 511912, and the 511911 "
                  "Appendix A duplexes have a 3′ dT when their printed strands are aligned. "
                  "The exact 511912 donor arms and terminal modifications remain unresolved.",
    )


def ligated_nextflex_scene(tailed=None) -> Scene:
    """Show the two local ligation junctions without assigning the commercial arms."""
    prefix = Segment("5′ adapter arm", "[5′ arm]", placeholder=True)
    suffix = Segment("3′ indexed adapter arm", "[3′ arm]", placeholder=True, feature=SAMPLE_INDEX)
    donor_end = Segment("adapter-derived dT", "T", inferred=True)
    if tailed is None:
        tailed = da_tailed_scene()
    core, retained_da = tailed.strands["top"].segs
    tail = replace(retained_da, name="insert-derived dA")
    parts = [prefix, donor_end, core, tail, suffix]
    scene = Scene()
    scene.strand("top", parts, label="Adapter-ligated DNA, local junctions")
    scene.anneal("bottom", parts, to="top", pair=(core.name, core.name), label="",
                 unpaired=(prefix.name, suffix.name))
    for strand in ("top", "bottom"):
        scene.junction(strand, donor_end.name, core.name, "adapter ligation")
        scene.junction(strand, tail.name, suffix.name, "adapter ligation")
    return scene

def sections():
    wf=Workflow(MolecularState("Fragmented genomic DNA",(Row(chunks=[("~200-bp genomic fragments",None,False)]),)))
    wf.react("End-repair and dA-tail",[Row(chunks=[("blunt 5′-phosphorylated ends → 3′ dA",None,False)])],note="Mechanical fragmentation is followed by conventional end preparation.")
    wf.ligate_adapter("INFERRED — ligate protected NEXTflex adapters before conversion",
        nextflex_ligation_geometry(),
        ligated_nextflex_scene().rows(),
        note="The junctions show the inferred A/T pair and source-stated adapter ligation. "
             "Adapter arms remain schematic here.")
    wf.react("Convert and amplify",[Row(chunks=[("unmethylated C → U → T in PCR     5mC → C","w1",False)]),Row(chunks=[("adapter-ligated duplex → denatured non-complementary single strands → PCR duplex",None,False)])],note="Bisulfite conversion occurs after adapter ligation and can break already tagged molecules.")
    return [(r.action,r.after.rows,r.note) for r in wf.reactions]


def protocol_graph() -> ProtocolGraph:
    """Conventional pre-bisulfite adapter-ligation provenance graph."""
    source = "Urich et al. 2015, doi:10.1038/nprot.2014.114"
    graph = ProtocolGraph(TITLE, authority=source)

    def add_input(key, label, kind, *, state=None, primary=False):
        value = Material(key, label, kind, state=state, primary=primary, source=source)
        graph.add_input(value)
        return value

    dna = add_input("genomic_dna", "genomic DNA", MaterialKind.BIOLOGICAL,
                    state=(Row(chunks=[("high-molecular-weight genomic DNA", None, False)]),),
                    primary=True)
    shearing = add_input("mechanical_shearing", "mechanical shearing condition",
                         MaterialKind.CONDITION)
    fragmented = Material(
        "fragmented_dna", "mechanically fragmented genomic DNA", MaterialKind.MOLECULAR,
        state=(Row(chunks=[("~200-bp genomic fragments", None, False)]),), source=source)
    graph.add_step(Step(
        "fragment", "Mechanically fragment genomic DNA", StepKind.FRAGMENTATION,
        (Input(dna.id, InputRole.TEMPLATE), Input(shearing.id, InputRole.CONDITION)),
        (fragmented.id,), source=source), (fragmented,))

    repair_enzymes = add_input("end_repair_enzymes", "end-repair enzyme mix",
                               MaterialKind.CATALYST)
    repaired = Material(
        "end_repaired_dna", "blunt 5-prime-phosphorylated genomic fragments",
        MaterialKind.MOLECULAR,
        state=blunt_duplex_scene(
            Construct([Segment("Genomic duplex", "X" * 36, placeholder=True)]),
            label="Blunt genomic DNA", five_prime_phosphates=(True, True)),
        source=source)
    graph.add_step(Step(
        "end_repair", "End-repair fragmented DNA", StepKind.END_REPAIR,
        (Input(fragmented.id, InputRole.TEMPLATE),
         Input(repair_enzymes.id, InputRole.CATALYST)),
        (repaired.id,), source=source), (repaired,))

    def recover_preligation(key, template, label, locator):
        recovery_source = source + ", Procedure steps " + locator
        beads = add_input(key + "_beads", "AMPure XP beads for " + label, MaterialKind.SELECTION)
        eluate = graph.product(key + "_eluate", "Recovered DNA in Tris-Cl",
                               MaterialKind.MOLECULAR, state=template.state)
        waste = graph.product(key + "_waste", "Removed supernatant, washes and residual beads",
                              MaterialKind.WASTE)
        graph.react(key, "Recover DNA after " + label, StepKind.CLEANUP,
                    ((template, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (eluate, waste), changes_molecule=False, source=recovery_source)
        graph.discard(waste, "Physical workup fractions.")
        graph.declare_reviewed_scope((beads.id, key), recovery_source)
        return eluate

    repaired_clean = recover_preligation("end_repair_cleanup", repaired, "end repair", "18–20")

    tailing_enzyme = add_input("a_tailing_enzyme", "dA-tailing enzyme mix",
                               MaterialKind.CATALYST)
    tailed = Material("da_tailed_dna", "dA-tailed genomic fragments",
                      MaterialKind.MOLECULAR,
                      state=da_tailed_scene(repaired_clean.state.strands["top"].segs[0]), source=source)
    graph.add_step(Step(
        "da_tail", "Add one 3-prime dA to each end", StepKind.TAILING,
        (Input(repaired_clean.id, InputRole.TEMPLATE),
         Input(tailing_enzyme.id, InputRole.CATALYST)),
        (tailed.id,), source=source), (tailed,))
    tailed_clean = recover_preligation("da_tail_cleanup", tailed, "dA-tailing", "23–25")

    adapter_stock = Scene()
    adapter_stock.strand("NEXTflex 511912 stock",
                 [Segment("methylated adapter stock", "[protected NEXTflex adaptor]",
                          placeholder=True)],
                 label="Reported fully methylated donor; native end order unassigned")
    adapters = add_input("nextflex_adapters", "protected NEXTflex Bisulfite-Seq adapters",
                         MaterialKind.ADAPTER, state=adapter_stock)
    ligase = add_input("dna_ligase", "DNA ligase", MaterialKind.CATALYST)
    ligated = Material("ligated_dna", "NEXTflex-adapter-ligated genomic DNA",
                       MaterialKind.MOLECULAR, state=ligated_nextflex_scene(tailed_clean.state), source=source)
    graph.add_step(Step(
        "adapter_ligation", "INFERRED — ligate protected NEXTflex adapters before conversion",
        StepKind.LIGATION,
        (Input(tailed_clean.id, InputRole.TEMPLATE),
         Input(adapters.id, InputRole.STRUCTURAL),
         Input(ligase.id, InputRole.CATALYST)),
        (ligated.id,), geometry=nextflex_ligation_geometry(tailed_clean.state), source=source), (ligated,))

    water = add_input("ligation_diluent", "Nuclease-free water for ligation dilution",
                      MaterialKind.CONDITION)
    diluted = graph.product("diluted_ligation", "Ligation mixture diluted to 50 µL",
                            MaterialKind.MOLECULAR, state=ligated.state)
    graph.react("dilute_ligation", "Dilute the ligation before bead purification",
                StepKind.GENERIC, ((ligated, InputRole.TEMPLATE), (water, InputRole.CONDITION)),
                (diluted,), changes_molecule=False)
    current = diluted
    for round_number, elution_volume in ((1, 50), (2, 21)):
        prefix = f"ligation_cleanup_{round_number}"
        beads = add_input(prefix + "_beads", f"Fresh AMPure XP beads for ligation cleanup {round_number}",
                          MaterialKind.SELECTION)
        eluate = graph.product(prefix + "_eluate", f"Adapter-ligated DNA in {elution_volume} µL Tris-Cl",
                               MaterialKind.MOLECULAR, state=ligated.state)
        rejected = graph.product(prefix + "_waste", "Removed supernatant, washes and residual beads",
                                 MaterialKind.WASTE)
        graph.react(prefix, f"Recover adapter-ligated DNA after AMPure cleanup {round_number}",
                    StepKind.CLEANUP, ((current, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (eluate, rejected), source=source + ", Procedure steps 28–33")
        graph.discard(rejected, "Physical workup fractions; retained insert lengths can vary.")
        current = eluate
    qc = graph.product("preconversion_qc_aliquot", "1 µL aliquot for Qubit DNA concentration",
                       MaterialKind.QC, state=current.state)
    stock = graph.product("measured_ligation_stock", "Ligation stock after the Qubit allocation",
                          MaterialKind.MOLECULAR, state=current.state)
    graph.react("preconversion_qc_allocate", "Withdraw a Qubit aliquot before conversion",
                StepKind.SPLIT, ((current, InputRole.TEMPLATE),), (qc, stock), changes_molecule=False)
    result = graph.product("preconversion_concentration", "Qubit DNA concentration",
                           MaterialKind.CONDITION)
    assay = add_input("preconversion_qc", "Qubit DNA concentration assay", MaterialKind.CONDITION)
    measured = graph.product("preconversion_qc_spent", "Spent Qubit assay aliquot", MaterialKind.QC)
    graph.react("measure_preconversion_dna", "Measure the ligated DNA concentration for allocation",
                StepKind.GENERIC, ((qc, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
                (measured, result), changes_molecule=False)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Analytical material outside the library."))
    conversion_input = graph.product("conversion_input", "Selected adapter-ligated DNA for conversion",
                                     MaterialKind.MOLECULAR, state=stock.state)
    stock_remainder = graph.product("preconversion_stock_remainder", "Untransferred adapter-ligated stock, if present",
                                    MaterialKind.MOLECULAR, state=stock.state)
    graph.react("allocate_bisulfite", "Select up to 450 ng or 20 µL for conversion, whichever is less",
                StepKind.SPLIT, ((stock, InputRole.TEMPLATE), (result, InputRole.CONDITION)),
                (conversion_input, stock_remainder), changes_molecule=False)
    graph.mark_terminal(Terminal(stock_remainder.id, Disposition.UNRESOLVED,
                                 "Untransferred stock may be absent. Its fate is unassigned."))
    graph.declare_reviewed_scope((
        "ligation_diluent", "dilute_ligation", "ligation_cleanup_1_beads", "ligation_cleanup_1",
        "ligation_cleanup_2_beads", "ligation_cleanup_2", "preconversion_qc_allocate",
        "preconversion_qc", "measure_preconversion_dna", "allocate_bisulfite",
    ), source + ", Procedure steps 28–34")

    bisulfite = add_input("bisulfite_reagent", "bisulfite conversion reagent",
                          MaterialKind.CONDITION)
    converted_template = Scene()
    retained_strand = conversion_input.state.strands["top"].segs
    protected_left, donor_t, genomic_insert, retained_da, protected_indexed = retained_strand
    converted_template.strand("representative converted strand", [
        replace(protected_left, name="Protected left adapter"),
        donor_t,
        replace(genomic_insert, name="C→U-converted genomic strand"),
        retained_da,
        replace(protected_indexed, name="Protected indexed adapter end"),
    ], label="Bisulfite-converted adapter-ligated single strand")
    conversion_scope = source + ", Procedure step 35"
    converted = Material("converted_template", "Bisulfite-converted ligated DNA before elution",
                         MaterialKind.MOLECULAR, state=converted_template, source=conversion_scope)
    graph.add_step(Step(
        "bisulfite_conversion", "Denature and bisulfite-convert the ligated DNA",
        StepKind.CHEMICAL_CONVERSION,
        (Input(conversion_input.id, InputRole.TEMPLATE),
         Input(bisulfite.id, InputRole.CONDITION)),
        (converted.id,), source=conversion_scope), (converted,))
    eluent = add_input("conversion_eluent", "Elution buffer from the selected conversion kit",
                       MaterialKind.CONDITION)
    recovered = graph.product("converted_eluate", "Recovered adapter-ligated DNA for PCR",
                              MaterialKind.MOLECULAR, state=converted.state)
    residual = graph.product("conversion_residual", "Unrecovered kit material and possible DNA carryover",
                             MaterialKind.MOLECULAR)
    graph.react("recover_converted", "Elute the converted DNA for transfer to PCR",
                StepKind.EXTRACTION, ((converted, InputRole.TEMPLATE),
                                      (eluent, InputRole.CONDITION)),
                (recovered, residual), changes_molecule=False, source=conversion_scope)
    graph.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                                 "Outside the transferred eluate. Recovery yield is unassigned."))
    graph.declare_reviewed_scope((eluent.id, "recover_converted", recovered.id), conversion_scope)

    primer_stock = add_input("nextflex_primer_stock", "Supplied 25× NEXTflex PCR primer mix",
                             MaterialKind.MOLECULAR)
    forward = graph.product("nextflex_forward_primer", "Forward priming role in NEXTflex mix",
                            MaterialKind.OLIGO, inferred=True)
    reverse = graph.product("nextflex_reverse_primer", "Reverse priming role in the same mix",
                            MaterialKind.OLIGO, inferred=True)
    graph.react("nextflex_primer_components", "Identify the co-present NEXTflex primer contributions",
                StepKind.GENERIC, ((primer_stock, InputRole.TEMPLATE),), (forward, reverse),
                changes_molecule=False, source=source + ", Procedure step 36")
    graph.declare_reviewed_scope((primer_stock.id, "nextflex_primer_components"),
                                 source + ", Procedure step 36")
    mastermix = add_input("uracil_tolerant_mix", "KAPA HiFi uracil+ Readymix",
                          MaterialKind.MOLECULAR)
    polymerase = graph.product("uracil_tolerant_polymerase", "Polymerase activity in the Readymix",
                               MaterialKind.CATALYST)
    other_components = graph.product("uracil_tolerant_mix_components", "Other components in the Readymix",
                                     MaterialKind.MOLECULAR)
    graph.react("uracil_tolerant_mix_inventory", "Identify the components supplied by one Readymix",
                StepKind.GENERIC, ((mastermix, InputRole.TEMPLATE),), (polymerase, other_components),
                changes_molecule=False, source=source + ", Procedure step 36")
    graph.declare_reviewed_scope((mastermix.id, "uracil_tolerant_mix_inventory"),
                                 source + ", Procedure step 36")
    converted_insert, retained_da = recovered.state.strands["representative converted strand"].segs[2:4]
    selected_copy = replace(converted_insert, name="PCR copy of converted genomic insert",
                            top=converted_insert.top.replace("U", "T"))
    selected_library, selected_primers = nextflex_library(insert=selected_copy, junction=retained_da)
    amplified = Material("amplified_library", "MethylC-seq PCR products and reaction companions",
                         MaterialKind.MOLECULAR, state=selected_library, source=source)
    graph.add_step(Step(
        "library_pcr", "Four-cycle uracil-tolerant library PCR", StepKind.PCR,
        (Input(recovered.id, InputRole.TEMPLATE),
         Input(forward.id, InputRole.STRUCTURAL),
         Input(reverse.id, InputRole.STRUCTURAL),
         Input(polymerase.id, InputRole.CATALYST),
         Input(other_components.id, InputRole.STRUCTURAL)),
        (amplified.id,), geometry=PCRGeometry.unavailable(
            recovered.state,
            reason="The recovered uracil-bearing DNA retains the protected index installed before "
                   "conversion. That stock, with both primer contributions from one NEXTflex "
                   "mix, enters the four-cycle production PCR. Complete arms drawn on the "
                   "amplified library do not establish primer occupancy on the converted precursor. "
                   "The related 511911 manual supplies kit-family context only."),
        source=source), (amplified,))
    recovery_scope = source + ", Procedure steps 38–41 and referenced steps 8–15"
    beads = add_input("post_pcr_beads", "AMPure XP, one volume per volume of library PCR",
                      MaterialKind.SELECTION)
    wash = add_input("post_pcr_ethanol", "Fresh ethanol for the specified bead washes",
                     MaterialKind.CONDITION)
    bound = graph.product("post_pcr_washed", "Indexed DNA retained on washed beads",
                          MaterialKind.MOLECULAR, state=amplified.state)
    separated = graph.product("post_pcr_removed", "Removed PCR supernatant and wash liquids",
                              MaterialKind.WASTE)
    graph.react("wash_post_pcr", "Bind amplified libraries to AMPure XP and wash the beads",
                StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE), (beads, InputRole.SELECTION),
                                   (wash, InputRole.CONDITION)),
                (bound, separated), source=recovery_scope)
    graph.discard(separated, "Outside the retained library fraction.")
    tris = add_input("post_pcr_tris", "10 mM Tris-Cl elution buffer",
                     MaterialKind.CONDITION)
    eluate = graph.product("post_pcr_eluate", "Recovered 16 µL library eluate",
                           MaterialKind.LIBRARY, state=bound.state)
    residue = graph.product("post_pcr_bead_residue", "Residual bead-associated material",
                            MaterialKind.MOLECULAR)
    graph.react("elute_post_pcr", "Elute DNA and transfer it away from residual beads",
                StepKind.CLEANUP, ((bound, InputRole.TEMPLATE), (tris, InputRole.CONDITION)),
                (eluate, residue), source=recovery_scope)
    graph.mark_terminal(Terminal(residue.id, Disposition.UNRESOLVED,
                                 "Outside the transferred eluate where retained by the magnet."))
    qc = graph.product("final_qubit_sample", "One microliter of eluate for Qubit",
                       MaterialKind.QC)
    library = graph.product("methylc_library", "Remaining purified MethylC-seq library",
                            MaterialKind.LIBRARY, state=eluate.state)
    graph.react("allocate_final_qubit", "Reserve the final quantification aliquot",
                StepKind.SPLIT, ((eluate, InputRole.TEMPLATE),), (qc, library),
                changes_molecule=False, source=recovery_scope)
    graph.mark_terminal(Terminal(qc.id, Disposition.QC, "Source final DNA concentration assay."))
    graph.declare_reviewed_scope(("post_pcr_beads", "post_pcr_ethanol", "wash_post_pcr",
                                  "post_pcr_tris", "elute_post_pcr", "allocate_final_qubit"),
                                 recovery_scope)
    graph.mark_terminal(Terminal(library.id, Disposition.SEQUENCING), SequencingPlan(
        selected_library, selected_primers, acquisition="unspecified",
        limitation="Urich et al. end at library quantification. The primer sites describe a compatible "
                   "single-index configuration. The source protocol supports either single- or paired-end sequencing. The represented library has no assigned instrument, acquired reads, or run cycles."))

    graph.declare_reviewed_scope((
        "genomic_dna", "mechanical_shearing", "fragment", "end_repair_enzymes",
        "end_repair", "a_tailing_enzyme", "da_tail", "nextflex_adapters",
        "dna_ligase", "adapter_ligation", "bisulfite_reagent",
        "bisulfite_conversion", "nextflex_forward_primer", "nextflex_reverse_primer",
        "uracil_tolerant_polymerase", "library_pcr", "methylc_library",
    ), source)
    return graph.require_publishable()
