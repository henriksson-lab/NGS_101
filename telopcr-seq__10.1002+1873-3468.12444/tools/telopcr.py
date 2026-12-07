"""TeloPCR-seq molecular workflow (Bennett et al. 2016)."""
from __future__ import annotations
from copy import deepcopy
from dataclasses import replace
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from chemdraw import Construct, Scene, Segment, oligo, revcomp
from dumbbell import (Dumbbell, dumbbell_rows, smrtbell_circuit,
                      smrtbell_sequencing_plan)
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene, ligation_product_scene
from pcr import PCRStrandContact, StrandPCRGeometry
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SourceClaim, SourceDiscrepancy, StepKind, Terminal)
from telomere import TelomereEnd

END = TelomereEnd(repeat="GGTTACA", duplex_copies=3, overhang_copies=2)
# Bennett et al., Materials and Methods, "Telomere PCR ... and high-throughput sequencing".
ANCHOR = "AGGGTTAATAAGCGGCCGCGTCG"  # 5′ phosphate; 3′ AmC3 blocker
# The Methods name this primer as "the reverse complement of the anchor sequence"
# and print the same bases, so derive it instead of retyping it.
ANCHOR_PCR_PRIMER = revcomp(ANCHOR)
SUBTELOMERIC_PRIMER_1 = "CGAGGCTGCGGGTTACAAGGTTACG"
SUBTELOMERIC_PRIMER_2 = "GGGAATTTAGGAAGTGCGGTAAGTTG"
AMPLICON = Construct([Segment("subtelomere primer 1 flank", SUBTELOMERIC_PRIMER_1),
                      Segment("telomere", END.repeat * 4, "r1"),
                      Segment("terminal anchor", ANCHOR, "r3")], name="TeloPCR amplicon")
# The article delegates library construction to the manufacturer's ~250 bp protocol
# (Methods, "Initial pipeline"); it does not state the end processing or hairpin
# ligating ends, so the closed topology is drawn without a junction overhang.
SMRTBELL = Dumbbell(AMPLICON, "N" * 16, "N" * 16, name="PacBio circular library",
                    insert_overhang="", adapter_overhang="", junction_unavailable=True)
SOURCE = "Bennett et al., FEBS Letters (2016), doi:10.1002/1873-3468.12444"

def historical_hairpin_contact(prepared, donor):
    """Conditional local pairing under the period PacBio 250 bp A/T protocol."""
    scene = deepcopy(prepared)
    body = donor.strands["PacBio kit hairpin stock"].segs[0]
    tail = Segment("inferred hairpin 3′ dT", "T", inferred=True)
    for substrate in ("top", "bottom"):
        arm = f"reference hairpin arm at the {substrate} strand end"
        scene.anneal(arm, (body, tail), to=substrate,
                     pair=(tail.name, f"{substrate} 3-prime dA"), unpaired=(body.name,),
                     label="INFERRED — historical PacBio A/T contact")
        scene.overhang(arm, tail.name, polarity="3-prime", owner="adapter",
                       text="Reference hairpin dT pairs with insert dA")
    return scene


def historical_hairpin_junctions(prepared):
    """Local sealed seams for the vendor A/T reference, with loops outside the view."""
    dt = Segment("reference adapter dT", "T", inferred=True)
    *amplicon, actual_tail = prepared.strands["top"].segs
    da = replace(actual_tail, name="reference insert dA", inferred=True)
    product = Construct((
        Segment("left hairpin stem window", "XXXXXX", placeholder=True),
        dt, *amplicon, da,
        Segment("right hairpin stem window", "XXXXXX", placeholder=True),
    ))
    return ligation_product_scene(product, amplicon[0].name, da.name,
                                  label="Conditional sealed PacBio A/T junctions")


def oligos():
    return (
        oligo("5′-phosphorylated terminal anchor, 3′ AmC3 blocked",
              (Segment("anchor", ANCHOR),), five="5′-[Phos]", three="[AmC3]-3′"),
        oligo("Subtelomeric PCR primer 1", (Segment("primer 1", SUBTELOMERIC_PRIMER_1),)),
        oligo("Subtelomeric PCR primer 2", (Segment("primer 2", SUBTELOMERIC_PRIMER_2),)),
        oligo("Anchor PCR primer", (Segment("anchor PCR primer", ANCHOR_PCR_PRIMER),)),
    )

def anchored_end(*, primer_bound: bool = False) -> Scene:
    native = END.scene()
    tagged = Scene()
    tagged.strand(
        "G-rich strand",
        [*native.strands["G-rich strand"].segs, Segment("terminal anchor", ANCHOR, "r3")],
        label="Anchor-tagged G-rich strand", mod3="[AmC3]")
    if primer_bound:
        tagged.anneal(
            "anchor primer", [Segment("anchor PCR primer", ANCHOR_PCR_PRIMER, "r3")],
            to="G-rich strand", pair=("anchor PCR primer", "terminal anchor"))
        tagged.arrow("anchor primer", "Copy toward the subtelomere")
    else:
        tagged.anneal("C-rich strand", native.strands["C-rich strand"].segs,
                      to="G-rich strand", pair=("duplex telomere'", "duplex telomere"))
    tagged.mark("G-rich strand", "terminal anchor", "Ligated terminal anchor")
    return tagged


def panels():
    return [("Attach a single-stranded anchor to the native chromosome terminus", END.scene(),
             "CircLigase joins the 5′-phosphorylated anchor to the native 3′ telomere end; the anchor bears a 3′ AmC3 blocker."),
            ("Amplify from a subtelomere-specific primer to the anchor primer",
             anchored_end(primer_bound=True),
             "After denaturation, the anchor primer pairs with the ligated anchor and extends toward the subtelomere. The complete chromosome-specific subtelomeric site is unresolved."),
            ("Convert the amplicon into a circular PacBio template", dumbbell_rows(SMRTBELL),
             "Hairpin ligation closes both amplicon ends; the kit end processing and ligating ends are not stated in the article.")]


def protocol_graph():
    graph = ProtocolGraph("TeloPCR-seq", authority=SOURCE)
    chromosome = graph.input(
        "chromosome_end", "S. pombe chromosome end with native telomere terminus",
        MaterialKind.BIOLOGICAL, state=END.scene(), primary=True)
    anchor = graph.input(
        "anchor", "5′-phosphorylated, 3′-AmC3 single-stranded terminal anchor", MaterialKind.ADAPTER,
        state=ANCHOR, source=SOURCE + " (Materials and Methods)")
    circligase = graph.input(
        "circligase", "CircLigase II ssDNA ligase (Epicentre)",
        MaterialKind.CATALYST)
    anchor_conditions = graph.input(
        "anchor_ligation_conditions", "CircLigase II kit buffers with added betaine",
        MaterialKind.CONDITION, source=SOURCE + " (Materials and Methods)")
    anchored = graph.product(
        "anchored_end", "anchor-tagged native chromosome terminus",
        MaterialKind.MOLECULAR, state=anchored_end(), inferred=True,
        source=SOURCE + " (anchor junction not explicitly sequenced)")
    graph.react(
        "attach_anchor", "Attach the single-stranded anchor (60 °C, 2 h)",
        StepKind.LIGATION,
        ((chromosome, InputRole.TEMPLATE), (anchor, InputRole.STRUCTURAL),
         (circligase, InputRole.CATALYST), (anchor_conditions, InputRole.CONDITION)), (anchored,),
        geometry=reported_adapter_end(
            "TeloPCR anchor", kind="single-strand", polarity="5-prime",
            terminal_sequence=ANCHOR, substrate_scenes=(chromosome.state,),
            statement="The Methods give a 5′ phosphate and a 3′ AmC3 blocker; CircLigase joins the anchor 5′ end to the native telomere 3′ end."))
    stop_source = SOURCE + " Materials and Methods, Telo-PCR (PMC5561429 JATS line 48)"
    heat = graph.input("anchor_heat_stop", "80 °C for 10 min", MaterialKind.CONDITION,
                       source=stop_source)
    stopped_anchor = graph.product("stopped_anchor_ligation", "Anchor-ligated DNA after heat stop",
                                   MaterialKind.MOLECULAR, state=anchored.state, inferred=True)
    graph.react("stop_anchor_ligation", "Heat-stop the anchor ligation before PCR",
                StepKind.THERMAL_TREATMENT,
                ((anchored, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (stopped_anchor,), changes_molecule=False, source=stop_source)
    graph.declare_reviewed_scope((heat.id, "stop_anchor_ligation"), stop_source)
    subtelomere_primer = graph.input(
        "subtelomere_primer", "chromosome-end-specific subtelomere PCR primer",
        MaterialKind.OLIGO, state=(SUBTELOMERIC_PRIMER_1, SUBTELOMERIC_PRIMER_2),
        source=SOURCE + " (Materials and Methods)")
    anchor_order = Construct([Segment("anchor PCR primer", ANCHOR_PCR_PRIMER, "r3")],
                             name="Shared terminal-anchor PCR primer")
    anchor_primer = graph.input(
        "anchor_primer", "shared terminal-anchor PCR primer", MaterialKind.OLIGO,
        state=anchor_order, source=SOURCE + " (Materials and Methods)")
    polymerase = graph.input(
        "pcr_polymerase",
        "Taq (Roche, 5% DMSO; primer 1), iProof GC buffer (primer 2) or LongAmp Taq 2X; 45 cycles, 2 µL ligation per 50 µL",
        MaterialKind.CATALYST)
    allocation_source = "Bennett et al., Materials and Methods, PMC5561429 line 48"
    templates = [graph.product(f"anchored_pcr_aliquot_{index}", "One 2 µL ligation contribution",
                               MaterialKind.MOLECULAR, state=stopped_anchor.state)
                 for index in range(1,7)]
    reserve = graph.product("unallocated_anchor_product", "Ligation preparation outside the PCR aliquots",
                            MaterialKind.MOLECULAR, state=stopped_anchor.state)
    graph.react("allocate_telomere_pcr", "Allocate ligation material to six independent PCRs",
                StepKind.SPLIT, ((stopped_anchor, InputRole.TEMPLATE),), (*templates,reserve),
                source=allocation_source)
    graph.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                                 "Untransferred amount and subsequent fate are unassigned."))
    amplicons = []
    geometry = StrandPCRGeometry(
        anchored.state,
        (PCRStrandContact("G-rich strand", anchor_primer.id, anchor_order, len(ANCHOR)),),
        "The source anchor primer contacts the ligated anchor on the denatured G-rich strand. "
        "The chromosome-specific subtelomeric site and paired product remain unresolved.")
    for index, template in enumerate(templates, 1):
        suffix = "" if index == 1 else f"_{index}"
        product = graph.product("amplicon"+suffix, f"TeloPCR reaction {index}",
                                MaterialKind.MOLECULAR, state=AMPLICON, inferred=True)
        graph.react("telomere_pcr"+suffix, "Amplify from the subtelomere to the terminal anchor",
                    StepKind.PCR,
                    ((template, InputRole.TEMPLATE), (subtelomere_primer, InputRole.STRUCTURAL),
                     (anchor_primer, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                    (product,), geometry=geometry, source=allocation_source)
        amplicons.append(product)
    graph.declare_reviewed_scope(("allocate_telomere_pcr","telomere_pcr_2","telomere_pcr_3",
                                  "telomere_pcr_4","telomere_pcr_5","telomere_pcr_6"),
                                 allocation_source)
    pooled = graph.product("pooled", "pooled TeloPCR products (6 × 50 µL)",
                           MaterialKind.MOLECULAR, state=AMPLICON, inferred=True)
    graph.react("pool_pcr", "Pool six 50 µL PCR reactions", StepKind.POOL,
                tuple((amplicon, InputRole.TEMPLATE) for amplicon in amplicons),
                (pooled,), changes_molecule=False)
    filters = graph.input("primer_removal", "Amicon Ultra 0.5 mL centrifugal filter",
                          MaterialKind.SELECTION)
    retentate = graph.product("concentrated_pcr", "Concentrated, buffer-exchanged PCR retentate",
                              MaterialKind.MOLECULAR, state=AMPLICON, inferred=True)
    filtrate = graph.product("filter_filtrate", "Excluded centrifugal filtrate", MaterialKind.WASTE)
    graph.react("remove_primers", "Concentrate and buffer-exchange the PCR pool by centrifugal filtration",
                StepKind.CLEANUP,
                ((pooled, InputRole.TEMPLATE),(filters, InputRole.SELECTION)),
                (retentate, filtrate), changes_molecule=False)
    graph.discard(filtrate, "Excluded centrifugal filtrate; exact DNA and primer recovery remain open.")
    column = graph.input("purification_column", "Qiagen PCR purification supplies",
                         MaterialKind.SELECTION)
    water = graph.input("column_dilution_water", "100 µL water added before column purification",
                        MaterialKind.CONDITION)
    diluted = graph.product("diluted_retentate", "Buffer-exchanged PCR retentate diluted with water",
                            MaterialKind.MOLECULAR,state=retentate.state,inferred=True)
    graph.react("dilute_retentate","Dilute the retentate before column purification",StepKind.GENERIC,
                ((retentate,InputRole.TEMPLATE),(water,InputRole.CONDITION)),(diluted,),
                changes_molecule=False)
    purified = graph.product("purified", "Recovered telomere PCR DNA",
                             MaterialKind.MOLECULAR, state=AMPLICON, inferred=True)
    column_waste = graph.product("free_primers", "Excluded column flow-through and washes",
                                 MaterialKind.WASTE)
    graph.react("purify_pcr", "Recover the diluted DNA by column purification",
                StepKind.CLEANUP,
                ((diluted, InputRole.TEMPLATE),(column, InputRole.SELECTION)), (purified,column_waste), changes_molecule=False)
    graph.discard(column_waste, "Excluded during column purification; exact carryover remains open.")
    guide = "PacBio 250 bp Amplicon Library Checklist 001-214-501-06, printed pp. 4–7"

    def recover_on_beads(key, incoming, label, reference):
        beads = graph.input(key + "_beads", "AMPure PB beads in the reference workup",
                            MaterialKind.SELECTION, inferred=True, source=reference)
        retained = graph.product(key + "_eluate", "Selected product recovered from beads",
                                 MaterialKind.MOLECULAR, state=incoming.state, inferred=True)
        other = graph.product(key + "_supernatant", "Initial cleared supernatant collected separately",
                              MaterialKind.MOLECULAR, inferred=True)
        washes = graph.product(key + "_washes", "Removed bead washes", MaterialKind.WASTE)
        graph.react(key, label, StepKind.CLEANUP,
                    ((incoming, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (retained, other, washes), source=reference)
        graph.mark_terminal(Terminal(other.id, Disposition.STORED,
                                     "The reference guide retains the initial supernatant separately."))
        graph.discard(washes, "The reference guide removes bead washes before elution.")
        return retained

    repair_mix = graph.input("end_repair_mix", "PacBio End Repair Mix, reference kit",
                             MaterialKind.CATALYST, inferred=True, source=guide)
    repair_reagents = graph.input("end_repair_reagents", "PacBio reference ATP and dNTP inventory",
                                  MaterialKind.MOLECULAR, inferred=True, source=guide)
    repair_program = graph.input("end_repair_program", "25 °C for 15 minutes, then hold at 4 °C",
                                 MaterialKind.CONDITION, inferred=True, source=guide)
    blunt = graph.product("polished_amplicon", "Representative blunt PCR duplex",
                          MaterialKind.MOLECULAR, inferred=True,
                          state=blunt_duplex_scene(AMPLICON, five_prime_phosphates=(None, None)))
    graph.react("end_prep", "INFERRED — polish the amplicon ends",
                StepKind.END_REPAIR, ((purified, InputRole.TEMPLATE),
                                      (repair_mix, InputRole.CATALYST),
                                      (repair_reagents, InputRole.STRUCTURAL),
                                      (repair_program, InputRole.CONDITION)),
                (blunt,), source=guide)
    repaired = recover_on_beads("recover_end_repair", blunt,
                                "INFERRED — recover the end-repaired amplicon", guide)
    tail_enzyme = graph.input("atail_polymerase", "Klenow exo-minus in the PacBio reference",
                              MaterialKind.CATALYST, inferred=True, source=guide)
    datp = graph.input("atail_datp", "PacBio reference dATP",
                       MaterialKind.MOLECULAR, inferred=True, source=guide)
    tail_program = graph.input("atail_program", "37 °C for 60 minutes, then hold at 4 °C",
                               MaterialKind.CONDITION, inferred=True, source=guide)
    prepared_view = dA_tailed_scene(
        EndPreparedDuplex(Construct(repaired.state.strands["top"].segs),
                          five_prime_phosphate=None, overhang_inferred=True),
        label="INFERRED — period PacBio 250 bp A-tailed amplicon")
    tailed = graph.product("tailed_amplicon", "Reference PCR duplex with opposed 3′ dA ends",
                           MaterialKind.MOLECULAR, state=prepared_view, inferred=True)
    graph.react("a_tail", "INFERRED — A-tail the recovered amplicon", StepKind.TAILING,
                ((repaired, InputRole.TEMPLATE), (tail_enzyme, InputRole.CATALYST),
                 (datp, InputRole.STRUCTURAL), (tail_program, InputRole.CONDITION)),
                (tailed,), source=guide)
    prepared = recover_on_beads("recover_a_tailed", tailed,
                                 "INFERRED — recover the dA-tailed amplicon for ligation", guide)
    graph.declare_reviewed_scope((
        "end_repair_mix", "end_repair_reagents", repair_program.id, "end_prep",
        "recover_end_repair_beads", "recover_end_repair", "atail_polymerase",
        "atail_datp", tail_program.id, "a_tail",
        "recover_a_tailed_beads", "recover_a_tailed",
    ), guide + "; study kit revision unassigned.")
    stock = Scene()
    stock.strand("PacBio kit hairpin stock", [Segment("unassigned stock", "[hairpin strands and ends unassigned]", placeholder=True)])
    hairpins = graph.input(
        "hairpins", "PacBio SMRTbell hairpin adapters (kit-supplied)", MaterialKind.ADAPTER,
        state=stock, inferred=True, source=SOURCE + " (historical stock strands unassigned)")
    finish_guide = "PacBio 250 bp Amplicon Library Checklist 001-214-501-06, printed pp. 8–9"
    smrt_ligase = graph.input("smrt_ligase", "SMRTbell ligase", MaterialKind.CATALYST)
    ligation_buffer = graph.input("smrt_ligation_buffer", "Reference Template Prep Buffer",
                                  MaterialKind.CONDITION, source=finish_guide, inferred=True)
    ligation_atp = graph.input("smrt_ligation_atp", "Reference ATP cofactor",
                               MaterialKind.CONDITION, source=finish_guide, inferred=True)
    *insert, _ = prepared.state.strands["top"].segs
    selected_bell = replace(SMRTBELL, insert=Construct(insert, name=AMPLICON.name))
    circuit = smrtbell_circuit(selected_bell)
    library = graph.product(
        "library", SMRTBELL.name, MaterialKind.LIBRARY, state=circuit,
        inferred=True, source=SOURCE + " (PacBio hairpin-body bases unavailable)")
    graph.react(
        "ligate_hairpins", "Ligate hairpins to both amplicon ends", StepKind.LIGATION,
        ((prepared, InputRole.TEMPLATE), (hairpins, InputRole.STRUCTURAL),
         (ligation_buffer, InputRole.CONDITION), (ligation_atp, InputRole.CONDITION),
         (smrt_ligase, InputRole.CATALYST)), (library,),
        geometry=AdapterLigationGeometry.unavailable(
            "The article delegates preparation to the historical ~250 bp PacBio protocol. "
            "The exact Yale kit revision, stock strands and sealed junction bases remain open.",
            prepared.state, hairpins.state))
    graph.annotate(DetailView(
        "ligate_hairpins", "INFERRED — period PacBio 250 bp A/T ligation contact",
        "PacBio checklist 001-214-501-06 uses A-tailed amplicons and an overhang adapter. "
        "Each local dT is inferred as the complementary base at an opposite insert end. "
        "The exact Yale protocol revision and complete hairpin remain unassigned.",
        historical_hairpin_contact(prepared.state, hairpins.state),
    ))
    graph.annotate(DetailView(
        "ligate_hairpins", "INFERRED — period PacBio 250 bp A/T sealed junctions",
        "The reference preserves the paired dA/dT at each sealed end. The locally shown stems "
        "omit the distal loops. The original sequencing run's hairpin order remains unassigned.",
        historical_hairpin_junctions(prepared.state),
    ))
    heat = graph.input("ligase_inactivation_heat", "Reference ligase heat inactivation",
                       MaterialKind.CONDITION, inferred=True, source=finish_guide)
    cooled = graph.product("cooled_ligation_mixture", "Ligation mixture after heat inactivation",
                           MaterialKind.MOLECULAR, state=library.state, inferred=True)
    graph.react("inactivate_hairpin_ligase", "INFERRED — heat-inactivate the ligase and cool",
                StepKind.THERMAL_TREATMENT, ((library, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (cooled,), changes_molecule=False, source=finish_guide)
    exo3 = graph.input("exonuclease_iii", "Exonuclease III in the reference workup",
                       MaterialKind.CATALYST, inferred=True, source=finish_guide)
    exo7 = graph.input("exonuclease_vii", "Exonuclease VII in the reference workup",
                       MaterialKind.CATALYST, inferred=True, source=finish_guide)
    treated = graph.product("exonuclease_treated_circles",
                            "Selected circles in the exonuclease-treated mixture",
                            MaterialKind.MOLECULAR, state=library.state, inferred=True)
    graph.react("digest_failed_ligations", "INFERRED — treat the ligation mixture with exonucleases",
                StepKind.DIGESTION, ((cooled, InputRole.TEMPLATE), (exo3, InputRole.CATALYST),
                                     (exo7, InputRole.CATALYST)), (treated,), source=finish_guide)
    recovered = recover_on_beads("recover_circles", treated,
                                  "INFERRED — recover the treated circles", finish_guide)
    graph.declare_reviewed_scope((ligation_buffer.id, ligation_atp.id,
                                  heat.id, 'inactivate_hairpin_ligase',
                                  exo3.id, exo7.id, 'digest_failed_ligations',
                                  'recover_circles_beads', 'recover_circles'), finish_guide)
    run_source = SOURCE + " Results, Development of the telomere amplification and sequencing protocol."
    instrument = graph.input("pacbio_rs", "PacBio RS instrument", MaterialKind.CONDITION,
                             source=run_source)
    submitted = graph.product("submitted_library", "Selected circular library at PacBio RS acquisition",
                              MaterialKind.LIBRARY, state=recovered.state, inferred=True)
    graph.react("submit_pacbio_rs", "Submit the prepared circles for PacBio RS acquisition",
                StepKind.GENERIC, ((recovered, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((instrument.id, "submit_pacbio_rs", submitted.id), run_source)
    graph.sequence(submitted, smrtbell_sequencing_plan(
        selected_bell, circuit,
        limitation="The paper specifies PacBio RS circular consensus sequencing but does not print the proprietary hairpin primer-site bases; reads lacking both amplifying primers (≤2 mismatches) or any GGTTAC were excluded computationally."))
    graph.annotate(SourceDiscrepancy(
        "remove_primers", "Free-primer removal device named differently",
        (SourceClaim("Materials and Methods, Telo-PCR (PMC5561429 JATS line 48)",
                     "Amicon Ultra 0.5 mL centrifugal filter (Millipore), then Qiagen PCR purification kit"),
         SourceClaim("Figure 1A legend (PMC5561429 JATS line 374)",
                     "purified to remove free primers using a Microcon concentrator")),
        "The model follows the Methods: Amicon Ultra 0.5 mL filtration followed by column purification.",
        "Both statements are in the published FEBS Letters article (author manuscript, PMC5561429).",
        "Both are Millipore centrifugal concentrators; the article does not state the filter cut-off, so which device or whether both were used is unresolved."))
    graph.declare_reviewed_scope((
        "chromosome_end", "anchor", "circligase", "anchor_ligation_conditions", "attach_anchor",
        "subtelomere_primer", "anchor_primer", "pcr_polymerase", "telomere_pcr",
        "pool_pcr", "primer_removal", "remove_primers",
        "purification_column", "column_dilution_water", "dilute_retentate", "purify_pcr",
        "hairpins", "smrt_ligase", "ligate_hairpins",
        "library"), SOURCE)
    return graph.require_publishable()
