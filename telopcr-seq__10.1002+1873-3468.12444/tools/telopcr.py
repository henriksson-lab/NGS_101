"""TeloPCR-seq molecular workflow (Bennett et al. 2016)."""
from __future__ import annotations
from copy import deepcopy
from dataclasses import replace
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from chemdraw import Construct, Scene, Segment, complement_segments, oligo, revcomp
from dumbbell import (Dumbbell, dumbbell_rows, smrtbell_circuit,
                      smrtbell_sequencing_plan)
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene, ligation_product_scene
from hairpin import Hairpin
from pcr import PCRStrandContact, StrandPCRGeometry
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SourceClaim, SourceDiscrepancy, StepKind, Terminal)
from telomere import TelomereEnd
import pacbio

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
# (Methods, "Initial pipeline") without printing the hairpin. Following the 2026-12-20
# standard-chemistry rule, the closed molecule is drawn with the widely published PacBio
# SMRTbell overhang hairpin (stem TCTCTCTC, 27-base loop), marked inferred. The adapter dT
# that pairs with each insert dA is carried in the sealed insert, so the drawn hairpin body
# stops before that dT.
STANDARD_SMRTBELL_HAIRPIN = pacbio.SMRTBELL_OVERHANG_BODY
SMRTBELL = Dumbbell(AMPLICON, STANDARD_SMRTBELL_HAIRPIN, STANDARD_SMRTBELL_HAIRPIN,
                    name="INFERRED — PacBio SMRTbell with the standard overhang hairpin",
                    insert_overhang="", adapter_overhang="",
                    left_stem_length=8, right_stem_length=8)
SOURCE = "Bennett et al., FEBS Letters (2016), doi:10.1002/1873-3468.12444"
SUBTELOMERE_EVIDENCE = "Published Supplemental Document 1, p. 3, subtelomere figure and highlighted sites"
ARCHIVE_SAMPLE = "SRR1425916"
ARCHIVE_SPOTS = 58_688
ARCHIVE_MEAN_LENGTH = 184.8
REPORTED_TELOMERES = 31_799
ARCHIVE_SOURCE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=859616&retmode=xml"
PERIOD_OVERHANG_GUIDE = (
    "https://manualzilla.com/doc/5725986/guide---pacific-biosciences-template-preparation-and-sequ..."
)
PHAM_CONTROL_SOURCE = "https://link.springer.com/article/10.1007/s00438-016-1167-2"
PERIOD_OVERHANG_CAP = Hairpin(
    "PacBio 2013 T-overhang comparator", STANDARD_SMRTBELL_HAIRPIN + "T",
    stem_len=8, overhang_3_len=1,
)
C2_CONTACT = "AACGGAGGAGGAGGA"


def period_overhang_reference():
    """Computed C2 match on the published overhang cap in the distinct control."""
    cap = PERIOD_OVERHANG_CAP
    loop_site = revcomp(C2_CONTACT)
    before, after = cap.loop.split(loop_site)
    scene = Scene()
    scene.strand("cap", (
        Segment("5′ phosphorylated stem arm", cap.left_stem),
        Segment("loop before C2 contact", before),
        Segment("C2 contact on the loop", loop_site),
        Segment("loop after C2 contact", after),
        Segment("return stem arm", cap.right_stem),
        Segment("3′ dT overhang", cap.overhang_3),
    ), label="Published 44-base T-overhang hairpin, ordered strand")
    scene.anneal("primer", (Segment("C2 primer's 3′ contact", C2_CONTACT),), to="cap",
                 pair=("C2 primer's 3′ contact", "C2 contact on the loop"),
                 label="C2 binding interval computed on the period reference")
    return scene

def historical_hairpin_contact(prepared, donor):
    """Conditional local pairing under the period PacBio 250 bp A/T protocol."""
    scene = deepcopy(prepared)
    *arms, tail = donor.strands["hairpin"].segs
    body = Segment("standard hairpin body", "".join(part.top for part in arms), inferred=True)
    for substrate in ("top", "bottom"):
        arm = f"reference hairpin arm at the {substrate} strand end"
        scene.anneal(arm, (body, tail), to=substrate,
                     pair=(tail.name, f"{substrate} 3-prime dA"), unpaired=(body.name,),
                     label="INFERRED — historical PacBio A/T contact")
        scene.overhang(arm, tail.name, polarity="3-prime", owner="adapter",
                       text="Reference hairpin dT pairs with insert dA")
    return scene


def historical_sealed_insert(prepared):
    """Preserve both conditional A/T base pairs after sealing the 250 bp reference."""
    dt = Segment("reference adapter dT", "T", inferred=True)
    *amplicon, actual_tail = prepared.strands["top"].segs
    da = replace(actual_tail, name="reference insert dA", inferred=True)
    return Construct((dt, *amplicon, da), name=AMPLICON.name)


def historical_hairpin_junctions(sealed_insert):
    """Local sealed seams for the vendor A/T reference, with loops outside the view."""
    product = Construct((
        Segment("left hairpin stem window", "XXXXXX", placeholder=True),
        *sealed_insert.segments,
        Segment("right hairpin stem window", "XXXXXX", placeholder=True),
    ))
    return ligation_product_scene(product, sealed_insert.segments[1].name, sealed_insert.segments[-1].name,
                                  label="Conditional sealed PacBio A/T junctions")


def oligos():
    return (
        oligo("5′-phosphorylated terminal anchor, 3′ AmC3 blocked",
              (Segment("anchor", ANCHOR),), five="5′-[Phos]", three="[AmC3]-3′"),
        oligo("Subtelomeric PCR primer 1", (Segment("primer 1", SUBTELOMERIC_PRIMER_1),)),
        oligo("Subtelomeric PCR primer 2", (Segment("primer 2", SUBTELOMERIC_PRIMER_2),)),
        oligo("Anchor PCR primer", (Segment("anchor PCR primer", ANCHOR_PCR_PRIMER),)),
    )

def reference_end(*, anchored: bool = False) -> Scene:
    """Use the published cloned primer 1 footprint on a representative native end."""
    duplex = [Segment("Subtelomeric primer 1 reference site", SUBTELOMERIC_PRIMER_1),
              Segment("Duplex telomere", END.duplex, "r1")]
    overhang = Segment("G-rich 3′ overhang", END.overhang, "r2")
    seen = [*duplex, overhang]
    if anchored:
        seen.append(Segment("terminal anchor", ANCHOR, "r3"))
    scene = Scene()
    scene.strand("G-rich strand", seen, label="Reference G-rich strand", mod3="[AmC3]" if anchored else "")
    opposite = complement_segments(duplex)
    scene.anneal("C-rich strand", opposite, to="G-rich strand",
                 pair=(opposite[0].name, duplex[-1].name), label="Reference C-rich strand")
    if anchored:
        scene.mark("G-rich strand", "terminal anchor", "Ligated terminal anchor")
    else:
        scene.mark("G-rich strand", overhang.name, "Native terminal overhang")
    return scene


def protocol_graph():
    graph = ProtocolGraph("TeloPCR-seq", authority=SOURCE)
    chromosome = graph.input(
        "chromosome_end", "S. pombe chromosome end with native telomere terminus",
        MaterialKind.BIOLOGICAL, state=reference_end(), primary=True)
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
        MaterialKind.MOLECULAR, state=reference_end(anchored=True), inferred=True,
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
    subtelomere_order = Construct([Segment("subtelomeric PCR primer 1", SUBTELOMERIC_PRIMER_1)],
                                  name="Subtelomeric primer 1")
    subtelomere_primer = graph.input(
        "subtelomere_primer", "Selected subtelomeric PCR primer 1",
        MaterialKind.OLIGO, state=subtelomere_order, source=SOURCE + " (Materials and Methods)")
    anchor_order = Construct([Segment("anchor PCR primer", ANCHOR_PCR_PRIMER, "r3")],
                             name="Shared terminal-anchor PCR primer")
    anchor_primer = graph.input(
        "anchor_primer", "shared terminal-anchor PCR primer", MaterialKind.OLIGO,
        state=anchor_order, source=SOURCE + " (Materials and Methods)")
    polymerase = graph.input(
        "pcr_polymerase",
        "Taq (Roche, 5% DMSO; selected primer 1 branch), 45 cycles, 2 µL ligation per 50 µL",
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
        (PCRStrandContact("G-rich strand", anchor_primer.id, anchor_order, len(ANCHOR)),
         PCRStrandContact("C-rich strand", subtelomere_primer.id, subtelomere_order, len(SUBTELOMERIC_PRIMER_1))),
        "The anchor primer contacts the ligated anchor on the G-rich strand. Primer 1 contacts "
        "the complementary C-rich site of the published cloned subtelomere. These local contacts "
        "do not assign all chromosomes or exact native repeat lengths. " + SUBTELOMERE_EVIDENCE)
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
    pooled = graph.product("pooled", "pooled TeloPCR products",
                           MaterialKind.MOLECULAR, state=AMPLICON, inferred=True)
    pool_volume = graph.input("pool_volumes", "six 50 µL reactions", MaterialKind.CONDITION,
                              source=SOURCE + " (Materials and Methods)")
    graph.react("pool_pcr", "Pool the TeloPCR reactions", StepKind.POOL,
                (*((amplicon, InputRole.TEMPLATE) for amplicon in amplicons),
                 (pool_volume, InputRole.CONDITION)),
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

    def recover_on_beads(key, incoming, label, reference, elution_volume):
        beads = graph.input(key + "_beads", "1.8× AMPure PB beads with two 70% ethanol washes",
                            MaterialKind.SELECTION, inferred=True, source=reference)
        elution = graph.input(key + "_elution_buffer", f"{elution_volume} µL reference Elution Buffer",
                              MaterialKind.CONDITION, inferred=True, source=reference)
        retained = graph.product(key + "_eluate", "Selected product in the bead eluate",
                                 MaterialKind.MOLECULAR, state=incoming.state, inferred=True)
        other = graph.product(key + "_supernatant", "Initial cleared supernatant collected separately",
                              MaterialKind.MOLECULAR, inferred=True)
        washes = graph.product(key + "_washes", "Removed bead washes", MaterialKind.WASTE)
        graph.react(key, label, StepKind.CLEANUP,
                    ((incoming, InputRole.TEMPLATE), (beads, InputRole.SELECTION),
                     (elution, InputRole.CONDITION)),
                    (retained, other, washes), changes_molecule=False, source=reference)
        graph.declare_reviewed_scope((elution.id,), reference)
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
                                "INFERRED — recover the end-repaired amplicon", guide, 20)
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
                 (datp, InputRole.NUCLEOTIDES), (tail_program, InputRole.CONDITION)),
                (tailed,), source=guide)
    prepared = recover_on_beads("recover_a_tailed", tailed,
                                "INFERRED — recover the dA-tailed amplicon for ligation", guide, 20)
    graph.declare_reviewed_scope((
        "end_repair_mix", "end_repair_reagents", repair_program.id, "end_prep",
        "recover_end_repair_beads", "recover_end_repair", "atail_polymerase",
        "atail_datp", tail_program.id, "a_tail",
        "recover_a_tailed_beads", "recover_a_tailed",
    ), guide + "; study kit revision unassigned.")
    stock = Scene()
    cap = PERIOD_OVERHANG_CAP
    stock.strand("hairpin", [Segment("stem arm", cap.left_stem, inferred=True),
                             Segment("loop", cap.loop, "r1", inferred=True),
                             Segment("stem arm'", cap.right_stem, inferred=True),
                             Segment("dT overhang", "T", inferred=True)],
                 label="INFERRED — standard SMRTbell overhang hairpin", mod5="P")
    hairpins = graph.input(
        "hairpins", "PacBio Overhang Adapter (standard SMRTbell hairpin, inferred)", MaterialKind.ADAPTER,
        state=stock, inferred=True,
        source="Standard PacBio SMRTbell overhang hairpin; the Yale stock itself is not printed")
    finish_guide = "PacBio 250 bp Amplicon Library Checklist 001-214-501-06, printed pp. 8–9"
    smrt_ligase = graph.input("smrt_ligase", "Ligase from the reference template prep kit",
                              MaterialKind.CATALYST, inferred=True, source=finish_guide)
    ligation_buffer = graph.input("smrt_ligation_buffer", "Reference Template Prep Buffer",
                                  MaterialKind.CONDITION, source=finish_guide, inferred=True)
    ligation_atp = graph.input("smrt_ligation_atp", "Reference ATP cofactor",
                               MaterialKind.CONDITION, source=finish_guide, inferred=True)
    sealed_insert = historical_sealed_insert(prepared.state)
    selected_bell = replace(SMRTBELL, insert=sealed_insert)
    circuit = smrtbell_circuit(selected_bell)
    library = graph.product(
        "library", "PacBio circular library", MaterialKind.LIBRARY, state=tuple(dumbbell_rows(selected_bell)),
        chemical_state=selected_bell, inferred=True,
        source=finish_guide + " (A/T class; standard SMRTbell hairpin drawn as inferred)")
    graph.react(
        "ligate_hairpins", "INFERRED — ligate hairpins to both amplicon ends", StepKind.LIGATION,
        ((prepared, InputRole.TEMPLATE), (hairpins, InputRole.STRUCTURAL),
         (ligation_buffer, InputRole.CONDITION), (ligation_atp, InputRole.CONDITION),
         (smrt_ligase, InputRole.CATALYST)), (library,),
        source=finish_guide,
        geometry=reported_adapter_end(
            "standard SMRTbell overhang hairpin", kind="cohesive", polarity="3-prime",
            terminal_sequence="T", body_sequence=PERIOD_OVERHANG_CAP.sequence[:-1],
            substrate_scenes=(prepared.state,), inferred=True,
            statement="INFERRED — the period 250 bp checklist ligates an overhang adapter to "
                      "dA-tailed amplicons. The standard SMRTbell hairpin's 3′ dT pairs with each "
                      "insert dA; the Yale stock itself is not printed."))
    graph.annotate(DetailView(
        "ligate_hairpins", "INFERRED — period PacBio 250 bp A/T ligation contact",
        "PacBio checklist 001-214-501-06 uses A-tailed amplicons and an overhang adapter. "
        "It adds the adapter to the amplicon before introducing ligase. "
        "Each local dT is inferred as the complementary base at an opposite insert end. "
        "The Yale stock is drawn as the standard SMRTbell hairpin (inferred).",
        historical_hairpin_contact(prepared.state, hairpins.state),
    ))
    graph.annotate(DetailView(
        "ligate_hairpins", "INFERRED — period PacBio 250 bp A/T sealed junctions",
        "The reference preserves the paired dA/dT at each sealed end. The locally shown stems "
        "omit the distal loops. The original sequencing run's hairpin order remains unassigned.",
        historical_hairpin_junctions(sealed_insert),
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
    graph.react("digest_failed_ligations", "INFERRED — digest failed ligation products and retain circles",
                StepKind.DIGESTION, ((cooled, InputRole.TEMPLATE), (exo3, InputRole.CATALYST),
                                     (exo7, InputRole.CATALYST)), (treated,), source=finish_guide)
    recovered = recover_on_beads("recover_circles", treated,
                                 "INFERRED — recover the treated circles", finish_guide, 10)
    graph.declare_reviewed_scope((smrt_ligase.id, ligation_buffer.id, ligation_atp.id, "ligate_hairpins",
                                  heat.id, 'inactivate_hairpin_ligase',
                                  exo3.id, exo7.id, 'digest_failed_ligations',
                                  'recover_circles_beads', 'recover_circles'), finish_guide)
    read_setup = "Historical PacBio 250 bp checklist 001-214-501-06, printed pp. 9–10; exact Yale run setup unassigned"
    qc = graph.product("recovered_circle_qc", "Recovered circular library reserved for QC",
                       MaterialKind.MOLECULAR, state=recovered.state, inferred=True)
    stock = graph.product("recovered_circle_stock", "Recovered circles carried to primer annealing",
                          MaterialKind.LIBRARY, state=recovered.state, inferred=True)
    graph.react("sample_library_qc", "INFERRED — set aside circular library material for concentration and sizing",
                StepKind.SPLIT, ((recovered, InputRole.TEMPLATE),), (stock, qc),
                changes_molecule=False, source=read_setup)
    qc_method = graph.input("rs_library_qc_method",
                            "NanoDrop or Qubit quantification and a Bioanalyzer size check",
                            MaterialKind.CONDITION, source=read_setup)
    measured = graph.product("assayed_circle_qc", "Assayed circular-library QC material", MaterialKind.QC)
    measurements = graph.product("rs_library_measurements", "Measured library concentration and insert size",
                                 MaterialKind.CONDITION)
    graph.react("measure_library_qc", "INFERRED — check circular-library concentration and size",
                StepKind.GENERIC, ((qc, InputRole.ANALYTE), (qc_method, InputRole.CONDITION)),
                (measured, measurements), changes_molecule=False, source=read_setup)
    graph.mark_terminal(Terminal(measured.id, Disposition.QC, "Separate pre-annealing library QC."))
    calculator_source = (read_setup + "; delegated PacBio Template Preparation and Sequencing Guide "
                          "000-710-821-13, printed pp. 28–32.")
    calculator = graph.input("rs_binding_calculator", "RS Remote Binding Calculator",
                             MaterialKind.CONDITION, source=calculator_source)
    conditions = graph.product("rs_binding_conditions", "Calculated primer annealing and polymerase binding conditions",
                               MaterialKind.CONDITION)
    graph.react("calculate_rs_binding_setup", "INFERRED — use library measurements to set up annealing and binding",
                StepKind.GENERIC, ((measurements, InputRole.CONDITION), (calculator, InputRole.CONDITION)),
                (conditions,), changes_molecule=False, source=calculator_source)
    primer = graph.input("pacbio_sequencing_primer", "PacBio sequencing primer for the RS setup",
                         MaterialKind.OLIGO, source=read_setup)
    primed = graph.product("primed_library", "Primer-annealed circles", MaterialKind.LIBRARY,
                           state=stock.state, inferred=True)
    graph.react("anneal_rs_primer", "Anneal the sequencing primer to a hairpin", StepKind.HYBRIDIZATION,
                ((stock, InputRole.TEMPLATE), (primer, InputRole.STRUCTURAL), (conditions, InputRole.CONDITION)),
                (primed,), source=read_setup)
    polymerase = graph.input("pacbio_rs_polymerase", "Sequencing polymerase for the RS setup",
                            MaterialKind.MOLECULAR, source=read_setup)
    bound = graph.product("bound_library", "Polymerase-bound circular library", MaterialKind.LIBRARY,
                          state=primed.state, inferred=True)
    graph.react("bind_rs_polymerase", "Bind the polymerase to the primer-annealed circles", StepKind.BINDING,
                ((primed, InputRole.TEMPLATE), (polymerase, InputRole.STRUCTURAL), (conditions, InputRole.CONDITION)),
                (bound,),
                changes_molecule=False, source=read_setup)
    graph.declare_reviewed_scope(("sample_library_qc", qc.id, qc_method.id, "measure_library_qc",
                                  primer.id, "anneal_rs_primer", polymerase.id,
                                  "bind_rs_polymerase"), read_setup)
    graph.declare_reviewed_scope((measurements.id, calculator.id, "calculate_rs_binding_setup", conditions.id),
                                 calculator_source)
    run_source = SOURCE + " Results, Next-generation sequencing and analysis of telomeric repeats."
    instrument = graph.input("pacbio_rs", "PacBio RS instrument", MaterialKind.CONDITION,
                             source=run_source)
    submitted = graph.product("submitted_library", "Selected circular library at PacBio RS acquisition",
                              MaterialKind.LIBRARY, state=bound.state, chemical_state=selected_bell, inferred=True)
    graph.react("submit_pacbio_rs", "Submit the prepared circles for PacBio RS acquisition",
                StepKind.GENERIC, ((bound, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((instrument.id, "submit_pacbio_rs", submitted.id), run_source)
    graph.sequence(submitted, smrtbell_sequencing_plan(
        selected_bell, circuit,
        limitation="The paper specifies PacBio RS. The hairpins are drawn as the standard "
                   "SMRTbell overhang hairpin and the A/T seams follow the period checklist; both "
                   "are inferred because the study does not print its adapter or primer. Reads lacking either amplifying primer (≤2 "
                   "mismatches allowed) or any GGTTAC were excluded computationally."))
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
        "pool_pcr", "pool_volumes", "primer_removal", "remove_primers",
        "purification_column", "column_dilution_water", "dilute_retentate", "purify_pcr",
        "hairpins",
        "library"), SOURCE)
    return graph.require_publishable()
