"""Open-chromatin-anchored chromosome-conformation library chemistry.

HiCAR deliberately joins two unlike sequencing entries: a TruSeq Read 1 side reports the
restriction-fragment partner and a Nextera Read 2 side reports the Tn5-tagged accessible
anchor.  This module owns that hybrid construct and validates all four run primers.
"""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature, inline_sequence, panel, revcomp
from circular import CircularizationGeometry
from pcr import PCRGeometry
from protocol_graph import (DetailView, Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)
from protocol_model import chain, closed_circle, molecule, role


HICAR7_I0_WRITTEN = (
    "/5Phos/taGGTCTGAGTTCGCACAAAGGGAAGAGCGTCGTGTGGAGATGTGTATAAGAGACAG"
)
HICAR7_I0 = "TAGGTCTGAGTTCGCACAAAGGGAAGAGCGTCGTGTGG" + nx.ME
TRUSEQ_R1_SPLINT = "ACACGACGCTCTTCCGATCT"
I5 = il.NEBNEXT_I5_SET1["i501"]
I7 = "CAGCCTCG"
I501_PCR = il.nebnext_i5_primer(I5)
NEXTERA_I7_10_L = il.P7 + I7 + nx.S7 + nx.ME

SAMPLE_I5 = feature("hicar.i5", "sample_index", "fixed",
                    note="NEB i501 index carried by the defining library primer")
SAMPLE_I7 = feature("hicar.i7", "sample_index", "fixed",
                    note="Nextera i7-10-L index carried by the defining library primer")


def _seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    # Exact displayed arms come from the later protocol; application to 2022 is inferred.
    kw.setdefault("inferred", True)
    return Segment(name, top, tag, **kw)


def hicar_library() -> tuple[Construct, tuple]:
    """Finished HiCAR amplicon with its asymmetric primer geometry enforced."""
    lib = Construct([
        _seg("P5", il.P5, "p5"),
        _seg("i5 (i501)", I5, "cbc", feature=SAMPLE_I5),
        _seg("TruSeq Read 1 arm", il.TRUSEQ_READ1, "r1"),
        role("CviQI-cut interacting genomic DNA"),
        role("HiCAR7-mediated proximity-ligation junction"),
        role("Tn5-tagged accessible genomic DNA"),
        _seg("mosaic end reverse complement", nx.ME_RC, "me"),
        _seg("S7 reverse complement", nx.S7_RC, "s7"),
        _seg("i7 reverse complement", revcomp(I7), "cbc", feature=SAMPLE_I7),
        _seg("P7 reverse complement", il.P7_RC, "p7"),
    ], name="HiCAR open-to-all contact library")
    primers = (sp.TRUSEQ["R1"], sp.NEXTERA["I1"],
               sp.TRUSEQ["I2"], sp.NEXTERA["R2"])
    problems = sp.verify(lib, primers, required_roles=tuple(p.role for p in primers))
    if problems:
        raise ValueError("HiCAR hybrid library: " + "; ".join(problems))
    return lib, primers


def _contact_scene(label: str) -> Scene:
    return molecule(label, (
        role("CviQI-cut interacting genomic DNA"),
        role("HiCAR7 adapter region"),
        role("Tn5-tagged accessible genomic DNA"),
    ), junctions=(("CviQI-cut interacting genomic DNA", "HiCAR7 adapter region",
                  "proximity ligation"),
                 ("HiCAR7 adapter region", "Tn5-tagged accessible genomic DNA",
                  "Tn5 strand transfer")))


def hicar_workflow():
    initial = molecule("formaldehyde-crosslinked nuclei", (
        role("spatially proximal chromatin"), role("accessible regulatory DNA")))
    circle = closed_circle("NlaIII-trimmed HiCAR circle", (
        role("CviQI-cut interacting genomic DNA"),
        role("HiCAR7-mediated contact junction"),
        role("Tn5-tagged accessible genomic DNA"),
    ), closure_label="dilute intramolecular T4 ligation")
    return chain(initial, (
        ("Tagment accessible chromatin with Tn5 loaded with engineered HiCAR7",
         molecule("tagged accessible chromatin", (
             role("chromatin outside the accessible site"),
             role("HiCAR7 transferred strand"),
             role("accessible genomic DNA")),
             junctions=(("HiCAR7 transferred strand", "accessible genomic DNA",
                         "Tn5 strand transfer"),)),
         "HiCAR7 carries the Tn5 mosaic end and a single-stranded 5-prime TA-compatible flank; the defining protocol starts with 30,000–100,000 fixed cells."),
        ("Digest nuclei with CviQI and splint-ligate spatial partners in situ",
         _contact_scene("open-to-all proximity-ligation product"),
         "The TruseqR1 splint bridges the engineered adapter to a CviQI-cut partner. This is the contact-recording covalent junction; Read 1 and Read 2 later report opposite sides."),
        ("Reverse crosslinks and fill the staggered Tn5 gaps with T4 DNA polymerase",
         _contact_scene("repaired linear HiCAR contact"),
         "Gap repair completes the adapter-bearing duplex before the secondary restriction digest."),
        ("Digest purified DNA with NlaIII and circularize at low concentration",
         circle,
         "NlaIII shortens the contact product; dilute T4 ligation closes individual molecules in the 4C-like library-preparation step."),
        ("Treat the circularized material with PmeI before PCR",
         molecule("PmeI-treated HiCAR template pool", (
             role("circularized contact molecules and PmeI cleavage products"),)),
         "The defining Methods, step 5, digest the purified circle pool with PmeI for 1 hour at 37 °C before adding the inverse-PCR mix; the source does not identify every resulting molecular species."),
        ("Inverse-PCR between the splint side and mosaic-end side for 12 cycles",
         molecule("linear dual-index HiCAR amplicon", (
             role("P5, i501 and TruSeq Read 1 arm"),
             role("CviQI-cut interacting genomic DNA"),
             role("HiCAR7-mediated contact junction"),
             role("Tn5-tagged accessible genomic DNA"),
             role("mosaic end, S7, i7-10-L and P7"))),
         "Outward primers open the selected circle into the sequencing library. The TruSeq side produces R1 from the interacting partner and the Nextera side produces R2 from accessible chromatin."),
    ))


def oligos():
    return (
        f"Later 2023 HiCAR7-i0 (2022 source-version assignment unresolved; 5-prime phosphate retained) — {HICAR7_I0_WRITTEN}",
        "TruseqR1 splint — exact defining Table S1 oligo remains unresolved in this review",
        f"Later 2023 NEB primer i501 — {inline_sequence(I501_PCR, 'NEB i501 PCR primer')}",
        f"Later 2023 Nextera-pcr-i7-10-L — {inline_sequence(NEXTERA_I7_10_L, 'Nextera i7-10-L PCR primer')}",
    )


def _protocol_graph(final, primers) -> ProtocolGraph:
    source = "Wei et al., Molecular Cell (2022); doi:10.1016/j.molcel.2022.01.023"
    graph = ProtocolGraph("HiCAR", authority=source)
    nuclei = graph.input(
        "fixed_nuclei", "formaldehyde-crosslinked nuclei",
        MaterialKind.BIOLOGICAL,
        state=molecule("formaldehyde-crosslinked nuclei", (
            role("spatially proximal chromatin"), role("accessible regulatory DNA"))),
        primary=True)
    hicar_adapter = graph.input("hicar7_transposome", "engineered HiCAR7-loaded transposome",
                                MaterialKind.ADAPTER, inferred=True,
                                source="Lu et al., 2023 Table 1/2; 2022 Table S1 unavailable",
                                state=Construct([_seg("5-prime phosphorylated HiCAR7-i0 (later protocol)", HICAR7_I0)], name="later HiCAR7-i0 representative"))
    tn5 = graph.input("tn5", "Tn5 transposase", MaterialKind.CATALYST)
    tagged = graph.product(
        "tagged_chromatin", "HiCAR7-tagged accessible chromatin",
        MaterialKind.MOLECULAR,
        state=molecule("tagged accessible chromatin", (
            role("chromatin outside the accessible site"),
            role("HiCAR7 transferred strand"), role("accessible genomic DNA")),
            junctions=(("HiCAR7 transferred strand", "accessible genomic DNA",
                        "Tn5 strand transfer"),)))
    tn5_losses = graph.product("tn5_losses", "candidate Tn5 products outside the represented contact route",
                               MaterialKind.MOLECULAR, inferred=True)
    graph.react("tagment", "INFERRED — tagment chromatin; displayed adapter is later-source i0",
                StepKind.TAGMENTATION,
                ((nuclei, InputRole.TEMPLATE), (hicar_adapter, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)), (tagged, tn5_losses))
    graph.mark_terminal(Terminal(tn5_losses.id, Disposition.UNRESOLVED,
        "Candidate products, not an experimentally measured population. Lack of the selected anchor configuration does not establish physical removal; downstream propagation is not traced here."))
    quench = graph.input("tagment_quench", "Source EDTA stop solution", MaterialKind.CONDITION)
    stopped = graph.product("stopped_tagmentation", "Tagmented nuclei after EDTA addition",
                            MaterialKind.MOLECULAR, state=tagged.state)
    graph.react("stop_tagmentation", "Stop Tn5 with EDTA", StepKind.GENERIC,
                ((tagged, InputRole.TEMPLATE), (quench, InputRole.CONDITION)),
                (stopped,), changes_molecule=False)
    wash = graph.input("nuclei_wash_buffer", "Source BSA wash", MaterialKind.CONDITION)
    washed = graph.product("washed_tagmented_nuclei", "Tagmented nuclei after the BSA wash",
                           MaterialKind.MOLECULAR, state=tagged.state)
    wash_fraction = graph.product("post_tagmentation_wash", "Separated BSA wash fraction", MaterialKind.WASTE)
    graph.react("wash_tagmented_nuclei", "Wash the nuclei after stopping Tn5", StepKind.CLEANUP,
                ((stopped, InputRole.TEMPLATE), (wash, InputRole.CONDITION)), (washed, wash_fraction))
    graph.discard(wash_fraction, "Removed wash fraction; composition unresolved.")
    sds = graph.input("permeabilization_buffer", "Source SDS treatment at 62 °C", MaterialKind.CONDITION)
    treated = graph.product("sds_treated_nuclei", "SDS-treated nuclei and released material",
                            MaterialKind.MOLECULAR, state=tagged.state)
    graph.react("permeabilize_nuclei", "Treat nuclei with SDS", StepKind.GENERIC,
                ((washed, InputRole.TEMPLATE), (sds, InputRole.CONDITION)),
                (treated,), changes_molecule=False)
    pellet = graph.product("permeabilized_nuclei", "Recovered tagmented nuclear pellet",
                           MaterialKind.MOLECULAR, state=tagged.state)
    nuclear_rna = graph.product("nuclear_rna_supernatant", "Saved supernatant containing nuclear RNA",
                                 MaterialKind.MOLECULAR)
    graph.react("recover_tagmented_nuclei", "Separate the pellet and save the nuclear RNA supernatant",
                StepKind.CLEANUP, ((treated, InputRole.TEMPLATE),), (pellet, nuclear_rna))
    graph.mark_terminal(Terminal(nuclear_rna.id, Disposition.STORED, "Saved for separate RNA-seq library preparation."))
    triton = graph.input("sds_quench_buffer", "Source Triton X-100 resuspension buffer", MaterialKind.CONDITION)
    quenched = graph.product("sds_quenched_nuclei", "Recovered nuclei after SDS quenching",
                             MaterialKind.MOLECULAR, state=tagged.state)
    graph.react("quench_sds", "Quench SDS with Triton X-100", StepKind.GENERIC,
                ((pellet, InputRole.TEMPLATE), (triton, InputRole.CONDITION)),
                (quenched,), changes_molecule=False)
    buffer = graph.input("digestion_wash_buffer", "Source NEBuffer 3.1 wash", MaterialKind.CONDITION)
    ready = graph.product("digestion_ready", "Washed nuclei ready for CviQI",
                          MaterialKind.MOLECULAR, state=tagged.state)
    removed = graph.product("digestion_wash_fraction", "Separated pre-digestion wash", MaterialKind.WASTE)
    graph.react("wash_before_digest", "Wash nuclei in NEBuffer 3.1 before CviQI", StepKind.CLEANUP,
                ((quenched, InputRole.TEMPLATE), (buffer, InputRole.CONDITION)), (ready, removed))
    graph.discard(removed, "Physical wash fraction.")

    digestion_source = "Wei et al., published HiCAR Methods, PMC8934281 line 204."
    cviqi = graph.input("cviqi", "CviQI restriction endonuclease", MaterialKind.CATALYST)
    splint_state = molecule("Independent TruseqR1 positioning oligo",
                            (role("Study splint order and occupied footprint unresolved"),))
    splint = graph.input("truseq_r1_splint", "Published TruseqR1 ligation splint",
                         MaterialKind.OLIGO, state=splint_state, source=digestion_source)
    digested = graph.product("cviqi_fragments", "CviQI-digested HiCAR chromatin",
                             MaterialKind.MOLECULAR, state=tagged.state)
    retained_splint = graph.product("carried_truseq_r1_splint", "TruseqR1 already present in the digestion preparation",
                                    MaterialKind.OLIGO, state=splint.state)
    graph.react("cviqi_digest", "Digest the nuclei in the presence of the TruseqR1 oligo", StepKind.DIGESTION,
                ((ready, InputRole.TEMPLATE), (cviqi, InputRole.CATALYST),
                 (splint, InputRole.STRUCTURAL)),
                (digested, retained_splint), source=digestion_source)
    ligase = graph.input("proximity_ligase", "T4 DNA ligase (in-situ ligation)",
                         MaterialKind.CATALYST)
    contact = graph.product(
        "contact", "open-to-all proximity-ligation product",
        MaterialKind.MOLECULAR,
        state=_contact_scene("open-to-all proximity-ligation product"))
    graph.react("proximity_ligation", "Splint-ligate spatial partners with T4 ligase for 4 h at room temperature",
                StepKind.PROXIMITY_LIGATION,
                ((digested, InputRole.TEMPLATE), (retained_splint, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (contact,))
    contact_pellet = graph.product("contact_nuclei_pellet", "Retained post-ligation nuclei",
                                   MaterialKind.MOLECULAR, state=contact.state)
    contact_supernatant = graph.product("contact_supernatant", "Removed post-ligation supernatant",
                                        MaterialKind.WASTE)
    spin = graph.input("contact_pellet_conditions", "Source 2,000 × g for 5 min",
                       MaterialKind.CONDITION)
    graph.react("pellet_contact_nuclei", "Pellet the nuclei after proximity ligation",
                StepKind.CLEANUP,
                ((contact, InputRole.TEMPLATE), (spin, InputRole.CONDITION)),
                (contact_pellet, contact_supernatant))
    graph.discard(contact_supernatant, "The defining Methods discard the post-ligation supernatant.")
    reversal = graph.input("crosslink_reversal", "200 µL of 2× reverse crosslinking buffer "
                           "at 68 °C for at least 1.5 h", MaterialKind.CONDITION)
    reversed_contact = graph.product("reversed_contact", "HiCAR contacts in the reversal mixture",
                                     MaterialKind.MOLECULAR, state=contact.state)
    graph.react("reverse_crosslinks", "Reverse crosslinks at 68 °C",
                StepKind.THERMAL_TREATMENT,
                ((contact_pellet, InputRole.TEMPLATE), (reversal, InputRole.CONDITION)),
                (reversed_contact,))
    precip = graph.input("contact_ethanol_recovery", "Ethanol precipitation, 80% ethanol wash "
                         "and resuspension in 21 µL Tris-HCl", MaterialKind.CONDITION)
    linear = graph.product("linear_contact", "Recovered linear HiCAR contacts",
                           MaterialKind.MOLECULAR, state=contact.state)
    ethanol_waste = graph.product("contact_ethanol_waste", "Removed ethanol and wash fractions",
                                  MaterialKind.WASTE)
    graph.react("recover_linear_contact", "Recover DNA by ethanol precipitation and wash",
                StepKind.CLEANUP,
                ((reversed_contact, InputRole.TEMPLATE), (precip, InputRole.CONDITION)),
                (linear, ethanol_waste))
    graph.discard(ethanol_waste, "Removed recovery fractions; molecular composition remains open.")
    fill_polymerase = graph.input("gap_fill_polymerase", "T4 DNA polymerase",
                                  MaterialKind.CATALYST)
    repaired = graph.product("repaired_contact", "Tn5-gap-filled HiCAR contact",
                             MaterialKind.MOLECULAR, state=contact.state)
    graph.react("gap_fill", "Fill Tn5 gaps with T4 DNA polymerase for 30 min at room temperature", StepKind.EXTENSION,
                ((linear, InputRole.TEMPLATE), (fill_polymerase, InputRole.CATALYST)),
                (repaired,))
    heat = graph.input("polymerase_heat_stop", "75 °C for 20 min", MaterialKind.CONDITION)
    inactivated = graph.product("heat_stopped", "gap-repaired DNA after polymerase heat inactivation", MaterialKind.MOLECULAR, state=repaired.state)
    graph.react("inactivate_polymerase", "Heat-inactivate T4 DNA polymerase before NlaIII", StepKind.THERMAL_TREATMENT,
                ((repaired, InputRole.TEMPLATE), (heat, InputRole.CONDITION)), (inactivated,))
    nlaiii = graph.input("nlaiii", "NlaIII restriction endonuclease", MaterialKind.CATALYST)
    shortened = graph.product("nlaiii_fragments", "NlaIII-trimmed HiCAR contact fragments",
                              MaterialKind.MOLECULAR, state=repaired.state)
    graph.react("nlaiii_digest", "Digest repaired contacts with NlaIII",
                StepKind.DIGESTION,
                ((inactivated, InputRole.TEMPLATE), (nlaiii, InputRole.CATALYST)),
                (shortened,))
    spri = graph.input("spri_condition", "0.9X SPRI purification", MaterialKind.CONDITION)
    purified_short = graph.product("purified_short", "SPRI-purified NlaIII fragments", MaterialKind.MOLECULAR, state=shortened.state)
    spri_waste = graph.product("spri_waste", "unrecovered material from NlaIII SPRI purification", MaterialKind.WASTE)
    graph.react("purify_nlaiii", "Purify NlaIII digest with 0.9X SPRI beads", StepKind.CLEANUP,
                ((shortened, InputRole.TEMPLATE), (spri, InputRole.CONDITION)), (purified_short, spri_waste), changes_molecule=False)
    graph.discard(spri_waste, "Removed by the stated 0.9X SPRI cleanup; molecular composition not assigned.")
    dilution = graph.input("circle_dilution", "Dilute the recovered DNA to 1 ng/µL", MaterialKind.CONDITION)
    diluted = graph.product("diluted_circle_input", "Diluted NlaIII-trimmed contact DNA",
                             MaterialKind.MOLECULAR, state=purified_short.state)
    graph.react("dilute_circle_input", "Prepare dilute contact DNA for circularization",
                StepKind.GENERIC, ((purified_short, InputRole.TEMPLATE), (dilution, InputRole.CONDITION)),
                (diluted,), changes_molecule=False)
    circle_ligase = graph.input("circle_ligase", "T4 DNA ligase in ligation buffer, room temperature for at least 2 h",
                                MaterialKind.CATALYST)
    later_transposome = hicar_adapter.state.segments[0]
    copied_me = _seg("Copied mosaic-end interval", revcomp(later_transposome.top[-len(nx.ME):]),
                     "me", inferred=True)
    circle_state = closed_circle("NlaIII-trimmed HiCAR circle", (
        role("CviQI-cut interacting genomic DNA"), role("HiCAR7-mediated contact junction"),
        copied_me, role("Tn5-tagged accessible genomic DNA")),
        closure_label="dilute intramolecular T4 ligation")
    circles = graph.product("circles", "NlaIII-trimmed HiCAR circles",
                            MaterialKind.MOLECULAR, state=circle_state)
    graph.react("circularize", "Circularize the diluted contact molecules with T4 ligase",
                StepKind.CIRCULARIZATION,
                ((diluted, InputRole.TEMPLATE), (circle_ligase, InputRole.CATALYST)),
                (circles,), geometry=CircularizationGeometry.known(
                    "double-strand intramolecular ligation",
                    statement="The HiCAR workflow dilute-ligates NlaIII-trimmed contact molecules into inverse-PCR circles."))
    circle_cleanup = graph.input("circle_cleanup", "Zymo DNA clean & concentrator", MaterialKind.CONDITION)
    purified_circles = graph.product("purified_circles", "purified circularization mixture", MaterialKind.MOLECULAR, state=circle_state)
    circle_waste = graph.product("circle_waste", "unrecovered material from circle purification", MaterialKind.WASTE)
    graph.react("purify_circles", "Purify circularization products before PmeI", StepKind.CLEANUP,
                ((circles, InputRole.TEMPLATE), (circle_cleanup, InputRole.CONDITION)), (purified_circles, circle_waste), changes_molecule=False)
    graph.discard(circle_waste, "Removed by the stated DNA clean & concentrator purification; molecular composition not assigned.")
    pmei_input = graph.product("pmei_aliquot", "14 µL purified circularization mixture for PmeI",
                               MaterialKind.MOLECULAR,state=purified_circles.state)
    rest = graph.product("pmei_eluate_remainder", "Remaining circularization eluate",
                         MaterialKind.MOLECULAR,state=purified_circles.state)
    graph.react("allocate_pmei_input", "Select 14 µL from the 16 µL circularization eluate",
                StepKind.SPLIT, ((purified_circles,InputRole.TEMPLATE),), (pmei_input,rest),
                changes_molecule=False)
    graph.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,"Untransferred eluate; later fate unassigned."))
    pmei = graph.input("pmei", "PmeI restriction endonuclease", MaterialKind.CATALYST)
    pmei_buffer = graph.input("pmei_buffer", "CutSmart buffer in the PmeI reaction",
                              MaterialKind.CONDITION)
    pmei_templates = graph.product(
        "pmei_treated_templates", "PmeI-treated HiCAR circle pool",
        MaterialKind.MOLECULAR,
        state=molecule("PmeI-treated HiCAR template pool", (
            role("circularized contact molecules and PmeI cleavage products"),)))
    graph.react("pmei_digest", "Digest circularized material with PmeI before PCR",
                StepKind.DIGESTION,
                ((pmei_input, InputRole.TEMPLATE), (pmei, InputRole.CATALYST),
                 (pmei_buffer,InputRole.CONDITION)),
                (pmei_templates,))
    graph.annotate(DetailView(
        "pmei_treated_templates", "Conditional circle without a susceptible PmeI site",
        "The original STAR Methods transfer the PmeI-treated reaction directly into inverse PCR. "
        "Only contact circles lacking an accessible PmeI site can retain the illustrated topology. "
        "The sequence of the actual contact insert and the distribution of cleavage products remain open.",
        state=circle_state))
    i501 = graph.input("i501_primer", "published NEB i501 inverse-PCR primer",
                       MaterialKind.OLIGO, source="Lu et al., 2023 Table 2; application to defining 2022 source unresolved",
                       state=Construct([Segment("NEB i501", I501_PCR)]))
    i7 = graph.input("i7_primer", "published Nextera i7-10-L inverse-PCR primer",
                     MaterialKind.OLIGO, source="Lu et al., 2023 Table 2; application to defining 2022 source unresolved",
                     state=Construct([Segment("Nextera i7-10-L", NEXTERA_I7_10_L)]))
    polymerase = graph.input("pcr_polymerase", "Q5 DNA polymerase",
                             MaterialKind.CATALYST)
    pcr_buffer = graph.input("pcr_buffer", "Q5 buffer and water added to the PmeI mixture",
                             MaterialKind.CONDITION)
    pcr_dntps = graph.input("pcr_dntps", "dNTPs added for inverse PCR", MaterialKind.MOLECULAR)
    library = graph.product("sequencing_library", "linear dual-index HiCAR amplicon",
                            MaterialKind.LIBRARY, state=final)
    pcr_reagents = (
        (i501, InputRole.STRUCTURAL), (i7, InputRole.STRUCTURAL),
        (polymerase, InputRole.CATALYST), (pcr_buffer, InputRole.CONDITION),
        (pcr_dntps, InputRole.STRUCTURAL),
    )
    opening_extension = graph.product(
        "inverse_pcr_extended", "PmeI-treated material after the opening PCR extension",
        MaterialKind.MOLECULAR, state=pmei_templates.state)
    initial_pcr_source = "Wei et al. 2022 STAR Methods, Step 5. PmeI digestion and PCR"
    carried_reagents = tuple(
        (graph.product(stock.id + "_carried", stock.label + " in the same inverse PCR",
                       stock.kind, state=stock.state, source=stock.source), role)
        for stock, role in pcr_reagents
    )
    graph.react("inverse_pcr_initial_extension", "Initial extension in the assembled inverse PCR",
                StepKind.EXTENSION, ((pmei_templates, InputRole.TEMPLATE), *pcr_reagents),
                (opening_extension, *(stock for stock, _ in carried_reagents)), source=initial_pcr_source)
    geometry = PCRGeometry.unavailable(
        opening_extension.state,
        reason="The native opening-extension products and PCR contacts remain open. "
               "The primer names are printed in the defining source, and the later protocol "
               "supplies the conditional oligo sequences shown here.")
    graph.react("inverse_pcr", "INFERRED — 12-cycle Q5 PCR; later-source compatible final arms",
                StepKind.PCR, ((opening_extension, InputRole.TEMPLATE), *carried_reagents),
                (library,), geometry=geometry, source=initial_pcr_source)
    graph.annotate(DetailView(
        "inverse_pcr", "INFERRED — named i7-10-L contact on the retained circle class",
        "The later i7-10-L 3′ arm matches the copied mosaic end on the selected circle. "
        "The original Methods identify the primer by name. Its exact Table S1 order, the "
        "PmeI-surviving population and complete inverse-PCR founder remain unresolved.",
        state=_mosaic_end_footprint(copied_me),
    ))
    gel = graph.input("gel_selection", "Preparative gel interval of 300–750 bp", MaterialKind.SELECTION)
    slice_ = graph.product("selected_gel_slice", "300–750 bp HiCAR DNA in the selected gel slice",
                           MaterialKind.MOLECULAR, state=final)
    excluded = graph.product("gel_excluded", "Material outside the recovered gel interval", MaterialKind.WASTE)
    graph.react("select_gel_slice", "Select the 300–750 bp PCR-product gel interval", StepKind.SELECTION,
                ((library, InputRole.TEMPLATE), (gel, InputRole.SELECTION)), (slice_, excluded),
                changes_molecule=False)
    graph.discard(excluded, "Excluded by the defining Step 5 gel selection; composition not assigned.")
    gel_source = "Zymoclean Gel DNA Recovery Kit D4002, version 1.2.1, Protocol"
    dissolution_buffer = graph.input("gel_dissolution_buffer", "Reference Zymoclean agarose-dissolving buffer",
                                     MaterialKind.CONDITION, source=gel_source)
    dissolved = graph.product("dissolved_library_gel", "Selected library DNA in dissolved agarose",
                              MaterialKind.MOLECULAR, state=final, inferred=True)
    graph.react("dissolve_library_gel", "INFERRED — dissolve the excised gel slice",
                StepKind.GENERIC, ((slice_, InputRole.TEMPLATE),
                                        (dissolution_buffer, InputRole.CONDITION)),
                (dissolved,), source=gel_source, changes_molecule=False)
    recovery_kit = graph.input("gel_recovery_kit", "Reference Zymo-Spin recovery column and wash/elution buffers",
                               MaterialKind.SELECTION, source=gel_source)
    selected = graph.product("selected_library", "Recovered 300–750 bp HiCAR library",
                             MaterialKind.LIBRARY, state=final)
    spent_gel = graph.product("spent_library_gel", "Column flow-through and wash fractions", MaterialKind.WASTE)
    graph.react("gel_extract", "INFERRED — bind, wash and elute selected library DNA",
                StepKind.CLEANUP, ((dissolved, InputRole.TEMPLATE), (recovery_kit, InputRole.SELECTION)),
                (selected, spent_gel), source=gel_source)
    graph.discard(spent_gel, "Outside the recovered sequencing library fraction.")
    graph.declare_reviewed_scope(("gel_dissolution_buffer", "dissolve_library_gel"), gel_source)
    run_source = 'Author-deposited GSM4977255, SRX9690617 and SRR19355492'
    platform = graph.input("sequencing_platform", 'DNBSEQ-T7 for GM12878 HiCAR replicate 1',
                           MaterialKind.CONDITION, source=run_source)
    submitted = graph.product("submitted_library", "Physically retained library submitted for acquisition",
                              MaterialKind.LIBRARY, state=selected.state)
    graph.react("submit_library", 'Submit the gel-selected HiCAR library for the representative paired run',
                StepKind.GENERIC, ((selected, InputRole.TEMPLATE), (platform, InputRole.CONDITION)),
                (submitted,), changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((platform.id, "submit_library", submitted.id), run_source)
    graph.sequence(submitted, SequencingPlan(
        final, tuple(primers), ("Read 1", "Read 2"), {},
        {"Read 1": "include", "Read 2": "include"},
        unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
        limitation="GSM4977255 GM12878 HiCAR replicate 1 links SRX9690617/SRR19355492, "
                   "with paired DNBSEQ-T7 acquisition averaging 200 bases per spot. "
                   "Read 1 maps the CviQI-side contact mate. Read 2 maps the Tn5 side "
                   "and also supports open-chromatin peak calling. The primer views remain "
                   "conditional references; native index acquisition and separate mate cycles "
                   "are unassigned."))
    graph.declare_reviewed_scope((
        "fixed_nuclei", "hicar7_transposome", "tn5", "tagment", "cviqi",
        "cviqi_digest", "truseq_r1_splint", "proximity_ligase", "proximity_ligation",
        "contact_pellet_conditions", "pellet_contact_nuclei", "crosslink_reversal", "reverse_crosslinks",
        "contact_ethanol_recovery", "recover_linear_contact", "gap_fill_polymerase", "gap_fill",
        "nlaiii", "nlaiii_digest", "circle_dilution", "dilute_circle_input", "circle_ligase", "circularize",
        "pmei", "pmei_digest", "i501_primer",
        "i7_primer", "pcr_polymerase", "pcr_buffer", "pcr_dntps", "inverse_pcr_initial_extension", "inverse_pcr", "sequencing_library",
        "tagment_quench", "stop_tagmentation", "nuclei_wash_buffer", "wash_tagmented_nuclei",
        "permeabilization_buffer", "permeabilize_nuclei", "recover_tagmented_nuclei",
        "sds_quench_buffer", "quench_sds", "digestion_wash_buffer", "wash_before_digest", "polymerase_heat_stop", "inactivate_polymerase",
        "spri_condition", "purify_nlaiii", "circle_cleanup", "purify_circles", "allocate_pmei_input", "pmei_buffer",
        "gel_selection", "select_gel_slice", "gel_recovery_kit", "gel_extract", "selected_library",
    ), source)
    return graph.require_publishable()


def _mosaic_end_footprint(site):
    """Local check of the source-described ME site using the later oligo order."""
    tail = _seg("i7 primer 5′ tail", NEXTERA_I7_10_L[:-len(nx.ME)], "p7")
    arm = _seg("i7 primer 3′ arm", NEXTERA_I7_10_L[-len(nx.ME):], "me")
    scene = Scene()
    scene.strand("template arc", [role("Accessible genomic arm"), site],
                 label="Local mosaic-end reference")
    scene.anneal("i7 primer", [tail, arm], to="template arc",
                 pair=(arm.name, site.name), unpaired=(tail.name,),
                 label="Later protocol Nextera i7-10-L")
    return scene


def get():
    final, primers = hicar_library()
    spec = SimpleNamespace(
        TITLE="HiCAR — open-chromatin-anchored chromosome conformation",
        NOTES="01_hicar.html",
        SOURCE='<a href="https://doi.org/10.1016/j.molcel.2022.01.023">Wei et al., <i>Molecular Cell</i> (2022)</a>; defining CviQI/NlaIII implementation.',
        SUMMARY=("Read 1 maps the CviQI contact partner. Read 2 maps the accessible "
                 "Tn5-tagged anchor and also supports the accessibility track. The "
                 "matched GM12878 run averages 200 bases per spot; separate mate "
                 "cycles and index acquisition remain unassigned."),
        CAVEAT="The later authors’ Current Protocols version substitutes MseI at the first digest. This page preserves the defining paper’s CviQI implementation; the displayed HiCAR7-i0 and PCR oligos are verbatim from the later 2023 Tables 1/2. <inf>Defining 2022 Table S1 is gated, so assignment of these exact sequences and final arms to 2022 remains inferred; the TruseqR1 splint sequence and acquired cycle counts are unresolved.</inf>",
        oligos=oligos,
        workflow=hicar_workflow,
        FINAL_LIBRARY=final,
        FINAL_CAPTION="<inf>INFERRED — compatible endpoint using later-source primer arms; exact 2022 oligo assignment remains unresolved.</inf> The hybrid library has a TruSeq entry on the interacting-partner side and a Nextera entry on the accessible-anchor side. The HiCAR7-mediated contact junction remains between those genomic regions; bracketed genomic regions vary in length.",
        SEQ_PRIMERS=primers,
        READ_LENGTHS={},
        SEQUENCING_INTRO="Read 1 enters the CviQI-cut interacting genomic partner from the TruSeq side. Read 2 enters the Tn5-tagged accessible anchor from the Nextera mosaic end. The paired mates support contact mapping. Unique mapped Read 2 alignments are also processed separately for the one-dimensional accessibility track. The compatible reference includes sample-index components; actual index acquisition and mate cycle counts are unassigned.",
        SEQUENCING_ENDING="",
        SEQUENCING_UNAVAILABLE="",
    )
    spec.protocol_graph = lambda: _protocol_graph(final, primers)
    return spec


SPEC = get()
globals().update(vars(SPEC))


def protocol_graph():
    return _protocol_graph(SPEC.FINAL_LIBRARY, SPEC.SEQ_PRIMERS)
