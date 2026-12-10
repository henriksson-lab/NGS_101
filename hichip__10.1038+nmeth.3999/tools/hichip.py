"""Mumbach et al. 2016 HiChIP molecular model."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, feature, revcomp
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind, Terminal)
from protocol_model import molecule, role

TITLE = "HiChIP — protein-directed chromatin contacts"
NOTES = "01_hichip.html"
SOURCE = 'Defining source: <a href="https://doi.org/10.1038/nmeth.3999">Mumbach et al., <i>Nature Methods</i> (2016)</a>.'
SUMMARY = ("Two 75-base mates report opposite ends of protein-associated contact fragments. "
           "The MboI ligation scar marks the contact junction. The representative primer pair "
           "carries an eight-base i7; its acquisition cycles remain unassigned.")
CAVEAT = ("The contact panel derives the GATCGATC junction from two filled MboI ends. "
          "The final example uses the published Ad1_noMX and Ad2.1_TAAGGCGA primer pair. "
          "The actual Ad2 member and tagmentation end distribution remain open.")
GM_RUN = "SRR3467175"
GM_RUN_URL = "https://www.ncbi.nlm.nih.gov/sra/" + GM_RUN
GM_READ_STATS = ((75.29, 2.55), (75.29, 2.56))
# Published Supplementary Table 4: representative first indexed primer member.
AD1 = il.P5 + nx.READ1_PRIMER[:21]
AD2_INDEX_WRITTEN = "TCGCCTTA"
AD2 = il.P7 + AD2_INDEX_WRITTEN + nx.READ2_PRIMER[:21]
CONTACT = (
    Segment("Contact arm A", "X" * 14, placeholder=True),
    Segment("Filled MboI ligation junction", "GATC" * 2, inferred=True),
    Segment("Contact arm B", "X" * 14, placeholder=True),
)
GAP_FILLED_CONTACT = Construct([
    Segment("Read 1 site", nx.READ1_PRIMER, "r1", inferred=True),
    *CONTACT,
    Segment("Read 2 site reverse complement", revcomp(nx.READ2_PRIMER), "r2", inferred=True),
], name="Inferred gap-filled S5/S7 contact")
FINAL_LIBRARY = Construct([
    Segment("P5", il.P5, "p5"), *GAP_FILLED_CONTACT,
    Segment("representative i7", revcomp(AD2_INDEX_WRITTEN), "cbc",
            feature=feature("sample_i7", "sample_index", "whitelist", whitelist="HiChIP Supplementary Table 4")),
    Segment("P7 reverse complement", il.P7_RC, "p7"),
], name="HiChIP single-i7 library")
SEQ_PRIMERS = (sp.NEXTERA["R1"], sp.NEXTERA["I1"], sp.NEXTERA["R2"])
if problems := sp.verify(FINAL_LIBRARY, SEQ_PRIMERS, required_roles=tuple(p.role for p in SEQ_PRIMERS)):
    raise ValueError("invalid HiChIP library: " + "; ".join(problems))


def oligos():
    return [f"Ad1_noMX: 5′-{AD1}-3′", f"Ad2.1_TAAGGCGA (representative): 5′-{AD2}-3′"]
FINAL_CAPTION = "Tn5-built paired-end library from immunoprecipitated, biotin-bearing proximity-ligation products."
SEQUENCING_INTRO = "Paired reads recover the two genomic ends of each protein-enriched contact molecule; an internal ligation scar identifies informative contacts."
SHOW_READ_CONTENT = True

def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    cells = graph.input("cells", "input cells", MaterialKind.BIOLOGICAL,
                        state=molecule("cells", (role("native chromatin contacts"),)),
                        primary=True)
    formaldehyde = graph.input("formaldehyde", "formaldehyde cross-linking condition",
                               MaterialKind.CONDITION)
    fixed = graph.product("fixed_chromatin", "cross-linked chromatin",
                          MaterialKind.MOLECULAR, state=cells.state)
    graph.react("crosslink", "Cross-link chromatin contacts", StepKind.CROSS_LINKING,
                ((cells, InputRole.TEMPLATE), (formaldehyde, InputRole.CONDITION)),
                (fixed,))
    mboi = graph.input("mboi", "MboI restriction endonuclease", MaterialKind.CATALYST)
    digested = graph.product("digested_chromatin", "MboI-digested chromatin",
                             MaterialKind.MOLECULAR, state=fixed.state)
    graph.react("digest", "Digest fixed chromatin with MboI", StepKind.DIGESTION,
                ((fixed, InputRole.TEMPLATE), (mboi, InputRole.CATALYST)), (digested,))
    biotin_datp = graph.input("biotin_datp", "biotin-dATP fill-in nucleotide",
                              MaterialKind.MOLECULAR)
    fill_polymerase = graph.input("fill_polymerase", "DNA Polymerase I Large (Klenow) Fragment",
                                  MaterialKind.CATALYST)
    filled = graph.product("filled_ends", "biotin-filled MboI restriction ends",
                           MaterialKind.MOLECULAR, state=digested.state)
    graph.react("fill_ends", "Fill restriction ends with biotin-dATP",
                StepKind.EXTENSION,
                ((digested, InputRole.TEMPLATE), (biotin_datp, InputRole.STRUCTURAL),
                 (fill_polymerase, InputRole.CATALYST)), (filled,))
    ligase = graph.input("proximity_ligase", "T4 DNA ligase",
                         MaterialKind.CATALYST)
    contact_duplex = Scene.duplex(CONTACT, label="INFERRED — representative biotin-bearing contact")
    contact_duplex.mark("top", CONTACT[1].name, "Biotin-bearing junction region")
    contacts = graph.product(
        "contacts", "biotin-bearing in-situ proximity-ligation products",
        MaterialKind.MOLECULAR, state=contact_duplex, inferred=True)
    graph.react("proximity_ligation", "Ligate spatially adjacent filled restriction ends",
                StepKind.PROXIMITY_LIGATION,
                ((filled, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)), (contacts,))
    sonication = graph.input("sonication", "chromatin-sonication condition",
                             MaterialKind.CONDITION)
    sheared = graph.product("sheared_contacts", "sheared proximity-ligated chromatin",
                            MaterialKind.MOLECULAR, state=contacts.state)
    graph.react("shear", "Shear proximity-ligated chromatin", StepKind.FRAGMENTATION,
                ((contacts, InputRole.TEMPLATE), (sonication, InputRole.CONDITION)),
                (sheared,))
    bead_choice = "Protein A for Smc1a or Protein G for Oct4"
    preclear_beads = graph.input("preclear_beads", f"Pre-clear beads ({bead_choice})",
                                 MaterialKind.SELECTION)
    precleared = graph.product("precleared_chromatin", "Pre-cleared chromatin supernatant",
                               MaterialKind.MOLECULAR, state=sheared.state)
    removed_beads = graph.product("preclear_removed", "Pre-clear beads and retained material",
                                  MaterialKind.WASTE)
    graph.react("preclear", "Pre-clear chromatin and transfer the supernatant", StepKind.CLEANUP,
                ((sheared, InputRole.TEMPLATE), (preclear_beads, InputRole.SELECTION)),
                (precleared, removed_beads), changes_molecule=False)
    graph.discard(removed_beads, "Left on the magnet during transfer of the pre-cleared supernatant.")
    antibody = graph.input("target_antibody", "Smc1a- or Oct4-specific antibody",
                           MaterialKind.MOLECULAR)
    complexes = graph.product("antibody_incubation_mix", "Chromatin after antibody incubation",
                              MaterialKind.MOLECULAR, state=precleared.state)
    graph.react("bind_target_antibody", "Incubate pre-cleared chromatin with target antibody",
                StepKind.BINDING,
                ((precleared, InputRole.TEMPLATE), (antibody, InputRole.STRUCTURAL)),
                (complexes,))
    capture_beads = graph.input("chip_capture_beads", f"Fresh capture beads ({bead_choice})",
                                MaterialKind.SELECTION)
    enriched = graph.product("protein_contacts", "protein-associated contact chromatin",
                             MaterialKind.MOLECULAR, state=sheared.state)
    flowthrough = graph.product("ip_flowthrough", "unbound chromatin fragments",
                                MaterialKind.WASTE)
    graph.react("immunoprecipitate", "Immunoprecipitate protein-associated contacts",
                StepKind.AFFINITY_CAPTURE,
                ((complexes, InputRole.TEMPLATE), (capture_beads, InputRole.SELECTION)),
                (enriched, flowthrough))
    graph.discard(flowthrough, "is not retained by the target-directed immunoprecipitation")
    eluted = []
    bead_fraction = enriched
    for wash_id, name in (("low_salt", "Low Salt Wash Buffer"),
                          ("high_salt", "High Salt Wash Buffer"),
                          ("licl", "LiCl Wash Buffer")):
        step = "ip_wash_" + wash_id
        buffer = graph.input(step + "_buffer", name, MaterialKind.CONDITION)
        retained = graph.product(step + "_retained", f"ChIP beads after {name} washes",
                                 MaterialKind.MOLECULAR, state=enriched.state)
        removed = graph.product(step + "_removed", f"Supernatants from {name} washes",
                                MaterialKind.WASTE)
        graph.react(step, f"Wash ChIP beads three times with {name}", StepKind.CLEANUP,
                    ((bead_fraction, InputRole.TEMPLATE), (buffer, InputRole.CONDITION)),
                    (retained, removed))
        graph.discard(removed, "Supernatants removed while retaining the ChIP beads on the magnet.")
        graph.declare_reviewed_scope((step, buffer.id), SOURCE)
        bead_fraction = retained
    for pass_number in (1, 2):
        prefix = f"ip_elution_{pass_number}"
        elution_buffer = graph.input(prefix + "_buffer", "Fresh DNA Elution Buffer",
                                     MaterialKind.CONDITION)
        supernatant = graph.product(prefix + "_liquid", f"ChIP supernatant from elution {pass_number}",
                                    MaterialKind.MOLECULAR, state=enriched.state)
        residual = graph.product(prefix + "_beads", f"IP beads remaining after elution {pass_number}",
                                 MaterialKind.MOLECULAR if pass_number == 1 else MaterialKind.WASTE)
        graph.react(prefix, f"Transfer ChIP supernatant after elution {pass_number}",
                    StepKind.CLEANUP, ((bead_fraction, InputRole.TEMPLATE),
                                       (elution_buffer, InputRole.CONDITION)),
                    (supernatant, residual))
        graph.declare_reviewed_scope((prefix, elution_buffer.id), SOURCE)
        eluted.append(supernatant)
        bead_fraction = residual
    graph.discard(bead_fraction, "Remaining on the magnet after both supernatant transfers.")
    pooled = graph.product("combined_ip_eluate", "Combined ChIP eluates",
                           MaterialKind.MOLECULAR, state=enriched.state)
    graph.react("combine_ip_eluates", "Combine the two transferred eluates", StepKind.POOL,
                tuple((fraction, InputRole.TEMPLATE) for fraction in eluted), (pooled,))
    proteinase = graph.input("proteinase_k", "Proteinase K", MaterialKind.CATALYST)
    treated = graph.product("reverse_crosslinked_dna", "Post-ChIP DNA and digestion products",
                            MaterialKind.MOLECULAR, state=contact_duplex)
    graph.react("release_dna", "Treat with Proteinase K and heat to reverse crosslinks",
                StepKind.DEPROTEINIZATION, ((pooled, InputRole.TEMPLATE),
                                            (proteinase, InputRole.CATALYST)), (treated,))
    column = graph.input("post_chip_column", "Zymo DNA Clean & Concentrator column",
                         MaterialKind.SELECTION)
    purified = graph.product("purified_dna", "Column-recovered post-ChIP DNA",
                             MaterialKind.MOLECULAR, state=treated.state)
    excluded = graph.product("post_chip_column_excluded", "Fractions not recovered from the column",
                             MaterialKind.WASTE)
    graph.react("recover_post_chip_dna", "Recover post-ChIP DNA from the column", StepKind.CLEANUP,
                ((treated, InputRole.TEMPLATE), (column, InputRole.SELECTION)), (purified, excluded))
    graph.discard(excluded, "Excluded during column recovery; molecular-class recovery remains unassigned.")
    qc = graph.product("post_chip_qc_sample", "Post-ChIP DNA aliquot for Qubit", MaterialKind.QC)
    capture_input = graph.product("post_chip_capture_input", "Post-ChIP DNA retained for biotin capture",
                                  MaterialKind.MOLECULAR, state=purified.state)
    graph.react("allocate_post_chip_qc", "Sample post-ChIP DNA to estimate the Tn5 input",
                StepKind.SPLIT, ((purified, InputRole.TEMPLATE),), (qc, capture_input),
                changes_molecule=False)
    quant_source = "Mumbach et al., published Methods, Biotin Capture and Preparation for Illumina Sequencing"
    quantifier = graph.input("qubit_assay", "Qubit measurement of post-ChIP DNA",
                             MaterialKind.CONDITION, source=quant_source)
    assayed = graph.product("post_chip_measured_aliquot", "Measured Qubit sample", MaterialKind.QC)
    estimate = graph.product("post_chip_dna_estimate", "Estimated post-ChIP DNA amount",
                             MaterialKind.CONDITION)
    graph.react("measure_post_chip", "Measure the withdrawn post-ChIP DNA sample", StepKind.GENERIC,
                ((qc, InputRole.TEMPLATE), (quantifier, InputRole.CONDITION)), (assayed, estimate),
                source=quant_source, changes_molecule=False)
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, "Analytical sample; volume unassigned."))
    graph.declare_reviewed_scope((quantifier.id, "measure_post_chip"), quant_source)
    streptavidin = graph.input("streptavidin", "streptavidin capture beads",
                               MaterialKind.SELECTION)
    captured = graph.product("captured_contacts", "biotin-bearing purified contact DNA",
                             MaterialKind.MOLECULAR, state=purified.state)
    nonjunction = graph.product("nonjunction_fragments", "post-ChIP DNA not retained by biotin capture",
                                MaterialKind.WASTE)
    graph.react("capture_biotin", "Capture biotin-bearing contact products",
                StepKind.AFFINITY_CAPTURE,
                ((capture_input, InputRole.TEMPLATE), (streptavidin, InputRole.SELECTION)),
                (captured, nonjunction))
    graph.discard(nonjunction, "does not retain a biotin-marked proximity junction")
    loaded_adapter = graph.input("loaded_nextera_adapter", "Nextera adapter-loaded transposome",
                                 MaterialKind.ADAPTER)
    tn5 = graph.input("tn5", "Tn5 transposase", MaterialKind.CATALYST)
    tagged = graph.product("tagmented_contacts", "on-bead tagmented contact fragments",
                           MaterialKind.MOLECULAR, state=captured.state)
    tn5_waste = graph.product("tn5_waste", "candidate library-ineligible tagmentation products",
                              MaterialKind.MOLECULAR, inferred=True)
    graph.react("tagment", "Tagment streptavidin-bound purified contact DNA",
                StepKind.TAGMENTATION,
                ((captured, InputRole.TEMPLATE), (loaded_adapter, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST), (estimate, InputRole.CONDITION)), (tagged, tn5_waste))
    graph.mark_terminal(Terminal(tn5_waste.id, Disposition.UNRESOLVED,
        "Candidate end-combination products, not an experimentally established population; "
        "PCR ineligibility does not establish physical removal. Exact end-pool geometry remains unmodelled."))
    forward = graph.input("pcr_forward", "Ad1_noMX universal PCR primer",
                          MaterialKind.OLIGO, state=Construct([Segment("Ad1_noMX", AD1)]))
    reverse = graph.input("pcr_reverse", "Ad2.1 indexed PCR primer (representative)",
                          MaterialKind.OLIGO, state=Construct([Segment("Ad2.1", AD2)]))
    polymerase = graph.input("pcr_polymerase", "Phusion HF polymerase",
                             MaterialKind.CATALYST)
    pcr_mix = ((forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
               (polymerase, InputRole.CATALYST))
    filled = graph.product("gap_filled_contact", GAP_FILLED_CONTACT.name,
                           MaterialKind.MOLECULAR, state=GAP_FILLED_CONTACT, inferred=True)
    graph.react("gap_fill", "INFERRED — fill gaps on a representative S5/S7 contact during the initial hold of the assembled PCR mixture",
                StepKind.EXTENSION,
                ((tagged, InputRole.TEMPLATE), *pcr_mix), (filled,),
                source=SOURCE)
    library = graph.product("amplified_library", FINAL_LIBRARY.name,
                            MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    graph.react("library_pcr", "Index the tagmented contact library using the Qubit-guided conventional PCR route",
                StepKind.PCR,
                ((filled, InputRole.TEMPLATE), *pcr_mix, (estimate, InputRole.CONDITION)),
                (library,), reason="The published conventional PCR option bases cycle estimation on the post-ChIP DNA measurement. The off-bead SYBR qPCR option is a separate workflow. No sample-specific cycle count is assigned.",
                geometry=PCRGeometry.exact(
                    GAP_FILLED_CONTACT,
                    PCRPrimer("Ad1_noMX", AD1, len(nx.READ1_PRIMER[:21])),
                    PCRPrimer("Ad2.1", AD2, len(nx.READ2_PRIMER[:21])),
                    statement="The published Ad1 and Ad2.1 face inward on the inferred gap-filled S5/S7 contact."))
    eluate = graph.product("post_pcr_solution", "Amplified library solution transferred off the bead fraction",
                           MaterialKind.MOLECULAR, state=library.state)
    separated = graph.product("post_pcr_beads", "Separated bead fraction", MaterialKind.WASTE)
    magnet = graph.input("post_pcr_magnet", "Magnet for post-PCR bead separation", MaterialKind.SELECTION)
    graph.react("transfer_post_pcr", "Magnetically separate the beads and transfer the amplified library",
                StepKind.EXTRACTION, ((library, InputRole.TEMPLATE), (magnet, InputRole.SELECTION)), (eluate, separated),
                changes_molecule=False)
    graph.discard(separated, "The selected PAGE route carries forward the transferred PCR solution.")
    column = graph.input("page_prep_column", "Zymo DNA Clean and Concentrator column", MaterialKind.SELECTION)
    concentrated = graph.product("page_input", "Column-purified 10 µL library solution for PAGE",
                                 MaterialKind.MOLECULAR, state=eluate.state)
    column_waste = graph.product("page_prep_waste", "Removed column fractions", MaterialKind.WASTE)
    graph.react("concentrate_for_page", "Purify and concentrate the amplified library before PAGE",
                StepKind.CLEANUP, ((eluate, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                (concentrated, column_waste), changes_molecule=False)
    graph.discard(column_waste, "Removed during the selected column cleanup.")
    graph.declare_reviewed_scope((magnet.id,"transfer_post_pcr","page_prep_column","concentrate_for_page"),
                                 "Mumbach et al. Methods, HiChIP library size selection, PAGE branch")
    gel = graph.input("size_gel", "6% PAGE, selected 300–700 bp interval", MaterialKind.SELECTION)
    gel_stain_source = "Mumbach et al. Methods, HiChIP library size selection, PAGE branch"
    stain = graph.input("size_gel_stain", "SYBR stain to locate the amplified library band",
                        MaterialKind.CONDITION, source=gel_stain_source)
    graph.declare_reviewed_scope((stain.id,), gel_stain_source)
    selected = graph.product("page_selected_library", "Recovered PAGE-selected library stock",
                             MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    offsize = graph.product("offsize", "products outside the recovered PAGE interval", MaterialKind.WASTE)
    graph.react("size_selection", "Recover 300–700 bp libraries by the published PAGE branch",
                StepKind.SELECTION, ((concentrated, InputRole.TEMPLATE), (gel, InputRole.SELECTION),
                 (stain, InputRole.CONDITION)), (selected, offsize))
    graph.discard(offsize, "outside the recovered gel interval; alternative two-sided AMPure branch not selected")
    qc_source = "Mumbach et al., Published Methods, HiChIP library size selection"
    final_qc = graph.product("final_library_qc", "Portion for final library quantitation",
                            MaterialKind.QC, state=selected.state)
    final_library = graph.product("sequencing_library", FINAL_LIBRARY.name,
                                  MaterialKind.LIBRARY, state=selected.state)
    graph.react("allocate_final_qc", "Distinguish final library quantitation from the sequenced stock",
                StepKind.SPLIT, ((selected, InputRole.TEMPLATE),), (final_qc, final_library),
                changes_molecule=False, source=qc_source)
    quantification = graph.input(
        "final_quantification_method",
        "Published alternatives: qPCR against Illumina primers, Bioanalyzer, or both",
        MaterialKind.CONDITION, source=qc_source)
    assayed_final = graph.product("final_library_assayed", "Analyzed final-library material",
                                  MaterialKind.QC)
    graph.react("measure_final_library", "Quantify the separate size-selected library portion",
                StepKind.GENERIC, ((final_qc, InputRole.TEMPLATE),
                                   (quantification, InputRole.CONDITION)),
                (assayed_final,), changes_molecule=False, source=qc_source,
                reason="The original names alternatives. The selected sample's method, volumes "
                       "and any analytical amplification contacts remain unassigned.")
    graph.mark_terminal(Terminal(assayed_final.id, Disposition.QC,
                                 "Quantification material outside sequencing stock."))
    graph.declare_reviewed_scope(("allocate_final_qc", quantification.id,
                                  "measure_final_library"), qc_source)
    graph.sequence(final_library, SequencingPlan(
        library=final_library.state, primers=tuple(SEQ_PRIMERS),
        acquired_roles=("Read 1", "Read 2"),
        unassigned_roles=(sp.NEXTERA["I1"].role,),
        read_lengths={"Read 1": 75, "Read 2": 75},
        limitation="Published primer table supports a single eight-base i7. The actual index acquisition remains unassigned."))
    graph.declare_reviewed_scope((
        "cells", "formaldehyde", "crosslink", "mboi", "digest", "biotin_datp",
        "fill_polymerase", "fill_ends", "proximity_ligase", "proximity_ligation",
        "sonication", "shear", "preclear_beads", "preclear", "target_antibody",
        "bind_target_antibody", "chip_capture_beads", "immunoprecipitate",
        "combine_ip_eluates", "proteinase_k", "release_dna", "post_chip_column", "recover_post_chip_dna",
        "allocate_post_chip_qc",
        "loaded_nextera_adapter", "tn5", "tagment", "streptavidin",
        "capture_biotin", "pcr_forward", "pcr_reverse", "pcr_polymerase",
        "gap_fill", "library_pcr", "size_gel", "size_selection", "sequencing_library"), SOURCE)
    return graph.require_publishable()
