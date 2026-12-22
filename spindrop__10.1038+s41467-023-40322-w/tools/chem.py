"""Protocol-owned source, molecular workflow and reaction graph."""
from types import SimpleNamespace
from chemdraw import Construct, Scene, Segment, feature, revcomp
from illumina import P5, P7  # noqa: F401  (P7 also used by the self-test)
import nextera as nx
import seqprimers as sp
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import role

DEFINITION = SimpleNamespace(
    title='spinDrop',
    doi='10.1038/s41467-023-40322-w',
    citation='De Jonghe et al., Nature Communications (2023)',
    summary='Fluorescence sorting enriches occupied inDrop-v3 droplets before a second device picoinjects reverse-transcription reagent.',
    endpoint='The inDrop-v3 barcode read identifies cell and molecule; the insert read reports the transcript 3′ end.',
    notes='01_spindrop.html',
)
V3_REVIEW = "Briggs et al. Science 2018 supplement p. 4; linked inDrops v3 decoder, commit 2ad4669"
BC1 = role("BC1", tag="cbc", length_bp=8, inferred=True,
           molecular_feature=feature("spindrop_bc1", "cell_barcode", "unknown"))
BC2 = role("BC2", tag="cbc", length_bp=8, inferred=True,
           molecular_feature=feature("spindrop_bc2", "cell_barcode", "unknown"))
UMI = role("UMI", tag="umi", length_bp=6, inferred=True,
           molecular_feature=feature("spindrop_umi", "umi", "unknown"))
# inDrops v3 oligo scheme as printed identically by two Klein-lab-associated
# studies (Tattikota et al. eLife 2020, Methods p. 24; Bowling et al. Cell 2020
# CARLIN, Table S1 "InDrop v3"). spinDrop cites the v3 barcoding scheme (Briggs
# 2018) without printing it; these sequences are drawn as inferred.
V3_T7 = "CGATTGATCAACGTAATACGACTCACTATA"
V3_HANDLE = "GGGTGTCGGGTGCAG"
V3_LINKER = nx.READ2_PRIMER
V3_R1_ARM = nx.READ1_PRIMER
V3_P5_CONTACT = V3_R1_ARM[:14]
V3_SOURCES = ("Tattikota et al. eLife 9:e54818 (2020), Methods p. 24; "
              "Bowling et al. Cell 181:1410 (2020), Table S1 InDrop v3")
TAG_LINK = Segment("v3 linker (Nextera Read 2 site)", V3_LINKER, inferred=True)
TAG_LINK_RNA = Segment("v3 linker copied into aRNA", V3_LINKER.replace("T", "U"), inferred=True)
TAG_LINK_SENSE = Segment("v3 linker copy", revcomp(V3_LINKER), "r2", inferred=True)
TRANSCRIPT = role("Transcript-derived sequence", inferred=True)
BEAD_METHOD = "https://doi.org/10.1038/nprot.2016.154"
BA19 = "B" + "A" * 19  # Zilionis Reagent Setup and bead synthesis step 71.
CAPTURE_TRACT = Segment("oligo(dT)", revcomp(BA19[1:]), inferred=True)
CAPTURE_ANCHOR = Segment("3′ anchor (A/C/G)", "V", placeholder=True, inferred=True)
T7_REGION = Segment("T7 promoter", V3_T7, inferred=True)
HANDLE = Segment("v3 PCR handle", V3_HANDLE, inferred=True)
HANDLE_RNA = Segment("v3 PCR handle at the aRNA 5′ end", V3_HANDLE.replace("T", "U"), inferred=True)
HANDLE_SENSE = Segment("v3 PCR handle copy", revcomp(V3_HANDLE), inferred=True)
BEAD_TAGS = (BC1, TAG_LINK, BC2, UMI)
ARNA_TAGS = (HANDLE_RNA, BC1, TAG_LINK_RNA, BC2, UMI)
BEAD_PRIMER = (T7_REGION, HANDLE, *BEAD_TAGS, CAPTURE_TRACT, CAPTURE_ANCHOR)
RNA_TRACT = Segment("oligo(U) copied into aRNA", "U" * len(CAPTURE_TRACT.top), inferred=True)
SENSE_TRACT = Segment("oligo(dA) copied from aRNA", revcomp(CAPTURE_TRACT.top), inferred=True)
SENSE_ANCHOR = Segment("copy of the 3′ anchor (C/G/T)", "B", placeholder=True, inferred=True)
SENSE_PAYLOAD = (TRANSCRIPT, SENSE_ANCHOR, SENSE_TRACT, UMI, BC2, TAG_LINK_SENSE, BC1)
R1_ARM = Segment("R1-N6 Nextera Read 1 arm", V3_R1_ARM, "r1", inferred=True)
RANDOM_HEXAMER = Segment("R1-N6 random hexamer", "NNNNNN", inferred=True)
SAMPLE_INDEX = Segment("i5 library index", "NNNNNNNN", "cbc", placeholder=True, inferred=True,
                       feature=feature("spindrop_i5", "sample_index", "unknown",
                                       note="Index window of the v3 P5 PCR primer; spinDrop does not print its indices"))
P5_PRIMER = Construct((Segment("P5", P5, "p5", inferred=True), SAMPLE_INDEX,
                       Segment("R1-N6 contact", V3_P5_CONTACT, "r1", inferred=True)),
                      name="v3 indexed P5 PCR primer")
P7_PRIMER = Construct((Segment("P7", P7, "p7", inferred=True),
                       Segment("v3 handle contact", V3_HANDLE, inferred=True)),
                      name="v3 P7 PCR primer")

TITLE = DEFINITION.title
NOTES = DEFINITION.notes
SOURCE = f'Defining source: <a href="https://doi.org/{DEFINITION.doi}">{DEFINITION.citation}</a>.'
SUMMARY = ("The reported NextSeq run uses 61/8/8/14 cycles. In the opening sorted droplets, "
           "UV has released the bead primers before heat treatment. Picoinjected reagents "
           "then copy polyadenylated RNA with the released primers.")
CAVEAT = (f'The anchoring tract is inferred from the cited <a href="{BEAD_METHOD}">Zilionis bead synthesis protocol</a>. '
          'The tag widths describe intervals decoded by the linked inDrops v3 software. The T7 region, v3 linker, '
          'R1-N6 primer and both PCR primers are the inDrops v3 orders printed by Tattikota et al. (2020) and, for the '
          'library primers, Bowling et al. (2020); spinDrop cites the v3 scheme without printing them.')
# Final library from the inferred v3 PCR primers: P5-i5-Nextera Read 1 arm on the
# random-primed side, and the v3 handle plus P7 beyond BC1. The read slots
# (Read 1 transcript, Index 1 BC1, Index 2 i5, Read 2 BC2+UMI) follow from
# standard Nextera primers on this construct.
LIBRARY_P5 = Segment("P5", P5, "p5", inferred=True)
LIBRARY_P7 = Segment("P7 complement", revcomp(P7), "p7", inferred=True)
FINAL_LIBRARY = Construct([LIBRARY_P5, SAMPLE_INDEX, R1_ARM, RANDOM_HEXAMER, *SENSE_PAYLOAD,
                           HANDLE_SENSE, LIBRARY_P7],
                          name="Inferred inDrops v3 spinDrop library")
SEQ_PRIMERS = sp.standard_primers(FINAL_LIBRARY, ("Read 1", "Index 1 (i7)", "Index 2 (i5)", "Read 2"))
READ_LENGTHS = {"Read 1": 61, "Index 1 (i7)": 8, "Index 2 (i5)": 8, "Read 2": 14}
INDEX_TWO_CONTENT = ("Eight-base library index from the indexed P5 PCR primer. The v3 decoder "
                     "treats it as the sample index; spinDrop’s zUMIs configuration also uses it as BC(1–8)")
READOUT_LIMITATION = ("INFERRED — spinDrop cites the inDrops v3 barcoding scheme without printing its "
                      "oligos. The arms, handle and PCR primers are the v3 sequences printed identically "
                      "by Tattikota et al. (2020) and Bowling et al. (2020). spinDrop does not print its "
                      "i5 library indices.")

def oligos():
    return ()


def reference_finishing_orders():
    # Klein et al. Supplemental Information, printed Table S5, p. 7.
    # Tattikota et al. _Single hemocyte encapsulation and sequencing_, p. 24.
    p5 = Segment("P5", P5, "p5")
    p7 = Segment("P7", P7, "p7")
    return (
        ("Klein v1 bead-side PCR primer", (p5, Segment("PE1 contact", "TCTTTCCCTACACGA"))),
        ("Klein v1 ligation-side PCR primer", (p7, Segment("RT2-side arm", "CGGTCTCGGCATTCCTGCTGAAC"))),
        ("Tattikota v3 second-RT-side PCR primer", (
            p5, Segment("Printed index window", "XXXXXXXX", placeholder=True),
            Segment("R1-N6 contact", "TCGTCGGCAGCGTC"),
        )),
        ("Tattikota v3 bead-side PCR primer", (p7, Segment("Bead-side contact", "GGGTGTCGGGTGCAG"))),
    )


def _droplet_population_state(label, cell_role, primer_label):
    """Cellular material and bead-primer species occupy separate rows."""
    sc = Scene()
    sc.strand("cellular material", [role(cell_role)], label=label+": cellular material")
    sc.strand("barcode primer", list(BEAD_PRIMER), label=primer_label)
    return sc


def protocol_graph() -> ProtocolGraph:
    d = DEFINITION
    final = FINAL_LIBRARY
    source = f"{d.citation}; doi:{d.doi}"
    graph = ProtocolGraph(d.title, authority=source)
    inputs = graph.input(
        "cells_and_microgels", "fluorescently labelled cells and inDrop-v3 microgels",
        MaterialKind.BIOLOGICAL,
        state=_droplet_population_state("cell and inDrop-v3 microgel",
            "cell or nucleus", "microgel-bound barcode/UMI primer"), primary=True)
    sorting = graph.input("fads_gate", "occupied/viable/target fluorescence gates",
                          MaterialKind.SELECTION)
    selected = graph.product("selected_droplets", "selected occupied droplets",
                             MaterialKind.MOLECULAR,
                             state=_droplet_population_state("selected droplet",
                                 "selected cell", "microgel-bound barcode/UMI primer"))
    rejected = graph.product("rejected_droplets", "empty, damaged or unwanted droplets",
                             MaterialKind.WASTE)
    graph.react("sort_droplets", "INFERRED bead primer end — co-encapsulate and fluorescence-sort droplets",
                StepKind.SELECTION,
                ((inputs, InputRole.TEMPLATE), (sorting, InputRole.SELECTION)),
                (selected, rejected))
    graph.discard(rejected, "fails the inline fluorescence selection gates")
    lysis_hold = graph.input("lysis_hold", "25-minute incubation at 23 °C in the collection chamber",
                             MaterialKind.CONDITION)
    lysed = graph.product("lysed_droplets", "Selected droplets with cellular lysate and bead-bound primers",
                         MaterialKind.MOLECULAR,
                         state=_droplet_population_state(
                             "lysed selected droplet", "cellular lysate", "microgel-bound barcode/UMI primer"))
    graph.react("lyse_droplets", "Incubate the collected droplets for lysis", StepKind.CHEMICAL_CONVERSION,
                ((selected, InputRole.TEMPLATE), (lysis_hold, InputRole.CONDITION)), (lysed,))
    uv = graph.input("uv_release", "7-minute UV exposure after the lysis hold", MaterialKind.CONDITION)
    released = graph.product("released_primers", "Selected droplets with solubilized bead primers",
                             MaterialKind.MOLECULAR,
                             state=_droplet_population_state(
                                 "lysed selected droplet", "cellular lysate", "UV-released barcode/UMI primer"))
    graph.react("release_primers", "INFERRED bead primer end — release the bound primers by UV",
                StepKind.CHEMICAL_CONVERSION,
                ((lysed, InputRole.TEMPLATE), (uv, InputRole.CONDITION)), (released,))
    heat = graph.input("heat_treatment", "droplet heat-treatment condition",
                       MaterialKind.CONDITION)
    treated = graph.product("treated_droplets", "heat-treated selected droplets",
                            MaterialKind.MOLECULAR, state=released.state)
    graph.react("heat_treat", "Heat-treat the selected droplets, then chill", StepKind.THERMAL_TREATMENT,
                ((released, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (treated,), changes_molecule=False)
    reviewed = ["cells_and_microgels", "fads_gate", "sort_droplets",
                "lysis_hold", "lyse_droplets", "heat_treatment", "heat_treat",
                "uv_release", "release_primers"]
    # The released bead primer is already present before RT mix injection.
    rt_mix = graph.input("rt_mix", "Picoinjected First Strand Buffer, MgCl2, DTT, RNaseOUT and SuperScript III", MaterialKind.CONDITION)
    injected = graph.product("rt_injected", "selected droplets after RT-mix picoinjection", MaterialKind.MOLECULAR, state=treated.state)
    graph.react("picoinject", "Picoinject RT solution into lysate droplets at 1:1 flow ratio", StepKind.GENERIC,
                ((treated, InputRole.TEMPLATE), (rt_mix, InputRole.CONDITION)), (injected,), changes_molecule=False)
    rt_template = graph.product("library_rt_template", "RNA template within injected droplets",
                                MaterialKind.MOLECULAR, state=injected.state)
    rt_primer = graph.product("library_rt_primer", "UV-released bead primer carried in those droplets",
                              MaterialKind.OLIGO,
                              state=Construct(list(BEAD_PRIMER), name="Released barcode and UMI primer"))
    rt = graph.product("library_rt_enzyme", "SuperScript III carried in the injected solution",
                       MaterialKind.CATALYST)
    graph.react("identify_rt_components", "Identify the co-present template, released primer and injected enzyme",
                StepKind.GENERIC, ((injected, InputRole.TEMPLATE),), (rt_template, rt_primer, rt),
                changes_molecule=False, source=source)
    first_hybrid = Scene()
    first_hybrid.strand("first cDNA strand", [*BEAD_PRIMER, TRANSCRIPT], label="First cDNA strand")
    rna_tail = Segment("RNA poly(A) capture window", "A" * len(CAPTURE_TRACT.top), inferred=True)
    first_hybrid.anneal("template RNA", [rna_tail], to="first cDNA strand",
                        pair=(rna_tail.name, CAPTURE_TRACT.name), label="Template RNA at the capture window")
    cdna = graph.product("library_cdna", "Barcoded first-strand cDNA hybrid after picoinjection",
                         MaterialKind.MOLECULAR, state=first_hybrid)
    rt_program = graph.input("library_rt_program", "2 h at 50 °C, then 70 °C for 15 min", MaterialKind.CONDITION)
    graph.react("library_rt", "INFERRED capture tract — reverse-transcribe the captured RNA", StepKind.REVERSE_TRANSCRIPTION,
                ((rt_template, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL), (rt, InputRole.CATALYST),
                 (rt_program, InputRole.CONDITION)), (cdna,))
    recovery_source = ("Klein 2015 Supplemental Information p. 12, DNA-Library Preparation; "
                       "Zilionis et al. 2017, steps 129–138")
    break_mix = graph.input("post_rt_recovery", "Reference inDrop droplet-breaking and phase recovery",
                            MaterialKind.SELECTION, inferred=True, source=recovery_source)
    recovered = graph.product("pooled_first_strand", "Recovered pool of separately barcoded first strands",
                              MaterialKind.MOLECULAR, state=cdna.state, inferred=True)
    separated = graph.product("emulsion_fraction", "Separated emulsion fraction",
                              MaterialKind.WASTE, inferred=True)
    graph.react("recover_first_strand", "INFERRED inherited inDrop — break droplets and recover cDNA",
                StepKind.CLEANUP, ((cdna, InputRole.TEMPLATE), (break_mix, InputRole.SELECTION)),
                (recovered, separated), changes_molecule=False, source=recovery_source)
    graph.discard(separated, "Excluded by droplet breaking and recovery; molecular carryover remains unassigned.")
    graph.declare_reviewed_scope((break_mix.id, "recover_first_strand"), recovery_source)
    primer_digest = graph.input("post_rt_primer_digest", "Exonuclease I and HinfI",
                                MaterialKind.CATALYST, inferred=True, source=recovery_source)
    hybrid_clean = graph.input("post_rt_hybrid_cleanup", "SPRI cleanup of RNA–cDNA hybrids",
                               MaterialKind.SELECTION, inferred=True, source=recovery_source)
    hybrid = graph.product("clean_first_strand", "Recovered primer-cleaned RNA–cDNA hybrid",
                           MaterialKind.MOLECULAR, state=first_hybrid, inferred=True)
    rejected_primers = graph.product("excluded_post_rt_primers", "Primer and dimer digestion or cleanup fractions",
                                      MaterialKind.WASTE, inferred=True)
    graph.react("recover_clean_first_strand", "INFERRED inherited inDrop — remove free primers and collect the hybrids",
                StepKind.CLEANUP, ((recovered, InputRole.TEMPLATE), (primer_digest, InputRole.CATALYST),
                                   (hybrid_clean, InputRole.SELECTION)), (hybrid, rejected_primers),
                source=recovery_source)
    graph.discard(rejected_primers, "The delegated workup targets leftover primers and primer dimers.")
    graph.declare_reviewed_scope((primer_digest.id, hybrid_clean.id, "recover_clean_first_strand"), recovery_source)
    duplex_source = "Zilionis et al. (2017), Nature Protocols, steps 138–140"
    second_strand_mix = graph.input("reference_second_strand_mix",
        "Reference NEBNext mRNA second-strand enzyme mixture",
        MaterialKind.CATALYST, inferred=True, source=duplex_source)
    second_strand_buffer = graph.input("reference_second_strand_buffer",
        "Second-strand synthesis buffer from the same reference module",
        MaterialKind.CONDITION, inferred=True, source=duplex_source)
    paired = Scene()
    paired.strand("first cDNA strand", [*BEAD_PRIMER, TRANSCRIPT],
                  label="INFERRED — representative first cDNA strand")
    copied_tract = SENSE_TRACT
    paired.anneal("second-strand window", [copied_tract], to="first cDNA strand",
                  pair=(copied_tract.name, CAPTURE_TRACT.name),
                  label="INFERRED — local second-strand window")
    duplex = graph.product("reference_second_strand", "Representative double-stranded cDNA",
                            MaterialKind.MOLECULAR, state=paired, inferred=True)
    graph.react("synthesize_reference_second_strand",
                "INFERRED inherited inDrop — synthesize the complementary cDNA strand",
                StepKind.EXTENSION, ((hybrid, InputRole.TEMPLATE),
                                     (second_strand_mix, InputRole.CATALYST),
                                     (second_strand_buffer, InputRole.CONDITION)),
                (duplex,), source=duplex_source)
    graph.declare_reviewed_scope((second_strand_mix.id, second_strand_buffer.id,
                                  "synthesize_reference_second_strand"), duplex_source)
    ivt_source = 'Cited Zilionis et al. Nature Protocols inDrop workflow, steps 141–143; spinDrop Methods line 293'
    t7 = graph.input('ivt_polymerase', 'T7 RNA polymerase in inherited inDrop reference',
                     MaterialKind.CATALYST, inferred=True, source=ivt_source)
    rntps = graph.input('ivt_rntps', 'RNA nucleotide supply in the inherited IVT stock',
                        MaterialKind.MOLECULAR, inferred=True, source=ivt_source)
    ivt_products = Scene()
    ivt_products.strand('amplified RNA', [*ARNA_TAGS, RNA_TRACT, role('RNA anchor copy'), TRANSCRIPT],
                        label='INFERRED — released amplified RNA')
    ivt_products.strand('retained cDNA', paired.strands['first cDNA strand'].segs,
                        label='INFERRED — representative strand of the retained cDNA template')
    transcribed = graph.product('ivt_mixture', 'Amplified RNA and template cDNA during inherited IVT',
                                MaterialKind.MOLECULAR, state=ivt_products, inferred=True)
    graph.react('reference_ivt', 'INFERRED inherited inDrop — transcribe amplified RNA',
                StepKind.TRANSCRIPTION, ((duplex, InputRole.TEMPLATE), (t7, InputRole.CATALYST),
                                         (rntps, InputRole.STRUCTURAL)), (transcribed,), source=ivt_source)
    graph.declare_reviewed_scope((t7.id, rntps.id, 'reference_ivt'), ivt_source)
    post_ivt_source = "spinDrop Methods line 293; cited Zilionis et al. 2017, step 143"
    bead_workup = graph.input("reference_post_ivt_beads", "AMPure RNA recovery from the delegated reference",
                              MaterialKind.SELECTION, source=post_ivt_source, inferred=True)
    rna_view = Scene()
    rna_view.strand("amplified RNA", ivt_products.strands["amplified RNA"].segs,
                    label="INFERRED — recovered amplified RNA; purity and yield unassigned")
    purified_rna = graph.product("reference_recovered_arna", "Recovered amplified RNA for library preparation",
                                 MaterialKind.MOLECULAR, state=rna_view, inferred=True)
    wash_fraction = graph.product("reference_post_ivt_waste", "Separated bead-workup fractions",
                                  MaterialKind.WASTE, inferred=True)
    graph.react("recover_reference_arna", "INFERRED inherited inDrop — recover amplified RNA after IVT",
                StepKind.CLEANUP, ((transcribed, InputRole.TEMPLATE),
                                   (bead_workup, InputRole.SELECTION)),
                (purified_rna, wash_fraction), source=post_ivt_source)
    graph.declare_reviewed_scope((bead_workup.id, "recover_reference_arna"), post_ivt_source)
    graph.discard(wash_fraction, "Reference bead wash/flowthrough; exact molecular partition unassigned.")
    fragmentation_source = "spinDrop Methods line 293; cited Zilionis et al. 2017, steps 146–150"
    fragmentation_mix = graph.input(
        "reference_rna_fragmentation_mix", "Zinc-ion RNA fragmentation reagents in the inDrop reference",
        MaterialKind.CONDITION, source=fragmentation_source, inferred=True)
    fragments = Scene()
    fragments.strand("tag-bearing aRNA fragment", rna_view.strands["amplified RNA"].segs,
                     label="INFERRED — fragment spanning the tags and a variable transcript interval")
    fragments.strand("other amplified RNA fragments", (role("variable interval of amplified RNA"),),
                     label="Other recovered fragments can lack the full tag region")
    fragmented_rna = graph.product(
        "reference_fragmented_arna", "Fragmented amplified RNA",
        MaterialKind.MOLECULAR, state=fragments, inferred=True)
    graph.react("fragment_reference_arna", "INFERRED inherited inDrop — fragment amplified RNA",
                StepKind.FRAGMENTATION, ((purified_rna, InputRole.TEMPLATE),
                                         (fragmentation_mix, InputRole.CONDITION)),
                (fragmented_rna,), source=fragmentation_source)
    stop_beads = graph.input(
        "reference_fragmentation_workup", "STOP mix with AMPure beads in the inDrop reference",
        MaterialKind.SELECTION, source=fragmentation_source, inferred=True)
    recovered_fragments = graph.product(
        "reference_recovered_arna_fragments", "Recovered aRNA fragments for random-primed RT",
        MaterialKind.MOLECULAR, state=fragments, inferred=True)
    removed = graph.product(
        "reference_fragmentation_removed", "Separated bead-workup fractions",
        MaterialKind.WASTE, inferred=True)
    graph.react("recover_reference_arna_fragments",
                "INFERRED inherited inDrop — stop fragmentation and recover RNA fragments",
                StepKind.CLEANUP, ((fragmented_rna, InputRole.TEMPLATE),
                                   (stop_beads, InputRole.SELECTION)),
                (recovered_fragments, removed), source=fragmentation_source)
    graph.discard(removed, "Reference bead wash and flowthrough; composition unassigned.")
    graph.declare_reviewed_scope(
        (fragmentation_mix.id, "fragment_reference_arna", stop_beads.id,
         "recover_reference_arna_fragments"), fragmentation_source)
    library_rt_source = "spinDrop published Methods line 293; cited Zilionis et al. 2017, steps 151–156"
    random_primer = graph.input("reference_library_rt_primer", "R1-N6 random primer",
                                MaterialKind.OLIGO, source=library_rt_source, inferred=True,
                                state=Construct((R1_ARM, RANDOM_HEXAMER), name="R1-N6 primer"))
    reverse_transcriptase = graph.input("reference_library_rt", "InDrop reference reverse transcriptase",
                                       MaterialKind.CATALYST, source=library_rt_source, inferred=True)
    cdna_view = Scene()
    cdna_view.strand("copied cDNA", (R1_ARM, RANDOM_HEXAMER, *SENSE_PAYLOAD, HANDLE_SENSE),
                     label="INFERRED inDrop-reference cDNA from recovered amplified RNA")
    retained_rna = recovered_fragments.state.strands["tag-bearing aRNA fragment"]
    cdna_view.strand("amplified RNA template", retained_rna.segs,
                     label="Separate retained RNA template in the RT mixture")
    copied_cdna = graph.product("reference_library_cdna", "Random-primed library cDNA and companion RNA",
                         MaterialKind.MOLECULAR, state=cdna_view, inferred=True)
    graph.react("reference_library_copy", "INFERRED inherited inDrop — copy recovered aRNA fragments",
                StepKind.REVERSE_TRANSCRIPTION,
                ((recovered_fragments, InputRole.TEMPLATE), (random_primer, InputRole.STRUCTURAL),
                 (reverse_transcriptase, InputRole.CATALYST)), (copied_cdna,), source=library_rt_source)
    reserve = graph.product("reference_library_backup", "InDrop pre-PCR cDNA backup",
                            MaterialKind.MOLECULAR, state=copied_cdna.state, inferred=True)
    processing = graph.product("reference_library_processing", "RT-product aliquot for bead cleanup",
                               MaterialKind.MOLECULAR, state=copied_cdna.state, inferred=True)
    graph.react("reference_library_allocate", "INFERRED inherited inDrop — separate the pre-PCR backup",
                StepKind.SPLIT, ((copied_cdna, InputRole.TEMPLATE),), (processing, reserve),
                changes_molecule=False, source=library_rt_source)
    graph.mark_terminal(Terminal(reserve.id, Disposition.STORED, "Stored in the delegated workflow."))
    reference_beads = graph.input("reference_library_beads", "InDrop reference AMPure cleanup",
                                  MaterialKind.SELECTION, source=library_rt_source, inferred=True)
    clean_view = Scene()
    clean_view.strand("copied cDNA", copied_cdna.state.strands["copied cDNA"].segs,
                      label="INFERRED cDNA recovered for library finishing")
    pre_pcr = graph.product("reference_library_pre_pcr", "Recovered library cDNA",
                            MaterialKind.MOLECULAR, state=clean_view, inferred=True)
    removed = graph.product("reference_library_removed", "Separated bead-workup fractions",
                            MaterialKind.WASTE, inferred=True)
    graph.react("reference_library_cleanup", "INFERRED inherited inDrop — recover the cDNA aliquot",
                StepKind.CLEANUP, ((processing, InputRole.TEMPLATE), (reference_beads, InputRole.SELECTION)),
                (pre_pcr, removed), source=library_rt_source)
    graph.discard(removed, "Separated reference workup fractions. RNA partition remains open.")
    graph.declare_reviewed_scope((random_primer.id, reverse_transcriptase.id, "reference_library_copy",
                                  "reference_library_allocate", reference_beads.id, "reference_library_cleanup"),
                                 library_rt_source)
    finishing_source = "spinDrop Methods, Picoinjection of RT mix; Zilionis et al. 2017, steps 160–163"
    primer_mix = graph.input("reference_library_pcr_primer_mix", "InDrop reference library PCR primer mix",
                             MaterialKind.MOLECULAR, source=finishing_source, inferred=True)
    def primer_scene(construct):
        scene = Scene()
        scene.strand(construct.name, list(construct), label=construct.name)
        return scene

    primers = tuple(graph.product(
        f"reference_library_pcr_primer_{number}", label, MaterialKind.OLIGO,
        source=finishing_source + "; " + V3_SOURCES, inferred=True,
        state=primer_scene(construct), chemical_state=construct,
    ) for number, label, construct in ((1, "Indexed P5 PCR primer", P5_PRIMER),
                                       (2, "P7 handle PCR primer", P7_PRIMER)))
    graph.react("reference_library_primer_components", "Identify two primer contributions from one reference mix",
                StepKind.GENERIC, ((primer_mix, InputRole.TEMPLATE),), primers,
                changes_molecule=False, source=finishing_source)
    polymerase = graph.input("reference_library_pcr_mix", "InDrop reference PCR mix",
                             MaterialKind.CATALYST, source=finishing_source, inferred=True)
    pcr_geometry = StrandPCRGeometry(
        pre_pcr.state,
        (PCRStrandContact("copied cDNA", primers[1].id, P7_PRIMER, len(V3_HANDLE)),),
        "INFERRED — the P7 primer pairs with the copied v3 handle at the cDNA 3′ end. Its copy "
        "creates the R1-N6 contact for the indexed P5 primer.", template_id=pre_pcr.id)
    handle_copy, = pcr_geometry.bindings()
    pcr_product = PrimerExtension(handle_copy.product(name="P7 primer copy"), P5_PRIMER,
                                  len(V3_P5_CONTACT),
                                  "The indexed P5 primer pairs with the copied R1-N6 arm.").product()
    if pcr_product.top() != final.top():
        raise ValueError("the inferred v3 PCR product must equal the drawn final library")
    amplified = graph.product("reference_library_amplified", "Amplified spinDrop library mixture",
                              MaterialKind.MOLECULAR, state=final, inferred=True)
    graph.react(
        "reference_library_pcr", "INFERRED inherited inDrop — amplify the recovered library cDNA",
        StepKind.PCR, ((pre_pcr, InputRole.TEMPLATE), (primers[0], InputRole.STRUCTURAL),
                       (primers[1], InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
        (amplified,), geometry=pcr_geometry,
        source=finishing_source,
    )
    recovery = graph.input("reference_amplified_library_beads", "InDrop reference post-PCR bead cleanup",
                           MaterialKind.SELECTION, source=finishing_source, inferred=True)
    library = graph.product("library_library", "Recovered spinDrop sequencing library",
                            MaterialKind.LIBRARY, state=amplified.state, inferred=True)
    recovery_waste = graph.product("reference_amplified_library_waste",
                                   "Fractions separated during the reference cleanup",
                                   MaterialKind.WASTE, inferred=True)
    graph.react("reference_library_pcr_cleanup", "INFERRED inherited inDrop — recover the amplified library",
                StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE), (recovery, InputRole.SELECTION)),
                (library, recovery_waste), changes_molecule=False, source=finishing_source)
    graph.discard(recovery_waste, "The reference workup collects the bead eluate. Fraction composition is unassigned.")
    graph.declare_reviewed_scope(
        (primer_mix.id, "reference_library_primer_components", *(p.id for p in primers),
         polymerase.id, recovery.id, "reference_library_pcr", "reference_library_pcr_cleanup",
         library.id), finishing_source)
    acquisition_source = "Published spinDrop Methods, Picoinjection of RT mix"
    sequencing_context = graph.input(
        "nextseq_sequencing_context", "NextSeq 75-bp High Output acquisition",
        MaterialKind.CONDITION, source=acquisition_source)
    loaded = graph.product("loaded_library", "spinDrop library at the reported acquisition",
                           MaterialKind.LIBRARY, state=library.state)
    graph.react("load_library", "Supply the inDrop-v3 library to the reported NextSeq run",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE),
                                   (sequencing_context, InputRole.CONDITION)), (loaded,),
                changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope(("nextseq_sequencing_context", "load_library", loaded.id),
                                 f"{acquisition_source}; {V3_REVIEW}")
    graph.sequence(loaded, SequencingPlan(library=loaded.state, primers=SEQ_PRIMERS,
        acquired_roles=("Read 1", "Index 1 (i7)", "Index 2 (i5)", "Read 2"), read_lengths=READ_LENGTHS,
        read_uses={"Read 1": "include", "Index 1 (i7)": "extract", "Index 2 (i5)": "demultiplex",
                   "Read 2": "extract"},
        limitation=READOUT_LIMITATION))
    reviewed.extend(("rt_mix", "picoinject", "identify_rt_components", "library_rt", "library_rt_program"))
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()
