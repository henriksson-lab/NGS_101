"""Robertson et al. 2007 ChIP-seq and original single-read Solexa library."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import seqprimers as sp
from chemdraw import Construct, Row, Scene, Segment, revcomp
from chromatin_epigenetics import antibody_enzyme_rows
from adapter_ligation import AdapterLigationGeometry
from endprep import dA_tailed_scene, repair_and_dA_tail
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (DetailView, Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind)
from protocol_model import molecule, role


def seg(name, top, tag=None, **kw):
    return Segment(name, top, tag, **kw)


TITLE = "ChIP-seq — conventional immunoprecipitation library"
NOTES = "01_chip-seq.html"
SOURCE = 'Defining protocol: <a href="https://doi.org/10.1038/nmeth1068">Robertson et al., <i>Nature Methods</i> 4:651–657 (2007)</a>.'
SUPPLEMENT = "Robertson et al. 2007 Supplementary Methods (Springer MOESM305), ChIP DNA preparation"
# Robertson et al. 2007 publisher PDF, Methods "Illumina library construction and
# sequencing" (nmeth1068.pdf.txt lines 751-786), read 2026-10-17.
ARTICLE = ("Robertson et al. 2007, Methods \u201cIllumina library construction and sequencing\u201d")
GUIDE = ("Illumina, Preparing Samples for ChIP Sequencing of DNA, part 11257047 Rev. A (2007); "
         "Robertson et al. follow Illumina's \u201cmanufacturer's instructions\u201d for end repair, "
         "A-tailing, ligation and PCR without naming the document, so the guide's reagent details "
         "are assumed to be those instructions")
OLIGO_SOURCE = "Illumina, Oligonucleotide Sequences for Genomic DNA, legacy single-read kit."
ADAPTER_INFERENCE = ("INFERRED — the vendor's legacy genomic DNA sequence listing gives both adapter "
                     "strands and both PCR primer bodies. Their assignment to the 2007 experimental "
                     "stocks (parts 1000521, 1000537 and 1000538) remains inferred")
SUMMARY = ("The original Solexa run reads 27 bases from one end of each genomic fragment. "
           "The opening DNA was recovered from a gel after sonication, immunoprecipitation "
           "and reversal of the protein–DNA crosslinks.")
CAVEAT = ("This 2007 protocol predates TruSeq and sample indexing. Chromatin preparation follows Robertson et al.’s Supplementary Methods; "
          "the library order, gel, cleanups, PCR cycles and 27 sequencing cycles follow the article’s Methods. For enzyme mixes the article "
          "defers to Illumina’s instructions, so reagent details shown come from Illumina’s 2007 ChIP-Seq Sample Prep guide "
          "(part 11257047), whose identity with those instructions is assumed. The legacy Illumina genomic DNA sequence "
          "listing supplies the oligo bases. Their assignment to the study stocks is <inf>marked inferred</inf>. "
          "No sample index is described; an unindexed read is inferred.")

GENOMIC_ADAPTER_BOTTOM = il.TRUSEQ_READ1
# Legacy Illumina genomic DNA listing. Its mapping to the study's numbered stocks is inferred.
GENOMIC_PCR1 = il.TRUSEQ_P5_FULL
GENOMIC_PCR2 = "CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT"
# The primer's 3'-terminal T pairs with the insert's dA junction; the rest determines
# the inferred phosphorylated adapter oligo rather than duplicating it independently.
GENOMIC_ADAPTER_TOP = revcomp(GENOMIC_PCR2)[1:]


def adapter_strands():
    return (
        [seg("Read 1 fork arm", GENOMIC_ADAPTER_BOTTOM[:-13], "r1", inferred=True),
         seg("genomic stem complement", GENOMIC_ADAPTER_BOTTOM[-13:-1], "r1", inferred=True),
         seg("3′ T", GENOMIC_ADAPTER_BOTTOM[-1], "r1", inferred=True)],
        [seg("genomic stem", GENOMIC_ADAPTER_TOP[:12], "p7", inferred=True),
         seg("genomic fork arm", GENOMIC_ADAPTER_TOP[12:], "p7", inferred=True)],
    )


def adapter_scene() -> Scene:
    bottom, top = adapter_strands()
    sc = Scene()
    sc.strand("bottom", bottom, label="Genomic Adapter Oligo")
    sc.anneal("top", top, to="bottom", pair=("genomic stem", "genomic stem complement"),
              label="Genomic Adapter Oligo", mod5="p",
              unpaired=("genomic fork arm",))
    sc.ligation_end("bottom", "3′ T", kind="cohesive", polarity="3-prime",
                    owner="adapter", text="3′-T ligation overhang")
    return sc


CHIP_INSERT = seg("ChIP-enriched DNA", "XXX...XXX", placeholder=True)


def tailed_scene() -> Scene:
    return dA_tailed_scene(repair_and_dA_tail(Construct([CHIP_INSERT])),
                           label="dA-tailed ChIP DNA")


def ligated_scene() -> Scene:
    donor_long, donor_short = adapter_strands()
    tail = seg("insert 3′ dA", "A")
    strand = [*donor_long, CHIP_INSERT, tail, *donor_short]
    sc = Scene()
    sc.strand("top", strand, label="Adapter-ligated DNA")
    sc.anneal("bottom", strand, to="top", pair=(CHIP_INSERT.name, CHIP_INSERT.name),
              label="", unpaired=("Read 1 fork arm", "genomic fork arm"))
    for name in ("top", "bottom"):
        sc.junction(name, "3′ T", CHIP_INSERT.name, "ligation")
        sc.junction(name, tail.name, "genomic stem", "ligation")
    return sc


def genomic_pcr_reference(template):
    ligated = Construct(template.strands["top"].segs, name="Vendor-reference adapter-ligated strand")
    reverse = PrimerExtension(
        ligated, Construct([seg("Genomic reverse PCR primer", GENOMIC_PCR2, inferred=True)],
                           name="Genomic reverse PCR primer"),
        len(GENOMIC_PCR2),
        "The reverse primer pairs across the vendor adapter arm and the adjacent insert dA.")
    forward = PrimerExtension(
        reverse.product("First copy from the genomic reverse primer"),
        Construct([seg("Genomic forward PCR primer", GENOMIC_PCR1, inferred=True)],
                  name="Genomic forward PCR primer"),
        len(GENOMIC_ADAPTER_BOTTOM),
        "The forward primer pairs with the copied Read 1 arm. Its 5′ tail supplies "
        "the remainder of the P5 region.")
    if forward.product().top() != FINAL_LIBRARY.top():
        raise ValueError("the vendor-reference PCR copies disagree with the library sequence")
    return reverse, forward


SEQ_PRIMERS = (sp.custom(
    "Read 1", "Genomic DNA sequencing primer", il.TRUSEQ_READ1,
    "INFERRED assignment to the 2007 sequencing stock. " + OLIGO_SOURCE),)


def final_library() -> Construct:
    lib = Construct([
        seg("P5 / PCR primer 1.1", il.P5, "p5", inferred=True),
        seg("Read 1 remainder", il.TRUSEQ_READ1[4:], "r1", inferred=True),
        seg("ChIP-enriched DNA", "XXX...XXX", placeholder=True),
        seg("dA junction", "A"),
        seg("Genomic adapter / PCR primer 2.1 arm", GENOMIC_ADAPTER_TOP, "p7", inferred=True),
    ], name="2007 ChIP-seq library")
    problems = sp.verify(lib, SEQ_PRIMERS, required_roles=("Read 1",))
    if problems:
        raise ValueError("invalid original ChIP-seq library: " + "; ".join(problems))
    return lib


FINAL_LIBRARY = final_library()
# Article Methods line 785 ("27 cycles of sequencing on the Illumina cluster station
# and 1G analyzer"); also Supplementary Data 1 README (MOESM306) lines 18-21.
FINAL_READ_LENGTH = 27
FINAL_CAPTION = ("INFERRED — the vendor’s legacy adapter and PCR primer sequences reconstruct this "
                 "single-read library. Their assignment to the study stocks remains inferred.")
SEQUENCING_INTRO = ("One single-end genomic read of 27 cycles on the Illumina cluster station and 1G analyzer (article "
                    "Methods: \u201c27 cycles of sequencing\u201d; each 27-bp read \u201cdirectionally represents one end of a DNA "
                    "fragment\u201d). No sample index is described; the unindexed layout is inferred.")


def sections():
    return [
        ("Crosslink and fragment chromatin",
         [Row(chunks=[("protein—DNA chromatin → formaldehyde crosslink → sonicated fragments", None, False)])],
         "Mechanical shearing defines fragment ends independently of the target protein."),
        ("Immunoprecipitate the target",
         antibody_enzyme_rows("bead capture", "retain target-associated fragments"),
         "A target-specific antibody enriches crosslinked protein–DNA complexes; crosslinks are then reversed."),
        ("Repair and add one 3-prime dA to each end",
         tailed_scene().rows(),
         "The 3-prime dA overhangs are shown before the forked adapter is introduced."),
        ("INFERRED — ligate the Genomic Adapter", ligated_scene().rows(),
         "The original Illumina single-read fork has a 3′-T ligation overhang. PCR primers 1.1 and 2.1 complete the flow-cell arms."),
    ]


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    cells = graph.input("cells", "input cells", MaterialKind.BIOLOGICAL,
                        state=molecule("cells", (role("native protein-DNA chromatin"),)),
                        primary=True)
    formaldehyde = graph.input("formaldehyde", "1% formaldehyde, 10 min room temperature; 125 mM glycine stop",
                               MaterialKind.CONDITION, source=SUPPLEMENT)
    fixed = graph.product("fixed_chromatin", "formaldehyde-cross-linked chromatin",
                          MaterialKind.MOLECULAR, state=cells.state)
    graph.react("crosslink", "Cross-link protein-DNA chromatin",
                StepKind.CROSS_LINKING,
                ((cells, InputRole.TEMPLATE), (formaldehyde, InputRole.CONDITION)),
                (fixed,))
    sonication = graph.input("sonication", "nuclear lysis in RIPA; Branson 250 sonication, seven 30-s pulses, ~700 bp average",
                             MaterialKind.CONDITION, source=SUPPLEMENT)
    fragments = graph.product("chromatin_fragments", "sonicated cross-linked chromatin",
                              MaterialKind.MOLECULAR, state=fixed.state)
    graph.react("fragment", "Sonicate cross-linked chromatin", StepKind.FRAGMENTATION,
                ((fixed, InputRole.TEMPLATE), (sonication, InputRole.CONDITION)),
                (fragments,))
    antibody = graph.input("target_antibody", "anti-STAT1 rabbit polyclonal (Santa Cruz sc-345) overnight 4 °C, Protein A agarose beads, RIPA/PBS washes",
                           MaterialKind.SELECTION, source=SUPPLEMENT)
    selected = graph.product("selected_chromatin", "target-associated chromatin fragments",
                             MaterialKind.MOLECULAR, state=fragments.state)
    flowthrough = graph.product("ip_flowthrough", "unbound chromatin fragments",
                                MaterialKind.WASTE)
    graph.react("immunoprecipitate", "Immunoprecipitate target-associated chromatin",
                StepKind.AFFINITY_CAPTURE,
                ((fragments, InputRole.TEMPLATE), (antibody, InputRole.SELECTION)),
                (selected, flowthrough))
    graph.discard(flowthrough, "is washed away from the Protein A agarose immunoprecipitate")
    reversal = graph.input("crosslink_reversal", "elution in TE/1% SDS; cross-link reversal overnight at 65 °C",
                           MaterialKind.CONDITION, source=SUPPLEMENT)
    purification = graph.input(
        "dna_purification", "RNase A 1 h 37 °C, proteinase K 2 h 45 °C, phenol:chloroform:isoamyl alcohol, ethanol precipitation",
        MaterialKind.CATALYST, source=SUPPLEMENT)
    removed = graph.product("removed_protein_rna", "digested RNA, protein and organic/aqueous extraction waste",
                            MaterialKind.WASTE, source=SUPPLEMENT)
    dna = graph.product("recovered_dna", "de-cross-linked ChIP-enriched DNA",
                        MaterialKind.MOLECULAR, state=selected.state)
    graph.react("reverse_crosslinks", "Reverse cross-links and recover ChIP DNA",
                StepKind.DEPROTEINIZATION,
                ((selected, InputRole.TEMPLATE), (reversal, InputRole.CONDITION),
                 (purification, InputRole.CATALYST)),
                (dna, removed), source=SUPPLEMENT)
    graph.discard(removed, "is removed by phenol:chloroform extraction and ethanol precipitation")
    page_gel = graph.input("page_size_selection",
                           "12% PAGE of 5–50 ng immunoprecipitate; excise 100–300 bp",
                           MaterialKind.SELECTION, source=ARTICLE)
    sized = graph.product("size_selected", "Excised gel slice containing 100–300 bp ChIP DNA",
                          MaterialKind.MOLECULAR, state=dna.state)
    rejected = graph.product("rejected_sizes", "ChIP DNA outside the excised 100–300 bp slice",
                             MaterialKind.WASTE, source=ARTICLE)
    graph.react("size_select", "Size-fractionate the immunoprecipitated DNA before library preparation",
                StepKind.SELECTION,
                ((dna, InputRole.TEMPLATE), (page_gel, InputRole.SELECTION)),
                (sized, rejected), source=ARTICLE)
    graph.discard(rejected, "remains in the polyacrylamide gel outside the excised 100–300 bp slice")
    gel_workup = graph.input("gel_recovery_medium",
                             "Overnight elution at 4 °C in LoTE/ammonium acetate, then QIAquick PCR purification",
                             MaterialKind.SELECTION, source=ARTICLE)
    eluate = graph.product("gel_recovery_eluate", "Recovered 100–300 bp ChIP DNA",
                           MaterialKind.MOLECULAR, state=sized.state)
    gel_waste = graph.product("gel_recovery_waste", "Residual gel and fractions excluded by QIAquick",
                              MaterialKind.WASTE)
    graph.react("gel_recovery", "Elute DNA from the excised gel and recover it on QIAquick",
                StepKind.CLEANUP, ((sized, InputRole.TEMPLATE), (gel_workup, InputRole.SELECTION)),
                (eluate, gel_waste), source=ARTICLE, changes_molecule=False)
    graph.discard(gel_waste, "Removed during recovery from the excised gel slice")
    repair = graph.input("end_repair_mix",
                         "1:5 T4:Klenow DNA polymerase mix (Illumina), 30 min 20 °C. Guide mix also "
                         "contains T4 PNK, dNTPs and ATP ligase buffer",
                         MaterialKind.CATALYST, source=ARTICLE + "; " + GUIDE)
    repaired = graph.product("end_repaired", "end-repaired phosphorylated ChIP DNA",
                             MaterialKind.MOLECULAR, state=dna.state)
    graph.react("end_repair", "Repair and phosphorylate recovered DNA ends",
                StepKind.END_REPAIR,
                ((eluate, InputRole.TEMPLATE), (repair, InputRole.CATALYST)), (repaired,),
                source=ARTICLE)
    def precipitate_and_recover(key, template, label, workup):
        supplies = graph.input(key + "_supplies", workup, MaterialKind.SELECTION, source=ARTICLE)
        retained = graph.product(key + "_retained", label, MaterialKind.MOLECULAR,
                                 state=template.state, source=ARTICLE)
        rejected = graph.product(key + "_excluded", "Excluded extraction and precipitation fractions",
                                 MaterialKind.WASTE, source=ARTICLE)
        graph.react(key, label, StepKind.CLEANUP,
                    ((template, InputRole.TEMPLATE), (supplies, InputRole.SELECTION)),
                    (retained, rejected), source=ARTICLE, changes_molecule=False)
        graph.discard(rejected, "Only the recovered DNA precipitate goes forward.")
        graph.declare_reviewed_scope((key, supplies.id, retained.id, rejected.id), ARTICLE)
        return retained

    repaired = precipitate_and_recover(
        "recover_repaired_dna", repaired, "Recover end-repaired DNA after extraction and precipitation",
        "Phenol–chloroform–isoamyl alcohol with phase-lock gel, ethanol/glycogen/ammonium acetate precipitation",
    )
    tailing = graph.input("tailing_polymerase",
                          "Klenow exo− (3′ and 5′ exo minus; Illumina), 30 min 37 °C",
                          MaterialKind.CATALYST, source=ARTICLE)
    datp = graph.input("datp", "1 mM dATP tailing nucleotide", MaterialKind.MOLECULAR, source=GUIDE)
    tailed = graph.product(
        "da_tailed", "3′-dA-tailed ChIP DNA", MaterialKind.MOLECULAR,
        state=tailed_scene())
    graph.react("da_tail", "Add one 3′ dA to each repaired fragment end",
                StepKind.TAILING,
                ((repaired, InputRole.TEMPLATE), (datp, InputRole.STRUCTURAL),
                 (tailing, InputRole.CATALYST)), (tailed,), source=ARTICLE)
    tailed = precipitate_and_recover(
        "recover_tailed_dna", tailed, "Recover and resuspend A-tailed DNA for adapter ligation",
        "Extraction and precipitation as for repaired DNA, two 70% ethanol washes and LoTE resuspension",
    )
    adapter = graph.input("genomic_adapter", "Illumina adaptor oligonucleotide mix (Adapter Oligo Mix, part 1000521), diluted 1/10",
                          MaterialKind.ADAPTER, state=adapter_scene(),
                          source=ADAPTER_INFERENCE, inferred=True)
    ligase = graph.input("adapter_ligase",
                         "DNA ligase per Illumina instructions (guide: 15 min room temperature)",
                         MaterialKind.CATALYST, source=ARTICLE + "; " + GUIDE)
    ligated = graph.product("adapter_ligated", "Genomic-Adapter-ligated ChIP DNA",
                            MaterialKind.MOLECULAR, state=ligated_scene(), inferred=True)
    graph.react("adapter_ligation", "Ligate the original Illumina Genomic Adapter",
                StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (ligated,), source=ARTICLE,
                geometry=AdapterLigationGeometry.known(
                    "cohesive", adapter.state, tailed.state,
                    statement=("The article ligates Illumina adapters to single adenine-tailed DNA; the 2007 Illumina "
                               "guide states that the adapters carry a single 3′ T overhang that pairs with the "
                               "fragment's 3′ dA. " + ADAPTER_INFERENCE + ".")))
    ligation_cleanup = graph.input("ligation_cleanup_medium", "QIAquick PCR Purification Kit with warmed elution buffer",
                                   MaterialKind.SELECTION, source=ARTICLE)
    recovered = graph.product("recovered_ligated_dna", "QIAquick eluate containing ligated ChIP DNA",
                              MaterialKind.MOLECULAR, state=ligated.state, inferred=True)
    ligation_excluded = graph.product("ligation_cleanup_excluded", "Fractions excluded by QIAquick",
                                     MaterialKind.WASTE, source=ARTICLE)
    graph.react("ligation_cleanup", "Recover ligated DNA with QIAquick",
                StepKind.CLEANUP, ((ligated, InputRole.TEMPLATE),
                                   (ligation_cleanup, InputRole.SELECTION)),
                (recovered, ligation_excluded), source=ARTICLE, changes_molecule=False)
    graph.discard(ligation_excluded, "Excluded during column recovery; composition unresolved")
    aliquot_10 = graph.product("pcr_input_10", "Recovered adapter-ligated DNA for 10 cycles",
                               MaterialKind.MOLECULAR,state=recovered.state)
    aliquot_15 = graph.product("pcr_input_15", "Recovered adapter-ligated DNA for 15 cycles",
                               MaterialKind.MOLECULAR,state=recovered.state)
    graph.react("allocate_pcr", "Allocate separate 10- and 15-cycle PCR reactions",
                StepKind.SPLIT, ((recovered, InputRole.TEMPLATE),), (aliquot_10, aliquot_15),
                changes_molecule=False, source=ARTICLE)
    reverse_ref, forward_ref = genomic_pcr_reference(recovered.state)
    primer1 = graph.input("pcr_primer_1_1", "PCR primer 1.1 (Illumina, part 1000537)",
                          MaterialKind.OLIGO, state=forward_ref.primer, inferred=True, source=OLIGO_SOURCE)
    primer2 = graph.input("pcr_primer_2_1", "PCR primer 2.1 (Illumina, part 1000538)",
                          MaterialKind.OLIGO, state=reverse_ref.primer, inferred=True, source=OLIGO_SOURCE)
    polymerase = graph.input("pcr_polymerase", "Phusion polymerase (Finnzymes)",
                             MaterialKind.CATALYST, source=ARTICLE)
    pcr_cleanup = graph.input("pcr_cleanup_medium", "QIAquick MinElute kit",
                              MaterialKind.SELECTION, source=ARTICLE)

    def amplify_aliquot(template, cycles, *, suffix=""):
        amplified = graph.product("amplified_dna" + suffix,
                                  f"Adapter-modified product from the {cycles}-cycle reaction",
                                  MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
        pcr_id = "library_pcr" + suffix
        graph.react(pcr_id, f"Amplify with Genomic PCR primers 1.1 and 2.1 ({cycles} cycles)",
                    StepKind.PCR,
                    ((template, InputRole.TEMPLATE), (primer1, InputRole.STRUCTURAL),
                     (primer2, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                    (amplified,), source=ARTICLE, geometry=StrandPCRGeometry(
                        template.state,
                        (PCRStrandContact("top", primer2.id, reverse_ref.primer,
                                          reverse_ref.anneal_nt),),
                        "INFERRED legacy reference. Primer 2.1 pairs on the selected retained "
                        "adapter-ligated strand. Primer 1.1 contacts its copied daughter. "
                        "Exact study stock sequences and complete first-cycle occupancy remain open."))
        retained = graph.product("sequencing_library" + suffix, FINAL_LIBRARY.name,
                                 MaterialKind.LIBRARY, state=amplified.state)
        excluded = graph.product("pcr_cleanup_excluded" + suffix, "Fractions excluded by MinElute",
                                 MaterialKind.WASTE, source=ARTICLE)
        cleanup_id = "pcr_cleanup" + suffix
        graph.react(cleanup_id, f"Purify the {cycles}-cycle product separately with MinElute",
                    StepKind.CLEANUP, ((amplified, InputRole.TEMPLATE),
                                       (pcr_cleanup, InputRole.SELECTION)),
                    (retained, excluded), source=ARTICLE)
        graph.discard(excluded, "Excluded during column recovery; composition unresolved")
        graph.declare_reviewed_scope((pcr_id, cleanup_id, retained.id), ARTICLE)
        return retained

    library = amplify_aliquot(aliquot_10, 10)
    alternative = amplify_aliquot(aliquot_15, 15, suffix="_15")
    graph.mark_terminal(Terminal(alternative.id, Disposition.UNRESOLVED,
                                 "The article reports both PCRs and does not identify which supplied sequencing."))
    graph.declare_reviewed_scope(("allocate_pcr", aliquot_10.id, aliquot_15.id), ARTICLE)
    graph.annotate(DetailView(
        "library_pcr", "INFERRED — primer 1.1 contact on the copied daughter",
        forward_ref.statement + " " + OLIGO_SOURCE, state=forward_ref.rows()))
    graph.annotate(SourceDiscrepancy(
        "size_select", "Size selection and PCR: article versus Illumina 2007 guide",
        (SourceClaim("Robertson et al. 2007, Methods \u201cIllumina library construction and sequencing\u201d",
                     "5–50 ng immunoprecipitate size-fractionated by 12% PAGE (100–300 bp) before end repair; "
                     "no post-ligation gel described; separate 10- and 15-cycle Phusion PCRs."),
         SourceClaim("Illumina part 11257047 Rev. A (2007), gel purification and PCR sections",
                     "2% agarose gel after adapter ligation, excising 200 ± 25 bp; 18 PCR cycles.")),
        "The page follows the article: PAGE size selection of the ChIP DNA first, QIAquick after "
        "ligation, then separate 10- and 15-cycle PCRs. Guide details are used only for reagent compositions "
        "the article leaves to the manufacturer's instructions.",
        "The article describes its own library steps and cites Illumina instructions only for the "
        "enzymatic reactions; it does not name the guide.",
        "Whether the authors also performed the guide's post-ligation gel is not stated; the "
        "article does not say which of the 10- and 15-cycle products was sequenced."))
    qc_source = ARTICLE + "; Methods, Illumina library construction and sequencing"
    quality_sample = graph.product("analytical_library_sample", "Aliquot for DNA 1000 and NanoDrop analytical measurements",
                                   MaterialKind.QC, state=library.state)
    retained_for_cluster = graph.product("cluster_stock", "Purified library available for cluster generation",
                                         MaterialKind.LIBRARY, state=library.state)
    graph.react("allocate_library_qc", "Allocate analytical material before cluster generation",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (quality_sample, retained_for_cluster),
                changes_molecule=False, source=qc_source)
    qc_dilution = graph.input("library_qc_dilution", "Dilute the 1.5 µL analytical aliquot to 10 nM",
                              MaterialKind.CONDITION, source=qc_source)
    diluted_sample = graph.product("diluted_library_sample", "Diluted library DNA for quality assessment",
                                   MaterialKind.MOLECULAR, state=quality_sample.state)
    graph.react("dilute_library_qc", "Dilute only the analytical library aliquot", StepKind.GENERIC,
                ((quality_sample, InputRole.TEMPLATE), (qc_dilution, InputRole.CONDITION)),
                (diluted_sample,), changes_molecule=False, source=qc_source)
    quality_assay = graph.input("library_quality_assay", "Agilent DNA 1000 series II and NanoDrop 7500",
                                MaterialKind.CONDITION, source=qc_source)
    assayed = graph.product("assayed_library_sample", "Library aliquot after the analytical measurements",
                            MaterialKind.QC)
    graph.react("measure_library_qc", "Measure DNA quality on the diluted analytical aliquot",
                StepKind.GENERIC, ((diluted_sample, InputRole.TEMPLATE), (quality_assay, InputRole.CONDITION)),
                (assayed,), changes_molecule=False, source=qc_source)
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, "Independent analytical material."))
    graph.declare_reviewed_scope(("allocate_library_qc", retained_for_cluster.id,
                                  qc_dilution.id, "dilute_library_qc",
                                  quality_assay.id, "measure_library_qc"), qc_source)
    graph.sequence(retained_for_cluster, SequencingPlan(
        library=retained_for_cluster.state, primers=tuple(SEQ_PRIMERS),
        acquired_roles=("Read 1",), read_lengths={"Read 1": FINAL_READ_LENGTH},
        read_uses={"Read 1": "include"},
        limitation="The representative connection uses the 10-cycle branch. The article does not "
                   "assign the sequenced material to either of its two PCR runs. GEO GSM385515 "
                   "links the unstimulated HeLa S3 STAT1 library to SRA SRX003317 and describes "
                   "iterative trimming during mapping. The protocol’s 27 cycles describe acquisition."))
    # Reviewed against Robertson et al. Supplementary Methods (ChIP DNA preparation).
    graph.declare_reviewed_scope((
        "cells", "formaldehyde", "crosslink", "sonication", "fragment",
        "target_antibody", "immunoprecipitate", "crosslink_reversal",
        "dna_purification", "reverse_crosslinks"), SUPPLEMENT)
    # This reviewed scope covers the study operations and stock names. The
    # legacy manufacturer's sequence listing supports the separate reference views.
    graph.declare_reviewed_scope({
        "article_page_size_selection": "page_size_selection", "article_size_select": "size_select",
        "article_gel_recovery_medium": "gel_recovery_medium", "article_gel_recovery": "gel_recovery",
        "article_end_repair_mix": "end_repair_mix", "article_end_repair": "end_repair",
        "article_tailing_polymerase": "tailing_polymerase", "article_da_tail": "da_tail",
        "article_adapter_ligase": "adapter_ligase", "article_adapter_ligation": "adapter_ligation",
        "article_ligation_cleanup": "ligation_cleanup",
        "article_ligation_cleanup_medium": "ligation_cleanup_medium",
        "article_pcr_primer_1_1": "pcr_primer_1_1", "article_pcr_primer_2_1": "pcr_primer_2_1",
        "article_pcr_polymerase": "pcr_polymerase", "article_library_pcr": "library_pcr",
        "article_pcr_cleanup": "pcr_cleanup",
        "article_pcr_cleanup_medium": "pcr_cleanup_medium",
        # The article names the adaptor oligonucleotide mix (1/10) and the resulting
        # library, not their bases (the material is inferred).
        "article_adapter_oligo_mix": "genomic_adapter",
        "article_chip_seq_library": "sequencing_library"}, ARTICLE)
    # Guide-only reagent detail: the 1 mM dATP tailing nucleotide.
    graph.declare_reviewed_scope({"guide_datp": "datp"}, GUIDE)
    return graph.require_publishable()
