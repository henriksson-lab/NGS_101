"""Source-owned 2016 DRIPc-seq pathway; the 2019 procedure is a comparator."""
import seqprimers as sp
from types import SimpleNamespace
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from illumina import P7_RC, STEM, STEM_COMPLEMENT, TRUSEQ_P5_FULL, TRUSEQ_READ1, TRUSEQ_READ2
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import (DepositedReadLayout, DetailView, Disposition, Highlight, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, StepKind, Terminal)
from protocol_model import molecule, role

TITLE = "DRIPc-seq — strand-specific sequencing of R-loop RNA"
NOTES = "01_dripc_seq.html"
GINNO = "https://doi.org/10.1016/j.molcel.2012.01.017"
BIORAD = "https://www.bio-rad.com/webroot/web/pdf/lsr/literature/10020178.pdf"
SUPPLEMENT = "https://ars.els-cdn.com/content/image/1-s2.0-S1097276516301964-mmc1.pdf"
SUPP_SCOPE = "Published 2016 Supplemental Information, Fig. S1A and DRIP-seq procedure."
SOURCE = (
    '<a href="https://doi.org/10.1016/j.molcel.2016.05.032">Sanz et al. (2016)</a>, '
    'Experimental Procedures. '
    f'<a href="{GINNO}">Ginno et al. (2012)</a>, genome-wide R-loop profiling. '
    f'<a href="{SUPPLEMENT}">Published Supplemental Information</a>.'
)
SUMMARY = ("This view starts with RNA recovered from selected S9.6-captured hybrids "
           "after DNA digestion. Reverse transcription and dUTP second-strand synthesis "
           "prepare the cDNA. UDG acts on that second strand before first-strand library PCR.")
CAVEAT = ("INFERRED adapter and PCR contacts: the 2016 Methods name no adapter or primer stock. "
          "The indexed TruSeq single-index arm is observed in the archived reads, and the "
          "Illumina PCR Primer 1.0/2.0 sequences are those printed in the authors' 2019 protocol. "
          "UDG changes the uracil-containing strand; the 2016 Methods do not say whether that "
          "strand is physically removed before PCR.")
PCR_PRIMER_P5 = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGA"
PCR_PRIMER_P7 = "CAAGCAGAAGACGGCATACGAGAT"
INDEX = "ATCACG"
REPLICATE_2_INDEX = "GATCAG"
READ_SOURCE = "Original SRP059800 NT2 DRIPc-seq archive, SRR2075679 and SRR2075680."
END_SCOPE = f"{SUPP_SCOPE} {READ_SOURCE} TruSeq single-index family and the related 2019 comparator."
INDEXED_ARM = revcomp(TRUSEQ_READ2)[1:]
INSERT = Segment("Sonicated first-cDNA interval", "X" * 24, placeholder=True,
                 note="Schematic width; cDNA fragment lengths and sequences vary.")
SEQ_PRIMERS = (
    sp.custom("Read 1", "TruSeq-compatible Read 1 footprint", TRUSEQ_READ1,
              f"{SUPP_SCOPE} {READ_SOURCE}",
              "Candidate placement consistent with the indexed arm observed in read-through."),
)
ARCHIVE_READS = tuple(
    DepositedReadLayout(run, (("Read 1", 50),), f"https://www.ebi.ac.uk/ena/browser/api/xml/{run}")
    for run in ("SRR2075679", "SRR2075680")
)
SEQUENCING_INTRO = ("The two archived NT2 HiSeq 2000 replicates each contain a single 50-base application read. "
                    "The indexed arm includes ATCACG in replicate 1 and GATCAG in replicate 2. "
                    "The archive does not assign an independent acquisition mask or the ordered sequencing primer.")
FINAL_CAPTION = "Inferred P5/P7-ended DRIPc DNA for NT2 replicate 1"


def pcr_primer_p5():
    return Construct([Segment("P5 amplification primer reference", PCR_PRIMER_P5, inferred=True)])


def pcr_primer_p7():
    return Construct([Segment("P7 amplification primer reference", PCR_PRIMER_P7, inferred=True)])


def oligos():
    return (
        f"<b>Related 2019 P5 amplification primer</b> — 5′-{PCR_PRIMER_P5}-3′",
        f"<b>Related 2019 P7 amplification primer</b> — 5′-{PCR_PRIMER_P7}-3′",
    )


def y_adapter():
    sc = Scene()
    sc.strand("P5 side", (
        Segment("P5 and Read 1 fork", TRUSEQ_P5_FULL[:-13], inferred=True),
        Segment("Y stem", STEM_COMPLEMENT, inferred=True),
        Segment("Adapter dT", "T", inferred=True),
    ), label="Inferred full-length indexed Y adapter")
    sc.anneal("P7 side", (
        Segment("Complementary Y stem", STEM, inferred=True),
        Segment("Distal indexed fork", INDEXED_ARM[len(STEM):], inferred=True),
        Segment("Replicate 1 index", INDEX, "idx",
                feature=feature("dripc_i7", "sample_index", "fixed")),
        Segment("P7 complement", P7_RC, "p7", inferred=True),
    ), to="P5 side", pair=("Complementary Y stem", "Y stem"), mod5="P",
        unpaired=("Distal indexed fork", "Replicate 1 index", "P7 complement"))
    sc.overhang("P5 side", "Adapter dT", polarity="3-prime", owner="adapter")
    return sc


def ligated_cdna(adapter):
    sc = Scene()
    left, right = adapter.strands["P5 side"].segs, adapter.strands["P7 side"].segs
    for name, body in (("top", INSERT), ("bottom", complement_segments([INSERT])[0])):
        parts = (*left, body, Segment("Insert 3′ A", "A", inferred=True), *right)
        if name == "top":
            sc.strand(name, parts, label="Inferred adapter-bearing first cDNA")
        else:
            sc.anneal(name, parts, to="top", pair=(body.name, INSERT.name),
                      unpaired=("P5 and Read 1 fork", "Distal indexed fork",
                                "Replicate 1 index", "P7 complement"),
                      label="Adapter-bearing second DNA, marked by dUTP in the insert")
        sc.junction(name, "Adapter dT", body.name, "Candidate dT-to-insert seal")
        sc.junction(name, "Insert 3′ A", "Complementary Y stem", "Candidate A-to-adapter seal")
    return sc


def pcr_product(retained, p5, p7):
    template = Construct(retained.strands["first cDNA"].segs, name="Inferred intact first-strand library precursor")
    first = PrimerExtension(template, p7, len(p7), END_SCOPE)
    daughter = first.product("Copy after extending the P7 primer")
    second = PrimerExtension(daughter, p5, len(p5), END_SCOPE)
    sense = second.product()
    if Construct(complement_segments(list(sense))).top().upper() != daughter.top().upper():
        raise ValueError("Reciprocal DRIPc reference strands must be complementary")
    parts = (
        Segment("P5 prefix", TRUSEQ_P5_FULL[:-len(TRUSEQ_READ1)], "p5", inferred=True),
        Segment("Read 1 binding region", TRUSEQ_READ1, "r1", inferred=True),
        INSERT, Segment("Read-through dA", "A", inferred=True),
        Segment("TruSeq indexed arm", INDEXED_ARM, "r2", inferred=True),
        next(part for part in sense if part.feature),
        Segment("P7 complement", P7_RC, "p7", inferred=True),
    )
    final = Construct(parts, name="Inferred indexed NT2 DRIPc DNA")
    if final.top() != sense.top():
        raise ValueError("The drawn DRIPc library must match the calculated amplicon")
    return second, final


def rloop_state():
    scene = Scene()
    for name in ("DNA template in RNA:DNA hybrid", "hybrid RNA", "displaced DNA strand"):
        scene.strand(name, [role(name)], label=name + "; bases/extent unassigned")
    return scene


def rt_setup():
    scene = Scene()
    scene.strand("RNA template", [role("Recovered R-loop RNA")], label="RNA entering first-strand synthesis")
    scene.strand("oligo-dT", [
        role("Oligo(dT) sequence beyond the displayed window"),
        Segment("Representative oligo(dT) sequence interval", "T" * 6),
    ], label="Oligo(dT), stock length and landing open")
    scene.strand("random primer", [
        Segment("Random hexamer positions", "NNNNNN", placeholder=True),
    ], label="Random-hexamer primer class")
    return scene


def first_strand_state():
    scene = Scene()
    scene.strand("RNA template", [role("recovered R-loop RNA")], label="RNA template population")
    scene.strand("first cDNA", [role("first-strand cDNA")],
                 label="Reverse-transcribed DNA; incorporated primer identity and paired extent open")
    return scene


def marked_duplex(*, fragmented=False):
    interval = "internal interval of a sonicated cDNA fragment" if fragmented else "RNA-derived cDNA insert"
    interior = Segment(interval, "XXXX...XXXX", placeholder=True)
    label = ("Paired cDNA from the ~200 bp fragment class; cut sites and ends unassigned"
             if fragmented else "Paired first- and second-strand cDNA; insert length and bases unassigned")
    scene = Scene.duplex([interior], label=label)
    scene.note("top", "first-strand cDNA")
    scene.note("bottom", "second strand incorporates dUTP instead of dTTP; no base-level U positions assigned")
    return scene


def retained_precursor(marked):
    scene = Scene()
    scene.strand("first cDNA", marked.strands["top"].segs,
                 label="Intact first-strand cDNA in the inferred adapter-bearing precursor")
    return scene


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    sample = g.input("rloop_chromatin", "R-loop-containing cellular nucleic acid", MaterialKind.BIOLOGICAL,
                     state=rloop_state(), primary=True)
    extraction = g.input("extraction_condition", "Ginno 2012 DRIP extraction basis: proteinase K, organic extraction and precipitation", MaterialKind.CONDITION)
    extracted = g.product("extracted", "extracted R-loop material", MaterialKind.MOLECULAR, state=rloop_state())
    g.react("extract", "Prepare nucleic acid for DRIP", StepKind.EXTRACTION,
            ((sample, InputRole.TEMPLATE), (extraction, InputRole.CONDITION)), (extracted,))
    restriction = g.input("restriction_mix", "Ginno 2012 DRIP restriction-fragmentation basis; exact 2016 cocktail open", MaterialKind.CATALYST)
    fragments = g.product("fragments", "R-loop material for immunoprecipitation", MaterialKind.MOLECULAR, state=rloop_state())
    g.react("restriction_digest", "Prepare DRIP fragments under the referenced method", StepKind.DIGESTION,
            ((extracted, InputRole.TEMPLATE), (restriction, InputRole.CATALYST)), (fragments,))
    antibody = g.input("s96", "S9.6 hybrid antibody", MaterialKind.SELECTION)
    support = g.input("capture_support", "Protein A/G agarose beads", MaterialKind.SELECTION, source=SUPP_SCOPE)
    captured = g.product("captured", "captured RNA:DNA hybrids and displaced DNA", MaterialKind.MOLECULAR, state=rloop_state())
    unbound = g.product("unbound", "non-retained immunoprecipitation fraction", MaterialKind.WASTE)
    g.react("immunoprecipitate", "Capture hybrids by the referenced DRIP method", StepKind.AFFINITY_CAPTURE,
            ((fragments, InputRole.TEMPLATE), (antibody, InputRole.SELECTION), (support, InputRole.SELECTION)), (captured, unbound))
    g.discard(unbound, "non-retained material is separated in immunoprecipitation; detailed washes remain unassigned")
    wash = g.input("drip_wash", "Wash material for preparation of the Protein A/G bead fraction",
                   MaterialKind.SELECTION, source=SUPP_SCOPE)
    washed = g.product("washed_capture", "Washed S9.6 hybrid fraction", MaterialKind.MOLECULAR,
                        state=captured.state)
    washes = g.product("drip_washes", "Removed wash fractions", MaterialKind.WASTE)
    g.react("wash_capture", "Wash the bead-bound hybrids", StepKind.CLEANUP,
            ((captured, InputRole.TEMPLATE), (wash, InputRole.SELECTION)),
            (washed, washes), source=SUPP_SCOPE)
    g.discard(washes, "The published supplement describes washes before elution.")
    g.declare_reviewed_scope((wash.id, "wash_capture"), SUPP_SCOPE)
    elution = g.input("drip_eluent", "DRIP elution before DNase; exact 2016 conditions open",
                     MaterialKind.CONDITION)
    eluate = g.product("drip_eluate", "Eluted DRIP hybrid material", MaterialKind.MOLECULAR,
                       state=captured.state)
    spent = g.product("capture_residual", "Capture matrix after eluate recovery", MaterialKind.WASTE)
    g.react("elute", "Recover the DRIP eluate before removing DNA", StepKind.EXTRACTION,
            ((washed, InputRole.TEMPLATE), (elution, InputRole.CONDITION)), (eluate, spent))
    g.discard(spent, "The recovered eluate leaves capture support behind.")
    dnase = g.input("dnase", "2016: 4 U DNase I, 35 min at 37 °C", MaterialKind.CATALYST)
    rna = g.product("released_rna", "R-loop RNA after DNA digestion", MaterialKind.MOLECULAR,
                    state=molecule("released RNA", (role("R-loop RNA"),)))
    degraded = g.product("digested_dna", "DNA digestion products in the reaction", MaterialKind.MOLECULAR)
    g.react("digest_dna", "Digest the captured DNA component", StepKind.DIGESTION,
            ((eluate, InputRole.TEMPLATE), (dnase, InputRole.CATALYST)), (rna, degraded))
    precipitation = g.input("rna_recovery", "ethanol precipitation", MaterialKind.SELECTION)
    recovered = g.product("recovered_rna", "ethanol-recovered R-loop RNA", MaterialKind.MOLECULAR,
                          state=rna.state)
    separated = g.product("rna_recovery_waste", "Excluded precipitation liquid", MaterialKind.WASTE)
    g.react("recover_rna", "Recover the RNA by ethanol precipitation", StepKind.CLEANUP,
            ((rna, InputRole.TEMPLATE), (degraded, InputRole.TEMPLATE),
             (precipitation, InputRole.SELECTION)), (recovered, separated))
    g.discard(separated, "Physical recovery excludes this liquid; residual DNA carryover is unassigned.")
    supermix = g.input("iscript_supermix", "Bio-Rad iScript reverse-transcription supermix",
                       MaterialKind.MOLECULAR, source=BIORAD)
    primers = g.product("rt_primers", "Oligo(dT) and random hexamers carried in the setup",
                        MaterialKind.OLIGO, source=BIORAD)
    rt = g.product("reverse_transcriptase", "Reverse transcriptase carried in the same setup",
                   MaterialKind.CATALYST, source=BIORAD)
    setup = g.product("rt_setup", "Recovered RNA with the iScript RT-primer mixture",
                      MaterialKind.MOLECULAR, state=rt_setup())
    g.react("prepare_rt", "Add one iScript supermix to the recovered RNA", StepKind.GENERIC,
            ((recovered, InputRole.TEMPLATE), (supermix, InputRole.STRUCTURAL)),
            (setup, primers, rt), changes_molecule=False)
    first = g.product("first_cdna", "RNA and first-cDNA products", MaterialKind.MOLECULAR,
                      state=first_strand_state())
    g.react("reverse_transcription", "Reverse-transcribe with the primers and enzyme already in the mixture",
            StepKind.REVERSE_TRANSCRIPTION,
            ((setup, InputRole.TEMPLATE), (primers, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)), (first,))
    second_mix = g.input("second_strand_mix", "Second-strand synthesis enzymes (not named in the 2016 Methods)", MaterialKind.CATALYST)
    dutp = g.input("dutp", "dUTP replaces dTTP in second-strand synthesis", MaterialKind.MOLECULAR)
    duplex = g.product("marked_duplex", "first cDNA paired to dUTP-containing second DNA", MaterialKind.MOLECULAR, state=marked_duplex())
    other_rna = g.product("rt_rna_fate", "RNA-derived material after second-strand synthesis", MaterialKind.MOLECULAR)
    g.react("second_strand", "Synthesize the dUTP-marked second strand", StepKind.EXTENSION,
            ((first, InputRole.TEMPLATE), (second_mix, InputRole.CATALYST), (dutp, InputRole.STRUCTURAL)), (duplex, other_rna))
    g.mark_terminal(Terminal(other_rna.id, Disposition.UNRESOLVED,
        "The defining paragraph does not assign the detailed RNA-processing chemistry; 2019 enzyme choices are not transferred."))
    qc_condition = g.input("qc_sampling", "aliquot for R-loop-positive versus R-loop-negative locus qPCR; volume unassigned", MaterialKind.CONDITION)
    bulk = g.product("bulk_cdna", "cDNA retained for library construction", MaterialKind.MOLECULAR, state=duplex.state)
    qc = g.product("qc_cdna", "cDNA enrichment QC aliquot", MaterialKind.QC, state=duplex.state)
    g.react("sample_qc", "Reserve newly synthesized cDNA for enrichment QC", StepKind.SAMPLING,
            ((duplex, InputRole.TEMPLATE), (qc_condition, InputRole.CONDITION)), (bulk, qc), changes_molecule=False)
    assay = g.input("enrichment_qpcr", "Positive and negative locus qPCR assay reagents",
                    MaterialKind.CONDITION, source=SOURCE)
    measurement_source = "Sanz et al. 2016, Experimental Procedures, PMC4955522 line 137"
    enrichment = g.product("enrichment_measurement", "Measured comparison of control loci",
                           MaterialKind.CONDITION)
    assayed_cdna = g.product("assayed_qc_cdna", "Analytical cDNA reaction after locus comparison",
                             MaterialKind.QC)
    g.react("measure_enrichment", "Compare positive and negative loci by qPCR", StepKind.GENERIC,
            ((qc, InputRole.TEMPLATE), (assay, InputRole.CONDITION)),
            (enrichment, assayed_cdna), changes_molecule=False, source=measurement_source)
    g.mark_terminal(Terminal(assayed_cdna.id, Disposition.QC,
                             "Separate analytical reaction. The measurement informs library preparation."))
    g.declare_reviewed_scope((assay.id, "measure_enrichment"), measurement_source)
    sonication = g.input("sonication", "sonication to approximately 200 bp", MaterialKind.CONDITION)
    sheared = g.product("sheared_cdna", "sonicated marked cDNA", MaterialKind.MOLECULAR, state=marked_duplex(fragmented=True))
    g.react("fragment_cdna", "Sonicate cDNA before library construction", StepKind.FRAGMENTATION,
            ((bulk, InputRole.TEMPLATE), (sonication, InputRole.CONDITION),
             (enrichment, InputRole.CONDITION)), (sheared,), source=measurement_source,
            reason="The source verifies enrichment before proceeding. Its acceptance threshold is open.")
    end_prep = g.input("candidate_end_prep", "Reference end-repair and A-tailing activity",
                       MaterialKind.CATALYST, source=END_SCOPE, inferred=True)
    tailed = g.product("candidate_tailed", "Inferred dA-tailed sonicated cDNA", MaterialKind.MOLECULAR,
                      state=dA_tailed_scene(EndPreparedDuplex(Construct((INSERT,)), overhang_inferred=True)),
                      inferred=True)
    g.react("candidate_end_repair", "Prepare candidate ends for the Y adapters",
            StepKind.END_REPAIR, ((sheared, InputRole.TEMPLATE), (end_prep, InputRole.CATALYST)),
            (tailed,), source=END_SCOPE)
    adapters = g.input("candidate_adapters", "Inferred TruSeq single-index Y adapter, index ATCACG (read-observed)",
                       MaterialKind.ADAPTER, state=y_adapter(), source=END_SCOPE, inferred=True)
    ligase = g.input("candidate_ligase", "DNA ligase (not named in the 2016 Methods)", MaterialKind.CATALYST,
                      source=END_SCOPE, inferred=True)
    tagged = g.product("udg_input", "Inferred indexed cDNA with uracil-marked second strand",
                       MaterialKind.MOLECULAR, state=ligated_cdna(adapters.state), inferred=True)
    g.react("library_construction", "Ligate the candidate indexed Y adapters",
            StepKind.LIGATION, ((tailed, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
                                (ligase, InputRole.CATALYST)), (tagged,), source=END_SCOPE,
            geometry=AdapterLigationGeometry.known("cohesive", tailed.state, adapters.state,
                 statement="The published figure places Y adapters on both ends before UDG. "
                           "The reads support the indexed arm. The shown dA/dT geometry follows the compatible family."))
    g.annotate(Highlight("library_construction", "Size selection during library construction",
                         "The study reports size selection and a hybrid detection limit above 50 bases. "
                         "The chemistry, exact fragment window and placement within library construction remain open."))
    g.declare_reviewed_scope((end_prep.id, "candidate_end_repair", adapters.id, ligase.id), END_SCOPE)
    udg = g.input("udg", "UDG DNA glycosylase before PCR", MaterialKind.CATALYST)
    retained = g.product("retained_cdna", "retained first-strand library precursor", MaterialKind.MOLECULAR,
                         state=retained_precursor(tagged.state), inferred=True)
    affected_state = Scene()
    affected_state.strand(
        "UDG-affected second strand",
        tagged.state.strands["bottom"].segs,
        label="Affected DNA strand; abasic-site positions, strand cleavage and pairing unassigned",
    )
    affected_state.note("UDG-affected second strand",
                        "UDG excises uracil from the dUTP-marked strand; no break or clearance is assigned.")
    affected = g.product("affected_second_strand", "UDG-affected dUTP second strand and excised uracil",
                         MaterialKind.MOLECULAR, state=affected_state)
    g.react("udg_treatment", "INFERRED ends — retain first cDNA after UDG treatment", StepKind.CHEMICAL_CONVERSION,
            ((tagged, InputRole.TEMPLATE), (udg, InputRole.CATALYST)), (retained, affected))
    p5, p7 = pcr_primer_p5(), pcr_primer_p7()
    forward = g.input("pcr_forward", "Inferred Illumina PCR Primer 1.0 (P5)",
                      MaterialKind.OLIGO, state=p5, source=END_SCOPE, inferred=True)
    reverse = g.input("pcr_reverse", "Inferred Illumina PCR Primer 2.0 (P7)",
                      MaterialKind.OLIGO, state=p7, source=END_SCOPE, inferred=True)
    pol = g.input("pcr_polymerase", "Library PCR polymerase (not named in the 2016 Methods)", MaterialKind.CATALYST)
    second, final = pcr_product(retained.state, p5, p7)
    amplified = g.product("amplified_library", "Strand-specific 2016 DRIPc library preparation",
                          MaterialKind.MOLECULAR, state=final, inferred=True)
    g.react("library_pcr", "INFERRED ends — amplify the retained cDNA library strand", StepKind.PCR,
            ((retained, InputRole.TEMPLATE), (affected, InputRole.TEMPLATE),
             (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
             (pol, InputRole.CATALYST)), (amplified,),
            geometry=StrandPCRGeometry(retained.state,
                (PCRStrandContact("first cDNA", reverse.id, p7, len(p7)),),
                END_SCOPE, template_id=retained.id))
    g.annotate(DetailView("library_pcr", "Inferred P5 contact on the P7 extension product",
                          "The candidate P5 primer contacts the complementary strand after the P7 copy.", second))
    bioanalyzer = g.input("bioanalyzer_condition", "Agilent BioAnalyzer library quality check",
                          MaterialKind.CONDITION)
    qc_sample = g.product("bioanalyzer_qc", "Analytical sample from the amplified library", MaterialKind.QC)
    library = g.product("library", "Strand-specific 2016 DRIPc library after analytical allocation",
                        MaterialKind.LIBRARY, state=final, inferred=True)
    g.react("sample_final_library", "Allocate library material for the BioAnalyzer",
            StepKind.SAMPLING,
            ((amplified, InputRole.TEMPLATE), (bioanalyzer, InputRole.CONDITION)),
            (library, qc_sample), changes_molecule=False)
    measured = g.product("bioanalyzer_result", "Analytical profile of the amplified DRIPc library",
                         MaterialKind.QC)
    g.react("measure_library_profile", "Measure the library aliquot on the Agilent BioAnalyzer",
            StepKind.GENERIC, ((qc_sample, InputRole.TEMPLATE), (bioanalyzer, InputRole.CONDITION)),
            (measured,), changes_molecule=False, source=SOURCE)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, "Source library QC; aliquot size unassigned"))
    platform = g.input("hiseq_2000", "Illumina HiSeq 2000", MaterialKind.CONDITION, source=SOURCE)
    loaded = g.product("loaded_library", "DRIPc library presented for source acquisition",
                       MaterialKind.LIBRARY,state=library.state,inferred=library.inferred)
    g.react("load_library", "Present the production library for sequencing", StepKind.GENERIC,
            ((library,InputRole.TEMPLATE),(platform,InputRole.CONDITION)),(loaded,),
            changes_molecule=False,source=SOURCE)
    g.declare_reviewed_scope((platform.id,"load_library",loaded.id),SOURCE)
    g.sequence(loaded, SequencingPlan(library=final, primers=SEQ_PRIMERS, acquired_roles=("Read 1",),
                                     limitation=SEQUENCING_INTRO, deposited_reads=ARCHIVE_READS))
    g.annotate(Highlight("digest_dna", "Separate protocol versions",
        "The 2016 graph uses its source value: 4 U DNase I for 35 min. The later 2019 protocol states 6 U for 45 min; that later procedure and its exact P5/P7 primers are comparators, not a conflict or substitutes for the 2016 implementation."))
    g.declare_reviewed_scope(("rloop_chromatin", "extraction_condition", "extract", "restriction_mix", "restriction_digest",
        "s96", "capture_support", "immunoprecipitate", "drip_eluent", "elute", "dnase", "digest_dna", "rna_recovery", "recover_rna",
        "iscript_supermix", "rt_primers", "reverse_transcriptase", "prepare_rt", "rt_setup", "reverse_transcription", "second_strand_mix", "dutp", "second_strand",
        "qc_sampling", "sample_qc", "sonication", "fragment_cdna", "library_construction",
        "udg", "udg_treatment", "pcr_forward", "pcr_reverse", "pcr_polymerase", "library_pcr",
        "bioanalyzer_condition", "sample_final_library", "measure_library_profile", "library"), SOURCE)
    return g.require_publishable()


SPEC = SimpleNamespace(TITLE=TITLE, NOTES=NOTES, SOURCE=SOURCE, SUMMARY=SUMMARY, CAVEAT=CAVEAT,
    oligos=oligos, protocol_graph=protocol_graph)
