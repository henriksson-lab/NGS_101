"""Source-owned 2016 DRIPc-seq pathway; the 2019 procedure is a comparator."""
import seqprimers as sp
from types import SimpleNamespace
from chemdraw import Construct, Scene, Segment
from pcr import PCRGeometry
from protocol_graph import (DepositedReadLayout, Disposition, Highlight, InputRole, MaterialKind,
                            ProtocolGraph, SequencingPlan, StepKind, Terminal)
from protocol_model import molecule, role

TITLE = "DRIPc-seq — strand-specific sequencing of R-loop RNA"
NOTES = "01_dripc_seq.html"
GINNO = "https://doi.org/10.1016/j.molcel.2012.01.017"
BIORAD = "https://www.bio-rad.com/webroot/web/pdf/lsr/literature/10020178.pdf"
SOURCE = (
    '<a href="https://doi.org/10.1016/j.molcel.2016.05.032">Sanz et al. (2016)</a>, '
    'Experimental Procedures. '
    f'<a href="{GINNO}">Ginno et al. (2012)</a>, genome-wide R-loop profiling. '
    f'<a href="{BIORAD}">Bio-Rad iScript Supermix</a>, bulletin 10020178.'
)
SUMMARY = ("This view starts with RNA recovered from selected S9.6-captured hybrids "
           "after DNA digestion. Reverse transcription and dUTP second-strand synthesis "
           "prepare the cDNA. UDG acts on that second strand before first-strand library PCR.")
CAVEAT = (
    "The 2016 manuscript reports oligo(dT) and random hexamers in its first-strand "
    "reaction. The oligo(dT) drawing shows a representative local sequence window. "
    "Stock length, primer occupancy, 2016 library adapters and instrument cycle settings remain open. "
    "The 2019 PCR primers are comparison inventory. UDG affects the uracil-containing "
    "strand; its physical recovery remains unassigned."
)
PCR_PRIMER_P5 = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGA"
PCR_PRIMER_P7 = "CAAGCAGAAGACGGCATACGAGAT"
FINAL_LIBRARY = Construct([
    role("2016 library left end; unassigned", inferred=True),
    role("amplified first-strand cDNA from R-loop RNA"),
    role("2016 library right end; unassigned", inferred=True),
], name="2016 DRIPc-seq role-level sequencing library")
SEQ_PRIMERS = ()
READ_LENGTHS = None
ARCHIVE_READS = DepositedReadLayout('SRR2075679', (('Read 1', 50),),
                                    'https://www.ebi.ac.uk/ena/browser/api/xml/SRR2075679')
SEQUENCING_INTRO = ("The archived NT2 replicate 1 HiSeq 2000 run contains one 50-base application read. "
                    "Instrument cycles, index acquisition and primer direction relative to the original RNA "
                    "remain unassigned. The later 2019 SE100 protocol is a separate example.")
SEQUENCING_ENDING = SEQUENCING_INTRO
SEQUENCING_UNAVAILABLE = "Exact 2016 sequencing-primer sites and acquisition mask await the applicable originals."
READ_SPECS = (sp.read_spec("Read 1", None,
                          "Library derived from first-strand cDNA of RNA in the captured hybrids",
                          "include"),)
READ_SPECS_NOTE = SEQUENCING_INTRO
FINAL_CAPTION = "INFERRED — unknown-length 2016 library ends; strand selection retains first-strand cDNA."


def pcr_primer_p5():
    """Printed 2019 comparator, not a 2016 molecular input."""
    return Construct([Segment("2019 P5 primer", PCR_PRIMER_P5)])


def pcr_primer_p7():
    """Printed 2019 comparator, not a 2016 molecular input."""
    return Construct([Segment("2019 P7 primer", PCR_PRIMER_P7)])


def oligos():
    return (
        f"<b>2019 comparator PCR primer 1.0 P5</b> — 5′-{PCR_PRIMER_P5}-3′",
        f"<b>2019 comparator PCR primer 2.0 P7</b> — 5′-{PCR_PRIMER_P7}-3′",
    )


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
    retained = marked.strands["top"].segs
    scene.strand("first cDNA",
                 (role("2016 first-strand library end; unassigned", inferred=True),
                  *retained, role("opposite library end; unassigned", inferred=True)),
                 label="Retained first-strand cDNA entering PCR")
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
    support = g.input("capture_support", "DRIP capture support; detailed formulation unassigned", MaterialKind.SELECTION)
    captured = g.product("captured", "captured RNA:DNA hybrids and displaced DNA", MaterialKind.MOLECULAR, state=rloop_state())
    unbound = g.product("unbound", "non-retained immunoprecipitation fraction", MaterialKind.WASTE)
    g.react("immunoprecipitate", "Capture hybrids by the referenced DRIP method", StepKind.AFFINITY_CAPTURE,
            ((fragments, InputRole.TEMPLATE), (antibody, InputRole.SELECTION), (support, InputRole.SELECTION)), (captured, unbound))
    g.discard(unbound, "non-retained material is separated in immunoprecipitation; detailed washes remain unassigned")
    elution = g.input("drip_eluent", "DRIP elution before DNase; exact 2016 conditions open",
                     MaterialKind.CONDITION)
    eluate = g.product("drip_eluate", "Eluted DRIP hybrid material", MaterialKind.MOLECULAR,
                       state=captured.state)
    spent = g.product("capture_residual", "Capture matrix after eluate recovery", MaterialKind.WASTE)
    g.react("elute", "Recover the DRIP eluate before removing DNA", StepKind.EXTRACTION,
            ((captured, InputRole.TEMPLATE), (elution, InputRole.CONDITION)), (eluate, spent))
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
    second_mix = g.input("second_strand_mix", "2016 second-strand synthesis preparation; enzyme identities unassigned", MaterialKind.CATALYST)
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
    construction = g.input("construction_reagents", "2016 library-construction reagents; identities and ordering unassigned", MaterialKind.CONDITION)
    tagged = g.product("udg_input", "Library-processed cDNA with a retained uracil-marked strand",
                       MaterialKind.MOLECULAR, state=sheared.state, inferred=True)
    construction_source = "Sanz et al. 2016, Experimental Procedures, PMC4955522 line 137"
    g.react("library_construction", "INFERRED — unresolved 2016 library-end construction", StepKind.MAGIC,
            ((sheared, InputRole.TEMPLATE), (construction, InputRole.CONDITION)), (tagged,),
            source=construction_source,
            reason="The original places library construction after sonication and UDG before PCR. "
                   "The duplex view retains only the supported uracil-marked core into that step. "
                   "The associated NIHMS800865 supplementary procedures remain access-gated. "
                   "Methods reports size selection during library construction, but leaves its position "
                   "relative to UDG open. The matched NT2 DRIPc replicate GEO GSM1720613 gives only "
                   "a generic Illumina preparation. The 2019 authors’ ordered end-repair, dA-tailing "
                   "and ligation protocol describes its own preparation.")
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
    forward = g.input("pcr_forward", "2016 library forward primer; identity unassigned", MaterialKind.OLIGO)
    reverse = g.input("pcr_reverse", "2016 library opposite-end primer; identity unassigned", MaterialKind.OLIGO)
    pol = g.input("pcr_polymerase", "2016 library amplification preparation; identity unassigned", MaterialKind.CATALYST)
    amplified = g.product("amplified_library", "Strand-specific 2016 DRIPc library preparation",
                          MaterialKind.MOLECULAR, state=FINAL_LIBRARY, inferred=True)
    g.react("library_pcr", "INFERRED ends — amplify the retained cDNA library strand", StepKind.PCR,
            ((retained, InputRole.TEMPLATE), (affected, InputRole.TEMPLATE),
             (forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
             (pol, InputRole.CATALYST)), (amplified,),
            geometry=PCRGeometry.unavailable(
                retained.state, reason="The retained first cDNA is the intended PCR precursor. "
                "The UDG-affected second strand remains in the reaction inventory. The article "
                "does not assign its productive copying, the native primer contact on the first "
                "strand, or the reciprocal daughter site. The 2019 primer pair is comparative."))
    bioanalyzer = g.input("bioanalyzer_condition", "Agilent BioAnalyzer library quality check",
                          MaterialKind.CONDITION)
    qc_sample = g.product("bioanalyzer_qc", "Analytical sample from the amplified library", MaterialKind.QC)
    library = g.product("library", "Strand-specific 2016 DRIPc library after analytical allocation",
                        MaterialKind.LIBRARY, state=FINAL_LIBRARY, inferred=True)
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
    g.sequence(loaded, SequencingPlan(library=FINAL_LIBRARY, acquisition="unspecified",
                                     limitation=SEQUENCING_INTRO, deposited_reads=(ARCHIVE_READS,)))
    g.annotate(Highlight("digest_dna", "Separate protocol versions",
        "The 2016 graph uses its source value: 4 U DNase I for 35 min. The later 2019 protocol states 6 U for 45 min; that later procedure and its exact P5/P7 primers are comparators, not a conflict or substitutes for the 2016 implementation."))
    g.declare_reviewed_scope(("rloop_chromatin", "extraction_condition", "extract", "restriction_mix", "restriction_digest",
        "s96", "capture_support", "immunoprecipitate", "drip_eluent", "elute", "dnase", "digest_dna", "rna_recovery", "recover_rna",
        "iscript_supermix", "rt_primers", "reverse_transcriptase", "prepare_rt", "rt_setup", "reverse_transcription", "second_strand_mix", "dutp", "second_strand",
        "qc_sampling", "sample_qc", "sonication", "fragment_cdna", "construction_reagents", "library_construction",
        "udg", "udg_treatment", "pcr_forward", "pcr_reverse", "pcr_polymerase", "library_pcr",
        "bioanalyzer_condition", "sample_final_library", "measure_library_profile", "library"), SOURCE)
    return g.require_publishable()


SPEC = SimpleNamespace(TITLE=TITLE, NOTES=NOTES, SOURCE=SOURCE, SUMMARY=SUMMARY, CAVEAT=CAVEAT,
    FINAL_LIBRARY=FINAL_LIBRARY, SEQ_PRIMERS=SEQ_PRIMERS, READ_LENGTHS=READ_LENGTHS,
    FINAL_CAPTION=FINAL_CAPTION, SEQUENCING_INTRO=SEQUENCING_INTRO,
    SEQUENCING_ENDING=SEQUENCING_ENDING, SEQUENCING_UNAVAILABLE=SEQUENCING_UNAVAILABLE,
    READ_SPECS=READ_SPECS, READ_SPECS_NOTE=READ_SPECS_NOTE,
    oligos=oligos, protocol_graph=protocol_graph)
