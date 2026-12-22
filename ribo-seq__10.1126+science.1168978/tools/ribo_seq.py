"""The poly(A)-tail library route of the defining Ingolia 2009 Ribo-seq paper.

The detailed Ingolia 2012 linker route is a later version, not evidence for
its oligo sequences or indexed read geometry in the 2009 experiment.
"""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from chemdraw import Construct, Scene, Segment, revcomp
from circular import CircularizationGeometry, circularize_ssdna
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import Disposition, Terminal, InputRole, MaterialKind, MolecularRelation, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import role
import seqprimers as sp

TITLE = "Ribo-seq — original 2009 poly(A)-tail workflow"
NOTES = "01_ribo-seq.html"
SUPPLEMENT = 'https://genetics.bwh.harvard.edu/courses/Biophysics205_2017_archive/Papers/All_papers/Ingolia_2009_supp.pdf'
ALTERNATE_SUPPLEMENT = 'https://genetics.bwh.harvard.edu/courses/Biophysics205/Papers/All_papers/Ingolia_2009_supp.pdf#page=5'
SOURCE = ('<a href="https://doi.org/10.1126/science.1168978">Ingolia et al. (2009)</a>, '
          f'Figure 1 and <a href="{SUPPLEMENT}">Supporting Online Material</a>, pp. 3–5; the authors’ later '
          '<a href="https://doi.org/10.1038/nprot.2012.086">2012 protocol</a>, '
          '“Linker ligation,” identifies what changed.')
SUMMARY = ("The Genome Analyzer 2 read starts in the ribosome-protected RNA footprint "
           "and continues into added poly(A). The supplement analyzes 36 bases per read. "
           "The original workflow adds the tail before reverse transcription.")
RT_LEFT = "GATCGTCGGACTGTAGAACTCT"
PCR_REVERSE = "CAAGCAGAAGACGGCATA"
RT_RIGHT = PCR_REVERSE + "CGA"
PCR_FORWARD = "AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGACG"
# Ingolia 2009 SOM p. 4 ("Sequencing"), as downloaded from both mirror URLs (byte-identical).
READ_PRIMER = "CGACAGGTTCAGAGTTCTACAGTCCGACGATC"
# Earlier browser review of the 2017 course-archive copy recorded this order with an extra A;
# no retrieved copy reproduces it, so it is kept only as a review-history note.
REVIEW_RECORDED_VARIANT = "CGACAGGTTCAGAGTTCTACAGATCCGACGATC"
READ1_PRIMER = sp.custom(
    "Read 1", "oNTI202 custom sequencing primer", READ_PRIMER, ALTERNATE_SUPPLEMENT,
    "Printed in the SOM Sequencing section; pairs across the oNTI201 site and reads into the footprint.",
)
ALTERNATE_READ_PRIMER = READ1_PRIMER
FORWARD_BINDING = 19
CAVEAT = (f'The <a href="{ALTERNATE_SUPPLEMENT}">Supporting Online Material</a> prints sequencing primer '
          "oNTI202, which matches the library site and reads into the footprint. An earlier "
          "browser review of the 2017 course-archive copy recorded the name oNT1202 and an extra A "
          "(…TTCTACAGATCC…); both mirror URLs now return byte-identical PDFs that print oNTI202, "
          "so that variant is not used. The homopolymer is shown as a local window.")
VERSION_NOTICE = ("<p><b>Source versions:</b> The 2009 Results say that the chosen library "
                  "strategy avoids RNA ligase. The authors’ 2012 Nature Protocols “Linker "
                  "ligation” section explicitly says their earlier method added a poly(A) "
                  "tail, then introduces a preadenylated 3′ linker and changed RT/PCR primers "
                  "for the optimized workflow. The linker and six-base index printed in 2012 "
                  "therefore do not describe the 2009 library on this page.</p>")
CAVEAT += VERSION_NOTICE
CDNA_INSERT = Segment("Footprint cDNA (variable length)", "XXX...XXX", placeholder=True)
POLY_T = Segment("window into primer dT tract", "TTTTTT")
ANCHOR = Segment("primer VN anchor", "VN", placeholder=True, bottom="BN")
RT_PARTS = (Segment("oNTI223 5′ arm", RT_LEFT), role("abasic dSpacer"),
            Segment("oNTI223 3′ arm", RT_RIGHT), POLY_T, ANCHOR)
def open_at_abasic_spacer(linear):
    parts = linear.segments
    (spacer,) = (i for i, part in enumerate(parts) if part.name == "abasic dSpacer")
    return Construct((*parts[spacer + 1:], *parts[:spacer]),
                     name="APE1-relinearized first-strand ssDNA")


REOPENED = open_at_abasic_spacer(Construct((*RT_PARTS, CDNA_INSERT)))
FORWARD = Construct((Segment("oNT1201", PCR_FORWARD),), name="oNT1201")
REVERSE = Construct((Segment("oNT1200", PCR_REVERSE),), name="oNT1200")
FIRST_COPY = PrimerExtension(
    REOPENED, FORWARD, FORWARD_BINDING,
    "oNT1201 binds the original RT primer's 5′ arm after circle opening.",
)
FINAL_LIBRARY = FIRST_COPY.product("2009 ribosome-footprint sequencing library")
SECOND_COPY = PrimerExtension(
    FINAL_LIBRARY, REVERSE, len(PCR_REVERSE),
    "oNT1200 binds the first PCR copy at the complement of the RT primer's other arm.",
)
COMPLEMENT = SECOND_COPY.product("Complement of the first PCR copy")
FINAL_CAPTION = "Derived from the original RT and PCR primers; footprint sequence varies."
SEQ_PRIMERS = (READ1_PRIMER,)
READ_SPECS = (sp.read_spec("Read 1", "unassigned", "RNA-sense footprint and poly(A) tract in the analyzed 36-base read",
                           "include"),)
SEQUENCING_ENDING = (
    "The supplement analyzes 36-base reads from the Illumina Genome Analyzer 2. The acquired cycle count "
    "is unassigned. The first 21 bases seed the alignment, which is extended through captured "
    "RNA sequence. Genomic A bases next to the added poly(A) tail can make the inferred fragment end ambiguous."
)
SEQUENCING_UNAVAILABLE = (
    "Custom primer oNTI202, 5′-" + READ_PRIMER + "-3′, pairs with the computed site "
    "across the oNTI201 primer region and reads into the footprint.")


def ss_state(name, parts, *, mod5=""):
    scene = Scene()
    scene.strand("strand", parts, label=name, mod5=mod5)
    return scene


def oligos():
    return (
        "oNTI223 RT primer: 5′-p" + RT_LEFT + "–Ø–" + RT_RIGHT + "–oligo(dT)–VN-3′; Ø = abasic dSpacer",
        "oNT1200 PCR primer: 5′-" + PCR_REVERSE + "-3′",
        "oNT1201 PCR primer: 5′-" + PCR_FORWARD + "-3′",
        "oNTI202 custom sequencing primer: 5′-" + READ_PRIMER + "-3′",
    )


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    mrna = graph.input("translated_mrna", "translated mRNA in ribosome complexes",
                       MaterialKind.BIOLOGICAL, primary=True)
    nuclease = graph.input("nuclease", "RNase I", MaterialKind.CATALYST)
    protected = graph.product("protected", "ribosome-protected fragments", MaterialKind.MOLECULAR)
    digested = graph.product("digested", "unprotected RNA digest", MaterialKind.MOLECULAR)
    graph.react("digest", "Digest RNA outside ribosomes", StepKind.DIGESTION,
                ((mrna, InputRole.TEMPLATE), (nuclease, InputRole.CATALYST)),
                (protected, digested))
    graph.mark_terminal(Terminal(digested.id, Disposition.UNRESOLVED, "Digestion transforms RNA; recovery of the resulting fragments is not separately represented."))
    monosome_selection = graph.input("monosome_selection", "sucrose gradient and short-RNA recovery",
                                      MaterialKind.SELECTION)
    monosome_rna = graph.product("monosome_rna", "short RNA recovered from monosome fractions",
                                 MaterialKind.MOLECULAR)
    other_fractions = graph.product("other_fractions", "non-retained fractions", MaterialKind.WASTE)
    graph.react("select_monosomes", "Recover short RNA from monosome fractions",
                StepKind.SELECTION, ((protected, InputRole.TEMPLATE),
                                     (monosome_selection, InputRole.SELECTION)),
                (monosome_rna, other_fractions))
    graph.discard(other_fractions, "outside the recovered short monosome RNA fraction")
    phosphatase = graph.input("pnk", "T4 polynucleotide kinase in ATP-free phosphatase conditions",
                               MaterialKind.CATALYST)
    dephosphorylated = graph.product("dephosphorylated", "dephosphorylated short RNA",
                                     MaterialKind.MOLECULAR)
    graph.react("dephosphorylate", "Dephosphorylate prior to RNA size selection",
                StepKind.DEPHOSPHORYLATION,
                ((monosome_rna, InputRole.TEMPLATE), (phosphatase, InputRole.CATALYST)),
                (dephosphorylated,))
    selection = graph.input("size_selection", "denaturing RNA size-selection gel",
                            MaterialKind.SELECTION)
    footprint = graph.product("footprint", "selected ribosome footprint RNA",
                              MaterialKind.MOLECULAR,
                              state=Construct((role("ribosome footprint RNA"),),
                                              name="selected footprint"))
    rejected = graph.product("rejected", "other RNA fragments", MaterialKind.WASTE)
    graph.react("select", "Excise the nominal 28-nt footprint region",
                StepKind.SELECTION,
                ((dephosphorylated, InputRole.TEMPLATE), (selection, InputRole.SELECTION)),
                (footprint, rejected))
    graph.discard(rejected, "outside the selected footprint region")
    tailing_enzyme = graph.input("tailing_enzyme", "Poly(A) polymerase",
                                 MaterialKind.CATALYST)
    adenylate = graph.input("adenylate", "adenosine nucleotide substrate",
                            MaterialKind.CONDITION)
    tailed = graph.product("tailed_footprint", "poly(A)-tailed footprint RNA",
                           MaterialKind.MOLECULAR,
                           state=Construct((role("ribosome footprint RNA"),
                                            Segment("window into RNA poly(A) tail", "AAAAAA")),
                                           name="poly(A)-tailed footprint"))
    graph.react("polyadenylate", "Add a 3-prime poly(A) tail to selected footprints",
                StepKind.TAILING,
                ((footprint, InputRole.TEMPLATE), (tailing_enzyme, InputRole.CATALYST),
                 (adenylate, InputRole.CONDITION)), (tailed,))
    rt_primer = graph.input("rt_primer", "5′-phosphorylated oNTI223",
                            MaterialKind.OLIGO, state=ss_state("oNTI223", RT_PARTS, mod5="p"))
    rtase = graph.input("rtase", "SuperScript III reverse transcriptase", MaterialKind.CATALYST)
    primer_strand = rt_primer.state.strands["strand"]
    first_view = ss_state("first-strand cDNA", (*primer_strand.segs, CDNA_INSERT),
                          mod5=primer_strand.mod5)
    first_view.strand("parent RNA", tailed.state.segments,
                      label="Tailed RNA retained until alkaline hydrolysis")
    cdna = graph.product("cdna", "first-strand cDNA associated with RNA", MaterialKind.MOLECULAR,
                         state=first_view)
    graph.react("rt", "Reverse-transcribe poly(A)-tailed footprints", StepKind.REVERSE_TRANSCRIPTION,
                ((tailed, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
                 (rtase, InputRole.CATALYST)), (cdna,))
    recovery_source = "Ingolia et al. 2009 published Supplementary Methods, cDNA Synthesis and Circularization"
    alkali = graph.input("alkali", "NaOH for RNA hydrolysis", MaterialKind.CONDITION, source=recovery_source)
    first_strand = cdna.state.strands["strand"]
    hydrolysed_view = ss_state("First-strand cDNA after RNA hydrolysis", first_strand.segs,
                               mod5=first_strand.mod5)
    hydrolysed_view.strand("RNA remnants", [role("RNA hydrolysis products")],
                           label="Hydrolysate remains with the first-strand cDNA before PAGE")
    hydrolysed = graph.product("hydrolysed_cdna", "First-strand cDNA and RNA hydrolysate",
                               MaterialKind.MOLECULAR, state=hydrolysed_view)
    graph.react("digest_rna", "Hydrolyze template RNA before gel selection", StepKind.CHEMICAL_CONVERSION,
                ((cdna, InputRole.TEMPLATE), (alkali, InputRole.CONDITION)), (hydrolysed,),
                source=recovery_source)
    acid = graph.input("neutralizer", "HCl for neutralization", MaterialKind.CONDITION,
                       source=recovery_source)
    neutralised = graph.product("neutralised_cdna", "Neutralized cDNA mixture for PAGE",
                                MaterialKind.MOLECULAR, state=hydrolysed.state)
    graph.react("neutralize_cdna", "Neutralize the hydrolysed preparation before PAGE",
                StepKind.QUENCHING, ((hydrolysed, InputRole.TEMPLATE), (acid, InputRole.CONDITION)),
                (neutralised,), source=recovery_source, changes_molecule=False)
    gel = graph.input("linear_cdna_gel", "Denaturing TBE-urea gel and DNA eluate recovery",
                      MaterialKind.SELECTION, source=recovery_source)
    selected_strand = neutralised.state.strands["strand"]
    purified = graph.product("purified_cdna", "Gel-purified first-strand ssDNA with closure-ready ends",
                             MaterialKind.MOLECULAR,
                             state=ss_state("Gel-recovered linear ssDNA", selected_strand.segs,
                                            mod5=selected_strand.mod5))
    waste = graph.product("cdna_cleanup_waste", "Gel-rejected material, including excluded hydrolysate",
                          MaterialKind.WASTE)
    graph.react("recover_cdna", "Excise and recover extended first-strand cDNA from the source gel",
                StepKind.CLEANUP, ((neutralised, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
                (purified, waste), source=recovery_source)
    graph.declare_reviewed_scope(("digest_rna", acid.id, "neutralize_cdna", gel.id), recovery_source)
    graph.discard(waste, "Non-retained material from RNA hydrolysis and cDNA gel purification")
    ligase = graph.input("circligase", "CircLigase", MaterialKind.CATALYST)
    closing_strand = next(iter(purified.state.strands.values()))
    closed = graph.product(
        "circle", "covalently closed ssDNA", MaterialKind.MOLECULAR,
        state=circularize_ssdna(Construct(closing_strand.segs),
                                five_prime_phosphate=closing_strand.mod5 == "p"))
    graph.react("circularize", "Join the first strand’s 3′ OH and 5′ phosphate",
                StepKind.CIRCULARIZATION,
                ((purified, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)), (closed,),
                geometry=CircularizationGeometry.known(
                    "single-strand intramolecular ligation",
                    statement="The source specifies a 5′-phosphorylated primer and CircLigase."))
    heat = graph.input("circle_heat", "Post-closure CircLigase heat inactivation",
                       MaterialKind.CONDITION, source=recovery_source)
    inactivated = graph.product("inactivated_circle", "Covalently closed DNA after heat inactivation",
                                 MaterialKind.MOLECULAR, state=closed.state)
    graph.react("inactivate_circligase", "Heat-inactivate CircLigase before relinearization",
                StepKind.THERMAL_TREATMENT, ((closed, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (inactivated,), source=recovery_source, changes_molecule=False)
    graph.declare_reviewed_scope((heat.id, "inactivate_circligase", inactivated.id), recovery_source)
    ape1 = graph.input("ape1", "APE1", MaterialKind.CATALYST)
    opened_backbone = open_at_abasic_spacer(inactivated.state.linear)
    reopened = graph.product("reopened", "APE1-relinearized ssDNA", MaterialKind.MOLECULAR,
                             state=ss_state("ssDNA opened at the dSpacer", opened_backbone.segments,
                                            mod5="APE1 cleavage end"),
                             chemical_state=opened_backbone)
    graph.react("relinearize", "Open the circle at the abasic spacer with APE1",
                StepKind.DIGESTION, ((inactivated, InputRole.TEMPLATE), (ape1, InputRole.CATALYST)), (reopened,))
    reopen_gel = graph.input("reopened_cdna_gel", "Denaturing 10% TBE-urea gel",
                             MaterialKind.SELECTION)
    excised = graph.product("excised_reopened_cdna", "Relinearized ssDNA in the excised gel band",
                            MaterialKind.MOLECULAR, state=reopened.state,
                            chemical_state=reopened.chemical_state)
    selected_cdna = graph.product("selected_reopened_cdna", "Gel-purified relinearized ssDNA",
                                  MaterialKind.MOLECULAR, state=reopened.state, chemical_state=reopened.chemical_state)
    off_band = graph.product("reopened_cdna_off_band", "Material outside the excised linear band",
                              MaterialKind.WASTE)
    graph.react("select_reopened_cdna", "Excise the relinearized cDNA band from the gel",
                StepKind.SELECTION,
                ((reopened, InputRole.TEMPLATE), (reopen_gel, InputRole.SELECTION)),
                (excised, off_band), changes_molecule=False)
    gel_recovery_source = "Ingolia et al. 2009 published Supplementary Methods, Relinearization"
    gel_recovery = graph.input("reopened_cdna_recovery", "Source DNA gel elution and recovery",
                               MaterialKind.CONDITION, source=gel_recovery_source)
    spent_gel = graph.product("reopened_cdna_spent_gel", "Residual gel material", MaterialKind.WASTE)
    graph.react("recover_reopened_cdna", "Recover the relinearized DNA from the excised band",
                StepKind.CLEANUP,
                ((excised, InputRole.TEMPLATE), (gel_recovery, InputRole.CONDITION)),
                (selected_cdna, spent_gel), changes_molecule=False, source=gel_recovery_source)
    graph.discard(spent_gel, "The recovered DNA continues in the eluate.")
    graph.declare_reviewed_scope(("reopened_cdna_recovery", "recover_reopened_cdna"), gel_recovery_source)
    graph.discard(off_band, "Outside the selected linear band, including slower-migrating circles.")
    forward = graph.input("forward_primer", "oNT1201 PCR primer", MaterialKind.OLIGO,
                          state=FORWARD)
    reverse = graph.input("reverse_primer", "oNT1200 PCR primer", MaterialKind.OLIGO,
                          state=REVERSE)
    polymerase = graph.input("polymerase", "Phusion DNA polymerase", MaterialKind.CATALYST)
    native_first_copy = PrimerExtension(selected_cdna.chemical_state, forward.state,
                                        FORWARD_BINDING, FIRST_COPY.statement)
    first_product = native_first_copy.product(FINAL_LIBRARY.name)
    first = graph.product("first_pcr_strand", "INFERRED — oNT1201-initiated PCR strand",
                          MaterialKind.MOLECULAR,state=ss_state("First PCR strand",first_product.segments),
                          chemical_state=first_product,inferred=True)
    graph.react("first_pcr_copy", "INFERRED — oNT1201 copies the reopened single strand",
                StepKind.EXTENSION, ((selected_cdna, InputRole.TEMPLATE),(forward, InputRole.STRUCTURAL),
                                     (polymerase, InputRole.CATALYST)),(first,),geometry=native_first_copy)
    native_second_copy = PrimerExtension(first.chemical_state, reverse.state,
                                         len(PCR_REVERSE), SECOND_COPY.statement)
    opposite_product = native_second_copy.product(COMPLEMENT.name)
    duplex = Scene()
    duplex.strand("oNT1201 daughter", first_product.segments)
    duplex.anneal("oNT1200 daughter", opposite_product.segments, to="oNT1201 daughter",
                  pair=(opposite_product.segments[0].name, first_product.segments[-1].name),
                  shift=len(RT_RIGHT)-len(PCR_REVERSE))
    founder = graph.product("pcr_founder","INFERRED — pair of founding PCR strands",MaterialKind.MOLECULAR,
                            state=duplex,chemical_state=opposite_product,inferred=True)
    graph.react("second_pcr_copy","INFERRED — oNT1200 copies the first PCR strand",
                StepKind.EXTENSION,((first,InputRole.TEMPLATE),(reverse,InputRole.STRUCTURAL),
                                    (polymerase,InputRole.CATALYST)),(founder,),geometry=native_second_copy)
    amplified = graph.product("library_amplified", "Representative amplified footprint DNA",
                              MaterialKind.MOLECULAR,state=first_product,chemical_state=opposite_product,inferred=True)
    graph.react("library_pcr", "Amplify the founder within the same source PCR program",
                StepKind.PCR, ((founder, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)), (amplified,),
                geometry=PCRGeometry.exact(
                    founder.chemical_state, PCRPrimer("oNT1200", PCR_REVERSE, anneal_nt=len(PCR_REVERSE)),
                    PCRPrimer("oNT1201", PCR_FORWARD, anneal_nt=FORWARD_BINDING),
                    statement="The source compares reactions with 8–14 cycles and selects a "
                              "reaction for recovery of the 115 bp product."),
                relations=(MolecularRelation.PCR_PRODUCT,))
    selection = graph.input("library_gel","Native 8% TBE gel and recovery of the 115 bp band",
                            MaterialKind.SELECTION)
    library = graph.product("library", FINAL_LIBRARY.name, MaterialKind.LIBRARY,state=amplified.state)
    excluded = graph.product("library_off_band","Regions outside the selected library band",MaterialKind.WASTE)
    graph.react("select_library","Recover library DNA from the selected PCR reaction and band",
                StepKind.SELECTION,((amplified,InputRole.TEMPLATE),(selection,InputRole.SELECTION)),
                (library,excluded))
    graph.discard(excluded,"Source electrophoresis and band excision physically separate these regions.")
    qc_condition = graph.input("library_quantification","BioAnalyzer DNA 1000 quantification assay",
                               MaterialKind.CONDITION)
    qc = graph.product("library_qc","Separate analytical DNA contribution",MaterialKind.QC,state=library.state)
    loading = graph.product("sequencing_library","Selected footprint DNA retained for Genome Analyzer 2",
                            MaterialKind.LIBRARY,state=library.state)
    graph.react("sample_for_quantification","Allocate an analytical sample and retain the sequencing library",
                StepKind.SAMPLING,((library,InputRole.TEMPLATE),(qc_condition,InputRole.CONDITION)),
                (loading,qc),changes_molecule=False)
    graph.mark_terminal(Terminal(qc.id,Disposition.QC,"Source BioAnalyzer assay. Aliquot volume unassigned."))
    acquisition_source = "Ingolia et al. 2009 Supporting Online Material, Sequencing, p. 4"
    ga2_input = graph.input("ga2_loading", "Genome Analyzer 2 library contribution at 3–5 pM",
                           MaterialKind.CONDITION, source=acquisition_source)
    loaded = graph.product("loaded_library", "Footprint library loaded for cluster generation",
                           MaterialKind.LIBRARY, state=loading.state)
    graph.react("submit_ga2", "Submit the retained library for Genome Analyzer 2 cluster generation",
                StepKind.GENERIC, ((loading, InputRole.TEMPLATE), (ga2_input, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=acquisition_source)
    sequencing_primer = graph.input(
        "ga2_read_primer", "oNTI202 custom Read 1 sequencing primer",
        MaterialKind.OLIGO, source=acquisition_source,
        state=Construct((Segment("oNTI202", READ_PRIMER),), name="oNTI202"))
    configured = graph.product(
        "ga2_configured_library", "Footprint library with custom sequencing priming configured",
        MaterialKind.LIBRARY, state=loaded.state)
    graph.react("configure_ga2_primer", "Supply the study's custom sequencing primer",
                StepKind.GENERIC, ((loaded, InputRole.TEMPLATE),
                                   (sequencing_primer, InputRole.STRUCTURAL)),
                (configured,), changes_molecule=False, source=acquisition_source)
    graph.sequence(configured, SequencingPlan(library=configured.state, primers=SEQ_PRIMERS, acquired_roles=("Read 1",),
                                              read_uses={"Read 1": "include"},
                                              limitation=SEQUENCING_ENDING))
    graph.declare_reviewed_scope(("translated_mrna", "nuclease", "digest", "size_selection",
                                  "monosome_selection", "select_monosomes", "pnk", "dephosphorylate",
                                  "select", "tailing_enzyme", "adenylate", "polyadenylate",
                                  "rt_primer", "rtase", "rt", "alkali", "recover_cdna",
                                  "circligase", "circularize", "ape1", "relinearize",
                                  "reopened_cdna_gel", "select_reopened_cdna", "forward_primer",
                                  "reverse_primer", "polymerase", "first_pcr_copy", "second_pcr_copy",
                                  "library_pcr", "library_gel", "select_library", "library",
                                  "library_quantification", "sample_for_quantification", "sequencing_library",
                                  "ga2_loading", "submit_ga2", "loaded_library", "ga2_read_primer",
                                  "configure_ga2_primer", "ga2_configured_library"),
                                 SOURCE)
    return graph.require_publishable()
