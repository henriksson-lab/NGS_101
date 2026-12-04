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
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import role
import seqprimers as sp

TITLE = "Ribo-seq — original 2009 poly(A)-tail workflow"
NOTES = "01_ribo-seq.html"
SUPPLEMENT = 'https://genetics.bwh.harvard.edu/courses/Biophysics205_2017_archive/Papers/All_papers/Ingolia_2009_supp.pdf'
SOURCE = ('<a href="https://doi.org/10.1126/science.1168978">Ingolia et al. (2009)</a>, '
          f'Figure 1 and <a href="{SUPPLEMENT}">Supporting Online Material</a>, pp. 3–5; the authors’ later '
          '<a href="https://doi.org/10.1038/nprot.2012.086">2012 protocol</a>, '
          '“Linker ligation,” identifies what changed.')
SUMMARY = ("Nuclease digestion retains ribosome-protected RNA footprints. The original "
           "library route adds a poly(A) tail to each selected footprint before reverse "
           "transcription and DNA library preparation.")
RT_LEFT = "GATCGTCGGACTGTAGAACTCT"
PCR_REVERSE = "CAAGCAGAAGACGGCATA"
RT_RIGHT = PCR_REVERSE + "CGA"
PCR_FORWARD = "AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGACG"
READ_PRIMER = "CGACAGGTTCAGAGTTCTACAGATCCGACGATC"
FORWARD_BINDING = 19
CAVEAT = ("The supplement’s printed oNT1202 contains an extra A relative to the predicted "
          "2009 amplicon site (…TTCTACAGATCC… versus …TTCTACAGTCC…). "
          'The <a href="https://genetics.bwh.harvard.edu/courses/Biophysics205/Papers/All_papers/Ingolia_2009_supp.pdf#page=5">other mirrored copy</a> names oNTI202 and prints '
          "the sequence without the extra A. The model uses the archive's oNT1202 "
          "ordering and leaves the experimentally loaded primer unresolved. "
          "The homopolymer is shown as a local window.")
VERSION_NOTICE = ("<p><b>Source versions:</b> The 2009 Results say that the chosen library "
                  "strategy avoids RNA ligase. The authors’ 2012 Nature Protocols “Linker "
                  "ligation” section explicitly says their earlier method added a poly(A) "
                  "tail, then introduces a preadenylated 3′ linker and changed RT/PCR primers "
                  "for the optimized workflow. The linker and six-base index printed in 2012 "
                  "therefore do not describe the 2009 library on this page.</p>")
CAVEAT += VERSION_NOTICE
CDNA_INSERT = role("footprint cDNA")
RNA_SENSE_INSERT = role("RNA-sense footprint copy")
POLY_T = Segment("window into primer dT tract", "TTTTTT")
ANCHOR = Segment("primer VN anchor", "VN", placeholder=True)
RT_PARTS = (Segment("oNTI223 5′ arm", RT_LEFT), role("abasic dSpacer"),
            Segment("oNTI223 3′ arm", RT_RIGHT), POLY_T, ANCHOR)
LINEAR_CDNA = (*RT_PARTS, CDNA_INSERT)
REOPENED = (role("APE1 5′ abasic cleavage remnant"), *RT_PARTS[2:], CDNA_INSERT, RT_PARTS[0])
PCR_TEMPLATE = Construct(
    (Segment("oNTI223 5′ arm complement", revcomp(RT_LEFT)), RNA_SENSE_INSERT,
     Segment("anchor complement", revcomp(ANCHOR.top), placeholder=True),
     Segment("oligo(dT)-derived poly(A) window", revcomp(POLY_T.top)),
     Segment("oNTI223 3′ arm complement", revcomp(RT_RIGHT))),
    name="Relinearized cDNA presented in complementary orientation for PCR placement")
FORWARD_TARGET = revcomp(PCR_FORWARD[-FORWARD_BINDING:])
FORWARD_JUNCTION = revcomp(RT_LEFT[:RT_LEFT.index(FORWARD_TARGET)])
FINAL_LIBRARY = Construct(
    (Segment("oNT1201 and copied junction", PCR_FORWARD + FORWARD_JUNCTION),
     *PCR_TEMPLATE.segments[1:-1],
     Segment("opposite PCR arm", revcomp(RT_RIGHT))),
    name="2009 ribosome-footprint sequencing library")
FINAL_CAPTION = "Derived from the original RT and PCR primers; footprint sequence varies."
SEQ_PRIMERS = ()
READ_SPECS = (sp.read_spec("Read 1", 36, "RNA-sense footprint followed by the poly(A)-derived tract",
                           "include"),)
SEQUENCING_ENDING = ("The supplement describes 36-base analysis on the Illumina Genome Analyzer 2. "
                     "Reads start with the captured RNA fragment and continue into the poly(A) tract.")
SEQUENCING_UNAVAILABLE = (
    "Custom primer oNT1202, 5′-" + READ_PRIMER + "-3′, has a one-base discrepancy with "
    "the computed full site. The study’s exact physical primer landing is unresolved.")


def ss_state(name, parts, *, mod5=""):
    scene = Scene()
    scene.strand("strand", parts, label=name, mod5=mod5)
    return scene


def oligos():
    return (
        "oNTI223 RT primer: 5′-p" + RT_LEFT + "–Ø–" + RT_RIGHT + "–oligo(dT)–VN-3′; Ø = abasic dSpacer",
        "oNT1200 PCR primer: 5′-" + PCR_REVERSE + "-3′",
        "oNT1201 PCR primer: 5′-" + PCR_FORWARD + "-3′",
        "oNT1202 custom sequencing primer, as printed: 5′-" + READ_PRIMER + "-3′",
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
    cdna = graph.product("cdna", "first-strand cDNA associated with RNA", MaterialKind.MOLECULAR,
                         state=ss_state("first-strand cDNA", LINEAR_CDNA, mod5="p"))
    graph.react("rt", "Reverse-transcribe poly(A)-tailed footprints", StepKind.REVERSE_TRANSCRIPTION,
                ((tailed, InputRole.TEMPLATE), (rt_primer, InputRole.STRUCTURAL),
                 (rtase, InputRole.CATALYST)), (cdna,))
    alkali = graph.input("alkali", "NaOH RNA hydrolysis and neutralization", MaterialKind.CONDITION)
    purified = graph.product("purified_cdna", "gel-purified first-strand ssDNA", MaterialKind.MOLECULAR,
                             state=cdna.state)
    waste = graph.product("cdna_cleanup_waste", "Hydrolyzed RNA and gel-rejected material", MaterialKind.WASTE)
    graph.react("recover_cdna", "Hydrolyze RNA, then recover extended first-strand cDNA from a gel",
                StepKind.CLEANUP, ((cdna, InputRole.TEMPLATE), (alkali, InputRole.CONDITION)), (purified, waste))
    graph.discard(waste, "Non-retained material from RNA hydrolysis and cDNA gel purification")
    ligase = graph.input("circligase", "CircLigase", MaterialKind.CATALYST)
    closed = graph.product(
        "circle", "covalently closed ssDNA", MaterialKind.MOLECULAR,
        state=circularize_ssdna(Construct(LINEAR_CDNA), five_prime_phosphate=True))
    graph.react("circularize", "Join the first strand’s 3′ OH and 5′ phosphate",
                StepKind.CIRCULARIZATION,
                ((purified, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)), (closed,),
                geometry=CircularizationGeometry.known(
                    "single-strand intramolecular ligation",
                    statement="The source specifies a 5′-phosphorylated primer and CircLigase."))
    ape1 = graph.input("ape1", "APE1", MaterialKind.CATALYST)
    reopened = graph.product("reopened", "APE1-relinearized ssDNA", MaterialKind.MOLECULAR,
                             state=ss_state("ssDNA opened at the dSpacer", REOPENED))
    graph.react("relinearize", "Open the circle at the abasic spacer with APE1",
                StepKind.DIGESTION, ((closed, InputRole.TEMPLATE), (ape1, InputRole.CATALYST)), (reopened,))
    reopen_gel = graph.input("reopened_cdna_gel", "Denaturing 10% TBE-urea gel",
                             MaterialKind.SELECTION)
    selected_cdna = graph.product("selected_reopened_cdna", "Gel-purified relinearized ssDNA",
                                  MaterialKind.MOLECULAR, state=reopened.state)
    off_band = graph.product("reopened_cdna_off_band", "Material outside the excised linear band",
                              MaterialKind.WASTE)
    graph.react("select_reopened_cdna", "Excise and recover the relinearized cDNA band",
                StepKind.SELECTION,
                ((reopened, InputRole.TEMPLATE), (reopen_gel, InputRole.SELECTION)),
                (selected_cdna, off_band))
    graph.discard(off_band, "Outside the selected linear band, including slower-migrating circles.")
    forward = graph.input("forward_primer", "oNT1201 PCR primer", MaterialKind.OLIGO,
                          state=ss_state("oNT1201", (Segment("forward primer", PCR_FORWARD),)))
    reverse = graph.input("reverse_primer", "oNT1200 PCR primer", MaterialKind.OLIGO,
                          state=ss_state("oNT1200", (Segment("reverse primer", PCR_REVERSE),)))
    polymerase = graph.input("polymerase", "Phusion DNA polymerase", MaterialKind.CATALYST)
    library = graph.product("library", FINAL_LIBRARY.name, MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    graph.react("library_pcr", "Amplify relinearized cDNA and select the library band", StepKind.PCR,
                ((selected_cdna, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)), (library,),
                geometry=PCRGeometry.exact(
                    PCR_TEMPLATE, PCRPrimer("oNT1201", PCR_FORWARD, anneal_nt=FORWARD_BINDING),
                    PCRPrimer("oNT1200", PCR_REVERSE),
                    statement="Primer sites in the PCR duplex. The first cycle enters from the "
                              "physical APE1-relinearized ssDNA at the oNT1201 site."))
    graph.sequence(library, SequencingPlan(limitation=SEQUENCING_ENDING))
    graph.declare_reviewed_scope(("translated_mrna", "nuclease", "digest", "size_selection",
                                  "monosome_selection", "select_monosomes", "pnk", "dephosphorylate",
                                  "select", "tailing_enzyme", "adenylate", "polyadenylate",
                                  "rt_primer", "rtase", "rt", "alkali", "recover_cdna",
                                  "circligase", "circularize", "ape1", "relinearize",
                                  "reopened_cdna_gel", "select_reopened_cdna", "forward_primer",
                                  "reverse_primer", "polymerase", "library_pcr", "library"),
                                 SOURCE)
    return graph.require_publishable()
