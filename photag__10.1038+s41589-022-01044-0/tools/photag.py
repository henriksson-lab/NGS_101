"""Private reference for the deposited PhoTag transcript library."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp, workflow_from_protocol_graph, workflow_panel
from illumina import P5, TRUSEQ_READ1
from pcr import PCRGeometry
from protocol_graph import InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan, SourceItem, StepKind as S
from protocol_model import role

PAGE_FILE = "photag.html"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6244176"
GUIDE = "10x CG000331 Rev E, steps 1.5, 2.2, 5 and Oligonucleotide Sequences appendix"
READ1_PARTIAL = "CTACACGACGCTCTTCCGATCT"
TSO_COPY = "TTTCTTATATGGG"
RT_HANDLE = "AAGCAGTGGTATCAACGCAGAGTAC"
READ2_ARM = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"


def identifier_regions():
    return (
        Segment("Cell barcode", "N" * 16, placeholder=True,
                feature=feature("photag.cell_barcode", "cell_barcode", "unknown")),
        Segment("UMI", "N" * 10, placeholder=True,
                feature=feature("photag.umi", "umi", "random")),
    )


def protocol_graph():
    graph = ProtocolGraph("PhoTag — deposited transcript library reference",
                          authority=GEO + "; " + GUIDE)
    cells = graph.input("sample", "Prepared donor 1 isotype cell sample", K.BIOLOGICAL, primary=True)
    gel_bead = graph.input("gel_beads", "Barcoded 5′ v2 gel beads", K.OLIGO)
    partition = graph.product("gems", "Cell and gel bead partitions", K.MOLECULAR)
    other = graph.product("other_gems", "Other partitions, material outcome unassigned", K.MOLECULAR)
    graph.react("partition", "Partition the prepared cell sample with the barcoded gel beads",
                S.PARTITION, ((cells, R.TEMPLATE), (gel_bead, R.STRUCTURAL)), (partition, other))
    from protocol_graph import Disposition, Terminal
    graph.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED, "Other partition fates remain open."))
    poly_dt = graph.input("rt_primer", "Guide-reference poly(dT) RT primer", K.OLIGO,
                          state=Construct([Segment("RT handle", RT_HANDLE),
                                           Segment("Poly(dT)", "T" * 30),
                                           Segment("VN anchor", "VN", placeholder=True)]))
    enzyme = graph.input("rt_enzyme", "5′ v2 RT mix", K.CATALYST)
    amplified_segments = (
        Segment("Partial Read 1 handle", READ1_PARTIAL),
        *identifier_regions(),
        Segment("Template-switch-derived arm", TSO_COPY),
        role("Selected transcript-derived interval"),
        Segment("Opposite RT-primer handle", revcomp(RT_HANDLE)),
    )
    first = Scene()
    first.strand("cDNA", [
        *poly_dt.state.segments, *complement_segments(amplified_segments[:-1]),
    ],
                 label="Guide-reference first-strand cDNA, reverse orientation")
    cdna = graph.product("first_cdna", "Template-switched cDNA preparation", K.MOLECULAR,
                         state=first, inferred=True)
    graph.react("rt", "INFERRED — reverse transcribe and template-switch onto the gel-bead oligo",
                S.REVERSE_TRANSCRIPTION, ((partition, R.TEMPLATE), (gel_bead, R.STRUCTURAL),
                                          (poly_dt, R.STRUCTURAL), (enzyme, R.CATALYST)), (cdna,))
    silane = graph.input("silane", "Silane magnetic cleanup", K.SELECTION)
    eluate = graph.product("cdna_eluate", "Recovered DNA for cDNA amplification", K.MOLECULAR,
                           state=first, inferred=True)
    waste = graph.product("silane_waste", "Removed emulsion and cleanup fractions", K.WASTE)
    graph.react("recover_cdna", "Break the emulsion and recover cDNA with Silane",
                S.CLEANUP, ((cdna, R.TEMPLATE), (silane, R.SELECTION)), (eluate, waste))
    graph.discard(waste, "Source physical separation, with unresolved composition.")
    primer_specs = (("forward", READ1_PARTIAL), ("reverse", RT_HANDLE[:21]))
    primers = tuple(graph.input("cdna_" + key, "Guide cDNA " + key + " primer", K.OLIGO,
                                state=Construct([Segment(key, seq)]))
                    for key, seq in primer_specs)
    mix = graph.input("cdna_mix", "cDNA amplification mix", K.CATALYST)
    amplified = graph.product("amplified_cdna", "Amplified cDNA reference", K.MOLECULAR,
                              state=Construct(amplified_segments), inferred=True)
    graph.react("amplify", "Amplify full-length cDNA", S.PCR,
                ((eluate, R.TEMPLATE), (mix, R.CATALYST),
                 *((primer, R.STRUCTURAL) for primer in primers)), (amplified,),
                geometry=PCRGeometry.unavailable(first, reason="Actual native primer occupancy remains open."))
    finish = graph.input("gex_reagents", "Guide gene-expression library finishing reagents", K.MOLECULAR)
    library = graph.product("library", "Indexed transcript library reference", K.LIBRARY,
                            state=Construct([
                                Segment("P5", P5),
                                Segment("i5", "N" * 10, placeholder=True,
                                        feature=feature("photag.i5", "sample_index", "unknown")),
                                Segment("Read 1 site", TRUSEQ_READ1), *identifier_regions(),
                                Segment("Template-switch-derived arm", TSO_COPY),
                                role("Retained transcript fragment"),
                                Segment("Read 2-side adapter", READ2_ARM),
                                Segment("i7", "N" * 10, placeholder=True,
                                        feature=feature("photag.i7", "sample_index", "unknown")),
                                Segment("Opposite outer arm", "ATCTCGTATGCCGTCTTCTGCTTG"),
                            ]), inferred=True)
    graph.react("gex_finish", "INFERRED — fragment, ligate and index the transcript library",
                S.MAGIC, ((amplified, R.TEMPLATE), (finish, R.STRUCTURAL)), (library,),
                reason="The guide defines the reference end structure. Study-specific reaction "
                       "states, occupied primer contacts and index members remain open.")
    graph.sequence(library, SequencingPlan(
        acquired_roles=("Read 1", "Index 1", "Index 2", "Read 2"),
        limitation="GSM6244176 names NovaSeq 6000 and gives the RNA processing mask "
                   "26/10/10/90. Exact instrument settings and index members remain open."))
    graph.add_source_item(SourceItem(
        "defining_methods", "Original PhoTag library Methods and protein preparation",
        "Exact historical guide revision, protein oligos, study exceptions and the complete "
        "physical library route remain unverified."))
    return graph


def render_page():
    from page import head, info

    graph = protocol_graph()
    title = "PhoTag transcript library"
    return "\n".join((
        head(title), '<main class="wrap"><h1>' + title + '</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        info("Private 5′ v2 kit-family reference for the deposited transcript sample. "
             "The matched protein sample uses a distinct library preparation."),
        workflow_panel(workflow_from_protocol_graph(graph, "library")), "</main>",
    ))


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Recovered first-strand DNA enters cDNA amplification",
          graph.steps["amplify"].inputs[0].material, "cdna_eluate")
    features = [(part.feature.role, len(part)) for part in graph.materials["library"].state.segments
                if part.feature]
    check("Selected transcript library retains the cell barcode and UMI",
          features, [("sample_index", 10), ("cell_barcode", 16), ("umi", 10), ("sample_index", 10)])
    check("Transcript model remains private", graph.publishable, False)
    check.report()
