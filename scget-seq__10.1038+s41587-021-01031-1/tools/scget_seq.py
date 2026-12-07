"""scGET-seq molecular model from Tedesco et al. Supplementary Table 10."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import nextera as nx
import seqprimers as sp
from batch_ngs import seg
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, oligo
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (DetailView, Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind)
from tagmentation import loaded_tn5_adapter

TITLE = "scGET-seq — open and heterochromatic DNA in the same cell"
NOTES = "01_scget-seq.html"
SOURCE = '<a href="https://doi.org/10.1038/s41587-021-01031-1">Tedesco et al., <i>Nature Biotechnology</i> (2022)</a>.'
KIT_GUIDE = ('https://assets.ctfassets.net/an68im79xiti/15MiuzzCSwVZV6mTIYdMqi/'
             'ea4532b1685cca6cf6c31b1055f98223/CG000168_ChromiumSingleCell_ATAC_ReagentKits_UserGuide_RevC.pdf')
SOURCE += f' <a href="{KIT_GUIDE}#page=49">10x Chromium ATAC v1 guide CG000168 Rev C</a>.'
SUMMARY = ("Ordinary Tn5 and HP1α–Tn5 transfer different inline adapter barcodes; "
           "Chromium ATAC subsequently adds a shared cell identity.")
CAVEAT = ("The representative Tn5ME-A.1 and TnHME-A.4 top oligos are exact. Their common "
          "mosaic-end reverse strand follows standard Tn5 loading. The defining article specifies "
          "Chromium ATAC v1, CG000168 Rev C, with sequential Tn5 then TnH replacing the kit's "
          "transposition enzyme. The kit guide supplies the gel-bead and sample-index oligos. "
          "The representative barcode and index windows stand for their kit families.")

CONNECTOR = "TCCGATCT"
TN5_BARCODE = "CGTACTAG"
TNH_BARCODE = "TAAGGCGA"
TN5MEA1 = nx.S5 + CONNECTOR + TN5_BARCODE + nx.ME
TNHMEA4 = nx.S5 + CONNECTOR + TNH_BARCODE + nx.ME
ME_REV = nx.ME_RC
SI_PRIMER_B = il.P5[:22]
INDEX_NT = 8


def modality_feature():
    return feature("scget_modality", "feature_barcode", "whitelist",
                   whitelist="Tedesco et al. Supplementary Table 10")


def adapter_parts(kind, barcode):
    return [seg("S5", nx.S5, "s5"), seg("adapter connector", CONNECTOR),
            seg(kind + " modality barcode", barcode, "cbc", feature=modality_feature()),
            seg(kind + " mosaic end", nx.ME, "me")]


def loaded(kind, barcode):
    return loaded_tn5_adapter(
        adapter_parts(kind, barcode), mosaic_end=kind + " mosaic end",
        label=kind + "ME-A top oligo", bottom_name="ME reverse",
        bottom_label="5′-phosphorylated ME reverse", bottom_sequence=ME_REV, mod5="p")


def tagged(kind, barcode, dna):
    return Construct([*adapter_parts(kind, barcode),
                      seg(dna, "X" * 38, placeholder=True)],
                     name=kind + "-tagged genomic fragment")


TN5_TAGGED = tagged("Tn5", TN5_BARCODE, "accessible genomic DNA")
TNH_TAGGED = tagged("TnH", TNH_BARCODE, "H3K9me3-associated genomic DNA")

GEL_BEAD = (
    seg("P5", il.P5, "p5"),
    seg("10x cell barcode", "B" * 16, "cbc", placeholder=True,
        feature=feature("cell_barcode", "cell_barcode", "whitelist",
                        whitelist="10x Chromium ATAC whitelist")),
    seg("partial Read 1N", nx.S5, "s5"),
)
SI_INDEX_PRIMER = (
    seg("P7", il.P7, "p7"),
    seg("i7 sample index", "N" * INDEX_NT, "cbc", placeholder=True,
        feature=feature("sample_index_i7", "sample_index", "unknown")),
    seg("partial Read 2N", nx.S7, "s7"),
)

PRE_PCR = Construct([
    *GEL_BEAD[:-1],
    *list(TNH_TAGGED),
    seg("opposite mosaic end reverse complement", nx.ME_RC, "me"),
    seg("S7 reverse complement", nx.S7_RC, "s7"),
], name="cell-barcoded scGET-seq first strand before sample-index PCR")

FINAL_LIBRARY = Construct([
    *PRE_PCR,
    seg("i7 sample index reverse complement", "N" * INDEX_NT, "cbc", placeholder=True,
        feature=SI_INDEX_PRIMER[1].feature),
    seg("P7 reverse complement", il.P7_RC, "p7"),
], name="representative TnH scGET-seq library")

SEQ_PRIMERS = (
    sp.custom("Read 1", "scGET-seq custom Read 1", nx.S5 + CONNECTOR,
              "Tedesco et al., Methods, scATAC-seq and scGET-seq"),
    sp.NEXTERA["I1"],
    sp.NEXTERA["R2"],
)
_problems = sp.verify(FINAL_LIBRARY, SEQ_PRIMERS,
                      required_roles=tuple(p.role for p in SEQ_PRIMERS))
if _problems:
    raise ValueError("scGET-seq final library: " + "; ".join(_problems))

FINAL_CAPTION = ("Representative TnHME-A.4 product. The inline barcode distinguishes "
                 "HP1α-targeted TnH from ordinary Tn5; the 10x barcode identifies the cell.")
SEQUENCING_INTRO = ("The study reports paired 50-base reads on NovaSeq 6000, with its custom "
                    "Read 1 primer added to the standard mix. The inline barcode assigns "
                    "chromatin modality and the 10x barcode assigns cell.")
SEQUENCING_LIMITATION = (
    "The defining Methods report the two 50-base mates and the custom Read 1 primer. "
    "The kit supplies a sample-index primer-binding reference. The original run’s "
    "index cycle counts and loaded cell-barcode primer remain unassigned."
)


def index_pcr_geometry():
    return PCRGeometry.exact(
        PRE_PCR, PCRPrimer("SI-PCR Primer B", SI_PRIMER_B, anneal_nt=len(SI_PRIMER_B)),
        PCRPrimer("i7 Sample Index N primer", "".join(part.top for part in SI_INDEX_PRIMER),
                  anneal_nt=len(nx.S7)),
        statement="CG000168 Rev C, Appendix step 4.1. The i7 primer lands on the incoming first strand's "
                  "Read 2N arm and introduces i7 and P7. SI-PCR Primer B lands on the newly copied P5 complement.")


def barcoded_first_strand():
    scene = Scene()
    scene.strand("first strand", list(PRE_PCR), label="representative cell-barcoded TnH first strand")
    return scene


def index_first_copy():
    return PrimerExtension(PRE_PCR, Construct(SI_INDEX_PRIMER, name="i7 Sample Index N primer"), len(nx.S7),
                           "The indexed reverse primer makes the initial opposite strand in the same SI-PCR mix.")


def copied_pair(second_strand):
    scene = barcoded_first_strand()
    scene.anneal("initial copy", list(second_strand), to="first strand",
                 pair=(SI_INDEX_PRIMER[-1].name, "S7 reverse complement"), label="first PCR copy, bearing i7 and P7")
    return scene


def oligos():
    yield oligo("Tn5ME-A.1", adapter_parts("Tn5", TN5_BARCODE))
    yield oligo("TnHME-A.4", adapter_parts("TnH", TNH_BARCODE))
    yield oligo("ME reverse", [Segment("ME reverse", ME_REV, "me")], mods="/5Phos/")
    yield oligo("10x v1 gel-bead primer PN-2000132", GEL_BEAD)
    yield oligo("SI-PCR Primer B PN-2000128", [seg("partial P5", SI_PRIMER_B, "p5")])
    yield oligo("i7 Sample Index N primer", SI_INDEX_PRIMER)


def workflow():
    start = Scene.duplex([seg("nuclear chromatin", "X" * 38, placeholder=True)],
                         label="permeabilized nuclear chromatin")
    w = Workflow(MolecularState("Permeabilized nuclei", tuple(start.rows())))
    w.react("Anneal Tn5ME-A.1 and TnHME-A.4 separately to ME reverse and load Tn5/TnH",
            [*loaded("Tn5", TN5_BARCODE).rows(), *loaded("TnH", TNH_BARCODE).rows()],
            name="two modality-coded transposomes")
    w.react("Tagment with Tn5, then add HP1α–Tn5 for H3K9me3-associated DNA",
            [*Scene.duplex(list(TN5_TAGGED), label="accessible-DNA product").rows(),
             *Scene.duplex(list(TNH_TAGGED), label="heterochromatin product").rows()],
            name="modality-coded genomic fragments")
    w.react("Linearly amplify and barcode both product classes in Chromium ATAC droplets",
            barcoded_first_strand().rows(),
            name="cell-barcoded linear products",
            note="The v1 guide specifies P5, the cell barcode and the S5 landing region on the gel-bead primer.")
    first_copy = index_first_copy()
    w.react("Anneal the indexed P7 primer", first_copy.rows(), name="i7 primer bound to first strand")
    w.react("Copy the first strand in the sample-index PCR", copied_pair(first_copy.product()).rows(),
            name="first opposite strand with the i7 index and P7")
    w.pcr("PCR-complete the Chromium ATAC library", index_pcr_geometry(),
          Scene.duplex(list(FINAL_LIBRARY), label="scGET-seq sequencing library").rows(),
          name="scGET-seq sequencing library")
    return w


def protocol_graph():
    source = "Defining source: https://doi.org/10.1038/s41587-021-01031-1"
    kit = "10x Chromium ATAC v1 CG000168 Rev C, Appendix steps 2.5 and 4.1: " + KIT_GUIDE
    graph = ProtocolGraph("scGET-seq", authority=source)
    nuclei = graph.input("nuclei", "permeabilized nuclear chromatin",
                         MaterialKind.BIOLOGICAL, primary=True)
    adapters = graph.input("modality_adapters", "Tn5ME-A.1 and TnHME-A.4 loaded adapters",
                           MaterialKind.ADAPTER)
    transposases = graph.input("transposases", "Tn5 and HP1α–Tn5 transposases",
                               MaterialKind.CATALYST)
    tagged_products = graph.product("modality_tagged_fragments",
                                    "accessible and H3K9me3 modality-coded fragments",
                                    MaterialKind.MOLECULAR)
    tagmentation_waste = graph.product("tagmentation_waste",
                                       "candidate non-library tagmentation products", MaterialKind.MOLECULAR)
    graph.react("dual_tagmentation",
                "Tagment with Tn5, then add HP1α–Tn5 for H3K9me3-associated DNA",
                StepKind.TAGMENTATION,
                ((nuclei, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
                 (transposases, InputRole.CATALYST)), (tagged_products, tagmentation_waste))
    graph.mark_terminal(Terminal(tagmentation_waste.id, Disposition.UNRESOLVED, "Candidate tagmentation product classes and their physical recovery are not resolved by the adapter table."))
    gel_bead = graph.input("gel_bead_oligo", "10x v1 gel-bead primer PN-2000132",
                           MaterialKind.ADAPTER, state=Construct(GEL_BEAD), source=kit)
    cell_barcoded = graph.product("cell_barcoded_products",
                                  "cell-barcoded linear scGET-seq products",
                                  MaterialKind.MOLECULAR, state=barcoded_first_strand(),
                                  chemical_state=PRE_PCR,
                                  source=kit)
    graph.react("droplet_barcoding",
                "Linearly amplify and barcode both product classes in Chromium ATAC droplets",
                StepKind.ADAPTER_ATTACHMENT,
                ((tagged_products, InputRole.TEMPLATE), (gel_bead, InputRole.STRUCTURAL)),
                (cell_barcoded,), source=kit)
    i5 = graph.input("si_p5_primer", "SI-PCR Primer B PN-2000128", MaterialKind.OLIGO,
                     state=Construct([seg("partial P5", SI_PRIMER_B, "p5")]), source=kit)
    i7 = graph.input("si_p7_primer", "Chromium ATAC i7 Sample Index N primer family",
                     MaterialKind.OLIGO, state=Construct(SI_INDEX_PRIMER), source=kit)
    polymerase = graph.input("pcr_polymerase", "SI-PCR polymerase", MaterialKind.CATALYST)
    first_copy = index_first_copy()
    second_strand = first_copy.product()
    copied = graph.product("index_first_copy", "first i7-extended strand paired with the original first strand",
                           MaterialKind.MOLECULAR, state=copied_pair(second_strand),
                           chemical_state=second_strand, source=kit)
    graph.react("index_copy", "Make the i7-primed first copy in the sample-index PCR", StepKind.EXTENSION,
                ((cell_barcoded, InputRole.TEMPLATE), (i7, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (copied,), geometry=first_copy, source=kit)
    library = graph.product("library", FINAL_LIBRARY.name, MaterialKind.LIBRARY,
                            state=FINAL_LIBRARY, source=kit)
    geometry = index_pcr_geometry()
    graph.react("library_pcr", "PCR-complete the Chromium ATAC library", StepKind.PCR,
                ((copied, InputRole.TEMPLATE), (i5, InputRole.STRUCTURAL),
                 (i7, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)), (library,),
                geometry=geometry, source=kit)
    graph.annotate(DetailView("library_pcr", "Sample-index PCR primer binding", geometry.statement,
                              state=geometry))
    graph.sequence(library, SequencingPlan(
        library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
        acquired_roles=("Read 1", "Read 2"),
        read_lengths={"Read 1": 50, "Read 2": 50},
        unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
        read_uses={"Read 1": "extract_then_include", "Read 2": "include"},
        limitation=SEQUENCING_LIMITATION))
    graph.declare_reviewed_scope((
        "nuclei", "modality_adapters", "transposases", "dual_tagmentation",
        "gel_bead_oligo", "droplet_barcoding", "si_p5_primer", "si_p7_primer", "index_copy",
        "pcr_polymerase", "library_pcr", "library"), source)
    return graph.require_publishable()
