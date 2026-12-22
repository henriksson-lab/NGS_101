"""PhoTag single-cell multiomics: photolabelling, streptavidin-oligo staining, 10x 5' v2 with Feature Barcode.

The defining Methods (Oslund et al. 2022, Nature Chemical Biology) label cells with biotin
tyramide, enrich CD3 T cells, stain with 204 TotalSeq-C antibodies plus TotalSeq-C streptavidin PE
(BioLegend 405261) and run the 10x Chromium 5' assay. Amplified cDNA is size-separated into a gene
expression library and a cell surface protein feature library. The 10x chemistry comes from
CG000330 Rev A (Chromium Next GEM Single Cell 5' v2 Dual Index with Feature Barcode technology).
"""
from dataclasses import replace
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import nextera as nx
import seqprimers as sp
from chemdraw import (Construct, Scene, Segment, complement_segments, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (AnnotationSlot, DepositedReadLayout, Disposition, InputRole as R,
                            MaterialKind as K, ProtocolGraph, SequencingPlan, SourceClaim,
                            SourceCoverage, SourceDiscrepancy, SourceItem, StepKind as S, Terminal)
from protocol_model import molecule, role

PAGE_FILE = "photag.html"
TITLE = "PhoTag single-cell protein and transcript libraries"
NOTES = "01_chem.html"
ARTICLE = "https://doi.org/10.1038/s41589-022-01044-0"
GEO_RNA = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6244176"
GEO_PROTEIN = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6244191"
GUIDE = "10x CG000330 Rev A (5' v2 Dual Index with Feature Barcode, Cell Surface Protein)"
GUIDE_LOC = GUIDE + ", Appendix, Oligonucleotide Sequences"
FLEX_DOC = "10x CG000529 Rev C, p. 4 (TotalSeq-C antibody-oligonucleotide structure)"
METHODS = ("Published Methods, Nature Chemical Biology 18:850-858: PhoTag on Raji PD-L1-PBMC "
           "cocultures; Single-cell multiomics sequencing")

READ1_PARTIAL = "CTACACGACGCTCTTCCGATCT"
TSO_SPACER = "TTTCTTATAT"
RT_HANDLE = "AAGCAGTGGTATCAACGCAGAGTAC"
CDNA_REVERSE = "AAGCAGTGGTATCAACGCAGAG"
FEATURE_REVERSE = "CTCGTGGGCTCGGAGATGTG"
R2N_OLIGO = "CGGAGATGTGTATAAGAGACAG"      # Nextera partial Read 2 (TotalSeq-C 5' arm)
CAPTURE = "CCCATATAAGAAA"                 # capture sequence at the TotalSeq-C 3' end
R2N_COPY = revcomp(R2N_OLIGO)             # CTGTCTCTTATACACATCTCCG
ADAPTOR_LONG = il.INDEX1_PRIMER
ADAPTOR_SHORT = il.STEM_COMPLEMENT + "T"

CELL_BARCODE = feature("photag.cell_barcode", "cell_barcode", "whitelist",
                       whitelist="10x-5prime-v2-gel-bead")
UMI = feature("photag.umi", "umi", "random")
FEATURE_BARCODE = feature("photag.feature_barcode", "feature_barcode", "unknown")
I5 = feature("photag.i5", "sample_index", "unknown")
I7 = feature("photag.i7", "sample_index", "unknown")

TRANSCRIPT_ARCHIVE = DepositedReadLayout(
    "SRR19660914", tuple(zip(("Stored field 1", "Stored field 2", "Stored field 3", "Stored field 4"),
                            (10, 10, 26, 90))), "https://www.ncbi.nlm.nih.gov/sra/SRR19660914")
PROTEIN_ARCHIVE = DepositedReadLayout(
    "SRR19660884", tuple(zip(("Stored field 1", "Stored field 2", "Stored field 3", "Stored field 4"),
                            (10, 10, 26, 25))), "https://www.ncbi.nlm.nih.gov/sra/SRR19660884")

GEX_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["I2"], sp.TRUSEQ["R2"])
PROTEIN_PRIMERS = (sp.TRUSEQ["R1"], sp.NEXTERA["I1"], sp.TRUSEQ["I2"], sp.NEXTERA["R2"])
READ_LENGTHS = {"Read 1": 26, "Index 1 (i7)": 10, "Index 2 (i5)": 10, "Read 2": 90}
READ_USES = {"Read 1": "extract", "Index 1 (i7)": "demultiplex", "Index 2 (i5)": "demultiplex",
             "Read 2": "include"}


def seg(name, top, tag=None, **kw):
    return Segment(name, top, tag, **kw)


def inf(name, top, tag=None, **kw):
    return Segment(name, top, tag, inferred=True, **kw)


def bead_oligo():
    """Gel bead primer, 5' to 3' (CG000330 Rev A p. 78); the final G of the TSO is a ribo-G."""
    return [seg("Partial Read 1", READ1_PARTIAL, "r1"),
            seg("cell barcode", "B" * 16, "cbc", placeholder=True, feature=CELL_BARCODE),
            seg("UMI", "U" * 10, "umi", placeholder=True, feature=UMI),
            seg("switch spacer", TSO_SPACER, "tso"), seg("rGrGrG", "GGG", "tso")]


def feature_oligo():
    """TotalSeq-C oligo, 5' to 3' (CG000529 Rev C p. 4): Nextera partial Read 2, N10, 15-nt barcode, N9, capture."""
    return [seg("Nextera partial Read 2", R2N_OLIGO, "r2"),
            seg("barcode flank N10", "N" * 10, placeholder=True),
            seg("streptavidin barcode", "F" * 15, "cbc", placeholder=True, feature=FEATURE_BARCODE),
            seg("barcode flank N9", "N" * 9, placeholder=True),
            seg("capture sequence", CAPTURE, "tso")]


def copied(part):
    """First-strand copy of one bead-oligo part; placeholders are never complemented."""
    if part.name == "rGrGrG":
        return seg("CCC", "CCC", "tso")
    return replace(part, name=part.name + " reverse complement",
                   top=part.top if part.placeholder else revcomp(part.top))


def rt_primer():
    return [seg("RT handle", RT_HANDLE, "tso"), seg("poly(dT)", "T" * 30),
            seg("V anchor", "V", placeholder=True), seg("N anchor", "N", placeholder=True)]


def dna_bead_end():
    return [replace(part, name="GGG") if part.name == "rGrGrG" else part for part in bead_oligo()]


def feature_top(end=R2N_COPY):
    """Feature-barcode DNA top strand: bead end, copied capture sequence region, Nextera Read 2N end."""
    return [*dna_bead_end(),
            seg("barcode flank N9 copy", "N" * 9, placeholder=True),
            seg("streptavidin barcode copy", "F" * 15, "cbc", placeholder=True, feature=FEATURE_BARCODE),
            seg("barcode flank N10 copy", "N" * 10, placeholder=True),
            seg("Read 2N end", end, "r2")]


def cdna_top():
    return [*dna_bead_end(), seg("5-prime cDNA insert", "X" * 40, placeholder=True),
            *[replace(p, name=p.name + " (3-prime end)",
                      top=p.top if p.placeholder else revcomp(p.top))
              for p in reversed(rt_primer())]]


def add_duplex(sc, key, top, label):
    sc.strand(key + " top", top, label=label)
    bottom = complement_segments(top)
    sc.anneal(key + " bottom", bottom, to=key + " top", pair=(bottom[-1].name, top[0].name),
              label=label)


def first_strand_view():
    first = [*rt_primer(), seg("antisense cDNA", "X" * 40, placeholder=True),
             *[copied(p) for p in reversed(bead_oligo())]]
    return first


def pooled_rt_scene():
    """GEM-RT products. Poly(dT) first strand and the TotalSeq-C oligo extended on the bead primer."""
    sc = Scene()
    sc.strand("cDNA first strand", first_strand_view(),
              label="Template-switched first-strand cDNA (mRNA route)")
    add_duplex(sc, "feature", feature_top(), "Feature-barcode DNA (streptavidin and antibody oligos)")
    return sc


def pooled_amplified_scene():
    sc = Scene()
    add_duplex(sc, "cdna", cdna_top(), "Amplified cDNA (mRNA route)")
    add_duplex(sc, "feature", feature_top(R2N_COPY + "AGCCCACGAG"),
               "Amplified feature-barcode DNA (streptavidin and antibody oligos)")
    return sc


def gex_cdna_scene(label="Amplified cDNA pellet (mRNA route)"):
    sc = Scene()
    add_duplex(sc, "cdna", cdna_top(), label)
    return sc


def feature_scene(label="Amplified feature-barcode DNA from the supernatant"):
    sc = Scene()
    add_duplex(sc, "feature", feature_top(R2N_COPY + "AGCCCACGAG"), label)
    return sc


def i5_primer():
    return Construct([seg("P5", il.P5, "p5"),
                      seg("TT/TN i5", "N" * 10, "cbc", placeholder=True, feature=I5),
                      seg("Partial Read 1", "ACACTCTTTCCCTACACGACGCTC", "r1")], name="i5 primer")


def i7_primer(family):
    arm = {"TT": "GTGACTGGAGTTCAGACGTGT", "TN": "GTCTCGTGGGCTCGG"}[family]
    return Construct([seg("P7", il.P7, "p7"),
                      seg(family + " i7", "N" * 10, "cbc", placeholder=True, feature=I7),
                      seg("Partial Read 2" + ("N" if family == "TN" else ""), arm, "r2")],
                     name="i7 primer")


def gex_library():
    return Construct([
        seg("P5", il.P5, "p5"), seg("i5", "J" * 10, "cbc", placeholder=True, feature=I5),
        seg("Read 1 arm", il.TRUSEQ_READ1, "r1"),
        seg("cell barcode", "B" * 16, "cbc", placeholder=True, feature=CELL_BARCODE),
        seg("UMI", "U" * 10, "umi", placeholder=True, feature=UMI),
        seg("switch spacer", TSO_SPACER, "tso"), seg("GGG", "GGG", "tso"),
        seg("5-prime cDNA insert", "X" * 38, placeholder=True), seg("dA junction", "A"),
        seg("Index 1 / Read 2 arm", il.INDEX1_PRIMER, "r2"),
        seg("i7 reverse complement", "I" * 10, "cbc", placeholder=True, feature=I7),
        seg("P7 reverse complement", il.P7_RC, "p7")], name="PhoTag GEX library")


def protein_library():
    return Construct([
        seg("P5", il.P5, "p5"), seg("i5", "J" * 10, "cbc", placeholder=True, feature=I5),
        seg("Read 1 arm", il.TRUSEQ_READ1, "r1"),
        seg("cell barcode", "B" * 16, "cbc", placeholder=True, feature=CELL_BARCODE),
        seg("UMI", "U" * 10, "umi", placeholder=True, feature=UMI),
        seg("switch spacer", TSO_SPACER, "tso"), seg("GGG", "GGG", "tso"),
        seg("barcode flank N9 copy", "N" * 9, placeholder=True),
        seg("streptavidin barcode copy", "F" * 15, "cbc", placeholder=True, feature=FEATURE_BARCODE),
        seg("barcode flank N10 copy", "N" * 10, placeholder=True),
        seg("Nextera Read 2N / Index 1 arm", nx.INDEX1_PRIMER, "r2"),
        seg("i7 reverse complement", "I" * 10, "cbc", placeholder=True, feature=I7),
        seg("P7 reverse complement", il.P7_RC, "p7")], name="PhoTag protein feature library")


def stained_scene():
    sc = Scene()
    sc.strand("biotinylated protein", [role("biotin-labelled PBMC surface protein bound by streptavidin")],
              label="Labelled cell surface")
    sc.strand("streptavidin oligo", feature_oligo(), label="TotalSeq-C oligo carried by the streptavidin",
              mod5="5′ amine linker")
    return sc


def adaptor_scene():
    sc = Scene()
    sc.strand("long oligo", [seg("Partial Read 2 adaptor strand", ADAPTOR_LONG, "r2")],
              label="Read 2 adaptor strand")
    sc.anneal("short oligo", [seg("adaptor stem complement", ADAPTOR_SHORT[:-1], "r2"),
                              seg("adaptor 3' T", ADAPTOR_SHORT[-1], "r2")], to="long oligo",
              pair=("adaptor stem complement", "Partial Read 2 adaptor strand"),
              label="Short adaptor strand")
    sc.ligation_end("short oligo", "adaptor 3' T", kind="cohesive", polarity="3-prime",
                    owner="adapter", text="3′-T overhang")
    return sc


def ligated_scene(tailed):
    top = list(tailed.strands["top"].segs)
    bottom = list(tailed.strands["bottom"].segs)
    sc = Scene()
    sc.strand("top", [*top, seg("Partial Read 2 adaptor strand", ADAPTOR_LONG, "r2")],
              label="Read 2 adaptor on the barcode-distal end")
    role_tokens = tuple(s.name for s in bottom if s.is_role_token())
    sc.anneal("bottom", [seg("adaptor stem complement", ADAPTOR_SHORT[:-1], "r2"),
                         seg("adaptor 3' T", ADAPTOR_SHORT[-1], "r2"), *bottom], to="top",
              pair=(bottom[-2].name, top[0].name), unpaired=role_tokens)
    sc.junction("top", top[-1].name, "Partial Read 2 adaptor strand", "ligation")
    sc.junction("bottom", "adaptor 3' T", bottom[0].name, "ligation")
    return sc, Construct([*top, seg("Partial Read 2 adaptor strand", ADAPTOR_LONG, "r2")],
                         name="adaptor-ligated cDNA fragment")


def cleanup(graph, substrate, step_id, label, kept_id, kept_label, waste_label, *, state=None):
    beads = graph.input(step_id + "_beads", label, K.SELECTION)
    kept = graph.product(kept_id, kept_label, K.MOLECULAR,
                         state=substrate.state if state is None else state)
    waste = graph.product(step_id + "_waste", waste_label, K.WASTE)
    graph.react(step_id, label, S.CLEANUP, ((substrate, R.TEMPLATE), (beads, R.SELECTION)),
                (kept, waste))
    graph.discard(waste, "removed with the supernatant and ethanol washes")
    return kept


def double_sided(graph, substrate, step_id, label, kept_id, kept_label, *, kind=K.MOLECULAR, state=None):
    first = graph.input(step_id + "_first_beads", "SPRIselect, first cut", K.SELECTION)
    transferred = graph.product(step_id + "_supernatant", "Transferred first-cut supernatant",
                                K.MOLECULAR, state=substrate.state)
    large = graph.product(step_id + "_large", "First-cut beads left behind", K.WASTE)
    graph.react(step_id + "_first", "Transfer the first-cut supernatant", S.SELECTION,
                ((substrate, R.TEMPLATE), (first, R.SELECTION)), (transferred, large),
                changes_molecule=False)
    graph.discard(large, "Left behind during the first supernatant transfer.")
    second = graph.input(step_id + "_beads", "SPRIselect, second cut", K.SELECTION)
    kept = graph.product(kept_id, kept_label, kind, state=substrate.state if state is None else state)
    small = graph.product(step_id + "_small", "Second-cut supernatant and washes", K.WASTE)
    graph.react(step_id, label, S.SELECTION, ((transferred, R.TEMPLATE), (second, R.SELECTION)),
                (kept, small), changes_molecule=False)
    graph.discard(small, "Removed while the retained beads are washed and the DNA is eluted.")
    return kept


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=ARTICLE + "; " + GUIDE + "; " + FLEX_DOC)
    paper, guide = [], []

    def mark(group, *ids):
        group.extend(ids)

    # ---- photolabelling, enrichment and oligo staining (published Methods)
    cells = g.input("cells", "Raji PD-L1 cells carrying PD-L1 VHH-Fc-RFT, mixed with donor PBMCs",
                    K.BIOLOGICAL, primary=True,
                    state=molecule("co-culture", (role("PBMC surface protein near the RFT-bound Raji cell"),)))
    tyramide = g.input("biotin_tyramide", "Biotin tyramide", K.MOLECULAR)
    light = g.input("light", "Visible-light irradiation in a photoreactor", K.CONDITION, source=METHODS)
    labelled = g.product("labelled", "Cells with biotin on proteins near the photocatalyst", K.BIOLOGICAL,
                         state=molecule("labelled surface", (role("biotin-tyramide adduct on a PBMC surface protein"),)))
    g.react("photolabel", "Photocatalytic biotin-tyramide labelling of cell-surface proteins",
            S.CHEMICAL_CONVERSION, ((cells, R.TEMPLATE), (tyramide, R.STRUCTURAL), (light, R.CONDITION)),
            (labelled,), source=METHODS)
    cd3 = g.input("cd3_beads", "Anti-CD3 microbeads on an MS column", K.SELECTION, source=METHODS)
    enriched = g.product("enriched", "CD3-enriched, labelled T cells", K.BIOLOGICAL, state=labelled.state)
    flow = g.product("cd3_flowthrough", "Flow-through (CD3-negative cells)", K.WASTE)
    g.react("cd3_enrich", "Enrich CD3 T cells on a magnetic column", S.AFFINITY_CAPTURE,
            ((labelled, R.TEMPLATE), (cd3, R.SELECTION)), (enriched, flow), source=METHODS)
    g.discard(flow, "CD3-negative cells pass through the column")
    fc_block = g.input("fc_block", "Human TruStain FcX Fc receptor block", K.CONDITION, source=METHODS)
    strep = g.input("streptavidin_oligo", "TotalSeq-C streptavidin PE (BioLegend 405261)", K.OLIGO,
                    state=Construct(feature_oligo(), name="TotalSeq-C oligo"), inferred=True,
                    source=FLEX_DOC + "; the streptavidin reagent's own 15-nt barcode is not printed")
    antibodies = g.input("antibody_oligos", "204 TotalSeq-C antibodies (custom order)", K.OLIGO,
                         state=Construct(feature_oligo(), name="TotalSeq-C oligo"), inferred=True,
                         source=FLEX_DOC + "; individual antibody barcodes are not printed")
    stained = g.product("stained", "Cells whose biotin is bound by oligo-tagged streptavidin", K.BIOLOGICAL,
                        state=stained_scene())
    unbound = g.product("stain_wash", "Unbound antibody-oligo and streptavidin-oligo in the washes", K.WASTE)
    g.react("stain", "Bind oligo-tagged streptavidin to the biotin label and oligo-tagged antibodies to their targets",
            S.BINDING, ((enriched, R.TEMPLATE), (strep, R.STRUCTURAL), (antibodies, R.STRUCTURAL),
                        (fc_block, R.CONDITION)), (stained, unbound), source=METHODS)
    g.discard(unbound, "removed in the three washes")
    mark(paper, "cells", "biotin_tyramide", "light", "photolabel", "cd3_beads", "cd3_enrich",
         "fc_block", "streptavidin_oligo", "antibody_oligos", "stain")

    # ---- 10x GEM generation and RT (CG000330 Rev A step 1)
    gel_bead = g.input("gel_beads", "Barcoded 5' v2 gel beads", K.OLIGO,
                       state=Construct(bead_oligo(), name="gel bead primer"), source=GUIDE_LOC)
    gems = g.product("gems", "Cell and gel bead partitions", K.MOLECULAR, state=stained.state)
    other = g.product("other_gems", "Empty, multiplet or unresolved partitions", K.WASTE)
    g.react("partition", "Partition single cells with barcoded gel beads", S.PARTITION,
            ((stained, R.TEMPLATE), (gel_bead, R.STRUCTURAL)), (gems, other), changes_molecule=False,
            source=GUIDE + ", step 1")
    g.discard(other, "does not retain a resolvable single-cell barcode")
    rt_oligo = g.input("rt_primer", "Poly-dT RT Primer PN-2000007", K.OLIGO,
                       state=Construct(rt_primer(), name="RT primer"), source=GUIDE_LOC)
    rt_enzyme = g.input("rt_enzyme", "5' v2 RT reagents", K.CATALYST, source=GUIDE + ", step 1.5")
    pool = g.product("gem_rt_pool", "GEM-RT products: first-strand cDNA and feature-barcode DNA",
                     K.MOLECULAR, state=pooled_rt_scene())
    g.react("gem_rt", "Reverse-transcribe mRNA, template-switch, and extend bead and TotalSeq-C oligos "
            "on each other through the capture sequence", S.REVERSE_TRANSCRIPTION,
            ((gems, R.TEMPLATE), (rt_oligo, R.STRUCTURAL), (rt_enzyme, R.CATALYST)), (pool,),
            source=GUIDE_LOC + ", Protocol Step 1.5")
    mark(guide, "gel_beads", "partition", "rt_primer", "rt_enzyme", "gem_rt")

    silane = g.input("silane", "Recovery Agent and Dynabeads MyOne SILANE", K.SELECTION, source=GUIDE + ", step 2.1")
    eluate = g.product("rt_eluate", "Recovered post-GEM-RT DNA", K.MOLECULAR, state=pool.state)
    oil = g.product("recovery_oil", "Partitioning oil and bead supernatant", K.WASTE)
    g.react("recover", "Break the emulsion and recover DNA on Silane beads", S.CLEANUP,
            ((pool, R.TEMPLATE), (silane, R.SELECTION)), (eluate, oil), source=GUIDE + ", step 2.1")
    g.discard(oil, "aspirated oil phase and Silane supernatant")
    mark(guide, "silane", "recover")

    # ---- cDNA amplification with Feature cDNA Primers 4
    stock = g.input("cdna_primer_stock", "Feature cDNA Primers 4 PN-2000277", K.MOLECULAR, source=GUIDE_LOC)
    fwd = g.product("cdna_forward", "Partial Read 1 forward primer", K.OLIGO,
                    state=Construct([seg("Partial Read 1 primer", READ1_PARTIAL, "r1")], name="forward"),
                    source=GUIDE_LOC)
    rev = g.product("cdna_reverse", "Non-poly(dT) reverse primer (mRNA route)", K.OLIGO,
                    state=Construct([seg("Non-poly(dT) primer", CDNA_REVERSE, "tso")], name="reverse"),
                    source=GUIDE_LOC)
    frev = g.product("feature_reverse", "Read 2N reverse primer (feature route)", K.OLIGO,
                     state=Construct([seg("Read 2N primer", FEATURE_REVERSE, "r2")], name="feature reverse"),
                     source=GUIDE_LOC)
    g.react("primer_inventory", "Identify the three primers in Feature cDNA Primers 4", S.GENERIC,
            ((stock, R.TEMPLATE),), (fwd, rev, frev), changes_molecule=False, source=GUIDE_LOC)
    amp_stock = g.input("amp_mix_stock", "Amp Mix PN-2000047/2000103", K.MOLECULAR, source=GUIDE + ", step 2.2")
    pol = g.product("amp_polymerase", "Polymerase in the Amp Mix", K.CATALYST)
    amp_other = g.product("amp_other", "Other constituents of the Amp Mix", K.MOLECULAR)
    g.react("amp_inventory", "Identify co-present Amp Mix contributions", S.GENERIC,
            ((amp_stock, R.TEMPLATE),), (pol, amp_other), changes_molecule=False, source=GUIDE + ", step 2.2")
    cycles = g.input("amp_programme", "cDNA PCR programme, cycles by target cell recovery", K.CONDITION,
                     source=GUIDE + ", step 2.2")
    amplified = g.product("amplified_pool", "Amplified cDNA and feature-barcode DNA", K.MOLECULAR,
                          state=pooled_amplified_scene())
    contacts = StrandPCRGeometry(
        eluate.state,
        (PCRStrandContact("cDNA first strand", fwd.id, fwd.state, len(READ1_PARTIAL)),
         PCRStrandContact("feature bottom", fwd.id, fwd.state, len(READ1_PARTIAL)),
         PCRStrandContact("feature top", frev.id, frev.state, 10)),
        "CG000330 Rev A Appendix, Protocol Step 2.2: the partial Read 1 primer pairs to the copied bead end of both products; "
        "the Read 2N primer overlaps the last 10 bases of the Nextera Read 2N copy. The non-poly(dT) "
        "reverse primer pairs to the RT-primer handle on the completed first copy of the mRNA route.",
        template_id=eluate.id)
    g.react("amplify", "Amplify cDNA and feature-barcode DNA together", S.PCR,
            ((eluate, R.TEMPLATE), (fwd, R.STRUCTURAL), (rev, R.STRUCTURAL), (frev, R.STRUCTURAL),
             (pol, R.CATALYST), (amp_other, R.STRUCTURAL), (cycles, R.CONDITION)), (amplified,),
            geometry=contacts, source=GUIDE_LOC + ", Protocol Step 2.2")
    mark(guide, "cdna_primer_stock", "primer_inventory", "amp_mix_stock", "amp_inventory", "amp_programme",
         "amplify")

    # ---- 0.6X SPRIselect size separation
    spri1 = g.input("size_split_beads", "SPRIselect 0.6X", K.SELECTION, source=GUIDE + ", step 2.3")
    pellet = g.product("gex_cdna", "Beads-bound amplified cDNA (pellet), eluted", K.MOLECULAR,
                       state=gex_cdna_scene())
    supernatant = g.product("feature_super", "Transferred supernatant with feature-barcode DNA",
                            K.MOLECULAR, state=feature_scene())
    g.react("size_split", "Separate large cDNA (pellet) from short feature-barcode DNA (supernatant)",
            S.SELECTION, ((amplified, R.TEMPLATE), (spri1, R.SELECTION)), (pellet, supernatant),
            source=GUIDE + ", step 2.3")
    mark(guide, "size_split_beads", "size_split")

    # ---- GEX library (steps 5.1-5.6)
    gsrc = GUIDE + ", step 5"
    fragmentation = g.input("fragmentase", "Fragmentation Mix", K.CATALYST, source=gsrc)
    frag_condition = g.input("fragmentation_program", "Fragmentation, end repair and A-tailing temperature programme",
                             K.CONDITION, source=gsrc)
    fragments = g.product("fragments", "Fragmented cDNA", K.MOLECULAR, state=pellet.state)
    g.react("fragment", "Fragment the cDNA", S.FRAGMENTATION,
            ((pellet, R.TEMPLATE), (fragmentation, R.CATALYST), (frag_condition, R.CONDITION)),
            (fragments,), source=gsrc + ".1")
    fragment = seg("cDNA fragment", "XXXX", placeholder=True,
                   note="Representative 5′ transcript region; sequence and length unassigned")
    insert = Construct([*dna_bead_end(), fragment])
    tailed_view = dA_tailed_scene(EndPreparedDuplex(
        insert, five_prime_phosphates=(None, None), three_prime_overhang="A", overhang_inferred=True),
        label="Selected A-tailed GEX cDNA (barcode-bearing fragment)")
    tailed_view.note("top", "The guide leaves both 5′ terminal groups unassigned.")
    tailed = g.product("tailed", "End-repaired A-tailed cDNA", K.MOLECULAR, state=tailed_view)
    g.react("end_prep", "End-repair and A-tail the fragments", S.END_REPAIR,
            ((fragments, R.TEMPLATE), (fragmentation, R.CATALYST), (frag_condition, R.CONDITION)),
            (tailed,), source=gsrc + ".1")
    sized = double_sided(g, tailed, "fragment_size_selection", "Recover end-prepared cDNA from the second bead cut",
                         "sized_fragments", "Size-selected A-tailed fragments")
    adapter_in = g.input("adapter_oligos", "Adaptor Oligos PN-2000094", K.ADAPTER, state=adaptor_scene(),
                         source=GUIDE_LOC + ", Protocol Step 5.3")
    ligase = g.input("ligase", "DNA Ligase PN-220110/220131", K.CATALYST, source=gsrc + ".3")
    lig_buffer = g.input("ligation_buffer", "Ligation Buffer PN-2000092", K.CONDITION, source=gsrc + ".3")
    joined, linked = ligated_scene(sized.state)
    adapted = g.product("adapted", "Adapter-ligated cDNA", K.MOLECULAR, state=joined)
    g.react("ligate", "Ligate the Read 2 adaptor to the A-tailed fragments", S.LIGATION,
            ((sized, R.TEMPLATE), (adapter_in, R.STRUCTURAL), (ligase, R.CATALYST), (lig_buffer, R.CONDITION)),
            (adapted,), geometry=AdapterLigationGeometry.known(
                "cohesive", sized.state, adapter_in.state,
                statement="CG000330 Rev A Appendix, Protocol Step 5.3 prints the Adaptor (Read 2) strands 5'-GATCGGAAGAGCACACGTCTGAACTCCAGTCAC-3' "
                          "paired with 3'-TCTAGCCTTCTCG-5'; the fragments are A-tailed at step 5.1."),
            source=GUIDE_LOC + ", Protocol Step 5.3")
    ligated = cleanup(g, adapted, "ligation_cleanup", "SPRIselect post-ligation cleanup", "ligated",
                      "Purified adapter-ligated cDNA", "Unligated adaptor and ligation reagents")
    tt_i5, tt_i7 = i5_primer(), i7_primer("TT")
    tt_stock = g.input("tt_stock", "One well of Dual Index Plate TT Set A (PN-3000431)", K.MOLECULAR,
                       source=GUIDE + ", step 5.5")
    tt_f = g.product("tt_forward", "TT Set A i5 primer", K.OLIGO, state=tt_i5, source=GUIDE_LOC + ", Protocol Step 5.5")
    tt_r = g.product("tt_reverse", "TT Set A i7 primer", K.OLIGO, state=tt_i7, source=GUIDE_LOC + ", Protocol Step 5.5")
    g.react("tt_inventory", "Identify the two primers in one TT Set A well", S.GENERIC,
            ((tt_stock, R.TEMPLATE),), (tt_f, tt_r), changes_molecule=False, source=GUIDE + ", step 5.5")
    gex_amp = g.input("gex_amp_mix", "Amp Mix PN-2000047/2000103 for GEX index PCR", K.CATALYST, source=gsrc + ".5")
    gex_cycles = g.input("gex_index_programme", "GEX sample-index PCR programme, cycles by cDNA input",
                         K.CONDITION, source=gsrc + ".5")
    indexed = g.product("gex_indexed", "Sample-indexed GEX PCR product", K.LIBRARY, state=gex_library())
    g.react("gex_index_pcr", "Select the barcode-bearing end and add sample indexes", S.PCR,
            ((ligated, R.TEMPLATE), (tt_f, R.STRUCTURAL), (tt_r, R.STRUCTURAL), (gex_amp, R.CATALYST),
             (gex_cycles, R.CONDITION)), (indexed,),
            geometry=PCRGeometry.exact(
                linked, PCRPrimer(tt_i5.name, tt_i5.top(), anneal_nt=13),
                PCRPrimer(tt_i7.name, tt_i7.top(), anneal_nt=21),
                statement="CG000330 Rev A Appendix, Protocol Step 5.5 and 6.1 print both TT Set A primer families; the selected well supplies "
                          "the ten-base index values."), source=GUIDE_LOC + ", Protocol Step 5.5")
    gex_lib = double_sided(g, indexed, "gex_library_selection", "Recover the indexed GEX library from the second bead cut",
                           "gex_library", "Dual-index GEX library", kind=K.LIBRARY, state=gex_library())
    mark(guide, "fragmentase", "fragmentation_program", "fragment", "end_prep", "adapter_oligos", "ligase",
         "ligation_buffer", "ligate", "tt_stock", "tt_inventory", "gex_amp_mix", "gex_index_programme",
         "gex_index_pcr")

    # ---- cell surface protein / feature library (step 6)
    psrc = GUIDE + ", step 6"
    spri2 = g.input("feature_cleanup_beads", "SPRIselect 2.0X on the transferred supernatant", K.SELECTION,
                    source=GUIDE + ", step 2.3B")
    feature_clean = g.product("feature_cleaned", "Purified feature-barcode DNA", K.MOLECULAR, state=feature_scene())
    feature_waste = g.product("feature_cleanup_waste", "Supernatant and ethanol washes", K.WASTE)
    g.react("feature_cleanup", "Clean up the transferred supernatant", S.CLEANUP,
            ((supernatant, R.TEMPLATE), (spri2, R.SELECTION)), (feature_clean, feature_waste),
            source=GUIDE + ", step 2.3B")
    g.discard(feature_waste, "removed with the supernatant and ethanol washes")
    pcr_aliquot = g.product("feature_pcr_input", "Aliquot of purified feature-barcode DNA for index PCR",
                            K.MOLECULAR, state=feature_clean.state)
    feature_reserve = g.product("feature_reserve", "Remaining feature-barcode DNA", K.MOLECULAR,
                                state=feature_clean.state)
    g.react("feature_allocate", "Reserve part of the purified feature-barcode DNA for index PCR", S.SPLIT,
            ((feature_clean, R.TEMPLATE),), (pcr_aliquot, feature_reserve), changes_molecule=False, source=psrc + ".1")
    g.mark_terminal(Terminal(feature_reserve.id, Disposition.STORED,
                             "The guide stores the rest for additional protein libraries."))
    tn_i5, tn_i7 = i5_primer(), i7_primer("TN")
    tn_stock = g.input("tn_stock", "One well of Dual Index Plate TN Set A (PN-3000510)", K.MOLECULAR, source=psrc + ".1")
    tn_f = g.product("tn_forward", "TN Set A i5 primer", K.OLIGO, state=tn_i5, source=GUIDE_LOC + ", Protocol Step 6.1")
    tn_r = g.product("tn_reverse", "TN Set A i7 primer", K.OLIGO, state=tn_i7, source=GUIDE_LOC + ", Protocol Step 6.1")
    g.react("tn_inventory", "Identify the two primers in one TN Set A well", S.GENERIC,
            ((tn_stock, R.TEMPLATE),), (tn_f, tn_r), changes_molecule=False, source=psrc + ".1")
    p_amp = g.input("protein_amp_mix", "Amp Mix PN-2000047 for protein index PCR", K.CATALYST, source=psrc + ".1")
    p_cycles = g.input("protein_index_programme", "Protein sample-index PCR programme", K.CONDITION, source=psrc + ".1")
    feature_template = Construct(feature_top(R2N_COPY + "AGCCCACGAG"), name="feature-barcode DNA")
    p_indexed = g.product("protein_indexed", "Sample-indexed protein feature PCR product", K.LIBRARY,
                          state=protein_library())
    g.react("protein_index_pcr", "Add P5, P7 and the Nextera Read 2N site with sample indexes in one PCR", S.PCR,
            ((pcr_aliquot, R.TEMPLATE), (tn_f, R.STRUCTURAL), (tn_r, R.STRUCTURAL), (p_amp, R.CATALYST),
             (p_cycles, R.CONDITION)), (p_indexed,),
            geometry=PCRGeometry.exact(
                feature_template, PCRPrimer(tn_i5.name, tn_i5.top(), anneal_nt=13),
                PCRPrimer(tn_i7.name, tn_i7.top(), anneal_nt=13),
                statement="CG000330 Rev A Appendix, Protocol Step 5.5 and 6.1 print both TN Set A primer families; the selected well supplies "
                          "the ten-base index values."), source=GUIDE_LOC + ", Protocol Step 6.1")
    spri3 = g.input("protein_size_beads", "SPRIselect 1.2X", K.SELECTION, source=psrc + ".2")
    protein_lib = g.product("protein_library", "Dual-index cell surface protein feature library", K.LIBRARY,
                            state=protein_library())
    protein_waste = g.product("protein_size_waste", "Supernatant and ethanol washes", K.WASTE)
    g.react("protein_size_selection", "Recover the library on 1.2X SPRIselect beads", S.CLEANUP,
            ((p_indexed, R.TEMPLATE), (spri3, R.SELECTION)), (protein_lib, protein_waste), source=psrc + ".2")
    g.discard(protein_waste, "removed with the supernatant and ethanol washes")
    mark(guide, "feature_cleanup_beads", "feature_cleanup", "feature_allocate", "tn_stock", "tn_inventory",
         "protein_amp_mix", "protein_index_programme", "protein_index_pcr", "protein_size_beads",
         "protein_size_selection")

    g.sequence(gex_lib, SequencingPlan(
        library=gex_library(), primers=GEX_PRIMERS, acquired_roles=tuple(p.role for p in GEX_PRIMERS),
        read_lengths=READ_LENGTHS, read_uses=READ_USES, read_length_basis="recommended",
        deposited_reads=(TRANSCRIPT_ARCHIVE,),
        limitation="CG000330 Rev A step 7 recommends 26/10/10/90. The GEO record GSM6244176 reports the same "
                   "processing mask on a NovaSeq 6000; the archive stores fixed fields without assigning roles."))
    g.sequence(protein_lib, SequencingPlan(
        library=protein_library(), primers=PROTEIN_PRIMERS, acquired_roles=tuple(p.role for p in PROTEIN_PRIMERS),
        read_lengths=READ_LENGTHS, read_uses=READ_USES, read_length_basis="recommended",
        deposited_reads=(PROTEIN_ARCHIVE,),
        limitation="CG000330 Rev A step 7 uses TruSeq Read 1 and Nextera Read 2 for this library. "
                   "GSM6244191 reports a 25-base Read 2 processing field; the archive stores fixed fields "
                   "without assigning roles."))

    # ---- scope declarations
    g.declare_reviewed_scope(paper, METHODS + " (read 2026-12-21); TotalSeq-C structure from " + FLEX_DOC)
    guide_ids = list(dict.fromkeys(guide + [
        "fragment_size_selection_first_beads", "fragment_size_selection_first", "fragment_size_selection_beads",
        "fragment_size_selection", "ligation_cleanup_beads", "ligation_cleanup",
        "gex_library_selection_first_beads", "gex_library_selection_first", "gex_library_selection_beads",
        "gex_library_selection", "gex_library"]))
    g.declare_reviewed_scope(guide_ids, GUIDE + "; vendor chemistry, exact revision not required")

    # ---- remaining source items
    g.add_source_item(SourceItem(
        "separate_experiments", "TCR and bulk RNA-seq experiments of the same article",
        "The Methods describe single-cell TCR sequencing (10x V(D)J with TotalSeq-C, HiSeq 2500 150 x 150) of "
        "MHC-multimer-sorted CD8 T cells and bulk RNA-seq (Q2 Solutions, TruSeq stranded mRNA, HiSeq 2500 PE50) "
        "of sorted Jurkat cells. Neither discloses an oligo or a modification of the vendor kit."))
    g.cover_source_item(SourceCoverage(
        "separate_experiments", "excluded",
        reason="Separate experiments in the same article, run with unmodified vendor kits and no printed oligos; "
               "the PhoTag single-cell multiomics route modelled here is the labelling-to-library route."))
    g.add_source_item(SourceItem(
        "defining_methods", "PhoTag multiomics route from photocatalytic labeling to the streptavidin/protein feature library",
        METHODS + "."))
    g.cover_source_item(SourceCoverage("defining_methods", "modelled", "protein_library"))
    g.add_source_item(SourceItem(
        "streptavidin_barcode", "Barcode of the TotalSeq-C streptavidin reagent",
        "BioLegend 405261 barcode sequence is not printed in the article, the 10x guides or an on-disk datasheet."))
    g.cover_source_item(SourceCoverage("streptavidin_barcode", "modelled", "streptavidin_oligo"))
    g.annotate(SourceDiscrepancy(
        "protein_index_pcr", "The printed i5 primer lacks four bases that its printed PCR product contains",
        (SourceClaim("CG000330 Rev A, Appendix Protocol Step 5.5 and 6.1 primer lines",
                     "Forward primer 5'-AATGATACGGCGACCACCGAGATCT-N10-ACACTCTTTCCCTACACGACGCTC-3'."),
         SourceClaim("CG000330 Rev A, same appendix steps, Sample Index PCR Product",
                     "Product begins 5'-AATGATACGGCGACCACCGAGATCTACAC-N10-ACACTCTTTCCC...-3'.")),
        "The model draws the primer with the 29-base P5 end, matching the printed product and the standard Illumina P5.",
        "Both lines are 10x's own appendix; the printed primer line appears truncated.",
        "The exact order of the plate oligos was not checked beyond these two lines.",
        slot=AnnotationSlot.SEQUENCING))
    g.annotate(SourceDiscrepancy(
        "ligate", "Adaptor Oligos carry two part numbers in the same guide",
        (SourceClaim("CG000330 Rev A, Step 5.0 Get Started table and Step 5.3 Adaptor Ligation Mix table", "Adaptor Oligos PN-2000094."),
         SourceClaim("CG000330 Rev A, Appendix Protocol Step 5.3", "Adaptor (Read 2) PN-220026.")),
        "The model names the step-table part, PN-2000094, and draws the strands printed in the appendix.",
        "Both are in 10x's own guide.", "Which part number is correct for the study lot is not established.",
        slot=AnnotationSlot.SEQUENCING))
    return g


def render_page():
    import html
    from page import head, info
    from protocol_views import SequencingReadout, deposited_read_layouts, render_annotations

    g = protocol_graph()
    complete = ' data-protocol-complete="true"' if g.publishable else ""
    gex = SequencingReadout("gex_library", caption="Gene expression library")
    prot = SequencingReadout("protein_library", caption="Cell surface protein feature library (streptavidin and antibody oligos)")
    parts = [
        head(TITLE), '<main class="wrap"' + complete + '><h1>' + html.escape(TITLE) + '</h1>',
        '<p><a href="' + NOTES + '">Research notes</a> · <a href="#sequencing-readout">Jump to the sequencing readout</a></p>',
        info('<a href="' + ARTICLE + '">Defining article</a>; published Methods, PhoTag on Raji PD-L1-PBMC cocultures and '
             'Single-cell multiomics sequencing. 10x chemistry from ' + html.escape(GUIDE) +
             '; TotalSeq-C structure from ' + html.escape(FLEX_DOC) + '.'),
        '<p>PhoTag marks cells that touch a photocatalyst-bearing cell by biotinylating nearby surface proteins. '
        'In the single-cell readout the biotin is bound by oligo-tagged streptavidin, so each cell\'s biotin label '
        'becomes a streptavidin-barcode count in the cell surface protein library, next to its transcript library.</p>',
        info('INFERRED — the streptavidin reagent\'s own 15-base barcode is not printed in the article or in the 10x '
             'guides and is drawn as a placeholder. The 5\' v2 chemistry is standard 10x chemistry from the guide that '
             'names this assay.'),
        '<h2>From photolabelled cells to the transcript library</h2>',
        workflow_panel(workflow_from_protocol_graph(g, "gex_library")),
        '<h2>From the size-separated supernatant to the protein feature library</h2>',
        workflow_panel(workflow_from_protocol_graph(g, "protein_library", stop_steps={"size_split"})),
        '<section id="sequencing-readout" class="sequencing-run">', '<h2>Sequencing readout</h2>',
        '<h3>Gene expression library</h3>', gex.render_library(g),
        '<h3>Cell surface protein feature library</h3>', prot.render_library(g),
        render_annotations(g, AnnotationSlot.SEQUENCING), '</section>',
        '<details><summary>Matched donor 1 archive layouts</summary>',
        deposited_read_layouts(g.sequencing["gex_library"]), deposited_read_layouts(g.sequencing["protein_library"]),
        '<p>Both experiments name NovaSeq 6000. The archive orders its stored fields without assigning their roles.</p>',
        '</details>',
        '<details><summary>Experiments of the article that are not drawn</summary>'
        '<p>The same article reports single-cell TCR sequencing of MHC-multimer-sorted CD8 T cells (10x V(D)J with '
        'TotalSeq-C, HiSeq 2500 150 x 150) and bulk RNA-seq of sorted Jurkat cells (Q2 Solutions, TruSeq stranded '
        'mRNA kit, HiSeq 2500, 50 base paired-end). Both use unmodified vendor kits and print no oligo.</p></details>',
        '</main>']
    return "\n".join(parts)


def selftest():
    from checks import Check

    g = protocol_graph()
    c = Check()
    c("The graph is publishable", g.publishable, True)
    c("TotalSeq-C capture sequence pairs with the bead TSO end", revcomp(CAPTURE), TSO_SPACER + "GGG")
    c("Page carries the finished marker", 'data-protocol-complete="true"' in render_page(), True)
    protein = g.materials["protein_library"].state
    c("Protein library keeps the cell barcode, UMI and feature barcode",
      [s.feature.role for s in protein if s.feature],
      ["sample_index", "cell_barcode", "umi", "feature_barcode", "sample_index"])
    c("Protein library Read 2N site equals the printed amplified end plus AC",
      R2N_COPY + "AGCCCACGAG" + "AC", nx.INDEX1_PRIMER)
    c.report()
