"""Molecular constructors for the published inDrop v1 and v2 protocols."""
from __future__ import annotations

import sys
from dataclasses import replace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment, complement_segments, feature, iupac_complement, revcomp
import illumina as il
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_model import role
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind,
                            Terminal)

V1 = "inDrop v1"
V2 = "inDrop v2"

LEADER = "CGATGACG"
T7_PROMOTER = "TAATACGACTCACTATAGGG"
MID = "ATACCACCATGG"
PE1 = il.TRUSEQ_READ1[3:]
W1_STAR = "AAGGCGTCACAAGCAATCACTC"
W1 = revcomp(W1_STAR)
BC2_LEN = 8
UMI_LEN = 6
DT_LEN = 19
PE2 = il.PE_READ2_ARM

# Cell 2015 Supplemental Information (mmc1) Table S5, "2. Library preparation as per
# ref. (2)", as printed. Table S5 prints no sequencing primers.
V1_RLO_WRITTEN = "/5Phos/AGATCGGAAGAGCGGTTCAGCAGGAATGCC/3SpC3/"
RLO = "AGATCGGAAGAGCGGTTCAGCAGGAATGCC"
V1_RT2 = "GTCTCGGCATTCCTGCTGAAC"
V1_PCR1 = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGA"
V1_PCR2 = "CAAGCAGAAGACGGCATACGAGATCGGTCTCGGCATTCCTGCTGAAC"
# Table S5 numbers the barcode-1 positions 1-10 in both the plate template and the
# assembled primer; the 2017 v2 plate sheet instead lists 8-11 nt.
V1_BC1_LEN = 10
V1_READ1_SITE = il.TRUSEQ_READ1[4:]
if RLO != revcomp(PE2[2:]):
    raise ValueError("v1 RLO is not the complement of the PE2 read site")
if revcomp(V1_RT2)[:16] != RLO[-16:]:
    raise ValueError("v1 2nd RT primer 3' 16 nt must pair with the RLO 3' end")
if V1_PCR2 != il.P7 + "CG" + V1_RT2 or V1_PCR1 != il.P5 + V1_READ1_SITE[:15]:
    raise ValueError("v1 PCR primers are not P7/P5 tails on the RT2 and PE1 arms")
if not PE1.endswith(V1_READ1_SITE):
    raise ValueError("v1 PCR primer 1 does not land on the bead PE1 arm")
# Bases the 2nd RT primer and PCR primer 2 add beyond the RLO, before P7'.
V1_RT2_EXTENSION = revcomp(V1_PCR2)[16:-len(il.P7)]
V2_R1 = PE2[2:]
V2_INDEX = revcomp(PE1)
V2_R2 = PE1

SOURCE_ACRYDITE_BASES = "CGATGACGTAATACGACTCACTATAGGGATACCACCATGGCTCTTTCCCTACACGACGCTCTTC"
SOURCE_PE2_N6 = "TCGGCATTCCTGCTGAACCGCTCTTCCGATCTNNNNNN"
BC1_FEATURE = feature("cell_barcode_1", "cell_barcode", "combinatorial",
                      group="cell_barcode", part="barcode 1")
BC2_FEATURE = feature("cell_barcode_2", "cell_barcode", "combinatorial",
                      group="cell_barcode", part="barcode 2")
UMI_FEATURE = feature("umi", "umi", "random")
I7_FEATURE = feature("sample_index_i7", "sample_index", "unknown")
FEATURES = {"barcode 1": BC1_FEATURE, "barcode 1'": BC1_FEATURE,
            "barcode 2": BC2_FEATURE, "barcode 2'": BC2_FEATURE,
            "UMI": UMI_FEATURE, "i7 read": I7_FEATURE}


def seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    kw.setdefault("feature", FEATURES.get(name))
    return Segment(name=name, top=top, tag=tag, **kw)


def var(name: str, n: int, letter: str, tag: str | None = None,
        inferred: bool = False) -> Segment:
    return seg(name, letter * n, tag, placeholder=True, inferred=inferred)


def anchor(base: str, *, inferred: bool = False) -> Segment:
    return seg(base, base, bottom=iupac_complement(base), placeholder=True, inferred=inferred)


def bead_primer(bc1_len: int = 8, *, inferred: bool = False) -> Construct:
    if bc1_len not in (8, 9, 10, 11):
        raise ValueError("inDrop barcode 1 must be 8-11 nt")
    return Construct([
        seg("leader", LEADER, inferred=inferred), seg("T7 promoter", T7_PROMOTER, "tso", inferred=inferred),
        seg("middle", MID, inferred=inferred), seg("PE1", PE1, "r2", inferred=inferred),
        var("barcode 1'", bc1_len, "A", "cbc", inferred), seg("W1", W1, "r3", inferred=inferred),
        var("barcode 2'", BC2_LEN, "B", "cbc", inferred), var("UMI", UMI_LEN, "N", "umi", inferred),
        seg("T19", "T" * DT_LEN, inferred=inferred), anchor("V", inferred=inferred),
    ], name="finished inDrop bead primer")


SI_LIBRARY = ("Cell 2015 Supplemental Information (mmc1) 'DNA-Library Preparation', "
              "lines 721-736")
SI_BHM = ("Cell 2015 Supplemental Information (mmc1) 'BHM split-pool combinatorial "
          "barcoding', lines 611-634")
SI_DROPLET = ("Cell 2015 Supplemental Information (mmc1) 'Reverse transcription/lysis mix', "
              "lines 567-571")

_V1_PRIMER_SOURCE = ('Illumina "Illumina Adapter Sequences" #1000000002694; Cell 2015 '
                     'Table S5 prints no sequencing primer, so this canonical primer is '
                     'derived from the library ends its printed oligos build')
V1_PRIMERS = (
    sp.custom("Read 1", "Illumina Read 1 (assumed)", il.TRUSEQ_READ1, _V1_PRIMER_SOURCE),
    sp.custom("Read 2", "Illumina PE Read 2 (assumed)", il.PE_READ2_PRIMER, _V1_PRIMER_SOURCE),
)
V2_PRIMERS = (
    sp.custom("Read 1", "Custom Read 1", V2_R1, "Nature Protocols supplementary oligo table"),
    sp.custom("Index 1 (i7)", "Custom Index Read", V2_INDEX, "Nature Protocols supplementary oligo table"),
    sp.custom("Read 2", "Custom Read 2", V2_R2, "Nature Protocols supplementary oligo table"),
)
# No acquired cycle count is stated: neither the Cell 2015 Experimental Procedures nor
# its Supplemental Information (Table S1 lists instruments only) gives read lengths.
# The GEO GSE65525 records name the instruments but no cycle counts; SRA runinfo for
# SRP053052 gives only combined average spot lengths (89/122/133), not per-read lengths.
V1_READ_LENGTHS: dict[str, int] = {}
V1_READ_USES = {"Read 1": "extract", "Read 2": "include"}


def v1_library(bc1_len: int = V1_BC1_LEN) -> Construct:
    """v1 library computed from the Cell 2015 Table S5 bead, RLO, RT and PCR oligos."""
    con = Construct([
        seg("P5", il.P5, "p5"),
        seg("Read 1 site", V1_READ1_SITE, "r1"),
        var("barcode 1'", bc1_len, "A", "cbc"), seg("W1", W1, "r3"),
        var("barcode 2'", BC2_LEN, "B", "cbc"), var("UMI", UMI_LEN, "N", "umi"),
        seg("T19", "T" * DT_LEN), anchor("V"),
        var("antisense mRNA", 19, "X", "r1"), seg("RLO", RLO, "r2"),
        seg("RT2 / PCR primer 2 extension", V1_RT2_EXTENSION, "r2"),
        seg("P7'", il.P7_RC, "p7"),
    ], name="inDrop v1 library")
    _validate(con, V1_PRIMERS)
    return con


def v1_plate_oligos(bc1_len: int = V1_BC1_LEN) -> tuple[Construct, Construct]:
    """Cell 2015 Table S5 barcode templates (W1*-bc1-PE1*, T19V*-UMI-bc2-W1*)."""
    return (Construct([seg("W1*", W1_STAR, "r3"), var("barcode 1", bc1_len, "A", "cbc"),
                       seg("PE1*", revcomp(PE1), "r2")], name="barcode 1 template"),
            Construct([anchor("B"), seg("A19", "A" * DT_LEN),
                       var("UMI", UMI_LEN, "N", "umi"), var("barcode 2", BC2_LEN, "B", "cbc"),
                       seg("W1*", W1_STAR, "r3")], name="barcode 2/UMI template"))


def rlo_stock_scene() -> Scene:
    sc = Scene()
    sc.strand("RLO", [seg("RLO", RLO, "r2")], label="RLO (/5Phos/ … /3SpC3/)",
              mod5="p", mod3="C3")
    return sc


def rlo_ligation_scene(substrate: Scene, stock: Scene) -> Scene:
    """Local contact of the retained fragment and the blocked RLO stock."""
    acceptor = substrate.strands["fragmented aRNA"]
    donor = stock.strands["RLO"]
    sc = Scene()
    sc.strand("aRNA", acceptor.segs, label=acceptor.label, mod3="OH")
    sc.strand("RLO", donor.segs, label=donor.label, mod5=donor.mod5, mod3=donor.mod3)
    sc.ligation_end("aRNA", acceptor.segs[-1].name, kind="single-strand", polarity="3-prime",
                    owner="substrate", text="aRNA 3′-OH")
    sc.ligation_end("RLO", donor.segs[0].name, kind="single-strand", polarity="5-prime",
                    owner="adapter", text="5′-phosphate RLO end")
    return sc


def ivt_template_view(coding):
    parts = list(coding)
    view = Scene()
    view.strand("top", parts, label="First-strand cDNA, T7 coding strand")
    view.anneal("bottom", complement_segments(parts), to="top",
                pair=(parts[0].name + "'", parts[0].name),
                label="Second-strand DNA, T7 template strand")
    return view


def released_arna_view(coding):
    coding_parts = list(coding)
    promoter_index = next(i for i, part in enumerate(coding_parts) if part.name == "T7 promoter")
    initial = coding_parts[promoter_index].top[-3:]
    if initial != "GGG":
        raise ValueError("The selected inDrop transcription start must match its T7 promoter")
    released = [seg("Initial transcribed GGG", initial, "tso"), *(
        replace(part, top=part.top if part.placeholder else part.top.replace("T", "U"), bottom=None)
        for part in coding_parts[promoter_index + 1:]
    )]
    view = Scene()
    view.strand("aRNA", released, at=coding.span("T7 promoter")[1] - len(initial),
                label="Released aRNA in the transcribed register")
    return view


def v1_retained_arna():
    """DNA-normalized reference for the selected fragment carrying the PE1 end."""
    retained = bead_primer(V1_BC1_LEN).slice("PE1", "V")
    return [role("upstream IVT or fragment boundary; extent unassigned"),
            *retained, var("antisense mRNA", 19, "X", "r1")]


def v1_retained_rna_parts() -> list[Segment]:
    return [replace(part, top=part.top if part.placeholder else part.top.replace("T", "U"), bottom=None)
            for part in v1_retained_arna()]


def v1_ligated_arna_scene(substrate: Scene, stock: Scene):
    scene = Scene()
    parts = substrate.strands["fragmented aRNA"].segs
    donor = stock.strands["RLO"]
    scene.strand("ligated aRNA", [*parts, *donor.segs],
                 mod3=donor.mod3, label="selected PE1-bearing aRNA with its DNA ligation oligo")
    scene.junction("ligated aRNA", parts[-1].name, donor.segs[0].name, "sealed aRNA–RLO junction")
    return scene


def v1_second_strand(ligated: Scene):
    # The 16-base RT2 suffix pairs to the RLO end. The other four bases
    # are part of the ordered RT primer, not copied from the RLO.
    copied = []
    *rna_parts, donor = ligated.strands["ligated aRNA"].segs
    for part in reversed(rna_parts):
        if part.name == "V":
            copied.append(replace(anchor("B"), name="copied V"))
        elif part.placeholder:
            copied.append(replace(part, name="copied " + part.name))
        else:
            copied.append(replace(part, name="copied " + part.name, top=revcomp(part.top)))
    return Construct([
        seg("incorporated RT2", V1_RT2, "r2"),
        seg("copied remainder of RLO", revcomp(donor.top[:-16]), "r2"),
        *copied,
    ], name="inDrop v1 second-RT single strand")


def v2_library(bc1_len: int = 8) -> Construct:
    if bc1_len not in (8, 9, 10, 11): raise ValueError("barcode 1 must be 8-11 nt")
    con = Construct([
        seg("P5", il.P5, "p5"), seg("GGTC", "GGTC", "r1"), seg("PE2", PE2, "r1"),
        var("sense mRNA", 19, "X", "r1"), seg("A19", "A" * DT_LEN), anchor("B"),
        var("UMI", UMI_LEN, "N", "umi"), var("barcode 2", BC2_LEN, "B", "cbc"),
        seg("W1*", W1_STAR, "r3"), var("barcode 1", bc1_len, "A", "cbc"),
        seg("PE1*", revcomp(PE1), "r2"), var("i7 read", 6, "I", "cbc"),
        seg("P7'", il.P7_RC, "p7"),
    ], name="inDrop v2 library")
    _validate(con, V2_PRIMERS)
    return con


def _validate(con: Construct, primers) -> None:
    for p in primers:
        if sp.locate(con, p) is None:
            raise ValueError(f"{con.name}: {p.name} site missing")


def library(protocol: str) -> Construct:
    if protocol == V1: return v1_library()
    if protocol == V2: return v2_library()
    raise ValueError(protocol)


def protocol_graph(protocol: str) -> ProtocolGraph:
    doi = "10.1016/j.cell.2015.04.044" if protocol == V1 else "10.1038/nprot.2016.154"
    source = f"Defining source: https://doi.org/{doi}"
    v1 = protocol == V1
    boundary = source + (" (Supplemental Information Table S5 oligos)" if v1 else "")
    graph = ProtocolGraph(protocol, authority=source)
    bead_seed = graph.input("bead_seed", "/5Acryd//iSpPC/ acrydite photocleavable bead primer",
                            MaterialKind.OLIGO, source=boundary,
                            state=Construct([seg("leader", LEADER), seg("T7 promoter", T7_PROMOTER, "tso"),
                                             seg("middle", MID), seg("PE1 partial", PE1[:24], "r2")],
                                            name="hydrogel-incorporated DNA primer") if v1 else None)
    plate_oligos = graph.input("barcode_plate_oligos", "two split-pool barcode plate oligo sets",
                               MaterialKind.OLIGO, source=boundary,
                               state=v1_plate_oligos() if v1 else None)
    bead_polymerase = graph.input(
        "bead_polymerase",
        "Bst 2.0 DNA polymerase (per well: 85 °C 2 min, 60 °C 20 min hybridization, "
        "60 °C 60 min; EDTA stop; 150 mM NaOH strips the plate strand)"
        if v1 else "bead-primer extension polymerase",
        MaterialKind.CATALYST, source=SI_BHM if v1 else None)
    bead = graph.product("barcoded_bead", "finished split-pool barcode bead primer",
                         MaterialKind.OLIGO,
                         state=bead_primer(V1_BC1_LEN) if v1 else bead_primer(),
                         source=boundary)
    graph.react("bead_synthesis", "Build the bead barcode in two split-pool extensions",
                StepKind.EXTENSION,
                ((bead_seed, InputRole.TEMPLATE), (plate_oligos, InputRole.STRUCTURAL),
                 (bead_polymerase, InputRole.CATALYST)), (bead,))
    cells = graph.input("cells", "single-cell suspension", MaterialKind.BIOLOGICAL,
                        primary=True)
    loading = graph.input("droplet_loading", "one-cell/one-bead droplet loading condition",
                          MaterialKind.CONDITION)
    droplets = graph.product("productive_droplets", "droplets containing one cell and one barcode bead",
                             MaterialKind.MOLECULAR)
    excluded = graph.product("excluded_droplets", "empty or multiplet droplets", MaterialKind.WASTE)
    graph.react("partition", "Co-encapsulate cells and beads and photorelease primers",
                StepKind.PARTITION,
                ((cells, InputRole.TEMPLATE), (bead, InputRole.SPIKE_IN),
                 (loading, InputRole.CONDITION)), (droplets, excluded))
    graph.mark_terminal(Terminal(excluded.id, Disposition.UNRESOLVED,
        "Contents of empty and multiplet droplets are pooled when the emulsion is broken "
        "(Cell 2015 Library preparation; not stated for v2 in the inspected supplements); "
        "their exclusion is computational, not a physical discard."))
    if v1:
        graph.annotate(SourceDiscrepancy(
            "partition", "Published carrier-oil flow rate differs",
            (SourceClaim("Cell 2015 Experimental Procedures, 'Microfluidic Operation'",
                         "90 µL/hr carrier oil"),
             SourceClaim("Supplemental Information, 'Microfluidic device operation'",
                         "80 µL/hr carrier oil")),
            "The graph states no oil flow rate; the other three flow rates agree "
            "(100, 100 and 10-20 µL/hr) and both passages give 4 nL drops.",
            "Both values are printed in the published article and its supplement "
            "(mmc6 lines 1636-1640; mmc1 lines 540-543).",
            "Which rate was used for the reported runs is not stated."))
    rt = graph.input("reverse_transcriptase",
                     "SuperScript III reverse transcriptase (in-drop RT/lysis mix)" if v1
                     else "reverse transcriptase", MaterialKind.CATALYST,
                     source=SI_DROPLET if v1 else None)
    first_strand_view = None
    if v1:
        first_strand_view = Scene()
        first_strand_view.strand(
            "first-strand cDNA",
            [*bead.state, var("antisense mRNA", 19, "X", "r1")],
            label="representative bead-barcoded cDNA")
    first = graph.product("barcoded_cdna", "bead-barcoded first-strand cDNA",
                          MaterialKind.MOLECULAR, state=first_strand_view)
    rt_label = ("In-drop RT from released T19V primers" if protocol == V1 else
                "Reverse-transcribe mRNA from released T19V primers")
    graph.react("reverse_transcription", rt_label,
                StepKind.REVERSE_TRANSCRIPTION,
                ((droplets, InputRole.TEMPLATE), (bead, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (first,))
    v1_extra: tuple[str, ...] = ()
    if v1:
        breaker = graph.input("v1_breaker", "Reported perfluorooctanol solution for demulsification",
                              MaterialKind.SELECTION, source=SI_LIBRARY)
        aqueous = graph.product("post_rt_aqueous", "Transferred post-RT aqueous fraction",
                                MaterialKind.MOLECULAR, state=first.state)
        oil = graph.product("v1_demulsification_oil", "Oil phase outside the transferred aqueous fraction",
                            MaterialKind.WASTE)
        graph.react("break_v1_emulsion", "Demulsify and transfer the aqueous fraction",
                    StepKind.CLEANUP, ((first, InputRole.TEMPLATE), (breaker, InputRole.SELECTION)),
                    (aqueous, oil), changes_molecule=False, source=SI_LIBRARY)
        graph.discard(oil, "Outside the transferred aqueous fraction.")
        graph.annotate(SourceDiscrepancy(
            "break_v1_emulsion", "Published demulsification volume differs",
            (SourceClaim("Cell 2015 Experimental Procedures, 'Library Preparation'",
                         "0.2X 20% perfluorooctanol / 80% HFE-7500, after splitting into "
                         "aliquots of 100-3,500 cells"),
             SourceClaim("Supplemental Information, 'Barcoding inside droplets'",
                         "1 volume of PFO solution (20% perfluorooctanol, 80% HFE-7500)")),
            "The breakage step names perfluorooctanol without a volume.",
            "Both values are printed in the published article and its supplement "
            "(mmc6 lines 1652-1655; mmc1 lines 578-584). The two passages also name "
            "different UV lamps (UVP B-100; BlackRay Xenon).",
            "Which volume was used is not stated; the breaking chemistry is the same."))
        spin = graph.input("post_demulsification_spin", "4 °C, 15 min, 14,000 × g",
                           MaterialKind.CONDITION, source=SI_LIBRARY)
        clarified = graph.product("clarified_cdna", "Clarified aqueous cDNA fraction",
                                  MaterialKind.MOLECULAR, state=first.state, source=SI_LIBRARY)
        debris = graph.product("cell_debris_and_gels", "Pelleted cell debris and gels",
                               MaterialKind.WASTE, source=SI_LIBRARY)
        graph.react("clarify_droplets", "Pellet cell debris and gels from the broken-droplet aqueous phase",
                    StepKind.CLEANUP,
                    ((aqueous, InputRole.TEMPLATE), (spin, InputRole.CONDITION)),
                    (clarified, debris), source=SI_LIBRARY, changes_molecule=False)
        graph.discard(debris, "The pellet is outside the clarified fraction used for ExoI and HinFI.")
        exo = graph.input("exonuclease_i", "Exonuclease I", MaterialKind.CATALYST,
                          source=SI_LIBRARY)
        hinfi = graph.input("hinfi", "HinFI (10 U), added to digest RT primer dimers",
                            MaterialKind.CATALYST, source=SI_LIBRARY)
        treated = graph.product("exo_treated_cdna",
                                "ExoI/HinFI-treated cDNA with digested primers and primer dimers",
                                MaterialKind.MOLECULAR, state=clarified.state, source=SI_LIBRARY)
        graph.react("exo_hinfi",
                    "Treat clarified cDNA with ExoI and 10 U HinFI",
                    StepKind.DIGESTION,
                    ((clarified, InputRole.TEMPLATE), (exo, InputRole.CATALYST),
                     (hinfi, InputRole.CATALYST)), (treated,), source=SI_LIBRARY)
        spri = graph.input("spri_beads", "SPRI beads", MaterialKind.SELECTION,
                           source=SI_LIBRARY)
        purified = graph.product("purified_cdna", "SPRI-purified first-strand cDNA",
                                 MaterialKind.MOLECULAR, state=treated.state, source=SI_LIBRARY)
        spri_waste = graph.product("spri_waste", "SPRI supernatant with digestion products",
                                   MaterialKind.WASTE)
        graph.react("spri_after_exo", "SPRI purification", StepKind.CLEANUP,
                    ((treated, InputRole.TEMPLATE), (spri, InputRole.SELECTION)),
                    (purified, spri_waste), source=SI_LIBRARY)
        graph.mark_terminal(Terminal(spri_waste.id, Disposition.DISCARD,
            "SPRI supernatant; what each enzyme removes is the authors' stated intent "
            "(HinFI 'to digest primer dimers'), not an observed separation product."))
        first = purified
        v1_extra = ("v1_breaker", "break_v1_emulsion", "post_demulsification_spin", "clarify_droplets", "exonuclease_i", "hinfi", "exo_hinfi", "spri_beads",
                    "spri_after_exo", "spri_waste")
    def source_spri(key, material, label, *, companions=()):
        beads = graph.input(key + "_beads", "SPRI reagents for this cleanup", MaterialKind.SELECTION)
        recovered = graph.product(key + "_recovered", label, MaterialKind.MOLECULAR, state=material.state)
        excluded = graph.product(key + "_excluded", "Excluded SPRI fractions", MaterialKind.WASTE)
        graph.react(key, label, StepKind.CLEANUP,
                    ((material, InputRole.TEMPLATE),
                     *((companion, InputRole.TEMPLATE) for companion in companions),
                     (beads, InputRole.SELECTION)),
                    (recovered, excluded), source=SI_LIBRARY, changes_molecule=False)
        graph.discard(excluded, "Source SPRI workup; precise species recovery unassigned.")
        return recovered

    second_pol = graph.input("second_strand_polymerase", "second-strand polymerase",
                             MaterialKind.CATALYST)
    coding = Construct((*bead.state.segments, var("antisense cDNA", 19, "X", "r1")),
                       name="Representative barcoded cDNA coding strand")
    ds = graph.product("t7_templates", "double-stranded T7-bearing cDNA templates",
                       MaterialKind.MOLECULAR, state=ivt_template_view(coding))
    graph.react("second_strand", "Make the bead-borne T7 promoter double-stranded",
                StepKind.EXTENSION,
                ((first, InputRole.TEMPLATE), (second_pol, InputRole.CATALYST)), (ds,))
    if v1:
        ds = source_spri("double_strand_spri", ds, "SPRI-purify the double-stranded cDNA")
    t7 = graph.input("t7_polymerase", "T7 RNA polymerase", MaterialKind.CATALYST)
    arna = graph.product(
        "arna",
        "Released linearly amplified antisense RNA",
        MaterialKind.MOLECULAR,
        state=released_arna_view(Construct(ds.state.strands["top"].segs)))
    template_carryover = graph.product("ivt_template_carryover",
                                      "Co-present IVT DNA templates and unassigned carryover",
                                      MaterialKind.MOLECULAR, state=ds.state)
    graph.react("ivt", "Linearly amplify pooled cDNA by T7 transcription",
                StepKind.TRANSCRIPTION,
                ((ds, InputRole.TEMPLATE), (t7, InputRole.CATALYST)), (arna, template_carryover))

    if protocol != V1:
        graph.mark_terminal(Terminal(template_carryover.id, Disposition.UNRESOLVED,
                                     "This compatibility graph leaves post-IVT DNA fate open."))
    if protocol == V1:
        arna = source_spri("ivt_spri", arna, "SPRI-purify the IVT mixture directly (no DNase treatment)",
                           companions=(template_carryover,))
        selected_arna = graph.product("arna_after_qc", "aRNA stock after the BioAnalyzer allocation",
                                     MaterialKind.MOLECULAR, state=arna.state)
        qc = graph.product("arna_qc", "BioAnalyzer aRNA quality check", MaterialKind.QC)
        graph.react("allocate_arna_qc", "Allocate a separate BioAnalyzer aRNA sample",
                    StepKind.SPLIT, ((arna, InputRole.TEMPLATE),), (selected_arna, qc),
                    changes_molecule=False, source=SI_LIBRARY)
        analyzer = graph.input("arna_analyzer", "Agilent BioAnalyzer", MaterialKind.CONDITION,
                               source=SI_LIBRARY)
        checked = graph.product("arna_quality_readout", "Analytical aRNA quality readout",
                                MaterialKind.QC)
        graph.react("measure_arna", "Check the amplified RNA on the BioAnalyzer",
                    StepKind.GENERIC, ((qc, InputRole.TEMPLATE), (analyzer, InputRole.CONDITION)),
                    (checked,), changes_molecule=False, source=SI_LIBRARY)
        graph.mark_terminal(Terminal(checked.id, Disposition.QC, "Independent analytical material."))
        graph.declare_reviewed_scope((template_carryover.id, analyzer.id, "measure_arna"),
                                     SI_LIBRARY)
        fragmentation = graph.input("fragmentation_condition", "aRNA fragmentation condition",
                                    MaterialKind.CONDITION)
        # Supplemental Information "DNA-Library Preparation": SPRI, RNA fragmentation,
        # SPRI, SAP treatment (added before ligation), primer ligation, RT, enrichment PCR.
        fragment_view = Scene()
        fragment_view.strand("fragmented aRNA", v1_retained_rna_parts(),
                             label="representative PE1-bearing aRNA fragment")
        fragmented = graph.product("fragmented_arna", "fragmented antisense RNA",
                                   MaterialKind.MOLECULAR, source=boundary, state=fragment_view)
        graph.react("fragment", "Fragment the amplified antisense RNA",
                    StepKind.FRAGMENTATION,
                    ((selected_arna, InputRole.TEMPLATE), (fragmentation, InputRole.CONDITION)),
                    (fragmented,))
        fragmented = source_spri("fragment_spri", fragmented, "SPRI-purify fragmented aRNA before SAP")
        sap = graph.input("sap", "Shrimp Alkaline Phosphatase", MaterialKind.CATALYST,
                          source=SI_LIBRARY)
        dephos = graph.product("dephosphorylated_arna", "SAP-treated fragmented aRNA",
                               MaterialKind.MOLECULAR, source=SI_LIBRARY, state=fragmented.state)
        graph.react("sap_treatment",
                    "Treat with Shrimp Alkaline Phosphatase for 30 min before primer ligation "
                    "(purpose not stated)", StepKind.DEPHOSPHORYLATION,
                    ((fragmented, InputRole.TEMPLATE), (sap, InputRole.CATALYST)), (dephos,),
                    source=SI_LIBRARY)
        fragmented = dephos
        rlo = graph.input("rlo", "RNA ligation oligo " + V1_RLO_WRITTEN, MaterialKind.ADAPTER,
                          source=boundary, state=rlo_stock_scene())
        ligase = graph.input("rna_ligase", "RNA ligase", MaterialKind.CATALYST)
        ligated = graph.product("rlo_ligated_arna", "RLO-ligated aRNA fragments",
                                MaterialKind.MOLECULAR, source=boundary, state=v1_ligated_arna_scene(fragmented.state, rlo.state))
        graph.react("rlo_ligation", "Ligate the blocked RLO to fragmented aRNA",
                    StepKind.LIGATION,
                    ((fragmented, InputRole.TEMPLATE), (rlo, InputRole.STRUCTURAL),
                     (ligase, InputRole.CATALYST)), (ligated,),
                    geometry=AdapterLigationGeometry.known(
                        "single-strand", rlo_ligation_scene(fragmented.state, rlo.state),
                        statement="Cell 2015 Table S5 prints the RNA ligation oligo with a 5′ phosphate and a 3′ C3 spacer; the phosphate is the ligation donor for the aRNA 3′ end, and the C3 spacer blocks further ligation at the RLO 3′ end (blocking role inferred). The ligase and conditions follow the cited CEL-Seq/MARS-seq protocol and are not printed."))
        conversion_primer = graph.input("second_rt_primer", "2nd RT primer", MaterialKind.OLIGO,
                                        source=boundary,
                                        state=Construct([seg("2nd RT primer", V1_RT2, "r2")],
                                                        name="2nd RT primer"))
        converted = graph.product("second_cdna", "second-round cDNA", MaterialKind.MOLECULAR,
                                  source=boundary, state=v1_second_strand(ligated.state))
        graph.react("second_rt", "Reverse-transcribe from the ligated RLO",
                    StepKind.REVERSE_TRANSCRIPTION,
                    ((ligated, InputRole.TEMPLATE), (conversion_primer, InputRole.STRUCTURAL),
                     (rt, InputRole.CATALYST)), (converted,))
        pcr_template = converted
        reviewed_tail = ("double_strand_spri_beads", "double_strand_spri", "ivt_spri_beads", "ivt_spri",
                         "allocate_arna_qc", "arna_qc", "fragment_spri_beads", "fragment_spri",
                         "fragmentation_condition", "fragment", "sap", "sap_treatment",
                         "rlo", "rna_ligase",
                         "rlo_ligation", "second_rt_primer", "second_rt")
        primers = V1_PRIMERS
        lengths = V1_READ_LENGTHS
        uses = V1_READ_USES
    else:
        pe2n6 = graph.input("pe2_n6", "PE2-N6 random primer", MaterialKind.OLIGO)
        second_rt_view = Scene()
        second_rt_view.strand("second-strand synthesis product", [
            role("PE2-tagged sense cDNA; complete order unresolved"),
        ])
        converted = graph.product("sense_cdna", "PE2-tagged sense cDNA", MaterialKind.MOLECULAR,
                                  state=second_rt_view)
        graph.react("second_rt", "Random-prime aRNA with PE2-N6",
                    StepKind.REVERSE_TRANSCRIPTION,
                    ((arna, InputRole.TEMPLATE), (pe2n6, InputRole.STRUCTURAL),
                     (rt, InputRole.CATALYST)), (converted,))
        pcr_template = converted
        reviewed_tail = ("pe2_n6", "second_rt")
        primers = V2_PRIMERS
        lengths = {}
        uses = {"Read 1": "include", "Index 1 (i7)": "demultiplex",
                "Read 2": "extract"}
    forward = graph.input("pcr_forward", "P5 library PCR primer", MaterialKind.OLIGO,
                          source=boundary,
                          state=Construct([seg("P5", il.P5, "p5"),
                                           seg("PE1 anneal", V1_PCR1[len(il.P5):], "r1")],
                                          name="PCR enrichment primer 1") if v1 else None)
    reverse = graph.input("pcr_reverse",
                          "P7 library PCR primer (no sample index printed)"
                          if v1 else "indexed P7 library PCR primer",
                          MaterialKind.OLIGO, source=boundary,
                          state=Construct([seg("P7", il.P7, "p7"),
                                           seg("RT2 anneal", V1_PCR2[len(il.P7):], "r2")],
                                          name="PCR enrichment primer 2") if v1 else None)
    pcr_pol = graph.input("pcr_polymerase", "library PCR polymerase", MaterialKind.CATALYST)
    final = library(protocol)
    if v1:
        reference = pcr_template.state
        footprint = max(n for n in range(1, len(PE1) + 1) if V1_PCR1.endswith(PE1[:n]))
        first_extension = PrimerExtension(
            reference, forward.state, footprint,
            "The printed P5 primer lands on 16 copied PE1 bases of the representative second-RT "
            "strand, including one base shared with its P5 arm.")
        first_copy = first_extension.product("v1 PCR primer 1 extension")
        first_copy_view = Scene()
        first_copy_view.strand("primer 1 copy", list(first_copy), label=first_copy.name)
        copied = graph.product("first_library_copy", first_copy.name, MaterialKind.MOLECULAR,
                               state=first_copy_view, chemical_state=first_copy, source=boundary)
        graph.react("library_first_extension", "Extend primer 1 within the v1 enrichment PCR",
                    StepKind.EXTENSION,
                    ((pcr_template, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                     (pcr_pol, InputRole.CATALYST)), (copied,), geometry=first_extension)
        reverse_footprint = max(
            n for n in range(1, len(V1_RT2) + 2)
            if revcomp(V1_PCR2[-n:]) in first_copy.top()
        )
        opposite_extension = PrimerExtension(
            first_copy, reverse.state, reverse_footprint,
            "The printed P7 primer pairs with the complement of the retained RT2-derived interval.",
        )
        opposite_copy = opposite_extension.product("v1 PCR primer 2 extension")
        opposite_view = Scene()
        opposite_view.strand("primer 2 copy", list(opposite_copy), label=opposite_copy.name)
        opposite = graph.product("opposite_library_copy", opposite_copy.name,
                                 MaterialKind.MOLECULAR, state=opposite_view,
                                 chemical_state=opposite_copy, source=boundary)
        graph.react("library_opposite_extension", "Extend primer 2 on the first PCR copy",
                    StepKind.EXTENSION,
                    ((copied, InputRole.TEMPLATE), (reverse, InputRole.STRUCTURAL),
                     (pcr_pol, InputRole.CATALYST)), (opposite,), geometry=opposite_extension)
        completion_extension = PrimerExtension(
            opposite_copy, forward.state, footprint,
            "Primer 1 copies the previously added P7 tail on a later extension.",
        )
        completed_copy = completion_extension.product()
        indexed = Construct(
            [replace(part, top=part.top.upper()) for part in completed_copy],
            name="Representative inDrop v1 initialized PCR duplex",
        )
        if indexed.top().upper() != final.top().upper():
            raise ValueError("The traced inDrop v1 PCR copies must produce the modeled library")
        initialized = graph.product("initialized_library_duplex", indexed.name,
                                    MaterialKind.MOLECULAR, state=indexed,
                                    chemical_state=completed_copy, source=boundary, inferred=True)
        graph.react("library_complete_duplex", "Copy the P7 tail to complete the duplex",
                    StepKind.EXTENSION,
                    ((opposite, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                     (pcr_pol, InputRole.CATALYST)), (initialized,), geometry=completion_extension)
        pcr_template = initialized
        pcr_geometry = PCRGeometry.exact(
            indexed, PCRPrimer("P5 enrichment primer", V1_PCR1, footprint),
            PCRPrimer("P7 enrichment primer", V1_PCR2, reverse_footprint),
            statement="Both primers land inward on the representative initialized PCR duplex. "
                      "The shown initiating copies belong to the same enrichment program, "
                      "reported as 10–13 cycles in total. Native transcript boundaries "
                      "and barcode members are unassigned.",
        )
        reviewed_tail = (*reviewed_tail, "library_first_extension", "library_opposite_extension",
                         "library_complete_duplex")
    else:
        pcr_geometry = PCRGeometry.unavailable(
            pcr_template.state, reason="The pre-PCR IVT-conversion intermediate is not represented base-for-base.")
    out = graph.product("library", final.name, MaterialKind.LIBRARY, state=final,
                        source=boundary)
    graph.react("library_pcr", "Continue enrichment PCR on the initialized P5/P7 duplex" if protocol == V1 else
                "Add P5, P7 and sample index by enrichment PCR",
                StepKind.PCR,
                ((pcr_template, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (pcr_pol, InputRole.CATALYST)),
                (out,), geometry=pcr_geometry)
    sequencing_stock = out
    if protocol == V1:
        acquisition_source = "Klein et al. 2015 Supplemental Information, Sequencing and Data Filtering and Table S1."
        instrument = graph.input("reported_illumina_platforms", "Reported MiSeq, HiSeq 2500 or NextSeq acquisition",
                                 MaterialKind.CONDITION, source=acquisition_source)
        sequencing_stock = graph.product("illumina_library_stock", "Indexed inDrop v1 library presented for acquisition",
                                         MaterialKind.LIBRARY, state=out.state)
        graph.react("present_indrop_v1_library", "Present the v1 library for paired-end Illumina sequencing",
                    StepKind.GENERIC, ((out, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                    (sequencing_stock,), changes_molecule=False, source=acquisition_source)
        graph.declare_reviewed_scope(("reported_illumina_platforms", "present_indrop_v1_library",
                                      "illumina_library_stock"), acquisition_source)
    graph.sequence(sequencing_stock, SequencingPlan(
        library=final, primers=tuple(primers),
        acquired_roles=tuple(p.role for p in primers), read_lengths=lengths,
        read_uses=uses,
        limitation=("The v1 library is assembled from the Cell 2015 Table S5 oligos; Table S5"
                    " prints no sequencing primer, so canonical Illumina Read 1 and PE Read 2"
                    " primers are assumed from the library ends. No acquired cycle counts are"
                    " stated in the Cell 2015 article or its Supplemental Information."
                    if protocol == V1 else
                    "Acquired cycle counts are not stated in the inspected supplements.")))
    graph.declare_reviewed_scope((
        "bead_seed", "barcode_plate_oligos", "bead_polymerase", "bead_synthesis",
        "cells", "droplet_loading", "partition", "reverse_transcriptase",
        "reverse_transcription", *v1_extra, "second_strand_polymerase", "second_strand",
        "t7_polymerase", "ivt", *reviewed_tail, "pcr_forward", "pcr_reverse",
        "pcr_polymerase", "library_pcr", "library"), source)
    return graph.require_publishable()

