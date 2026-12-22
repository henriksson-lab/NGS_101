"""Molecular construct model for Drop-ChIP (Rotem et al., 2015)."""
from __future__ import annotations

import sys
from dataclasses import replace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from endprep import blunt_duplex_scene
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (DepositedReadLayout, Disposition, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)

# Representative row 1 from Supplementary Table 2.  Every other barcode adaptor has
# the same core and replaces the eight-base barcode and its reversed copy.
REPRESENTATIVE_ADAPTOR = (
    "TTAAGGGCTTTCGTATCCGGGGGACCTTAATTAAGGTGGGGGGGATACCTTTCGGGTTAA"
)
REPRESENTATIVE_BARCODE = "GGGCTTTC"
ADAPTOR_CORE = "GTATCCGGGGGACCTTAATTAAGGTGGGGGGGATAC"
END = "TTAA"

SC_PCR1 = "TAAGGTGGGGGGGATAC"
SC_PCR2 = "TAAGGTCCCCCGGATAC"
PACI = "TTAATTAA"
BCIVI = "GTATCC"
SAMPLE_INDEX_LABEL = "GGTCCAGA"
NEIGHBORING_SAMPLE_LABELS = {
    "SRR2078958": "11_GTATAACA",
    "SRR2078959": "12_TTCGCTGA",
    "SRR2078960": "17_GCACACGA",
}
NEIGHBORING_ARCHIVE = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=sra&id=1559255,1559254,1559253&retmode=xml"
)
MATCHED_ARCHIVE = DepositedReadLayout(
    "SRR2078957", (("Read 1", 60), ("Read 2", 60)),
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=1559252&retmode=xml",
)
PUBLISHED_REPRINT = "https://sites.duke.edu/deep/files/2015/12/5F8AB851-C99B-4726-BB56-B56E242C86C8.pdf"
QUICK_LIGASE_SOURCE = "https://www.neb.com/en-us/products/m2200-quick-ligation-kit"
SATIJA_INDEX_COMPARATOR = "https://www.nygenome.org/wp-content/uploads/nbt.3192.pdf#page=11"
BROAD_LIBRARY_PROTOCOL = (
    "https://web.archive.org/web/20200101223118id_/https://pubs.broadinstitute.org/drop-chip/molbio.php"
)
BROAD_ALIGNMENT_PROTOCOL = (
    "https://web.archive.org/web/20200101223110id_/"
    "https://pubs.broadinstitute.org/drop-chip/computational_analysis.php"
)
ALIGNMENT_TRIM_5P = 23
PCR_PRIMER_EXCEPTIONS: dict[str, str] = {}
# Rotem et al. and the archived Broad protocol name only "Illumina adapters" and
# "Illumina primers".  Technical read pairs in the matched run SRR2078957 carry the
# TruSeq stem and Read 2 arm, the eight-base GGTCCAGA label adjacent to it and a
# complete P7 complement (notes, 2026-12-19).  The adapter is therefore drawn as an
# inferred TruSeq-class Y adapter with that i7 label; the PCR primers as the outer
# P5/P7 enrichment primers (KAPA/Illumina P5 20-mer and P7 21-mer).  Standard vendor
# parts, inferred, 2026-12-20 rule; the exact Broad stock orders are not printed.
TRUSEQ_SOURCE = ("INFERRED standard Illumina TruSeq-class Y adapter (Illumina Adapter Sequences, "
                 "TruSeq Single Indexes), supported by TruSeq-arm technical read pairs carrying "
                 "GGTCCAGA in the matched run SRR2078957.")
PCR_PRIMER_SOURCE = ("INFERRED outer P5/P7 enrichment primers (Illumina P5 20-mer and P7 21-mer as "
                     "printed for the KAPA library primer mix); Rotem et al. name only Illumina primers.")
LIBRARY_P5_PRIMER = il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS[0]
LIBRARY_P7_PRIMER = il.KAPA_LIBRARY_QUANTIFICATION_PRIMERS[1]


def sample_index_segment() -> Segment:
    return _seg("i7 sample label", SAMPLE_INDEX_LABEL, "i7", inferred=True,
                feature=feature("sample_index", "sample_index", "fixed",
                                note="Read-backed GGTCCAGA label of the selected GSM1721793 library"))


def truseq_arms() -> tuple[tuple[Segment, ...], tuple[Segment, ...]]:
    """Inferred TruSeq-class universal and indexed adapter strands."""
    universal = (
        _seg("P5 terminus", il.P5, "p5", inferred=True),
        _seg("Read 1 arm", il.TRUSEQ_P5_FULL[len(il.P5):-13], "r1", inferred=True),
        _seg("universal paired core", il.TRUSEQ_P5_FULL[-13:-1], "r1", inferred=True),
        _seg("inferred adapter dT", "T", inferred=True),
    )
    indexed = (
        _seg("indexed paired core", il.CANONICAL_ARM_READ2[:12], "r2", inferred=True),
        _seg("Read 2 arm", il.CANONICAL_ARM_READ2[12:], "r2", inferred=True),
        sample_index_segment(),
        _seg("P7 complement", il.P7_RC, "p7", inferred=True),
    )
    return universal, indexed


def truseq_adapter_scene() -> Scene:
    universal, indexed = truseq_arms()
    scene = Scene()
    scene.strand("universal", list(universal), label="INFERRED TruSeq-class universal adapter strand")
    scene.anneal("indexed", list(indexed), to="universal",
                 pair=("indexed paired core", "universal paired core"), mod5="p",
                 unpaired=tuple(part.name for part in indexed[1:]),
                 label="INFERRED TruSeq-class indexed adapter strand")
    scene.overhang("universal", "inferred adapter dT", polarity="3-prime", owner="adapter", text="3′ dT")
    return scene


def _seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name=name, top=top, tag=tag, **kw)


def barcode_adaptor(barcode: str = REPRESENTATIVE_BARCODE) -> Construct:
    """One published 60-nt adaptor strand, with symmetry enforced by construction."""
    if len(barcode) != 8 or any(b not in "ACGT" for b in barcode):
        raise ValueError("Drop-ChIP barcode must be eight DNA bases")
    return Construct([
        _seg("left blunt end", END),
        _seg("barcode", barcode, "cbc",
             feature=feature("cell_barcode", "cell_barcode", "whitelist", whitelist="published Drop-ChIP adapter set")),
        _seg("left BciVI site", ADAPTOR_CORE[:6]),
        _seg("left G-rich loop", ADAPTOR_CORE[6:11]),
        _seg("central PacI interval", ADAPTOR_CORE[11:-11]),
        _seg("right G-rich loop", ADAPTOR_CORE[-11:-6]),
        _seg("right BciVI site", ADAPTOR_CORE[-6:]),
        _seg("reversed barcode", barcode[::-1], "cbc",
             feature=feature("cell_barcode", "cell_barcode", "whitelist", whitelist="published Drop-ChIP adapter set")),
        _seg("right blunt end", END),
    ], name="Drop-ChIP barcode adaptor")


def looped_barcode_duplex(top, *, label, paci_overhang=False) -> Scene:
    """Use Fig. S2A's G:G loops and compute the paired flanks."""
    bottom = [
        replace(part, top="GGGGG", inferred=True) if "G-rich loop" in part.name else part
        for part in complement_segments(top)
    ]
    if paci_overhang:
        tail = _seg("PacI 3′ overhang", PACI[3:5])
        top = [*top, tail]
        bottom.append(tail)
    sc = Scene()
    sc.strand("top", top, label=label)
    sc.anneal("bottom", bottom, to="top", pair=(bottom[-2 if paci_overhang else -1].name, top[0].name),
              unpaired=tuple(part.name for part in bottom if "G-rich loop" in part.name or part.name == "PacI 3′ overhang"),
              label=label)
    if paci_overhang:
        for strand in ("top", "bottom"):
            sc.overhang(strand, "PacI 3′ overhang", polarity="3-prime", owner="substrate")
    return sc


def adaptor_scene(barcode: str = REPRESENTATIVE_BARCODE) -> Scene:
    return looped_barcode_duplex(list(barcode_adaptor(barcode)), label="Source-printed G:G loops")


def repaired_nucleosomal_end() -> Scene:
    insert = Construct([_seg("repaired blunt nucleosomal end", "X" * 18, placeholder=True)])
    scene = blunt_duplex_scene(insert, label="End-repaired nucleosomal DNA")
    scene.ligation_end("top", insert.segments[0].name, kind="blunt",
                       owner="substrate", text="blunt repaired DNA end")
    return scene


def blunt_ligation_geometry(substrate: Scene, adapter: Scene) -> AdapterLigationGeometry:
    return AdapterLigationGeometry.known(
        "blunt", substrate, adapter,
        statement="The source specifies blunt ligation of the paired barcode adapter to "
                  "end-repaired nucleosomal DNA in the same droplet preparation.")


def blunt_ligated_fragment(barcode: str = REPRESENTATIVE_BARCODE) -> Construct:
    """Representative one of four ligation orientations: same top-strand orientation.

    Both adaptor/insert junctions are TTAA-to-genome blunt junctions.  The duplex itself
    is derived by Scene at render time rather than independently entered.
    """
    left = barcode_adaptor(barcode)
    right = barcode_adaptor(barcode)
    return Construct([
        *[_seg("left " + s.name, s.top, s.tag, placeholder=s.placeholder, feature=s.feature) for s in left],
        _seg("nucleosomal DNA", "XXXXXXXX...XXXXXXXX", placeholder=True),
        *[_seg("right " + s.name, s.top, s.tag, placeholder=s.placeholder, feature=s.feature) for s in right],
    ], name="blunt-ligated Drop-ChIP fragment")


def paci_product(barcode: str = REPRESENTATIVE_BARCODE) -> Construct:
    """Interval between the SC-PCR primers, inside the native PacI ends."""
    full = barcode_adaptor(barcode).top()
    site = full.index(PACI)
    # PacI cuts TTAAT^TAA.  The left molecule retains sequence after that top-strand cut;
    # at the right junction it retains the reciprocal prefix.
    left = full[site + 5:]
    right = full[:site + 3]
    if not left.startswith(SC_PCR1) or revcomp(SC_PCR2) not in right:
        raise ValueError("PacI product no longer exposes both published SC-PCR sites")
    if left != SC_PCR1 + barcode[::-1] + END \
            or right != END + barcode + revcomp(SC_PCR2):
        raise ValueError("PacI product no longer preserves the symmetric barcode junctions")
    return Construct([
        _seg("SC-PCR1 site", SC_PCR1),
        _seg("left barcode", barcode[::-1], "cbc",
             feature=feature("cell_barcode", "cell_barcode", "whitelist", whitelist="published Drop-ChIP adapter set")),
        _seg("left PacI half", END),
        _seg("nucleosomal DNA", "XXXXXXXX...XXXXXXXX", placeholder=True),
        _seg("right PacI half", END),
        _seg("right barcode", barcode, "cbc",
             feature=feature("cell_barcode", "cell_barcode", "whitelist", whitelist="published Drop-ChIP adapter set")),
        _seg("SC-PCR2 site'", revcomp(SC_PCR2)),
    ], name="PacI-trimmed Drop-ChIP fragment")


def native_paci_scene(interval: Construct) -> Scene:
    """The PacI-cut parents retain their unpaired G groups and two-base 3′ ends."""
    left, *body, right = interval.segments
    def split_primer(primer, side):
        return [
            _seg(side + " SC-PCR flank", primer.top[:6]),
            _seg(side + " G-rich loop", primer.top[6:11]),
            _seg(side + " SC-PCR inner bases", primer.top[11:]),
        ]
    return looped_barcode_duplex(
        [*split_primer(left, "left"), *body, *split_primer(right, "right")],
        label="PacI-cut native barcoded DNA", paci_overhang=True,
    )


def bcivi_product(barcode: str = REPRESENTATIVE_BARCODE) -> tuple[Scene, Construct]:
    """BciVI-cut insert, with a single 3'-A overhang at each end.

    The exact retained sequence is sliced from the symmetric adaptor constructor.  The
    right terminal A is explicit; the reciprocal bottom-strand A is derived as its own
    unpaired segment in the Scene.
    """
    full = barcode_adaptor(barcode).top()
    left_site = full.index(BCIVI)
    right_site = full.index(revcomp(BCIVI))
    left = full[right_site - 5:]       # GGGGGGGATAC · reversed barcode · TTAA
    right = full[:left_site + 12]      # TTAA · barcode · GTATCCGGGGGA
    if not right.endswith("A"):
        raise ValueError("BciVI right product must end in the published single-A overhang")
    paired = [
        _seg("left 11-nt constant", left[:11]),
        _seg("left barcode", left[11:19], "cbc",
             feature=feature("cell_barcode", "cell_barcode", "whitelist", whitelist="published Drop-ChIP adapter set")),
        _seg("left PacI half", left[19:]),
        _seg("nucleosomal DNA", "XXXXXXXX...XXXXXXXX", placeholder=True),
        _seg("right PacI half", right[:4]),
        _seg("right barcode", right[4:12], "cbc",
             feature=feature("cell_barcode", "cell_barcode", "whitelist", whitelist="published Drop-ChIP adapter set")),
        _seg("right 11-nt constant", right[12:-1]),
    ]
    product = Construct([*paired, _seg("right 3' A", right[-1])],
                        name="BciVI-cut Drop-ChIP insert")
    sc = Scene()
    sc.strand("top", list(product), label="BciVI product", mod5="P", mod3="OH")
    sc.anneal("bottom", [*complement_segments(paired), _seg("left 3' A", "A")],
              to="top", pair=(paired[0].name + "'", paired[0].name),
              label="BciVI product", unpaired=("left 3' A",), mod5="P", mod3="OH")
    sc.overhang("top", "right 3' A", polarity="3-prime", owner="substrate", text="3′-A")
    sc.overhang("bottom", "left 3' A", polarity="3-prime", owner="substrate", text="3′-A")
    return sc, product


def adapted_bcivi_scene(product):
    """Both strands after ligating the inferred TruSeq-class Y adapter at each end."""
    paired = list(product)[:-1]
    opposite = complement_segments(paired)
    tail = _seg("insert-derived dA", "A")
    universal, indexed = truseq_arms()
    top = [*universal, *paired, tail, *indexed]
    bottom = [*universal, *opposite, tail, *indexed]
    scene = Scene()
    scene.strand("top", top, label="INFERRED adapter-ligated strand")
    scene.anneal("bottom", bottom, to="top",
                 pair=(opposite[-1].name, paired[0].name), label="INFERRED opposite adapter-ligated strand",
                 unpaired=("P5 terminus", "Read 1 arm", "Read 2 arm", "i7 sample label", "P7 complement"))
    scene.junction("top", "inferred adapter dT", paired[0].name, "adapter dT to BciVI 5′ phosphate")
    scene.junction("top", tail.name, "indexed paired core", "insert dA to adapter 5′ phosphate")
    return scene


def inferred_final_library(barcode: str = REPRESENTATIVE_BARCODE, *,
                           retained_insert: Construct | None = None) -> Construct:
    """Inner Drop-ChIP architecture between inferred TruSeq-class adapter arms."""
    if retained_insert is None:
        _, cut_insert = bcivi_product(barcode)
        retained_insert = Construct((
            _seg("inferred adapter dT", "T", inferred=True),
            *cut_insert,
        ))
    # Inferred TruSeq-class arms (see TRUSEQ_SOURCE); the adapter dT is the first
    # retained-insert segment and the insert dA the last.
    universal, indexed = truseq_arms()
    return Construct([
        *universal[:-1],
        *retained_insert,
        *indexed,
    ], name="Drop-ChIP final library with inferred TruSeq-class arms")


def _validate_source_transcription() -> None:
    if barcode_adaptor().top() != REPRESENTATIVE_ADAPTOR:
        raise ValueError("representative adaptor no longer matches Supplementary Table 2")
    if barcode_adaptor().top().count(PACI) != 1:
        raise ValueError("barcode adaptor must contain one central PacI site")
    if barcode_adaptor().top().count(BCIVI) != 1 \
            or barcode_adaptor().top().count(revcomp(BCIVI)) != 1:
        raise ValueError("barcode adaptor must expose reciprocal BciVI sites")
    adaptor_scene().rows()
    native_paci_scene(paci_product()).rows()
    bcivi_product()[0].rows()


_validate_source_transcription()


def protocol_graph() -> ProtocolGraph:
    source = "Rotem et al., published Drop-ChIP Methods: " + PUBLISHED_REPRINT
    inferred_source = source + "; archived Broad Molecular Biology companion protocol: " + BROAD_LIBRARY_PROTOCOL
    graph = ProtocolGraph("Drop-ChIP", authority=source)
    dna = graph.input("nucleosomal_dna", "nucleosomal DNA fragments",
                      MaterialKind.BIOLOGICAL, primary=True)
    repair = graph.input("repair_enzymes", "DNA end-repair enzymes", MaterialKind.CATALYST)
    repaired = graph.product("repaired_dna", "blunt end-repaired nucleosomal DNA",
                             MaterialKind.MOLECULAR, state=repaired_nucleosomal_end())
    graph.react("end_repair", "End-repair nucleosomal DNA", StepKind.END_REPAIR,
                ((dna, InputRole.TEMPLATE), (repair, InputRole.CATALYST)), (repaired,))
    adapter_end = adaptor_scene()
    adapter_end.ligation_end("top", "left blunt end", kind="blunt", owner="adapter",
                             text="published TTAA blunt adapter end")
    adapter = graph.input("barcode_adapter", "published symmetric barcode adapter",
                          MaterialKind.ADAPTER, state=adapter_end)
    ligase = graph.input("ligase", "DNA ligase", MaterialKind.CATALYST)
    ligated_construct = blunt_ligated_fragment()
    ligated = graph.product("barcoded_fragments", ligated_construct.name,
                            MaterialKind.MOLECULAR,
                            state=looped_barcode_duplex(list(ligated_construct),
                                                        label="Native barcoded chromatin"))
    graph.react("barcode_ligation", "Blunt-ligate barcode adapters to both fragment ends",
                StepKind.LIGATION,
                ((repaired, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (ligated,), geometry=blunt_ligation_geometry(repaired.state, adapter.state))
    carrier = graph.input("carrier_chromatin", "Independent unlabeled K562 carrier chromatin",
                          MaterialKind.BIOLOGICAL, source=source)
    stopping_buffer = graph.input("ligation_stopping_buffer", "Drop-ChIP ligation stopping buffer",
                                  MaterialKind.CONDITION, source=source)
    stopped_emulsion = graph.product("stopped_ligation_emulsion",
                                     "Barcoded emulsion aliquot with ligation stopped and carrier present",
                                     MaterialKind.MOLECULAR, state=ligated.state)
    graph.react("stop_barcode_ligation", "Stop barcode ligation and add unlabeled carrier chromatin",
                StepKind.QUENCHING, ((ligated, InputRole.TEMPLATE),
                                    (stopping_buffer, InputRole.CONDITION),
                                    (carrier, InputRole.SPIKE_IN)),
                (stopped_emulsion,), changes_molecule=False, source=source)
    demulsifier = graph.input("demulsifier", "Demulsifier for separating the aqueous and oil phases",
                              MaterialKind.CONDITION, source=source)
    aqueous = graph.product("aqueous_chromatin", "Recovered aqueous barcoded and carrier chromatin",
                            MaterialKind.MOLECULAR, state=stopped_emulsion.state)
    oil = graph.product("removed_oil_phase", "Oil phase after emulsion separation", MaterialKind.WASTE)
    graph.react("recover_chromatin", "Break the emulsion and transfer the aqueous chromatin",
                StepKind.EXTRACTION, ((stopped_emulsion, InputRole.TEMPLATE),
                                      (demulsifier, InputRole.CONDITION)), (aqueous, oil), source=source)
    graph.discard(oil, "Remove the oil phase at extraction.")
    antibody = graph.input("h3k4me3_antibody", "Selected mouse H3K4me3 antibody, Millipore 07-473",
                           MaterialKind.SELECTION, source=source)
    protein_a = graph.input("protein_a_beads", "Protein A magnetic beads",
                            MaterialKind.SELECTION, source=source)
    captured = graph.product("chip_captured", "Barcoded H3K4me3-associated chromatin on ChIP beads",
                             MaterialKind.MOLECULAR, state=aqueous.state)
    unbound = graph.product("chip_washes", "Excluded supernatant and ChIP wash fractions",
                            MaterialKind.WASTE)
    graph.react("immunoprecipitate", "Select H3K4me3-associated chromatin on Protein A beads",
                StepKind.AFFINITY_CAPTURE,
                ((aqueous, InputRole.TEMPLATE), (antibody, InputRole.SELECTION),
                 (protein_a, InputRole.SELECTION)), (captured, unbound), source=source)
    graph.discard(unbound, "Excluded during antibody capture and washing.")
    paci = graph.input("paci", "PacI restriction enzyme", MaterialKind.CATALYST)
    trimmed_construct = paci_product()
    cut_parent = native_paci_scene(trimmed_construct)
    trimmed = graph.product("paci_trimmed", "PacI-cut barcoded chromatin still on ChIP beads",
                            MaterialKind.MOLECULAR, state=cut_parent)
    graph.react("paci_digest", "Cut adapter concatemers and outer halves on the ChIP beads",
                StepKind.DIGESTION,
                ((captured, InputRole.TEMPLATE), (paci, InputRole.CATALYST)), (trimmed,))
    release = graph.input("chromatin_elution_buffer", "Source 2× chromatin elution buffer",
                          MaterialKind.CONDITION, source=source)
    eluted = graph.product("eluted_chromatin", "Eluted barcoded chromatin", MaterialKind.MOLECULAR,
                           state=trimmed.state)
    graph.react("elute_chip", "Elute the PacI-cut chromatin", StepKind.EXTRACTION,
                ((trimmed, InputRole.TEMPLATE), (release, InputRole.CONDITION)), (eluted,),
                changes_molecule=False, source=source)
    rnase = graph.input("rnase", "Roche RNase for RNA contamination", MaterialKind.CATALYST, source=source)
    rnase_output = graph.product("rna_digested", "Barcoded chromatin after RNase treatment",
                                 MaterialKind.MOLECULAR, state=eluted.state)
    graph.react("digest_rna", "Hydrolyse contaminating RNA", StepKind.CHEMICAL_CONVERSION,
                ((eluted, InputRole.TEMPLATE), (rnase, InputRole.CATALYST)), (rnase_output,), source=source)
    proteinase = graph.input("proteinase_k", "Proteinase K for nucleosome removal",
                             MaterialKind.CATALYST, source=source)
    deproteinized = graph.product("deproteinized", "Barcoded DNA released from nucleosomes",
                                  MaterialKind.MOLECULAR, state=rnase_output.state)
    graph.react("deproteinize", "Remove nucleosomal proteins", StepKind.DEPROTEINIZATION,
                ((rnase_output, InputRole.TEMPLATE), (proteinase, InputRole.CATALYST)), (deproteinized,),
                source=source)
    pre_sc_beads = graph.input("pre_sc_ampure", "1.5× AMPure XP for the pre-PCR recovery",
                              MaterialKind.SELECTION, source=source)
    recovered = graph.product("recovered_dna", "Purified PacI-cut barcoded DNA",
                              MaterialKind.MOLECULAR, state=deproteinized.state,
                              chemical_state=Construct(deproteinized.state.strands["top"].segs))
    pre_sc_waste = graph.product("pre_sc_waste", "Excluded pre-PCR cleanup fraction", MaterialKind.WASTE)
    graph.react("recover_pre_sc_pcr", "Recover barcoded DNA by bead cleanup",
                StepKind.CLEANUP, ((deproteinized, InputRole.TEMPLATE), (pre_sc_beads, InputRole.SELECTION)),
                (recovered, pre_sc_waste), changes_molecule=False, source=source)
    graph.discard(pre_sc_waste, "Excluded by the published 1.5× AMPure cleanup.")
    sc1 = graph.input("sc_pcr1", "published SC-PCR1 primer", MaterialKind.OLIGO,
                      state=Construct([_seg("SC-PCR1", SC_PCR1)]), source=source)
    sc2 = graph.input("sc_pcr2", "published SC-PCR2 primer", MaterialKind.OLIGO,
                      state=Construct([_seg("SC-PCR2", SC_PCR2)]), source=source)
    polymerase = graph.input("polymerase", "Hercules Taq Enzyme as listed in Supplementary Table 1",
                             MaterialKind.CATALYST)
    heat = graph.input("sc_pcr_initial_heat", "Initial SC-PCR denaturation",
                       MaterialKind.CONDITION, source=source)
    parent_view = Scene()
    parent_view.strand("selected strand", recovered.chemical_state,
                       label="One native strand in the denatured SC-PCR mixture")
    template = graph.product("sc_pcr_single_strand", "Representative native SC-PCR strand",
                             MaterialKind.MOLECULAR, state=parent_view,
                             chemical_state=recovered.chemical_state, inferred=True)
    graph.react("denature_barcode", "Denature barcoded DNA at the start of SC-PCR",
                StepKind.THERMAL_TREATMENT, ((recovered, InputRole.TEMPLATE),
                                             (heat, InputRole.CONDITION)), (template,), source=source)
    first = PrimerExtension(template.chemical_state, sc2.state, len(SC_PCR2),
                            "SC-PCR2 matches the selected original strand, including its G-rich sequence.")
    first_copy = first.product("Representative first SC-PCR2 copy")
    first_scene = Scene()
    first_scene.strand("copy", first_copy, label=first_copy.name)
    copied = graph.product("first_sc_copy", first_copy.name, MaterialKind.MOLECULAR,
                           state=first_scene, inferred=True, chemical_state=first_copy)
    graph.react("copy_sc_pcr2", "INFERRED — SC-PCR2 copies one native orientation",
                StepKind.EXTENSION, ((template, InputRole.TEMPLATE), (sc2, InputRole.STRUCTURAL),
                                     (polymerase, InputRole.CATALYST)), (copied,),
                geometry=first, source=source)
    second = PrimerExtension(copied.chemical_state, sc1.state, len(SC_PCR1),
                             "SC-PCR1 matches the complementary site created in the first copy.")
    second_copy = second.product("Representative fully paired SC-PCR product")
    if second_copy.top() != trimmed_construct.top():
        raise ValueError("This representative founding pair must preserve the PCR-bounded interval")
    amplified_duplex = Scene.duplex(list(trimmed_construct), label="PCR-copied barcoded DNA")
    founder = graph.product("sc_pcr_founder", "Representative paired SC-PCR founder",
                            MaterialKind.MOLECULAR, state=amplified_duplex, inferred=True,
                            chemical_state=second_copy)
    graph.react("copy_sc_pcr1", "INFERRED — SC-PCR1 copies the SC-PCR2 daughter",
                StepKind.EXTENSION, ((copied, InputRole.TEMPLATE), (sc1, InputRole.STRUCTURAL),
                                     (polymerase, InputRole.CATALYST)), (founder,),
                geometry=second, source=source)
    amplified = graph.product("sc_amplicon", "SC-PCR-amplified barcode-labelled fragment",
                              MaterialKind.MOLECULAR, state=founder.state)
    sc_program = graph.input("sc_pcr_program", "14 SC-PCR cycles", MaterialKind.CONDITION, source=source)
    graph.react("sc_pcr", "Continue the SC-PCR",
                StepKind.PCR,
                ((founder, InputRole.TEMPLATE), (sc1, InputRole.STRUCTURAL),
                 (sc2, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (sc_program, InputRole.CONDITION)), (amplified,),
                geometry=PCRGeometry.exact(
                    second_copy, PCRPrimer("SC-PCR1", SC_PCR1, 17),
                    PCRPrimer("SC-PCR2", SC_PCR2, 17),
                    statement="The copied duplex now contains both exact inward primer sites."))
    sc_pcr_beads = graph.input("sc_pcr_ampure", "AMPure XP for the 1.1× post-SC-PCR recovery",
                               MaterialKind.SELECTION, source=source)
    clean_amplicon = graph.product("clean_sc_amplicon", "Purified SC-PCR barcode-labelled fragment",
                                   MaterialKind.MOLECULAR, state=amplified.state)
    sc_pcr_cleanup_loss = graph.product("sc_pcr_cleanup_loss", "Excluded post-SC-PCR cleanup fraction",
                                        MaterialKind.WASTE)
    graph.react("clean_sc_pcr", "Recover the SC-PCR product with AMPure XP",
                StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (sc_pcr_beads, InputRole.SELECTION)),
                (clean_amplicon, sc_pcr_cleanup_loss), changes_molecule=False, source=source)
    graph.discard(sc_pcr_cleanup_loss, "Excluded by the published post-SC-PCR cleanup.")
    phosphatase = graph.input("phosphatase", "Antarctic Phosphatase", MaterialKind.CATALYST)
    dephosphorylated_state = Scene()
    dephosphorylated_state.strand("top", trimmed_construct.segments,
                                  label="Dephosphorylated SC-PCR DNA", mod5="OH", mod3="OH")
    anchor = trimmed_construct.segments[0].name
    dephosphorylated_state.anneal("bottom", complement_segments(trimmed_construct.segments),
                                  to="top", pair=(anchor + "'", anchor), mod5="OH", mod3="OH")
    dephosphorylated = graph.product("dephosphorylated", "SC-PCR DNA with background 5-prime phosphates removed",
                                    MaterialKind.MOLECULAR, state=dephosphorylated_state)
    graph.react("dephosphorylate", "Dephosphorylate SC-PCR products before BciVI", StepKind.DEPHOSPHORYLATION,
                ((clean_amplicon, InputRole.TEMPLATE), (phosphatase, InputRole.CATALYST)), (dephosphorylated,))
    phosphatase_beads = graph.input("phosphatase_ampure", "1.1× AMPure XP for the dephosphorylated DNA",
                                   MaterialKind.SELECTION, source=source)
    cleaned_phosphatase = graph.product("cleaned_phosphatase", "Purified dephosphorylated SC-PCR DNA",
                                      MaterialKind.MOLECULAR, state=dephosphorylated.state, source=source)
    phosphatase_waste = graph.product("phosphatase_cleanup_waste", "Excluded post-phosphatase material",
                                    MaterialKind.WASTE, source=source)
    graph.react("clean_phosphatase", "Recover the dephosphorylated DNA before BciVI",
                StepKind.CLEANUP,
                ((dephosphorylated, InputRole.TEMPLATE), (phosphatase_beads, InputRole.SELECTION)),
                (cleaned_phosphatase, phosphatase_waste), changes_molecule=False, source=source)
    graph.discard(phosphatase_waste, "Excluded by the published post-phosphatase cleanup.")
    graph.declare_reviewed_scope((phosphatase_beads.id, "clean_phosphatase"), source)
    bcivi = graph.input("bcivi", "BciVI type-IIS restriction enzyme", MaterialKind.CATALYST)
    bcivi_scene, bcivi_construct = bcivi_product()
    da_insert = graph.product("da_insert", bcivi_construct.name, MaterialKind.MOLECULAR,
                              state=bcivi_scene)
    graph.react("bcivi_digest", "Remove SC-PCR ends and expose 3′-A overhangs with BciVI",
                StepKind.DIGESTION,
                ((cleaned_phosphatase, InputRole.TEMPLATE), (bcivi, InputRole.CATALYST)), (da_insert,))
    bcivi_beads = graph.input("bcivi_ampure", "1.1× AMPure XP for BciVI-treated DNA",
                             MaterialKind.SELECTION, source=source)
    recovered_bcivi = graph.product("recovered_bcivi", "Recovered BciVI-treated barcode-bearing DNA",
                                    MaterialKind.MOLECULAR, state=da_insert.state)
    bcivi_waste = graph.product("bcivi_cleanup_waste", "Excluded BciVI cleanup fraction",
                                 MaterialKind.WASTE)
    graph.react("clean_bcivi", "Bead-purify the BciVI-treated DNA before adapter ligation",
                StepKind.CLEANUP, ((da_insert, InputRole.TEMPLATE), (bcivi_beads, InputRole.SELECTION)),
                (recovered_bcivi, bcivi_waste), changes_molecule=False, source=source)
    graph.discard(bcivi_waste, "The excluded fraction is removed during AMPure cleanup.")
    evaporation = graph.input("ligation_concentration", "Evaporate to the reported 4 µL DNA volume",
                              MaterialKind.CONDITION, source=source)
    concentrated = graph.product("concentrated_bcivi", "Concentrated BciVI-treated ligation input",
                                 MaterialKind.MOLECULAR, state=recovered_bcivi.state)
    graph.react("concentrate_bcivi", "Concentrate the recovered DNA by evaporation",
                StepKind.GENERIC, ((recovered_bcivi, InputRole.TEMPLATE),
                                   (evaporation, InputRole.CONDITION)),
                (concentrated,), changes_molecule=False, source=source)
    quick_ligase = graph.input("illumina_quick_ligase", "NEB Quick Ligase for Illumina adapter ligation",
                               MaterialKind.CATALYST, source=source)
    graph.declare_reviewed_scope(
        (bcivi_beads.id, "clean_bcivi", evaporation.id, "concentrate_bcivi", quick_ligase.id),
        source)
    illumina_adapter = graph.input("illumina_adapter", "INFERRED TruSeq-class Illumina Y adapter with the GGTCCAGA i7 label",
                                   MaterialKind.ADAPTER, inferred=True, state=truseq_adapter_scene(),
                                   source=inferred_source + "; " + TRUSEQ_SOURCE)
    precursor = graph.product("adapter_ligated", "Illumina-adapter-ligated Drop-ChIP insert",
                              MaterialKind.MOLECULAR, state=adapted_bcivi_scene(bcivi_construct),
                              inferred=True, source=inferred_source)
    graph.react("illumina_ligation", "INFERRED — ligate compatible Illumina adapters to the BciVI product",
                StepKind.LIGATION,
                ((concentrated, InputRole.TEMPLATE), (illumina_adapter, InputRole.STRUCTURAL),
                 (quick_ligase, InputRole.CATALYST)), (precursor,),
                geometry=AdapterLigationGeometry.known(
                    "cohesive", concentrated.state, illumina_adapter.state,
                    statement="BciVI exposes new 5′ phosphates and an opposed 3′ dA pair. "
                              "The inferred TruSeq-class adapter's 3′ dT pairs with each dA; its "
                              "5′-phosphorylated indexed strand seals the reciprocal nick. "
                              f"NEB Quick Ligation Kit substrate key: {QUICK_LIGASE_SOURCE}"),
                source=inferred_source)
    paci_cleanup = graph.input("paci_ampure", "0.7× AMPure XP cleanup around repeat PacI",
                               MaterialKind.SELECTION, source=source)
    prepared_for_paci = graph.product("prepared_for_repeat_paci", "Bead-cleaned ligation mixture",
                                      MaterialKind.MOLECULAR, state=precursor.state, inferred=True)
    pre_paci_waste = graph.product("pre_paci_cleanup_waste", "Excluded pre-PacI cleanup material",
                                   MaterialKind.WASTE)
    graph.react("cleanup_before_repeat_paci", "Bead-purify the adapter ligation before repeat PacI",
                StepKind.CLEANUP, ((precursor, InputRole.TEMPLATE), (paci_cleanup, InputRole.SELECTION)),
                (prepared_for_paci, pre_paci_waste), changes_molecule=False, source=source)
    graph.discard(pre_paci_waste, "Excluded by the first 0.7× cleanup.")
    possible_digest = Scene()
    possible_digest.strand("PacI cleavage products", [
        Segment("Unknown concatemer-derived material", "XXXXXXXX", placeholder=True)
    ], label="Possible cleaved concatemer population; overlap with the kept fraction is open")
    final_paci = graph.product(
        "final_paci", "Adapter-ligated DNA and possible concatemer fragments after repeat PacI",
        MaterialKind.MOLECULAR, state=(*prepared_for_paci.state.rows(), *possible_digest.rows()),
        chemical_state=Construct(prepared_for_paci.state.strands["top"].segs).slice(
            "inferred adapter dT", "insert-derived dA"),
        inferred=True, source=inferred_source,
    )
    graph.react("repeat_paci", "Repeat PacI digestion after Illumina adapter ligation", StepKind.DIGESTION,
                ((prepared_for_paci, InputRole.TEMPLATE), (paci, InputRole.CATALYST)), (final_paci,))
    cleaned_paci = graph.product("cleaned_post_paci", "Bead-cleaned repeat PacI eluate for final PCR",
                                 MaterialKind.MOLECULAR, state=final_paci.state,
                                 chemical_state=final_paci.chemical_state, inferred=True)
    post_paci_waste = graph.product("post_paci_cleanup_waste", "Excluded post-PacI cleanup material",
                                    MaterialKind.WASTE)
    graph.react("cleanup_after_repeat_paci", "Bead-purify the repeated PacI digest before final PCR",
                StepKind.CLEANUP, ((final_paci, InputRole.TEMPLATE), (paci_cleanup, InputRole.SELECTION)),
                (cleaned_paci, post_paci_waste), changes_molecule=False, source=source)
    graph.discard(post_paci_waste, "Excluded by the second 0.7× cleanup.")
    library_primers = graph.input("library_primers", "Illumina PCR primer supply named by the source",
                                  MaterialKind.OLIGO, source=source,
                                  chemical_state={"input_class": "primer supply",
                                                  "scope": "The preserved post-PacI eluate supplies the DNA template."})
    library_forward = graph.product("library_forward", "INFERRED P5 enrichment primer",
                                    MaterialKind.OLIGO, inferred=True, source=PCR_PRIMER_SOURCE,
                                    state=Construct([_seg("P5 enrichment primer", LIBRARY_P5_PRIMER, "p5", inferred=True)]))
    library_reverse = graph.product("library_reverse", "INFERRED P7 enrichment primer",
                                    MaterialKind.OLIGO, inferred=True, source=PCR_PRIMER_SOURCE,
                                    state=Construct([_seg("P7 enrichment primer", LIBRARY_P7_PRIMER, "p7", inferred=True)]))
    graph.react("library_primer_components", "Identify two inferred primer roles in the supplied preparation",
                StepKind.GENERIC, ((library_primers, InputRole.TEMPLATE),),
                (library_forward, library_reverse), changes_molecule=False, source=inferred_source)
    library_mix = graph.input("library_master_mix", "12.5 µL PfuUltra II Hotstart PCR Master Mix for library PCR",
                              MaterialKind.MOLECULAR, source=source)
    library_pol = graph.product("library_polymerase", "Polymerase in the supplied master mix",
                                MaterialKind.CATALYST)
    other_components = graph.product("library_mix_components", "Other components of the same master mix",
                                     MaterialKind.MOLECULAR)
    graph.react("library_mix_inventory", "Identify co-present library PCR mix contributions",
                StepKind.GENERIC, ((library_mix, InputRole.TEMPLATE),),
                (library_pol, other_components), changes_molecule=False, source=source)
    pcr_conditions = graph.input(
        "library_thermal_program", "25 µL PCR; 14 cycles after initial denaturation; 55 °C annealing",
        MaterialKind.CONDITION, source=source,
    )
    graph.declare_reviewed_scope(("library_master_mix", "library_mix_inventory", pcr_conditions.id), source)
    final = inferred_final_library(retained_insert=cleaned_paci.chemical_state)
    library = graph.product("library", final.name, MaterialKind.LIBRARY, state=final,
                            inferred=True, source=inferred_source)
    post_pcr = graph.product("completed_pcr", "Amplified Drop-ChIP library before final cleanup",
                             MaterialKind.MOLECULAR, state=final, inferred=True, source=inferred_source)
    graph.react("library_pcr", "PCR-complete the Illumina library", StepKind.PCR,
                ((cleaned_paci, InputRole.TEMPLATE), (library_forward, InputRole.STRUCTURAL),
                 (library_reverse, InputRole.STRUCTURAL), (library_pol, InputRole.CATALYST),
                 (other_components, InputRole.STRUCTURAL), (pcr_conditions, InputRole.CONDITION)), (post_pcr,),
                geometry=PCRGeometry.exact(
                    Construct(prepared_for_paci.state.strands["top"].segs, "adapter-ligated strand"),
                    PCRPrimer("INFERRED P5 enrichment primer", LIBRARY_P5_PRIMER, inferred=True),
                    PCRPrimer("INFERRED P7 enrichment primer", LIBRARY_P7_PRIMER, inferred=True),
                    statement="INFERRED — outer P5 and P7 primers bind the adapter termini, so only "
                              "molecules carrying both adapter arms are amplified."),
                source=inferred_source)
    final_beads = graph.input("final_ampure", "Final 0.7× AMPure XP cleanup", MaterialKind.SELECTION, source=source)
    eluate = graph.product("final_eluate", "Recovered Drop-ChIP library before measuring DNA content",
                           MaterialKind.MOLECULAR, state=final, inferred=True, source=inferred_source)
    removed = graph.product("final_cleanup_waste", "Final bead-cleanup excluded fraction", MaterialKind.WASTE)
    graph.react("clean_final_pcr", "Bead-purify the completed Drop-ChIP library", StepKind.CLEANUP,
                ((post_pcr, InputRole.TEMPLATE), (final_beads, InputRole.SELECTION)), (eluate, removed),
                changes_molecule=False, source=source)
    graph.discard(removed, "Excluded by the published final AMPure cleanup.")
    sample = graph.product("dna_content_sample", "Inferred analytical aliquot for DNA measurement",
                           MaterialKind.QC, state=final, inferred=True, source=source)
    retained = graph.product("retained_after_qc_allocation", "Recovered library retained for loading",
                             MaterialKind.LIBRARY, state=final, source=source)
    graph.react("allocate_dna_content_sample", "Retain the library and take an aliquot for DNA measurement",
                StepKind.SPLIT, ((eluate, InputRole.TEMPLATE),), (retained, sample),
                changes_molecule=False, source=source)
    qc_result = graph.product("dna_content_measurement", "Measured DNA content", MaterialKind.CONDITION,
                              source=source)
    assayed = graph.product("assayed_dna_content_sample", "Analytical material used for DNA measurement",
                            MaterialKind.QC, source=source)
    graph.react("measure_dna_content", "Measure DNA content before sequencing", StepKind.GENERIC,
                ((sample, InputRole.TEMPLATE),), (assayed, qc_result), changes_molecule=False,
                source=source, reason="The paper leaves the assay and aliquot amount open.")
    graph.mark_terminal(Terminal(assayed.id, Disposition.QC, "Used for DNA content measurement."))
    load_source = "Rotem et al., Results and Online Methods, Library preparation and Sequencing; matched SRX1073795."
    instrument = graph.input("matched_hiseq_2500", "Illumina HiSeq 2500 for the selected sample",
                             MaterialKind.CONDITION, source=load_source)
    graph.react("load_hiseq", "Carry the retained library to HiSeq 2500 after DNA measurement",
                StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (qc_result, InputRole.CONDITION),
                                   (instrument, InputRole.CONDITION)), (library,),
                changes_molecule=False, source=load_source)
    graph.declare_reviewed_scope((sample.id, retained.id, qc_result.id, assayed.id, "measure_dna_content"), source)
    graph.declare_reviewed_scope((instrument.id, "load_hiseq"), load_source)
    graph.sequence(library, SequencingPlan(
        library=final, primers=(sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"]),
        unassigned_roles=("Index 1 (i7)",),
        limitation="The 11 dark cycles are inferred to pass the constant immediately upstream of the first called Read 1 base. "
                   "The outer adapter and PCR primers are inferred TruSeq-class parts; the source prints neither, nor the full instrument cycle mask.",
        acquired_roles=("Read 1", "Read 2"),
        read_lengths={"Read 1": 60, "Read 2": 60},
        deposited_reads=(MATCHED_ARCHIVE,),
        read_uses={"Read 1": "extract_then_include", "Read 2": "extract_then_include"}))
    graph.declare_reviewed_scope((
        "carrier_chromatin", "ligation_stopping_buffer", "stop_barcode_ligation",
        "demulsifier", "recover_chromatin", "h3k4me3_antibody",
        "protein_a_beads", "immunoprecipitate", "chromatin_elution_buffer", "elute_chip",
        "rnase", "digest_rna", "proteinase_k", "deproteinize", "pre_sc_ampure", "recover_pre_sc_pcr",
        "sc_pcr_initial_heat", "denature_barcode", "copy_sc_pcr2", "copy_sc_pcr1", "phosphatase", "dephosphorylate", "paci_ampure", "cleanup_before_repeat_paci", "repeat_paci",
        "cleanup_after_repeat_paci", "nucleosomal_dna", "repair_enzymes", "end_repair", "barcode_adapter",
        "ligase", "barcode_ligation", "paci", "paci_digest", "sc_pcr1",
        "sc_pcr2", "polymerase", "sc_pcr_program", "sc_pcr", "sc_pcr_ampure", "clean_sc_pcr", "bcivi", "bcivi_digest",
        "illumina_adapter", "illumina_ligation", "library_primers", "library_primer_components",
        "library_forward", "library_reverse", "library_polymerase", "library_pcr",
        "final_ampure", "clean_final_pcr", "allocate_dna_content_sample", "library"), source)
    return graph.require_publishable()
