"""Pixelgen Proximity Network Assay (PNA) / Proxiome kit v2 chemistry."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment, feature, revcomp
from circular import CircularizationGeometry
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceClaim, SourceDiscrepancy, StepKind, Terminal)
from protocol_model import molecule, role
import illumina
import nextera
import seqprimers as sp
from proximity_topology import ProximityNetworkTopology


TITLE = "PNA — Pixelgen Proximity Network Assay"
NOTES = "01_pna.html"
PAPER = "https://doi.org/10.1038/s41592-026-03318-0"
MANUAL = "https://www.pixelgen.com/user-manual-v2/"
SOURCE = (
    f'Defining source: <a href="{PAPER}">'
    'Karlsson et al., <i>Nature Methods</i> (2026)</a>, Proxiome Immuno 155 v1.0; '
    '<a href="https://www.pixelgen.com/user-manual-v2/">Pixelgen Proxiome Kit v2 manual</a>; '
    '<a href="https://github.com/PixelgenTechnologies/pixelator">Pixelator assay definitions</a>; '
    '<a href="https://patents.google.com/patent/WO2025158200A1/en">related Pixelgen patent WO2025158200A1</a>.'
)
SUMMARY = (
    "Two oligo-conjugate types are placed on each antibody target. Padlock gap-fill and "
    "rolling-circle amplification turn every bound antibody into a repeated, addressable "
    "node; a linker spanning neighboring type-1 and type-2 RCA products is then filled and "
    "ligated into a paired UMI–protein-ID sequencing molecule."
)
CAVEAT = (
    "The article establishes the linkage mechanism. The v2 manual establishes the displayed commercial preparation and index windows. Pixelator publishes "
    "the Proxiome v2 internal amplicon schema, both fixed linker-binding sequences and PID "
    "panels, so those regions are drawn base by base. The PCR handles, primers and flow-cell "
    "ends are inferred standard Illumina sequences. Pixelgen does not publish the padlock or "
    "antibody-conjugate oligo sequences, and its patent examples are not assumed to match the kit."
)

UMI1 = feature("pna.umi1", "umi", "random", group="pna-link", part="type-1")
UMI2 = feature("pna.umi2", "umi", "random", group="pna-link", part="type-2")
PID1 = feature("pna.pid1", "feature_barcode", "whitelist", group="pna-link",
               part="type-1", whitelist="Pixelgen Proxiome v2 panel")
PID2 = feature("pna.pid2", "feature_barcode", "whitelist", group="pna-link",
               part="type-2", whitelist="Pixelgen Proxiome v2 panel")
I7 = feature("pna.i7", "sample_index", "whitelist", group="pna-udi", part="i7",
             whitelist="Pixelgen UM002 Appendix 3")
I5 = feature("pna.i5", "sample_index", "whitelist", group="pna-udi", part="i5",
             whitelist="Pixelgen UM002 Appendix 3")
UEI = feature("pna.uei", "umi", "random", group="pna-link", part="event")


def seg(name, token, tag=None, *, molecular_feature=None):
    return Segment(name, token, tag, placeholder=True, feature=molecular_feature)


AMPLICON_SEGMENTS = (
    Segment("type-1 UMI", "N" * 28, "umi", feature=UMI1),
    Segment("type-1 protein ID", "N" * 10, "cbc", feature=PID1),
    Segment("type-1 linker-binding site", "CAAGTGACGCTGGTCAAACACTCATGTC", "ad"),
    Segment("unique event identifier", "N" * 15, "umi", feature=UEI),
    Segment("type-2 linker-binding site", "CGCTTAGATGTCGG", "ad"),
    Segment("type-2 protein ID", "N" * 10, "cbc", feature=PID2),
    Segment("type-2 UMI", "N" * 28, "umi", feature=UMI2),
)
INTERNAL_AMPLICON = Construct(AMPLICON_SEGMENTS, name="Proxiome v2 internal amplicon")
TYPE1_LINKER_SITE = next(s.top for s in AMPLICON_SEGMENTS
                         if s.name == "type-1 linker-binding site")
TYPE2_LINKER_SITE = next(s.top for s in AMPLICON_SEGMENTS
                         if s.name == "type-2 linker-binding site")
LINK_TOPOLOGY_PANELS = ProximityNetworkTopology(
    TYPE1_LINKER_SITE, TYPE2_LINKER_SITE, len(AMPLICON_SEGMENTS[3])).panels()

# The paper datasets were made with the earlier UM001 / Proxiome v1 chemistry. Pixelator's
# v1 definition and the released FASTQs agree on the longer fixed linker-binding regions.
PAPER_V1_AMPLICON = Construct((
    Segment("type-1 UMI", "N" * 28, "umi", feature=UMI1),
    Segment("type-1 protein ID", "N" * 10, "cbc", feature=PID1),
    Segment("type-1 linker-binding site", "CAAGTGACGCTGGGCATTCAAACACTCATGTC", "ad"),
    Segment("unique event identifier", "N" * 15, "umi", feature=UEI),
    Segment("type-2 linker-binding site", "GCTTCGCTTAGATGTCGG", "ad"),
    Segment("type-2 protein ID", "N" * 10, "cbc", feature=PID2),
    Segment("type-2 UMI", "N" * 28, "umi", feature=UMI2),
), name="paper-era Proxiome v1 internal amplicon")
# Standard Illumina components, INFERRED from UM002 Figure 2b (TruSeq R1 / Nextera R2 handle
# families flank the link) and the kit named by the manual. The kit's own IP086 / PCR Index
# Primer orders are not printed, so these bases are the canonical vendor sequences, not a
# study-specific assignment. P5 ends in ACAC, which the TruSeq Read 1 primer shares.
TRUSEQ_R1_TAIL = illumina.TRUSEQ_READ1[4:]                     # after the P5 ...CTACAC
NEXTERA_R2_SIDE = nextera.ME_RC + nextera.S7_RC                # top-strand view of the N7 arm
LINK_WITH_HANDLES = (
    Segment("TruSeq R1 handle (inferred)", TRUSEQ_R1_TAIL, "r1", inferred=True),
    *AMPLICON_SEGMENTS,
    Segment("Nextera R2 handle (inferred)", NEXTERA_R2_SIDE, "r2", inferred=True),
)
PREAMP_LIBRARY = Construct(LINK_WITH_HANDLES, name="pre-amplified proximity-link duplex")


def released_link_scene():
    """One released proximity-link strand, as depicted in UM002 Figure 2b."""
    scene = Scene()
    scene.strand("released proximity link", LINK_WITH_HANDLES,
                 label="Selected continuous proximity-link strand before pre-amplification")
    return scene


FINAL_LIBRARY = Construct([
    Segment("P5 flow-cell end (inferred)", illumina.P5, "p5", inferred=True),
    seg("8-nt i5 sample index", "N" * 8, "cbc", molecular_feature=I5),
    Segment("Read 1 primer 5′ ACAC (inferred, from the i5 primer)", illumina.TRUSEQ_READ1[:4], "r1",
            inferred=True),
    Segment("TruSeq Read 1 handle (inferred)", TRUSEQ_R1_TAIL, "r1", inferred=True),
    *AMPLICON_SEGMENTS,
    Segment("Nextera Read 2 handle (inferred)", NEXTERA_R2_SIDE, "r2", inferred=True),
    seg("8-nt i7 sample index", "N" * 8, "cbc", molecular_feature=I7),
    Segment("P7 flow-cell end (inferred)", illumina.P7_RC, "p7", inferred=True),
], name="PNA proximity-link library")

SEQ_PRIMERS = ()
FINAL_CAPTION = (
    "Commercial v2 indexed library. The 133-nt internal amplicon comes from Pixelator's "
    "v2 schema. UM002 Figure 2b identifies the flanking families, and Step 6.1 gives a "
    "271-bp product. The Illumina P5, TruSeq Read 1, Nextera Read 2 and P7 intervals are "
    "inferred canonical vendor sequences (they sum to 269 bp, 2 short of the manual's 271 bp); "
    "Pixelgen does not print its own primer orders."
)
PRIMER1_INDEX_WINDOWS = ("TTCTCCAA", "TTGTGGAA", "TTCCACAA")
# Inferred standard Illumina primers (2026-12-20 vendor-chemistry rule).  UM002 Figure 2b
# places TruSeq R1 and Nextera R2 handle families on the released link; Pixelgen does not
# print the IP086 or PCR Index Primer orders.  Pre-amplification is drawn with primers equal
# to the two handles; the indexing primers are the standard dual-index forms that add P5 +
# i5 + the Read 1 primer's ACAC on one side and P7 + i7 onto the Nextera S7 entry on the
# other.  Table A6 prints the index windows, so they stay N8 here for the selected well.
PREAMP_R1_PRIMER = Construct([Segment("TruSeq R1 handle primer (inferred)", TRUSEQ_R1_TAIL, "r1",
                                      inferred=True)], name="pre-amp R1-handle primer (inferred)")
PREAMP_R2_PRIMER = Construct([Segment("Nextera R2 handle primer (inferred)", revcomp(NEXTERA_R2_SIDE),
                                      "r2", inferred=True)], name="pre-amp R2-handle primer (inferred)")
I5_INDEX_PRIMER = Construct([
    Segment("P5 (inferred)", illumina.P5, "p5", inferred=True),
    Segment("i5 index window (Table A6)", "N" * 8, "cbc", feature=I5),
    Segment("Read 1 site (inferred)", illumina.TRUSEQ_READ1, "r1", inferred=True),
], name="i5 index primer, standard dual-index form (inferred)")
I7_INDEX_PRIMER = Construct([
    Segment("P7 (inferred)", illumina.P7, "p7", inferred=True),
    Segment("i7 index window (Table A6)", "N" * 8, "cbc", feature=I7),
    Segment("Nextera S7 entry (inferred)", nextera.S7, "r2", inferred=True),
], name="i7 index primer, Nextera N7 form (inferred)")
PAPER_V1_REFERENCE = (
    "Historical Proxiome v1 internal amplicon",
    PAPER_V1_AMPLICON,
    "The final article names Proxiome Immuno 155 v1.0. Pixelator's Proxiome v1 "
    "reference has a 141-nt internal amplicon. Earlier analysis of released preprint "
    "FASTQs supported its orientation: R1 (44 nt) "
    "contains UMI-1(28) + PID-1(10) + 6 nt of LBS-1; R2 (78 nt) contains, in reverse-"
    "complement view, UMI-2(28) + PID-2(10) + LBS-2(18) + UEI(15) + 7 nt of LBS-1. "
    "The current v2 construct above shortens LBS-1 by 4 nt and LBS-2 by 4 nt.",
)
SEQUENCING_ENDING = (
    "The v2 manual recommends paired-end Illumina-compatible sequencing: Read 1 44 cycles, "
    "Read 2 78 cycles, i7 8 cycles and i5 8 cycles. Both indexes are acquired, but the "
    "recommended default demultiplexes on i7 and masks i5."
)
SEQUENCING_UNAVAILABLE = (
    "Pixelator exposes the entire 133-nt internal amplicon and therefore its read content, "
    "but Pixelgen does not print its PCR primers. The outer handles, primers and flow-cell "
    "ends are drawn as inferred standard Illumina TruSeq Read 1 / Nextera Read 2 sequences."
)


def _read_window(cycles: int, *, from_right: bool = False) -> str:
    """Describe a read directly from the machine-readable internal amplicon."""
    segments = tuple(reversed(AMPLICON_SEGMENTS)) if from_right else AMPLICON_SEGMENTS
    remaining = cycles
    fields = []
    for segment in segments:
        if remaining <= 0:
            break
        n = min(remaining, len(segment))
        if n == len(segment):
            fields.append(f"{n}-nt {segment.name}")
        else:
            edge = "last" if from_right else "first"
            fields.append(f"{edge} {n} nt of {segment.name}")
        remaining -= n
    if remaining:
        raise ValueError(f"{cycles}-cycle read exceeds the internal PNA amplicon")
    prefix = "reverse-complement view: " if from_right else ""
    return prefix + " + ".join(fields)


READ_SPECS = (
    sp.read_spec("Read 1", "44 (recommended)", _read_window(44), "include"),
    sp.read_spec("Index 1 (i7)", "8 (recommended)", "i7 sample index", "demultiplex"),
    sp.read_spec("Index 2 (i5)", "8 (recommended)", "i5 sample index; acquired but masked by default", "technical"),
    sp.read_spec("Read 2", "78 (recommended)", _read_window(78, from_right=True), "include"),
)


def _state(label, *parts):
    return molecule(label, tuple(role(x) for x in parts))


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    cells = g.input("cells", "intact cells carrying surface-protein targets",
                    MaterialKind.BIOLOGICAL,
                    state=_state("cell surface", "surface-protein targets"), primary=True)
    pfa = g.input("pfa", "paraformaldehyde fixation condition", MaterialKind.CONDITION)
    fixed = g.product("fixed", "PFA-fixed cells", MaterialKind.MOLECULAR, state=cells.state)
    g.react("fix", "Fix cells with PFA", StepKind.CROSS_LINKING,
            ((cells, InputRole.TEMPLATE), (pfa, InputRole.CONDITION)), (fixed,),
            changes_molecule=False)

    hashtags = g.input("hashtags", "DNA-barcoded sample-hashtag antibodies", MaterialKind.SELECTION)
    hashed = g.product("hashed", "hashtag-labelled pooled cells", MaterialKind.MOLECULAR,
                       state=_state("sample-tagged cells", "sample hashtag", "surface-protein targets"))
    free_hashtags = g.product("free_hashtags", "unbound hashtag antibodies", MaterialKind.WASTE)
    g.react("hashtag", "Bind sample hashtags and pool samples", StepKind.BINDING,
            ((fixed, InputRole.TEMPLATE), (hashtags, InputRole.SELECTION)),
            (hashed, free_hashtags))
    g.discard(free_hashtags, "removed during the hashtag-binding washes")

    antibodies = g.input("antibodies", "type-1 and type-2 DNA-barcoded antibody panel",
                         MaterialKind.SELECTION)
    stained = g.product("stained", "cells bearing type-1 and type-2 antibody oligos",
                        MaterialKind.MOLECULAR,
                        state=_state("antibody-labelled cell", "type-1 PID + UMI",
                                     "surface protein", "type-2 PID + UMI"))
    free_antibodies = g.product("free_antibodies", "unbound barcoded antibodies",
                                MaterialKind.WASTE)
    g.react("stain", "Bind the barcoded antibody panel", StepKind.BINDING,
            ((hashed, InputRole.TEMPLATE), (antibodies, InputRole.SELECTION)),
            (stained, free_antibodies))
    g.discard(free_antibodies, "removed by four washes before the 2nd antibody (UM002 STEP 3.1-3.2 D-J)")

    second_ab = g.input("second_antibody", "2nd Antibody reagent (kit; stabilizes bound barcoded antibodies)",
                        MaterialKind.SELECTION)
    stabilized = g.product("stabilized", "cells with 2nd-antibody-stabilized barcoded antibodies",
                           MaterialKind.MOLECULAR, state=stained.state)
    free_second = g.product("free_second_ab", "unbound 2nd antibody", MaterialKind.WASTE)
    second_cond = g.input("second_ab_condition", "10 min, 4 °C, then Wash Buffer washes",
                          MaterialKind.CONDITION)
    g.react("second_ab", "Bind the 2nd antibody and wash", StepKind.BINDING,
            ((stained, InputRole.TEMPLATE), (second_ab, InputRole.SELECTION),
             (second_cond, InputRole.CONDITION)),
            (stabilized, free_second), changes_molecule=False)
    g.discard(free_second, "removed by Wash Buffer washes (UM002 STEP 3.2 N-S)")

    padlocks = g.input("padlocks", "Padlock Oligos (type-1 and type-2 padlock probes; sequences not published by Pixelgen)",
                       MaterialKind.OLIGO)
    fill_pol = g.input("fill_polymerase", "gap-fill polymerase", MaterialKind.CATALYST)
    fill_ligase = g.input("fill_ligase", "gap-fill ligase", MaterialKind.CATALYST)
    circles = g.product("circles", "cell-bound padlock circles carrying copied PID and UMI",
                        MaterialKind.MOLECULAR,
                        state=_state("two padlock classes", "type-1 PID + UMI circle",
                                     "type-2 PID + UMI circle"))
    failed_circles = g.product("failed_circles", "unclosed padlock products", MaterialKind.WASTE)
    gapfill_program = g.input("gapfill1_program", "Padlock hybridization 30 min at 45 °C and wash; Gap-fill 1: 30 min at 25 °C",
                              MaterialKind.CONDITION)
    g.react("close_padlocks", "Gap-fill closes both padlock classes on the antibody oligos",
            StepKind.CIRCULARIZATION,
            ((stabilized, InputRole.TEMPLATE), (padlocks, InputRole.STRUCTURAL),
             (fill_pol, InputRole.CATALYST), (fill_ligase, InputRole.CATALYST),
             (gapfill_program, InputRole.CONDITION)),
            (circles, failed_circles), geometry=CircularizationGeometry.known(
                "gap-sealing probe closure",
                statement="The antibody oligo templates PID and UMI copying across the padlock gap before ligase seals the circle."))
    g.mark_terminal(Terminal("failed_circles", Disposition.UNRESOLVED,
        "Unclosed padlocks still hybridized to antibody oligos cannot prime RCA, but no step "
        "physically removes them; the washes remove only unbound material."))

    rca_pol = g.input("rca_polymerase", "strand-displacing RCA polymerase", MaterialKind.CATALYST)
    rcps = g.product("rcps", "localized type-1 and type-2 rolling-circle products",
                    MaterialKind.MOLECULAR,
                    state=_state("neighboring spatial nodes", "type-1 PID + UMI repeats",
                                 "type-2 PID + UMI repeats"))
    rca_program = g.input("rca_program", "15 min at 30 °C", MaterialKind.CONDITION)
    g.react("rca", "Amplify each padlock circle in situ by RCA", StepKind.EXTENSION,
            ((circles, InputRole.TEMPLATE), (rca_pol, InputRole.CATALYST), (rca_program, InputRole.CONDITION)), (rcps,))

    linkers = g.input("linkers", "Proximity Oligos (linkers)", MaterialKind.OLIGO)
    link_cond = g.input("link_condition", "Linker hybridization 30 min at 45 °C and wash; Gap-fill 2: 30 min at 25 °C",
                        MaterialKind.CONDITION)
    link_pol = g.input("link_polymerase", "proximity-link gap-fill polymerase", MaterialKind.CATALYST)
    link_ligase = g.input("link_ligase", "proximity-link ligase", MaterialKind.CATALYST)
    links = g.product("links", "type-1/linker/type-2 proximity products",
                      MaterialKind.MOLECULAR, state=INTERNAL_AMPLICON)
    unlinked = g.product("unlinked", "unlinked or same-type RCA products", MaterialKind.WASTE)
    g.react("link", "Bridge neighboring type-1 and type-2 RCPs by gap-fill and ligation",
            StepKind.PROXIMITY_LIGATION,
            ((rcps, InputRole.TEMPLATE), (linkers, InputRole.STRUCTURAL),
             (link_pol, InputRole.CATALYST), (link_ligase, InputRole.CATALYST),
             (link_cond, InputRole.CONDITION)),
            (links, unlinked))
    g.mark_terminal(Terminal("unlinked", Disposition.UNRESOLVED,
        "RCPs without a gap-filled type-1/type-2 linker stay with the cells and enter the "
        "digestion; they lack the linker amplicon, but no physical separation is described."))
    g.annotate(SourceDiscrepancy(
        "rca", "Rolling-circle amplification time",
        (SourceClaim("Karlsson et al. Nature Methods 2026, Methods 'Proximity network assay'",
                     "Localized rolling circle amplification of gap-filled padlock probes for 10 minutes."),
         SourceClaim("Pixelgen UM002 v1.00 STEP 4.3 E (and UM001 v1.01 RCA step E)",
                     "Incubate each pool in a thermal cycler for 15 min at 30 °C.")),
        "The drawn v2 kit follows UM002: 15 min at 30 °C.",
        "The article identifies its reagent kit as Immuno 155 v1.0. UM002 specifies the commercial v2 workflow.",
        "The article leaves the historical user-manual revision and oligo correspondence with v2 open."))

    digest = g.input("digest_enzyme", "cell/RCP digestion enzymes", MaterialKind.CATALYST)
    released = g.product("released", "Released proximity links in the digested pool",
                         MaterialKind.MOLECULAR, state=released_link_scene())
    g.react("digest", "Digest 8,000 counted cells and RCP scaffolds (kit Digestion program) to release link templates",
            StepKind.DIGESTION,
            ((links, InputRole.TEMPLATE), (digest, InputRole.CATALYST)), (released,))

    def amplification_supplies(key, primer_label, mix_label, source, fwd_state, rev_state):
        primers = g.input(key + "_primers", primer_label, MaterialKind.MOLECULAR)
        forward = g.product(key + "_f", fwd_state.name, MaterialKind.OLIGO,
                            state=fwd_state, inferred=True)
        reverse = g.product(key + "_r", rev_state.name, MaterialKind.OLIGO,
                            state=rev_state, inferred=True)
        primer_inventory = key + "_primer_inventory"
        g.react(primer_inventory, "Track both primer roles from one supplied stock",
                StepKind.GENERIC, ((primers, InputRole.TEMPLATE),), (forward, reverse),
                changes_molecule=False)
        mix = g.input(key + "_master_mix", mix_label, MaterialKind.MOLECULAR)
        polymerase = g.product(key + "_pol", "Polymerase contribution of this master mix",
                               MaterialKind.CATALYST)
        components = g.product(key + "_mix_components", "Other co-present master mix components",
                               MaterialKind.MOLECULAR)
        mix_inventory = key + "_mix_inventory"
        g.react(mix_inventory, "Track co-present PCR master mix components",
                StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (polymerase, components),
                changes_molecule=False)
        g.declare_reviewed_scope((primers.id, primer_inventory, mix.id, mix_inventory), source)
        return ((forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
                (polymerase, InputRole.CATALYST), (components, InputRole.STRUCTURAL))

    preamp_source = "Pixelgen UM002 v1.00 Step 5.3 D–E, Tables 10–11"
    preamp_programme = g.input("pre_programme", "UM002 four-cycle pre-amplification programme",
                               MaterialKind.CONDITION, source=preamp_source)
    g.declare_reviewed_scope((preamp_programme.id,), preamp_source)
    preamp_supplies = amplification_supplies(
        "pre", "Pre-amp Primers IP086 in prepared pre-amplification mixture",
        "PCR Master Mix MM092 in prepared pre-amplification mixture",
        "Pixelgen UM002 v1.00 STEP 5.3 Table 10", PREAMP_R1_PRIMER, PREAMP_R2_PRIMER)
    preamp = g.product("preamp", "Pre-amplified proximity links and co-carried digested material", MaterialKind.MOLECULAR,
                       state=PREAMP_LIBRARY)
    g.react("preamp_pcr", "Pre-amplify released proximity links (4 cycles)", StepKind.PCR,
            ((released, InputRole.TEMPLATE), *preamp_supplies,
             (preamp_programme, InputRole.CONDITION)), (preamp,), source=preamp_source,
            geometry=StrandPCRGeometry(released.state, (
                PCRStrandContact("released proximity link", "pre_r", PREAMP_R2_PRIMER,
                                 len(NEXTERA_R2_SIDE)),),
                "INFERRED — the Nextera R2 handle primer pairs to the 3′ handle of the released "
                "link strand; the R1-handle primer then primes its copy. Pixelgen does not print "
                "the IP086 orders, so both are the standard handle sequences."))

    preamp_spri = g.input("preamp_spri", "SPRIselect/AMPure XP beads, 1:1 (50 µl to 50 µl)",
                          MaterialKind.SELECTION)
    preamp_clean = g.product("preamp_clean", "purified pre-amplified proximity links",
                             MaterialKind.MOLECULAR, state=PREAMP_LIBRARY)
    preamp_sup = g.product("preamp_sup", "SPRI supernatant (primers, salts, dNTPs, short products)",
                           MaterialKind.WASTE)
    g.react("preamp_cleanup", "Clean up the pre-amplification PCR with 1:1 SPRI beads",
            StepKind.CLEANUP, ((preamp, InputRole.TEMPLATE), (preamp_spri, InputRole.SELECTION)),
            (preamp_clean, preamp_sup), changes_molecule=False)
    g.discard(preamp_sup, "supernatant discarded on the magnet (UM002 STEP 5.4 G)")

    index_source = "Pixelgen UM002 v1.00 STEP 5.5 C–E"
    index_template = g.product("index_template", "cleaned pre-amplified links (indexing aliquot)",
                               MaterialKind.MOLECULAR, state=preamp_clean.state)
    reserve = g.product("preamp_reserve", "Remaining cleaned pre-amplified links",
                         MaterialKind.MOLECULAR, state=preamp_clean.state)
    g.react("index_allocate", "Withdraw a template aliquot for indexing",
            StepKind.SPLIT, ((preamp_clean, InputRole.TEMPLATE),), (index_template, reserve),
            changes_molecule=False, source=index_source)
    g.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                             "The guide allows the residual material to be stored as backup."))
    g.declare_reviewed_scope(("index_allocate",), index_source)
    index_supplies = amplification_supplies(
        "index", "15 µL of one selected PCR Index Primers stock",
        "25 µL PCR Master Mix for indexing", index_source, I5_INDEX_PRIMER, I7_INDEX_PRIMER)
    index_programme_source = "Pixelgen UM002 v1.00 Step 5.5 F, Table 12"
    index_programme = g.input("index_programme", "UM002 five-cycle programme for the selected 8,000-cell pool",
                              MaterialKind.CONDITION, source=index_programme_source)
    g.declare_reviewed_scope((index_programme.id,), index_programme_source)
    indexed = g.product("indexed", "indexing PCR product",
                        MaterialKind.MOLECULAR, state=FINAL_LIBRARY)
    g.react("index_pcr", "Add unique dual indexes to the 8,000-cell pool with five PCR cycles", StepKind.PCR,
            ((index_template, InputRole.TEMPLATE), *index_supplies,
             (index_programme, InputRole.CONDITION)), (indexed,), source=index_programme_source,
            geometry=PCRGeometry.exact(
                index_template.state,
                PCRPrimer(I5_INDEX_PRIMER.name, I5_INDEX_PRIMER.top(), anneal_nt=len(TRUSEQ_R1_TAIL),
                          inferred=True),
                PCRPrimer(I7_INDEX_PRIMER.name, I7_INDEX_PRIMER.top(), anneal_nt=len(nextera.S7),
                          inferred=True),
                statement="INFERRED — standard dual-index primers: the i5 primer anneals on the "
                          "TruSeq R1 handle and the i7 primer on the Nextera S7 entry of the "
                          "pre-amplified link. Pixelgen prints only the Table A6 index windows."))
    final_spri = g.input("final_spri", "SPRIselect/AMPure XP beads, 1:1 (50 µl to 50 µl)",
                         MaterialKind.SELECTION)
    cleaned = g.product("cleaned_library", "Purified dual-indexed PNA library (~271 bp)",
                        MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    final_sup = g.product("final_sup", "SPRI supernatant (primers, salts, dNTPs)", MaterialKind.WASTE)
    g.react("index_cleanup", "Clean up the indexing PCR with 1:1 SPRI beads", StepKind.CLEANUP,
            ((indexed, InputRole.TEMPLATE), (final_spri, InputRole.SELECTION)),
            (cleaned, final_sup), changes_molecule=False)
    g.discard(final_sup, "supernatant discarded on the magnet (UM002 STEP 5.6 E)")
    ngs_source = "Pixelgen UM002 v1.00 Steps 6.1–6.3, Tables 13–14"
    qc = g.product("library_qc", "Material for sizing and concentration measurement",
                   MaterialKind.QC)
    stock = g.product("measured_library_stock", "Indexed DNA stock retained after QC sampling",
                      MaterialKind.LIBRARY, state=cleaned.state)
    g.react("allocate_library_qc", "Sample the cleaned library for size and concentration checks",
            StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE),), (qc, stock),
            changes_molecule=False, source=ngs_source)
    g.mark_terminal(Terminal(
        qc.id, Disposition.QC, "UM002 lists instrument options for sizing and quantification."
    ))
    dilution = g.input("library_dilution_target", "Loading concentration for the selected Illumina setup",
                       MaterialKind.CONDITION, source=ngs_source)
    library = g.product("library", "Prepared dual-indexed PNA sequencing library",
                        MaterialKind.LIBRARY, state=stock.state)
    g.react("dilute_library", "Dilute the retained library for sequencing",
            StepKind.GENERIC, ((stock, InputRole.TEMPLATE), (dilution, InputRole.CONDITION)),
            (library,), changes_molecule=False, source=ngs_source)
    g.declare_reviewed_scope(("allocate_library_qc", stock.id, dilution.id,
                              "dilute_library", library.id), ngs_source)
    g.sequence(library, SequencingPlan(
        acquired_roles=("Read 1", "Index 1 (i7)", "Index 2 (i5)", "Read 2"),
        read_lengths={"Read 1": 44, "Index 1 (i7)": 8, "Index 2 (i5)": 8, "Read 2": 78},
        read_uses={"Index 1 (i7)": "demultiplex", "Index 2 (i5)": "technical"},
        read_length_basis="recommended", limitation=SEQUENCING_UNAVAILABLE))

    reviewed = [
        "cells", "pfa", "fix", "hashtags", "hashtag", "antibodies", "stain",
        "padlocks", "fill_polymerase", "fill_ligase", "gapfill1_program", "close_padlocks",
        "rca_polymerase", "rca_program", "rca", "linkers", "link_polymerase", "link_ligase", "link",
        "digest_enzyme", "digest", "pre_f", "pre_r", "pre_pol", "preamp_pcr",
        "index_f", "index_r", "index_pol", "index_pcr", "cleaned_library",
        "second_antibody", "second_ab_condition", "second_ab", "link_condition", "failed_circles", "unlinked",
        "preamp_spri", "preamp_cleanup", "final_spri", "index_cleanup",
    ]
    g.declare_reviewed_scope(reviewed, SOURCE)
    return g.require_publishable()
