"""Source-backed molecular model of Wang et al. STARmap."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, circle_rows, complement_segments, feature, revcomp
from circular import CircularizationGeometry, circularize_ssdna
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceClaim,
                            SourceDiscrepancy, StepKind)
from topology import PrimerTemplatedPadlockTopology

TITLE = "STARmap — SNAIL amplification and SEDAL in-situ sequencing"
SOURCE = "Wang et al., Science (2018), doi:10.1126/science.aat5691"

def seg(name, seq, tag=None, **kw): return Segment(name, seq, tag, **kw)

# Original Table S1, sheet "4 abundant genes_Fig.S3" (aat5691_wang_sm_table-s1.xlsx).
# The 16 Fig. S3 rows, the 160-gene and 1020-gene panels share one layout:
#   padlock 5'-/5Phos/ACATTA-<19-25-nt target arm>-AATTATTAC-<5-nt code>-CATACACTAAAGATA-3'
#   primer  5'-<19-25-nt target arm>-TAATGTTATCTT-3'
# Actb_01 is paired with Actb_11 by the table's numbering (inferred).
ACTB_PADLOCK_ORDER = "ACATTAGCAGCGATATCGTCATCCATAATTATTACCGGTGCATACACTAAAGATA"
ACTB_PRIMER_ORDER = "AGCCGTTGTCGACGACCAGTAATGTTATCTT"
PADLOCK_ARM_5 = "ACATTA"
PADLOCK_ARM_3 = "AAGATA"
PADLOCK_SPACER = "AATTATTA"        # the following C is the code-flanking base
PADLOCK_TARGET_ARM = ACTB_PADLOCK_ORDER[6:26]
PRIMER_TARGET_ARM = ACTB_PRIMER_ORDER[:-12]
# The primer carries one 12-nt tail. The two 6-nt padlock ends hybridize to its two
# halves, making that tail both the ligation splint and the retained Phi29 primer.
PRIMER_SPLINT = ACTB_PRIMER_ORDER[-12:]
# RNA sites are drawn as the complements of the two target arms (inferred).
PADLOCK_SITE = revcomp(PADLOCK_TARGET_ARM)
PRIMER_SITE = revcomp(PRIMER_TARGET_ARM)
TARGET_GAP = "N" * 2
# Supplementary Fig. S3H/L: Actb is CACCG in the rolony sense and the
# optical register spans G–code–G. Table S1 prints the padlock code CGGTG.
ACTB_CODE = "CACCG"
ACTB_WINDOW = "G" + ACTB_CODE + "G"
WORKED_OPTICAL_EXAMPLE = "GGTTATG"
# Docking bases between the code-flanking C and the 3' assembly arm. The 11-nt
# SEDAL docking region C+ATACACTA+AA continues two bases into the 3' arm.
DOCK = "ATACACTA"
GENE_CODE_FEATURE = feature(
    "snail_gene_code", "feature_barcode", "fixed",
    note="Actb code reported in Wang et al. Supplementary Fig. S3L and Table S1",
)
# Original Table S2, sheet "SEDAL_Fig.1-5": reading probes and two-base decoders.
SEDAL_READERS = {
    "R1": "/5Phos/ATACACTAAAG", "R2": "/5Phos/CATACACTAAA",
    "R3": "/5Phos/NCATACACTAA/3InvdT/", "R4": "/5Phos/NNCATACACTA/3InvdT/",
    "R5": "/5Phos/NNNCATACACT/3InvdT/", "R6": "/5Phos/NNNNCATACAC/3InvdT/",
}
DECODER_DYES = {"Alex488N": ("AA", "CC", "GG", "TT"), "Alex546N": ("AC", "CA", "GT", "TG"),
                "Alex594N": ("AG", "GA", "CT", "TC"), "Alex647N": ("AT", "TA", "GC", "CG")}
SEDAL_DECODERS = {f"2base_F{4 * i + j + 1}": f"/5{dye}/NNNNNN{pair}"
                  for i, (dye, pairs) in enumerate(DECODER_DYES.items())
                  for j, pair in enumerate(pairs)}


def bare(order: str) -> str:
    return "".join(part for i, part in enumerate(order.split("/")) if i % 2 == 0)


def padlock_code_regions():
    # The repeat copies this region antiparallel. One fixed base lies in
    # the 11-nt docking region and the other is the 1-nt follow-on flank.
    return [
        seg("padlock spacer", PADLOCK_SPACER),
        seg("padlock distal flank", "C"),
        seg("padlock Actb gene code", revcomp(ACTB_CODE), "cbc",
            feature=GENE_CODE_FEATURE),
        seg("padlock docking flank", "C"),
        seg("SEDAL docking sequence", DOCK),
    ]


def padlock_segments(five="padlock 5-prime 6-nt assembly arm",
                     three="padlock 3-prime 6-nt assembly arm"):
    return [seg(five, PADLOCK_ARM_5), seg("padlock target arm", PADLOCK_TARGET_ARM),
            *padlock_code_regions(), seg(three, PADLOCK_ARM_3)]


def cycle_decoder(pair: str) -> tuple[str, str]:
    """Table S2 decoder and dye that interrogate one rolony-sense pair."""
    want = revcomp(pair)
    for name, order in SEDAL_DECODERS.items():
        if bare(order).endswith(want):
            return name, order.split("/")[1][1:]
    raise KeyError(pair)


def optical_cycle_pairs(window=ACTB_WINDOW):
    return [window[i:i + 2] for i in range(len(window) - 1)]


def _target_rna(sc: Scene) -> None:
    sc.strand("RNA", [seg("padlock RNA site", PADLOCK_SITE, inferred=True),
                      seg("0–2-nt target gap", TARGET_GAP, placeholder=True),
                      seg("primer RNA site", PRIMER_SITE, inferred=True)],
              label="Actb mRNA (complement of the probe arms)")


def target_rna_scene() -> Scene:
    sc = Scene(); _target_rna(sc); return sc


def snail_scene() -> Scene:
    sc = Scene(); _target_rna(sc)
    sc.anneal("primer probe", [seg("primer target arm", PRIMER_TARGET_ARM),
                               seg("primer 12-nt splint / RCA primer", PRIMER_SPLINT)],
              to="RNA", pair=("primer target arm", "primer RNA site"),
              unpaired=("primer 12-nt splint / RCA primer",), label="SNAIL primer probe Actb_11")
    padlock = padlock_segments()
    sc.anneal("padlock probe", padlock,
              to="RNA", pair=("padlock target arm", "padlock RNA site"),
              unpaired=tuple(x.name for x in padlock if x.name != "padlock target arm"),
              label="SNAIL padlock probe Actb_01",
              mod5="p")
    sc.arrow("primer probe", "padlock ends dock on the primer tail; T4 ligase closes one junction")
    return sc

def circle_template() -> Construct:
    return Construct(padlock_segments("padlock 5-prime assembly arm",
                                      "padlock 3-prime assembly arm"),
                     "closed SNAIL circle")

CIRCLE = circularize_ssdna(circle_template(), five_prime_phosphate=True)
SNAIL_TOPOLOGY = PrimerTemplatedPadlockTopology(
    "STARmap SNAIL primer-templated padlock complex",
    PRIMER_SITE,
    PADLOCK_SITE,
    TARGET_GAP,
    PRIMER_SPLINT,
    PADLOCK_ARM_5,
    "".join(region.top for region in padlock_code_regions()),
    PADLOCK_ARM_3,
)

def rolony():
    # Phi29 extends the primer 3' end, which already pairs with the padlock 3' arm.
    # The first copy therefore starts upstream of that arm; later copies are full.
    copy_unit = complement_segments(circle_template().segments, suffix="")
    first = copy_unit[1:]
    return Construct([
        seg("incorporated SNAIL primer Actb_11", ACTB_PRIMER_ORDER),
        *(seg(f"{part.name} copy {i}", part.top, part.tag, placeholder=part.placeholder,
              feature=part.feature)
          for i, unit in ((1, first), (2, copy_unit), (3, copy_unit)) for part in unit),
    ], "STARmap rolony with representative complements of the closed padlock")


def sedal_scene(window=ACTB_WINDOW, *, ligated=False):
    """Align the cycle-4 footprint in the named Actb optical register."""
    sc = Scene()
    sc.strand("rolony", [
        seg("distal reader-binding sequence", revcomp(DOCK)),
        seg("cycle-4 reader register", window[:3], "cbc"),
        seg("cycle-4 decoder interrogation", window[3:5], "cbc"),
        seg("final code base and check G", window[5:], "cbc"),
        seg("distal decoder-binding sequence", revcomp(PADLOCK_SPACER[-4:])),
    ], label="Internal rolony register — continuous outside this view", repeat_template=True)
    # Table S2 R4 = /5Phos/NNCATACACTA/3InvdT/: two degenerate positions, then the
    # fixed docking bases. The matched pool member is drawn at the two N positions.
    reading = seg("matched reader end", revcomp(window[:3]), inferred=True)
    reading_distal = seg("R4 fixed docking bases", DOCK)
    decoder = seg("interrogating decoder end", revcomp(window[3:5]))
    decoder_flank = seg("decoder above distal code bases", revcomp(window[5:]), inferred=True)
    decoder_distal = seg("degenerate decoder positions", "N" * 4, placeholder=True)
    decoder_parts = [decoder_distal, decoder_flank, decoder]
    if ligated:
        sc.anneal("product", [*decoder_parts, reading, reading_distal], to="rolony",
                  pair=(reading.name, "cycle-4 reader register"),
                  mod5="fluor", mod3="InvdT", label="19-nt fluorescent reporter")
        sc.junction("product", reading.name, decoder.name, "SEDAL ligation")
    else:
        sc.anneal("reader", [reading, reading_distal], to="rolony",
                  pair=(reading.name, "cycle-4 reader register"),
                  mod5="p", mod3="InvdT", label="11-nt reading probe R4")
        sc.anneal("decoder", decoder_parts, to="rolony",
                  pair=(decoder.name, "cycle-4 decoder interrogation"),
                  mod5="fluor", mod3="OH", label="8-nt fluorescent decoder")
        sc.ligation_end("reader", reading.name, kind="single-strand", polarity="5-prime",
                        owner="adapter", text="5′ phosphate")
    if ligated and window == ACTB_WINDOW:
        sc.mark_repeat_dinucleotide_read(
            "rolony", "cycle-4 reader register", "final code base and check G",
            tuple(optical_cycle_pairs(window)), "Six overlapping pairs span G–code–G",
        )
    else:
        sc.mark("rolony", "cycle-4 reader register", "Six overlapping pairs span G–code–G",
                through="final code base and check G")
    sc.note("rolony", "Table S2 R4 and two-base decoder orders; the matched members of "
                     "their degenerate N positions are inferred.")
    return sc


def protocol_graph() -> ProtocolGraph:
    g = ProtocolGraph(TITLE, authority=SOURCE)
    rna = g.input("fixed_rna", "RNA in fixed, permeabilized tissue", MaterialKind.BIOLOGICAL,
                  state=target_rna_scene(), primary=True)
    # NSF manuscript supplement, "STARmap procedure for cell culture and thin tissue
    # sections", Library construction (text lines 1147-1168).
    probes = g.input("snail_probes", "paired target-specific SNAIL probes (100 nM each; heated 90 °C, cooled)",
                     MaterialKind.OLIGO)
    hyb = g.input("hybridization_buffer", "2X SSC, 10% formamide, 1% Tween-20, RVC, salmon sperm DNA; 40 °C overnight",
                  MaterialKind.CONDITION)
    hybridized = g.product("hybridized_probes", "SNAIL primer and padlock probes hybridized to adjacent RNA",
                           MaterialKind.MOLECULAR, state=snail_scene())
    unbound = g.product("unbound_probes", "unhybridized SNAIL probes", MaterialKind.WASTE)
    g.react("hybridize", "Hybridize SNAIL probe pairs to cellular RNA", StepKind.HYBRIDIZATION,
            ((rna, InputRole.TEMPLATE), (probes, InputRole.STRUCTURAL), (hyb, InputRole.CONDITION)),
            (hybridized, unbound))
    g.discard(unbound, "PBSTR and 4X SSC washes remove unhybridized probes")
    ligase = g.input("t4_ligase", "T4 DNA ligase (Thermo EL0011), 1:50, RT 2 h", MaterialKind.CATALYST)
    circle = g.product("snail_circle", "target-coded DNA circle assembled on RNA",
                       MaterialKind.MOLECULAR,
                       state=tuple(circle_rows(circle_template(), "one T4-ligase junction")))
    g.react("snail_ligation", "The RNA-bound primer splints closure of the Actb-coded padlock",
            StepKind.CIRCULARIZATION,
            ((hybridized, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)), (circle,),
            geometry=CircularizationGeometry.known(
                "splinted single-strand ligation",
                statement="Adjacent RNA-bound primer and padlock probes create one T4-ligase junction."))
    phi29 = g.input("phi29", "Phi29 DNA polymerase (Thermo EP0094), 1:50, 30 °C 2 h", MaterialKind.CATALYST)
    dntp = g.input("dntps", "250 µM dNTPs", MaterialKind.MOLECULAR)
    aadutp = g.input("aminoallyl_dutp", "20 µM 5-(3-aminoallyl)-dUTP", MaterialKind.MOLECULAR)
    product = g.product("rolony", "aminoallyl-bearing SNAIL rolling-circle product",
                        MaterialKind.MOLECULAR, state=rolony())
    g.react("rca", "Phi29 copies the closed padlock repeatedly from the RNA-bound primer probe", StepKind.EXTENSION,
            ((circle, InputRole.TEMPLATE), (phi29, InputRole.CATALYST),
             (dntp, InputRole.STRUCTURAL), (aadutp, InputRole.STRUCTURAL)), (product,))
    aanhs = g.input("aa_nhs", "20 mM acrylic acid NHS ester in PBST, RT 2 h", MaterialKind.CONDITION)
    acrylated = g.product("acrylated_rolony", "acrylamide-functionalized rolony",
                          MaterialKind.MOLECULAR, state=rolony())
    g.react("acrylate", "Convert aminoallyl groups to polymerizable acrylamide moieties",
            StepKind.CHEMICAL_CONVERSION,
            ((product, InputRole.TEMPLATE), (aanhs, InputRole.CONDITION)), (acrylated,))
    gel = g.input("hydrogel", "4% acrylamide, 0.2% bis-acrylamide, 2X SSC; APS/TEMED, RT 1 h",
                  MaterialKind.CONDITION)
    anchored = g.product("anchored_rolony", "hydrogel-anchored STARmap rolony",
                         MaterialKind.MOLECULAR, state=rolony())
    g.react("anchor", "Copolymerize rolonies into the tissue hydrogel",
            StepKind.CROSS_LINKING,
            ((acrylated, InputRole.TEMPLATE), (gel, InputRole.CONDITION)), (anchored,))
    protease = g.input("proteinase_k", "Proteinase K 0.2 mg/ml, 37 °C 1 h", MaterialKind.CATALYST)
    library = g.product("cleared_rolony", "cleared, hydrogel-anchored STARmap rolony",
                        MaterialKind.LIBRARY, state=rolony())
    waste = g.product("digested_proteins", "digested tissue proteins", MaterialKind.WASTE)
    g.react("clear_tissue", "Digest proteins while retaining covalently anchored rolonies",
            StepKind.DIGESTION,
            ((anchored, InputRole.TEMPLATE), (protease, InputRole.CATALYST)),
            (library, waste))
    g.discard(waste, "proteinase-K digestion products are washed from the hydrogel")
    reader = g.input("sedal_reader", "11-nt reading-probe pool with a 5′ phosphate "
                     "and distal 3′ inverted dT", MaterialKind.OLIGO)
    decoder = g.input("sedal_decoder", "8-nt fluorescent decoder with a 3′ hydroxyl",
                      MaterialKind.OLIGO)
    sedal_ligase = g.input("sedal_ligase", "T4 DNA ligase for SEDAL (1:25 dilution, room temperature, 3 h)",
                           MaterialKind.CATALYST)
    imaged = g.product("sedal_imaging_complex", "Anchored rolony with ligated fluorescent readout",
                       MaterialKind.LIBRARY, state=sedal_scene(ligated=True))
    g.react("sedal_cycle", "The cycle-4 reporter ligates across the selected Actb pair",
            StepKind.LIGATION,
            ((library, InputRole.TEMPLATE), (reader, InputRole.STRUCTURAL),
             (decoder, InputRole.STRUCTURAL), (sedal_ligase, InputRole.CATALYST)), (imaged,),
            geometry=AdapterLigationGeometry.known(
                "single-strand", sedal_scene(),
                statement="Fig. S3A sets the cycle-4 junction geometry, and Fig. S3H/L "
                          "define the optical register and Actb code. The decoder 3′ OH "
                          "joins the reader 5′ phosphate on the rolony."))
    g.sequence(imaged, SequencingPlan(
        acquired_roles=("Sequencing output",),
        limitation="Six optical cycles decode the internal 5′-GCACCGG-3′ interval on the "
                   "selected Actb repeat. The two G bases bound the CACCG code and the "
                   "last G checks the reconstructed sequence. The rolony is read "
                   "internally. Probe orders come from Tables S1/S2; the bases drawn at the "
                   "degenerate reader and decoder positions are inferred matches."))
    g.declare_reviewed_scope(("fixed_rna", "snail_probes", "hybridization_buffer", "hybridize",
                              "unbound_probes", "t4_ligase", "snail_ligation",
                              "phi29", "dntps", "aminoallyl_dutp", "rca", "aa_nhs", "acrylate",
                              "hydrogel", "anchor", "proteinase_k", "clear_tissue",
                              "sedal_reader", "sedal_decoder", "sedal_ligase", "sedal_cycle",
                              "sedal_imaging_complex"), SOURCE)
    # Both discrepancies are explained in page prose (build_page.py); recorded here for the
    # central register (tools/published_discrepancies.py).
    g.annotate(SourceDiscrepancy(
        "sedal_reader", "Reading probes R1 and R2 printed without the 3′ inverted dT",
        (SourceClaim("Table S2", "R1 /5Phos/ATACACTAAAG and R2 /5Phos/CATACACTAAA, no 3′ modification; R3–R6 end /3InvdT/"),
         SourceClaim("Fig. S3A legend", "every reading probe carries a 3′ inverted dT")),
        "The cycle-4 model uses R4, which carries the 3′ inverted dT in both sources.",
        "Wang et al. 2018 Science, Table S2 and Fig. S3A.",
        "Whether the ordered R1 and R2 were blocked is unresolved."))
    g.annotate(SourceDiscrepancy(
        "snail_probes", "SNAIL target-arm length range",
        (SourceClaim("Supplementary Materials, probe design", "20–25 nt target half-lengths"),
         SourceClaim("Fig. S1A and Table S1 rows", "19–25 nt target arms on both probes")),
        "The model follows Table S1 (19–25 nt).",
        "Wang et al. 2018 Science, Supplementary Materials, Fig. S1A, Table S1.",
        "None for the drawn Actb pair; the methods range appears to be rounded."))
    return g.require_publishable()
