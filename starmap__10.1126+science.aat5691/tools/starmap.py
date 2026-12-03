"""Source-backed molecular model of Wang et al. STARmap."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, circle_rows, feature, revcomp
from circular import CircularizationGeometry, circularize_ssdna
from protocol_graph import InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from topology import PrimerTemplatedPadlockTopology

TITLE = "STARmap — SNAIL amplification and SEDAL in-situ sequencing"
SOURCE = "Wang et al., Science (2018), doi:10.1126/science.aat5691"

def seg(name, seq, tag=None, **kw): return Segment(name, seq, tag, **kw)

TARGET_LEFT = "N" * 22
TARGET_RIGHT = "N" * 22
# The primer carries one 12-nt tail. The two 6-nt padlock ends hybridize to its two
# halves, making that tail both the ligation splint and the retained Phi29 primer.
# Exact panel-specific bases were not recovered from the defining-paper table.
PRIMER_SPLINT = "N" * 12
PADLOCK_ARM_5 = "N" * 6
PADLOCK_ARM_3 = "N" * 6
GENE_CODE = "B" * 5
DOCK = "N" * 11
# Main text (NSF manuscript text line 128): a 5-base gene-unique barcode from a 1,024-code
# library is built into each padlock; the per-gene codes are in original Table S1.
GENE_CODE_FEATURE = feature("snail_gene_code", "feature_barcode", "whitelist",
                            whitelist="original Table S1 SNAIL 5-base gene codes (not recovered)")

def _target_rna(sc: Scene) -> None:
    sc.strand("RNA", [seg("left RNA target", TARGET_LEFT, placeholder=True),
                      seg("0–2-nt target gap", "N" * 2, placeholder=True),
                      seg("right RNA target", TARGET_RIGHT, placeholder=True)],
              label="target RNA")


def target_rna_scene() -> Scene:
    sc = Scene(); _target_rna(sc); return sc


def snail_scene() -> Scene:
    sc = Scene(); _target_rna(sc)
    sc.anneal("primer probe", [seg("primer target arm", TARGET_LEFT, placeholder=True),
                               seg("primer 12-nt splint / RCA primer", PRIMER_SPLINT,
                                   placeholder=True)],
              to="RNA", pair=("primer target arm", "left RNA target"),
              unpaired=("primer 12-nt splint / RCA primer",), label="SNAIL primer probe")
    sc.anneal("padlock probe", [seg("padlock 5-prime 6-nt assembly arm", PADLOCK_ARM_5,
                                    placeholder=True),
                                seg("padlock target arm", TARGET_RIGHT, placeholder=True),
                                seg("SEDAL docking region", DOCK, placeholder=True),
                                seg("5-base gene code", GENE_CODE, "cbc", placeholder=True, feature=GENE_CODE_FEATURE),
                                seg("padlock 3-prime 6-nt assembly arm", PADLOCK_ARM_3,
                                    placeholder=True)],
              to="RNA", pair=("padlock target arm", "right RNA target"),
              unpaired=("padlock 5-prime 6-nt assembly arm", "SEDAL docking region",
                        "5-base gene code", "padlock 3-prime 6-nt assembly arm"),
              label="SNAIL padlock probe",
              mod5="p")
    sc.arrow("primer probe", "padlock ends dock on the primer tail; T4 ligase closes one junction")
    return sc

def circle_template() -> Construct:
    return Construct([seg("padlock 5-prime assembly arm", PADLOCK_ARM_5, placeholder=True),
                      seg("padlock target arm", TARGET_RIGHT, placeholder=True),
                      seg("SEDAL docking region", DOCK, placeholder=True),
                      seg("5-base gene code", GENE_CODE, "cbc", placeholder=True, feature=GENE_CODE_FEATURE),
                      seg("padlock 3-prime assembly arm", PADLOCK_ARM_3,
                          placeholder=True)],
                     "closed SNAIL circle")

CIRCLE = circularize_ssdna(circle_template(), five_prime_phosphate=True)
SNAIL_TOPOLOGY = PrimerTemplatedPadlockTopology(
    "STARmap SNAIL primer-templated padlock complex",
    TARGET_LEFT,
    TARGET_RIGHT,
    "N" * 2,
    PRIMER_SPLINT,
    PADLOCK_ARM_5,
    DOCK + "N" * len(GENE_CODE),
    PADLOCK_ARM_3,
)

def rolony() -> Construct:
    # Phi29 extends the RNA-bound primer probe around the circle, so each repeat is the
    # complement of the circle (the reading-probe docking site and gene code included).
    return Construct([seg("SNAIL primer probe (RCA primer)", "N" * 6, placeholder=True)] +
                     [seg(f"circle-complement repeat {i}", "N" * len(CIRCLE), placeholder=True)
                      for i in range(1, 4)],
                     "STARmap rolony: primer-probe-initiated tandem circle complements")

# Supplementary Fig. S3A prints a local cycle-4 example, aligned 5′→3′
# on the rolony. All displayed probe strands here are stored 5′→3′.
SEDAL_READING_SITE = "GGT"
SEDAL_DECODER_SITE = "TA"
SEDAL_READING_MATCH = revcomp(SEDAL_READING_SITE)
SEDAL_DECODER_MATCH = revcomp(SEDAL_DECODER_SITE)


def sedal_scene(*, ligated=False):
    """Regional Fig. S3A readout. The distal parts of both probes are omitted."""
    sc = Scene()
    sc.strand("rolony", [seg("reader site", SEDAL_READING_SITE),
                         seg("decoder site", SEDAL_DECODER_SITE)],
              label="Fig. S3A rolony template window")
    reading = seg("matched reader end", SEDAL_READING_MATCH)
    decoder = seg("matched decoder end", SEDAL_DECODER_MATCH)
    if ligated:
        sc.anneal("product", [decoder, reading], to="rolony",
                  pair=(reading.name, "reader site"),
                  label="fluorescent ligation product window")
        sc.junction("product", reading.name, decoder.name, "SEDAL ligation")
    else:
        sc.anneal("reader", [reading], to="rolony", pair=(reading.name, "reader site"),
                  mod5="p", label="11-nt reading probe, matched end")
        sc.anneal("decoder", [decoder], to="rolony", pair=(decoder.name, "decoder site"),
                  mod3="OH", label="8-nt fluorescent decoding probe, matched end")
        sc.ligation_end("reader", reading.name, kind="single-strand", polarity="5-prime",
                        owner="adapter", text="5′ phosphate")
    sc.note("rolony", "Cycle 4 example. Only the junction-adjacent bases are shown. "
                     "The reading-probe pool has a 5′-NNC window and distal 3′ inverted dT.")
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
    g.react("snail_ligation", "Adjacent SNAIL probes assemble and close into a circle",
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
    g.react("rca", "Rolling-circle amplification primed by the primer probe", StepKind.EXTENSION,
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
    g.react("sedal_cycle", "Ligate the matched SEDAL probes for imaging (cycle 4 window)",
            StepKind.LIGATION,
            ((library, InputRole.TEMPLATE), (reader, InputRole.STRUCTURAL),
             (decoder, InputRole.STRUCTURAL), (sedal_ligase, InputRole.CATALYST)), (imaged,),
            geometry=AdapterLigationGeometry.known(
                "single-strand", sedal_scene(),
                statement="Supplementary Fig. S3A shows the matching cycle 4 window. The "
                          "decoder 3′ hydroxyl joins the reader 5′ phosphate while both are "
                          "aligned on the rolony. Full oligo orders remain open."))
    g.sequence(imaged, SequencingPlan(
        acquired_roles=("Spatial gene code",),
        limitation="Six ligation-imaging cycles read the code. Formamide strips the "
                   "fluorescent product between cycles. The drawn window illustrates cycle 4."))
    g.declare_reviewed_scope(("fixed_rna", "snail_probes", "hybridization_buffer", "hybridize",
                              "unbound_probes", "t4_ligase", "snail_ligation",
                              "phi29", "dntps", "aminoallyl_dutp", "rca", "aa_nhs", "acrylate",
                              "hydrogel", "anchor", "proteinase_k", "clear_tissue",
                              "sedal_reader", "sedal_decoder", "sedal_ligase", "sedal_cycle",
                              "sedal_imaging_complex"), SOURCE)
    return g.require_publishable()
