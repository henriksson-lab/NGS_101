"""Original 22-nt-UMI CELLO-seq chemistry from the defining paper."""
from adapter_ligation import AdapterLigationGeometry
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow,
                      complement_segments, duplex_rows, feature, revcomp)
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            Disposition, StepKind, Terminal)


TITLE = "CELLO-seq — long-UMI single-cell long-read RNA-seq"
NOTES = "01_cello-seq.html"
SOURCE = ('Defining source: <a href="https://doi.org/10.1038/s41587-021-01093-1">'
          'Berrens et al., <i>Nature Biotechnology</i> (2022)</a>. An '
          '<a href="https://doi.org/10.1038/s41596-025-01203-2">updated 2025 protocol</a> '
          'replaces the original 22-nt UMI with a 50-nt UMI.')
SUMMARY = ("A phosphorylated oligo(dT) and amino-blocked TSO make full-length first-strand "
           "cDNA. An exact two-strand splint then ligates a 24-nt cell barcode and "
           "22-nt RYN-patterned UMI onto its 5′ end before deliberate duplicate generation "
           "and Oxford Nanopore sequencing.")
CAVEAT = ("This page represents the defining 2022 CELLO-seq protocol and its 22-nt UMI. "
          "The 2025 protocol publishes a revised 50-nt-UMI bottom splint and should not be "
          "silently mixed into the original chemistry. INFERRED: the ONT AMX duplex arm and 3′ dT are drawn from ONT's Dorado LSK109 read-start and read-end motifs; ONT does not publish the motor protein, leader or spacers 5′ of the AATGT read-start bases. The representative ONT end preparation is inferred from kit-family guides. "
          "INFERRED: the Methods state only that the annealed splint is ligated to first-strand "
          "cDNA (Fig. 1A draws it at the 5′-phosphorylated oligo(dT) end); which bases template "
          "the nick between the bottom-splint 3′ T15 and the cDNA 5′ phosphate is not described, "
          "so the drawn junction is a model interpretation. The CELLO-seq PCR primers are named "
          "only as 'forward and reverse PCR primers'; the Nextera R1/R2 pair matching the TSO "
          "and bottom-splint handles is inferred. The representative first copy "
          "uses the complement of the first TSO riboguanosine at the NexteR1 3′ end.")

NEXTERA_R1 = "CGTCGGCAGCGTCAGATGTGTATAAGAGACAG"
NEXTERA_R2 = "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG"
DT_HANDLE = "TGGCGTAGCGGGTTCGAGCGCACCGCAGGGTATCCGGCTA"
DT_TRACT = "T" * 25 + "VN"  # Table S5 oligo_dT: 40-nt handle + T25VN
DT_OLIGO = DT_HANDLE + DT_TRACT
TSO_DNA = "TCGTCGGCAGCGTCAGATGTGTATAAGAGACA"
TSO_WRITTEN = TSO_DNA + "rGrGrGAmn"
TOP_SPLINT = "TAGCCGGATACCCTGCGGTGCGCTCGAACCCGCTACGCCATGTAAAACGACGGCCAGT"
BARCODE_1 = "AAGAAAGTTGTCGGTGTCTTTGTG"
SPLINT_CONSTANT = "AGTGGTATC"
UMI_PATTERN = "NRY" * 7 + "N"
BOTTOM_SPLINT = (NEXTERA_R2 + BARCODE_1 + SPLINT_CONSTANT + UMI_PATTERN
                 + revcomp(TOP_SPLINT) + "T" * 15)  # Table S5 idx1: terminal T15

CELL = feature("cello_cell_barcode", "cell_barcode", "whitelist",
               whitelist="Berrens et al. Supplementary Table 5, splintlig_spc_idx1–96")
UMI = feature("cello_umi", "umi", "random",
              note="original 22-nt NRY repeat design")

SWITCHED_CDNA_PARTS = (
    Segment("oligo(dT) handle", DT_HANDLE),
    Segment("oligo(dT)-derived tract", DT_TRACT, placeholder=True),
    Segment("full-length cDNA", "X" * 42, placeholder=True),
    Segment("first copied TSO riboguanosine", "C", "tso", inferred=True),
    Segment("template-switch handle complement", revcomp(TSO_DNA), "tso"),
)

LIGATED_CDNA = Construct([
    Segment("Nextera R2 priming site", NEXTERA_R2, "r2"),
    Segment("cell barcode 1 representative", BARCODE_1, "cbc", feature=CELL),
    Segment("barcode/UMI boundary", SPLINT_CONSTANT),
    Segment("22-nt RYN UMI", UMI_PATTERN, "umi", placeholder=True, feature=UMI),
    Segment("splint-derived junction", revcomp(TOP_SPLINT)),
    Segment("splint terminal dT15", "T" * 15),
    *SWITCHED_CDNA_PARTS,
], name="Representative ligated CELLO-seq first strand")
R1_PRIMER = Construct([Segment("NexteR1", NEXTERA_R1)], name="NexteR1")
R2_PRIMER = Construct([Segment("NexteR2", NEXTERA_R2)], name="NexteR2")
FIRST_COPY = PrimerExtension(
    LIGATED_CDNA, R1_PRIMER, len(NEXTERA_R1),
    "INFERRED: NexteR1 pairs when one copied TSO riboguanosine supplies its terminal base partner.",
)
PCR_DUPLEX = FIRST_COPY.product("Representative completed CELLO-seq duplex")
FAMILY_PCR = PCRGeometry.exact(
    PCR_DUPLEX, PCRPrimer("NexteR1", NEXTERA_R1, anneal_nt=len(NEXTERA_R1)),
    PCRPrimer("NexteR2", NEXTERA_R2, anneal_nt=len(NEXTERA_R2)),
    statement="INFERRED pair from Supplementary Table 5. The first NexteR1 copy creates the "
              "paired NexteR2 site. Both inward sites are checked on that derived duplex.",
)
AMP = PrimerExtension(
    PCR_DUPLEX, R2_PRIMER, len(NEXTERA_R2), "INFERRED reciprocal NexteR2 copy",
).product("Representative CELLO-seq PCR amplicon")
# Inferred SQK-LSK109 AMX ends. ONT Dorado 2.1.0 custom-primer documentation
# (bundle custom_primers.html.txt, lines 1390-1455) prints the LSK109 read-start
# motif AATGTACTTCGTTCAGTTACGTATTGCT and read-end motif AGCAATACGTAACTGAACGAAGT.
# The rear motif is the insert dA followed by the reverse complement of the
# front motif's ACTTCGTTCAGTTACGTATTGC, so that interval is the AMX duplex arm
# and the front motif's last T is the adapter 3' dT. These are vendor software
# recognition templates, not oligo orders. ONT does not publish the
# motor-protein-bearing leader beyond these bases.
AMX_FRONT = "AATGTACTTCGTTCAGTTACGTATTGCT"
AMX_REAR = "AGCAATACGTAACTGAACGAAGT"
AMX_LEADER_END = AMX_FRONT[:5]
AMX_ARM = AMX_FRONT[5:-1]
AMX_DT = AMX_FRONT[-1]
if AMX_REAR != "A" + revcomp(AMX_ARM):
    raise ValueError("Dorado LSK109 front and rear motifs must describe one AMX arm")
AMX_SOURCE = ("ONT Dorado 2.1.0 custom-primer documentation, SQK-LSK109 front/rear adapter "
              "motifs (software recognition templates)")


MOTOR_LEADER_LABEL = "[motor protein + leader and spacers; ONT does not publish them]"


def amx_leader():
    return Segment("ONT motor leader", "[motor protein + leader and spacers; ONT does not publish them]",
                   "r2", placeholder=True, inferred=True)


def amx_motor_strand():
    return [amx_leader(),
            Segment("AMX read-start bases", AMX_LEADER_END, "r2", inferred=True),
            Segment("AMX duplex arm", AMX_ARM, "r2", inferred=True),
            Segment("AMX 3′ dT", AMX_DT, "r2", inferred=True)]


FINAL_LIBRARY = Construct([
    *amx_motor_strand(),
    *AMP,
    Segment("insert 3′ dA", "A", inferred=True),
    Segment("AMX short strand", revcomp(AMX_ARM), "r2", inferred=True),
], name="ONT-adapted original CELLO-seq cDNA")

FINAL_CAPTION = ("INFERRED representative amplicon with the printed idx1 barcode and "
                 "22-nt NRY UMI. The modeled NexteR1 and NexteR2 products retain both "
                 "identifiers. INFERRED AMX bases come from ONT's LSK109 read motifs; "
                 "ONT does not publish the motor protein or leader.")
SEQ_PRIMERS = ()
SEQUENCING_MECHANISM = "nanopore_motor"
SEQUENCING_ENDING = ("There is no synthesis sequencing primer. The ONT motor meters the "
                     "adapted strand through the pore; the exact cell barcode and patterned "
                     "UMI are recovered inline and UMI families form corrected consensuses.")


def oligos():
    return (
        f"<b>Phosphorylated oligo(dT)</b> — 5′-/5Phos/{DT_OLIGO}-3′",
        f"<b>3′-amino-blocked TSO</b> — 5′-{TSO_WRITTEN}-3′",
        f"<b>Top splint</b> — 5′-{TOP_SPLINT}/3InvdT/-3′",
        f"<b>Bottom splint, idx1</b> — 5′-{BOTTOM_SPLINT}-3′",
        f"<b>Nextera R1 oligo</b> — 5′-{NEXTERA_R1}-3′",
        f"<b>Nextera R2 oligo</b> — 5′-{NEXTERA_R2}-3′",
    )


def _rt_scene() -> Scene:
    mrna = [Segment("transcript", "X" * 34, placeholder=True),
            Segment("poly(A)", "A" * 25)]
    primer = [Segment("phosphorylated dT handle", DT_HANDLE),
              Segment("dT25", "T" * 25), Segment("VN anchor", "VN", placeholder=True)]
    sc = Scene(); sc.strand("mRNA", mrna, label="polyadenylated full-length RNA")
    sc.anneal("dT oligo", primer, to="mRNA", pair=("dT25", "poly(A)"),
              unpaired=("phosphorylated dT handle", "VN anchor"),
              label="phosphorylated oligo(dT)", mod5="/5Phos/")
    sc.arrow("dT oligo", "SuperScript IV RT with betaine and ET SSB, 57 °C 10 min then 42 °C 120 min")
    sc.labels("dT oligo")
    return sc


def _template_switch_scene() -> Scene:
    cDNA = [Segment("oligo(dT) primer and cDNA", "X" * 38, placeholder=True),
            Segment("MMLV-added CCC", "CCC")]
    tso = [Segment("Nextera R1 / TSO handle", TSO_DNA, "tso"),
           Segment("three RNA G", "GGG")]
    sc = Scene(); sc.strand("first-strand cDNA", cDNA, label="full-length first strand")
    sc.anneal("TSO", tso, to="first-strand cDNA",
              pair=("three RNA G", "MMLV-added CCC"),
              unpaired=("Nextera R1 / TSO handle",), label="3′-amino-blocked TSO",
              mod3="/3Amn/")
    sc.arrow("TSO", "template switching")
    sc.labels("TSO")
    return sc


def splint_scene() -> Scene:
    top = [Segment("cDNA-handle splint arm", TOP_SPLINT[:40]),
           Segment("identifier splint arm", TOP_SPLINT[40:])]
    bottom = [
        Segment("Nextera R2 tail", NEXTERA_R2, "r2"),
        Segment("idx1 cell barcode", BARCODE_1, "cbc", feature=CELL),
        Segment("barcode/UMI boundary", SPLINT_CONSTANT),
        Segment("22-nt NRY UMI", UMI_PATTERN, "umi", placeholder=True, feature=UMI),
        Segment("identifier-arm complement", revcomp(TOP_SPLINT[40:])),
        Segment("cDNA-handle-arm complement", revcomp(TOP_SPLINT[:40])),
        Segment("terminal dT15", "T" * 15),
    ]
    sc = Scene(); sc.strand("top splint", top, label="top splint", mod3="/3InvdT/")
    sc.anneal("bottom splint", bottom, to="top splint",
              pair=("identifier-arm complement", "identifier splint arm"),
              unpaired=("Nextera R2 tail", "idx1 cell barcode", "barcode/UMI boundary",
                        "22-nt NRY UMI", "terminal dT15"), label="bottom splint idx1")
    sc.ligation_end("bottom splint", "terminal dT15", kind="splinted",
                    polarity="3-prime", owner="adapter",
                    text="3′ splinted ligation end presented to phosphorylated cDNA")
    sc.labels("bottom splint")
    return sc


def _ligated_scene() -> Scene:
    sc = Scene()
    sc.strand("ligated cDNA", list(LIGATED_CDNA), label="INFERRED representative ligated cDNA")
    sc.junction("ligated cDNA", "splint terminal dT15", "oligo(dT) handle", "HiFi Taq ligation")
    sc.labels("ligated cDNA")
    return sc


def _cleaned_amplicon_view() -> Scene:
    return Scene.duplex(list(AMP), label="INFERRED representative purified PCR amplicon")


ONT_END_PREP_SOURCE = (
    "ONT SQK-LSK109 Ligation sequencing amplicons, §4 End-prep; "
    "NEB E7546S/L Ultra II End Repair/dA-Tailing Module, manual v4.0, p. 1"
)


def _end_prepared_amplicon_view(amplicon: Scene) -> Scene:
    return dA_tailed_scene(
        EndPreparedDuplex(Construct(amplicon.strands["top"].segs),
                          five_prime_phosphates=(True, True), overhang_inferred=True),
        label="INFERRED kit recipient — PCR duplex with 5′ phosphates and opposed 3′ dA",
    )


def _ont_stock_view() -> Scene:
    scene = Scene()
    scene.strand("AMX motor strand", amx_motor_strand(),
                 label="INFERRED — LSK109 AMX from ONT's LSK109 read motifs")
    scene.anneal("AMX short strand", [Segment("AMX short strand", revcomp(AMX_ARM), "r2", inferred=True)],
                 to="AMX motor strand", pair=("AMX short strand", "AMX duplex arm"),
                 label="INFERRED — AMX short strand")
    scene.ligation_end("AMX motor strand", "AMX 3′ dT", kind="cohesive", polarity="3-prime",
                       owner="adapter", text="inferred 3′ dT")
    return scene


def _ont_ligation_geometry(amplicon: Scene, stock: Scene) -> AdapterLigationGeometry:
    return AdapterLigationGeometry.known(
        "cohesive", amplicon, stock,
        statement="The selected mouse two-cell blastomere branch uses SQK-LSK109. Its amplicon "
                  "guide names E7546, which leaves 5′-phosphorylated duplexes with 3′ dA tails. "
                  "INFERRED AMX end: ONT's Dorado LSK109 front and rear read motifs give a "
                  "22-bp duplex arm with a 3′ dT on the motor strand. ONT does not publish "
                  "the motor protein, leader, spacers or the AMX 5′ terminal groups.",
    )


def _ont_library_view(precursor: Scene, stock: Scene) -> Scene:
    """Both dA-tailed ends carry an inferred AMX arm; ONT does not publish the motor leader."""
    *amplicon, _ = precursor.strands["top"].segs
    left_dt = Segment("left AMX dT:insert dA", AMX_DT, bottom="A", inferred=True)
    right_da = Segment("right insert dA:AMX dT", "A", bottom=AMX_DT, inferred=True)
    left_arm = Segment("left AMX duplex arm", AMX_ARM, "r2", inferred=True)
    right_arm = Segment("right AMX duplex arm", revcomp(AMX_ARM), "r2", inferred=True)
    # Dorado's front template adds AATGT 5' of each arm (class b).  ONT does not publish the
    # partner strand beyond the 22-nt arm, so the AATGT bases are drawn unpaired.
    left_lead = Segment("left AMX read-start bases", AMX_LEADER_END, "r2", inferred=True)
    right_lead = Segment("right AMX read-start bases", AMX_LEADER_END, "r2", inferred=True)
    top = [left_lead, left_arm, left_dt, *amplicon, right_da, right_arm]
    label = "INFERRED — AMX ligated at both dA-tailed ends"
    view = Scene()
    view.strand("top", top, label=label, mod5=MOTOR_LEADER_LABEL)
    view.anneal("bottom", [right_lead, *complement_segments(top)[:-1]], to="top",
                pair=(left_arm.name + "'", left_arm.name), label=label, mod5=MOTOR_LEADER_LABEL)
    view.junction("top", left_dt.name, amplicon[0].name, "inferred AMX ligation")
    view.junction("top", amplicon[-1].name, right_da.name, "inferred AMX ligation")
    return view



def workflow() -> Workflow:
    wf = Workflow(MolecularState("Poly(A)-primed RNA", tuple(_rt_scene().rows())))
    wf.react("Reverse-transcribe at high temperature and template-switch",
             _template_switch_scene().rows(), name="Full-length first-strand cDNA",
             note="The TSO carries the exact Nextera R1-derived handle and a 3′ amino block that suppresses TSO-primed artefacts. Exonuclease I (37 °C 1 h) then digests residual oligos and 95 °C 3 min denatures enzyme and cDNA.")
    graph = protocol_graph()
    geometry = graph.steps["identifier_ligation"].geometry
    wf.ligate_adapter("Ligate the preannealed identifier splint to cDNA",
                      geometry, graph.materials["identifier_ligated_cdna"].state.rows(),
                      name="Cell- and molecule-indexed cDNA",
                      note="Splints are pre-annealed (95 °C, 1 °C steps to 4 °C); HiFi Taq ligase with NAD+ ligates at 55 °C 1 h. INFERRED junction: the bottom-splint 3′ T15 is drawn joined to the phosphorylated oligo(dT)-derived cDNA end; the nick template is not described. Proteinase K, pooling and 0.5× AMPure XP clean-up follow.")
    wf.react("INFERRED — check the first NexteR1 copy", FIRST_COPY.rows(),
             name="NexteR1 annealed to the ligated first strand", note=FIRST_COPY.statement)
    wf.pcr("PCR-amplify deliberately to create UMI families", FAMILY_PCR,
           duplex_rows(AMP, label="Duplicate family for consensus correction"),
           note="A separate proxy qPCR guides production cycling. Amplicons are bead-purified.")
    wf.react("INFERRED — end-prepare amplicons for ONT ligation",
             graph.materials["ont_end_prepared_families"].state.rows(),
             name="Representative dA-tailed amplicon",
             note="The matching ONT amplicon kit uses E7546, with a 5′ phosphate and 3′ dA at each prepared end.")
    wf.ligate_adapter("INFERRED amplicon view — attach the ONT motor adapter",
                      graph.steps["ont_ligation"].geometry,
                      graph.materials["ont_adapted_families"].state.rows(),
                      name="ONT-adapted CELLO-seq library",
                      note="Table S5 supplies the oligos. Primer assignment, the splint junction and the AMX arm are inferred; ONT does not publish the motor leader.")
    wf.react("INFERRED — bind adapter-ligated DNA and wash the retained beads",
             graph.materials["ont_washed_bead_stock"].state.rows(),
             name="Washed bead fraction",
             note="The LSK109 amplicon guide lists two possible wash buffers. The study choice remains unassigned.")
    wf.react("INFERRED — elute the motor-adapted cDNA and transfer the supernatant",
             graph.materials["library"].state.rows(), name="Purified ONT-adapted duplex")
    return wf


def protocol_graph() -> ProtocolGraph:
    source = "Defining source: https://doi.org/10.1038/s41587-021-01093-1"
    graph = ProtocolGraph("CELLO-seq", authority=source)
    rna = graph.input("rna", "polyadenylated single-cell RNA",
                      MaterialKind.BIOLOGICAL, primary=True)
    dt = graph.input("dt_primer", "5'-phosphorylated oligo(dT) primer",
                     MaterialKind.OLIGO)
    rt = graph.input("reverse_transcriptase", "SuperScript IV reverse transcriptase",
                     MaterialKind.CATALYST)
    first = graph.product("first_strand", "phosphorylated full-length first-strand cDNA",
                          MaterialKind.MOLECULAR)
    graph.react("reverse_transcription", "Reverse-transcribe full-length polyadenylated RNA",
                StepKind.REVERSE_TRANSCRIPTION,
                ((rna, InputRole.TEMPLATE), (dt, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (first,))
    tso = graph.input("tso", "3'-amino-blocked template-switch oligo",
                      MaterialKind.OLIGO)
    switched_state = Scene()
    switched_state.strand("cDNA", SWITCHED_CDNA_PARTS, mod5="/5Phos/",
                          label="Representative template-switched cDNA")
    switched = graph.product("switched_cdna", "template-switched full-length cDNA",
                             MaterialKind.MOLECULAR, state=switched_state, inferred=True)
    graph.react("template_switch", "Install the Nextera R1-derived handle by template switching",
                StepKind.TEMPLATE_SWITCHING,
                ((first, InputRole.TEMPLATE), (tso, InputRole.STRUCTURAL),
                 (rt, InputRole.CATALYST)), (switched,))
    exo_source = "Published CELLO-seq Methods, reverse transcription, PMC7614850 JATS line 179"
    exo = graph.input("exonuclease_i", "Exonuclease I (NEB M0568)", MaterialKind.CATALYST,
                      source=exo_source)
    exo_buffer = graph.input("exonuclease_buffer", "Separately added CutSmart buffer",
                             MaterialKind.CONDITION, source=exo_source)
    exo_conditions = graph.input("exonuclease_conditions", "37 °C for 1 hour", MaterialKind.CONDITION,
                                 source=exo_source)
    oligos_digested = graph.product("oligos_digested_cdna", "cDNA mixture after digestion of residual oligos",
                                    MaterialKind.MOLECULAR, state=switched.state, inferred=True)
    graph.react("digest_free_oligos", "Digest residual oligos after reverse transcription",
                StepKind.DIGESTION, ((switched,InputRole.TEMPLATE),(exo,InputRole.CATALYST),
                                     (exo_buffer, InputRole.CONDITION), (exo_conditions, InputRole.CONDITION)),
                (oligos_digested,), source=exo_source)
    exo_heat = graph.input("exonuclease_heat", "95 °C for 3 minutes", MaterialKind.CONDITION,
                           source=exo_source)
    heated_cdna = graph.product("splint_ready_cdna", "Heat-treated cDNA mixture for splint ligation",
                                MaterialKind.MOLECULAR, state=oligos_digested.state, inferred=True)
    graph.react("inactivate_exonuclease", "Heat-inactivate exonuclease and denature cDNA",
                StepKind.THERMAL_TREATMENT, ((oligos_digested,InputRole.TEMPLATE),
                                             (exo_heat,InputRole.CONDITION)),
                (heated_cdna,), source=exo_source)
    graph.declare_reviewed_scope((exo.id, exo_buffer.id, exo_conditions.id, "digest_free_oligos",
                                  exo_heat.id, "inactivate_exonuclease"), exo_source)
    splint = graph.input("identifier_splint", "cell-barcode/22-nt-UMI splint duplex",
                         MaterialKind.ADAPTER, state=splint_scene())
    ligase = graph.input("hifi_ligase", "HiFi Taq DNA ligase",
                         MaterialKind.CATALYST)
    ligated = graph.product("identifier_ligated_cdna", "cell- and molecule-indexed full-length cDNA",
                            MaterialKind.MOLECULAR, state=_ligated_scene(),
                            chemical_state=LIGATED_CDNA, inferred=True)
    geometry = AdapterLigationGeometry.known(
        "splinted", splint.state, heated_cdna.state,
        statement="Supplementary Table 5 prints both splint strands, the idx1 barcode, 22-nt NRY UMI, inverted-dT block and terminal T15; the nick template joining the T15 3′ end to the cDNA 5′ phosphate is not described in the Methods (model interpretation of Fig. 1A).")
    graph.react("identifier_ligation", "Splint-ligate the cell barcode and UMI to cDNA",
                StepKind.LIGATION,
                ((heated_cdna, InputRole.TEMPLATE), (splint, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (ligated,), geometry=geometry)
    primer_note = source + " (Methods name only 'forward and reverse PCR primers'; Nextera R1/R2 from Table S5 inferred from the TSO and bottom-splint handles)"
    r1 = graph.input("nextera_r1", "Nextera R1 PCR primer (inferred identity)",
                     MaterialKind.OLIGO, state=R1_PRIMER, inferred=True, source=primer_note)
    r2 = graph.input("nextera_r2", "Nextera R2 PCR primer (inferred identity)",
                     MaterialKind.OLIGO, state=R2_PRIMER, inferred=True, source=primer_note)
    proteinase = graph.input("proteinase_k", "Proteinase K for post-ligation digestion", MaterialKind.CATALYST)
    digested = graph.product("post_proteinase_cdna", "Proteinase K-treated ligation preparation",
                             MaterialKind.MOLECULAR, state=ligated.state, chemical_state=LIGATED_CDNA, inferred=True)
    graph.react("post_ligation_proteinase", "Digest residual protein before pooling",
                StepKind.DEPROTEINIZATION, ((ligated, InputRole.TEMPLATE),
                                          (proteinase, InputRole.CATALYST)), (digested,))
    other_cells = graph.input("other_cell_products", "Other independently ligated cell preparations",
                              MaterialKind.MOLECULAR)
    pooled = graph.product("pooled_ligations", "Pooled barcoded cDNA",
                           MaterialKind.MOLECULAR, state=ligated.state, chemical_state=LIGATED_CDNA, inferred=True)
    graph.react("pool_cdna", "Pool individual barcoded cDNA preparations", StepKind.POOL,
                ((digested, InputRole.TEMPLATE), (other_cells, InputRole.TEMPLATE)), (pooled,))
    beads = graph.input("pool_cleanup_beads", "Post-ligation AMPure XP", MaterialKind.SELECTION)
    cleaned = graph.product("cleaned_ligations", "Purified pooled cDNA", MaterialKind.MOLECULAR,
                            state=ligated.state, chemical_state=LIGATED_CDNA, inferred=True)
    waste = graph.product("pool_cleanup_waste", "Removed ligation cleanup fraction", MaterialKind.WASTE)
    graph.react("pool_cleanup", "Purify pooled ligations", StepKind.CLEANUP,
                ((pooled, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (cleaned, waste))
    graph.discard(waste, "Removed during bead purification.")
    qc_input = graph.product("proxy_qpcr_input", "0.75 µL proxy qPCR aliquot",
                             MaterialKind.MOLECULAR, state=ligated.state, chemical_state=LIGATED_CDNA, inferred=True)
    production = graph.product("family_pcr_input", "Retained production preparation",
                               MaterialKind.MOLECULAR, state=ligated.state, chemical_state=LIGATED_CDNA, inferred=True)
    graph.react("allocate_pcr", "Separate the proxy qPCR aliquot from production",
                StepKind.SPLIT, ((cleaned, InputRole.TEMPLATE),), (production, qc_input))
    polymerase = graph.input("pcr_polymerase", "KAPA HiFi Uracil+ hot-start polymerase",
                             MaterialKind.CATALYST)
    dye = graph.input("evagreen", "EvaGreen for proxy qPCR", MaterialKind.CONDITION)
    first_duplex = Scene()
    first_duplex.strand("ligated template", list(LIGATED_CDNA))
    first_duplex.anneal(
        "NexteR1 copy", list(PCR_DUPLEX), to="ligated template",
        pair=("NexteR1", "template-switch handle complement"),
        shift=FIRST_COPY.site()[0] - LIGATED_CDNA.span("template-switch handle complement")[0],
        unpaired=tuple(part.name for part in PCR_DUPLEX if part.placeholder))
    qc_duplex = graph.product(
        "proxy_qpcr_first_duplex", "Representative paired strands in the proxy qPCR",
        MaterialKind.MOLECULAR, state=first_duplex, chemical_state=PCR_DUPLEX, inferred=True)
    graph.react("proxy_qpcr_first_copy", "INFERRED — first NexteR1 copy in the proxy qPCR",
                StepKind.EXTENSION,
                ((qc_input, InputRole.TEMPLATE), (r1, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST), (dye, InputRole.CONDITION)),
                (qc_duplex,), geometry=FIRST_COPY)
    production_duplex = graph.product(
        "family_pcr_first_duplex", "Representative paired strands in the production PCR",
        MaterialKind.MOLECULAR, state=first_duplex, chemical_state=PCR_DUPLEX, inferred=True)
    graph.react("family_pcr_first_copy", "INFERRED — first NexteR1 copy in the production PCR",
                StepKind.EXTENSION,
                ((production, InputRole.TEMPLATE), (r1, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST)),
                (production_duplex,), geometry=FIRST_COPY)
    qc = graph.product("proxy_qpcr", "Analytical proxy qPCR product", MaterialKind.QC,
                       state=AMP)
    graph.react("proxy_qpcr_assay", "Use proxy qPCR to guide production cycling",
                StepKind.PCR, ((qc_duplex, InputRole.TEMPLATE), (r1, InputRole.STRUCTURAL),
                               (r2, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                               (dye, InputRole.CONDITION)), (qc,), geometry=FAMILY_PCR)
    graph.mark_terminal(Terminal(qc.id, Disposition.QC, "Analytical aliquot stays separate."))
    families = graph.product("umi_families", "Amplified UMI duplicate families",
                             MaterialKind.MOLECULAR, state=AMP)
    graph.react("family_pcr", "PCR-amplify to create UMI families for consensus correction",
                StepKind.PCR,
                ((production_duplex, InputRole.TEMPLATE), (r1, InputRole.STRUCTURAL),
                 (r2, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (families,), geometry=FAMILY_PCR)
    pcr_beads = graph.input("pcr_cleanup_beads", "Post-PCR AMPure XP", MaterialKind.SELECTION)
    cleaned_families = graph.product("cleaned_umi_families", "Purified UMI duplicate families",
                                     MaterialKind.MOLECULAR, state=_cleaned_amplicon_view())
    pcr_waste = graph.product("pcr_cleanup_waste", "Removed PCR cleanup fraction", MaterialKind.WASTE)
    graph.react("pcr_cleanup", "Purify PCR amplicons before ONT preparation", StepKind.CLEANUP,
                ((families, InputRole.TEMPLATE), (pcr_beads, InputRole.SELECTION)),
                (cleaned_families, pcr_waste))
    graph.discard(pcr_waste, "Removed during bead purification.")
    ont_source = ("Berrens et al., Long reads, PMC7614850 line 207; "
                  "ONT SQK-LSK109 Ligation sequencing amplicons, Adapter ligation and clean-up")
    ont_input = graph.product("ont_prep_input", "200 fmol selected for ONT library preparation",
                              MaterialKind.MOLECULAR, state=cleaned_families.state)
    reserve = graph.product("ont_prep_reserve", "Remaining purified family stock, if any",
                            MaterialKind.MOLECULAR, state=cleaned_families.state)
    graph.react("allocate_ont_prep", "Select the reported 200 fmol before kit preparation",
                StepKind.SPLIT, ((cleaned_families, InputRole.TEMPLATE),), (ont_input, reserve),
                changes_molecule=False, source=ont_source)
    graph.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                                 "The article gives the selected amount. Residual stock is unassigned."))
    ont_end_mix = graph.input("ont_end_mix", "ONT kit-family Ultra II End Repair/dA-Tailing module",
                             MaterialKind.CATALYST, source=ONT_END_PREP_SOURCE, inferred=True)
    prepared_families = graph.product("ont_end_prepared_families", "Representative end-prepared PCR amplicons",
                                      MaterialKind.MOLECULAR,
                                      state=_end_prepared_amplicon_view(ont_input.state), inferred=True)
    graph.react("ont_end_prepare", "INFERRED — end-prepare CELLO-seq amplicons for ONT",
                StepKind.END_REPAIR,
                ((ont_input, InputRole.TEMPLATE), (ont_end_mix, InputRole.CATALYST)),
                (prepared_families,), source=ONT_END_PREP_SOURCE)
    graph.declare_reviewed_scope(("ont_end_mix", "ont_end_prepare"), ONT_END_PREP_SOURCE)
    motor_ligase = graph.input("motor_ligase", "ONT kit-family Quick T4 DNA ligase",
                              MaterialKind.CATALYST, source=ont_source, inferred=True)
    motor_ligation_buffer = graph.input("motor_ligation_buffer", "ONT Ligation Buffer (LNB) in the amplicon guide",
                                         MaterialKind.CONDITION, source=ont_source, inferred=True)
    graph.declare_reviewed_scope(("motor_ligation_buffer",), ont_source)
    ont = graph.input("ont_adapter", "LSK109 Adapter Mix (AMX); inferred DNA strands, motor and leader not published",
                      MaterialKind.ADAPTER, state=_ont_stock_view(), source=ont_source, inferred=True)
    adapted_families = graph.product("ont_adapted_families", "Motor-adapted cDNA preparation",
                                     MaterialKind.MOLECULAR, state=_ont_library_view(prepared_families.state, ont.state),
                                     inferred=True, source=ont_source)
    graph.react("ont_ligation", "INFERRED amplicon view — attach the ONT motor adapter",
                StepKind.LIGATION,
                ((prepared_families, InputRole.TEMPLATE), (ont, InputRole.STRUCTURAL),
                 (motor_ligase, InputRole.CATALYST), (motor_ligation_buffer, InputRole.CONDITION)),
                (adapted_families,), geometry=_ont_ligation_geometry(prepared_families.state, ont.state),
                source=ont_source)
    cleanup = graph.input("ont_cleanup_beads", "Post-ligation AMPure XP",
                          MaterialKind.SELECTION, inferred=True, source=ont_source)
    wash_buffer = graph.input("ont_cleanup_wash", "LFB or SFB from the amplicon kit guide; study choice open",
                              MaterialKind.SELECTION, inferred=True, source=ont_source)
    bound = graph.product("ont_bound_adapted_families", "Adapter-ligated DNA retained on cleanup beads",
                          MaterialKind.MOLECULAR,state=adapted_families.state,
                          inferred=True,source=ont_source)
    supernatant = graph.product("ont_cleanup_supernatant","Removed post-binding supernatant",
                                MaterialKind.WASTE)
    graph.react("ont_bind_cleanup", "INFERRED — bind adapter-ligated cDNA and separate the supernatant",
                StepKind.CLEANUP, ((adapted_families,InputRole.TEMPLATE),(cleanup,InputRole.SELECTION)),
                (bound,supernatant),changes_molecule=False,source=ont_source)
    graph.discard(supernatant,"Outside the retained bead fraction in the kit reference.")
    washed = graph.product("ont_washed_bead_stock", "Retained and washed adapter-ligated bead fraction",
                           MaterialKind.MOLECULAR, state=bound.state,inferred=True,source=ont_source)
    waste = graph.product("ont_cleanup_waste", "Removed post-ligation washes", MaterialKind.WASTE)
    graph.react("ont_cleanup", "INFERRED — wash the retained adapter-ligated fraction",
                StepKind.CLEANUP, ((bound,InputRole.TEMPLATE),(wash_buffer,InputRole.SELECTION)),
                (washed,waste),changes_molecule=False,source=ont_source)
    graph.discard(waste,"The kit provides two wash buffers. Study buffer and size effects remain unassigned.")
    graph.declare_reviewed_scope(("ont_bind_cleanup",),ont_source)
    eluent = graph.input("ont_elution_buffer", "Elution Buffer (EB) from the amplicon kit guide",
                         MaterialKind.CONDITION, inferred=True, source=ont_source)
    library = graph.product("library", FINAL_LIBRARY.name, MaterialKind.LIBRARY,
                            state=washed.state, inferred=True, source=ont_source)
    spent = graph.product("ont_spent_beads", "Cleared beads after recovering the eluate",
                          MaterialKind.WASTE)
    graph.react("ont_elute_library", "INFERRED — elute the motor-adapted cDNA and transfer the supernatant",
                StepKind.CLEANUP, ((washed, InputRole.TEMPLATE), (eluent, InputRole.CONDITION)),
                (library, spent), changes_molecule=False, source=ont_source)
    graph.discard(spent, "The kit reference retains the eluate after magnetic separation.")
    graph.declare_reviewed_scope((wash_buffer.id, eluent.id, "ont_elute_library"), ont_source)
    load_input = graph.product("ont_loading_input", "Selected post-cleanup sequencing contribution",
                               MaterialKind.MOLECULAR, state=library.state, inferred=True)
    rest = graph.product("ont_library_remainder", "Any library stock outside the loading contribution",
                         MaterialKind.LIBRARY, state=library.state, inferred=True)
    graph.react("allocate_ont_load", "Select the recovered library contribution for the MinION run",
                StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (load_input, rest),
                changes_molecule=False, source=ont_source)
    graph.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                                 "The article gives the amount submitted to kit preparation, "
                                 "with the final load and any residual amount unassigned."))
    flowcell = graph.input("ont_flowcell", "One MinION R9.4.1 flow cell",
                           MaterialKind.CONDITION, source=ont_source)
    loaded = graph.product("ont_loaded_library", "Mouse two-cell blastomere library at acquisition",
                           MaterialKind.LIBRARY, state=load_input.state, inferred=True)
    graph.react("load_ont", "Present the selected adapter-ligated cDNA for native nanopore sequencing",
                StepKind.GENERIC, ((load_input, InputRole.TEMPLATE), (flowcell, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=ont_source)
    graph.declare_reviewed_scope(("allocate_ont_load", flowcell.id, "load_ont", loaded.id), ont_source)
    graph.sequence(loaded, SequencingPlan(
        limitation="This graph follows the mouse two-cell blastomere SQK-LSK109 library "
                   "sequenced on a MinION R9.4.1 flow cell. SQK-LSK110 applies to the "
                   "separate mESC route. The source extracts sample barcodes and UMIs before using the "
                   "transcript-derived sequence. The AMX strands are inferred from ONT Dorado LSK109 templates; ONT does not publish the motor leader and optional workups are unassigned.",
        acquired_roles=("Nanopore strand",),
        read_uses={"Nanopore strand": "extract_then_include"}))
    graph.declare_reviewed_scope((
        "rna", "dt_primer", "reverse_transcriptase", "reverse_transcription",
        "tso", "template_switch", "identifier_splint", "hifi_ligase",
        "identifier_ligation", "nextera_r1", "nextera_r2", "pcr_polymerase",
        "proteinase_k", "post_ligation_proteinase", "other_cell_products", "pool_cdna",
        "pool_cleanup_beads", "pool_cleanup", "allocate_pcr", "evagreen",
        "proxy_qpcr_first_copy", "proxy_qpcr_first_duplex", "family_pcr_first_copy",
        "family_pcr_first_duplex", "proxy_qpcr_assay", "family_pcr", "pcr_cleanup_beads", "pcr_cleanup",
        "allocate_ont_prep", "ont_prep_input", "ont_prep_reserve", "motor_ligase", "ont_adapter", "ont_ligation",
        "ont_cleanup_beads", "ont_cleanup", "library"), source)
    return graph.require_publishable()
