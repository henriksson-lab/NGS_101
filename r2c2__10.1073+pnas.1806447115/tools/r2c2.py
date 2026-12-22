"""Molecular model for the original R2C2 full-length-cDNA protocol."""
from __future__ import annotations
from copy import deepcopy
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import nanopore_library as ont
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow,
                      annotation_rows, complement_segments, feature, revcomp)
from adapter_ligation import AdapterLigationGeometry
from circular import CircularizationGeometry, ClosedCircle
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_handoff import declare_input_origin
from pcr import PCRGeometry, PCRPrimer
from protocol_model import molecule, role
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)

TITLE = "R2C2 — rolling circle to concatemeric consensus"
SOURCE = ('Defining source: <a href="https://doi.org/10.1073/pnas.1806447115">'
          'Volden et al., <i>PNAS</i> (2018)</a>.')


def seg(name, top, tag=None, **kw):
    return Segment(name, top, tag, **kw)


def duplex_rows(con, label=""):
    unknown = tuple(s.name + "'" for s in con if s.is_role_token())
    return [*Scene.duplex(list(con), label=label, unpaired=unknown).rows(),
            *annotation_rows(con)]


TSO_INDEX = feature("r2c2.tso-index", "sample_index", "combinatorial",
                    note="7-nt index introduced by the Tn5Prime TSO")
PCR_INDEX = feature("r2c2.pcr-index", "sample_index", "combinatorial",
                    note="8-nt Nextera A index introduced during cDNA PCR")

# Supplementary Table S3, shared ISPCR end and Lambda_F_ISPCR splint overlap.
ISPCR = "AAGCAGTGGTATCAACGCAGAGT"
SPLINT_ISPCR_OVERLAP = "ACTCTGCGTTGATACCACTGCTT"

# Original Table S3, the study-linked C3POa initial Splint1, and NC_001416.1:25989–26272.
SPLINT_SOURCE = ("Volden et al. 2018, DNA Splint Amplification and Table S3; C3POa splint.fasta "
                 "at fe3700369785f62964332483e3533f85916603fb; NC_001416.1 positions 25989–26272")
LAMBDA_SPLINT = (
    "TGAGGCTGATGAGTTCCATATTTGAAAAGTTTTCATCACTACTTAGTTTTTTGATAGCTTCAAGCCAGAGTT"
    "GTCTTTTTCTATCTACTCTCATACAACCAATAAATGCTGAAATGAATTCTAAGCGGAGATCGCCTAGTGATT"
    "TTAAACTATTGCTGGCAGCATTCTTGAGTCCAATATAAAAGTATTGTGTACCTTTTGCTGGGTCAGGTTGTT"
    "CTTTAGGAGGAGTAAAAGGATCAAATGCACTAAACGAAACTGAAACAAGCGATCGAAAATATCCCTTT"
)
LAMBDA_F_BINDING = "AAAGGGATATTTTCGATCGCTTG"
LAMBDA_R_BINDING = "TGAGGCTGATGAGTTCCATATTTG"
SPLINT_NEXTERA_OVERLAP = "ATCTCGGTGGTCGCCGTATCATT"
NEXTERA_UNIVERSAL = "AATGATACGGCGACCACCGAGATCTACAC"
TSO_NEXTERA_ARM = "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG"

# ISPCR-first orientation is the first-strand cDNA 5′→3′ orientation. Both cell
# identifiers are on the reverse-complemented TSO/Nextera A side of the insert.
HUMAN_CDNA = Construct((
    seg("ISPCR end", ISPCR, "p5"),
    seg("Oligo-dT tract", "AC" + "T" * 30, inferred=True),
    role("dT anchor", length_bp=2),
    role("B-cell cDNA"),
    role("Switch junction"),
    seg("Copied TSO flank", revcomp("TGGT"), inferred=True),
    seg("7-nt TSO index", "N" * 7, "cbc", feature=TSO_INDEX, inferred=True),
    seg("TSO Nextera arm", revcomp(TSO_NEXTERA_ARM), inferred=True),
    seg("8-nt Nextera A index", "N" * 8, "cbc", feature=PCR_INDEX, inferred=True),
    seg("Nextera A end", revcomp(NEXTERA_UNIVERSAL), "p7", inferred=True),
), name="B-cell indexed cDNA, ISPCR-first orientation")

# The complete lambda sequence is known. Show the terminal PCR contact windows
# with an explicitly elided middle, keeping multi-repeat views legible.
LAMBDA_REGIONAL = (
    seg("Lambda first primer interval", LAMBDA_SPLINT[:len(LAMBDA_R_BINDING)], "r2"),
    role("Lambda middle", length_bp=len(LAMBDA_SPLINT) - len(LAMBDA_R_BINDING) - len(LAMBDA_F_BINDING)),
    seg("Lambda last primer interval", LAMBDA_SPLINT[-len(LAMBDA_F_BINDING):], "r2"),
)
HUMAN_SPLINT = Construct((
    seg("Nextera overlap", SPLINT_NEXTERA_OVERLAP, "p7"),
    *LAMBDA_REGIONAL,
    seg("ISPCR overlap", ISPCR, "p5"),
), name="Inferred lambda splint duplex with both terminal overlaps")

# Show the complementary circular template to make the chosen phi29 daughter
# an actual reverse-complement copy in the ISPCR-first orientation.
_human_circle_parts = complement_segments((*HUMAN_CDNA.segments, *LAMBDA_REGIONAL), suffix="")
HUMAN_CIRCLE = ClosedCircle(
    Construct(_human_circle_parts, name="Complementary strand of the assembled B-cell circle"),
    _human_circle_parts[-1].name, _human_circle_parts[0].name,
)


# SIRV E2 aliquots carry the same Tn5Prime ends (Methods lines 145-149 and Table S3);
# only the insert differs. Both routes use the one lambda splint (Methods line 157).
CDNA = Construct((
    *HUMAN_CDNA.segments[:3],
    role("SIRV E2 cDNA"),
    *HUMAN_CDNA.segments[4:],
), name="SIRV E2 indexed cDNA, ISPCR-first orientation")
SPLINT = HUMAN_SPLINT
_sirv_circle_parts = complement_segments((*CDNA.segments, *LAMBDA_REGIONAL), suffix="")
CIRCLE = ClosedCircle(
    Construct(_sirv_circle_parts, name="Complementary strand of the assembled SIRV circle"),
    _sirv_circle_parts[-1].name, _sirv_circle_parts[0].name,
)
# Page reference repeat unit in the ISPCR-first orientation of the RCA daughter.
CIRCLE_TEMPLATE = Construct((*CDNA.segments, *LAMBDA_REGIONAL), name="R2C2 SIRV repeat unit")


def circle_rows_model():
    return CIRCLE.rows("Gibson-assembled covalent circle")


def rca_construct(copies=3, *, template=CIRCLE_TEMPLATE):
    """A repeat reference in the orientation of one strand of the duplex circle."""
    # Exact hexamer landing is stochastic, so show units rather than fabricate one site.
    parts = []
    for i in range(copies):
        for s in template:
            parts.append(seg(f"copy {i + 1}: {s.name}", s.top, s.tag,
                             placeholder=s.placeholder, inferred=s.inferred,
                             bottom=s.bottom, feature=s.feature, length_bp=s.length_bp))
    return Construct(parts, name=f"{copies}-repeat R2C2 RCA concatemer")


def branched_rca_scene(template, *, regional=False):
    """Selected strand products from random-primed phi29 copying."""
    sc = Scene()
    sc.strand("primary RCA product", list(rca_construct(3, template=template)), label="primary RCA strand", repeat_template=regional)
    sc.strand("displaced branch 1", list(rca_construct(2, template=template)), label="displaced branch", repeat_template=regional)
    sc.strand("displaced branch 2", list(rca_construct(1, template=template)), label="short displaced branch", repeat_template=regional)
    return sc


def branched_rca_rows():
    return branched_rca_scene(CIRCLE_TEMPLATE).rows()


def debranched_rca_scene(product=None, *, regional=False):
    """A selected linear concatemer released from the branched RCA network."""
    product = product or rca_construct()
    sc = Scene()
    sc.strand("debranched concatemer", list(product), label=product.name,
              repeat_template=regional)
    sc.labels("debranched concatemer")
    return sc


def debranched_rca_rows():
    return [*debranched_rca_scene().rows(), *annotation_rows(rca_construct())]


def lsk108_end_preparation(core=None):
    return dA_tailed_scene(
        EndPreparedDuplex(core if core is not None else rca_construct(),
                          five_prime_phosphate=False, overhang_inferred=True),
        label="INFERRED — historical SQK-LSK108 dA-tailed concatemer",
    )


def ont_adapter_stock():
    return ont.ligation_adapter_scene(ont.ligation_adapter("SQK-LSK108"), name="LSK108 AMX",
                                      declare_end=False)


def sections():
    linear = duplex_rows(CDNA, "full-length cDNA")
    circ = circle_rows_model()
    return [
        ("Gibson assembly with terminally complementary DNA splint", circ,
         "NEBuilder HiFi joins both cDNA ends to the roughly 200-bp lambda-DNA splint."),
        ("Exonuclease I, III and lambda exonuclease", circ,
         "Linear DNA is digested; closed circles are retained."),
        ("Random-hexamer phi29 rolling-circle amplification", branched_rca_rows(),
         "Each circle yields a branched high-molecular-weight tandem-repeat product."),
        ("T7 endonuclease debranching and >2-kb selection", debranched_rca_rows(),
         "Debranched concatemers are the input to the ONT 1D ligation library workflow."),
    ], linear

INITIAL_NAME = "Indexed full-length ds cDNA"
INITIAL_ROWS = tuple(duplex_rows(CDNA, "full-length cDNA"))

def workflow():
    steps, _ = sections()
    wf = Workflow(MolecularState(INITIAL_NAME, INITIAL_ROWS))
    for action, rows, note in steps:
        wf.react(action, rows, note=note)
    prepared = lsk108_end_preparation()
    wf.react("INFERRED — end repair and dA-tail without shearing", prepared.rows())
    geometry = AdapterLigationGeometry.unavailable(
        "The historical SQK-LSK108 guide supports dA-tailing before ligation. "
        "The exact SIRV adapter ends remain open.", prepared, ont_adapter_stock())
    wf.ligate_adapter("Attach ONT 1D adapters", geometry, final_rows(),
                      name="motor-loaded R2C2 nanopore library",
                      note="The size-selected concatemer enters the delegated kit workflow.")
    return wf


def final_library(core=None):
    if core is None:
        core = rca_construct()
    # INFERRED LSK108 AMX: 22-nt arm + dT and the 22-nt partner from ONT's Dorado LSK109
    # templates (class b).  The AATGT start, leader and motor stay in the bracketed role
    # because the partner strand beyond the arm is not published.
    arm = ont.ADAPTER_ARM
    return Construct([
        seg("motor-loaded ONT leader", "[motor + leader + AATGT start; ONT does not publish the motor or leader]",
            "r1", placeholder=True),
        seg("AMX arm (inferred)", arm, "r2", inferred=True),
        seg("AMX dT (inferred)", "T", "r2", inferred=True),
        *core.segments,
        seg("insert dA (inferred)", "A", inferred=True),
        seg("distal AMX partner (inferred)", revcomp(arm), "r2", inferred=True),
        seg("distal ONT adapter", "[distal AMX top strand + motor; continuation not published]", "r2",
            placeholder=True),
    ], name="R2C2 nanopore library")


def final_rows():
    lib = final_library()
    unknown = tuple(s.name + "'" for s in lib if s.is_role_token())
    sc = Scene.duplex(list(lib), label="R2C2 concatemer", unpaired=unknown)
    sc.junction("top", "AMX dT (inferred)", lib.segments[3].name, "adapter ligation")
    sc.junction("top", lib.segments[-4].name, "insert dA (inferred)", "adapter ligation")
    return [*sc.rows(), *annotation_rows(lib)]


RAD_SOURCE = "Oxford Nanopore SQK-RAD004, RSE_9046_v1_revK_14Aug2019, pp. 3, 5 and 8 (kit reference)"
RAD_PERIOD_TOPOLOGY = "https://www.timplab.org/wp-content/uploads/2018/05/timp_ontap_180517b.pdf#page=7"
RAD_REV_B_COMPARISON = "https://academic.oup.com/bib/article/23/4/bbac251/6634223"
B_CELL_ARCHIVE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=5321053&retmode=xml"
B_CELL_ARCHIVE_RUN = "SRR6924616"
B_CELL_ARCHIVE_SPOTS = 2_873_159
B_CELL_REPORTED_READS = 2_064_911


# INFERRED RAD004 tag and RAP start (ref/concepts/ont_adapter_disclosure.md): ONT prints the
# rapid-barcode flank GCTTGGGTGTTTAACC-bc-MuA end for RBK004 (CHTD rev AV section 14, class a);
# the unbarcoded RAD004 tag is drawn as the same strand without a barcode (class d).  R9 rapid
# reads start AATGTACTTCGTTCAGTTACG before the tag (Porechop, read-derived, class d).
RAD004_TAG = ont.rapid_tag_segments("SQK-RAD004 (RBK004 flank, inferred)", prefix="FRA tag")
RAP_R9_READ_START = ont.LSK109_FRONT[:21]


def _rapid_finish(graph, concatemers):
    stock = graph.input("rapid_fragment_mix", "RAD004 Fragmentation Mix (FRA)",
                        MaterialKind.MOLECULAR, source=RAD_SOURCE)
    transposase = graph.product("rapid_transposase", "Transposase in the FRA stock",
                                MaterialKind.CATALYST)
    loaded_arms = graph.product("rapid_loaded_arms", "Transposase adapters in the same FRA stock",
                                MaterialKind.ADAPTER)
    graph.react("rapid_mix_components", "Track the two contributions of the FRA stock",
                StepKind.GENERIC, ((stock, InputRole.TEMPLATE),), (transposase, loaded_arms),
                source=RAD_SOURCE, changes_molecule=False)
    concatemer = Construct(concatemers.state.strands["debranched concatemer"].segs)
    retained_window = concatemer.slice("copy 1: Lambda last primer interval",
                                      "copy 2: Lambda first primer interval")
    # The drawn strand starts and ends at known splint primer intervals. FRA cuts at
    # variable positions, so these are view boundaries, not physical termini; the
    # tag-bearing continuations are separate placeholder rows.
    tagged_state = molecule("Representative internal interval of a tagged fragment",
                            tuple(retained_window))
    tagged_state.strand(
        "5′ continuation", (*RAD004_TAG,
                            role("variable distance to the FRA cut", inferred=True)),
        label="5′ continuation of the same strand; not drawn, so the left view edge is not the physical terminus")
    tagged_state.strand(
        "3′ continuation", (role("variable distance to the next FRA cut", inferred=True),),
        label="3′ continuation of the same strand; not drawn, so the right view edge is not the physical terminus")
    tagged_state.note("molecule", "The displayed internal interval spans a cDNA copy and its "
                      "flanking lambda junctions. FRA cut sites and fragment lengths can vary.")
    prepared = graph.product(
        "rapid_tagged_concatemer", "RAD004 transposase-tagged B-cell concatemer fragment",
        MaterialKind.MOLECULAR, inferred=True, source=RAD_SOURCE,
        state=tagged_state)
    graph.react("rapid_tag", "INFERRED — fragment and tag the concatemer with RAD004",
                StepKind.TAGMENTATION,
                ((concatemers, InputRole.TEMPLATE), (transposase, InputRole.CATALYST),
                 (loaded_arms, InputRole.STRUCTURAL)), (prepared,), source=RAD_SOURCE)
    rap_state = molecule("RAD004 Rapid Adapter stock",
                         (role("RAP motor, leader and remaining strands (not published by ONT)", inferred=True),
                          Segment("read-observed RAP start (inferred)", RAP_R9_READ_START, "r2", inferred=True,
                                  note="R9 rapid read starts (Porechop, read-derived; ref/concepts/ont_adapter_disclosure.md)")))
    rapid_adapter = graph.input("rapid_adapter", "RAD004 Rapid Adapter (RAP) with loaded motor",
                               MaterialKind.ADAPTER, state=rap_state, source=RAD_SOURCE)
    motor_ready = deepcopy(prepared.state)
    motor_ready.strand("motor adapter", rapid_adapter.state.strands["molecule"].segs,
                       label="RAP on the FRA tag; ONT does not publish the enzyme-free attachment chemistry",
                       mod3=ont.RAPID_JOINT_NOT_PUBLISHED)
    motor_ready.note("motor adapter", "The period RAD004 schematic places motor-bearing adapters "
                     "at opposite tagged duplex ends. INFERRED tag bases from ONT's printed rapid-barcode "
                     "flank (RBK004) and R9 read starts; ONT does not publish the RAP strands or motor.")
    library = graph.product(
        "sequencing_library", "RAD004 B-cell R2C2 library", MaterialKind.LIBRARY,
        state=motor_ready, inferred=True, source=RAD_SOURCE)
    graph.react("rapid_attach", "INFERRED — attach RAP to the transposase adapter",
                StepKind.ADAPTER_ATTACHMENT,
                ((prepared, InputRole.TEMPLATE), (rapid_adapter, InputRole.STRUCTURAL)),
                (library,), source=RAD_SOURCE,
                reason="The kit reference gives rapid attachment after FRA. The study's exact "
                       "revision, installed junction and physical read-start coordinates remain open.")
    acquisition_source = "Volden et al. 2018, Materials and Methods, ONT sequencing"
    loading_source = (
        RAD_SOURCE + "; Danilevsky et al. 2022, DNA extraction, library preparation "
        "and MinION sequencing (rev B comparison): " + RAD_REV_B_COMPARISON
    )
    loading_medium = graph.input("rapid_loading_medium", "Sequencing buffer, loading beads and water",
                                 MaterialKind.CONDITION, source=loading_source)
    loading_mix = graph.product("human_loading_mix", "RAD004 B-cell library in loading medium",
                                MaterialKind.LIBRARY, state=library.state, inferred=True,
                                source=loading_source)
    graph.react("mix_human_loading_library", "INFERRED — suspend the RAP-tagged library for loading",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE),
                                   (loading_medium, InputRole.CONDITION)),
                (loading_mix,), changes_molecule=False, source=loading_source,
                reason="The rev B comparison and rev K guide agree on the loading medium. "
                       "The R2C2 study leaves the native flow-cell loading details open.")
    graph.declare_reviewed_scope(("rapid_loading_medium", "mix_human_loading_library", loading_mix.id),
                                 loading_source)
    flow_cells = graph.input("human_flow_cells", "Four R9.5 flow cells reported for the B-cell library",
                             MaterialKind.CONDITION, source=acquisition_source)
    loaded = graph.product("human_loaded_library", "B-cell nanopore sequencing material at acquisition",
                           MaterialKind.LIBRARY, state=library.state)
    graph.react("load_human_flow_cells", "Supply the tagged B-cell library to the reported R9.5 runs",
                StepKind.GENERIC, ((loading_mix, InputRole.TEMPLATE), (flow_cells, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope(("human_flow_cells", "load_human_flow_cells", loaded.id),
                                 acquisition_source)
    graph.sequence(loaded, SequencingPlan(
        library=Construct(tagged_state.strands["molecule"].segs,
                          name="Internal B-cell RAD004 concatemer interval"),
        acquired_roles=("Sequencing output",),
        read_uses={"Sequencing output": "extract_then_include"},
        limitation="Motor-mediated passage reads one linear concatemer strand. INFERRED — R9 rapid "
                   "reads start AATGTACTTCGTTCAGTTACG, then the tag GCTTGGGTGTTTAACC and the MuA "
                   "transposon end; ONT does not publish the RAP strands, motor or attachment "
                   "chemistry. FRA cut positions vary per molecule."))
    graph.declare_reviewed_scope(
        ("rapid_fragment_mix", "rapid_mix_components", "rapid_tag", "rapid_adapter"),
        RAD_SOURCE)
    graph.declare_reviewed_scope(("rapid_attach", library.id),
                                 RAD_SOURCE + "; Timp May 2018 genomic comparison, slide 7: " + RAD_PERIOD_TOPOLOGY)
    return library


def human_splint_amplification(graph):
    template = Construct(LAMBDA_REGIONAL, name="Lambda reference interval, NC_001416.1")
    lambda_dna = graph.input("lambda_reference", "Lambda DNA template", MaterialKind.MOLECULAR,
                             state=template, source=SPLINT_SOURCE)
    forward_order = SPLINT_NEXTERA_OVERLAP + LAMBDA_R_BINDING
    reverse_order = SPLINT_ISPCR_OVERLAP + LAMBDA_F_BINDING
    forward = graph.input("lambda_r_nexta", "Lambda_R_NextA", MaterialKind.OLIGO,
                          state=seg("Lambda_R_NextA", forward_order), source=SPLINT_SOURCE)
    reverse = graph.input("lambda_f_ispcr", "Lambda_F_ISPCR", MaterialKind.OLIGO,
                          state=seg("Lambda_F_ISPCR", reverse_order), source=SPLINT_SOURCE)
    mix = graph.input("lambda_splint_pcr_mix", "KAPA HiFi Readymix", MaterialKind.CATALYST,
                      source=SPLINT_SOURCE)
    splint = graph.product("dna_splint", "Lambda splint with two cDNA overlaps",
                           MaterialKind.ADAPTER, state=HUMAN_SPLINT, inferred=True)
    graph.react("amplify_lambda_splint", "Copy the lambda interval and add its cDNA overlaps",
                StepKind.PCR,
                ((lambda_dna, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (mix, InputRole.CATALYST)),
                (splint,), source=SPLINT_SOURCE,
                geometry=PCRGeometry.exact(
                    template, PCRPrimer("Lambda_R_NextA", forward_order, len(LAMBDA_R_BINDING)),
                    PCRPrimer("Lambda_F_ISPCR", reverse_order, len(LAMBDA_F_BINDING)),
                    statement="Table S3 primer 3′ segments match the opposite sides of "
                              "Splint1 on the lambda reference. Their 5′ tails supply the overlaps."))
    graph.declare_reviewed_scope((lambda_dna.id, forward.id, reverse.id, mix.id, splint.id,
                                  "amplify_lambda_splint"), SPLINT_SOURCE)
    return splint


def protocol_graph(*, human=True):
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    input_label = ("Pooled dual-indexed full-length Tn5Prime human B-cell cDNA, before tagmentation"
                   if human else "One independently amplified and dual-indexed SIRV E2 cDNA aliquot")
    input_cdna = graph.input("indexed_cdna", input_label,
                             MaterialKind.MOLECULAR, state=HUMAN_CDNA if human else CDNA, primary=True)
    cdna = input_cdna
    if human:
        input_source = "Volden et al. published R2C2 Materials and Methods, Single B Cell Lysates, PMC6166824 line 153"
        ispcr = graph.input("human_ispcr", "ISPCR reamplification primer",
                            MaterialKind.OLIGO, state=Construct([seg("ISPCR", ISPCR)]),
                            source=input_source)
        universal_source = (input_source + "; Table S3 indexed Nextera A prefix and corroborating "
                            "Vollmers/Cole US11319576B2 Table 1, SEQ ID 37")
        universal = graph.input("human_nextera_a_universal", "Inferred Nextera_A_Universal primer order",
                                MaterialKind.OLIGO, inferred=True, source=universal_source,
                                state=Construct([seg("Nextera_A_Universal", NEXTERA_UNIVERSAL,
                                                     inferred=True)]))
        mix = graph.input("human_reamplification_mix", "KAPA HiFi Readymix for 15-cycle reamplification",
                          MaterialKind.CATALYST, source=input_source)
        cdna = graph.product("human_r2c2_reamplified", "Reamplified full-length indexed cDNA for circle assembly",
                             MaterialKind.MOLECULAR, state=input_cdna.state, inferred=True)
        graph.react("reamplify_human_input", "Reamplify the pooled B-cell cDNA before circle assembly",
                    StepKind.PCR, ((input_cdna, InputRole.TEMPLATE), (ispcr, InputRole.STRUCTURAL),
                                   (universal, InputRole.STRUCTURAL), (mix, InputRole.CATALYST)),
                    (cdna,), source=input_source,
                    geometry=PCRGeometry.exact(
                        input_cdna.state, PCRPrimer("ISPCR", ISPCR, len(ISPCR)),
                        PCRPrimer("Nextera_A_Universal", NEXTERA_UNIVERSAL,
                                  len(NEXTERA_UNIVERSAL), inferred=True),
                        statement="The inferred universal primer order agrees with the indexed "
                                  "primer prefix and the Lambda_R_NextA overlap."))
        graph.declare_reviewed_scope((ispcr.id, universal.id, mix.id, "reamplify_human_input"),
                                     input_source)
    splint = human_splint_amplification(graph)
    assembly = graph.input("hifi_assembly", "NEBuilder HiFi assembly enzyme mix",
                           MaterialKind.CATALYST)
    assembly_conditions = graph.input("circle_assembly_conditions", "NEBuilder HiFi assembly at 55 °C for 60 min",
                                      MaterialKind.CONDITION)
    circle = graph.product("circle", "Gibson-assembled full-length cDNA circle",
                           MaterialKind.MOLECULAR, state=HUMAN_CIRCLE if human else CIRCLE)
    linear = graph.product("unclosed_assembly_products", "Non-circularized DNA in the same assembly mixture",
                           MaterialKind.MOLECULAR)
    graph.react("assemble_circle", "Assemble the cDNA and splint through their matching overlaps",
                StepKind.CIRCULARIZATION,
                ((cdna, InputRole.TEMPLATE), (splint, InputRole.STRUCTURAL),
                 (assembly, InputRole.CATALYST), (assembly_conditions, InputRole.CONDITION)), (circle, linear),
                geometry=CircularizationGeometry.known(
                    "overlap assembly",
                    statement="The source uses NEBuilder HiFi to join the matching lambda splint and cDNA ends. "
                              "Paired overlap bases are retained once at each join."))
    exonucleases = graph.input("exonucleases", "exonuclease I, III and lambda exonuclease",
                               MaterialKind.CATALYST)
    digested = graph.product("digested_assembly", "Surviving circles", MaterialKind.MOLECULAR,
                             state=circle.state)
    digest_products = graph.product("linear_digest_products", "Products from linear DNA digestion",
                                    MaterialKind.MOLECULAR)
    graph.react("digest_linear", "Digest non-circularized DNA in the assembly reaction", StepKind.DIGESTION,
                ((circle, InputRole.TEMPLATE), (linear, InputRole.TEMPLATE),
                 (exonucleases, InputRole.CATALYST)), (digested, digest_products))
    selection = graph.input("circle_spri", "SPRI cleanup for the 500 bp size cutoff",
                            MaterialKind.SELECTION)
    circle_elution_water = graph.input("circle_elution_water", "50 µL ultrapure water",
                                      MaterialKind.CONDITION)
    selected_circle = graph.product("selected_circle", "Size-selected R2C2 circles in the water eluate",
                                    MaterialKind.MOLECULAR, state=digested.state)
    linear_waste = graph.product("linear_waste", "Physical SPRI flow-through and washes",
                                 MaterialKind.WASTE)
    graph.react("recover_circles", "Recover the selected circles by SPRI cleanup", StepKind.CLEANUP,
                ((digested, InputRole.TEMPLATE), (digest_products, InputRole.TEMPLATE),
                 (selection, InputRole.SELECTION), (circle_elution_water, InputRole.CONDITION)),
                (selected_circle, linear_waste), changes_molecule=False)
    graph.discard(linear_waste, "Excluded during SPRI recovery; precise molecular partition is unassigned.")
    rca_input = graph.product("rca_selected_aliquot", "One aliquot of the recovered circles",
                              MaterialKind.MOLECULAR, state=selected_circle.state)
    rca_peers = graph.product("rca_peer_aliquots", "Four separate aliquots of the same preparation",
                              MaterialKind.MOLECULAR, state=selected_circle.state)
    graph.react("allocate_rca", "Divide the recovered circles among five reactions", StepKind.SPLIT,
                ((selected_circle, InputRole.TEMPLATE),), (rca_input, rca_peers),
                changes_molecule=False)
    random_hexamers = graph.input("random_hexamers", "exonuclease-resistant random hexamers",
                                  MaterialKind.OLIGO)
    phi29 = graph.input("phi29", "phi29 strand-displacing polymerase",
                        MaterialKind.CATALYST)
    rca_nucleotides = graph.input("rca_nucleotides", "dNTPs for phi29 synthesis",
                                  MaterialKind.MOLECULAR)
    template_strand = rca_input.state.linear
    repeat = Construct(complement_segments(template_strand.segments, suffix=""),
                       name="Complementary copy of the " + ("B-cell" if human else "SIRV") + " circle")
    rca_sample = graph.product("rca_sample", "Branched product from the representative well",
                               MaterialKind.MOLECULAR, state=branched_rca_scene(repeat, regional=True))
    rca_other = graph.product("rca_other_products", "Branched products from the other four wells",
                              MaterialKind.MOLECULAR)
    graph.react("rolling_circle", "Random-prime rolling-circle amplification in separate wells",
                StepKind.EXTENSION,
                ((rca_input, InputRole.TEMPLATE), (rca_peers, InputRole.TEMPLATE),
                 (random_hexamers, InputRole.STRUCTURAL),
                 (phi29, InputRole.CATALYST), (rca_nucleotides, InputRole.NUCLEOTIDES)),
                (rca_sample, rca_other))
    branched = graph.product("branched_rca", "Pooled branched R2C2 rolling-circle products",
                             MaterialKind.MOLECULAR, state=rca_sample.state)
    graph.react("pool_rca", "Pool the five RCA reactions before size selection", StepKind.POOL,
                ((rca_sample, InputRole.TEMPLATE), (rca_other, InputRole.TEMPLATE)),
                (branched,), changes_molecule=False)
    pre_size = graph.input("pre_debranch_selection", "0.5x SPRI selection above 2 kb before debranching", MaterialKind.SELECTION)
    retained_branched = graph.product("retained_branched", "Size-selected branched RCA DNA on SPRI beads", MaterialKind.MOLECULAR, state=branched.state)
    pre_short = graph.product("pre_debranch_short", "short RCA products before debranching", MaterialKind.WASTE)
    graph.react("select_before_debranch", "Select RCA products above 2 kb before T7 treatment", StepKind.SELECTION,
                ((branched, InputRole.TEMPLATE), (pre_size, InputRole.SELECTION)), (retained_branched, pre_short))
    graph.discard(pre_short, "physical SPRI size-selection fraction")
    release_source = "Volden et al. 2018, PMC6166824 Methods, Rolling circle amplification"
    t7 = graph.input("t7_endonuclease", "T7 endonuclease I", MaterialKind.CATALYST)
    t7_buffer = graph.input("t7_buffer", "Water and NEB Buffer 2 for simultaneous elution and debranching at 37 °C for 2 h",
                            MaterialKind.CONDITION, source=release_source)
    retained_primary = Construct(retained_branched.state.strands["primary RCA product"].segs,
                                  name="Selected debranched R2C2 concatemer")
    debranched = graph.product("debranched", "Debranched concatemers in the bead-containing mixture",
                               MaterialKind.MOLECULAR, state=debranched_rca_scene(retained_primary, regional=True))
    graph.react("debranch", "Elute and debranch RCA with T7 endonuclease",
                StepKind.DIGESTION,
                ((retained_branched, InputRole.TEMPLATE), (t7, InputRole.CATALYST),
                 (t7_buffer, InputRole.CONDITION)), (debranched,), source=release_source)
    graph.declare_reviewed_scope((t7_buffer.id,), release_source)
    recovered_debranched = graph.product("debranched_supernatant",
                                         "Transferred supernatant containing debranched concatemers",
                                         MaterialKind.MOLECULAR,state=debranched.state)
    debranch_beads = graph.product("debranch_residual_beads", "Beads left after magnetic transfer",
                                   MaterialKind.MOLECULAR)
    graph.react("recover_debranched_supernatant", "Transfer the supernatant after T7 debranching",
                StepKind.SPLIT,((debranched, InputRole.TEMPLATE),),
                (recovered_debranched,debranch_beads),changes_molecule=False,source=release_source)
    graph.mark_terminal(Terminal(debranch_beads.id, Disposition.UNRESOLVED,
                                 "Residual bead-associated DNA fate is unassigned."))
    size_matrix = graph.input("size_selection", ">2-kb SPRI size-selection condition",
                              MaterialKind.SELECTION)
    long_concatemers = graph.product("long_concatemers", ">2-kb debranched concatemers",
                                     MaterialKind.MOLECULAR, state=recovered_debranched.state)
    short_waste = graph.product("short_products", "short RCA and debranching products",
                                MaterialKind.WASTE)
    graph.react("select_long", "Select debranched products above 2 kb",
                StepKind.SELECTION,
                ((recovered_debranched, InputRole.TEMPLATE), (size_matrix, InputRole.SELECTION)),
                (long_concatemers, short_waste))
    graph.discard(short_waste, "falls below the retained concatemer size range")
    if human:
        elution_water = graph.input("final_spri_water", "15 µL ultrapure water", MaterialKind.CONDITION,
                                    source=release_source)
        eluted = graph.product("eluted_long_concatemers", "Long debranched concatemers recovered in water",
                                MaterialKind.MOLECULAR, state=long_concatemers.state)
        spent_beads = graph.product("final_spri_beads", "Spent final SPRI beads", MaterialKind.WASTE)
        graph.react("elute_long_concatemers", "Recover the long debranched concatemers in the final eluate",
                    StepKind.CLEANUP, ((long_concatemers, InputRole.TEMPLATE), (elution_water, InputRole.CONDITION)),
                    (eluted, spent_beads), changes_molecule=False, source=release_source)
        graph.discard(spent_beads, "The selected DNA eluate goes to RAD004 preparation.")
        graph.declare_reviewed_scope((elution_water.id, "elute_long_concatemers", eluted.id), release_source)
        _rapid_finish(graph, eluted)
    else:
        kit_reference = "ONT SQK-LSK108 CDE_9001_v108_revV, pp. 2–3"
        end_prep = graph.input("lsk108_end_prep", "Historical Ultra II end-preparation mix",
                               MaterialKind.CATALYST, inferred=True, source=kit_reference)
        selected_core = Construct(long_concatemers.state.strands["debranched concatemer"].segs,
                                  name="Retained debranched concatemer")
        prepared = graph.product("lsk108_da", "Representative end-prepared concatemer",
                                 MaterialKind.MOLECULAR, state=lsk108_end_preparation(selected_core),
                                 inferred=True, source=kit_reference)
        graph.react("lsk108_prepare", "INFERRED — repair and dA-tail without shearing",
                    StepKind.END_REPAIR,
                    ((long_concatemers, InputRole.TEMPLATE), (end_prep, InputRole.CATALYST)),
                    (prepared,), source=kit_reference)
        ont_adapter = graph.input(
            "ont_adapter", "historical ONT 1D SQK-LSK108 adapter stock",
            MaterialKind.ADAPTER, state=ont_adapter_stock(), inferred=True,
            source=SOURCE + " (LSK108 AMX arm inferred from ONT Dorado LSK109 templates)")
        ligase = graph.input("adapter_ligase", "ONT library-adapter ligase",
                             MaterialKind.CATALYST)
        prepared_core = Construct(prepared.state.strands["top"].segs[:-1],
                                  name=selected_core.name)
        library_construct = final_library(prepared_core)
        library = graph.product(
            "sequencing_library", library_construct.name, MaterialKind.LIBRARY,
            state=library_construct, inferred=True,
            source=SOURCE + " (LSK108 adapter bases not published by ONT)")
        graph.react("attach_ont_adapters", "Attach ONT 1D sequencing adapters",
                    StepKind.LIGATION,
                    ((prepared, InputRole.TEMPLATE),
                     (ont_adapter, InputRole.STRUCTURAL),
                     (ligase, InputRole.CATALYST)), (library,),
                    geometry=AdapterLigationGeometry.unavailable(
                        "The SIRV source identifies SQK-LSK108. The historical guide supports dA-tailing. "
                        "The Methods omit shearing, so the end-prepared and adapted "
                        "views carry the same selected concatemer. The AMX arm is inferred from ONT's Dorado "
                        "LSK109 templates; ONT does not publish the LSK108 motor, leader or partner continuation.", prepared.state, ont_adapter.state))
        acquisition_source = "Volden et al. 2018, Materials and Methods, ONT sequencing"
        flow_cell = graph.input("sirv_flow_cell", "Single R9.5 nanopore flow-cell run",
                                MaterialKind.CONDITION, source=acquisition_source)
        loaded = graph.product("sirv_loaded_library", "SIRV E2 concatemer library at acquisition",
                               MaterialKind.LIBRARY, state=library.state)
        graph.react("load_sirv_library", "Supply the adapted SIRV E2 preparation to the reported run",
                    StepKind.GENERIC, ((library, InputRole.TEMPLATE),
                                       (flow_cell, InputRole.CONDITION)),
                    (loaded,), changes_molecule=False, source=acquisition_source)
        graph.declare_reviewed_scope(("sirv_flow_cell", "load_sirv_library", loaded.id),
                                     acquisition_source)
        graph.sequence(loaded, SequencingPlan(
            acquired_roles=("Sequencing output",),
            limitation="Nanopore entry is motor-mediated and primer-free; the AMX arm is inferred from ONT Dorado LSK109 templates and ONT does not publish the LSK108 motor or leader."))
    graph.declare_reviewed_scope((
        "indexed_cdna", "hifi_assembly", assembly_conditions.id, "assemble_circle",
        "exonucleases", "digest_linear", "circle_spri", circle_elution_water.id, "recover_circles", "allocate_rca",
        "random_hexamers", "phi29", rca_nucleotides.id, "rolling_circle", "pool_rca",
        "pre_debranch_selection", "select_before_debranch", "t7_endonuclease", "debranch", "recover_debranched_supernatant", "size_selection",
        "select_long"), SOURCE)
    if not human:
        graph.declare_reviewed_scope(("lsk108_end_prep", "lsk108_prepare"), kit_reference)
        graph.declare_reviewed_scope(
            ("ont_adapter", "adapter_ligase", "attach_ont_adapters", "sequencing_library"), SOURCE)
    declare_input_origin(graph, "indexed_cdna",
        title="Tn5Prime — Cole et al. 2018", url="https://doi.org/10.1093/nar/gky182",
        stage=("Pooled full-length human B-cell cDNA before R2C2-specific ISPCR/Nextera A Universal reamplification"
               if human else "Amplified full-length, dual-indexed SIRV E2 cDNA before Tn5 tagmentation"),
        source="Volden et al. 2018, published Materials and Methods, Single B Cell Lysates "
               "(PMC6166824, lines 145–153), and Supplementary Table S3; Cole et al. 2018, "
               "published Tn5Prime Figure 1 and Construction of Tn5Prime libraries.",
        version="Cole et al., Nucleic Acids Research 46:e62 (2018)",
        limitation="Cole establishes the amplified, indexed cDNA stage before Tn5 "
                   "fragmentation. Volden adds a B-cell-specific reamplification of the "
                   "pooled full-length cDNA for R2C2. The SIRV E2 aliquots enter directly and separately. "
                   "The molecular state is declared locally.")
    return graph.require_publishable()
