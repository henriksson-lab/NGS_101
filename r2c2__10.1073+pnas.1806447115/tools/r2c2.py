"""Molecular model for the original R2C2 full-length-cDNA protocol."""
from __future__ import annotations
from copy import deepcopy
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow,
                      annotation_rows, feature)
from adapter_ligation import AdapterLigationGeometry
from circular import CircularizationGeometry, ClosedCircle
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_handoff import declare_input_origin
from pcr import PCRGeometry
from protocol_model import molecule, role
from protocol_graph import (Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind)

TITLE = "R2C2 — rolling circle to concatemeric consensus"
CAVEAT = "The illustrated ONT 1D ligation finish is the SIRV E2 branch. The human B-cell branch uses RAD004 instead and is shown separately at the kit handoff. The inferred ISPCR-side sequence follows the primer and its complementary splint overlap in Table S3. Other end and backbone regions remain schematic."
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

CDNA = Construct([
    seg("ISPCR end", ISPCR, "p5", inferred=True),
    seg("7-nt TSO index", "NNNNNNN", "cbc", placeholder=True, feature=TSO_INDEX),
    seg("full-length cDNA", "X" * 34, placeholder=True),
    seg("8-nt Nextera A index", "NNNNNNNN", "cbc", placeholder=True, feature=PCR_INDEX),
    seg("Nextera A end", "[Nextera A site]", "p7", placeholder=True),
], name="Tn5Prime full-length cDNA")

SPLINT = Construct([
    seg("ISPCR overlap", SPLINT_ISPCR_OVERLAP, "p5"),
    seg("lambda splint backbone", "[about 200-bp lambda-DNA splint]", placeholder=True,
        length_bp=200),
    seg("Nextera A overlap", "[Nextera A overlap]", "p7", placeholder=True),
], name="Gibson circularisation splint")

# R2C2 uses overlap (Gibson) assembly of dsDNA, not ssDNA ligase circularisation. One
# strand is shown to keep the closed topology readable; every RCA unit is derived from it.
CIRCLE_TEMPLATE = Construct([
    *CDNA.segments,
    seg("splint junction", "[DNA splint]", "r2", placeholder=True, length_bp=200),
], name="R2C2 circular template strand")
CIRCLE = ClosedCircle(CIRCLE_TEMPLATE, "splint junction", "ISPCR end")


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


def branched_rca_scene(template):
    """Selected strand products from random-primed phi29 copying."""
    sc = Scene()
    sc.strand("primary RCA product", list(rca_construct(3, template=template)), label="primary RCA strand")
    sc.strand("displaced branch 1", list(rca_construct(2, template=template)), label="displaced branch")
    sc.strand("displaced branch 2", list(rca_construct(1, template=template)), label="short displaced branch")
    return sc


def branched_rca_rows():
    return branched_rca_scene(CIRCLE_TEMPLATE).rows()


def debranched_rca_scene(product=None):
    """A selected linear concatemer released from the branched RCA network."""
    product = product or rca_construct()
    sc = Scene()
    sc.strand("debranched concatemer", list(product), label=product.name)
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
    return molecule("ONT SQK-LSK108 adapter stock", (role("native strands and ends unassigned"),))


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
    return Construct([
        seg("motor-loaded ONT leader", "[ONT 1D motor adapter]", "r1", placeholder=True),
        *core.segments,
        seg("distal ONT adapter", "[ONT 1D distal adapter]", "r2", placeholder=True),
    ], name="R2C2 nanopore library")


def final_rows():
    lib = final_library()
    unknown = tuple(s.name + "'" for s in lib if s.is_role_token())
    sc = Scene.duplex(list(lib), label="R2C2 concatemer", unpaired=unknown)
    sc.junction("top", "motor-loaded ONT leader", "copy 1: ISPCR end", "adapter ligation")
    sc.junction("top", "copy 3: splint junction", "distal ONT adapter", "adapter ligation")
    return [*sc.rows(), *annotation_rows(lib)]


RAD_SOURCE = "Oxford Nanopore SQK-RAD004, RSE_9046_v1_revK_14Aug2019, pp. 3, 5 and 8 (kit reference)"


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
    recipient_region = role("transposase adapter attachment region", inferred=True)
    concatemer = Construct(concatemers.state.strands["debranched concatemer"].segs)
    retained_window = concatemer.slice("copy 1: splint junction", "copy 2: 7-nt TSO index")
    tagged_state = molecule(
        "Representative tagged fragment", (recipient_region,
                                          role("unresolved distance from cut to the sampled interval", inferred=True),
                                          *retained_window),
    )
    tagged_state.note("molecule", "This example retains one internal repeat junction. "
                      "Native tagmentation sites and the distance from the tag are unresolved.")
    prepared = graph.product(
        "rapid_tagged_concatemer", "RAD004 transposase-tagged B-cell concatemer fragment",
        MaterialKind.MOLECULAR, inferred=True, source=RAD_SOURCE,
        state=tagged_state)
    graph.react("rapid_tag", "INFERRED — fragment and tag the concatemer with RAD004",
                StepKind.TAGMENTATION,
                ((concatemers, InputRole.TEMPLATE), (transposase, InputRole.CATALYST),
                 (loaded_arms, InputRole.STRUCTURAL)), (prepared,), source=RAD_SOURCE)
    rap_state = molecule("RAD004 Rapid Adapter stock",
                         (role("RAP motor-bearing adapter", inferred=True),))
    rapid_adapter = graph.input("rapid_adapter", "RAD004 Rapid Adapter (RAP) with loaded motor",
                               MaterialKind.ADAPTER, state=rap_state, source=RAD_SOURCE)
    motor_ready = deepcopy(prepared.state)
    motor_ready.strand("motor adapter", rapid_adapter.state.strands["molecule"].segs,
                       label="Associated RAP; attachment geometry unassigned")
    motor_ready.note("motor adapter", "RAP acts at the carried FRA adapter region. "
                     "The exact attachment register is unresolved.")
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
    flow_cells = graph.input("human_flow_cells", "R9.5 nanopore flow-cell loading context",
                             MaterialKind.CONDITION, source=acquisition_source)
    loaded = graph.product("human_loaded_library", "B-cell nanopore sequencing material at acquisition",
                           MaterialKind.LIBRARY, state=library.state)
    graph.react("load_human_flow_cells", "Supply the tagged B-cell library to the reported R9.5 runs",
                StepKind.GENERIC, ((library, InputRole.TEMPLATE), (flow_cells, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope(("human_flow_cells", "load_human_flow_cells", loaded.id),
                                 acquisition_source)
    graph.sequence(loaded, SequencingPlan(
        acquired_roles=("Sequencing output",),
        limitation="Human B-cell route, four R9.5 runs. Nanopore entry is motor-mediated. "
                   "The exact RAP and transposase adapter junction remains unresolved."))
    graph.declare_reviewed_scope(
        ("rapid_fragment_mix", "rapid_mix_components", "rapid_tag", "rapid_adapter", "rapid_attach", "sequencing_library"),
        RAD_SOURCE)
    return library


def protocol_graph(*, human=False):
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    input_label = ("Pooled dual-indexed full-length Tn5Prime human B-cell cDNA, before tagmentation"
                   if human else "One independently amplified and dual-indexed SIRV E2 cDNA aliquot")
    input_cdna = graph.input("indexed_cdna", input_label,
                             MaterialKind.MOLECULAR, state=CDNA, primary=True)
    cdna = input_cdna
    if human:
        input_source = "Volden et al. published R2C2 Materials and Methods, Single B Cell Lysates, PMC6166824 line 153"
        ispcr = graph.input("human_ispcr", "ISPCR reamplification primer",
                            MaterialKind.OLIGO, state=Construct([seg("ISPCR", ISPCR)]),
                            source=input_source)
        universal = graph.input("human_nextera_a_universal", "Nextera_A_Universal reamplification primer",
                                MaterialKind.OLIGO, source=input_source)
        mix = graph.input("human_reamplification_mix", "KAPA HiFi Readymix for 15-cycle reamplification",
                          MaterialKind.CATALYST, source=input_source)
        cdna = graph.product("human_r2c2_reamplified", "Reamplified full-length indexed cDNA for circle assembly",
                             MaterialKind.MOLECULAR, state=input_cdna.state, inferred=True)
        graph.react("reamplify_human_input", "Reamplify the pooled B-cell cDNA before circle assembly",
                    StepKind.PCR, ((input_cdna, InputRole.TEMPLATE), (ispcr, InputRole.STRUCTURAL),
                                   (universal, InputRole.STRUCTURAL), (mix, InputRole.CATALYST)),
                    (cdna,), source=input_source,
                    geometry=PCRGeometry.unavailable(
                        input_cdna.state, reason="ISPCR order and the full-length input stage are established. "
                        "Complete native terminal geometry and the ordered Nextera_A_Universal sequence remain open."))
        graph.declare_reviewed_scope((ispcr.id, universal.id, mix.id, "reamplify_human_input"),
                                     input_source)
    splint = graph.input("dna_splint", "terminally complementary lambda-DNA splint",
                         MaterialKind.ADAPTER, state=SPLINT)
    assembly = graph.input("hifi_assembly", "NEBuilder HiFi assembly enzyme mix",
                           MaterialKind.CATALYST)
    assembly_conditions = graph.input("circle_assembly_conditions", "NEBuilder HiFi assembly at 55 °C for 60 min",
                                      MaterialKind.CONDITION)
    circle = graph.product("circle", "Gibson-assembled full-length cDNA circle",
                           MaterialKind.MOLECULAR, state=CIRCLE)
    linear = graph.product("unclosed_assembly_products", "Non-circularized DNA in the same assembly mixture",
                           MaterialKind.MOLECULAR)
    graph.react("assemble_circle", "INFERRED — regional ISPCR overlap in splint-mediated circle assembly",
                StepKind.CIRCULARIZATION,
                ((cdna, InputRole.TEMPLATE), (splint, InputRole.STRUCTURAL),
                 (assembly, InputRole.CATALYST), (assembly_conditions, InputRole.CONDITION)), (circle, linear),
                geometry=CircularizationGeometry.known(
                    "overlap assembly",
                    statement="The source uses NEBuilder HiFi and a roughly 200-bp DNA splint with terminal overlaps matching both cDNA ends."))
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
    selected_circle = graph.product("selected_circle", "Size-selected R2C2 circles",
                                    MaterialKind.MOLECULAR, state=digested.state)
    linear_waste = graph.product("linear_waste", "Physical SPRI flow-through and washes",
                                 MaterialKind.WASTE)
    graph.react("recover_circles", "Recover the selected circles by SPRI cleanup", StepKind.CLEANUP,
                ((digested, InputRole.TEMPLATE), (digest_products, InputRole.TEMPLATE),
                 (selection, InputRole.SELECTION)),
                (selected_circle, linear_waste))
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
    rca_sample = graph.product("rca_sample", "Branched product from the representative well",
                               MaterialKind.MOLECULAR, state=branched_rca_scene(rca_input.state.linear))
    rca_other = graph.product("rca_other_products", "Branched products from the other four wells",
                              MaterialKind.MOLECULAR)
    graph.react("rolling_circle", "Random-prime rolling-circle amplification in separate wells",
                StepKind.EXTENSION,
                ((rca_input, InputRole.TEMPLATE), (rca_peers, InputRole.TEMPLATE),
                 (random_hexamers, InputRole.STRUCTURAL),
                 (phi29, InputRole.CATALYST)), (rca_sample, rca_other))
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
                               MaterialKind.MOLECULAR, state=debranched_rca_scene(retained_primary))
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
        _rapid_finish(graph, long_concatemers)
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
            source=SOURCE + " (historical adapter bases unassigned)")
        ligase = graph.input("adapter_ligase", "ONT library-adapter ligase",
                             MaterialKind.CATALYST)
        prepared_core = Construct(prepared.state.strands["top"].segs[:-1],
                                  name=selected_core.name)
        library_construct = final_library(prepared_core)
        library = graph.product(
            "sequencing_library", library_construct.name, MaterialKind.LIBRARY,
            state=library_construct, inferred=True,
            source=SOURCE + " (historical ONT adapter bases unassigned)")
        graph.react("attach_ont_adapters", "Attach ONT 1D sequencing adapters",
                    StepKind.LIGATION,
                    ((prepared, InputRole.TEMPLATE),
                     (ont_adapter, InputRole.STRUCTURAL),
                     (ligase, InputRole.CATALYST)), (library,),
                    geometry=AdapterLigationGeometry.unavailable(
                        "The SIRV source identifies SQK-LSK108. The historical guide supports dA-tailing. "
                        "The Methods omit shearing, so the end-prepared and adapted "
                        "views carry the same selected concatemer. Donor strands, sealed junctions "
                        "and exact guide revision remain open.", prepared.state, ont_adapter.state))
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
            limitation="Nanopore entry is motor-mediated and primer-free; selected historical adapter bases remain unassigned."))
    graph.declare_reviewed_scope((
        "indexed_cdna", "dna_splint", "hifi_assembly", assembly_conditions.id, "assemble_circle",
        "exonucleases", "digest_linear", "circle_spri", "recover_circles", "allocate_rca",
        "random_hexamers", "phi29", "rolling_circle", "pool_rca",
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
