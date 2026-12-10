"""Private downstream preparation from the author-deposited human WBC sample."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from endprep import dA_tailed_scene, repair_and_dA_tail
from pcr import PCRGeometry
from protocol_graph import (
    DepositedReadLayout, Disposition, InputRole as R, MaterialKind as K, ProtocolGraph,
    SequencingPlan, SourceItem, StepKind as S, Terminal,
)
from protocol_handoff import declare_input_origin

PAGE_FILE = "capseq.html"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8830586"
ARCHIVE = "https://www.ncbi.nlm.nih.gov/sra/SRX27885710"
ARCHIVED_MATES = (("Read 1", 34), ("Read 2", 89))
ARCHIVED_RUNS = tuple("SRR" + str(number) for number in range(32577150, 32577156))
GUIDE = "NEBNext Ultra II FS DNA Library Prep E7805/E6177, vendor workflow Figure 1"
FORWARD = "GATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
REVERSE = "GCTCTTCCGATCT"
PATENT_P7_CONTACT = "GTGACTGGAGTTCAGACGTGT"


def adapter_duplex():
    stem = REVERSE[:-1]
    opposite = revcomp(stem)
    if not FORWARD.startswith(opposite):
        raise ValueError("The submitted adapter oligos must share the paired stem")
    sc = Scene()
    sc.strand("phosphorylated arm", [Segment("complementary stem", opposite),
                                   Segment("unpaired arm", FORWARD[len(opposite):])],
              mod5="Phos", mod3="ddC")
    sc.anneal("amino arm", [Segment("stem", stem), Segment("3′ dT", REVERSE[-1])],
              to="phosphorylated arm", pair=("stem", "complementary stem"),
              unpaired=("3′ dT",), mod5="AmMC6")
    sc.ligation_end("amino arm", "3′ dT", kind="cohesive", polarity="3-prime", owner="adapter")
    return sc


def sealed_adapter_end(recipient, donor):
    phosphorylated = donor.strands["phosphorylated arm"].segs
    stem, d_t = donor.strands["amino arm"].segs
    fragment, d_a = recipient.strands["top"].segs
    complement, distal_d_a = recipient.strands["bottom"].segs

    scene = Scene()
    scene.strand("ligated top", [fragment, d_a, *phosphorylated],
                 mod5=recipient.strands["top"].mod5,
                 mod3=donor.strands["phosphorylated arm"].mod3)
    scene.anneal("ligated bottom", [stem, d_t, complement, distal_d_a], to="ligated top",
                 pair=(d_t.name, d_a.name), unpaired=(distal_d_a.name,),
                 mod5=donor.strands["amino arm"].mod5)
    scene.overhang("ligated bottom", distal_d_a.name, polarity="3-prime", owner="substrate")
    scene.junction("ligated top", d_a.name, phosphorylated[0].name, "cDNA 3′ → adapter 5′")
    scene.junction("ligated bottom", d_t.name, complement.name, "adapter 3′ → cDNA 5′")
    scene.note("ligated bottom", "Only the illustrated end carries an assigned adapter seal.")
    return scene


def patent_p7_contact():
    """Compare the patent primer's invariant 3′ interval with the GEO adapter."""
    adapter_region = Segment("Deposited adapter 3′ interval", FORWARD[-len(PATENT_P7_CONTACT):])
    primer_region = Segment("Patent p7 primer 3′ interval", PATENT_P7_CONTACT, inferred=True)
    scene = Scene()
    scene.strand("adapter", [adapter_region], label="GEO phosphorylated adapter arm")
    scene.anneal("primer", [primer_region], to="adapter",
                 pair=(primer_region.name, adapter_region.name),
                 label="Patent primer 3′ bases")
    return scene

def annealed_adapter_stock(graph, duplex):
    top = Scene()
    top.strand("top", list(duplex.strands["phosphorylated arm"].segs),
               mod5="Phos", mod3="ddC")
    bottom = Scene()
    bottom.strand("bottom", list(duplex.strands["amino arm"].segs), mod5="AmMC6")
    first = graph.input("adapter_forward", "Custom phosphorylated and ddC-blocked oligo",
                        K.OLIGO, state=top, source=GEO)
    second = graph.input("adapter_reverse", "Custom 5′ amino-modified oligo",
                         K.OLIGO, state=bottom, source=GEO)
    conditions = graph.input("adapter_annealing", "GEO adapter annealing program in water",
                             K.CONDITION, source=GEO)
    stock = graph.product("annealed_adapter", "Prepared custom adapter stock", K.ADAPTER,
                          state=duplex, source=GEO)
    graph.react("anneal_adapter", "Anneal the two deposited adapter oligos", S.HYBRIDIZATION,
                ((first, R.TEMPLATE), (second, R.STRUCTURAL), (conditions, R.CONDITION)),
                (stock,), source=GEO)
    donor = graph.product("adapter", "Annealed adapter aliquot for ligation", K.ADAPTER,
                          state=duplex, source=GEO)
    remainder = graph.product("adapter_remainder", "Remaining prepared adapter stock",
                              K.ADAPTER, state=duplex, source=GEO)
    graph.react("allocate_adapter", "Transfer one adapter aliquot to ligation", S.SPLIT,
                ((stock, R.TEMPLATE),), (donor, remainder), source=GEO)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "Untransferred adapter stock outside this reaction."))
    return donor


def physical_recovery(graph, template, key, label):
    beads = graph.input(key + "_beads", label, K.SELECTION, source=GEO)
    retained = graph.product(key + "_retained", label + " retained preparation",
                             template.kind, state=template.state)
    other = graph.product(key + "_removed", "Separated bead-workup fractions", K.WASTE)
    graph.react(key, label, S.CLEANUP, ((template, R.TEMPLATE), (beads, R.SELECTION)),
                (retained, other))
    graph.discard(other, "Physical SPRI separation with unquantified recovery and carryover")
    return retained


def protocol_graph():
    graph = ProtocolGraph("CapSeq — GSM8830586 downstream library component", authority=GEO)
    cdna = graph.input("cdna", "Amplified human white-blood-cell cDNA aliquot",
                       K.MOLECULAR, primary=True, source=GEO)
    declare_input_origin(graph, cdna, stage="Amplified white-blood-cell cDNA aliquot immediately before E7805S fragmentation",
                         source=GEO, limitation="GSM8830586 extraction protocol establishes this "
                         "aliquot and handoff. Upstream capsule chemistry and equivalence to the "
                         "final Science preparation remain unvalidated.",
                         version="September 2025 GEO sample record", title="CapSeq human white-blood-cell sample", url=GEO)
    fs_mix = graph.input("fs_mix", "NEBNext Ultra II FS E7805S enzyme mix", K.CATALYST, source=GEO)
    fs_buffer = graph.input("fs_buffer", "NEBNext Ultra II FS Reaction Buffer",
                            K.CONDITION, source=GEO)
    fs_program = graph.input("fs_program", "Sample-specific 37 °C fragmentation and 65 °C end preparation",
                             K.CONDITION, source=GEO)
    region = Construct([Segment("Amplified cDNA insert (symbolic length)", "N" * 8, placeholder=True)])
    prepared = dA_tailed_scene(repair_and_dA_tail(region, inferred=True),
                               label="Inferred end-repaired, dA-tailed representative")
    tailed = graph.product("tailed", "End-repaired and dA-tailed cDNA", K.MOLECULAR,
                           state=prepared, source=GUIDE, inferred=True)
    graph.react("fragment_and_prepare", "INFERRED end geometry — fragment, repair ends and add 3′ dA",
                S.FRAGMENTATION, ((cdna, R.TEMPLATE), (fs_mix, R.CATALYST),
                                  (fs_buffer, R.CONDITION), (fs_program, R.CONDITION)), (tailed,),
                source=GEO)
    first_beads = graph.input("before_ligation_low_cut", "SPRIselect for the deposited double-sided selection",
                              K.SELECTION, source=GEO)
    clear = graph.product("before_ligation_first_supernatant", "First-cut supernatant for the second bead cut",
                          K.MOLECULAR, state=tailed.state)
    oversized = graph.product("before_ligation_first_beads", "Excluded first-cut bead fraction", K.WASTE)
    graph.react("before_ligation_select_low", "Retain the first-cut supernatant in the 0.6×–0.8× selection",
                S.CLEANUP, ((tailed, R.TEMPLATE), (first_beads, R.SELECTION)), (clear, oversized),
                changes_molecule=False, source=GEO)
    graph.discard(oversized, "Outside the selected double-sided interval.")
    selected = physical_recovery(graph, clear, "before_ligation", "Second SPRI cut and 17.5 µL water elution")
    duplex = adapter_duplex()
    donor = annealed_adapter_stock(graph, duplex)
    ligase = graph.input("ligation_mix", "NEBNext Ultra II ligation master mix", K.CATALYST, source=GEO)
    enhancer = graph.input("ligation_enhancer", "NEBNext ligation enhancer", K.CONDITION, source=GEO)
    ligated = graph.product("ligated", "Adapter-ligated preparation", K.MOLECULAR,
                           state=sealed_adapter_end(selected.state, donor.state), source=GEO, inferred=True)
    graph.react("ligate", "INFERRED — seal a representative custom adapter–cDNA junction",
                S.LIGATION, ((selected, R.TEMPLATE), (donor, R.STRUCTURAL),
                             (ligase, R.CATALYST), (enhancer, R.CONDITION)), (ligated,),
                geometry=AdapterLigationGeometry.known(
                    "cohesive", selected.state, duplex,
                    statement="The deposited strands pair over a 12-base stem and leave one 3′ dT. "
                              "The named kit end-preparation mode supplies opposed 3′ dA overhangs."))
    water = graph.input("ligation_diluent", "Nuclease-free water to 100 µL",
                        K.CONDITION, source=GEO)
    diluted = graph.product("diluted_ligation", "Diluted adapter-ligation preparation",
                            K.MOLECULAR, state=ligated.state, source=GEO, inferred=True)
    graph.react("dilute_ligation", "Dilute the ligation to 100 µL before bead selection",
                S.GENERIC, ((ligated, R.TEMPLATE), (water, R.CONDITION)),
                (diluted,), changes_molecule=False, source=GEO)
    recovered = physical_recovery(graph, diluted, "after_ligation", "0.8× SPRI")
    pcr_template = graph.product("pcr_template", "20 µL aliquot of the cleaned ligation product",
                                 K.MOLECULAR, state=recovered.state, source=GEO)
    reserve = graph.product("pcr_template_reserve", "Remaining cleaned ligation eluate",
                            K.MOLECULAR, state=recovered.state, source=GEO)
    graph.react("allocate_pcr_template", "Transfer 20 µL from the 40 µL ligation eluate to PCR",
                S.SPLIT, ((recovered,R.TEMPLATE),), (pcr_template,reserve),
                changes_molecule=False, source=GEO)
    graph.mark_terminal(Terminal(reserve.id, Disposition.UNRESOLVED,
                                 "The GEO entry does not assign subsequent use of the untransferred stock."))
    forward = graph.input("forward_index", "2.5 µL forward indexing primer cited in Table S25",
                          K.OLIGO, source=GEO)
    reverse = graph.input("reverse_index", "2.5 µL reverse indexing primer cited in Table S25",
                          K.OLIGO, source=GEO)
    mix = graph.input("pcr_mix", "25 µL 2× KAPA HiFi HotStart ReadyMix", K.MOLECULAR, source=GEO)
    pol = graph.product("pcr_polymerase", "Polymerase from the same ReadyMix", K.CATALYST)
    dntps = graph.product("pcr_dntps", "Nucleotides from the same ReadyMix", K.MOLECULAR)
    buffer = graph.product("pcr_buffer", "Buffer from the same ReadyMix", K.CONDITION)
    graph.react("declare_pcr_mix", "Identify the contributors in the single ReadyMix aliquot",
                S.GENERIC, ((mix, R.TEMPLATE),), (pol, dntps, buffer),
                changes_molecule=False, source=GEO)
    graph.declare_reviewed_scope((mix.id, "declare_pcr_mix"), GEO)
    thermal_program = graph.input(
        "index_pcr_program",
        "95 °C for 3 min; 12 cycles of 98 °C for 20 s, 54 °C for 30 s and 72 °C for 20 s; 72 °C for 60 s",
        K.CONDITION, source=GEO,
    )
    insert, *_ = pcr_template.state.strands["ligated top"].segs
    paired_product = Scene.duplex((
        Segment("First PCR library end", "XXX", placeholder=True, inferred=True),
        insert,
        Segment("Second PCR library end", "XXX", placeholder=True, inferred=True),
    ), label="INFERRED — representative indexed cDNA duplex")
    copied = graph.product("indexed", "Indexed library preparation", K.LIBRARY,
                           state=paired_product, inferred=True)
    graph.react("index_pcr", "INFERRED — representative product of 12 cycles with Table S25 primers",
                S.PCR, ((pcr_template, R.TEMPLATE), (forward, R.STRUCTURAL),
                        (reverse, R.STRUCTURAL), (pol, R.CATALYST),
                        (dntps, R.STRUCTURAL), (buffer, R.CONDITION),
                        (thermal_program, R.CONDITION)), (copied,),
                geometry=PCRGeometry.unavailable(
                    pcr_template.state, reason="Table S25 remains inaccessible; exact primer and index geometry are open."))
    low_beads = graph.input("post_pcr_low_cut", "SPRIselect for the deposited double-sided post-PCR selection",
                            K.SELECTION, source=GEO)
    clear = graph.product("post_pcr_first_supernatant", "First-cut supernatant for the second bead cut",
                          K.LIBRARY, state=copied.state)
    oversized = graph.product("post_pcr_first_beads", "Excluded first-cut bead fraction", K.WASTE)
    graph.react("post_pcr_select_low", "Retain the first-cut supernatant in the 0.6×–0.8× selection",
                S.CLEANUP, ((copied, R.TEMPLATE), (low_beads, R.SELECTION)), (clear, oversized),
                source=GEO)
    graph.discard(oversized, "Outside the selected double-sided interval.")
    library = physical_recovery(graph, clear, "after_pcr", "Second SPRI cut and 20 µL water elution")
    graph.declare_reviewed_scope((low_beads.id, "post_pcr_select_low", "after_pcr_beads", "after_pcr"),
                                 GEO + "; Extraction protocol, post-PCR double-sided SPRI")
    graph.declare_reviewed_scope((
        cdna.id, "fs_mix", "fs_buffer", "fs_program", "fragment_and_prepare", "before_ligation_beads",
        "before_ligation", first_beads.id, "before_ligation_select_low", "adapter_forward", "adapter_reverse", "adapter_annealing",
        "anneal_adapter", "allocate_adapter", "ligation_mix", "ligation_enhancer",
        "ligate", "ligation_diluent", "dilute_ligation", "after_ligation_beads",
        "after_ligation", "allocate_pcr_template", "forward_index", "reverse_index",
        thermal_program.id, "index_pcr", library.id,
    ), GEO + "; Extraction protocol, sequenced white-blood-cell cDNA workup")
    graph.add_source_item(SourceItem(
        "published_index_and_capsule_geometry", "Published Table S25 and upstream capsule handoff",
        "GSM8830586 names the selected primers in Table S25 and describes the downstream white-blood-cell "
        "library. The Science supplement and table archive returned HTTP 403. "
        "Exact indexing contacts, equivalence to the Science version, and native capsule cDNA "
        "production remain unreviewed."))
    graph.sequence(library, SequencingPlan(
        acquired_roles=("Read 1", "Read 2"),
        read_uses={"Read 1": "extract", "Read 2": "include"},
        deposited_reads=tuple(DepositedReadLayout(
            run, ARCHIVED_MATES, f"https://www.ncbi.nlm.nih.gov/sra/{run}"
        ) for run in ARCHIVED_RUNS),
        limitation="All six SRX27885710 NextSeq 2000 runs store 34 bases in Read 1 and 89 in "
                   "Read 2. These spans describe the deposit. Instrument cycles, the original "
                   "linker boundaries, index acquisition and exact primer contacts remain open.",
    ))
    return graph


def render_page():
    from page import head, info
    from protocol_views import deposited_read_layouts
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing["after_pcr_retained"]
    title = "CapSeq"
    return "\n".join((
        head(title),
        '<main class="wrap"><h1>CapSeq</h1>',
        '<p><a href="01_capseq.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        '<p>The first mate supplies the cell barcodes and UMI. The transcript role of the '
        'second mate is inferred from this layout and the deposited gene-count analysis.</p>',
        read_spec_table((
            read_spec("Read 1", 34, "Deposited cell-barcode and UMI read", plan.read_uses["Read 1"]),
            read_spec("Read 2", 89, "Deposited transcript read", plan.read_uses["Read 2"]),
        ), plan.limitation),
        info('After removing the linker intervals, the depositor reassembles Read 1 as '
             'BC3 (8 bases), BC2 (10), BC1 (8), and UMI (8). These are processed positions. '
             f'<a href="{GEO}">GEO sample</a> · <a href="{ARCHIVE}">SRA experiment and six runs</a>.'),
        info("Private preview of the deposited human white-blood-cell cDNA preparation. "
             "The ligation product illustrates one fully joined end. Complete dual-end "
             "molecules and Table S25 primer contacts remain unresolved."),
        "<h2>cDNA library preparation</h2>",
        workflow_panel(workflow_from_protocol_graph(graph, "after_pcr_retained",
                                                    stop_steps={"before_ligation_select_low"})),
        '<details><summary>Deposited mate lengths by run</summary>',
        deposited_read_layouts(plan),
        '</details>',
        '<details><summary>Full cDNA preparation, adapter assembly and patent comparison</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "after_pcr_retained")),
        workflow_panel(workflow_from_protocol_graph(graph, "adapter")),
        panel(patent_p7_contact().rows(),
              caption="INFERRED — conditional p7 primer contact from patent Table 5. "
                      "The diagram shows the matched base interval, with the primer tail and "
                      "adapter modifications outside this comparison. The actual study primer "
                      "and index assignment remain open."),
        '</details>',
        "</main>",
    ))


def selftest():
    from checks import Check, Source, have
    from storage import sources_root

    graph = protocol_graph()
    checks = Check()
    checks("Ligation consumes an aliquot of the annealed adapter stock",
           graph.producer_of("adapter").id, "allocate_adapter")
    checks("Unused adapter stock stays outside ligation",
           graph.terminals["adapter_remainder"].disposition, Disposition.UNRESOLVED)
    checks("Each matched run records both deposited read lengths",
           tuple(run.reads for run in graph.sequencing["after_pcr_retained"].deposited_reads),
           (ARCHIVED_MATES,) * len(ARCHIVED_RUNS))
    source = Source(sources_root() / Path(__file__).resolve().parents[1].name /
                    "geo-GSM8830586-self-quick.txt", GEO)
    if have(checks, source):
        text = source.path.read_text()
        checks("Depositor's modified forward oligo", "/5Phos/" + FORWARD + "/3ddC" in text, True)
        checks("Depositor's modified reverse oligo", "/5AmMC6/" + REVERSE in text, True)
    checks.report()
