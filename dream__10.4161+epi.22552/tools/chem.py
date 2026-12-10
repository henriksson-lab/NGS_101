"""Private DREAM preview from sequential digestion to adapter-ready ends."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Row, Scene, Segment, revcomp, workflow_from_protocol_graph, workflow_panel
from copy import deepcopy
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from page import head, info
from pcr import PCRGeometry
from protocol_graph import DepositedReadLayout, Highlight, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, StepKind, Terminal
from protocol_model import Drawing
from restriction import Digest, RestrictionEnzyme

PAGE_FILE = "dream.html"
TITLE = "DREAM — methylation-sensitive restriction end signatures"
SOURCE = "Jelinek et al. (2012), doi:10.4161/epi.22552, Figure 1A and DREAM Methods p. 1376"
SMAI = Digest(RestrictionEnzyme("SmaI", "CCCGGG", 3, 3), "N", "N")
XMAI = Digest(RestrictionEnzyme("XmaI", "CCCGGG", 1, 5), "N", "N")
XMAI_FILL = XMAI.fill_in()
HEALTHY_SAMPLE_RUNS = ('SRR530710', 'SRR530711', 'SRR530712', 'SRR530713')


def healthy_sample_archive():
    """Keep the original sample metadata separate from either modeled gel fraction."""
    return SequencingPlan(
        acquired_roles=('Read 1',),
        deposited_reads=tuple(
            DepositedReadLayout(run, (('Read 1', 50),), f'https://www.ncbi.nlm.nih.gov/sra/{run}')
            for run in HEALTHY_SAMPLE_RUNS
        ),
        limitation='The matched SRX172501 record describes four single 50-base deposits from '
                   'healthy adult blood sample GSM979024 on Genome Analyzer II. The archive '
                   'does not assign a gel fraction or establish the original run mask.',
    )


def end_classes(*, after_xmai=False, tailed=False):
    """Show one right-hand end from each selected product class."""
    scene = Scene()
    for cut in (SMAI, XMAI):
        if cut is XMAI and not after_xmai:
            site = Segment("uncut methylated site", cut.enzyme.site, inferred=True)
            scene.strand("uncut", [site], label="XmaI substrate retained after SmaI")
            continue
        name = cut.enzyme.name
        paired = Segment("paired restriction end", cut.enzyme.site[cut.enzyme.bottom_cut:])
        top = [paired, Segment("genomic flank", "N", placeholder=True)]
        bottom = [Segment("opposite genomic flank", "N", placeholder=True),
                  Segment("opposite paired restriction end", revcomp(paired.top))]
        if cut is XMAI:
            top.insert(0, Segment("XmaI cohesive end", cut.enzyme.overhang))
            if tailed:
                bottom.append(Segment("new fill-in bases", XMAI_FILL.right_new_bottom))
        if tailed:
            bottom.append(Segment("fragment 3′ dA", "A"))
        label = f"Representative {name} end"
        scene.strand(name, top, label=label)
        scene.anneal(name + " opposite", bottom, to=name,
                     pair=("opposite paired restriction end", paired.name),
                     unpaired=("fragment 3′ dA",) if tailed else ())
        if tailed:
            scene.overhang(name + " opposite", "fragment 3′ dA",
                           polarity="3-prime", owner="substrate")
    return scene


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    dna = graph.input("gdna", "Human genomic DNA",
                      MaterialKind.MOLECULAR, primary=True,
                      state=Scene.duplex([Segment("CCCGGG recognition site", "CCCGGG")]))
    calibration_source = "Jelinek et al. 2012, PMC3528692 Methods, Methylation standards"
    standards = graph.input("calibration_standards", "Five separately prepared methylation standards",
                            MaterialKind.MOLECULAR, source=calibration_source)
    source = graph.product("calibrated_input", "Human genomic DNA mixed with the calibration standards",
                           MaterialKind.MOLECULAR, state=dna.state)
    graph.react("add_methylation_standards", "Add calibration standards before restriction digestion",
                StepKind.GENERIC, ((dna, InputRole.TEMPLATE), (standards, InputRole.SPIKE_IN)),
                (source,), changes_molecule=False, source=calibration_source)
    graph.declare_reviewed_scope((standards.id, "add_methylation_standards"), calibration_source)
    smai = graph.input("smai", "SmaI endonuclease", MaterialKind.CATALYST)
    blunt = graph.product("after_smai", "Blunt SmaI fragments and remaining uncleaved sites",
                          MaterialKind.MOLECULAR, state=end_classes())
    graph.react("smai_digest", "Digest the selected unmethylated sites with SmaI", StepKind.DIGESTION,
                ((source, InputRole.TEMPLATE), (smai, InputRole.CATALYST)), (blunt,))
    xmai = graph.input("xmai", "XmaI endonuclease", MaterialKind.CATALYST)
    digested = graph.product("after_xmai", "Mixed blunt and cohesive-end fragment classes",
                             MaterialKind.MOLECULAR, state=end_classes(after_xmai=True))
    graph.react("xmai_digest", "Cut remaining susceptible sites with XmaI in the same digest",
                StepKind.DIGESTION, ((blunt, InputRole.TEMPLATE), (xmai, InputRole.CATALYST)), (digested,))
    column = graph.input("column", "QIAquick PCR purification", MaterialKind.SELECTION)
    eluate = graph.product("purified_dna", "Column-recovered fragments", MaterialKind.MOLECULAR,
                           state=digested.state)
    waste = graph.product("column_waste", "Removed column fractions", MaterialKind.WASTE)
    graph.react("purify", "Purify and recover digested DNA", StepKind.CLEANUP,
                ((digested, InputRole.TEMPLATE), (column, InputRole.SELECTION)), (eluate, waste))
    graph.discard(waste, "Removed during column cleanup. Exact composition unresolved.")
    klenow = graph.input("klenow", "Klenow exo− polymerase", MaterialKind.CATALYST)
    nucleotides = graph.input("nucleotides", "dCTP, dGTP and dATP", MaterialKind.MOLECULAR)
    fill_buffer = graph.input("fill_buffer", "NEB buffer #2", MaterialKind.CONDITION)
    ready = graph.product("tailed_dna", "Filled and dA-tailed representative fragment ends",
                          MaterialKind.MOLECULAR, state=end_classes(after_xmai=True, tailed=True))
    graph.react("fill_and_tail", "Fill XmaI recesses and dA-tail both fragment classes",
                StepKind.EXTENSION, ((eluate, InputRole.TEMPLATE), (klenow, InputRole.CATALYST),
                                     (nucleotides, InputRole.NUCLEOTIDES),
                                     (fill_buffer, InputRole.CONDITION)), (ready,))
    guide = "Cited Quail et al. 2008, Fig. 1 and Supplementary Protocols 2 and 4"
    ligase = graph.input("ligase", "Rapid T4 DNA ligase (Enzymatics)", MaterialKind.CATALYST)
    geometry = reported_adapter_end(
        "Paired-end adapter reference", kind="cohesive", polarity="3-prime",
        terminal_sequence="T", substrate_scenes=(ready.state,), inferred=True,
        statement="The cited paired-end library guide establishes the A:T end class. "
                  "The exact study adapter choice and complete sealed strands remain open.")
    adapter = graph.input("paired_adapter", "Conditional historical Illumina paired-end adapter",
                          MaterialKind.ADAPTER, state=geometry.scenes[0], source=guide, inferred=True)
    adapter_tip = adapter.state.strands['adapter'].segs[-1]
    contact_scenes = []
    contact_pairs = []
    for cut in (SMAI, XMAI):
        partner = ready.state.strands[cut.enzyme.name + " opposite"]
        contact = deepcopy(adapter.state)
        label = f"{cut.enzyme.name} prepared 3′ end"
        contact.anneal(label, partner.segs, to="adapter", pair=(partner.segs[-1].name, adapter_tip.name))
        tip = contact.overhang(label, partner.segs[-1].name, owner="substrate", polarity="3-prime")
        contact_pairs.append((contact.overhangs[0], tip))
        contact_scenes.append(contact)
    geometry = AdapterLigationGeometry.known(
        "cohesive", ready.state, *contact_scenes, contact_pairs=tuple(contact_pairs),
        statement="The reported adapter end is compatible with the dA on either prepared class. "
                  "The study's adapter stock and exact seals remain open.")
    available = Scene()
    for cut in (SMAI, XMAI):
        name = cut.enzyme.name
        strand = ready.state.strands[name]
        partner = ready.state.strands[name + " opposite"]
        available.strand(name, [adapter_tip, *strand.segs], label=strand.label)
        available.anneal(name + " opposite", partner.segs, to=name,
                         pair=("opposite paired restriction end", "paired restriction end"),
                         label="Retained opposite strand")
        available.note(name, "A:T ligation reference at this retained fragment end. "
                       "The complete donor and exact covalent seals remain open.")
    adapted = graph.product("adapted_dna", "Adapter-ligation products and reaction companions",
                            MaterialKind.MOLECULAR, state=available, inferred=True)
    graph.react("ligate", "INFERRED — attach paired-end adapters to either prepared end class",
                StepKind.LIGATION,
                ((ready, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (adapted,), geometry=geometry, source=guide)
    gel = graph.input("size_selection_gel", "Agarose gel with a 100-bp DNA ladder", MaterialKind.SELECTION)
    slices = {
        prefix: graph.product(prefix + "_gel_slice", f"Excised {size} bp agarose slice",
                              MaterialKind.MOLECULAR, state=adapted.state)
        for prefix, size in (("short", "250–350"), ("long", "350–500"))
    }
    remainder = graph.product("gel_remainder", "Material outside the two excised slices",
                              MaterialKind.MOLECULAR)
    graph.react("select_gel_slices", "Excise two apparent library-size fractions",
                StepKind.SELECTION, ((adapted, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
                (*slices.values(), remainder), source=SOURCE)
    extraction = graph.input("gel_dna_extraction", "DNA extraction from excised agarose",
                             MaterialKind.CONDITION, source=SOURCE)
    cycling = graph.input("paired_pcr_cycles", "18 amplification cycles",
                          MaterialKind.CONDITION, source=SOURCE)
    instrument = graph.input("sequencer", "Illumina Genome Analyzer II or HiSeq 2000",
                             MaterialKind.CONDITION, source=SOURCE)
    graph.declare_reviewed_scope((instrument.id, cycling.id), SOURCE)
    for prefix, gel_slice in slices.items():
        fraction = graph.product(prefix + "_gel_eluate", "DNA recovered from this agarose slice",
                                 MaterialKind.MOLECULAR, state=gel_slice.state)
        extracted_waste = graph.product(prefix + "_extraction_waste",
                                        "Excluded material from this slice", MaterialKind.WASTE)
        graph.react(prefix + "_extract", "Extract DNA from this agarose slice",
                    StepKind.EXTRACTION,
                    ((gel_slice, InputRole.TEMPLATE), (extraction, InputRole.CONDITION)),
                    (fraction, extracted_waste), changes_molecule=False, source=SOURCE)
        graph.discard(extracted_waste, "Excluded during extraction from the excised slice.")
        forward = graph.input(prefix + "_paired_pcr_forward", "Illumina paired-end forward primer for this slice",
                              MaterialKind.OLIGO, source=SOURCE)
        reverse = graph.input(prefix + "_paired_pcr_reverse", "Illumina paired-end reverse primer for this slice",
                              MaterialKind.OLIGO, source=SOURCE)
        polymerase = graph.input(prefix + "_iproof", "iProof polymerase for this slice",
                                 MaterialKind.CATALYST, source=SOURCE)
        graph.declare_reviewed_scope((forward.id, reverse.id, polymerase.id), SOURCE)
        copied_rows = []
        for cut in (SMAI, XMAI):
            name = cut.enzyme.name
            interval = [part for part in fraction.state.strands[name].segs
                        if part is not adapter_tip]
            signature = Scene.duplex(interval, label=f"INFERRED — copied {name} signature interval")
            signature.note("top", "Local base sequence copied from the selected gel eluate. "
                           "The outer adapter and primer-derived ends remain unassigned.")
            copied_rows.extend((*signature.rows(), Row()))
        carryover_label = Row(chunks=[("Possible original adapter-bearing templates", None, False)])
        copy = Drawing(tuple(copied_rows + [carryover_label] + fraction.state.rows()))
        amplified = graph.product(prefix + "_amplified", "Amplified library from the selected slice",
                                  MaterialKind.MOLECULAR, state=copy, inferred=True)
        graph.react(prefix + "_pcr", "Amplify this gel eluate independently for 18 cycles",
                    StepKind.PCR,
                    ((fraction, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                     (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                     (cycling, InputRole.CONDITION)),
                    (amplified,), source=SOURCE,
                    geometry=PCRGeometry.unavailable(
                        fraction.state, reason="The source amplifies each selected agarose eluate with paired-end PCR "
                        "primers. Jelinek permits legacy paired-end or barcoded TruSeq ligation. "
                        "Neither size fraction is assigned one adapter stock. The cited Quail "
                        "sequences for analytical qPCR and short-amplicon sequencing do not "
                        "establish a production primer order or a footprint on these eluates."))
        beads = graph.input(prefix + "_ampure_library", "AMPure beads for this fraction",
                            MaterialKind.SELECTION, source=SOURCE)
        graph.declare_reviewed_scope((beads.id,), SOURCE)
        library = graph.product(prefix + "_library", "AMPure-recovered library for sequencing",
                                MaterialKind.LIBRARY, state=amplified.state, inferred=True)
        waste = graph.product(prefix + "_library_removed", "Removed library-cleanup fraction",
                              MaterialKind.WASTE)
        graph.react(prefix + "_library_cleanup", "Recover the amplified library using AMPure",
                    StepKind.CLEANUP,
                    ((amplified, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (library, waste), changes_molecule=False, source=SOURCE)
        graph.discard(waste, "Removed during recovery of this library.")
        loaded = graph.product(prefix + "_loaded_library", "Recovered size fraction submitted for sequencing",
                               MaterialKind.LIBRARY, state=library.state)
        submit = prefix + "_load_library"
        graph.react(submit, "Submit this independently amplified size fraction for acquisition",
                    StepKind.GENERIC, ((library, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                    (loaded,), changes_molecule=False, source=SOURCE)
        graph.declare_reviewed_scope((submit, loaded.id), SOURCE)
        graph.sequence(loaded, SequencingPlan(
            acquired_roles=("Read 1", "Read 2"),
            read_lengths={"Read 1": 36, "Read 2": 36},
            read_uses={"Read 1": "include", "Read 2": "include"},
            limitation="The defining Methods report paired 36-base acquisition on GAII or "
                       "HiSeq 2000. The HiSeq lane received PhiX. The lane spike-in is distinct from the DNA methylation standards. Neither platform is assigned "
                       "uniquely to this size fraction here. Analysis maps reads to SmaI sites and "
                       "counts the restriction-end signatures."
        ))
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "Fate and composition outside the recovered gel slices are unassigned."))
    graph.declare_reviewed_scope(
        ("gdna", "smai", "smai_digest", "xmai", "xmai_digest", "column", "purify",
         "klenow", "nucleotides", "fill_buffer", "fill_and_tail", "paired_adapter", "ligase", "ligate",
         "size_selection_gel", "select_gel_slices", "gel_dna_extraction",
         "short_extract", "long_extract", "short_pcr", "long_pcr", "short_library_cleanup",
         "long_library_cleanup", "short_library", "long_library"), SOURCE)
    graph.annotate(Highlight(
        "short_load_library", "Original study deposit and sample scope",
        "GSE39787 links the defining article, including healthy-donor white blood cell "
        "sample GSM979024. Its SRX172501 record describes single 50-base deposits on "
        "Genome Analyzer II. The published preparation describes paired 36-base acquisition. "
        "The archive does not identify the adapter stock or the origin of each deposited "
        "stream in one of the two gel slices.",
    ))
    graph.add_source_item(SourceItem(
        "production_adapter", "Study-specific adapter stock and sealed geometry",
        "Published Materials and Methods (Jelinek et al., Epigenetics p. 1376) allow paired-end "
        "or barcoded TruSeq ligation on the dA-tailed fragments. Quail et al. 2008 Supplementary "
        "Protocols 2 and 4 identify the historical paired-end class. The exact stock for each "
        "gel fraction and the complete native seal remain unresolved.",
    ))
    graph.add_source_item(SourceItem(
        "production_pcr", "Production primer orders and occupied contacts",
        "The original Methods report independent 18-cycle PCR of the recovered 250–350 bp and "
        "350–500 bp fractions and subsequent AMPure recovery. The cited paired-end protocol "
        "does not establish the study's ordered primer stocks on the actual library ends.",
    ))
    return graph


def render_page():
    import seqprimers as sp
    from protocol_views import deposited_read_layouts

    graph = protocol_graph()
    plan = graph.sequencing['short_loaded_library']
    matched_archive = healthy_sample_archive()
    smai_signature = SMAI.right_top.removesuffix('N')
    xmai_signature = XMAI.right_top.removesuffix('N')
    return "\n".join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_dream.html">Research notes</a></p>', info(SOURCE),
        '<h2>Sequencing readout</h2>',
        info(f'Analysis distinguishes the SmaI signature {smai_signature} and '
             f'the XmaI signature {xmai_signature} at the mapped restriction sites.'),
        '<p>The paper reports paired 36-base reads. The healthy adult white blood cell '
        'sample GSM979024 has four archived runs with one 50-base read per spot. '
        'The cited paired-end library guide permits either single- or paired-end acquisition '
        'of the same library design. The archived runs leave the adapter stock and '
        'gel-fraction assignment open.</p>',
        sp.read_spec_table(
            (sp.read_spec(role, plan.read_lengths[role],
                          'One end of the selected restriction fragment', plan.read_uses[role])
             for role in plan.acquired_roles), plan.limitation),
        '<h2>Generate the two restriction-end signatures and attach adapters</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'adapted_dna',
                                                    stop_steps={'add_methylation_standards'})),
        info('The two gel fractions are amplified independently. The reported paired-end '
             'or barcoded TruSeq choices leave the stock and native PCR contacts open.'),
        '<details><summary>Healthy-donor archive evidence</summary>',
        deposited_read_layouts(matched_archive, 'GSM979024'),
        info(matched_archive.limitation),
        '</details>',
        '<details><summary>Amplification and recovery of the 250–350 bp fraction</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'short_loaded_library',
                                                    stop_steps={'select_gel_slices'})), '</details>',
        '<details><summary>Amplification and recovery of the 350–500 bp fraction</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'long_loaded_library',
                                                    stop_steps={'select_gel_slices'})), '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("SmaI starts the representative blunt fragment at GGG", SMAI.right_top, "GGGN")
    check("XmaI starts the representative fragment at CCGGG", XMAI.right_top, "CCGGGN")
    check("XmaI recess fill derives from the cohesive end", XMAI_FILL.right_new_bottom, "CCGG")
    check("Separate gel fractions enter separate sequencing libraries",
          tuple(graph.sequencing), ("short_loaded_library", "long_loaded_library"))
    check.report()
