"""Private DREAM preview from sequential digestion to adapter-ready ends."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment, complement_segments, revcomp, workflow_from_protocol_graph, workflow_panel
from copy import deepcopy
from adapter_ligation import AdapterLigationGeometry
from illumina import PE_PCR_PRIMER_2, PE_READ2_PRIMER, STEM, TRUSEQ_P5_FULL, TRUSEQ_READ1
from page import head, info
from pcr import PCRStrandContact, StrandPCRGeometry
from protocol_graph import DepositedReadLayout, Highlight, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceCoverage, SourceItem, StepKind, Terminal
import seqprimers as sp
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


PE_SOURCE = ("INFERRED cited Illumina paired-end design (Methods reference 41, Quail et al. 2008): "
             "PE adapters, PE PCR Primers 1.0/2.0 and PE Read 1/Read 2 sequencing primers from Illumina "
             "Adapter Sequences #1000000002694, obsolete Paired End DNA oligos; drawn under the "
             "2026-12-20 standard-vendor-chemistry rule")
PE_ADAPTER2_ARM = "GGTTCAGCAGGAATGCCGAG"
P5_ARM = TRUSEQ_P5_FULL[:-len(TRUSEQ_READ1)]
PE2_TAIL = revcomp(PE_PCR_PRIMER_2)[1 + len(STEM) + len(PE_ADAPTER2_ARM):]
if revcomp(PE_PCR_PRIMER_2)[1:1 + len(STEM) + len(PE_ADAPTER2_ARM)] != STEM + PE_ADAPTER2_ARM:
    raise AssertionError("PE PCR Primer 2.0 does not pair with the PE adapter 2 strand")
READ_PRIMERS = (sp.custom("Read 1", "PE Read 1 Sequencing Primer", TRUSEQ_READ1, PE_SOURCE),
                sp.custom("Read 2", "PE Read 2 Sequencing Primer", PE_READ2_PRIMER, PE_SOURCE))


def paired_end_adapter():
    tail = Segment("PE adapter 3′ dT", TRUSEQ_READ1[-1], inferred=True)
    top_core = Segment("PE adapter top stem", TRUSEQ_READ1[-len(STEM) - 1:-1], inferred=True)
    bottom_core = Segment("PE adapter bottom stem", STEM, inferred=True)
    scene = Scene()
    scene.strand("PE top", [Segment("PE adapter top arm", TRUSEQ_READ1[:-len(STEM) - 1], inferred=True),
                            top_core, tail])
    scene.anneal("PE bottom", [bottom_core, Segment("PE adapter bottom arm", PE_ADAPTER2_ARM, inferred=True)],
                 to="PE top", pair=(bottom_core.name, top_core.name),
                 unpaired=("PE adapter bottom arm",), mod5="p")
    scene.ligation_end("PE top", tail.name, kind="cohesive", polarity="3-prime")
    return scene


def sealed_classes(adapter, tailed):
    """One sealed adapter end on each prepared restriction-end class."""
    top_arm = adapter.strands["PE top"].segs
    bottom_arm = adapter.strands["PE bottom"].segs
    scene = Scene()
    for cut in (SMAI, XMAI):
        name = cut.enzyme.name
        top = tailed.strands[name].segs
        bottom = tailed.strands[name + " opposite"].segs
        scene.strand(name, [*top_arm, *top], label=f"INFERRED — adapter-ligated {name} end")
        scene.anneal(name + " opposite", [*bottom, *bottom_arm], to=name,
                     pair=(bottom[-1].name, top_arm[-1].name), unpaired=(bottom_arm[-1].name,))
        scene.junction(name, top_arm[-1].name, top[0].name, "Adapter 3′ to fragment 5′")
        scene.junction(name + " opposite", bottom[-1].name, bottom_arm[0].name, "Fragment 3′ to adapter 5′")
    return scene


def library_parts(cut):
    """Two-ended PE library copy carrying one restriction-end signature at Read 1."""
    end = [part for part in end_classes(after_xmai=True, tailed=True).strands[cut.enzyme.name].segs
           if not part.placeholder]
    return [Segment("P5 arm", P5_ARM, inferred=True),
            Segment("PE Read 1 site", TRUSEQ_READ1[:-1], inferred=True),
            Segment("adapter dT", TRUSEQ_READ1[-1], inferred=True),
            *end,
            Segment("genomic interval", "NNNN", placeholder=True,
                    note="Genomic DNA to the opposite end, usually a neighbouring SmaI/XmaI site; length 250–500 bp library"),
            Segment("opposite-end dA", "A", inferred=True),
            Segment("PE adapter 2 region", STEM + PE_ADAPTER2_ARM, inferred=True),
            Segment("PE PCR Primer 2.0 tail", PE2_TAIL, inferred=True)]


def library_construct(cut):
    return Construct(library_parts(cut), name=f"INFERRED DREAM library, {cut.enzyme.name} end at Read 1")


def library_classes():
    scene = Scene()
    for cut in (SMAI, XMAI):
        name = cut.enzyme.name
        top = library_parts(cut)
        bottom = complement_segments(top)
        scene.strand(name, top, label=f"INFERRED — library copy with the {name} signature at Read 1")
        scene.anneal(name + " copy", bottom, to=name, pair=(bottom[-1].name, top[0].name))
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
    ligase = graph.input("ligase", "Rapid T4 DNA ligase (Enzymatics)", MaterialKind.CATALYST)
    adapter_state = paired_end_adapter()
    adapter = graph.input("paired_adapter", "Illumina paired-end adapter duplex (3′ dT)",
                          MaterialKind.ADAPTER, state=adapter_state, source=PE_SOURCE, inferred=True)
    contact = deepcopy(ready.state)
    donor_tip = adapter_state.strands['PE top'].segs[-1]
    partner = ready.state.strands['SmaI opposite']
    contact.anneal('reference adapter tip', [donor_tip], to='SmaI opposite',
                   pair=(donor_tip.name, partner.segs[-1].name),
                   label='INFERRED — adapter dT paired to the fragment dA')
    geometry = AdapterLigationGeometry.known(
        "cohesive", adapter_state, ready.state, contact,
        statement="DREAM Methods ligate Illumina paired-end or barcoded TruSeq adapters to the dA-tailed "
                  "fragments. INFERRED — the cited paired-end adapter supplies the 3′ dT that pairs with "
                  "the dA of either restriction-end class.")
    adapted = graph.product("adapted_dna", "Adapter-ligated SmaI- and XmaI-end fragments",
                            MaterialKind.MOLECULAR, state=sealed_classes(adapter_state, ready.state),
                            inferred=True)
    graph.react("ligate", "INFERRED — attach paired-end adapters to either prepared end class",
                StepKind.LIGATION,
                ((ready, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (ligase, InputRole.CATALYST)), (adapted,), geometry=geometry, source=SOURCE)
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
        forward = graph.input(prefix + "_paired_pcr_forward", "Illumina PE PCR Primer 1.0 for this slice",
                              MaterialKind.OLIGO, source=PE_SOURCE, inferred=True,
                              state=Construct([Segment("PE PCR Primer 1.0", TRUSEQ_P5_FULL, inferred=True)]))
        reverse = graph.input(prefix + "_paired_pcr_reverse", "Illumina PE PCR Primer 2.0 for this slice",
                              MaterialKind.OLIGO, source=PE_SOURCE, inferred=True,
                              state=Construct([Segment("PE PCR Primer 2.0", PE_PCR_PRIMER_2, inferred=True)]))
        polymerase = graph.input(prefix + "_iproof", "iProof polymerase for this slice",
                                 MaterialKind.CATALYST, source=SOURCE)
        graph.declare_reviewed_scope((polymerase.id,), SOURCE)
        graph.declare_reviewed_scope((forward.id, reverse.id), PE_SOURCE)
        anneal = 1 + len(STEM) + len(PE_ADAPTER2_ARM)
        pcr_geometry = StrandPCRGeometry(
            fraction.state,
            tuple(PCRStrandContact(f"{cut.enzyme.name} opposite", reverse.id, reverse.state, anneal)
                  for cut in (SMAI, XMAI)),
            "INFERRED — PE PCR Primer 2.0 pairs across the phosphorylated adapter strand and the "
            "adjacent fragment dA of each class. PE PCR Primer 1.0 ends in the Read 1 site, so it "
            "primes the first copy.")
        amplified = graph.product(prefix + "_amplified", "Amplified library from the selected slice",
                                  MaterialKind.MOLECULAR, state=library_classes(), inferred=True)
        graph.react(prefix + "_pcr", "Amplify this gel eluate independently with PE PCR primers",
                    StepKind.PCR,
                    ((fraction, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                     (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                     (cycling, InputRole.CONDITION)),
                    (amplified,), source=SOURCE, geometry=pcr_geometry)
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
                               MaterialKind.LIBRARY, state=library.state, inferred=True)
        submit = prefix + "_load_library"
        graph.react(submit, "Submit this independently amplified size fraction for acquisition",
                    StepKind.GENERIC, ((library, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                    (loaded,), changes_molecule=False, source=SOURCE)
        graph.declare_reviewed_scope((submit, loaded.id), SOURCE)
        graph.sequence(loaded, SequencingPlan(
            library=library_construct(SMAI), primers=READ_PRIMERS,
            acquired_roles=("Read 1", "Read 2"),
            read_lengths={"Read 1": 36, "Read 2": 36},
            read_uses={"Read 1": "include", "Read 2": "include"},
            limitation="The defining Methods report paired 36-base acquisition on GAII or "
                       "HiSeq 2000. The HiSeq lane received PhiX. The lane spike-in is distinct from the DNA methylation standards. Neither platform is assigned "
                       "uniquely to this size fraction here. Analysis maps reads to SmaI sites and "
                       "counts the restriction-end signatures. The paired-end adapter, PCR primers and "
                       "sequencing primers are the cited Illumina paired-end design, drawn as inferred."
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
    graph.cover_source_item(SourceCoverage(
        "production_adapter", "modelled", "ligate",
        reason="Reviewed 2026-12-21: the DREAM Methods (PMC3528692, local copy) name the cited Illumina "
               "paired-end adapters (reference 41, Quail et al. 2008) or barcoded TruSeq adapters, unmodified. "
               "Under the 2026-12-20 standard-vendor-chemistry rule the cited paired-end adapter is drawn as "
               "inferred from Illumina Adapter Sequences (obsolete Paired End DNA oligos). The TruSeq option "
               "shares the dA/dT ligation, Read 1 entry and restriction-end read signature; the page states it."))
    graph.add_source_item(SourceItem(
        "production_pcr", "Production primer orders and occupied contacts",
        "The original Methods report independent 18-cycle PCR of the recovered 250–350 bp and "
        "350–500 bp fractions and subsequent AMPure recovery. The cited paired-end protocol "
        "does not establish the study's ordered primer stocks on the actual library ends.",
    ))
    graph.cover_source_item(SourceCoverage(
        "production_pcr", "modelled", "short_pcr",
        reason="Reviewed 2026-12-21: the Methods amplify each eluate with 'Illumina paired end PCR primers' "
               "(reference 41). PE PCR Primers 1.0 and 2.0 and the PE Read 1/Read 2 sequencing primers are "
               "drawn as inferred from Illumina Adapter Sequences under the standard-vendor-chemistry rule."))
    return graph


def render_page():
    from chemdraw import panel
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, SourceRead, assemble_page, deposited_read_layouts

    graph = protocol_graph().require_publishable()
    matched_archive = healthy_sample_archive()
    smai_signature = SMAI.right_top.removesuffix('N')
    xmai_signature = XMAI.right_top.removesuffix('N')
    readout = SequencingReadout(
        'short_loaded_library',
        caption='INFERRED — 250–350 bp DREAM library with the SmaI signature at Read 1',
        note='The drawn library is the 250–350 bp gel fraction from human blood DNA; the 350–500 bp '
             'fraction has the same structure. The restriction ends come from Figure 1A and the '
             'DREAM Methods. The paired-end adapter, PCR primers and sequencing primers are the cited '
             'Illumina paired-end design and are inferred. The Methods also allow barcoded TruSeq '
             'adapters, which keep the same dA/dT ligation and Read 1 signature.',
        reads=(SourceRead('Read 1', 36,
                          f'Starts at the restriction end: {smai_signature} for a SmaI cut '
                          f'(unmethylated site) or {xmai_signature} for an XmaI cut (methylated site). '
                          'Reads are mapped to SmaI sites and the two signatures counted.', 'include'),
               SourceRead('Read 2', 36,
                          'Opposite end of the same fragment, usually a neighbouring SmaI/XmaI site.',
                          'include')),
        after_html=panel(Scene.duplex(library_parts(XMAI)).rows(), cls='long',
                         caption='INFERRED — the same library with the XmaI signature at Read 1'),
    )
    return assemble_page(graph, (
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        info('<a href="https://doi.org/10.4161/epi.22552">Jelinek et al. (2012)</a>. SmaI cuts '
             'unmethylated CCCGGG sites bluntly, then XmaI cuts the remaining methylated sites with a '
             'four-base overhang. After fill-in, the two cut positions leave different sequences at '
             'the fragment ends, which the sequencing reads report as methylation signatures.'),
        '<p class="research-notes"><a href="01_dream.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        AnnotationSlot.INTRO,
        '<h2>From methylated and unmethylated sites to the sequenced library</h2>',
        AnnotationSlot.BEFORE_WORKFLOW,
        workflow_panel(workflow_from_protocol_graph(graph, 'short_loaded_library',
                                                    stop_steps={'add_methylation_standards'})),
        readout,
        '<details><summary>Amplification and recovery of the 350–500 bp fraction</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'long_loaded_library',
                                                    stop_steps={'select_gel_slices'})), '</details>',
        '<details><summary>Healthy-donor archive evidence</summary>',
        deposited_read_layouts(matched_archive, 'GSM979024'),
        info(matched_archive.limitation),
        '</details>',
        AnnotationSlot.AFTER_WORKFLOW,
        info(SOURCE),
        '</main>',
    ), collapse_detail_views=True)


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("SmaI starts the representative blunt fragment at GGG", SMAI.right_top, "GGGN")
    check("XmaI starts the representative fragment at CCGGG", XMAI.right_top, "CCGGGN")
    check("XmaI recess fill derives from the cohesive end", XMAI_FILL.right_new_bottom, "CCGG")
    check("Separate gel fractions enter separate sequencing libraries",
          tuple(graph.sequencing), ("short_loaded_library", "long_loaded_library"))
    check("Graph is publishable", graph.publication_problems(), [])
    check("Page carries the finished marker", 'data-protocol-complete="true"' in render_page(), True)
    check.report()
