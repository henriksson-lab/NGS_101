"""Private Methyl-seq digest and reported library preparation."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from adapter_ligation import AdapterLigationGeometry
from chemdraw import (
    Construct, Scene, Segment, complement_segments, panel,
    workflow_from_protocol_graph, workflow_panel,
)
from endprep import dA_tailed_scene, repair_and_dA_tail
from page import head, info
from pcr import PCRGeometry
from protocol_graph import (
    DepositedReadLayout, InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan, SourceItem,
    StepKind as S, Disposition, Terminal,
)
from protocol_views import deposited_read_layouts

PAGE_FILE = "methyl-seq.html"
SOURCE = "Brunner et al. doi:10.1101/gr.088773.108, Methyl-seq and meDIPSeq library construction"
RESTRICTION_SITE = "CCGG"
LIVER_EXPERIMENT = 'https://www.ncbi.nlm.nih.gov/sra/SRX002779'
LIVER_DEPOSITS = tuple(
    DepositedReadLayout(run, (('Read 1', length),), LIVER_EXPERIMENT)
    for run, length in (('SRR013784', 28), ('SRR013786', 36),
                        ('SRR013787', 28), ('SRR013788', 28))
)
RESTRICTION_CUT = 1


def restriction_duplex_parts():
    return (
        Segment("Paired G next to restriction overhang", RESTRICTION_SITE[-1:],
                inferred=True),
        Segment("Genomic duplex interval", "N" * 24, placeholder=True),
        Segment("Paired C next to opposite restriction overhang", RESTRICTION_SITE[:1],
                inferred=True),
    )


def digest_fragment():
    scene = Scene()
    parts = restriction_duplex_parts()
    tail = Segment("Restriction-derived 5′ overhang",
                   RESTRICTION_SITE[RESTRICTION_CUT:-RESTRICTION_CUT], inferred=True)
    scene.strand("Top", [tail, *parts], mod5="p", mod3="OH")
    scene.anneal("Bottom", [tail, *parts], to="Top",
                 pair=(parts[0].name, parts[-1].name), mod5="p", mod3="OH")
    for strand in ("Top", "Bottom"):
        scene.overhang(strand, tail.name, polarity="5-prime", owner="substrate")
    return scene


def illumina_end_prep_reference():
    """Illustrate filled restriction ends under the historical kit workflow."""
    overhang = RESTRICTION_SITE[RESTRICTION_CUT:-RESTRICTION_CUT]
    reference = Construct([
        Segment("Restriction-derived 5′ bases", overhang, inferred=True),
        *restriction_duplex_parts(),
        Segment("Complement copied during end repair", overhang, inferred=True),
    ], name="Conditional filled-end reference")
    scene = dA_tailed_scene(repair_and_dA_tail(reference, inferred=True),
                            label="Conditional Illumina guide end-prepared fragment")
    adapter_tip = Segment("Guide adapter 3′ dT", "T", inferred=True)
    scene.anneal("guide adapter", [adapter_tip], to="top",
                 pair=(adapter_tip.name, "top 3-prime dA"),
                 label="Guide adapter contact only")
    scene.ligation_end("guide adapter", adapter_tip.name, kind="cohesive", polarity="3-prime")
    return scene


def amplify(graph, template, key, label, kind):
    forward = graph.input(key + "_fwd", "Forward PCR primer", K.OLIGO)
    reverse = graph.input(key + "_rev", "Reverse PCR primer", K.OLIGO)
    polymerase = graph.input(key + "_enzyme", "PCR polymerase", K.CATALYST)
    state = template.state
    result = graph.product(key + "_product", label, kind, state=state, inferred=True)
    graph.react(key, label, S.PCR,
                ((template, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                 (polymerase, R.CATALYST)), (result,),
                geometry=PCRGeometry.unavailable(
                    state, reason=template.label + " supplies this PCR. Primer identities and "
                    "landing sites require original Supplemental Protocol 1."))
    return result


def protocol_graph(enzyme="HpaII"):
    if enzyme not in ("HpaII", "MspI"):
        raise ValueError("Select one of the source restriction digests.")
    graph = ProtocolGraph("Methyl-seq " + enzyme, authority=SOURCE,
                          representation="published_instance")
    dna = graph.input("dna", "Selected genomic DNA preparation", K.MOLECULAR, primary=True,
                      source=SOURCE)
    allocated = graph.product("digest_input", "5 µg genomic DNA for this independently prepared digest",
                              K.MOLECULAR)
    remainder = graph.product("unallocated_dna", "Any genomic DNA outside this allocation",
                              K.MOLECULAR)
    graph.react("allocate_digest_input", "Allocate genomic DNA for the selected digest", S.SPLIT,
                ((dna, R.TEMPLATE),), (allocated, remainder),
                changes_molecule=False, source=SOURCE)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "Amount and handling outside the 5 µg digest are unassigned."))
    nuclease = graph.input("enzyme", enzyme, K.CATALYST, source=SOURCE)
    digest = graph.product("digest", "Restriction products and reaction companions", K.MOLECULAR,
                           state=digest_fragment(), inferred=True)
    graph.react("digest_dna", f"INFERRED — representative {enzyme} fragment with two 5′ CG ends",
                S.DIGESTION, ((allocated, R.TEMPLATE), (nuclease, R.CATALYST)), (digest,),
                source=SOURCE)
    graph.declare_reviewed_scope(("dna", "allocate_digest_input", nuclease.id, "digest_dna"),
                                 SOURCE + "; 5 µg genomic DNA and separate isoschizomer reactions")
    incoming = graph.product("library_preligation_feed",
                             "Digest-derived DNA entering the historical kit preparation",
                             K.MOLECULAR, state=digest.state)
    graph.react("enter_historical_library_prep", "Transfer the recovered digest to library preparation",
                S.GENERIC, ((digest, R.TEMPLATE),), (incoming,),
                changes_molecule=False, source=SOURCE,
                reason="The article identifies the digest-derived DNA as the library preparation "
                       "input. Unspecified end processing remains part of the ligation boundary.")
    graph.declare_reviewed_scope(("enter_historical_library_prep",), SOURCE)
    adapter_view = Scene()
    adapter_view.strand("Historical Illumina adapter stock", [
        Segment("Ordered kit strands", "[historical stock members and ends unassigned]", placeholder=True),
    ])
    adapter = graph.input("adapter", "Historical Illumina Library Construction Kit adapters",
                          K.ADAPTER, state=adapter_view, source=SOURCE)
    ligase = graph.input("ligase", "Library adaptor ligase", K.CATALYST)
    _, *interior = incoming.state.strands["Top"].segs
    adapted = Scene()
    adapted.strand(
        "top",
        [Segment("Left library end", "[adapter and junction]", placeholder=True),
         *interior,
         Segment("Right library end", "[junction and adapter]", placeholder=True)],
        label="INFERRED — retained genomic duplex with unresolved library ends",
    )
    adapted.anneal("bottom", complement_segments(interior), to="top",
                   pair=(interior[0].name + "'", interior[0].name),
                   label="Complementary genomic strand")
    adapted.note("top", "This interior comes from the modeled digest. The paper establishes "
                 "Illumina adapters. Their sequences, lengths, junctions and preparation "
                 "of the restriction overhangs require Supplemental Protocol 1.")
    ligated = graph.product("ligated", "Adaptor-bearing fragment preparation",
                            K.MOLECULAR, state=adapted, inferred=True)
    graph.react("ligation", "Ligate library adapters", S.LIGATION,
                ((incoming, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)), (ligated,),
                geometry=AdapterLigationGeometry.unavailable(
                    "The retained digest reference has 5′ CG ends. It does not establish "
                    "what ligation received after any preligation workup. The distinct historical "
                    "Illumina Rev. A dA-tailed comparator does not resolve that boundary. "
                    "The original Supplemental Protocol 1 remains necessary.", incoming.state, adapter.state),
                source=SOURCE)
    first = amplify(graph, ligated, "initial_pcr", "Amplify adaptor-bearing DNA", K.MOLECULAR)
    gel = graph.input("gel", "Gel selection of 100–350 bp DNA with adapters included",
                      K.SELECTION, source=SOURCE)
    band = graph.product("selected_band", "Excised adapter-bearing DNA band",
                         K.MOLECULAR, state=first.state)
    rejected = graph.product("rejected", "Excluded gel material", K.WASTE)
    graph.react("select_gel", "Select the reported adapter-bearing PCR size interval", S.SELECTION,
                ((first, R.TEMPLATE), (gel, R.SELECTION)), (band, rejected), source=SOURCE)
    graph.discard(rejected, "Outside the selected gel interval.")
    extraction = graph.input("gel_extraction", "Gel extraction conditions, formulation unresolved",
                             K.CONDITION, source=SOURCE)
    recovered = graph.product("selected", "DNA recovered from the selected gel interval",
                              K.MOLECULAR, state=band.state)
    graph.react("recover_gel", "Extract DNA from the selected gel fraction",
                S.EXTRACTION, ((band, R.TEMPLATE), (extraction, R.CONDITION)),
                (recovered,), source=SOURCE)
    amplified = amplify(graph, recovered, "second_pcr", "Amplify the recovered gel fraction", K.LIBRARY)
    graph.declare_reviewed_scope(("adapter", "ligase", "ligation", "initial_pcr", "second_pcr"), SOURCE)
    graph.declare_reviewed_scope(
        tuple(step + suffix for step in ('initial_pcr', 'second_pcr')
              for suffix in ('_fwd', '_rev', '_enzyme')),
        SOURCE + '; the reported amplification stages require primers and polymerase. '
        'The original Supplemental Protocol 1 remains necessary for exact stocks and contacts.')
    run_source = "Brunner et al., Illumina sequencing and primary analysis"
    instrument = graph.input("genome_analyzer", "Illumina 1G Genome Analyzer", K.CONDITION,
                             source=run_source)
    library = graph.product("sequencing_library", "Reamplified library submitted for sequencing",
                            K.LIBRARY, state=amplified.state)
    graph.react("submit_library", "Submit the reamplified library to the Genome Analyzer", S.GENERIC,
                ((amplified, R.TEMPLATE), (instrument, R.CONDITION)), (library,),
                changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope(("gel", "select_gel", "gel_extraction", "recover_gel"), SOURCE)
    graph.declare_reviewed_scope((instrument.id, "submit_library", library.id), run_source)
    archive_note = (
        " The matched adult-liver HpaII experiment SRX002779 has five single-end runs. "
        "Four have fixed deposited lengths. SRR013785 has no read-length statistics."
        if enzyme == "HpaII" else ""
    )
    graph.sequence(library, SequencingPlan(
        limitation="Illumina 1G Genome Analyzer. The 25-base alignment setting describes "
                   "downstream processing. Native run cycles and primer geometry remain open."
                   + archive_note,
        acquired_roles=('Read 1',) if enzyme == 'HpaII' else (),
        deposited_reads=LIVER_DEPOSITS if enzyme == 'HpaII' else ()))
    graph.add_source_item(SourceItem(
        "supplement", "Original Supplemental Protocol 1 and historical Illumina kit",
        "Supplemental Protocol 1 covers the HpaII/MspI route. Supplemental Protocol 2 belongs to "
        "meDIP-seq. The publisher supplement, exact crosswalk from SRA008154, native end "
        "processing, PCR contacts and acquired read geometry remain open."))
    return graph


def render_page():
    import seqprimers as sp

    graph = protocol_graph('HpaII')
    plan = graph.sequencing['sequencing_library']
    return "\n".join((
        head('Methyl-seq'), '<main class="wrap"><h1>Methyl-seq</h1>',
        '<p><a href="01_methyl_seq.html">Research notes</a></p>',
        info('Private preview of the HpaII restriction library and separate MspI comparison.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>A genomic tag maps one end of a fragment cut at a CCGG site. The separate '
        'MspI library shows which sites can be measured. HpaII tags at those sites '
        'report cleavage of unmethylated DNA.</p>',
        sp.read_spec_table((sp.read_spec('Read 1', None,
                                        'Locate a restriction fragment end. HpaII tags retained '
                                        'for analysis start with the 5′ CGG cut signature.',
                                        'include'),), plan.limitation),
        panel(graph.materials['sequencing_library'].state.rows(),
              caption='INFERRED — genomic duplex retained through both PCRs. '
                      'The study supplement is needed to place adapter junctions and sequencing primers.'),
        '<h2>From the HpaII restriction fragment to the selected library</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'sequencing_library',
                                                    stop_steps={'allocate_digest_input'})),
        '<details><summary>Matched adult-liver sequencing archive</summary>',
        deposited_read_layouts(plan),
        f'<p>The matched experiment declares single-end acquisition. '
        f'<a href="{LIVER_EXPERIMENT}">SRX002779 adult-liver HpaII</a></p>',
        '</details>',
        '<details><summary>Separate MspI digest library</summary>',
        workflow_panel(workflow_from_protocol_graph(protocol_graph('MspI'), 'sequencing_library')),
        '</details>',
        '<details><summary>Conditional historical Illumina end preparation</summary>',
        info("The <a href='https://www.seqanswers.com/filedata/fetch?id=307372'>2007 Illumina "
             "Genomic DNA guide</a>, part 11251892 Rev. A, places blunting and dA-tailing "
             "before ligation to a 3′ dT adapter. Study-specific use of those steps remains open. "
             "<a href='https://genome.cshlp.org/content/suppl/2009/05/01/gr.088773.108.DC1'>"
             "Publisher supplement locator</a>."),
        panel(illumina_end_prep_reference().rows(),
              caption='INFERRED comparison — filled and dA-tailed DNA under the historical guide'),
        '</details>', '</main>',
    ))


def selftest():
    from checks import Check

    checks = Check()
    for enzyme in ("HpaII", "MspI"):
        graph = protocol_graph(enzyme)
        checks(f"{enzyme} second PCR takes the physically selected gel fraction",
               graph.steps["second_pcr"].inputs[0].material, "selected")
        core = graph.materials["digest"].state.strands["Top"].segs[1:]
        for material in ("ligated", "initial_pcr_product", "second_pcr_product", "sequencing_library"):
            checks(f"{enzyme} {material} retains the restriction-adjacent duplex",
                   graph.materials[material].state.strands["top"].segs[1:-1], core)
    checks.report()
