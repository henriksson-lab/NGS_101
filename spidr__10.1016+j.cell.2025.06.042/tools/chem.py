"""Private SPIDR preview of the separation of cDNA and antibody-tag precursors."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from chemdraw import (MolecularState, Scene, Segment, Workflow, workflow_from_protocol_graph,
                      workflow_panel)
from page import head
from pcr import PCRGeometry
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, StepKind, Terminal
from protocol_model import molecule, role

PAGE_FILE = "spidr.html"
SOURCE = "Wolin et al., doi:10.1016/j.cell.2025.06.042, STAR Methods: Library preparation"
RPM_READ_MOTIF = "ATCAGCACTTA"


def cdna_interval():
    """Conditional duplex containing the RNA-library motif identified in read processing."""
    scene = Scene.duplex(
        [Segment('Unassigned cDNA flank', 'N' * 8, placeholder=True),
         Segment('Reported RPM motif', RPM_READ_MOTIF, inferred=True),
         Segment('Unassigned cDNA flank on the other side', 'N' * 8, placeholder=True)],
        label='INFERRED — retained RPM-bearing cDNA interval',
    )
    scene.note('top', 'The Methods identify the RPM motif in trimmed RNA-library reads. Native '
                      'adapter junctions, motif orientation on the full library and position remain open.')
    return scene


def protocol_graph():
    graph = ProtocolGraph("SPIDR", authority=SOURCE, representation="published_instance")
    mixed = Scene()
    mixed.strand('cdna', [role('barcoded cellular cDNA')], label='Barcoded cDNA population')
    mixed.strand('tags', [role('biotinylated antibody tags')], label='Independent DNA tag population')
    eluate = graph.input(
        "mixed_eluate", "Eluate from a barcoded bead aliquot", MaterialKind.MOLECULAR,
        state=mixed, primary=True,
    )
    beads = graph.input("tag_capture_beads", "MyOne Streptavidin C1 Dynabeads", MaterialKind.SELECTION)
    tags = graph.product("bound_tags", "Magnet-retained antibody tags", MaterialKind.MOLECULAR,
                         state=molecule("On-bead tag preparation", (role("biotinylated antibody tags"),)))
    supernatant = graph.product("cdna_supernatant", "Transferred cDNA-containing supernatant", MaterialKind.MOLECULAR,
                                state=molecule("Transferred liquid", (role("cDNA including empty-insert products"),)))
    graph.react("capture_tags", "Capture biotinylated tags and transfer the cDNA-containing liquid",
                StepKind.AFFINITY_CAPTURE,
                ((eluate, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (supernatant, tags))
    tag_forward = graph.input('tag_forward', 'On-bead antibody-tag PCR forward primer',
                              MaterialKind.OLIGO, source=SOURCE)
    tag_reverse = graph.input('tag_reverse', 'On-bead antibody-tag PCR reverse primer',
                              MaterialKind.OLIGO, source=SOURCE)
    tag_q5 = graph.input('tag_q5', 'Q5 Hot-Start Master Mix for antibody-tag PCR',
                         MaterialKind.MOLECULAR, source=SOURCE)
    tag_polymerase = graph.product('tag_polymerase', 'Polymerase in the tag PCR mix',
                                   MaterialKind.CATALYST)
    tag_mix = graph.product('tag_mix', 'Other co-present tag PCR mix components',
                            MaterialKind.MOLECULAR)
    graph.react('tag_pcr_inventory', 'Identify the contributions from the same PCR mix',
                StepKind.GENERIC, ((tag_q5, InputRole.TEMPLATE),), (tag_polymerase, tag_mix),
                changes_molecule=False, source=SOURCE)
    tag_view = Scene.duplex(
        [Segment('Source antibody-tag library interval', 'X' * 24, placeholder=True)],
        label='Representative antibody-tag amplicon duplex',
    )
    tag_amplicons = graph.product('tag_amplicons', 'Indexed antibody-tag PCR material',
                                  MaterialKind.MOLECULAR, state=tag_view)
    graph.react('index_tags', 'Amplify the first magnet-retained antibody tags on the beads',
                StepKind.PCR,
                ((tags, InputRole.TEMPLATE), (tag_forward, InputRole.STRUCTURAL),
                 (tag_reverse, InputRole.STRUCTURAL), (tag_polymerase, InputRole.CATALYST),
                 (tag_mix, InputRole.STRUCTURAL)), (tag_amplicons,),
                geometry=PCRGeometry.unavailable(
                    tags.state, reason='The source defines a separate on-bead PCR with indexed '
                                       'adapters. Exact primer orders and native contacts remain open.'),
                source=SOURCE)
    tag_beads = graph.input('tag_spri', 'Source SPRI cleanup for the tag PCR product',
                            MaterialKind.SELECTION, source=SOURCE)
    tag_clean = graph.product('tag_clean', 'SPRI-cleaned antibody-tag amplicons',
                              MaterialKind.MOLECULAR, state=tag_view)
    tag_spri_rejects = graph.product('tag_spri_rejects', 'Separated tag cleanup material',
                                     MaterialKind.WASTE)
    graph.react('clean_tags', 'Clean the tag PCR products by SPRI', StepKind.CLEANUP,
                ((tag_amplicons, InputRole.TEMPLATE), (tag_beads, InputRole.SELECTION)),
                (tag_clean, tag_spri_rejects), source=SOURCE)
    graph.discard(tag_spri_rejects, 'Outside the SPRI-retained tag preparation.')
    tag_gel = graph.input('tag_gel', '2% agarose selection around 300 nt and Zymoclean recovery',
                          MaterialKind.SELECTION, source=SOURCE)
    tag_selected = graph.product('selected_tag_library', 'Recovered antibody-tag DNA preparation',
                                 MaterialKind.MOLECULAR, state=tag_view)
    tag_off_band = graph.product('tag_off_band', 'Excluded gel and recovery fractions',
                                 MaterialKind.WASTE)
    graph.react('recover_tag_library', 'Select and recover the reported tag-library band',
                StepKind.CLEANUP,
                ((tag_clean, InputRole.TEMPLATE), (tag_gel, InputRole.SELECTION)),
                (tag_selected, tag_off_band), source=SOURCE)
    graph.discard(tag_off_band, 'Outside the recovered antibody-tag library.')
    graph.declare_reviewed_scope((
        tag_forward.id, tag_reverse.id, tag_q5.id, 'tag_pcr_inventory', 'index_tags',
        tag_beads.id, 'clean_tags', tag_gel.id, 'recover_tag_library',
    ), SOURCE)

    probe = graph.input("anti_rpm", "Biotinylated antisense probe against the RT primer–splint junction",
                        MaterialKind.OLIGO)
    depletion_beads = graph.input("depletion_beads", "MyOne Streptavidin C1 Dynabeads", MaterialKind.SELECTION)
    retained = graph.product("depleted_cdna", "Second supernatant containing remaining cDNA", MaterialKind.MOLECULAR,
                             state=cdna_interval(), inferred=True)
    removed = graph.product("bound_depletion_fraction", "Separated bead-bound probe complexes", MaterialKind.WASTE)
    graph.react("deplete_empty", "Deplete junction-binding products and retain the second supernatant",
                StepKind.AFFINITY_CAPTURE,
                ((supernatant, InputRole.TEMPLATE), (probe, InputRole.STRUCTURAL),
                 (depletion_beads, InputRole.SELECTION)), (retained, removed))
    graph.discard(removed, "Bead fraction leaves the retained cDNA route; exact partition is unquantified.")

    silane = graph.input("silane", "Invitrogen Silane beads, 37002D",
                         MaterialKind.SELECTION, source=SOURCE)
    purified = graph.product("cdna_pcr_input", "Silane-cleaned cDNA for indexing PCR", MaterialKind.MOLECULAR,
                             state=retained.state)
    separated = graph.product("silane_cleanup_remainder", "Separated cleanup fraction", MaterialKind.WASTE)
    graph.react("clean_cdna", "Clean the recovered cDNA on Silane beads", StepKind.CLEANUP,
                ((retained, InputRole.TEMPLATE), (silane, InputRole.SELECTION)), (purified, separated),
                source=SOURCE)
    graph.discard(separated, "Outside the recovered cDNA preparation.")
    forward = graph.input("cdna_forward", "cDNA library indexing primer, forward arm",
                          MaterialKind.OLIGO)
    reverse = graph.input("cdna_reverse", "cDNA library indexing primer, reverse arm",
                          MaterialKind.OLIGO)
    q5 = graph.input("cdna_q5", "2× Q5 Hot-Start Master Mix (NEB M0494)",
                     MaterialKind.MOLECULAR, source=SOURCE)
    polymerase = graph.product("cdna_q5_polymerase", "Polymerase in the Q5 Master Mix",
                               MaterialKind.CATALYST)
    components = graph.product("cdna_q5_components", "Other co-present Q5 Master Mix components",
                               MaterialKind.MOLECULAR)
    graph.react("cdna_q5_inventory", "Identify components of the same Q5 Master Mix",
                StepKind.GENERIC, ((q5, InputRole.TEMPLATE),), (polymerase, components),
                changes_molecule=False, source=SOURCE)
    graph.declare_reviewed_scope(("cdna_q5_inventory",), SOURCE)
    amplified = graph.product("indexed_cdna", "PCR copies with indexed Illumina adapter arms",
                              MaterialKind.MOLECULAR, state=purified.state, inferred=True)
    graph.react("index_cdna", "Amplify the cleaned cDNA with indexed library primers",
                StepKind.PCR,
                ((purified, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (components, InputRole.STRUCTURAL)),
                (amplified,),
                geometry=PCRGeometry.unavailable(
                    purified.state, reason="Exact primer orders and contacts on the cDNA are unresolved."))

    cleanup = graph.input("ampure", "AMPure XP SPRI cleanup", MaterialKind.SELECTION)
    cleaned = graph.product("cleaned_indexed_cdna", "SPRI-cleaned cDNA amplicons",
                            MaterialKind.MOLECULAR, state=amplified.state)
    cleanup_waste = graph.product("ampure_waste", "SPRI-separated material", MaterialKind.WASTE)
    graph.react("clean_amplified_cdna", "Clean the indexed cDNA amplicons",
                StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (cleanup, InputRole.SELECTION)),
                (cleaned, cleanup_waste))
    graph.discard(cleanup_waste, "Outside the retained SPRI fraction.")

    gel = graph.input("cdna_gel", "2% agarose gel and Zymoclean recovery", MaterialKind.SELECTION)
    recovered = graph.product("recovered_cdna", "Recovered 300–1000 nt cDNA library fraction",
                              MaterialKind.LIBRARY, state=cleaned.state)
    gel_waste = graph.product("cdna_gel_waste", "Gel material outside the recovered cDNA fraction",
                              MaterialKind.WASTE)
    graph.react("recover_cdna", "Recover the 300–1000 nt cDNA gel fraction",
                StepKind.CLEANUP,
                ((cleaned, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
                (recovered, gel_waste))
    graph.discard(gel_waste, "Outside the recovered cDNA size fraction.")
    run_source = "Wolin et al., STAR Methods, Sequencing, JATS line 343 (K562/HEK293T)"
    instrument = graph.input(
        "illumina_instrument", "NovaSeq 6000 S4, NextSeq 550 or NextSeq 2000",
        MaterialKind.CONDITION, source=run_source,
    )
    submitted = graph.product("submitted_cdna", "Recovered cDNA library at Illumina acquisition",
                              MaterialKind.LIBRARY, state=recovered.state)
    graph.react("submit_cdna", "Submit the recovered cDNA fraction for paired-end acquisition",
                StepKind.GENERIC, ((recovered, InputRole.TEMPLATE),
                                   (instrument, InputRole.CONDITION)), (submitted,),
                changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope((instrument.id, "submit_cdna", submitted.id), run_source)
    submitted_tags = graph.product('submitted_tags', 'Recovered antibody-tag library at acquisition',
                                   MaterialKind.LIBRARY, state=tag_selected.state)
    graph.react('submit_tags', 'Submit the recovered antibody-tag library independently',
                StepKind.GENERIC, ((tag_selected, InputRole.TEMPLATE),
                                   (instrument, InputRole.CONDITION)), (submitted_tags,),
                changes_molecule=False, source=run_source)
    graph.declare_reviewed_scope(('submit_tags', submitted_tags.id), run_source)
    graph.sequence(submitted_tags, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 100, 'Read 2': 200}, read_length_basis='minimum',
        limitation='Study-wide reported paired-end minima. Per-library cycles, index '
                   'acquisition and occupied sites remain open.',
    ))
    processing = "Trim adapter and RPM sequence, then keep the RNA read pair for joint alignment."
    graph.sequence(submitted, SequencingPlan(
        acquired_roles=("Read 1", "Read 2"),
        read_lengths={"Read 1": 100, "Read 2": 200},
        read_length_basis="minimum",
        read_uses={"Read 1": processing, "Read 2": processing},
        limitation="Aliquot-specific instrument, index acquisition and exact primer geometry remain open.",
    ))
    graph.declare_reviewed_scope(
        ("mixed_eluate", "tag_capture_beads", "capture_tags", "anti_rpm", "depletion_beads",
         "deplete_empty", "silane", "clean_cdna", "cdna_forward", "cdna_reverse", "cdna_q5",
         "index_cdna", "ampure", "clean_amplified_cdna", "cdna_gel", "recover_cdna"),
        SOURCE,
    )
    graph.add_source_item(SourceItem("local_oligos", "Study-specific oligo and indexed PCR layouts",
                                     "SPIDR defining final publication, STAR Methods and associated supplemental tables"))
    graph.add_source_item(SourceItem("splint", "Delegated 3′ cDNA splint ligation",
                                     "Quinodoz et al. (2021), doi:10.1016/j.cell.2021.10.014"))
    graph.add_source_item(SourceItem("silane_details", "Delegated Silane cleanup procedure",
                                     "Shishkin et al. (2015), doi:10.1038/nmeth.3313"))
    return graph


def render_page():
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    start = graph.materials['mixed_eluate']
    retained = Workflow(MolecularState('Mixed eluate from one barcoded bead aliquot', tuple(start.state.rows())),
                        track_graph=False)
    for key, title, caption in (
        ('cdna_supernatant', 'Capture the antibody tags and retain the released cDNA',
         'Antibody tags bind streptavidin through biotin. The first supernatant supplies the cDNA branch.'),
        ('depleted_cdna', 'Deplete empty-insert products',
         'The anti-RPM probe targets a junction associated with empty inserts. The second supernatant retains '
         'cDNA molecules, including the RPM-bearing class illustrated here.'),
        ('indexed_cdna', 'Amplify the cleaned cDNA with indexed library primers',
         'The selected cDNA interval persists through the Silane cleanup and indexing PCR. Full primer '
         'orders and occupied sites remain open.'),
        ('submitted_cdna', 'Recover the cDNA for sequencing',
         'The indexed material is purified and size-selected. Its library is sequenced alongside the independently prepared antibody-tag library.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=title, note=caption)
    return "\n".join([
        head("SPIDR"), '<main class="wrap"><h1>SPIDR</h1>',
        '<p><a href="01_identity.html">Research notes</a></p>',
        '<p>SPIDR pairs sequence information from captured RNA with antibody identities using bead barcodes.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', '≥100', 'One mate of the cDNA or antibody-tag library', 'include'),
            read_spec('Read 2', '≥200', 'Opposite mate of the cDNA or antibody-tag library', 'include'),
        ), 'Study-wide minimum mate lengths. The two physical libraries have separate processing and unknown native primer positions.'),
        f'<p>The RNA read pairs are identified using the RPM motif <code>{RPM_READ_MOTIF}</code>. '
        'Antibody-tag reads identify the captured protein. Split-and-pool barcodes associate both outputs with beads.</p>',
        '<p>The K562 replicate 1 archive records 100 and 200 bases per pair on NovaSeq 6000. '
        'The <a href="https://www.ncbi.nlm.nih.gov/sra?term=SRX29143441">experiment record</a> groups the runs. '
        'Their individual cDNA versus tag-library assignments remain open.</p>',
        '<h2>Separate the tags and retain cDNA for sequencing</h2>',
        workflow_panel(retained),
        '<details><summary>Full retained cDNA preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "submitted_cdna")),
        '</details>',
        '<details><summary>Independent antibody-tag library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, "submitted_tags", stop_steps={"capture_tags"})),
        '</details>',
        "</main>",
    ])


def selftest():
    from checks import Check, Source, have
    from storage import sources_root

    graph = protocol_graph()
    check = Check()
    check("The first magnetic separation yields separate cDNA and tag preparations",
          graph.steps["capture_tags"].outputs, ("cdna_supernatant", "bound_tags"))
    check("Probe depletion acts on transferred cDNA supernatant",
          graph.steps["deplete_empty"].inputs[0].material, "cdna_supernatant")
    check("Silane cleanup uses the second supernatant",
          graph.steps["clean_cdna"].inputs[0].material, "depleted_cdna")
    check("The two eluate populations have independent molecular groups",
          tuple(graph.materials["mixed_eluate"].state.strands), ("cdna", "tags"))
    check("The selected cDNA motif stays on the retained output",
          graph.materials["submitted_cdna"].state.strands["top"].segs[1].top, RPM_READ_MOTIF)
    check("The antibody-tag library does not inherit the cDNA motif",
          RPM_READ_MOTIF in graph.materials["submitted_tags"].state.strands["top"].segs[0].top, False)
    sample_dir = sources_root() / HERE.parent.name
    article = Source(sample_dir / 'source_pdf_b64df34cccb8e2e13d4c.pdf.txt',
                     'Wolin et al. author-lab in-press copy, Read processing and alignment')
    if have(check, article):
        check("The shown RPM window matches the article's trimming motif",
              f"RPM ({RPM_READ_MOTIF})" in article.path.read_text(), True)
    archive = Source(sample_dir / 'sra-SRX29143441-full.xml', 'Original K562 replicate 1 SRA XML')
    if have(check, archive):
        import xml.etree.ElementTree as ET
        record = ET.parse(archive.path)
        lengths = [tuple((read.get('average'), read.get('stdev'))
                         for read in run.findall('./Statistics/Read'))
                   for run in record.findall('.//RUN')]
        check('The matched K562 record groups 18 runs with fixed 100/200 mates',
              (len(lengths), set(lengths)), (18, {(('100', '0'), ('200', '0'))}))
    check("Private preview has no publication marker", "data-protocol-complete=" in render_page(), False)
    check.report()
