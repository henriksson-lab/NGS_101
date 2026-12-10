"""Private reference for the deposited PhoTag transcript library."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, revcomp, workflow_from_protocol_graph, workflow_panel)
from illumina import P5, P7, TRUSEQ_READ1
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry
from protocol_graph import DepositedReadLayout, InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan, SourceItem, StepKind as S
from protocol_model import role

PAGE_FILE = "photag.html"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6244176"
GUIDE = "10x CG000331 Rev E, steps 1.5, 2.2, 5 and Oligonucleotide Sequences appendix"
READ1_PARTIAL = "CTACACGACGCTCTTCCGATCT"
TSO_COPY = "TTTCTTATATGGG"
RT_HANDLE = "AAGCAGTGGTATCAACGCAGAGTAC"
READ2_ARM = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
TRANSCRIPT_MASK = {'Read 1': 26, 'Index 1 (i7)': 10, 'Index 2 (i5)': 10, 'Read 2': 90}
TRANSCRIPT_ARCHIVE = DepositedReadLayout(
    'SRR19660914', tuple(zip(('Stored field 1', 'Stored field 2', 'Stored field 3', 'Stored field 4'),
                            (10, 10, 26, 90))), 'https://www.ncbi.nlm.nih.gov/sra/SRR19660914')


def identifier_regions():
    return (
        Segment("Cell barcode", "N" * 16, placeholder=True,
                feature=feature("photag.cell_barcode", "cell_barcode", "unknown")),
        Segment("UMI", "N" * 10, placeholder=True,
                feature=feature("photag.umi", "umi", "random")),
    )


def protocol_graph():
    graph = ProtocolGraph("PhoTag — deposited transcript library reference",
                          authority=GEO + "; " + GUIDE)
    cells = graph.input("sample", "Prepared donor 1 isotype cell sample", K.BIOLOGICAL, primary=True)
    gel_bead = graph.input("gel_beads", "Barcoded 5′ v2 gel beads", K.OLIGO)
    partition = graph.product("gems", "Cell and gel bead partitions", K.MOLECULAR)
    other = graph.product("other_gems", "Other partitions, material outcome unassigned", K.MOLECULAR)
    graph.react("partition", "Partition the prepared cell sample with the barcoded gel beads",
                S.PARTITION, ((cells, R.TEMPLATE), (gel_bead, R.STRUCTURAL)), (partition, other))
    from protocol_graph import Disposition, Terminal
    graph.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED, "Other partition fates remain open."))
    poly_dt = graph.input("rt_primer", "Guide-reference poly(dT) RT primer", K.OLIGO,
                          state=Construct([Segment("RT handle", RT_HANDLE),
                                           Segment("Poly(dT)", "T" * 30),
                                           Segment("VN anchor", "VN", placeholder=True)]), inferred=True)
    enzyme = graph.input("rt_enzyme", "5′ v2 RT mix", K.CATALYST)
    amplified_segments = (
        Segment("Partial Read 1 handle", READ1_PARTIAL),
        *identifier_regions(),
        Segment("Template-switch-derived arm", TSO_COPY),
        role("Selected transcript-derived interval"),
        Segment("Opposite RT-primer handle", revcomp(RT_HANDLE)),
    )
    first = Scene()
    first.strand("cDNA", [
        *poly_dt.state.segments, *complement_segments(amplified_segments[:-1]),
    ],
                 label="Guide-reference first-strand cDNA, reverse orientation")
    cdna = graph.product("first_cdna", "Template-switched cDNA preparation", K.MOLECULAR,
                         state=first, inferred=True)
    graph.react("rt", "INFERRED — reverse transcribe and template-switch onto the gel-bead oligo",
                S.REVERSE_TRANSCRIPTION, ((partition, R.TEMPLATE), (gel_bead, R.STRUCTURAL),
                                          (poly_dt, R.STRUCTURAL), (enzyme, R.CATALYST)), (cdna,))
    silane = graph.input("silane", "Silane magnetic cleanup", K.SELECTION)
    eluate = graph.product("cdna_eluate", "Recovered DNA for cDNA amplification", K.MOLECULAR,
                           state=first, inferred=True)
    waste = graph.product("silane_waste", "Removed emulsion and cleanup fractions", K.WASTE)
    graph.react("recover_cdna", "Break the emulsion and recover cDNA with Silane",
                S.CLEANUP, ((cdna, R.TEMPLATE), (silane, R.SELECTION)), (eluate, waste))
    graph.discard(waste, "Source physical separation, with unresolved composition.")
    primer_specs = (("forward", READ1_PARTIAL), ("reverse", RT_HANDLE[:21]))
    primer_stock = graph.input("cdna_primer_stock", "Guide cDNA Primers stock (PN 2000089)",
                               K.MOLECULAR, source=GUIDE, inferred=True)
    primers = tuple(graph.product("cdna_" + key, "Guide cDNA " + key + " primer", K.OLIGO,
                                  state=Construct([Segment(key, seq)]), inferred=True)
                    for key, seq in primer_specs)
    graph.react("cdna_primer_inventory", "INFERRED — identify primer roles in the guide stock",
                S.GENERIC, ((primer_stock, R.TEMPLATE),), primers,
                changes_molecule=False, source=GUIDE)
    mix = graph.input("cdna_mix", "Guide Amp Mix stock", K.MOLECULAR, source=GUIDE, inferred=True)
    polymerase = graph.product("cdna_mix_polymerase", "Polymerase from guide Amp Mix", K.CATALYST)
    components = graph.product("cdna_mix_components", "Other constituents of guide Amp Mix", K.MOLECULAR)
    graph.react("cdna_mix_inventory", "INFERRED — identify co-present guide Amp Mix contributions",
                S.GENERIC, ((mix, R.TEMPLATE),), (polymerase, components),
                changes_molecule=False, source=GUIDE)
    amplified_insert = Segment("Selected transcript-derived interval", "X" * 24,
                               placeholder=True, inferred=True)
    amplified_view = Scene()
    amplified_view.strand("cDNA daughter", (*amplified_segments[:-2], amplified_insert,
                                           amplified_segments[-1]),
                          label="Guide-reference amplified cDNA")
    opposite, = complement_segments((amplified_insert,))
    amplified_view.anneal("cDNA complement", (opposite,), to="cDNA daughter",
                          pair=(opposite.name, amplified_insert.name))
    amplified = graph.product("amplified_cdna", "Amplified cDNA reference", K.MOLECULAR,
                              state=amplified_view, inferred=True)
    graph.react("amplify", "Amplify full-length cDNA", S.PCR,
                ((eluate, R.TEMPLATE), (polymerase, R.CATALYST), (components, R.STRUCTURAL),
                 *((primer, R.STRUCTURAL) for primer in primers)), (amplified,),
                geometry=PCRGeometry.unavailable(eluate.state, reason="Actual native primer occupancy remains open."),
                source=GUIDE + ", step 2.2")
    cleanup_source = "10x CG000331 Rev E, §2.3, guide reference only"
    beads = graph.input("cdna_cleanup_beads", "SPRIselect cleanup beads in the guide",
                        K.SELECTION, source=cleanup_source, inferred=True)
    recovered = graph.product("amplified_cdna_eluate", "Recovered amplified cDNA reference",
                              K.MOLECULAR, state=amplified.state, inferred=True)
    excluded = graph.product("cdna_cleanup_excluded", "Fractions excluded during guide cleanup",
                             K.WASTE, inferred=True)
    graph.react("cdna_cleanup", "INFERRED — recover amplified cDNA before GEX construction",
                S.CLEANUP, ((amplified, R.TEMPLATE), (beads, R.SELECTION)),
                (recovered, excluded), source=cleanup_source)
    graph.discard(excluded, "Excluded by the guide's physical cleanup")
    end_mix = graph.input("gex_reagents", "Rev E fragmentation, end repair and A-tailing mix",
                          K.CATALYST)
    fragment = Segment("Representative cDNA fragment interior", "X" * 24, placeholder=True,
                       inferred=True)
    retained_prefix = tuple(recovered.state.strands['cDNA daughter'].segs[:4])
    conditional_core = (*retained_prefix, fragment)
    tail_view = dA_tailed_scene(EndPreparedDuplex(conditional_core, five_prime_phosphates=(None, None),
                                                  overhang_inferred=True))
    tail_view.note('top', 'The selected cDNA fragment retains the existing cell barcode and UMI. '
                          'The actual fragmentation and native endpoints remain open.')
    processed = graph.product("gex_processed", "Fragmented and end-prepared cDNA reference",
                              K.MOLECULAR, state=tail_view, inferred=True)
    graph.react("gex_end_prep", "INFERRED — fragment and prepare cDNA ends in one reaction",
                S.END_REPAIR, ((recovered, R.TEMPLATE), (end_mix, R.CATALYST)),
                (processed,), source=GUIDE + ", step 5.1")

    def cleanup(key, label, material, source):
        selection = graph.input(key + "_beads", "Guide SPRIselect beads", K.SELECTION)
        kept = graph.product(key + "_kept", "Guide retained DNA fraction", K.MOLECULAR,
                             state=material.state, inferred=True)
        excluded = graph.product(key + "_excluded", "Guide nonretained fractions", K.WASTE,
                                 inferred=True)
        graph.react(key, label, S.CLEANUP,
                    ((material, R.TEMPLATE), (selection, R.SELECTION)), (kept, excluded),
                    source=source)
        graph.discard(excluded, "Excluded by the guide's physical cleanup")
        return kept

    selected = cleanup("gex_size", "INFERRED — select end-prepared fragments by size",
                       processed, GUIDE + ", step 5.2")
    ligation_source = GUIDE + ", step 5.3"
    adapter_view = Scene()
    adapter_view.strand("GEX adapter stock", [role("Ordered adapter strands unassigned")])
    adapter = graph.input("gex_adapter", "Guide Adaptor Oligos PN-2000094",
                          K.ADAPTER, state=adapter_view, source=ligation_source)
    ligase = graph.input("gex_ligase", "Guide DNA Ligase PN-220110/220131",
                         K.CATALYST, source=ligation_source)
    ligation_buffer = graph.input("gex_ligation_buffer", "Guide Ligation Buffer PN-2000092",
                                  K.CONDITION, source=ligation_source)
    ligated_view = Scene.duplex(conditional_core, label="INFERRED — adapter-ligated transcript DNA core")
    ligated_view.note("top", "The guide identifies the adapter stock. Occupied junctions remain open.")
    ligated = graph.product("gex_adapted", "Guide reference for adapter-ligated transcript DNA",
                            K.MOLECULAR, state=ligated_view, inferred=True)
    graph.react("gex_finish", "INFERRED — ligate the GEX adapters", S.LIGATION,
                ((selected, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST),
                 (ligation_buffer, R.CONDITION)), (ligated,), source=ligation_source,
                geometry=AdapterLigationGeometry.unavailable(
                    "The guide-derived dA-tailed prep enters ligation. Study-specific adapter "
                    "ends and occupied junctions remain open.", selected.state, adapter.state))
    adapted = cleanup("gex_post_ligation", "INFERRED — clean up the adapter ligation",
                      ligated, GUIDE + ", step 5.4")
    graph.declare_reviewed_scope((
        primer_stock.id, "cdna_primer_inventory", mix.id, "cdna_mix_inventory", "amplify",
        beads.id, "cdna_cleanup", end_mix.id, "gex_end_prep", "gex_size_beads", "gex_size",
        adapter.id, ligase.id, ligation_buffer.id, "gex_finish", "gex_post_ligation_beads",
        "gex_post_ligation",
    ), GUIDE + "; guide reference only, PhoTag study revision unverified")
    index_primers = []
    for arm, outer, footprint in (
        ("i5", P5, "ACACTCTTTCCCTACACGACGCTC"),
        ("i7", P7, "GTGACTGGAGTTCAGACGTGT"),
    ):
        index_primers.append(graph.input(
            arm + "_primer", "Rev E dual-index " + arm + " primer reference", K.OLIGO,
            state=Construct([Segment("Outer arm", outer),
                             Segment("Sample index", "N" * 10, placeholder=True,
                                     feature=feature("photag." + arm, "sample_index", "unknown")),
                             Segment("Partial sequencing handle", footprint)]), inferred=True))
    index_mix = graph.input("index_mix", "Guide sample index PCR mix", K.CATALYST)
    library = graph.product("library", "Indexed transcript library reference", K.LIBRARY,
                            state=Construct([
                                Segment("P5", P5),
                                Segment("i5", "N" * 10, placeholder=True,
                                        feature=feature("photag.i5", "sample_index", "unknown")),
                                Segment("Read 1 site", TRUSEQ_READ1), *retained_prefix[1:],
                                fragment,
                                Segment("Read 2-side adapter", READ2_ARM),
                                Segment("i7", "N" * 10, placeholder=True,
                                        feature=feature("photag.i7", "sample_index", "unknown")),
                                Segment("Opposite outer arm", "ATCTCGTATGCCGTCTTCTGCTTG"),
                            ]), inferred=True)
    graph.react("index_pcr", "INFERRED — index the adapted transcript library", S.PCR,
                ((adapted, R.TEMPLATE), (index_mix, R.CATALYST),
                 *((primer, R.STRUCTURAL) for primer in index_primers)), (library,),
                geometry=PCRGeometry.unavailable(
                    adapted.state, reason="The Rev E primer orders describe the kit reference. "
                    "The actual PhoTag precursor and index members remain unassigned."))
    graph.sequence(library, SequencingPlan(
        acquired_roles=("Read 1", "Index 1", "Index 2", "Read 2"),
        deposited_reads=(TRANSCRIPT_ARCHIVE,),
        limitation="GSM6244176 names NovaSeq 6000 and gives the RNA processing mask "
                   "26/10/10/90. Exact instrument settings and index members remain open."))
    graph.add_source_item(SourceItem(
        "defining_methods", "Original PhoTag library Methods and protein preparation",
        "Exact historical guide revision, protein oligos, study exceptions and the complete "
        "physical library route remain unverified."))
    return graph


def render_page():
    from page import head
    from protocol_views import deposited_read_layouts
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    title = "PhoTag transcript library"
    start = graph.materials['first_cdna']
    retained = Workflow(MolecularState('Template-switched 5′ v2 cDNA', tuple(start.state.rows())),
                        track_graph=False)
    for key, action, caption in (
        ('amplified_cdna', 'Amplify the recovered barcoded cDNA',
         'The guide reference keeps the 16-base cell barcode and 10-base UMI together on the cDNA.'),
        ('gex_processed', 'Prepare the ends of the selected transcript fragment',
         'This inferred fragment keeps its original barcode and UMI after fragmentation and end preparation.'),
        ('gex_adapted', 'Ligate the gene-expression adapters',
         'The selected DNA core retains both identifiers. Exact adapter orders and occupied contacts remain open.'),
        ('library', 'Add the two library indexes',
         'The guide reference places separate i7 and i5 sample indexes on the selected transcript product. '
         'The actual historical index members remain unassigned.'),
    ):
        state = graph.materials[key].state
        if isinstance(state, Construct):
            state = Scene.duplex(list(state), label='Conditional 5′ gene-expression library')
        retained.react(action, state.rows(), name=action, note=caption)
    return "\n".join((
        head(title), '<main class="wrap"><h1>' + title + '</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<p>The donor 1 isotype transcript library ties RNA-derived sequence to single cells. '
        'This preparation starts with the 5′ v2 guide-reference cDNA.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', TRANSCRIPT_MASK['Read 1'], '16-base cell barcode and 10-base molecular UMI', 'extract'),
            read_spec('Read 2', TRANSCRIPT_MASK['Read 2'], 'Transcript-derived gene-expression sequence', 'include'),
            read_spec('Index 1 (i7)', TRANSCRIPT_MASK['Index 1 (i7)'], 'Sample index', 'demultiplex'),
            read_spec('Index 2 (i5)', TRANSCRIPT_MASK['Index 2 (i5)'], 'Second sample index', 'demultiplex'),
        ), 'Reported processing mask for transcript sample GSM6244176. Instrument cycles and study-specific index orders remain open.'),
        '<p>The matched protein library has its own antibody-oligo readout and a reported '
        '25-base Read 2 processing field. Its preparation remains separate from the transcript cDNA shown here.</p>',
        '<h2>From the barcoded cDNA to the transcript library</h2>',
        workflow_panel(retained),
        '<details><summary>Full retained 5′ v2 transcript-library reference</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "library")), '</details>',
        '<details><summary>Matched donor 1 archive layouts</summary>',
        deposited_read_layouts(graph.sequencing['library']),
        '<p>The transcript runs SRR19660914 and SRR19660915 store the same four fixed fields. '
        'The matched protein runs SRR19660884 and SRR19660885 store fields of 10, 10, 26 and 25 bases. '
        'Both experiments name NovaSeq 6000. The archive orders these fields without assigning their '
        'roles. The read and index labels in the open table come from the GEO processing record.</p>',
        '</details>', '</main>',
    ))


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Recovered first-strand DNA enters cDNA amplification",
          graph.steps["amplify"].inputs[0].material, "cdna_eluate")
    features = [(part.feature.role, len(part)) for part in graph.materials["library"].state.segments
                if part.feature]
    check("Selected transcript library retains the cell barcode and UMI",
          features, [("sample_index", 10), ("cell_barcode", 16), ("umi", 10), ("sample_index", 10)])
    selected_features = [part.feature.id for part in graph.materials['gex_adapted'].state.strands['top'].segs
                         if part.feature]
    check('The selected adapter-ligated cDNA keeps both capture identifiers',
          selected_features, ['photag.cell_barcode', 'photag.umi'])
    check("Transcript model remains private", graph.publishable, False)
    check.report()
