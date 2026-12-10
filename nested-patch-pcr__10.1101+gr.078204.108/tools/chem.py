"""Private workflow for the final Nested Patch PCR and library pooling."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import (
    Construct, MolecularState, Scene, Segment, Workflow, complement_segments, feature,
    panel, revcomp, workflow_from_protocol_graph, workflow_panel,
)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PrimerExtension
from protocol_graph import (
    Disposition, InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan,
    SourceItem, StepKind as S, Terminal,
)

PAGE_FILE = "nested-patch-pcr.html"
SOURCE = "Varley and Mitra, Genome Research 18:1844–1850, Figures 1–2 and Methods"
PATENT = "Inventors’ published US20120289414A1, matching Example 2 and Table C, SEQ IDs 377–382"
UNIVERSAL_ONE = 'ACACTCTTTCCCTACACGACGCTCTTCCGATC'
UNIVERSAL_TWO = 'TCGTATGCCGTCTTCTGCTTG'


def tailed_primer(sample, side):
    tail, tumor_barcode, arm = {
        "A": ("GCCTCCCTCGCGCCATCAG", "GTCACA", UNIVERSAL_ONE[-21:]),
        "B": ("GCCTTGCCAGCCCGCTCAG", "CAGTCA", revcomp(UNIVERSAL_TWO)),
    }[side]
    index = feature(f"nested_patch.{sample}.{side.lower()}", "sample_index", "unknown",
                    note="Six bases identify the sample from this end.")
    known_barcode = sample == "tumor"
    return Construct((
        Segment("454 sequencing tail", tail, inferred=True),
        Segment("Sample index", tumor_barcode if known_barcode else "NNNNNN",
                placeholder=not known_barcode, inferred=known_barcode, feature=index),
        Segment("Universal priming arm", arm, inferred=True),
    ), name=f"{sample.title()} 454 {side} primer")


def primer_scene(primer):
    scene = Scene()
    scene.strand("Primer", primer.segments, label=primer.name)
    return scene


def founder_copies(selected, forward, reverse):
    strand = selected.strands["Selected strand"]
    statement = "INFERRED — the patent handle order is applied to the selected human target."
    founder = PrimerExtension(Construct(strand.segs, name="Handle-linked selected strand"),
                              reverse, len(reverse.segments[-1]), statement,
                              template_mod3=strand.mod3)
    reciprocal = PrimerExtension(founder.product("Initial 454 B-tailed strand"),
                                 forward, len(forward.segments[-1]), statement)
    return founder, reciprocal


def cleanup(graph, template, key):
    column = graph.input(key + "_column", "QIAquick spin column", K.CONDITION)
    elution = graph.product(key + "_eluate", "Recovered DNA in column eluate", K.MOLECULAR, state=template.state)
    excluded = graph.product(key + "_excluded", "Excluded column fractions", K.WASTE)
    graph.react(key, "Purify DNA on a QIAquick spin column", S.CLEANUP,
                ((template, R.TEMPLATE), (column, R.CONDITION)), (elution, excluded))
    graph.discard(excluded, "Excluded during column purification.")
    return elution



def patch_ligation_geometry():
    """Figure 1C polarity and pairing, with symbolic local windows."""
    left = Segment("Target 5′ end window", "XXXXXX", placeholder=True)
    right = Segment("Target 3′ end window", "XXXXXX", placeholder=True)
    universal_1 = Segment("Universal 1 local arm", "XXXXXX", placeholder=True)
    universal_2 = Segment("Universal 2 local arm", "XXXXXX", placeholder=True)
    scene = Scene()
    scene.strand("selected target", (left, Segment("Internal target", "[target DNA]", placeholder=True), right),
                 label="INFERRED — target with splint-aligned universal ends", mod5="P", mod3="OH")
    for name, end, universal, upstream in (
            ("left patch", left, universal_1, True),
            ("right patch", right, universal_2, False)):
        target_contact = Segment(name + " target contact", "xxxxxx", placeholder=True)
        universal_contact = Segment(name + " universal contact", "xxxxxx", placeholder=True)
        contacts = (target_contact, universal_contact) if upstream else (universal_contact, target_contact)
        scene.anneal(name, contacts, to="selected target",
                     pair=(target_contact.name, end.name), unpaired=(universal_contact.name,))
        scene.anneal(universal.name, (universal,), to=name,
                     pair=(universal.name, universal_contact.name),
                     mod5="" if upstream else "P", mod3="OH" if upstream else "C3 spacer")
        scene.ligation_end(universal.name, universal.name, kind="splinted",
                           polarity="3-prime" if upstream else "5-prime",
                           text="Universal 1 3′ OH" if upstream else "Universal 2 5′ phosphate")
    scene.ligation_end("selected target", left.name, kind="splinted",
                       polarity="5-prime", owner="substrate", text="Target 5′ phosphate")
    scene.ligation_end("selected target", right.name, kind="splinted",
                       polarity="3-prime", owner="substrate", text="Target 3′ hydroxyl")
    return AdapterLigationGeometry.known(
        "splinted", scene, statement="Figure 1C places one patch across each junction. "
                                    "The two universal handles link to opposite ends of one selected "
                                    "strand. The local bases, annealed lengths and target register "
                                    "remain unassigned.")

def select_nested_targets(graph, sample):
    genomic = graph.input(sample + '_genomic_dna', f'{sample.title()} human genomic DNA',
                          K.MOLECULAR, primary=True)
    forward = graph.input(sample + '_locus_forward', 'Forward locus-specific dU primer pool', K.OLIGO)
    reverse = graph.input(sample + '_locus_reverse', 'Reverse locus-specific dU primer pool', K.OLIGO)
    polymerase = graph.input(sample + '_initial_polymerase', 'Source AmpliTaq Stoffel Fragment', K.CATALYST)
    dntps = graph.input(sample + '_initial_dntps', 'Source dNTP substrate stock', K.MOLECULAR)
    buffer = graph.input(sample + '_initial_buffer', 'Source magnesium and PCR buffer', K.CONDITION)
    input_view = Scene.duplex([Segment('Selected human genomic target', 'XXXX', placeholder=True)])
    amplicons = graph.product(sample + '_initial_amplicons',
                              f'{sample.title()} multiplex PCR stocks with dU-bearing primer ends',
                              K.MOLECULAR)
    graph.react(sample + '_initial_pcr', 'Amplify human genomic targets with dU-bearing locus primers',
                S.PCR, ((genomic, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                        (polymerase, R.CATALYST), (dntps, R.STRUCTURAL), (buffer, R.CONDITION)),
                (amplicons,), source=SOURCE,
                geometry=PCRGeometry.unavailable(input_view, reason='The defining Methods identify the '
                    'locus-primer pools. Their exact target-specific orders remain open.'))
    udg = graph.input(sample + '_udg', 'Heat-labile UDG', K.CATALYST)
    endoviii = graph.input(sample + '_endoviii', 'Endonuclease VIII', K.CATALYST)
    exoi = graph.input(sample + '_exoi', 'Exonuclease I for primer removal', K.CATALYST)
    target = Scene()
    insert = Segment('Selected exon interval', 'XXXXXXXX', placeholder=True)
    target.strand('Selected strand', (insert,), mod5='P', mod3='OH',
                  label='Selected primer-cleaved strand available for patch ligation')
    cleaved = graph.product(sample + '_removed_primers', 'Amplicons with internal ends exposed',
                            K.MOLECULAR, state=target)
    graph.react(sample + '_remove_primers', 'Cleave dU-bearing primer ends and process loose primers',
                S.DIGESTION, ((amplicons, R.TEMPLATE), (udg, R.CATALYST),
                              (endoviii, R.CATALYST), (exoi, R.CATALYST)), (cleaved,))
    apyrase = graph.input(sample + '_apyrase', 'Apyrase', K.CATALYST)
    conditioned = graph.product(sample + '_nt_treated', 'Apyrase-treated amplicon preparation',
                                K.MOLECULAR, state=cleaved.state)
    graph.react(sample + '_remove_dntps', 'Hydrolyze residual free nucleotides', S.CHEMICAL_CONVERSION,
                ((cleaved, R.TEMPLATE), (apyrase, R.CATALYST)), (conditioned,))
    patches = graph.input(sample + '_patches', 'Target-specific Nested Patch splints', K.OLIGO)
    universal_1 = graph.input(sample + '_universal_1', 'Universal primer 1', K.OLIGO)
    universal_2 = graph.input(sample + '_universal_2',
                             'Universal primer 2 with 5′ phosphate and 3′ C3 spacer', K.OLIGO)
    ligase = graph.input(sample + '_ampligase', 'Ampligase', K.CATALYST)
    patched_view = Scene()
    universal_left = Segment('Universal 1 region', UNIVERSAL_ONE, inferred=True)
    universal_right = Segment('Universal 2 region', UNIVERSAL_TWO, inferred=True)
    patched_view.strand('Selected strand', (universal_left, insert, universal_right), mod3='C3 spacer')
    patched_view.note('Selected strand', 'INFERRED — patent Table C supplies the handles. '
                      'The target bases and patch contacts remain open.')
    patched_view.junction('Selected strand', universal_left.name, insert.name, 'Universal 1 ligation')
    patched_view.junction('Selected strand', insert.name, universal_right.name, 'Universal 2 ligation')
    patched = graph.product(sample + '_patched', 'Selected universal-handle product in ligation mixture',
                            K.MOLECULAR, state=patched_view, inferred=True)
    graph.react(sample + '_patch_ligation', 'INFERRED — attach universal handles using patch splints',
                S.LIGATION, ((conditioned, R.TEMPLATE), (patches, R.STRUCTURAL),
                             (universal_1, R.STRUCTURAL), (universal_2, R.STRUCTURAL),
                             (ligase, R.CATALYST)), (patched,),
                geometry=patch_ligation_geometry(), source=SOURCE + '; ' + PATENT)
    exo_mix = graph.input(sample + '_selection_exos', 'Exonuclease I and III', K.CATALYST)
    selected = graph.product(sample + '_selected', 'Exonuclease-treated patch-selection mixture',
                             K.MOLECULAR, state=patched_view)
    graph.react(sample + '_exo_selection', 'Digest susceptible templates, primers and off-products',
                S.DIGESTION, ((patched, R.TEMPLATE), (exo_mix, R.CATALYST)), (selected,))
    return selected


def sample_library(graph, sample):
    selected = select_nested_targets(graph, sample)
    purified = cleanup(graph, selected, sample + "_selection_cleanup")
    orders = tuple(tailed_primer(sample, side) for side in ("A", "B"))
    primers = tuple(
        graph.input(sample + "_" + side.lower(), f"Sample-specific 454 {side}-tailed primer",
                    K.OLIGO, state=primer_scene(order), source=SOURCE + " and " + PATENT, inferred=True)
        for side, order in zip(("A", "B"), orders, strict=True))
    _, reciprocal = founder_copies(purified.state, *orders)
    product_state = Scene.duplex(
        reciprocal.product().segments, label=f"INFERRED — selected indexed {sample} copy",
    )
    polymerase = graph.input(sample + "_polymerase", "Platinum Taq", K.CATALYST)
    dntps = graph.input(sample + "_universal_dntps", "Source dNTP substrate stock", K.MOLECULAR)
    conditions = graph.input(sample + "_universal_conditions",
                             "Reported magnesium, betaine, Tris-HCl and KCl conditions", K.CONDITION)
    amplified = graph.product(sample + "_amplified", "Sample-indexed amplicon preparation",
                              K.MOLECULAR, state=product_state, source=SOURCE + " and " + PATENT,
                              inferred=True)
    graph.react(sample + "_pcr", "Amplify with sample-specific 454-tailed universal primers",
                S.PCR, ((purified, R.TEMPLATE), (polymerase, R.CATALYST),
                        (dntps, R.STRUCTURAL), (conditions, R.CONDITION),
                        *((primer, R.STRUCTURAL) for primer in primers)), (amplified,),
                geometry=PCRGeometry.unavailable(
                    purified.state,
                    reason="The inferred handle and primer intervals support a selected founding "
                           "copy. The original Supplemental Material 1 orders and native "
                           "locus-specific occupancy remain open."))
    gel = graph.product(sample + "_gel", "PCR product aliquot checked on agarose", K.QC)
    production = graph.product(sample + "_production", "PCR stock for cleanup", K.MOLECULAR,
                               state=amplified.state)
    graph.react(sample + "_qc", "Check an aliquot of the PCR smear by agarose gel",
                S.SPLIT, ((amplified, R.TEMPLATE),), (gel, production))
    graph.mark_terminal(Terminal(gel.id, Disposition.QC, "Agarose gel check."))
    cleaned = cleanup(graph, production, sample + "_product_cleanup")
    aliquot = graph.product(sample + '_nanodrop_aliquot', 'Sample for NanoDrop quantification', K.QC)
    retained = graph.product(sample + '_pool_stock', 'Cleaned library retained for pooling',
                             K.MOLECULAR, state=cleaned.state)
    graph.react(sample + '_quant_split', 'Separate the analytical NanoDrop portion', S.SPLIT,
                ((cleaned, R.TEMPLATE),), (retained, aliquot))
    instrument = graph.input(sample + '_nanodrop', 'Source NanoDrop DNA quantification', K.CONDITION)
    measured = graph.product(sample + '_quant_result', 'Measured DNA concentration for equal-mass pooling',
                             K.CONDITION)
    graph.react(sample + '_quantify', 'Measure DNA concentration', S.GENERIC,
                ((aliquot, R.TEMPLATE), (instrument, R.CONDITION)), (measured,),
                changes_molecule=False)
    contribution = graph.product(sample + '_pool_contribution',
                                 'Selected contribution to the equal-mass pool',
                                 K.MOLECULAR, state=retained.state)
    remainder = graph.product(sample + '_pool_remainder', 'Untransferred cleaned stock',
                              K.MOLECULAR, state=retained.state)
    graph.react(sample + '_pool_allocation', 'Allocate DNA using its measured concentration',
                S.SPLIT, ((retained, R.TEMPLATE), (measured, R.CONDITION)),
                (contribution, remainder), changes_molecule=False)
    graph.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 'Untransferred stock. Amount and fate remain open.'))
    return contribution, measured


def protocol_graph():
    graph = ProtocolGraph("Nested Patch PCR final library preparation", authority=SOURCE,
                          representation="published_instance")
    normal, normal_result = sample_library(graph, "normal")
    tumor, tumor_result = sample_library(graph, "tumor")
    pool_state = Scene()
    for stock, sample in ((normal, "normal"), (tumor, "tumor")):
        top = stock.state.strands["top"].segs
        anchor = top[0].name
        pool_state.strand(sample, top, label=f"INFERRED — separate {sample} library")
        pool_state.anneal(sample + " complement", complement_segments(top), to=sample,
                          pair=(anchor + "'", anchor))
    library = graph.product("library", "Pooled barcoded products for 454 FLX",
                            K.LIBRARY, state=pool_state)
    graph.react("pool", "Quantify and pool equal DNA quantities from the two cleaned samples",
                S.POOL, ((normal, R.TEMPLATE), (tumor, R.TEMPLATE),
                         (normal_result, R.CONDITION), (tumor_result, R.CONDITION)), (library,))
    acquisition = "Published Methods, Universal PCR amplification; Figure 2"
    platform = graph.input("roche_454_flx", "Roche 454 FLX at Cogenics",
                           K.CONDITION, source=acquisition)
    submitted = graph.product("submitted_library", "Barcoded pool submitted to Cogenics",
                              K.LIBRARY, state=library.state)
    graph.react("submit_pool", "Submit the quantified and pooled library to Cogenics",
                S.GENERIC, ((library, R.TEMPLATE), (platform, R.CONDITION)),
                (submitted,), changes_molecule=False, source=acquisition)
    graph.declare_reviewed_scope((platform.id, "submit_pool", submitted.id), acquisition)
    for sample in ("normal", "tumor"):
        graph.declare_reviewed_scope(
            (sample + "_" + suffix for suffix in (
                "genomic_dna", "initial_polymerase", "initial_dntps", "initial_buffer",
                "initial_pcr", "udg", "endoviii", "exoi", "remove_primers",
                "apyrase", "remove_dntps", "patch_ligation", "universal_1", "universal_2",
                "ampligase", "selection_exos", "exo_selection",
            )), SOURCE + "; p. 1848–1849, selected preparation and reported reagent identities."
        )
        graph.declare_reviewed_scope(
            (sample + "_" + suffix for suffix in (
                "selection_cleanup", "selection_cleanup_column", "a", "b", "polymerase",
                "universal_dntps", "universal_conditions", "pcr", "qc", "product_cleanup",
                "product_cleanup_column", "quant_split", "nanodrop", "quantify", "pool_allocation",
            )), SOURCE + "; p. 1849 and Figure 2, sample-indexed amplification and recovery."
        )
    graph.declare_reviewed_scope(("pool",), acquisition)
    graph.sequence(submitted, SequencingPlan(
        limitation="Figure 2 places a sample barcode at the start of reads from either 454 end. "
                   "Exact loading and run parameters remain open."))
    graph.add_source_item(SourceItem(
        "supplement", "Original Supplemental Material 1 oligo list remains open",
        "Exact base-level end registers, universal primer contacts, barcode values and 454 loading "
        "cannot be checked from the inspected main article."))
    graph.add_source_item(SourceItem(
        'patent_reference', 'US20120289414A1, matching human tumor/normal example and Table C',
        'The tumor rows provide a reference for the two final PCR primer orders. '
        'The corresponding normal rows show no separate six-base insert after either 454 tail. '
        'Original supplement confirmation and native primer occupancy remain open.'))
    return graph


def render_page():
    from page import head
    from seqprimers import read_spec, read_spec_table

    title = "Nested Patch PCR"
    graph = protocol_graph()
    start = graph.materials["tumor_removed_primers"]
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, action, note in (
        ("tumor_patched", "Ligate both universal handles across the patches",
         "Each splint aligns one joining end. Universal 2 contributes the 3′ C3 spacer."),
        ("tumor_selected", "Retain the protected handle-linked strand",
         "Exonuclease treatment removes susceptible templates and excess primers before recovery."),
        ("tumor_amplified", "Copy the selected target with the 454 tails and inline barcodes",
         "The 454 B-tailed primer can start on the selected strand. Its daughter provides the opposite primer site."),
        ("submitted_library", "Pool the cleaned normal and tumor libraries",
         "The sample barcode remains next to its 454 tail on each independently prepared library."),
    ):
        output = graph.materials[key]
        workflow.react(action, output.state.rows(), name=action, note=note)
    precursor = graph.materials["tumor_selection_cleanup_eluate"]
    contacts = founder_copies(precursor.state, *(tailed_primer("tumor", side) for side in ("A", "B")))
    reads = read_spec_table((
        read_spec("Sequencing output", "Run length unassigned",
                  "From either 454 end, the first six bases identify the sample. "
                  "The read then traverses a universal handle and the target exon.", "include"),
    ), note="The publication reports a pooled Roche 454 FLX run. Exact sequencing-primer geometry remains open.")
    return "\n".join((
        head(title),
        '<main class="wrap"><h1>Nested Patch PCR</h1>',
        '<p>Patch splints select human exons and attach the handles used to add inline sample barcodes.</p>',
        '<h2>Sequencing readout</h2>',
        reads,
        '<p>The authors’ patent supplies the inferred tumor barcodes. Its printed normal primer '
        'rows omit a separate six-base block, while the article reports one. The normal barcode remains open.</p>',
        '<h2>From the primer-cleaved tumor target to the pooled library</h2>',
        workflow_panel(workflow),
        '<details><summary>Founding tumor PCR copies at the two universal handles</summary>',
        panel(contacts[0].rows(), caption="INFERRED — the 454 B-tailed primer copies the selected strand."),
        panel(contacts[1].rows(), caption="INFERRED — the reciprocal primer copies the first daughter."),
        '</details>',
        '<details><summary>Full tumor preparation through pooling</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "submitted_library")),
        '</details>',
        '<details><summary>Independent normal preparation before pooling</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "normal_pool_contribution")),
        '</details>',
        '<p><a href="01_nested-patch-pcr.html">Research notes</a></p>',
        '</main></body></html>',
    ))


def selftest():
    import re

    from checks import Check, Source, have
    from storage import sources_root

    checks = Check()
    graph = protocol_graph()
    checks("Independent sample preparations enter the pool after cleanup",
           tuple(port.material for port in graph.steps["pool"].inputs),
           ("normal_pool_contribution", "tumor_pool_contribution", "normal_quant_result", "tumor_quant_result"))
    for sample in ('normal', 'tumor'):
        ligation = graph.steps[sample + '_patch_ligation']
        digestion = graph.steps[sample + '_exo_selection']
        checks(f'{sample.title()} selection starts from its patched product',
               digestion.inputs[0].material, ligation.outputs[0])
    pooled = graph.materials["submitted_library"].state
    for sample, want in (("tumor", ("GTCACA", revcomp("CAGTCA"))),
                         ("normal", ("NNNNNN", "NNNNNN"))):
        indexes = tuple(segment.top for segment in pooled.strands[sample].segs if segment.feature)
        checks(f"{sample.title()} inline barcode intervals persist to sequencing", indexes, want)
    patent = Source(sources_root() / Path(__file__).resolve().parents[1].name / 'en.html.txt',
                    "US20120289414A1, Example 2 and Table C")
    if have(checks, patent, label="Patent Table C"):
        table = re.split(r"\bTABLE\s+C\s+SEQ\s+ID\.", patent.path.read_text(), maxsplit=1)[1]
        checks("Both tumor primer orders are literal patent entries",
               all(tailed_primer("tumor", side).top() in table for side in ("A", "B")), True)
    checks.report()


if __name__ == "__main__":
    selftest()
