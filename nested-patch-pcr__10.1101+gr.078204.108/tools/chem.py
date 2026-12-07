"""Private workflow for the final Nested Patch PCR and library pooling."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Scene, Segment, feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from protocol_graph import (
    Disposition, InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan,
    SourceItem, StepKind as S, Terminal,
)

PAGE_FILE = "nested-patch-pcr.html"
SOURCE = "Varley and Mitra, Genome Research 18:1844–1850, Figures 1–2 and Methods"
PATENT = "Inventors’ published US20120289414A1, matching Example 2 and Table C, SEQ IDs 377–378"
UNIVERSAL_ONE = 'ACACTCTTTCCCTACACGACGCTCTTCCGATC'
UNIVERSAL_TWO = 'TCGTATGCCGTCTTCTGCTTG'


def tailed_primer(sample, side):
    scene = Scene()
    index = feature(f"nested_patch.{sample}.{side.lower()}", "sample_index", "unknown",
                    note="Six bases identify the sample from this end.")
    scene.strand("Primer", [
        Segment("454 sequencing tail", f"[454 {side}]", placeholder=True),
        Segment("Sample index", "NNNNNN", placeholder=True, feature=index),
        Segment("Universal priming arm", "[universal arm]", placeholder=True),
    ])
    return scene


def patent_tumor_primer_reference():
    # Table C reports these orders for the matching tumor/normal experiment.
    scene = Scene()
    arms = (
        ('Forward', 'GCCTCCCTCGCGCCATCAG', 'GTCACA', UNIVERSAL_ONE[-21:]),
        ('Reverse', 'GCCTTGCCAGCCCGCTCAG', 'CAGTCA', revcomp(UNIVERSAL_TWO)),
    )
    for name, tail, index, arm in arms:
        scene.strand(name, [
            Segment('454 tail', tail, inferred=True),
            Segment('Tumor index from this end', index, inferred=True,
                    feature=feature('nested_patch.patent_tumor.' + name.lower(), 'sample_index', 'unknown')),
            Segment('Universal priming arm', arm, inferred=True),
        ])
    return scene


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
    cleaved = graph.product(sample + '_removed_primers', 'Amplicons with internal ends exposed',
                            K.MOLECULAR)
    graph.react(sample + '_remove_primers', 'Cleave dU-bearing primer ends and process loose primers',
                S.DIGESTION, ((amplicons, R.TEMPLATE), (udg, R.CATALYST),
                              (endoviii, R.CATALYST), (exoi, R.CATALYST)), (cleaved,))
    apyrase = graph.input(sample + '_apyrase', 'Apyrase', K.CATALYST)
    conditioned = graph.product(sample + '_nt_treated', 'Apyrase-treated amplicon preparation',
                                K.MOLECULAR)
    graph.react(sample + '_remove_dntps', 'Hydrolyze residual free nucleotides', S.CHEMICAL_CONVERSION,
                ((cleaved, R.TEMPLATE), (apyrase, R.CATALYST)), (conditioned,))
    patches = graph.input(sample + '_patches', 'Target-specific Nested Patch splints', K.OLIGO)
    universal_1 = graph.input(sample + '_universal_1', 'Universal primer 1', K.OLIGO)
    universal_2 = graph.input(sample + '_universal_2',
                             'Universal primer 2 with 5′ phosphate and 3′ C3 spacer', K.OLIGO)
    ligase = graph.input(sample + '_ampligase', 'Ampligase', K.CATALYST)
    patched_view = Scene()
    universal_left = Segment('Universal 1 region', UNIVERSAL_ONE, inferred=True)
    insert = Segment('Target strand', '[exon amplicon]', placeholder=True)
    universal_right = Segment('Universal 2 region', UNIVERSAL_TWO, inferred=True)
    patched_view.strand('Selected strand', (universal_left, insert, universal_right), mod3='C3 spacer')
    patched_view.note('Selected strand', 'Patent Table C reports the two handles for the matching '
                      'experiment. This selected strand leaves the exact locus and splint contacts open.')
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
    primers = tuple(graph.input(sample + "_" + side.lower(), f"Sample-specific 454 {side}-tailed primer",
                                K.OLIGO, state=tailed_primer(sample, side))
                    for side in ("A", "B"))
    polymerase = graph.input(sample + "_polymerase", "Platinum Taq", K.CATALYST)
    dntps = graph.input(sample + "_universal_dntps", "Source dNTP substrate stock", K.MOLECULAR)
    conditions = graph.input(sample + "_universal_conditions",
                             "Reported magnesium, betaine, Tris-HCl and KCl conditions", K.CONDITION)
    amplified = graph.product(sample + "_amplified", "Sample-indexed amplicon preparation",
                              K.MOLECULAR)
    graph.react(sample + "_pcr", "Amplify with sample-specific 454-tailed universal primers",
                S.PCR, ((purified, R.TEMPLATE), (polymerase, R.CATALYST),
                        (dntps, R.STRUCTURAL), (conditions, R.CONDITION),
                        *((primer, R.STRUCTURAL) for primer in primers)), (amplified,),
                geometry=PCRGeometry.unavailable(
                    purified.state,
                    reason="The retained exonuclease-selected material carries both universal "
                           "handle classes. Patent Table C supplies a separate tumor primer "
                           "reference. Assigning its contacts to this selected molecule requires "
                           "the original Supplemental Material 1 orders and native register."))
    gel = graph.product(sample + "_gel", "PCR product aliquot checked on agarose", K.QC)
    production = graph.product(sample + "_production", "PCR stock for cleanup", K.MOLECULAR)
    graph.react(sample + "_qc", "Check an aliquot of the PCR smear by agarose gel",
                S.SPLIT, ((amplified, R.TEMPLATE),), (gel, production))
    graph.mark_terminal(Terminal(gel.id, Disposition.QC, "Agarose gel check."))
    cleaned = cleanup(graph, production, sample + "_product_cleanup")
    aliquot = graph.product(sample + '_nanodrop_aliquot', 'Sample for NanoDrop quantification', K.QC)
    retained = graph.product(sample + '_pool_stock', 'Cleaned library retained for pooling', K.MOLECULAR)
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
    library = graph.product("library", "Pooled barcoded products for 454 FLX",
                            K.LIBRARY)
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
    from page import head, info

    title = "Nested Patch PCR"
    graph = protocol_graph()
    return "\n".join((
        head(title),
        '<main class="wrap"><h1>Nested Patch PCR</h1>',
        '<p><a href="01_nested-patch-pcr.html">Research notes</a></p>',
        info("Private preview from primer cleavage through universal PCR and pooling. Exact oligos and "
             "primer placement require the original supplement."),
        workflow_panel(workflow_from_protocol_graph(graph, "normal_product_cleanup_eluate")),
        workflow_panel(workflow_from_protocol_graph(graph, "tumor_product_cleanup_eluate")),
        panel(patent_tumor_primer_reference().rows(),
              caption='INFERRED — tumor PCR primer reference from patent Table C'),
        info('The patent reports primers for the matching tumor/normal experiment. '
             'Its printed normal rows leave the six-base barcode specified by the article unresolved. '
             'The original supplementary oligo table remains open.'),
        '<p>The two cleaned products are quantified and pooled in equal quantities for submission to Cogenics on 454 FLX.</p>',
        '</main></body></html>',
    ))


def selftest():
    from checks import Check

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
    checks.report()


if __name__ == "__main__":
    selftest()
