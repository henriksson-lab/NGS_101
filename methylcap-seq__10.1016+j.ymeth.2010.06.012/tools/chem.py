"""Private MethylCap-seq fractionation and library allocation preview."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment, workflow_from_protocol_graph, workflow_panel
from adapter_ligation import AdapterLigationGeometry
from illumina import TRUSEQ_P5_FULL, TRUSEQ_READ1
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from page import head, info
from protocol_graph import AnnotationSlot, DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, StepKind, Terminal
from protocol_model import molecule, role
from protocol_views import render_annotations
import seqprimers as sp

PAGE_FILE = "methylcap-seq.html"
TITLE = "MethylCap-seq — sequential salt fractions"
SOURCE = "Brinkman et al., doi:10.1016/j.ymeth.2010.06.012, in-press copy, Figure 1 and sections 3.2 and 3.5"
KIT_GUIDE = (
    "Illumina ChIP-Seq Sample Prep Kit IP-102-1001, guide 11257047 Rev. A, pp. 7–12. "
    "The article names the catalog number. The guide revision used by the study remains open."
)
OLIGO_REFERENCE = ("Illumina Genomic DNA oligo listing, doc. 1000000002694 v22; "
                   "historical kit guide 11257047 Rev. A lists matching component IDs on pp. 5–6")
LEGACY_PHOSPHORYLATED_ARM = "GATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG"
LEGACY_REVERSE_PRIMER = "CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT"


def legacy_adapter_view():
    stem = Segment("dT strand stem", TRUSEQ_READ1[-13:-1], inferred=True)
    overhang = Segment("3′ dT", TRUSEQ_READ1[-1], inferred=True)
    fork = Segment("dT strand fork", TRUSEQ_READ1[:-13], inferred=True)
    p_stem = Segment("Phosphorylated strand stem", LEGACY_PHOSPHORYLATED_ARM[:12], inferred=True)
    p_fork = Segment("Phosphorylated strand fork", LEGACY_PHOSPHORYLATED_ARM[12:], inferred=True)
    scene = Scene()
    scene.strand("dT strand", (fork, stem, overhang))
    scene.anneal("phosphorylated strand", (p_stem, p_fork), to="dT strand",
                 pair=(p_stem.name, stem.name), unpaired=(p_fork.name,), mod5="phosphate")
    scene.ligation_end("dT strand", overhang.name, kind="cohesive", polarity="3-prime", owner="adapter")
    return scene


def legacy_sealed_end(substrate, adapter):
    phosphorylated, fork = adapter.strands['phosphorylated strand'].segs
    opposite_fork, opposite_stem, overhang = adapter.strands['dT strand'].segs
    *insert, terminal_a = substrate.strands['top'].segs
    opposite_insert = substrate.strands['bottom'].segs
    view = Scene()
    view.strand('insert-to-adapter', (*insert, terminal_a, phosphorylated, fork),
                label='INFERRED — one sealed legacy-adapter junction',
                mod5=substrate.strands['top'].mod5)
    view.anneal('adapter-to-insert', (opposite_fork, opposite_stem, overhang, *opposite_insert),
                to='insert-to-adapter', pair=(opposite_insert[0].name, insert[0].name),
                unpaired=(opposite_fork.name,), label='Selected opposite strand')
    view.overhang('adapter-to-insert', opposite_insert[-1].name,
                  polarity='3-prime', owner='substrate')
    view.junction('insert-to-adapter', terminal_a.name, phosphorylated.name, 'ligation')
    view.junction('adapter-to-insert', overhang.name, opposite_insert[0].name, 'ligation')
    return view


def legacy_reference_copies(ligated, forward, reverse):
    template = Construct([
        Segment('Opposite legacy adapter arm', TRUSEQ_READ1, inferred=True),
        *ligated.strands['insert-to-adapter'].segs,
    ])
    first = PrimerExtension(template, reverse, 1 + len(LEGACY_PHOSPHORYLATED_ARM),
                            'Primer 2.1 pairs across the adapter arm and the adjacent dA.')
    second = PrimerExtension(first.product(), forward, len(TRUSEQ_READ1),
                             'Primer 1.1 uses the copied opposite arm.')
    return first, second


FRACTIONS = (("low", 500), ("medium", 600), ("high", 800))


def state(label):
    return molecule(label, (role("genomic DNA fragment population"),))


def protocol_graph():
    graph = ProtocolGraph(TITLE, authority=SOURCE)
    fragments = graph.input("fragments", "Sonicated genomic DNA", MaterialKind.MOLECULAR,
                            state=state("Fragmented DNA"), primary=True)
    capture_reagent = graph.input("capture_reagent", "His₆–GST–MeCP2 MBD on magnetic GST beads",
                                  MaterialKind.SELECTION)
    retained = graph.product("captured", "Magnet-retained bead-associated DNA",
                             MaterialKind.MOLECULAR, state=state("Captured DNA"))
    flowthrough = graph.product("flowthrough", "Initial flow-through", MaterialKind.WASTE)
    graph.react("capture", "Capture a methylation-enriched DNA population",
                StepKind.AFFINITY_CAPTURE, ((fragments, InputRole.TEMPLATE),
                                            (capture_reagent, InputRole.SELECTION)),
                (retained, flowthrough))
    graph.discard(flowthrough, "Outside the selected sequencing fractions.")
    for wash, salt in enumerate((300, 400, 400), start=1):
        reagent = graph.input(f"wash_{wash}_salt", f"Binding buffer with {salt} mM NaCl",
                              MaterialKind.CONDITION)
        washed = graph.product(f"wash_{wash}_beads", f"Capture beads retained after wash {wash}",
                               MaterialKind.MOLECULAR, state=retained.state)
        waste = graph.product(f"wash_{wash}_liquid", f"Separated wash {wash} supernatant",
                              MaterialKind.WASTE)
        graph.react(f"wash_{wash}", f"Separate the {salt} mM NaCl wash from the capture beads",
                    StepKind.CLEANUP, ((retained, InputRole.TEMPLATE), (reagent, InputRole.CONDITION)),
                    (washed, waste), changes_molecule=False)
        graph.discard(waste, "Early wash excluded from the three sequencing eluates.")
        retained = washed
    for name, salt in FRACTIONS:
        label = name.upper()
        eluent = graph.input(name + "_salt", f"{salt} mM NaCl elution", MaterialKind.CONDITION)
        eluate = graph.product(name + "_eluate", f"{label} liquid fraction",
                               MaterialKind.MOLECULAR, state=state(label + " eluate"))
        beads = graph.product(name + "_beads", f"Beads after collecting the {label} eluate",
                              MaterialKind.MOLECULAR, state=state("DNA remaining on beads"))
        graph.react(name + "_elute", f"Collect the {label} fraction at {salt} mM NaCl",
                    StepKind.EXTRACTION, ((retained, InputRole.TEMPLATE), (eluent, InputRole.CONDITION)),
                    (eluate, beads))
        retained = beads
        column = graph.input(name + "_column", "QIAquick purification", MaterialKind.SELECTION)
        purified = graph.product(name + "_purified", f"100 µL QIAquick eluate from the {label} liquid fraction",
                                 MaterialKind.MOLECULAR, state=eluate.state)
        removed = graph.product(name + "_removed", f"Removed {label} column fraction", MaterialKind.WASTE)
        graph.react(name + "_purify", f"Purify the {label} eluate separately", StepKind.CLEANUP,
                    ((eluate, InputRole.TEMPLATE), (column, InputRole.SELECTION)), (purified, removed))
        graph.discard(removed, "Column workup fraction. Exact material content unresolved.")
        sample = graph.product(name + "_library_input", f"Up to 10 ng of purified {label} DNA",
                               MaterialKind.MOLECULAR, state=purified.state)
        balance = graph.product(name + "_balance", f"Any unallocated {label} DNA", MaterialKind.MOLECULAR,
                                state=purified.state)
        graph.react(name + "_allocate", f"Allocate {label} eluate for its own library", StepKind.SPLIT,
                    ((purified, InputRole.TEMPLATE),), (sample, balance), changes_molecule=False)
        insert = Construct([Segment("MethylCap genomic DNA", "XXX...XXX", placeholder=True)])
        repair = graph.input(name + "_repair_reagents", "IP-102-1001 end-repair enzymes",
                             MaterialKind.CATALYST, source=KIT_GUIDE)
        blunt = graph.product(name + "_blunt", f"Representative blunt {label} duplex",
                              MaterialKind.MOLECULAR, state=blunt_duplex_scene(insert, five_prime_phosphates=(True, True)),
                              inferred=True, source=KIT_GUIDE)
        graph.react(name + "_repair", f"INFERRED — prepare blunt {label} duplex ends",
                    StepKind.END_REPAIR,
                    ((sample, InputRole.TEMPLATE), (repair, InputRole.CATALYST)), (blunt,),
                    source=KIT_GUIDE)
        column = graph.input(name + "_repair_column", "Guide QIAquick end-repair cleanup",
                             MaterialKind.SELECTION, source=KIT_GUIDE)
        recovered = graph.product(name + "_repaired", f"Column-recovered {label} DNA",
                                  MaterialKind.MOLECULAR, state=blunt.state,
                                  inferred=True, source=KIT_GUIDE)
        rejected = graph.product(name + "_repair_waste", "Separated end-repair workup fractions",
                                 MaterialKind.WASTE, source=KIT_GUIDE)
        graph.react(name + "_repair_cleanup", f"INFERRED — recover the repaired {label} DNA",
                    StepKind.CLEANUP,
                    ((blunt, InputRole.TEMPLATE), (column, InputRole.SELECTION)),
                    (recovered, rejected), source=KIT_GUIDE)
        graph.discard(rejected, "Only the column-recovered material is carried into tailing.")
        tail = graph.input(name + "_tail_enzyme", "Guide Klenow fragment (3′ to 5′ exo-minus)",
                           MaterialKind.CATALYST, source=KIT_GUIDE)
        datp = graph.input(name + "_datp", "Guide dATP tailing substrate", MaterialKind.MOLECULAR,
                           source=KIT_GUIDE)
        duplex = EndPreparedDuplex(insert, overhang_inferred=True)
        tailed = graph.product(name + "_tailed", f"Representative 3′ dA-tailed {label} duplex",
                               MaterialKind.MOLECULAR, state=dA_tailed_scene(duplex),
                               inferred=True, source=KIT_GUIDE)
        graph.react(name + "_tail", f"INFERRED — add opposed 3′ dA overhangs to {label} DNA",
                    StepKind.TAILING,
                    ((recovered, InputRole.TEMPLATE), (tail, InputRole.CATALYST),
                     (datp, InputRole.STRUCTURAL)), (tailed,), source=KIT_GUIDE)
        def recover(suffix, material, label_text, *, source=KIT_GUIDE, kind=MaterialKind.MOLECULAR):
            selection = graph.input(name + suffix + '_selection', label_text,
                                    MaterialKind.SELECTION, source=source)
            kept = graph.product(name + suffix, label_text, kind, state=material.state,
                                 source=source)
            waste = graph.product(name + suffix + '_removed', 'Separated preparation fraction',
                                  MaterialKind.WASTE)
            graph.react(name + suffix + '_cleanup', label_text, StepKind.CLEANUP,
                        ((material, InputRole.TEMPLATE), (selection, InputRole.SELECTION)),
                        (kept, waste), source=source)
            graph.discard(waste, 'Physical cleanup documented by the study or kit guide.')
            return kept

        ligation_input = recover('_ligation_input', tailed, 'Guide MinElute recovery after A-tailing')
        adapter = graph.input(name + '_adapter', 'Kit Adapter Oligo Mix 1000521',
                              MaterialKind.ADAPTER, state=legacy_adapter_view(),
                              inferred=True, source=OLIGO_REFERENCE)
        dilution_water = graph.input(name + '_adapter_water', 'Water for the reference adapter dilution',
                                     MaterialKind.CONDITION, source=KIT_GUIDE)
        diluted_adapter = graph.product(name + '_diluted_adapter', 'Guide-diluted Adapter Oligo Mix',
                                        MaterialKind.ADAPTER, state=adapter.state, inferred=True, source=KIT_GUIDE)
        graph.react(name + '_dilute_adapter', 'INFERRED — dilute the adapter stock for ligation',
                    StepKind.GENERIC, ((adapter, InputRole.TEMPLATE), (dilution_water, InputRole.CONDITION)),
                    (diluted_adapter,), changes_molecule=False, source=KIT_GUIDE)
        ligase = graph.input(name + '_ligase', 'Kit DNA ligase', MaterialKind.CATALYST,
                             source=KIT_GUIDE)
        ligase_buffer = graph.input(name + '_ligase_buffer', 'Guide DNA ligase buffer',
                                    MaterialKind.CONDITION, source=KIT_GUIDE)
        precursor = legacy_sealed_end(ligation_input.state, diluted_adapter.state)
        insert_end, = (end for end in ligation_input.state.overhangs if end.strand == 'top')
        adapter_end, = diluted_adapter.state.overhangs
        adapted = graph.product(name + '_adapted', f'Adapter-bearing {label} preparation',
                                MaterialKind.MOLECULAR, state=precursor, inferred=True)
        graph.react(name + '_ligation', 'INFERRED — attach the historical kit adapter',
                    StepKind.LIGATION,
                    ((ligation_input, InputRole.TEMPLATE), (diluted_adapter, InputRole.STRUCTURAL),
                     (ligase, InputRole.CATALYST), (ligase_buffer, InputRole.CONDITION)), (adapted,),
                    geometry=AdapterLigationGeometry.known(
                        "cohesive", ligation_input.state, diluted_adapter.state,
                        contact_pairs=((adapter_end, insert_end),),
                        statement="Illustrative legacy Genomic DNA fork and source dA/dT contact. "
                                  "Historical study lot, opposite end and complete product remain unresolved."),
                    source=KIT_GUIDE)
        purified_ligation = recover('_purified_ligation', adapted,
                                     'INFERRED — guide MinElute cleanup after ligation')
        gel = recover('_gel_template', purified_ligation, 'Recover the study 300 bp E-Gel band', source=SOURCE)
        primer1 = graph.input(name + '_primer1', 'Guide PCR Primer 1.1 (1000537)', MaterialKind.OLIGO,
                              state=Construct([Segment('Legacy primer 1.1', TRUSEQ_P5_FULL, inferred=True)]),
                              inferred=True, source=OLIGO_REFERENCE)
        primer2 = graph.input(name + '_primer2', 'Guide PCR Primer 2.1 (1000538)', MaterialKind.OLIGO,
                              state=Construct([Segment('Legacy primer 2.1', LEGACY_REVERSE_PRIMER, inferred=True)]),
                              inferred=True, source=OLIGO_REFERENCE)
        pcr_enzyme = graph.input(name + '_pcr_enzyme', 'Guide Phusion polymerase',
                                 MaterialKind.CATALYST, source=KIT_GUIDE)
        pcr_program = graph.input(name + '_pcr_program', '14 cycles for the selected gel band',
                                   MaterialKind.CONDITION, source=SOURCE)
        first_copy, second_copy = legacy_reference_copies(gel.state, primer1.state, primer2.state)
        reference_amplicon = second_copy.product()
        amplified_region = Scene.duplex(
            list(reference_amplicon),
            label='INFERRED — legacy kit reference amplicon with both adapter ends',
        )
        amplified = graph.product(name + '_amplified', f'Amplified {label} library mixture',
                                  MaterialKind.MOLECULAR, state=amplified_region,
                                  chemical_state=reference_amplicon, inferred=True)
        graph.react(name + '_pcr', 'INFERRED reference product — the selected band becomes an amplified duplex',
                    StepKind.PCR, ((gel, InputRole.TEMPLATE), (primer1, InputRole.STRUCTURAL),
                                   (primer2, InputRole.STRUCTURAL), (pcr_enzyme, InputRole.CATALYST),
                                   (pcr_program, InputRole.CONDITION)),
                    (amplified,), geometry=StrandPCRGeometry(
                        gel.state,
                        (PCRStrandContact('insert-to-adapter', primer2.id, primer2.state,
                                          first_copy.anneal_nt),),
                        'Primer 2.1 matches the reconstructed dA junction and adapter arm '
                        'on the conditional gel-recovered strand. Primer 1.1 uses a '
                        'complete reference daughter. Exact study stock and occupancy '
                        'remain open. Separate P5/P7 qPCR assesses library generation.',
                        template_id=gel.id),
                    source=SOURCE + '; primer stock roles from ' + KIT_GUIDE)
        graph.annotate(DetailView(name + '_pcr', f'INFERRED — {label} legacy primer 2.1 contact',
                                  first_copy.statement, state=first_copy.rows()))
        graph.annotate(DetailView(name + '_pcr', f'INFERRED — {label} legacy primer 1.1 contact',
                                  second_copy.statement, state=second_copy.rows()))
        library = recover('_library', amplified, 'Guide MinElute recovery after PCR',
                          kind=MaterialKind.LIBRARY)
        sequencing_stock = graph.product(name + '_ga_lane', f'{label} library retained for a separate GAII lane',
                                         MaterialKind.LIBRARY, state=library.state)
        checks = (
            ('size_assay', 'Experion library sizing'),
            ('concentration_assay', 'PicoGreen or Qubit library quantification'),
            ('locus_qpcr', 'qPCR with the same locus primers used before library preparation'),
            ('library_qpcr', 'P5/P7 qPCR on dilutions as a library-generation check'),
        )
        qc_source = SOURCE + ', §3.5'
        aliquots = [(key, graph.product(name + '_' + key, text, MaterialKind.QC, state=library.state), text)
                    for key, text in checks]
        graph.react(name + '_allocate_qc', 'Allocate aliquots for four library checks',
                    StepKind.SPLIT, ((library, InputRole.TEMPLATE),),
                    (sequencing_stock, *(aliquot for _, aliquot, _ in aliquots)),
                    changes_molecule=False, source=qc_source)
        for key, aliquot, detail in aliquots:
            condition = graph.input(name + '_' + key + '_condition', detail, MaterialKind.CONDITION,
                                    source=qc_source)
            measured = graph.product(name + '_' + key + '_measured', 'Assayed analytical material',
                                     MaterialKind.QC)
            graph.react(name + '_' + key + '_measure', detail, StepKind.GENERIC,
                        ((aliquot, InputRole.TEMPLATE), (condition, InputRole.CONDITION)), (measured,),
                        changes_molecule=False, source=qc_source)
            note = ('Qualitative library-generation check, not a concentration measurement.'
                    if key == 'library_qpcr' else 'Separate analytical aliquot.')
            graph.mark_terminal(Terminal(measured.id, Disposition.QC, note))
        instrument = graph.input(name + '_gaii', 'Illumina Genome Analyzer II, separate lane',
                                 MaterialKind.CONDITION, source=qc_source)
        submitted = graph.product(name + '_submitted', f'{label} library at separate-lane loading',
                                  MaterialKind.LIBRARY, state=sequencing_stock.state)
        submit = name + '_load_lane'
        graph.react(submit, f'Load the {label} library into its own flow-cell lane',
                    StepKind.GENERIC, ((sequencing_stock, InputRole.TEMPLATE),
                                       (instrument, InputRole.CONDITION)), (submitted,),
                    changes_molecule=False, source=qc_source)
        graph.declare_reviewed_scope(
            (name + '_allocate_qc', instrument.id, submit, submitted.id,
             *(name + '_' + key + suffix for key, _, _ in aliquots
               for suffix in ('_condition', '_measure'))), qc_source)
        graph.sequence(submitted, SequencingPlan(
            acquired_roles=('Read 1',),
            read_lengths={'Read 1': 36},
            read_uses={'Read 1': 'Map the genomic fragment, normalize by mapped counts for '
                         'this salt fraction, then extend eligible unique alignments to 234 bp.'},
            limitation='Separate GAII lane for each salt fraction. Section 3.5 gives a 36-base '
                       'sequencing protocol. The 234 bp length is a downstream alignment extension. '
                       'Exact study-era primer contacts remain open.',
        ))
        graph.mark_terminal(Terminal(balance.id, Disposition.UNRESOLVED,
                                     "Unallocated balance stays outside the library aliquot."))
    graph.mark_terminal(Terminal(retained.id, Disposition.UNRESOLVED, "Any final bead-retained material."))
    graph.declare_reviewed_scope(
        ('fragments', 'capture_reagent', 'capture', *(key for wash in range(1, 4)
                                         for key in (f'wash_{wash}_salt', f'wash_{wash}'))),
        SOURCE + ', Figure 1 and §3.2, capture and standard wash series')
    for name, _ in FRACTIONS:
        graph.declare_reviewed_scope(
            tuple(name + suffix for suffix in ('_salt', '_elute', '_column', '_purify')),
            SOURCE + ', §3.2, salt elution and separate fraction purification')
        graph.declare_reviewed_scope(
            tuple(name + suffix for suffix in ('_allocate', '_gel_template_selection',
                                                '_gel_template_cleanup', '_pcr_program', '_pcr')),
            SOURCE + ', §3.5, per-fraction input, 300 bp band and 14-cycle enrichment')
        graph.declare_reviewed_scope(
            tuple(name + suffix for suffix in (
                '_repair_reagents', '_repair', '_repair_column', '_repair_cleanup',
                '_tail_enzyme', '_datp', '_tail', '_ligation_input_selection',
                '_ligation_input_cleanup', '_adapter_water', '_dilute_adapter', '_ligase', '_ligase_buffer',
                '_ligation', '_purified_ligation_selection', '_purified_ligation_cleanup',
                '_pcr_enzyme', '_library_selection', '_library_cleanup')),
            KIT_GUIDE + '; conditional legacy kit reference, exact study revision unresolved')
        graph.declare_reviewed_scope(
            tuple(name + suffix for suffix in ('_adapter', '_primer1', '_primer2')),
            OLIGO_REFERENCE + '; stock-family reference, not a confirmed study lot')
    graph.add_source_item(SourceItem(
        "library", "Study-era IP-102-1001 adapter and primer assignments",
        "Sections 3.2 and 3.5 of the DOI-matched in-press copy describe separate GAII libraries. "
        "The later HCT15, DU145 and PC3 GAIIx kit comparison does not establish assignment of "
        "the Brinkman protocol stock. The final-text comparison, kit revision and full library geometry remain open.",
    ))
    return graph


def render_page():
    graph = protocol_graph()
    parts = [
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>', info(SOURCE),
        '<p><a href="01_source_access.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table((sp.read_spec(
            'Read 1', 36, 'One genomic end of a captured fragment, from a separate lane '
            'for each salt fraction', 'include'),),
            'The 500 mM, 600 mM and 800 mM NaCl eluates are distinct GAII libraries. '
            'The analysis normalizes each fraction by its own mapped read count and '
            'extends eligible unique alignments to 234 bp in software.'),
        info('INFERRED — the displayed adapter arms and amplified reference follow the '
             'historical Illumina kit. The study-lot identity and read primer position remain open.'),
        sp.diagram(graph.materials['low_amplified'].chemical_state, (sp.TRUSEQ['R1'],),
                   caption='INFERRED — legacy kit Read 1 direction'),
        '<h2>Release the LOW fraction and make its sequencing library</h2>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'low_ga_lane', stop_steps={'wash_3'},
            omit_unchanged={
                'low_purify', 'low_allocate', 'low_repair_cleanup', 'low_ligation_input_cleanup',
                'low_purified_ligation_cleanup', 'low_library_cleanup', 'low_allocate_qc',
            })),
        '<details><summary>Affinity capture and washes before elution</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'wash_3_beads')),
        '</details>',
    ]
    for name, salt in FRACTIONS[1:]:
        parts.extend([
            f'<details><summary>{name.upper()} fraction ({salt} mM NaCl)</summary>',
            workflow_panel(workflow_from_protocol_graph(graph, name + '_submitted')),
            '</details>',
        ])
    parts.extend([
        '<details><summary>Historical primer reference contacts</summary>',
        info(KIT_GUIDE), render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>', '</main>',
    ])
    return ''.join(parts)


def selftest():
    from checks import Check

    graph = protocol_graph()
    check = Check()
    check("Medium elution reuses the residual beads from the low fraction",
          graph.steps["medium_elute"].inputs[0].material, "low_beads")
    check("High elution reuses the residual beads from the medium fraction",
          graph.steps["high_elute"].inputs[0].material, "medium_beads")
    check("The high library aliquot derives from the high eluate",
          graph.steps["high_allocate"].inputs[0].material, "high_purified")
    check.report()
