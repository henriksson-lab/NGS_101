"""Private MethylCap-seq fractionation and library allocation preview."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from chemdraw import Construct, Scene, Segment, workflow_from_protocol_graph, workflow_panel
from adapter_ligation import reported_adapter_end
from pcr import PCRGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from page import head, info
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceItem, StepKind, Terminal
from protocol_model import molecule, role

PAGE_FILE = "methylcap-seq.html"
TITLE = "MethylCap-seq — sequential salt fractions"
SOURCE = "Brinkman et al., doi:10.1016/j.ymeth.2010.06.012, in-press copy, Figure 1 and sections 3.2 and 3.5"
KIT_GUIDE = (
    "Illumina ChIP-Seq Sample Prep Kit IP-102-1001, guide 11257047 Rev. A, pp. 7–12. "
    "The article names the catalog number. The guide revision used by the study remains open."
)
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
    wash_reagent = graph.input("salt_washes", "300 mM then two 400 mM NaCl washes", MaterialKind.CONDITION)
    washed = graph.product("washed_beads", "Washed capture beads", MaterialKind.MOLECULAR,
                           state=state("DNA retained after washes"))
    waste = graph.product("wash_fraction", "Early wash fractions", MaterialKind.WASTE)
    graph.react("wash", "Wash away material before collecting the sequencing eluates",
                StepKind.CLEANUP, ((retained, InputRole.TEMPLATE), (wash_reagent, InputRole.CONDITION)),
                (washed, waste))
    graph.discard(waste, "The selected method sequences the three later eluates.")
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
        purified = graph.product(name + "_purified", f"Purified {label} eluate",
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
                              MaterialKind.MOLECULAR, state=Scene.duplex(list(insert), mod5="p"),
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
        def recover(suffix, material, label_text, *, kind=MaterialKind.MOLECULAR):
            selection = graph.input(name + suffix + '_selection', label_text, MaterialKind.SELECTION)
            kept = graph.product(name + suffix, label_text, kind, state=material.state)
            waste = graph.product(name + suffix + '_removed', 'Separated preparation fraction',
                                  MaterialKind.WASTE)
            graph.react(name + suffix + '_cleanup', label_text, StepKind.CLEANUP,
                        ((material, InputRole.TEMPLATE), (selection, InputRole.SELECTION)),
                        (kept, waste))
            graph.discard(waste, 'Physical cleanup documented by the study or kit guide.')
            return kept

        ligation_input = recover('_ligation_input', tailed, 'Guide MinElute recovery after A-tailing')
        adapter = graph.input(name + '_adapter', 'Kit Adapter Oligo Mix 1000521',
                              MaterialKind.ADAPTER, source=KIT_GUIDE)
        ligase = graph.input(name + '_ligase', 'Kit DNA ligase', MaterialKind.CATALYST,
                             source=KIT_GUIDE)
        precursor = Scene()
        precursor.strand('Selected adapter-bearing fragment', [
            Segment('first adapter region', '[adapter]', placeholder=True),
            Segment('MethylCap genomic DNA', '[genomic DNA]', placeholder=True),
            Segment('second adapter region', '[adapter]', placeholder=True),
        ])
        adapted = graph.product(name + '_adapted', f'Adapter-bearing {label} preparation',
                                MaterialKind.MOLECULAR, state=precursor, inferred=True)
        graph.react(name + '_ligation', 'INFERRED — attach the historical kit adapter',
                    StepKind.LIGATION,
                    ((ligation_input, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                     (ligase, InputRole.CATALYST)), (adapted,),
                    geometry=reported_adapter_end(
                        'IP-102-1001 adapter', kind='cohesive', polarity='3-prime',
                        terminal_sequence='T', substrate_scenes=(ligation_input.state,),
                        statement='Guide reports a single 3′ dT overhang. Full ordered adapter and sealed junction remain open.'),
                    source=KIT_GUIDE)
        gel = recover('_gel_template', adapted, 'Recover the study 300 bp gel band')
        primer1 = graph.input(name + '_primer1', 'Guide PCR Primer 1.1', MaterialKind.OLIGO,
                              source=KIT_GUIDE)
        primer2 = graph.input(name + '_primer2', 'Guide PCR Primer 2.1', MaterialKind.OLIGO,
                              source=KIT_GUIDE)
        pcr_enzyme = graph.input(name + '_pcr_enzyme', 'Guide Phusion polymerase',
                                 MaterialKind.CATALYST, source=KIT_GUIDE)
        amplified = graph.product(name + '_amplified', f'Amplified {label} library mixture',
                                  MaterialKind.MOLECULAR)
        graph.react(name + '_pcr', 'Amplify the selected library for the study’s 14 cycles',
                    StepKind.PCR, ((gel, InputRole.TEMPLATE), (primer1, InputRole.STRUCTURAL),
                                   (primer2, InputRole.STRUCTURAL), (pcr_enzyme, InputRole.CATALYST)),
                    (amplified,), geometry=PCRGeometry.unavailable(
                        precursor, reason='Native primer orders and binding sites remain open.'),
                    source=SOURCE + '; primer stock roles from ' + KIT_GUIDE)
        library = recover('_library', amplified, 'Guide MinElute recovery after PCR',
                          kind=MaterialKind.LIBRARY)
        graph.sequence(library, SequencingPlan(acquired_roles=('Read 1',),
            read_lengths={'Read 1': 36}, limitation='Separate GAII lane for each salt fraction.'))
        graph.mark_terminal(Terminal(balance.id, Disposition.UNRESOLVED,
                                     "Unallocated balance stays outside the library aliquot."))
    graph.mark_terminal(Terminal(retained.id, Disposition.UNRESOLVED, "Any final bead-retained material."))
    graph.add_source_item(SourceItem(
        "library", "Study-era IP-102-1001 adapter and primer assignments",
        "Sections 3.2 and 3.5 specify physical inputs and separate GAII libraries. The kit revision and full library geometry remain under review.",
    ))
    return graph


def render_page():
    graph = protocol_graph()
    workflows = [workflow_panel(workflow_from_protocol_graph(graph, name + "_library"))
                 for name, _ in FRACTIONS]
    return "".join((head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
                    info(SOURCE),
                    info(KIT_GUIDE),
                    info("Section 3.5 reports 36-base GAII sequencing in a separate lane per fraction."), '<p><a href="01_source_access.html">Research notes</a></p>',
                    *workflows, "</main>"))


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
