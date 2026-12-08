"""Schwalb et al. 2016 TT-seq molecular workflow."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

import illumina as il
import seqprimers as sp
from batch_ngs import seg
from chemdraw import Construct, Row, Scene, Segment, feature
from protocol_model import molecule, role
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import (InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            Disposition, StepKind, Terminal)

TITLE = "TT-seq — transient transcriptome sequencing"
NOTES = "01_tt-seq.html"
SOURCE = ('Defining paper: <a href="https://doi.org/10.1126/science.aad9841">'
          'Schwalb et al., <i>Science</i> (2016)</a>.')
CAPTURE_SOURCE = ('4sU capture method cited by the defining supplement: '
                  '<a href="https://doi.org/10.1261/rna.1136108">'
                  'Dölken et al., <i>RNA</i> (2008)</a>.')
KIT_SOURCE = ('NuGEN <a href="https://patents.google.com/patent/US20150299767A1/en">'
              'patent application US20150299767A1, Example 4</a>, for the Encore Whole Blood kit predecessor.')
KIT_WORKFLOW = ('<a href="https://catalog.takara-bio.co.jp/PDFS/inda-c.pdf">'
                'Takara Bio InDA-C product bulletin, p. 1</a>, Ovation Human Blood RNA-Seq '
                'Multiplex System workflow')
SUMMARY = ("A five-minute 4-thiouridine pulse marks newly made RNA. Fragmenting RNA before "
           "thiol capture makes only the newly synthesized pieces recoverable for sequencing.")
CAVEAT = ("The paper names the NuGEN Ovation Human Blood RNA-seq kit but does not print its "
          "adapter oligos. The Illumina-compatible library below is therefore an inferred "
          "run geometry. The supplement delegates 4sU purification to "
          '<a href="https://doi.org/10.1261/rna.1136108">Dölken et al. (2008)</a>, '
          "which specifies EZ-Link Biotin-HPDP, streptavidin capture and DTT release. "
          "The indicated single-stranded PCR input and adaptor cleavage are inferred from the named kit family. " + KIT_SOURCE)

FINAL_LIBRARY = Construct([
    # Single-index adapter: P5 and the Read 1 arm are one oligo, so their shared ACAC
    # occurs once (canonical universal adapter, illumina.TRUSEQ_P5_FULL).
    seg("P5", il.TRUSEQ_P5_FULL[:-len(il.TRUSEQ_READ1)], "p5", inferred=True),
    seg("Read 1 arm", il.TRUSEQ_READ1, "r1", inferred=True),
    seg("strand-specific cDNA from captured RNA", "X" * 38, placeholder=True),
    seg("dA junction", "A", inferred=True),
    seg("Index 1 / Read 2 arm", il.INDEX1_PRIMER, "r2", inferred=True),
    seg("six-base i7 index reverse complement", "I" * 6, "cbc",
        placeholder=True, inferred=True,
        feature=feature("sample_i7", "sample_index", "unknown")),
    seg("P7 reverse complement", il.P7_RC, "p7", inferred=True),
], name="inferred single-index TT-seq library")
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
if problems := sp.verify(FINAL_LIBRARY, SEQ_PRIMERS,
                         required_roles=tuple(p.role for p in SEQ_PRIMERS)):
    raise ValueError("TT-seq final library: " + "; ".join(problems))

FINAL_CAPTION = ("INFERRED — Illumina-compatible paired-end, six-base single-index geometry; "
                 "the defining supplement reports paired 50-base reads plus a six-base barcode.")
SEQUENCING_INTRO = ("The inferred standard primer sites show how the named HiSeq run enters the "
                    "captured cDNA. Adapter bases are not asserted as NuGEN kit disclosures.")


def sections():
    return [
        ("Pulse-label nascent RNA", [
            Row(chunks=[("pre-existing RNA     --------------------------", None, False)]),
            Row(chunks=[("new RNA (5 min)      ----4sU---------4sU-------", "umi", False)]),
        ], "Cells receive 500 µM 4sU for five minutes; labelled spike-ins are added during extraction."),
        ("Fragment before selection", [
            Row(chunks=[("long labelled RNA -- BioRuptor 30 s ON / 30 s OFF --> shorter labelled RNA pieces", None, False)]),
        ], "Fragmentation precedes labelled-RNA purification; that ordering is the distinguishing TT-seq step."),
        ("Biotinylate and capture labelled pieces", [
            Row(chunks=[("RNA—4sU  + EZ-Link Biotin-HPDP  ->  RNA—4sU—biotin", "umi", False)]),
            Row(chunks=[("RNA—4sU—biotin  -> streptavidin capture -> DTT elution", None, False)]),
        ], "The cited Dölken method describes magnetic column capture, a distinct unbound-RNA fraction and DTT release."),
        ("INFERRED — convert captured RNA to the sequencing library", [
            Row(chunks=[("DNase treatment -> strand-specific NuGEN Ovation library preparation -> paired-end library", None, True)]),
        ], "The defining supplement delegates this construct-changing step to the commercial kit."),
    ]


def pcr_input_scene(retained_parts, *, after_indac=False, extended_probe=False):
    scene = Scene()
    scene.strand("retained cDNA", retained_parts,
                 label="INFERRED — retained strand before library PCR")
    if extended_probe:
        scene.strand("probe target", [
            Segment("Unresolved adaptor site", "X" * 8, placeholder=True, inferred=True),
            role("probe-targeted cDNA", inferred=True),
        ], label="INFERRED — affected cDNA with a local adaptor duplex")
        scene.anneal("extended probe", [
            Segment("Complementary adaptor site", "x" * 8, placeholder=True, inferred=True),
        ], to="probe target", pair=("Complementary adaptor site", "Unresolved adaptor site"),
            label="INFERRED — adaptor-contact portion of the extended probe")
        scene.note("extended probe", "Drawn span is schematic. Native sequence, length "
                   "and full probe register remain unresolved.")
    if after_indac:
        scene.strand("probe target after cleavage", [
            role("remaining adapter-derived region", inferred=True),
            role("probe-targeted cDNA", inferred=True),
        ], label="INFERRED — target with one PCR adapter disabled")
        scene.strand("cleaved adapter material", [
            role("released adapter-derived fragment", inferred=True),
        ], label="INFERRED — cleavage products remain in the reaction")
    return scene


def cdna_duplex_view():
    view = Scene()
    view.strand('first cDNA strand', [seg('insert interval', 'X' * 12, placeholder=True)],
                label='First cDNA strand, representative interior')
    view.anneal('marked second strand',
                [seg('insert complement', 'x' * 12, placeholder=True)],
                to='first cDNA strand', pair=('insert complement', 'insert interval'),
                label='INFERRED — analogue-bearing second strand')
    return view


def _capture_cleanup(graph, substrate, key, label, reagent, retained, reject):
    selection = graph.input(key + "_selection", reagent, MaterialKind.SELECTION,
                            source=CAPTURE_SOURCE)
    recovered = graph.product(key + "_recovered", retained, MaterialKind.MOLECULAR)
    waste = graph.product(key + "_reject", reject, MaterialKind.WASTE)
    graph.react(key, label, StepKind.CLEANUP,
                ((substrate, InputRole.TEMPLATE), (selection, InputRole.SELECTION)),
                (recovered, waste), changes_molecule=False, source=CAPTURE_SOURCE)
    graph.discard(waste, "Physically separated in the cited purification method.")
    graph.declare_reviewed_scope((key, selection.id), CAPTURE_SOURCE)
    return recovered


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority=SOURCE)
    culture = graph.input("cell_culture", "K562 culture before the pulse", MaterialKind.BIOLOGICAL,
                          primary=True)
    cells = graph.product("cells", "Cells with their endogenous transcription machinery",
                          MaterialKind.BIOLOGICAL)
    rnap = graph.product("rna_polymerase", "Endogenous RNA polymerases in those cells",
                         MaterialKind.CATALYST)
    graph.react("cellular_transcription_roles", "Identify cellular and polymerase roles of the culture",
                StepKind.GENERIC, ((culture, InputRole.TEMPLATE),), (cells, rnap),
                changes_molecule=False)
    pulse_state = Scene()
    pulse_state.strand("labelled", [role("cellular RNA with nucleotide incorporation during the pulse")],
                       label="Cellular RNA carrying 4sU")
    pulse_state.strand("unlabelled", [role("cellular RNA with no pulse-incorporated label")],
                       label="Cellular RNA without 4sU")
    s4u=graph.input("s4u","Culture medium with 4-thiouridine", MaterialKind.CONDITION)
    labelled=graph.product("labelled_rna","Pulsed cells containing labelled and unlabelled RNA",
                           MaterialKind.BIOLOGICAL, state=pulse_state)
    graph.react("pulse_label","Transcribe RNA during the five-minute 4sU pulse",
                StepKind.TRANSCRIPTION,
                ((cells,InputRole.TEMPLATE),(s4u,InputRole.CONDITION),
                 (rnap,InputRole.CATALYST)),(labelled,))
    harvest_condition = graph.input("harvest_spin", "Centrifugation after the 4sU pulse",
                                    MaterialKind.CONDITION)
    harvested = graph.product("harvested_cells", "Collected pulse-labelled cells",
                              MaterialKind.BIOLOGICAL, state=labelled.state)
    spent_medium = graph.product("spent_medium", "Medium separated at cell harvest",
                                 MaterialKind.WASTE)
    graph.react("harvest", "Harvest pulse-labelled cells by centrifugation",
                StepKind.CLEANUP, ((labelled, InputRole.TEMPLATE),
                                   (harvest_condition, InputRole.CONDITION)),
                (harvested, spent_medium), changes_molecule=False)
    graph.discard(spent_medium, "Separated from the harvested cells before extraction.")
    trizol = graph.input("trizol", "TRIzol extraction reagent", MaterialKind.CONDITION)
    ercc_source = ("Schwalb et al., Supplementary Methods, RNA spike-in mix preparation; "
                   "ERCC92.fa ERCC-00145 / DQ875386; Michel 2016, Tables 5–6 Spike 5")
    ercc_control = (
        role("Upstream ERCC RNA"),
        Segment("ERCC-00145 internal RNA window", "CGUUUCAUCAUUCGGCGUGCG"),
        role("Downstream ERCC RNA"),
    )
    spike_state = molecule("Unlabelled ERCC-00145 in the added control mix", ercc_control)
    spike = graph.input(
        "rna_spike_ins", "Defined mixture of three labelled and three unlabelled ERCC RNA controls",
        MaterialKind.MOLECULAR, state=spike_state, source=ercc_source,
    )
    recovered_state = Scene()
    for name, strand in harvested.state.strands.items():
        recovered_state.strand(name, strand.segs, label=strand.label)
    recovered_state.strand("labelled_ercc", [role("labelled ERCC RNA prepared separately by IVT")],
                           label="Independent labelled ERCC controls")
    recovered_state.strand("ERCC-00145", ercc_control, label="Independent unlabelled ERCC-00145 control")
    recovered_state.strand("other_unlabelled_ercc", [role("Other unlabelled ERCC RNA prepared separately by IVT")],
                           label="Other independent unlabelled ERCC controls")
    extracted = graph.product("extracted_rna", "Purified total RNA and carried spike-in controls",
                              MaterialKind.MOLECULAR, state=recovered_state)
    extraction_residue = graph.product("extraction_residue", "Nonretained extraction material",
                                       MaterialKind.WASTE)
    graph.react("extract_rna", "Extract RNA with TRIzol and add the spike-in mixture",
                StepKind.EXTRACTION,
                ((harvested, InputRole.TEMPLATE), (trizol, InputRole.CONDITION),
                 (spike, InputRole.SPIKE_IN)), (extracted, extraction_residue))
    graph.discard(extraction_residue, "Material outside the retained RNA fraction.")
    to_fragment = graph.product("to_fragment", "Total RNA portion assigned to fragmentation",
                                MaterialKind.MOLECULAR, state=extracted.state)
    unfragmented = graph.product("unfragmented_input", "Separate unfragmented RNA portion",
                                 MaterialKind.MOLECULAR, state=extracted.state)
    graph.react("split_rna", "Divide the purified RNA into two portions", StepKind.SPLIT,
                ((extracted, InputRole.TEMPLATE),), (to_fragment, unfragmented), changes_molecule=False)
    graph.mark_terminal(Terminal(
        unfragmented.id, Disposition.UNRESOLVED,
        "Separate comparator preparation outside the selected fragmented TT-seq route.",
    ))
    sonication=graph.input("fragmentation_condition","BioRuptor fragmentation condition",
                           MaterialKind.CONDITION)
    labelled_fragment = (role("upstream RNA"), role("4sU"), role("downstream RNA"))
    fragments = Scene()
    fragments.strand("labelled", labelled_fragment, label="Example fragment carrying 4sU")
    fragments.strand("unlabelled", (role("RNA fragment without 4sU"),))
    fragmented=graph.product("fragmented","Fragmented total RNA with labelled and unlabelled molecules",
                             MaterialKind.MOLECULAR, state=fragments)
    graph.react("fragment","Fragment RNA before selection",StepKind.FRAGMENTATION,
                ((to_fragment,InputRole.TEMPLATE),(sonication,InputRole.CONDITION)),
                (fragmented,))
    biotin=graph.input("biotin_reagent","EZ-Link Biotin-HPDP",
                       MaterialKind.CONDITION,source=CAPTURE_SOURCE)
    tagged = Scene()
    tagged.strand("labelled", labelled_fragment, label="Biotinylated pulse-labelled RNA")
    tagged.mark("labelled", "4sU", "Disulfide-linked biotin")
    tagged.strand("unlabelled", (role("RNA fragment without 4sU"),))
    biotinylated=graph.product("biotinylated","biotinylated 4sU-containing RNA pieces",
                               MaterialKind.MOLECULAR, state=tagged)
    graph.react("biotinylate","Covalently biotinylate 4sU thiols",
                StepKind.CHEMICAL_CONVERSION,
                ((fragmented,InputRole.TEMPLATE),(biotin,InputRole.CONDITION)),
                (biotinylated,))
    aqueous = _capture_cleanup(
        graph, biotinylated, "extract_biotin", "Extract excess biotin reagent",
        "Chloroform/isoamyl alcohol and phase-lock gel",
        "Aqueous RNA fraction", "Separated extraction fraction"
    )
    recovered = _capture_cleanup(
        graph, aqueous, "recover_biotinylated_rna", "Precipitate, wash and resuspend extracted RNA",
        "NaCl and isopropanol precipitation, followed by ethanol wash",
        "Resuspended RNA for streptavidin capture", "Precipitation supernatant and wash"
    )
    heat = graph.input("capture_heat", "65 °C denaturation followed by cooling on ice",
                       MaterialKind.CONDITION, source=CAPTURE_SOURCE)
    denatured = graph.product("capture_denatured", "Heat-treated RNA before bead incubation",
                               MaterialKind.MOLECULAR)
    graph.react("prepare_capture", "Denature RNA and cool it before adding beads",
                StepKind.THERMAL_TREATMENT,
                ((recovered, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (denatured,), source=CAPTURE_SOURCE)
    streptavidin = graph.input("streptavidin", "µMACS streptavidin beads",
                              MaterialKind.MOLECULAR, source=CAPTURE_SOURCE)
    binding_mix = graph.product("capture_binding_mix", "Beads incubated with biotinylated and unbound RNA",
                                MaterialKind.MOLECULAR)
    graph.react("bind_streptavidin", "Incubate biotinylated RNA with streptavidin beads", StepKind.BINDING,
                ((denatured, InputRole.TEMPLATE), (streptavidin, InputRole.STRUCTURAL)),
                (binding_mix,), source=CAPTURE_SOURCE)
    column = graph.input("capture_column", "µMACS magnetic column",
                         MaterialKind.SELECTION, source=CAPTURE_SOURCE)
    wash_buffer = graph.input("capture_wash_buffer", "Dölken wash buffer, first warm then room temperature",
                              MaterialKind.CONDITION, source=CAPTURE_SOURCE)
    captured_view = Scene()
    captured_view.strand("labelled", labelled_fragment, label="Retained RNA on streptavidin beads")
    captured_view.mark("labelled", "4sU", "Biotin bound to streptavidin")
    captured = graph.product("captured", "Washed column-retained bead fraction",
                             MaterialKind.MOLECULAR, state=captured_view)
    early_washes = graph.product("unlabelled", "Early wash fraction enriched in unbound RNA",
                                  MaterialKind.MOLECULAR)
    later_washes = graph.product("later_capture_washes", "Remaining separated column washes",
                                  MaterialKind.WASTE)
    graph.react("capture", "Retain the beads magnetically and wash the column",
                StepKind.AFFINITY_CAPTURE,
                ((binding_mix, InputRole.TEMPLATE), (column, InputRole.SELECTION),
                 (wash_buffer, InputRole.CONDITION)), (captured, early_washes, later_washes),
                source=CAPTURE_SOURCE)
    graph.mark_terminal(Terminal(
        early_washes.id, Disposition.UNRESOLVED,
        "Dölken collects the first two washes for an unbound RNA preparation. TT-seq reports "
        "libraries from the labelled and total RNA portions. Its use of this wash fraction remains open.",
    ))
    graph.discard(later_washes, "Separated washes outside the inherited labelled RNA route.")
    dtt = graph.input("dtt", "DTT elution reagent", MaterialKind.CONDITION, source=CAPTURE_SOURCE)
    eluted_view = Scene()
    eluted_view.strand("labelled", labelled_fragment, label="Released 4sU-containing RNA")
    eluted = graph.product("eluted", "Released 4sU-labelled RNA from the two DTT elutions",
                           MaterialKind.MOLECULAR, state=eluted_view)
    residual_beads = graph.product("post_elution_beads", "Column beads and possible unreleased material",
                                   MaterialKind.MOLECULAR)
    graph.react("release", "Release captured RNA by reducing the disulfide linkage with DTT",
                StepKind.CHEMICAL_CONVERSION,
                ((captured, InputRole.TEMPLATE), (dtt, InputRole.CONDITION)),
                (eluted, residual_beads), source=CAPTURE_SOURCE)
    graph.mark_terminal(Terminal(residual_beads.id, Disposition.UNRESOLVED,
                                "The recovered eluates proceed to RNA purification. "
                                "The study fate of the retained column fraction remains open."))
    graph.declare_reviewed_scope((
        "capture_heat", "prepare_capture", "streptavidin", "bind_streptavidin", "capture_column",
        "capture_wash_buffer", "capture", "dtt", "release",
    ), CAPTURE_SOURCE)
    purified = _capture_cleanup(
        graph, eluted, "purify_captured_rna", "Recover released RNA on RNeasy MinElute columns",
        "RNeasy MinElute spin column", "Purified labelled RNA for DNase treatment",
        "Separated column fractions"
    )
    dnase=graph.input("turbo_dnase","2 U Turbo DNase",MaterialKind.CATALYST,source=SOURCE)
    dnase_treated=graph.product("dnase_treated","Labelled RNA in the DNase-treated mixture",
                                MaterialKind.MOLECULAR)
    graph.react("dnase","Treat purified labelled RNA with Turbo DNase",StepKind.DIGESTION,
                ((purified,InputRole.TEMPLATE),(dnase,InputRole.CATALYST)),
                (dnase_treated,))
    # The supplement names no separation between digestion and library preparation.
    rt_primer=graph.input("rt_primer","NuGEN strand-specific RT primer",MaterialKind.OLIGO,
                          inferred=True,source=SOURCE+" (kit oligo unverified in checked sources)")
    rt=graph.input("reverse_transcriptase","NuGEN reverse transcriptase",
                   MaterialKind.CATALYST)
    cdna=graph.product("cdna","strand-specific cDNA from captured RNA",
                       MaterialKind.MOLECULAR,inferred=True,
                       source=SOURCE+" (commercial kit construct)")
    graph.react("reverse_transcribe","Convert captured RNA to strand-specific cDNA",
                StepKind.REVERSE_TRANSCRIPTION,
                ((dnase_treated,InputRole.TEMPLATE),(rt_primer,InputRole.STRUCTURAL),
                 (rt,InputRole.CATALYST)),(cdna,))
    second_strand_mix = graph.input(
        'second_strand_mix', 'Kit-family second-strand enzyme mixture', MaterialKind.CATALYST,
        inferred=True, source=KIT_SOURCE)
    analogue = graph.input('second_strand_analogue', 'Nucleotide analogue in second-strand synthesis',
                          MaterialKind.MOLECULAR, inferred=True, source=KIT_SOURCE)
    duplex = graph.product('second_strand_cdna', 'cDNA duplex with analogue in its second strand',
                           MaterialKind.MOLECULAR, state=cdna_duplex_view(),
                           inferred=True, source=KIT_SOURCE)
    graph.react('second_strand', 'INFERRED — synthesize the analogue-marked cDNA strand',
                StepKind.EXTENSION, ((cdna, InputRole.TEMPLATE),
                                     (second_strand_mix, InputRole.CATALYST),
                                     (analogue, InputRole.STRUCTURAL)),
                (duplex,), source=KIT_SOURCE)
    shearing = graph.input('kit_cdna_shearing', 'Covaris cDNA fragmentation in the kit-family workflow',
                           MaterialKind.CONDITION, inferred=True, source=KIT_WORKFLOW)
    fragmented = graph.product('kit_fragmented_cdna', 'Representative fragmented cDNA duplex interval',
                               MaterialKind.MOLECULAR, state=duplex.state, inferred=True)
    graph.react('kit_fragment_cdna', 'INFERRED — fragment the double-stranded cDNA',
                StepKind.FRAGMENTATION, ((duplex, InputRole.TEMPLATE), (shearing, InputRole.CONDITION)),
                (fragmented,), source=KIT_WORKFLOW)
    end_mix = graph.input('kit_end_repair_mix', 'Kit-family end-repair reagents; composition unassigned',
                          MaterialKind.CATALYST, inferred=True, source=KIT_WORKFLOW)
    repaired = graph.product('kit_ligation_input', 'End-repaired cDNA for adaptor ligation',
                             MaterialKind.MOLECULAR, state=fragmented.state, inferred=True)
    graph.react('kit_repair_cdna', 'INFERRED — end-repair the fragmented cDNA',
                StepKind.END_REPAIR, ((fragmented, InputRole.TEMPLATE), (end_mix, InputRole.CATALYST)),
                (repaired,), source=KIT_WORKFLOW)
    graph.declare_reviewed_scope((shearing.id, end_mix.id, 'kit_fragment_cdna', 'kit_repair_cdna'),
                                 KIT_WORKFLOW)
    donor = Scene()
    donor_body = seg('adapter duplex interior', 'X' * 12, placeholder=True, inferred=True)
    donor_partner = seg('complementary adapter interior', 'x' * 12, placeholder=True, inferred=True)
    donor.strand('adapter lineage', [donor_body],
                 label='INFERRED — kit-family analogue-bearing adapter strand')
    donor.anneal('opposite lineage', [donor_partner], to='adapter lineage',
                 pair=(donor_partner.name, donor_body.name),
                 label='INFERRED — complementary interior of the duplex adapter')
    donor.note('opposite lineage', 'The paired region excludes reactive termini. The historical '
               'study adapter sequence, dangling ends and junctions are unassigned.')
    adapter = graph.input('adapter', 'Kit-family duplex adaptors with one analogue-bearing strand',
                          MaterialKind.ADAPTER, state=donor, inferred=True, source=KIT_SOURCE)
    ligase = graph.input('adapter_ligase', 'Kit-family adaptor ligation enzyme',
                         MaterialKind.CATALYST, inferred=True, source=KIT_SOURCE)
    adapted_view = Scene()
    retained = repaired.state.strands['first cDNA strand']
    marked = repaired.state.strands['marked second strand']
    first_arm = role('5′ adapter-derived region', inferred=True)
    last_arm = role('3′ adapter-derived region', inferred=True)
    analogue5 = role('5′ analogue-bearing adapter region', inferred=True)
    analogue3 = role('3′ analogue-bearing adapter region', inferred=True)
    adapted_view.strand('first cDNA strand', (first_arm, *retained.segs, last_arm),
                        label='INFERRED — retained cDNA with both adapter regions')
    adapted_view.anneal('marked second strand', (analogue5, *marked.segs, analogue3),
                         to='first cDNA strand', pair=(marked.segs[0].name, retained.segs[0].name),
                         unpaired=(analogue5.name, analogue3.name),
                         label='INFERRED — marked cDNA and analogue-bearing adapter regions')
    adapted_view.note('marked second strand', 'Analogue-bearing strand and adaptors; native junctions open.')
    adapted_view.strand('possible reaction companions',
                         [role('Unligated adapters and other ligation products; recovery unassigned')],
                         label='Other classes in the same ligation mixture')
    adapted = graph.product('adapted', 'Ligation mixture showing adaptor-bearing cDNA and possible companions',
                            MaterialKind.MOLECULAR, state=adapted_view, inferred=True, source=KIT_SOURCE)
    graph.react('attach_adapter', 'INFERRED — ligate the analogue-marked duplex adaptors',
                StepKind.LIGATION, ((repaired, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                                    (ligase, InputRole.CATALYST)), (adapted,),
                geometry=AdapterLigationGeometry.unavailable(
                    'The kit family ligates duplex adaptors. Exact study-era junction geometry '
                    'and ligating ends remain unresolved.', repaired.state, adapter.state), source=KIT_SOURCE)
    fill_polymerase = graph.input('adapter_fill_polymerase', 'Polymerase for kit-family adaptor fill-in',
                                  MaterialKind.CATALYST, inferred=True, source=KIT_SOURCE)
    filled = graph.product('filled_adapters', 'Ligation preparation after reference fill-in',
                           MaterialKind.MOLECULAR, state=adapted.state, inferred=True, source=KIT_SOURCE)
    graph.react('fill_adapters', 'INFERRED — fill in ligated adaptor regions in the carried preparation',
                StepKind.EXTENSION, ((adapted, InputRole.TEMPLATE),
                                     (fill_polymerase, InputRole.CATALYST)),
                (filled,), source=KIT_SOURCE)
    selector = graph.input('strand_selection_mix', 'Ovation strand-selection mix',
                           MaterialKind.CATALYST, inferred=True, source=KIT_SOURCE)
    retained_parts = filled.state.strands['first cDNA strand'].segs
    stranded = graph.product('selected_cdna',
                             'Adaptor-bearing first-strand cDNA and strand-cleavage products',
                             MaterialKind.MOLECULAR, state=pcr_input_scene(retained_parts), inferred=True,
                             source=KIT_SOURCE)
    graph.react('select_strand', 'INFERRED — cleave the analogue-bearing strand and adaptor arms',
                StepKind.DIGESTION, ((filled, InputRole.TEMPLATE), (selector, InputRole.CATALYST)),
                (stranded,), source=KIT_SOURCE)
    probes = graph.input('indac_probes', 'Kit-family insert-targeting probe mixture',
                        MaterialKind.OLIGO, inferred=True, source=KIT_SOURCE)
    primed = graph.product('indac_primed', 'Mixture with bound probes on compatible cDNA targets',
                           MaterialKind.MOLECULAR, state=stranded.state, inferred=True, source=KIT_SOURCE)
    graph.react('indac_hybridization', 'INFERRED — anneal probes to complementary inserts',
                StepKind.HYBRIDIZATION, ((stranded, InputRole.TEMPLATE),
                                         (probes, InputRole.STRUCTURAL)), (primed,),
                source=KIT_SOURCE)
    extender = graph.input('indac_polymerase', 'Insert-dependent adaptor cleavage polymerase',
                           MaterialKind.CATALYST, inferred=True, source=KIT_SOURCE)
    paired = graph.product('indac_duplex_adaptors', 'Probe extension makes the contacted '
                           'adaptor sites double-stranded in compatible targets',
                           MaterialKind.MOLECULAR, state=pcr_input_scene(
                               primed.state.strands["retained cDNA"].segs, extended_probe=True),
                           inferred=True, source=KIT_SOURCE)
    graph.react('indac_extension', 'INFERRED — extend bound probes into adjacent adaptors',
                StepKind.EXTENSION, ((primed, InputRole.TEMPLATE), (extender, InputRole.CATALYST)),
                (paired,), source=KIT_SOURCE)
    nuclease = graph.input('indac_nuclease', 'Restriction enzyme for duplex adaptor-site cleavage',
                           MaterialKind.CATALYST, inferred=True, source=KIT_SOURCE)
    selected = graph.product('indac_pcr_input', 'Adaptor-bearing cDNA and cleavage products '
                             'carried into PCR', MaterialKind.MOLECULAR, state=pcr_input_scene(
                                 paired.state.strands["retained cDNA"].segs, after_indac=True),
                             inferred=True, source=KIT_SOURCE)
    graph.react('indac_cleavage', 'INFERRED — cut the duplex adaptor sites on affected molecules',
                StepKind.DIGESTION, ((paired, InputRole.TEMPLATE), (nuclease, InputRole.CATALYST)),
                (selected,), source=KIT_SOURCE)
    fwd=graph.input("pcr_forward","NuGEN PCR forward primer",MaterialKind.OLIGO,
                    inferred=True,source=SOURCE+" (kit oligo unverified in checked sources)")
    rev=graph.input("pcr_reverse","NuGEN PCR reverse primer",MaterialKind.OLIGO,
                    inferred=True,source=SOURCE+" (kit oligo unverified in checked sources)")
    polymerase=graph.input("pcr_polymerase","library PCR polymerase",MaterialKind.CATALYST)
    eligible_parts = selected.state.strands["retained cDNA"].segs
    eligible_duplex = Scene.duplex(
        list(eligible_parts), label="INFERRED — amplified class from eligible adaptor-bearing cDNA",
        unpaired=tuple(part.name + "'" for part in eligible_parts if part.is_role_token()),
    )
    eligible_duplex.note("top", "Both adaptor regions are retained; native primer sites remain open.")
    amplified=graph.product("library_amplicons",FINAL_LIBRARY.name,MaterialKind.MOLECULAR,
                          state=eligible_duplex,inferred=True, source=KIT_SOURCE)
    graph.react("library_pcr","Amplify the retained adapter-bearing cDNA",StepKind.PCR,
                ((selected,InputRole.TEMPLATE),(fwd,InputRole.STRUCTURAL),
                 (rev,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST)),
                (amplified,),geometry=PCRGeometry.unavailable(
                    selected.state, reason="The representative PCR input is the adapter-bearing material after "
                                           "kit-family depletion. The study names the Ovation Human Blood kit but "
                                           "does not assign its revision, primer orders or founding contacts."))
    assay = graph.product('library_quantification_aliquot', 'Library material for comparative quantification',
                          MaterialKind.QC, state=amplified.state, inferred=True)
    stock = graph.product('retained_library_stock', 'Library retained for HiSeq 1500',
                            MaterialKind.LIBRARY, state=amplified.state, inferred=True)
    graph.react('allocate_library_quantification',
                'INFERRED — allocate library for the kit-family quantification check',
                StepKind.SPLIT, ((amplified, InputRole.TEMPLATE),), (assay, stock),
                changes_molecule=False, source=KIT_SOURCE)
    graph.mark_terminal(Terminal(assay.id, Disposition.QC,
        'NuGEN Example 4 quantifies the library before flow-cell application. The TT-seq study '
        'does not establish the assay method or aliquot volume.'))
    acquisition_source = "Schwalb et al. 2016, supplementary Methods, aad9841-Schwalb-SM.pdf pp. 2–3"
    hiseq = graph.input('hiseq_1500', 'Illumina HiSeq 1500', MaterialKind.CONDITION,
                        source=acquisition_source)
    load_input = graph.product('library_loading_input', 'Library contribution for acquisition',
                               MaterialKind.MOLECULAR, state=stock.state)
    rest = graph.product('library_stock_remainder', 'Any library stock outside the loading contribution',
                         MaterialKind.LIBRARY, state=stock.state)
    graph.react('allocate_library_load', 'Select the library contribution for the HiSeq run',
                StepKind.SPLIT, ((stock, InputRole.TEMPLATE),), (load_input, rest),
                changes_molecule=False, source=acquisition_source)
    graph.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                                 'The original does not assign a remaining amount or fate.'))
    library = graph.product('library', 'Retained library presented for sequencing',
                            MaterialKind.LIBRARY, state=load_input.state)
    graph.react('load_library', 'Present the retained library for paired-end and index acquisition',
                StepKind.GENERIC, ((load_input, InputRole.TEMPLATE), (hiseq, InputRole.CONDITION)),
                (library,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((hiseq.id, 'allocate_library_load', 'load_library'), acquisition_source)
    graph.sequence(library,SequencingPlan(library=FINAL_LIBRARY,
                                          primers=tuple(SEQ_PRIMERS),
                                          acquired_roles=("Read 1", "Index 1 (i7)", "Read 2"),
                                          read_lengths={"Read 1": 50, "Index 1 (i7)": 6, "Read 2": 50},
                                          read_uses={"Read 1": "include", "Index 1 (i7)": "demultiplex",
                                                     "Read 2": "include"},
                                          limitation=("Published TT-seq supplement names HiSeq 1500. "
                                                      "Four matched K562 TT-seq runs average 50 and two "
                                                      "average 100 deposited bases per paired spot. "
                                                      "The archive does not resolve per-arm lengths.")))
    graph.declare_reviewed_scope((
        "cell_culture","cellular_transcription_roles","cells","s4u","rna_polymerase","pulse_label","harvest_spin","harvest","trizol","rna_spike_ins","extract_rna",
        "split_rna","fragmentation_condition",
        "fragment","biotin_reagent","biotinylate","turbo_dnase","dnase",
        "rt_primer","reverse_transcriptase","reverse_transcribe","pcr_forward","pcr_reverse","pcr_polymerase",
        "library_pcr","library"),SOURCE)
    graph.declare_reviewed_scope((
        'second_strand_mix', 'second_strand_analogue', 'second_strand', 'adapter',
        'adapter_ligase', 'attach_adapter', 'adapter_fill_polymerase', 'fill_adapters',
        'strand_selection_mix', 'select_strand',
        'indac_probes', 'indac_hybridization', 'indac_polymerase', 'indac_extension',
        'indac_nuclease', 'indac_cleavage', 'allocate_library_quantification'), KIT_SOURCE)
    return graph.require_publishable()
