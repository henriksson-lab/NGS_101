"""Protocol-owned source, molecular workflow and reaction graph for PHAGE-ATAC.

Source authority: Fiskin et al., Nat. Biotechnol. 40, 374 (2022), version of record
(Methods: cloning of PAC-tagged phagemids, PHAGE-ATAC, PDT library preparation and
sequencing) and published Supplementary Table 1 (MOESM1).  The bioRxiv preprint
(10.1101/2020.10.01.322420) is superseded and supplies no active claims.

The scATAC library follows "the Chromium Single Cell ATAC Solution protocol" (Methods).
Its gel-bead oligo, SI-PCR Primer B and i7 sample-index primer are standard 10x parts:
the shared constructors below come from the repository's Chromium Single Cell ATAC v1
module (CG000168 Rev A), used here as inferred standard vendor chemistry with the kit
named (user rule 2026-12-20).  No PHAGE-ATAC-specific claim is taken from that module.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "10x-chromium-single-cell-atac" / "tools"))

import chromium_atac as tenx  # standard 10x ATAC v1 parts; scope in the module docstring
import nextera as nx
import illumina as il
from chemdraw import Construct, Scene, Segment, feature, revcomp
from extended_protocols import Definition
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceItem,
                            SourceCoverage, StepKind, Terminal)

DEFINITION = Definition(
    'PHAGE-ATAC', '10.1038/s41587-021-01065-5', 'Fiskin et al., Nature Biotechnology (2022)',
    'Nanobody-displaying phagemids carry a 10x-compatible PAC tag so one droplet barcode '
    'joins phage-derived tags to ATAC fragments and mitochondrial DNA.',
    'Separate phage-derived-tag (PDT) and ATAC libraries share the 10x cell barcode.',
    '01_phage_atac.html')
TITLE = DEFINITION.title
NOTES = DEFINITION.notes
PAPER = f'https://doi.org/{DEFINITION.doi}'
VENDOR = ('Chromium Single Cell ATAC Solution protocol named in the Methods; standard parts drawn '
          'from 10x CG000168 Rev A (Chromium Single Cell ATAC v1) as inferred')

# Published Supplementary Table 1 (MOESM1), 5'->3', no modifications.
EF147 = "AATGATACGGCGACCACCGAGA"
EF91 = "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAGGATACCGCGGTGTATTATTGC"
EF77 = "GTGTCTGCAGGAAGAGCTGCTGTCTCTTATACACATCTGACGCTGCCGACGAGCTACCCGTACGACGTTCCG"
EF79 = "AACAGTCTGAAGCCGGAGGATACCGCGGTGTATTATTGCAATGTCAACGTGGGGTTT"
HANDLE = EF91[len(nx.S7) + len(nx.ME):]          # FR3 PCR handle introduced by EF79
# The PAC tag is Nextera Read 1 inserted antisense to the Nb-p3 reading frame (EF77).
PAC_SENSE = nx.ME_RC + nx.S5_RC
HA_ARM = EF77[EF77.index(PAC_SENSE) + len(PAC_SENSE):]
if (EF91 != nx.S7 + nx.ME + HANDLE or HANDLE not in EF79 or PAC_SENSE not in EF77
        or EF147 != tenx.SI_PCR_PRIMER_B):
    raise ValueError("Supplementary Table 1 oligos no longer match the PHAGE-ATAC model")

PHAGE_CLONE = feature("phage_clone", "feature_barcode", "unknown",
                      note="Nanobody CDR3 region identifying the phage clone (Supplementary Table 4).")


def phagemid_strand() -> Construct:
    """Sense strand of the PAC-tagged phagemid around the PDT amplicon, 5'->3'."""
    return Construct([
        Segment("FR3 PCR handle", HANDLE, "r2"),
        Segment("Nb CDR3", "XXXXXXXXXX", placeholder=True, feature=PHAGE_CLONE,
                note="Clone-specific CDR3 immediately after the FR3 handle; length varies by clone."),
        Segment("FR4 and cloning junction", "XXXXXXXX", placeholder=True,
                note="Nanobody FR4 and the junction to the PAC tag; sequence depends on the construct."),
        Segment("PAC tag (antisense Nextera Read 1)", PAC_SENSE, "s5"),
        Segment("HA-tag coding arm", HA_ARM),
    ], name="PAC-tagged phagemid strand")


def single(construct: Construct, label: str | None = None) -> Scene:
    return tenx.single_strand_scene(Construct(list(construct), name=label or construct.name))


def pdt_library() -> Construct:
    return Construct([
        *tenx.bead_oligo(), Segment("Nextera mosaic end", nx.ME, "me"),
        Segment("FR4 and cloning junction (antisense)", "XXXXXXXX", placeholder=True),
        Segment("Nb CDR3 (antisense)", "XXXXXXXXXX", placeholder=True, feature=PHAGE_CLONE),
        Segment("FR3 handle reverse complement", revcomp(HANDLE), "r2"),
        Segment("EF91 mosaic end reverse complement", nx.ME_RC, "me"),
        Segment("s7 reverse complement", nx.S7_RC, "s7"),
        Segment("i7 sample index read", "N" * tenx.SAMPLE_INDEX_NT, "cbc", placeholder=True,
                feature=tenx.SAMPLE_INDEX),
        Segment("P7 reverse complement", il.P7_RC, "p7"),
    ], name="PHAGE-ATAC PDT library")


ATAC_LIBRARY = tenx.final_library()
PDT_LIBRARY = pdt_library()
READ_LENGTHS = {"Read 1": 34, "Index 2 (i5)": 16, "Read 2": 34}
ACQUIRED_ROLES = ("Read 1", "Index 2 (i5)", "Read 2")
PRIMERS = tuple(tenx.SEQ_PRIMERS)
LIMITATION = ('The Methods report paired 2 × 34 cycles on a NextSeq 550 High Output kit with '
              'CellRanger-ATAC mkfastq demultiplexing. The matched archive SRR12588803 stores R1, '
              'R2 and R3 fields of 34, 16 and 34 bases; the 16-base field is the cell barcode read. '
              'Index 1 cycles are not stated.')


def oligos():
    return ('EF147 PDT PCR — 5′-' + EF147 + '-3′',
            'EF91 PDT PCR — 5′-' + EF91 + '-3′')


def _stage(graph, key, template, primer_material, others, extension, state, label, source):
    """Record one primer extension; carry the co-present reagents forward."""
    product = extension.product(label)
    copied = graph.product(key + "_product", label, MaterialKind.MOLECULAR,
                           state=state(product), chemical_state=product, inferred=True)
    carried = tuple(graph.product(key + "_carried_" + material.id, material.label, material.kind,
                                  state=material.state, chemical_state=material.chemical_state,
                                  source=source)
                    for material in (primer_material, *others))
    graph.react(key, "INFERRED within PCR — " + label, StepKind.EXTENSION,
                ((template, InputRole.TEMPLATE), (primer_material, InputRole.STRUCTURAL),
                 *((m, InputRole.STRUCTURAL if m.kind is MaterialKind.OLIGO else InputRole.CATALYST)
                   for m in others)),
                (copied, *carried), geometry=extension, source=source,
                reason="Both primers and the polymerase are present in the same PCR tube.")
    return copied, carried


def protocol_graph() -> ProtocolGraph:
    d = DEFINITION
    source = (f"{d.citation}; doi:{d.doi}; Methods (PHAGE-ATAC, PDT library preparation, sequencing); "
              "published Supplementary Table 1")
    graph = ProtocolGraph(d.title, authority=source, representation="published_instance")
    reviewed: list[str] = []

    cells = graph.input("stained_cells", "PBMCs stained with nanobody-displaying phage, fixed and lysed",
                        MaterialKind.BIOLOGICAL, primary=True)
    stock = graph.input("atac_enzyme_stock", "10x ATAC Enzyme stock", MaterialKind.MOLECULAR, source=VENDOR)
    transposome = graph.product("transposome", "s5/s7 mosaic-end contribution of the stock",
                                MaterialKind.ADAPTER, source=VENDOR)
    tn5 = graph.product("tn5", "Catalytic contribution of the same stock", MaterialKind.CATALYST, source=VENDOR)
    graph.react("atac_enzyme_roles", "Identify adapter and catalyst roles of ATAC Enzyme",
                StepKind.GENERIC, ((stock, InputRole.TEMPLATE),), (transposome, tn5),
                changes_molecule=False, source=VENDOR)
    tagged = graph.product("tagged", "Tagmented accessible chromatin", MaterialKind.MOLECULAR,
                           state=tenx.transposed_scene(), inferred=True, source=VENDOR)
    phagemids = graph.product("cell_bound_phagemids", "Phagemid DNA carried by the bound phage",
                              MaterialKind.MOLECULAR, state=single(phagemid_strand()), inferred=True,
                              chemical_state=phagemid_strand())
    off = graph.product("off_products", "Same-adapter tagmentation products", MaterialKind.MOLECULAR,
                        inferred=True, source=VENDOR)
    graph.react("tagment", "Tagment accessible chromatin in the phage-stained cells",
                StepKind.TAGMENTATION,
                ((cells, InputRole.TEMPLATE), (transposome, InputRole.STRUCTURAL), (tn5, InputRole.CATALYST)),
                (tagged, phagemids, off), source=source)
    graph.mark_terminal(Terminal(off.id, Disposition.UNRESOLVED,
                                 "s5/s5 and s7/s7 fragments lack one of the two library ends."))
    droplets = graph.input("droplet_condition", "10x ATAC chip and Chromium controller", MaterialKind.CONDITION)
    occupied = graph.product("occupied", "Tagmented chromatin in a gel-bead droplet", MaterialKind.MOLECULAR,
                             state=tagged.state, inferred=True)
    occupied_phage = graph.product("occupied_phagemids", "Phagemid DNA in the same droplet",
                                   MaterialKind.MOLECULAR, state=phagemids.state,
                                   chemical_state=phagemids.chemical_state, inferred=True)
    empty = graph.product("empty_droplets", "Empty or multiply loaded droplets", MaterialKind.WASTE)
    graph.react("partition", "Co-encapsulate each cell with a barcoded gel bead", StepKind.PARTITION,
                ((tagged, InputRole.TEMPLATE), (phagemids, InputRole.TEMPLATE),
                 (droplets, InputRole.CONDITION)), (occupied, occupied_phage, empty),
                changes_molecule=False, source=source)
    graph.discard(empty, "Do not contain one interpretable cell and bead.")
    fill = graph.input("gem_barcoding_mix", "10x droplet barcoding and linear amplification mix",
                       MaterialKind.CATALYST, source=VENDOR)
    filled = graph.product("filled", "Gap-filled accessible-chromatin fragment", MaterialKind.MOLECULAR,
                           state=tenx.gap_filled_duplex(occupied.state), inferred=True)
    fill_carried = graph.product("gem_mix_carried", fill.label, fill.kind, source=VENDOR)
    graph.react("gap_fill", "INFERRED — fill both nine-base Tn5 gaps", StepKind.EXTENSION,
                ((occupied, InputRole.TEMPLATE), (fill, InputRole.CATALYST)), (filled, fill_carried),
                source=VENDOR)
    template = Construct(filled.state.strands["bottom"].segs, name="Exposed s7-bearing strand")
    exposed = graph.product("exposed_atac_strand", "Exposed s7-bearing chromatin strand", MaterialKind.MOLECULAR,
                            state=single(template), chemical_state=template, inferred=True)
    heat = graph.input("gem_denaturation", "Denaturation in the droplet incubation program", MaterialKind.CONDITION,
                       source=VENDOR)
    graph.react("denature", "Separate the filled duplex strands in the droplet", StepKind.THERMAL_TREATMENT,
                ((filled, InputRole.TEMPLATE), (heat, InputRole.CONDITION)), (exposed,), source=VENDOR,
                reason="The representative strand primed by the gel-bead oligo is drawn.")
    bead_state = Construct(tenx.bead_oligo(), name="10x gel-bead oligo")
    bead = graph.input("bead_primer", "P5 / cell-barcode / s5 gel-bead oligo", MaterialKind.OLIGO,
                       state=single(bead_state), chemical_state=bead_state, inferred=True, source=VENDOR)
    atac_copy_geometry = PrimerExtension(template, bead_state, len(nx.S5),
                                         "The bead s5 end pairs with the copied s5 complement.")
    atac_copy = atac_copy_geometry.product("Cell-barcoded chromatin copy")
    atac_barcoded = graph.product("atac_barcoded", "Cell-barcoded chromatin copy", MaterialKind.MOLECULAR,
                                  state=single(atac_copy), chemical_state=atac_copy, inferred=True)
    bead_left = graph.product("bead_primer_carried", bead.label, bead.kind, state=bead.state,
                              chemical_state=bead_state, source=VENDOR)
    mix_left = graph.product("gem_mix_left", fill.label, fill.kind, source=VENDOR)
    graph.react("barcode_atac", "Extend the gel-bead oligo through the chromatin fragment", StepKind.EXTENSION,
                ((exposed, InputRole.TEMPLATE), (bead, InputRole.STRUCTURAL),
                 (fill_carried, InputRole.CATALYST)), (atac_barcoded, bead_left, mix_left),
                geometry=atac_copy_geometry, source=VENDOR)
    pdt_copy_geometry = PrimerExtension(phagemid_strand(), bead_state, len(nx.S5),
                                        "The bead s5 end pairs with the PAC tag, as the Methods intend.")
    pdt_copy = pdt_copy_geometry.product("Cell-barcoded phagemid copy")
    pdt_barcoded = graph.product("pdt_barcoded", "Cell-barcoded phagemid copy", MaterialKind.MOLECULAR,
                                 state=single(pdt_copy), chemical_state=pdt_copy, inferred=True)
    graph.react("barcode_pdt", "Extend the same bead oligo from the PAC tag into the nanobody gene",
                StepKind.EXTENSION,
                ((occupied_phage, InputRole.TEMPLATE), (bead_left, InputRole.STRUCTURAL),
                 (mix_left, InputRole.CATALYST)), (pdt_barcoded,),
                geometry=pdt_copy_geometry, source=source)
    reviewed += ["stained_cells", "tagment", "partition", "barcode_pdt"]

    silane = graph.input("silane_beads", "MyOne SILANE beads", MaterialKind.SELECTION)
    atac_eluate = graph.product("atac_eluate", "Barcoded chromatin copies in the eluate", MaterialKind.MOLECULAR,
                                state=atac_barcoded.state, chemical_state=atac_copy, inferred=True)
    pdt_eluate = graph.product("pdt_eluate", "Barcoded phagemid copies in the same eluate", MaterialKind.MOLECULAR,
                               state=pdt_barcoded.state, chemical_state=pdt_copy, inferred=True)
    silane_waste = graph.product("silane_waste", "Broken-emulsion supernatant and washes", MaterialKind.WASTE)
    graph.react("silane_cleanup", "Break the emulsion and recover barcoded DNA on SILANE beads",
                StepKind.CLEANUP, ((atac_barcoded, InputRole.TEMPLATE), (pdt_barcoded, InputRole.TEMPLATE),
                                   (silane, InputRole.SELECTION)), (atac_eluate, pdt_eluate, silane_waste),
                source=source)
    graph.discard(silane_waste, "Removed from the bead-bound barcoded products.")
    atac_branch = graph.product("atac_branch", "Barcoded chromatin copies in the 35 µl ATAC aliquot",
                                MaterialKind.MOLECULAR, state=atac_eluate.state, chemical_state=atac_copy,
                                inferred=True)
    pdt_in_atac = graph.product("pdt_in_atac_aliquot", "Phagemid copies in the ATAC aliquot",
                                MaterialKind.MOLECULAR, state=pdt_eluate.state, inferred=True)
    protein_branch = graph.product("protein_branch", "Barcoded phagemid copies in the 5 µl PDT aliquot",
                                   MaterialKind.MOLECULAR, state=pdt_eluate.state, chemical_state=pdt_copy,
                                   inferred=True)
    atac_in_pdt = graph.product("atac_in_pdt_aliquot", "Chromatin copies in the PDT aliquot",
                                MaterialKind.MOLECULAR, state=atac_eluate.state, inferred=True)
    graph.react("split_readouts", "Split the eluate between the PDT and ATAC libraries", StepKind.SPLIT,
                ((atac_eluate, InputRole.TEMPLATE), (pdt_eluate, InputRole.TEMPLATE)),
                (atac_branch, pdt_in_atac, protein_branch, atac_in_pdt), changes_molecule=False, source=source)
    graph.mark_terminal(Terminal(pdt_in_atac.id, Disposition.UNRESOLVED,
                                 "Carried into the ATAC index PCR but lacks the s7 site for the i7 primer."))
    graph.mark_terminal(Terminal(atac_in_pdt.id, Disposition.UNRESOLVED,
                                 "Carried into the PDT PCR but lacks the FR3 handle for EF91."))
    reviewed += ["silane_beads", "silane_cleanup", "split_readouts"]

    # ATAC branch: standard 10x sample-index PCR.
    def index_pcr(prefix, template_material, template_construct, library_construct, label):
        primer_b = graph.input(prefix + "_si_pcr_b", "10x SI-PCR Primer B (partial P5)", MaterialKind.OLIGO,
                               state=single(Construct([Segment("partial P5", tenx.SI_PCR_PRIMER_B, "p5")],
                                                      name="SI-PCR Primer B")),
                               chemical_state=Construct([Segment("partial P5", tenx.SI_PCR_PRIMER_B, "p5")],
                                                        name="SI-PCR Primer B"),
                               inferred=True, source=VENDOR)
        i7_state = Construct(tenx.i7_primer_segments(), name="i7 sample-index primer")
        i7 = graph.input(prefix + "_i7", "10x i7 sample-index primer", MaterialKind.OLIGO,
                         state=single(i7_state), chemical_state=i7_state, inferred=True, source=VENDOR)
        amp = graph.input(prefix + "_amp_mix", "10x Amp Mix", MaterialKind.CATALYST, source=VENDOR)
        first = PrimerExtension(template_construct, i7_state, len(nx.S7),
                                "The i7 primer copies the barcoded strand from its s7 end.")
        copied, (i7_left, b_left, amp_left) = _stage(
            graph, prefix + "_i7_copy", template_material, i7, (primer_b, amp), first, single,
            "First i7 copy with P7 and sample index", VENDOR)
        product = graph.product(prefix + "_index_product", label, MaterialKind.MOLECULAR,
                                state=Scene.duplex(list(library_construct), label=label),
                                chemical_state=library_construct, inferred=True)
        graph.react(prefix + "_index_pcr", "Complete the indexed library in the same PCR", StepKind.PCR,
                    ((copied, InputRole.TEMPLATE), (b_left, InputRole.STRUCTURAL),
                     (i7_left, InputRole.STRUCTURAL), (amp_left, InputRole.CATALYST)), (product,),
                    geometry=PCRGeometry.exact(
                        copied.chemical_state,
                        PCRPrimer("i7 sample-index primer", i7_state.top(), anneal_nt=len(nx.S7), inferred=True),
                        PCRPrimer("SI-PCR Primer B", tenx.SI_PCR_PRIMER_B, inferred=True),
                        statement="The first i7 copy supplies the P5 complement that SI-PCR Primer B uses."),
                    source=VENDOR)
        return product

    atac_indexed = index_pcr("atac", atac_branch, atac_copy, ATAC_LIBRARY, "Indexed ATAC library")
    atac_spri = graph.input("atac_spri", "SPRIselect size selection (10x protocol)", MaterialKind.SELECTION,
                            source=VENDOR)
    atac_lib = graph.product("atac_library", "PHAGE-ATAC chromatin sequencing library", MaterialKind.LIBRARY,
                             state=atac_indexed.state, chemical_state=ATAC_LIBRARY, inferred=True)
    atac_waste = graph.product("atac_spri_waste", "Fractions outside the selected size range", MaterialKind.WASTE)
    graph.react("atac_select", "Size-select the ATAC library", StepKind.SELECTION,
                ((atac_indexed, InputRole.TEMPLATE), (atac_spri, InputRole.SELECTION)), (atac_lib, atac_waste),
                changes_molecule=False, source=VENDOR)
    graph.discard(atac_waste, "Outside the retained size range.")

    # PDT branch: published Methods.
    ef147_c = Construct([Segment("EF147 (partial P5)", EF147, "p5")], name="EF147")
    ef91_c = Construct([Segment("EF91 s7 arm", nx.S7, "s7"), Segment("EF91 mosaic end", nx.ME, "me"),
                        Segment("EF91 FR3 handle", HANDLE, "r2")], name="EF91")
    ef147 = graph.input("pdt_forward", "EF147 PDT PCR primer", MaterialKind.OLIGO,
                        state=single(ef147_c), chemical_state=ef147_c)
    ef91 = graph.input("pdt_reverse", "EF91 PDT PCR primer", MaterialKind.OLIGO,
                       state=single(ef91_c), chemical_state=ef91_c)
    kapa = graph.input("pdt_polymerase", "2× KAPA polymerase", MaterialKind.CATALYST)
    ef91_step = PrimerExtension(pdt_copy, ef91_c, len(HANDLE),
                                "EF91 pairs with the copied FR3 handle (Supplementary Table 1).")
    ef91_copy, (ef91_left, ef147_left, kapa_left) = _stage(
        graph, "pdt_ef91_copy", protein_branch, ef91, (ef147, kapa), ef91_step, single,
        "EF91 copy adding mosaic end and s7", source)
    amplicon = ef91_step.product()
    amplicon_c = PrimerExtension(amplicon, ef147_c, len(EF147), "EF147 completes the P5 end.").product(
        "PDT amplicon top strand")
    pdt_amp = graph.product("pdt_amplicon", "PDT-specific amplicon", MaterialKind.MOLECULAR,
                            state=Scene.duplex(list(amplicon_c), label="PDT amplicon"),
                            chemical_state=amplicon_c, inferred=True)
    graph.react("pdt_pcr", "Amplify phagemid copies with EF147 and EF91", StepKind.PCR,
                ((ef91_copy, InputRole.TEMPLATE), (ef147_left, InputRole.STRUCTURAL),
                 (ef91_left, InputRole.STRUCTURAL), (kapa_left, InputRole.CATALYST)), (pdt_amp,),
                geometry=PCRGeometry.exact(
                    amplicon_c, PCRPrimer("EF147", EF147),
                    PCRPrimer("EF91", EF91, anneal_nt=len(HANDLE)),
                    statement="EF91 primes at the FR3 handle; EF147 primes at the bead-derived P5."),
                source=source)
    spri1 = graph.input("pdt_spri_upper", "First-side SPRIselect addition", MaterialKind.SELECTION)
    pdt_sup = graph.product("pdt_supernatant", "PDT amplicon in the retained supernatant", MaterialKind.MOLECULAR,
                            state=pdt_amp.state, chemical_state=amplicon_c, inferred=True)
    pdt_large = graph.product("pdt_large_bound", "Large fragments bound to first-side beads", MaterialKind.WASTE)
    graph.react("pdt_spri_upper_cut", "Remove large fragments on the first-side beads", StepKind.SELECTION,
                ((pdt_amp, InputRole.TEMPLATE), (spri1, InputRole.SELECTION)), (pdt_sup, pdt_large),
                changes_molecule=False, source=source)
    graph.discard(pdt_large, "Bound to the first SPRIselect addition; the supernatant is kept.")
    spri2 = graph.input("pdt_spri_lower", "Second-side SPRIselect addition", MaterialKind.SELECTION)
    pdt_clean = graph.product("pdt_clean", "Size-selected PDT amplicon", MaterialKind.MOLECULAR,
                              state=pdt_amp.state, chemical_state=amplicon_c, inferred=True)
    pdt_small = graph.product("pdt_small_unbound", "Unbound small products and primers", MaterialKind.WASTE)
    graph.react("pdt_spri_lower_cut", "Keep the bead-bound PDT amplicon", StepKind.SELECTION,
                ((pdt_sup, InputRole.TEMPLATE), (spri2, InputRole.SELECTION)), (pdt_clean, pdt_small),
                changes_molecule=False, source=source)
    graph.discard(pdt_small, "Left in the supernatant of the second SPRIselect addition.")
    si_b = graph.input("pdt_si_pcr_b", "10x SI-PCR Primer B (partial P5)", MaterialKind.OLIGO,
                       state=single(Construct([Segment("partial P5", tenx.SI_PCR_PRIMER_B, "p5")],
                                              name="SI-PCR Primer B")),
                       chemical_state=Construct([Segment("partial P5", tenx.SI_PCR_PRIMER_B, "p5")],
                                                name="SI-PCR Primer B"), inferred=True, source=VENDOR)
    i7_c = Construct(tenx.i7_primer_segments(), name="i7 sample-index primer")
    i7 = graph.input("pdt_i7", "10x i7 sample-index primer", MaterialKind.OLIGO,
                     state=single(i7_c), chemical_state=i7_c, inferred=True, source=VENDOR)
    amp = graph.input("pdt_amp_mix", "10x Amp Mix", MaterialKind.CATALYST, source=VENDOR)
    i7_copy = PrimerExtension(amplicon_c, i7_c, len(nx.S7), "i7 pairs with the EF91 s7 arm.").product()
    completed = PrimerExtension(i7_copy, si_b.chemical_state, len(tenx.SI_PCR_PRIMER_B),
                                "SI-PCR Primer B completes the P5 end.").product()
    if not PrimerExtension.matches_reference(completed, PDT_LIBRARY):
        raise ValueError("Indexed PDT copies disagree with the declared PDT library")
    pdt_indexed = graph.product("pdt_indexed", "Indexed PDT library", MaterialKind.MOLECULAR,
                                state=Scene.duplex(list(PDT_LIBRARY), label="Indexed PDT library"),
                                chemical_state=PDT_LIBRARY, inferred=True)
    graph.react("pdt_index_pcr", "Add P7 and the sample index to the PDT amplicon", StepKind.PCR,
                ((pdt_clean, InputRole.TEMPLATE), (si_b, InputRole.STRUCTURAL), (i7, InputRole.STRUCTURAL),
                 (amp, InputRole.CATALYST)), (pdt_indexed,),
                geometry=PCRGeometry.exact(
                    amplicon_c, PCRPrimer("SI-PCR Primer B", tenx.SI_PCR_PRIMER_B, inferred=True),
                    PCRPrimer("i7 sample-index primer", i7_c.top(), anneal_nt=len(nx.S7), inferred=True),
                    statement="EF91 supplied the s7 arm that the i7 primer pairs with; the bead P5 end "
                              "carries the SI-PCR Primer B site."),
                source=source)
    spri3 = graph.input("pdt_spri_final", "Final SPRIselect cleanup", MaterialKind.SELECTION)
    pdt_lib = graph.product("pdt_library", "PHAGE-ATAC PDT sequencing library", MaterialKind.LIBRARY,
                            state=pdt_indexed.state, chemical_state=PDT_LIBRARY, inferred=True)
    pdt_waste = graph.product("pdt_index_waste", "Unbound primers and reaction components", MaterialKind.WASTE)
    graph.react("pdt_final_spri", "Recover the indexed PDT library", StepKind.CLEANUP,
                ((pdt_indexed, InputRole.TEMPLATE), (spri3, InputRole.SELECTION)), (pdt_lib, pdt_waste),
                source=source)
    graph.discard(pdt_waste, "Left in the SPRIselect supernatant.")
    reviewed += ["pdt_forward", "pdt_reverse", "pdt_polymerase", "pdt_ef91_copy", "pdt_pcr",
                 "pdt_spri_upper", "pdt_spri_upper_cut", "pdt_spri_lower", "pdt_spri_lower_cut",
                 "pdt_index_pcr", "pdt_spri_final", "pdt_final_spri"]

    for library, construct, uses in (
        (atac_lib, ATAC_LIBRARY, {"Read 1": "include", "Read 2": "include", "Index 2 (i5)": "extract",
                                  "Index 1 (i7)": "demultiplex"}),
        (pdt_lib, PDT_LIBRARY, {"Read 1": "include", "Read 2": "include", "Index 2 (i5)": "extract",
                                "Index 1 (i7)": "demultiplex"}),
    ):
        graph.sequence(library, SequencingPlan(
            library=construct, primers=PRIMERS, acquired_roles=ACQUIRED_ROLES, read_lengths=READ_LENGTHS,
            read_uses=uses, unassigned_roles=("Index 1 (i7)",), limitation=LIMITATION))
    graph.declare_reviewed_scope(reviewed, source)
    graph.declare_reviewed_scope([m for m in list(graph.materials) + list(graph.steps) if m not in reviewed],
                                 source + "; " + VENDOR)
    graph.add_source_item(SourceItem(
        "pending_vendor_parts", "Chromium Single Cell ATAC gel-bead oligo, SI-PCR Primer B and i7 primer",
        "The Methods name the 10x parts without printing them."))
    graph.cover_source_item(SourceCoverage(
        "pending_vendor_parts", "modelled", "pdt_index_pcr",
        reason="Reviewed 2026-12-21: standard 10x Chromium Single Cell ATAC v1 parts drawn as inferred from "
               "CG000168 Rev A under the standard-vendor-chemistry rule; the sample-index member stays N8."))
    return graph


def workflow():
    return protocol_graph()
