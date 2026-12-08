"""ChIA-Drop preserves chromatin groups without proximity ligation.

The group is a collection of independent molecules sharing a GEM barcode, never one
covalent contact chimera.
"""
from __future__ import annotations

from copy import deepcopy
from types import SimpleNamespace

import illumina as il
import seqprimers as sp
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from adapter_ligation import AdapterLigationGeometry, cohesive_duplex
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from pcr import PCRGeometry
from restriction import RestrictionEnzyme
from protocol_graph import (AnnotationSlot, DetailView, DepositedReadLayout, Disposition, Terminal,
                            InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceClaim,
                            SourceDiscrepancy, StepKind)
from protocol_model import chain, molecule, role

GENOME_V2_GUIDE = 'https://assets.ctfassets.net/an68im79xiti/1Jw6vQfW1GOGuO0AsS2gM8/9dd2a091194693dd9dc11a1cd7768c17/CG00043_GenomeReagentKitv2UserGuide_RevA.pdf'


from dataclasses import replace
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))

CHIA_COMPLEX = feature(
    "chia_drop.gem", "molecular_complex_barcode", "whitelist",
    whitelist="10x Chromium Genome v2 GemCode set",
    note="16-nt partition barcode shared by every copied fragment in one GEM")
CHIA_UMI = feature(
    "chia_drop.random_primer", "umi", "random",
    note="8-nt random priming sequence retained beside the GEM barcode")
CHIA_SAMPLE = feature(
    "chia_drop.sample", "sample_index", "unknown",
    note="library sample index; exact assigned oligo remains unresolved in this bounded review")



def _seg(name: str, top: str, tag: str | None = None, **kw) -> Segment:
    return Segment(name, top, tag, **kw)


def bead_identifier_intervals():
    return (
        _seg("GEM barcode", "B" * 16, "cbc", placeholder=True, feature=CHIA_COMPLEX),
        _seg("random 8-mer / UMI", "U" * 8, "umi", placeholder=True, feature=CHIA_UMI),
    )


def grouped_fragments(label: str, *, copied: bool = False, bead_parts=None, templates=None) -> Scene:
    """Draw independent duplex templates or their individually barcoded strand copies."""
    sc = Scene()
    for n in range(1, 4):
        parts = []
        if copied:
            intervals = bead_identifier_intervals() if bead_parts is None else bead_parts
            parts.extend(replace(interval, name=f"{interval.name} {n}") for interval in intervals)
        template = (_seg(f"genomic fragment {n}", "XXX...XXX", placeholder=True)
                    if templates is None else templates.strands[f"fragment {n}"].segs[0])
        parts.append(template)
        name = f"fragment {n}"
        sc.strand(name, parts, label=f"{label}, {name}" if n == 1 else name)
        if not copied:
            mate, = complement_segments([template])
            sc.anneal(name + " complement", [mate], to=name, pair=(mate.name, template.name),
                      label=f"{name} complement")
        if copied:
            if bead_parts is not None:
                sc.junction(f"fragment {n}", f"Read 1 arm {n}", f"GEM barcode {n}",
                            "Inferred upstream end of the GEM barcode")
            sc.junction(f"fragment {n}", f"GEM barcode {n}",
                        f"random 8-mer / UMI {n}", "barcode-primer synthesis")
            sc.junction(f"fragment {n}", f"random 8-mer / UMI {n}",
                        f"genomic fragment {n}", "random-primer extension")
    return sc


def chia_drop_library():
    """Representative Chromium-v2 product; proprietary arms are marked inferred."""
    lib = Construct([
        # No i5 window: P5 and the Read 1 arm are one oligo, so their shared ACAC
        # occurs once (canonical universal adapter, illumina.TRUSEQ_P5_FULL).
        _seg("P5", il.TRUSEQ_P5_FULL[:-len(il.TRUSEQ_READ1)], "p5", inferred=True),
        _seg("Read 1 arm", il.TRUSEQ_READ1, "r1", inferred=True),
        _seg("16-nt GEM complex barcode", "B" * 16, "cbc", placeholder=True,
             feature=CHIA_COMPLEX),
        _seg("8-nt random primer / UMI", "U" * 8, "umi", placeholder=True,
             feature=CHIA_UMI),
        _seg("copied genomic fragment", "X" * 46, placeholder=True),
        _seg("dA junction", "A", inferred=True),
        _seg("Index 1 / Read 2 arm", il.INDEX1_PRIMER, "r2", inferred=True),
        _seg("i7 sample index", "I" * 8, "cbc", placeholder=True,
             inferred=True, feature=CHIA_SAMPLE),
        _seg("P7 reverse complement", il.P7_RC, "p7", inferred=True),
    ], name="representative ChIA-Drop fragment library")
    primers = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
    problems = sp.verify(lib, primers,
                         required_roles=("Read 1", "Index 1 (i7)", "Read 2"))
    if problems:
        raise ValueError("ChIA-Drop library: " + "; ".join(problems))
    return lib, primers


def chia_drop_workflow():
    initial = molecule("formaldehyde-crosslinked nucleus", (
        role("chromatin complex containing spatially associated DNA segments"),))
    return chain(initial, (
        ("Permeabilize nuclei and digest chromatin with HindIII in situ",
         grouped_fragments("restriction-fragmented crosslinked complex"),
         "The defining implementation compared MboI, HindIII and sonication; longer HindIII/sonicated templates gave more mappable reads. Crosslinks preserve association, and there is no fill-in or proximity ligation."),
        ("Release intact crosslinked chromatin complexes by sonication",
         grouped_fragments("released multi-fragment chromatin complex"),
         "Sonication opens nuclei and brings chromatin to roughly 3–6-kb template lengths without de-crosslinking or purifying free DNA."),
        ("Partition about 0.5 ng into Chromium Genome v2 GEMs",
         grouped_fragments("one physical complex in one GEM"),
         "A gel bead supplies many copies of one 16-nt GemCode. A GEM is intended to contain one chromatin complex, but collisions can place more than one complex in a partition."),
        ("Random-prime overnight isothermal linear amplification at 30 degrees C",
         grouped_fragments("independent copies sharing one GEM barcode", copied=True),
         "Each accessible DNA template anneals to a bead oligo containing P5, a Read 1 site, the common 16-nt barcode and a random 8-mer. Products remain separate molecules: shared barcode, not ligation, records co-partitioning."),
        ("Break GEMs, pool products and complete the Illumina library",
         molecule("representative amplified fragment", (
             role("P5 and Read 1 arm", inferred=True),
             role("16-nt GEM complex barcode", length_bp=16, molecular_feature=CHIA_COMPLEX),
             role("8-nt random-primer UMI", length_bp=8, molecular_feature=CHIA_UMI),
             role("one genomic fragment copy"),
             role("Read 2, sample-index and P7 arm", inferred=True))),
         "The source states end repair, A-tailing, adapter ligation, Sample Index PCR and size selection around 600 bp. Exact commercial oligos remain unresolved here; final arms are inferred."),
    ))


def _finish_pcr(graph, template, spec, prefix, reviewed, label):
    guide = "10x Chromium Genome Reagent Kits v2 CG00043 Rev A §4.4"
    forward = graph.input(prefix + "_forward", "Guide v2 Forward PCR Primer (PN-220124), 5 µL per sample",
                          MaterialKind.OLIGO, inferred=True, source=guide)
    reverse = graph.input(prefix + "_reverse", "Individually selected Chromium i7 Sample Index stock",
                          MaterialKind.OLIGO, inferred=True, source=guide)
    mix = graph.input(prefix + "_master_mix", "Guide v2 Amplification Master Mix (PN-220125), 50 µL per sample",
                      MaterialKind.MOLECULAR, inferred=True, source=guide)
    sample_mix = graph.product(prefix + "_sample_mix",
                               "55 µL prepared Sample Index PCR Mix per sample",
                               MaterialKind.MOLECULAR, inferred=True, source=guide)
    graph.react(prefix + "_prepare_sample_mix", "Combine forward primer with amplification mix",
                StepKind.GENERIC, ((mix, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL)),
                (sample_mix,), changes_molecule=False, source=guide)
    polymerase = graph.product(prefix + "_polymerase", "Polymerase in the prepared Sample Index PCR Mix",
                               MaterialKind.CATALYST, inferred=True)
    nucleotides = graph.product(prefix + "_nucleotides", "Nucleotides in the prepared Sample Index PCR Mix",
                                MaterialKind.MOLECULAR, inferred=True)
    buffer = graph.product(prefix + "_buffer", "Buffer in the prepared Sample Index PCR Mix",
                           MaterialKind.CONDITION, inferred=True)
    forward_in_mix = graph.product(prefix + "_forward_in_mix", "Forward PCR Primer in the prepared mix",
                                   MaterialKind.OLIGO, inferred=True, source=guide)
    graph.react(prefix + "_mix_inventory", "Identify co-present roles in the prepared PCR mix",
                StepKind.GENERIC, ((sample_mix, InputRole.TEMPLATE),),
                (polymerase, nucleotides, buffer, forward_in_mix), changes_molecule=False, source=guide)
    head, *reference = spec.FINAL_LIBRARY
    *copied_interval, _ = template.state.strands["top"].segs
    reference_interval = reference[:len(copied_interval)]
    if [part.feature for part in copied_interval] != [part.feature for part in reference_interval]:
        raise ValueError("the compatible library must preserve the recovered barcode and random-primer interval")
    compatible = Construct(
        [head,
         *(replace(segment, name=display.name, inferred=display.inferred or segment.inferred)
           for segment, display in zip(copied_interval, reference_interval, strict=True)),
         *reference[len(copied_interval):]],
        name=spec.FINAL_LIBRARY.name)
    library = graph.product(prefix + "_library", spec.FINAL_LIBRARY.name,
                            MaterialKind.LIBRARY, state=compatible, inferred=True)
    cycling = graph.input(
        prefix + "_cycling",
        "Guide program for 100 µL: 98 °C for 45 s, then 10 cycles of 98 °C for 20 s, "
        "54 °C for 30 s and 72 °C for 20 s, then 72 °C for 1 min and hold at 4 °C",
        MaterialKind.CONDITION, inferred=True, source=guide,
    )
    graph.react(prefix + "_pcr", label, StepKind.PCR,
                ((template, InputRole.TEMPLATE), (forward_in_mix, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (nucleotides, InputRole.STRUCTURAL), (buffer, InputRole.CONDITION),
                 (cycling, InputRole.CONDITION)),
                (library,), geometry=PCRGeometry.unavailable(
                    template.state,
                    reason="The guide combines 40 µL of recovered post-ligation eluate with "
                           "55 µL of prepared mix containing the forward primer and 5 µL of "
                           "a separately dispensed i7 stock. The "
                           "final dual-arm depiction follows indexing PCR and does not assign "
                           "the occupied sites on incoming eluate molecules."),
                source=guide)
    reviewed.extend((forward.id, reverse.id, mix.id, sample_mix.id, forward_in_mix.id, cycling.id,
                     prefix + "_prepare_sample_mix", prefix + "_mix_inventory", prefix + "_pcr",
                     library.id))
    return library


def _chia_graph(spec):
    source = spec.SOURCE
    graph = ProtocolGraph(spec.TITLE, authority=source)
    chromatin = graph.input("chromatin", "formaldehyde-cross-linked nucleus",
                            MaterialKind.BIOLOGICAL,
                            state=molecule("cross-linked nucleus", (role("multiplex chromatin complexes"),)),
                            primary=True)
    sds = graph.input("nuclear_sds", "100 µL of 0.5% SDS at 62 °C for 5 min", MaterialKind.CONDITION)
    sds_nuclei = graph.product("sds_nuclei", "Permeabilized nuclei in SDS",
                               MaterialKind.MOLECULAR, state=chromatin.state)
    graph.react("permeabilize_nuclei", "Permeabilize the isolated nuclei with SDS", StepKind.PERMEABILIZATION,
                ((chromatin, InputRole.TEMPLATE), (sds, InputRole.CONDITION)),
                (sds_nuclei,), changes_molecule=False)
    triton = graph.input("nuclear_triton", "285 µL water and 25 µL of 20% Triton X-100 at 37 °C for 15 min",
                         MaterialKind.CONDITION)
    digest_input = graph.product("digest_ready_nuclei", "Permeabilized nuclei ready for digestion",
                                 MaterialKind.MOLECULAR, state=sds_nuclei.state)
    graph.react("neutralize_nuclear_sds", "Quench SDS with Triton X-100 before restriction digestion", StepKind.QUENCHING,
                ((sds_nuclei, InputRole.TEMPLATE), (triton, InputRole.CONDITION)),
                (digest_input,), changes_molecule=False)
    nuclease = graph.input("restriction_enzyme", "HindIII (selected published restriction branch)",
                           MaterialKind.CATALYST)
    digested = graph.product("digested", "restriction-fragmented cross-linked complexes",
                             MaterialKind.MOLECULAR, state=grouped_fragments("digested complexes"))
    graph.react("digest", "Digest chromatin with HindIII at 37 °C overnight; no proximity ligation",
                StepKind.DIGESTION,
                ((digest_input, InputRole.TEMPLATE), (nuclease, InputRole.CATALYST)),
                (digested,))
    enzyme = RestrictionEnzyme("HindIII", "AAGCTT", 1, 5)
    left = cohesive_duplex("HindIII left end", enzyme.site[:enzyme.top_cut],
                            revcomp(enzyme.site[:enzyme.bottom_cut]))
    right = cohesive_duplex("HindIII right end", enzyme.site[enzyme.top_cut:],
                             revcomp(enzyme.site[enzyme.bottom_cut:]))
    graph.annotate(DetailView(
        "digest", "Local HindIII cleavage ends",
        "NEB R0104 specifies paired staggered cuts with 5′ AGCT overhangs. "
        "These regional ends remain on separate fragments in the chromatin complex. "
        "The later sonication leaves the termini entering individual GEMs unresolved.",
        state=left.scene.rows() + right.scene.rows(),
    ))
    sonication = graph.input("sonication", "complex-release sonication condition",
                             MaterialKind.CONDITION)
    released = graph.product("released", "released multi-fragment chromatin complexes",
                             MaterialKind.MOLECULAR, state=grouped_fragments("released complexes"))
    graph.react("release", "Release intact complexes by sonication",
                StepKind.FRAGMENTATION,
                ((digested, InputRole.TEMPLATE), (sonication, InputRole.CONDITION)),
                (released,))
    bsa = graph.input("chromatin_bsa", "BSA for the fragmented chromatin sample",
                      MaterialKind.MOLECULAR)
    stabilized = graph.product("stabilized_chromatin", "Crosslinked chromatin complexes in BSA-containing buffer",
                               MaterialKind.MOLECULAR, state=released.state)
    graph.react("add_bsa", "Add BSA to limit aggregation of chromatin complexes", StepKind.GENERIC,
                ((released, InputRole.TEMPLATE),(bsa, InputRole.STRUCTURAL)), (stabilized,),
                changes_molecule=False)
    aliquot = graph.product("chromatin_qc_aliquot", "Chromatin aliquot for DNA quantification",
                            MaterialKind.MOLECULAR, state=released.state)
    stock = graph.product("chromatin_stock", "Crosslinked production stock after QC allocation",
                          MaterialKind.MOLECULAR, state=released.state)
    graph.react("reserve_chromatin_qc", "Reserve a separate chromatin aliquot for quantification", StepKind.SPLIT,
                ((stabilized, InputRole.TEMPLATE),), (aliquot, stock), changes_molecule=False)
    qc_workup = graph.input("chromatin_qc_workup", "Decrosslinking and DNA purification for quantification",
                            MaterialKind.CONDITION)
    qc = graph.product("chromatin_qc_dna", "Purified DNA from the analytical aliquot", MaterialKind.QC)
    graph.react("prepare_chromatin_qc", "Decrosslink and purify DNA from the analytical aliquot",
                StepKind.EXTRACTION, ((aliquot, InputRole.TEMPLATE),(qc_workup, InputRole.CONDITION)), (qc,))
    graph.mark_terminal(Terminal(qc.id, Disposition.QC, "Source concentration measurement on purified DNA."))
    adjustment = graph.input("chromatin_concentration_adjustment", "Adjust production stock to 0.5 ng/µL",
                             MaterialKind.CONDITION)
    normalized = graph.product("normalized_chromatin", "Concentration-adjusted crosslinked chromatin stock",
                               MaterialKind.MOLECULAR, state=released.state)
    graph.react("normalize_chromatin", "Adjust the production stock using the concentration estimate",
                StepKind.GENERIC, ((stock, InputRole.TEMPLATE),(adjustment, InputRole.CONDITION)),
                (normalized,), changes_molecule=False)
    master_mix = graph.input(
        "gem_master_mix", "Sample Master Mix from Chromium Genome v2 kit PN-120258",
        MaterialKind.MOLECULAR)
    loaded = graph.product("gem_load_mix", "Crosslinked chromatin in the Sample Master Mix",
                           MaterialKind.MOLECULAR, state=normalized.state)
    graph.react("prepare_gem_load", "Mix 0.5 ng of chromatin with Sample Master Mix",
                StepKind.GENERIC,
                ((normalized, InputRole.TEMPLATE), (master_mix, InputRole.STRUCTURAL)),
                (loaded,), changes_molecule=False)
    gem = graph.input("gem_condition", "Chromium Genome Chip PN-120257 and controller",
                      MaterialKind.CONDITION)
    partitioned = graph.product("partitioned", "complex-bearing GEMs, including possible collisions",
                                MaterialKind.MOLECULAR, state=released.state)
    no_template = graph.product("no_template_gems", "candidate GEMs lacking accessible chromatin template",
                                MaterialKind.MOLECULAR, inferred=True)
    graph.react("partition", "Partition chromatin complexes into GEMs",
                StepKind.PARTITION,
                ((loaded, InputRole.TEMPLATE), (gem, InputRole.CONDITION)),
                (partitioned, no_template))
    graph.mark_terminal(Terminal(no_template.id, Disposition.UNRESOLVED,
        "Supplementary Methods p. 5 associates short barcode-only reads with empty or inaccessible-template GEMs. Their detailed downstream products are not traced here; this is not a physical discard. Colliding complexes remain in the main amplification path."))
    bead_view = Scene()
    read1_arm = spec.FINAL_LIBRARY.get("Read 1 arm")
    bead_view.strand("bead oligo", (read1_arm, *bead_identifier_intervals()),
                     label="INFERRED — Read 1 arm, GemCode and priming window")
    bead_view.note("bead oligo", "The source puts the Read 1 site upstream of the GemCode. "
                  "Deposited read-through supports this interval. The distal P5 boundary "
                  "and complete bead oligo order are outside the view.")
    bead_oligo = graph.input("bead_oligo", "GemCode barcode/random-primer bead oligo",
                             MaterialKind.OLIGO, state=bead_view, inferred=True,
                             source=source + "; study Figure 1a and matched SRR7722052/SRR7722053")
    polymerase = graph.input("isothermal_polymerase", "isothermal extension polymerase",
                             MaterialKind.CATALYST)
    copied = graph.product("copied", "independent copies sharing one GEM barcode",
                           MaterialKind.MOLECULAR,
                           state=grouped_fragments("barcoded copies", copied=True,
                                                   bead_parts=bead_oligo.state.strands["bead oligo"].segs,
                                                   templates=partitioned.state))
    graph.react("amplify", "INFERRED Read 1 arm — random-prime independent fragment copies",
                StepKind.EXTENSION,
                ((partitioned, InputRole.TEMPLATE), (bead_oligo, InputRole.STRUCTURAL),
                 (polymerase, InputRole.CATALYST)), (copied,))
    reviewed = ["chromatin", "nuclear_sds", "permeabilize_nuclei",
                "nuclear_triton", "neutralize_nuclear_sds", "restriction_enzyme", "digest", "sonication", "release",
                "chromatin_bsa", "add_bsa", "reserve_chromatin_qc", "chromatin_qc_workup",
                "prepare_chromatin_qc", "chromatin_concentration_adjustment", "normalize_chromatin",
                "gem_master_mix", "prepare_gem_load", "gem_condition", "partition", "bead_oligo", "isothermal_polymerase",
                "amplify"]
    recovery_guide = "10x Chromium Genome Reagent Kits v2 CG00043 Rev A §3.1 comparator"
    recovery = graph.input("gem_recovery", "Guide Recovery Agent; study-specific formulation unassigned",
                           MaterialKind.CONDITION, inferred=True, source=recovery_guide)
    released = graph.product("gem_released", "Aqueous pool of barcoded copies released from the GEMs",
                             MaterialKind.MOLECULAR, state=copied.state, inferred=True)
    oil = graph.product("gem_oil", "Separated partitioning-oil and recovery-agent phase", MaterialKind.WASTE)
    graph.react("recover", "INFERRED — recover the aqueous barcoded DNA phase", StepKind.EXTRACTION,
                ((copied, InputRole.TEMPLATE), (recovery, InputRole.CONDITION)), (released, oil),
                changes_molecule=False, source=recovery_guide)
    graph.discard(oil, "The guide comparator removes this phase before DNA purification.")
    purification = graph.input(
        "gem_purification",
        "Source post-release DNA purification; native supplies unassigned. "
        "CG00043 Rev A §3.1 uses MyOne Silane beads, Buffer Sample Clean Up 1 and Additive A "
        "in its comparator cleanup.",
        MaterialKind.CONDITION)
    recovered = graph.product("recovered", "Purified pool of independent barcoded DNA copies",
                              MaterialKind.MOLECULAR, state=released.state)
    excluded = graph.product("recovery_excluded", "Post-release purification residue",
                             MaterialKind.WASTE)
    graph.react("recover_cleanup", "Purify released barcoded DNA", StepKind.CLEANUP,
                ((released, InputRole.TEMPLATE), (purification, InputRole.CONDITION)),
                (recovered, excluded))
    graph.discard(excluded, "Material outside the retained DNA purification fraction; composition open.")
    end_source = "Zheng et al., Supplementary Methods p. 6; 10x CG00043 Rev A §4.1"
    end_enzyme = graph.input("end_repair_enzyme", "Reference v2 End Repair and A-tailing Enzyme",
                             MaterialKind.CATALYST, inferred=True, source=end_source)
    end_buffer = graph.input("end_repair_buffer", "Reference v2 End Repair and A-tailing Buffer",
                             MaterialKind.CONDITION, inferred=True, source=end_source)
    represented_copy = recovered.state.strands["fragment 1"]
    insert = Construct(represented_copy.segs,
                       name="Representative barcoded duplex with unknown genomic insert")
    duplex = EndPreparedDuplex(insert, five_prime_phosphate=None)
    tailed_view = dA_tailed_scene(duplex, label=insert.name)
    for end in tailed_view.overhangs:
        tailed_view.strands[end.strand].mod3 = "OH"
        tailed_view.note(end.strand, "The fragment 5′ phosphate state is open.")
    tailed = graph.product("tailed", "Barcoded DNA duplex with two 3′ dA overhangs",
                           MaterialKind.MOLECULAR, state=tailed_view, chemical_state=duplex)
    graph.react("end_repair", "Repair and A-tail purified barcoded DNA",
                StepKind.END_REPAIR,
                ((recovered, InputRole.TEMPLATE), (end_enzyme, InputRole.CATALYST),
                 (end_buffer, InputRole.CONDITION)), (tailed,), source=end_source)
    graph.annotate(DetailView(
        "end_repair", "Blunt duplex geometry before A-tailing",
        "End repair establishes the blunt duplex geometry. The kit reference uses one mix "
        "for end repair and A-tailing, with no separate recovery of the blunt intermediate.",
        state=blunt_duplex_scene(insert, label="Blunt-ended barcoded duplex")))
    ligation_guide = "10x Chromium Genome Reagent Kits v2 CG00043 Rev A §4.2"
    adapter_tip = Segment("candidate adapter 3′ dT", "T", inferred=True)
    adapter_body = Segment("commercial adapter body", "XXX...XXX",
                           placeholder=True, inferred=True)
    adapter_reference = Scene()
    adapter_reference.strand("adapter", [adapter_body, adapter_tip],
                             label="INFERRED local complementary adapter end")
    adapter_reference.ligation_end("adapter", adapter_tip.name, kind="cohesive",
                                   polarity="3-prime", owner="adapter")
    adapter = graph.input("multiplex_adapter", "Guide 16-reaction library kit Adaptor Mix (PN-220026)", MaterialKind.ADAPTER,
                          state=adapter_reference, source=ligation_guide, inferred=True)
    ligase = graph.input("multiplex_ligase", "Guide 16-reaction kit DNA Ligase (PN-221110)",
                         MaterialKind.CATALYST, source=ligation_guide, inferred=True)
    ligation_buffer = graph.input("multiplex_ligation_buffer", "Guide 16-reaction kit Ligation Buffer (PN-220109)", MaterialKind.CONDITION,
                                  source=ligation_guide, inferred=True)
    graph.declare_reviewed_scope((ligation_buffer.id,), ligation_guide)
    ready = deepcopy(tailed.state)
    recipient_contact = next(end for end in ready.overhangs
                             if end.owner == "substrate" and end.strand == "top")
    ready.anneal("v2 library adapter", adapter.state.strands["adapter"].segs,
                 to=recipient_contact.strand, pair=(adapter_tip.name, recipient_contact.first),
                 label="INFERRED complementary ligating end")
    donor_contact = ready.ligation_end("v2 library adapter", adapter_tip.name, kind="cohesive",
                                        polarity="3-prime", owner="adapter")
    # Derive the selected product from the same strands used in the contact.
    *retained_insert, tail = ready.strands[recipient_contact.strand].segs
    retained_bottom = ready.strands["bottom"].segs
    opposite_tail = retained_bottom[-1]
    donor_body, donor_tip = ready.strands[donor_contact.strand].segs
    local_complement = complement_segments([donor_body])[0]
    opposite_insert_name = retained_bottom[0].name
    sealed = Scene()
    sealed.strand("top", [*retained_insert, tail, local_complement],
                  label="INFERRED local ligation product")
    sealed.anneal("bottom", [donor_body, donor_tip, *retained_bottom], to="top",
                  pair=(donor_contact.first, recipient_contact.first), label="local complement",
                  mod3=ready.strands["bottom"].mod3)
    sealed.junction("top", tail.name, local_complement.name, "conditional 3′ dA–adapter join")
    sealed.junction("bottom", donor_tip.name, opposite_insert_name,
                    "conditional adapter dT–fragment join")
    sealed.overhang("bottom", opposite_tail.name, polarity="3-prime", owner="substrate",
                    text="Opposite dA with a free 3′ hydroxyl in this one-junction view")
    ligated = graph.product("ligated", "Adapter-ligated barcoded DNA",
                            MaterialKind.MOLECULAR, state=sealed, inferred=True)
    graph.react("adapter_ligation", "INFERRED local A:T end for library-adapter ligation",
                StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST),
                 (ligation_buffer, InputRole.CONDITION)),
                (ligated,), geometry=AdapterLigationGeometry.known(
                    "cohesive", ready, contact_pairs=((donor_contact, recipient_contact),),
                    statement="Supplementary Methods identifies A-tailing followed by adapter ligation. "
                    "The conditional dT pairs to the top-strand dA used in the drawn product. The "
                    "opposite dA is carried in this view without an assigned adapter contact. "
                    "The exact study stock and strands remain open."))
    cleanup_guide = "10x Chromium Genome Reagent Kits v2 CG00043 Rev A §4.3"
    cleanup_beads = graph.input("post_ligation_beads", "Guide SPRIselect cleanup",
                                MaterialKind.SELECTION, inferred=True, source=cleanup_guide)
    bound_ligation = graph.product("post_ligation_bound", "Ligated DNA retained on SPRIselect beads",
                                   MaterialKind.MOLECULAR, state=ligated.state, inferred=True)
    cleanup_waste = graph.product("post_ligation_waste", "Removed SPRI binding supernatant",
                                  MaterialKind.WASTE)
    graph.react("post_ligation_cleanup", "INFERRED — capture adapter-ligated DNA on SPRIselect",
                StepKind.CLEANUP, ((ligated, InputRole.TEMPLATE), (cleanup_beads, InputRole.SELECTION)),
                (bound_ligation, cleanup_waste), changes_molecule=False, source=cleanup_guide)
    graph.discard(cleanup_waste, "The guide removes the binding supernatant.")
    cleanup_ethanol = graph.input("post_ligation_ethanol", "Guide 80% ethanol washes",
                                  MaterialKind.CONDITION, inferred=True, source=cleanup_guide)
    washed_ligation = graph.product("post_ligation_washed", "Washed bead-retained ligated DNA",
                                    MaterialKind.MOLECULAR, state=bound_ligation.state, inferred=True)
    separated_washes = graph.product("post_ligation_washes", "Removed ethanol washes",
                                     MaterialKind.WASTE)
    graph.react("wash_post_ligation_beads", "INFERRED — wash the retained pellet twice",
                StepKind.CLEANUP, ((bound_ligation, InputRole.TEMPLATE),
                                   (cleanup_ethanol, InputRole.CONDITION)),
                (washed_ligation, separated_washes), changes_molecule=False, source=cleanup_guide)
    graph.discard(separated_washes, "The guide separates the ethanol washes.")
    cleanup_eb = graph.input("post_ligation_eb", "Guide 40 µL Buffer EB",
                             MaterialKind.CONDITION, inferred=True, source=cleanup_guide)
    recovered_ligation = graph.product("post_ligation_eluate", "Recovered adapter-ligated DNA",
                                       MaterialKind.MOLECULAR, state=washed_ligation.state, inferred=True)
    spent_beads = graph.product("post_ligation_spent_beads", "Beads left after eluate transfer",
                               MaterialKind.WASTE)
    graph.react("elute_post_ligation_dna", "INFERRED — elute the retained ligation product into EB",
                StepKind.CLEANUP, ((washed_ligation, InputRole.TEMPLATE),
                                   (cleanup_eb, InputRole.CONDITION)),
                (recovered_ligation, spent_beads), changes_molecule=False, source=cleanup_guide)
    graph.discard(spent_beads, "The guide transfers the clarified eluate to a new tube.")
    reviewed.extend(("post_ligation_beads", "post_ligation_cleanup", cleanup_ethanol.id,
                     "wash_post_ligation_beads", cleanup_eb.id, "elute_post_ligation_dna"))
    amplified = _finish_pcr(graph, recovered_ligation, spec, "library", reviewed,
                            "INFERRED — Sample Index PCR; compatible final arms shown")
    size_condition = graph.input("size_condition", "post-PCR size selection around 600 bp", MaterialKind.SELECTION)
    selected = graph.product("selected", "size-selected ChIA-Drop library around 600 bp",
                             MaterialKind.LIBRARY, state=amplified.state)
    excluded = graph.product("size_excluded", "material outside the recovered size fraction", MaterialKind.WASTE)
    graph.react("size_select", "Size-select PCR products around 600 bp", StepKind.SELECTION,
                ((amplified, InputRole.TEMPLATE), (size_condition, InputRole.SELECTION)),
                (selected, excluded), changes_molecule=False)
    graph.discard(excluded, "Excluded by the stated post-PCR size selection around 600 bp; precise cutoffs and composition remain unresolved.")
    acquisition_source = "ENA SRR7722052 / SRR7722053, selected ChIA-Drop Rep1 (GSM3347523)"
    instrument = graph.input("chia_drop_sequencer", "Illumina HiSeq 4000, selected ChIA-Drop Rep1",
                             MaterialKind.CONDITION, source=acquisition_source)
    loaded = graph.product("loaded_library", "Size-selected ChIA-Drop library supplied to sequencing",
                           MaterialKind.LIBRARY, state=selected.state)
    graph.react("load_library", "Submit the retained size-selected ChIA-Drop library",
                StepKind.GENERIC, ((selected, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                (loaded,), changes_molecule=False, source=acquisition_source)
    graph.declare_reviewed_scope((instrument.id, "load_library", loaded.id), acquisition_source)
    graph.sequence(loaded, SequencingPlan(library=loaded.state,
                                            primers=tuple(spec.SEQ_PRIMERS),
                                            acquired_roles=("Read 1", "Read 2"),
                                            unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
                                            read_lengths=spec.READ_LENGTHS,
                                            deposited_reads=tuple(
                                                DepositedReadLayout(
                                                    run, (("Read 1", 151), ("Read 2", 151)),
                                                    "https://www.ebi.ac.uk/ena/browser/api/xml/" + run,
                                                )
                                                for run in ("SRR7722052", "SRR7722053")
                                            ),
                                            read_uses={"Read 1": "extract_then_include", "Read 2": "not_used"},
                                            limitation="Supplementary Note 1 uses only Read 1 for the published analysis. "
                                                       "Read 2 was acquired for future analysis. The publication reports 150-base reads; "
                                                       "the selected ENA metadata separately gives two 151-base reads. "
                                                       "ChIA-DropBox groups mapped "
                                                       "reads by GEM barcode and merges overlapping alignments to infer fragments. "
                                                       "These are computational groupings of separate sequenced molecules. "
                                                       "The Genome v2 guide recommends eight i7 cycles and zero i5 "
                                                       "cycles. The selected study run does not report its index mask."))
    graph.annotate(SourceDiscrepancy(
        "load_library", "Published sequencing protocol and selected archive runs",
        (
            SourceClaim("Zheng et al., Supplementary Methods p. 6", "MiSeq with 2 × 150-base reads."),
            SourceClaim("ENA SRR7722052 and SRR7722053, TITLE and SPOT_DECODE_SPEC",
                        "HiSeq 4000, 302-base spots with forward and reverse reads starting at bases 1 and 152."),
        ),
        model_choice="The readout gives the published layout and scopes the 151-base deposited mates to ChIA-Drop Rep1.",
        evidence="Both run records link to SRX4578933 and GSM3347523, the HindIII ChIA-Drop sample.",
        uncertainty="The selected instrument index recipe remains unassigned.",
        slot=AnnotationSlot.INTRO))
    reviewed.extend(("gem_recovery", "recover", "gem_purification", "recover_cleanup",
                     "end_repair_enzyme", "end_repair_buffer", "end_repair", "multiplex_adapter", "multiplex_ligase",
                     "adapter_ligation", "size_condition", "size_select", "selected"))
    graph.declare_reviewed_scope(reviewed, source)
    return graph.require_publishable()


def get():
    final, primers = chia_drop_library()
    spec = SimpleNamespace(
        TITLE="ChIA-Drop — ligation-free droplet mapping of multiplex chromatin complexes",
        NOTES="01_chia_drop.html",
        SOURCE='<a href="https://doi.org/10.1038/s41586-019-0949-1">Zheng et al., <i>Nature</i> (2019)</a>; Supplementary Methods pp. 4–6 and Supplementary Note 1 pp. 15–17.',
        SUMMARY=("Read 1 starts with the 16-base GEM barcode and 8-base UMI, then genomic DNA. "
                 "Read 2 is genomic and was reserved for future analysis. Molecules from one "
                 "partition share the GEM barcode while retaining independent genomic inserts."),
        CAVEAT="Matched deposited read-through supports the inferred Read 1 interval. A GEM barcode identifies a droplet, not necessarily one biological complex: partition collisions are separated computationally where possible. <inf>The public final molecule uses the compatible standard Illumina arm geometry as an inferred illustration; exact commercial oligos and study index assignments remain unresolved.</inf> The graph selects the published HindIII branch; MboI and sonication-only preparations are alternatives. "
        f'The Supplementary Methods refer to PN-120262 for library finishing. The <a href="{GENOME_V2_GUIDE}">10x CG00043 Rev A guide</a> '
        "identifies PN-120262 as the i7 index kit. The guide places the combined End Repair and A-tailing Mix in the library kit and lists Adaptor Mix PN-220026 for the 16-reaction PN-120258 configuration named in the study. "
        "The graph uses that kit configuration as a reference. Figure 1a specifies an eight-base random tract for the study, "
        "and the selected GEO sample describes it as a UMI. CG00043 Rev A §1.1 describes a six-base random primer for ordinary Genome v2. "
        "The study-specific figure and sample govern the displayed width. The exact bead oligo order remains open.",
        oligos=lambda: (),
        workflow=chia_drop_workflow,
        FINAL_LIBRARY=final,
        FINAL_CAPTION="One representative copied fragment is shown. The 16-nt barcode is repeated across separate molecules from the same GEM; the random 8-mer both primes copying and supplies a per-copy UMI. <inf>Standard Illumina arm sequences show the compatible v2 geometry, not a claimed transcription of proprietary kit oligos.</inf>",
        SEQ_PRIMERS=primers,
        READ_LENGTHS={"Read 1": 150, "Read 2": 150},
        SEQUENCING_INTRO="The defining data were sequenced 2 × 150 bp. Read 1 begins with the 16-bp GemCode and 8-bp random-primer UMI before genomic sequence; Read 2 is genomic. The published analysis used R1 only; R2 was acquired but reserved for future analysis. The sample-index cycle count remains unresolved; the eight-base index drawn here is inferred compatibility geometry. Primer landing positions on the compatible Illumina shell are computed below.",
        SEQUENCING_ENDING="",
        SEQUENCING_UNAVAILABLE=""
    )
    spec.protocol_graph = lambda: _chia_graph(spec)
    return spec


SPEC = get()
globals().update(vars(SPEC))


def protocol_graph():
    return _chia_graph(SPEC)
