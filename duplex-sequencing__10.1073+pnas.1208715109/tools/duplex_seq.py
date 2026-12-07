"""Schmitt2012 Duplex Sequencing, using the March2013-corrected original SI."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from dataclasses import replace

import illumina as il
import seqprimers as sp
from endprep import blunt_duplex_scene
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry
from protocol_graph import (DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            SourceCoverage, SourceItem, StepKind, Terminal)

TITLE = "Duplex Sequencing — complementary-strand consensus"
NOTES = "01_duplex-sequencing.html"
SOURCE = ('Defining source: <a href="https://doi.org/10.1073/pnas.1208715109">Schmitt et al., '
          '<i>PNAS</i> (2012)</a>; original Supporting Information corrected March 27, 2013.')
SUMMARY = ("The view starts with cleaned dT-tailed genomic fragments. Earlier end treatment "
           "supplies the overhangs for dA-tailed duplex-tag adapters. Adapter ligation and PCR "
           "preserve reciprocal tag pairs that identify the two original strands.")
CAVEAT = ("This page uses the original Supporting Information explicitly labelled ‘Corrected March 27, 2013’, recovered in a public USPTO exhibit of the article and SI. The uncorrected SI has not been compared, so these oligos are attributed to that corrected source version. It supplies dA-tailed adapters, dT-tailed fragments and a six-position multiplexing index. The later 2014 redesign has different tail polarity and is a separate chemistry. The corrected SI explicitly prints the five-base CAGTA read spacer; it also follows from copying the template’s ACTG and adding adapter dA. The adapter-copy product contains blunt and dA-tailed molecules; a separate dATP-only treatment completes A-tailing. The physical pre-PCR Y-shaped molecule is shown separately from the duplex copied during PCR.")
TAG_ALPHA = feature("duplex_tag_alpha", "umi", "random", group="duplex_tag", part="alpha")
TAG_BETA = feature("duplex_tag_beta", "umi", "random", group="duplex_tag", part="beta")
TAG_ADAPTER = feature("duplex_tag_adapter", "umi", "random")
SAMPLE_INDEX = feature("sample_index", "sample_index", "unknown")

# Exact factorizations checked against the corrected original SI in selftest.py.
PRIMER_STRAND = il.P5[:-4] + il.TRUSEQ_READ1
TEMPLATE_FIXED = "ACTG"
TEMPLATE_STRAND = TEMPLATE_FIXED + "N" * 12 + revcomp(il.TRUSEQ_READ2)
PCR_FORWARD = il.P5[:21]
PCR_REVERSE = il.P7 + "N" * 6 + il.TRUSEQ_READ2[:23]
COPIED_FIXED = revcomp(TEMPLATE_FIXED)
READ_SPACER = COPIED_FIXED + "A"
# Exact shared overlap of the two source oligos; no complete-arm complement assumed.
CORE = il.TRUSEQ_READ1[-13:]
if CORE != il.TRUSEQ_READ2[-13:]:
    raise ValueError("source adapter oligos do not share the declared terminal overlap")


def tag(name, semantic):
    return Segment(name, "N" * 12, "umi", placeholder=True, feature=semantic)


def roles(name):
    return Construct([Segment(name, "[" + name + "]", placeholder=True)], name=name)


def adapter_scene(*, copied=False, a_tailed=False):
    if a_tailed and not copied:
        raise ValueError("adapter A-tailing follows copying the random template")
    top = [Segment("primer Y arm", PRIMER_STRAND[:-13], "p5"), Segment("paired core", CORE)]
    if copied:
        top += [tag("copied duplex tag", TAG_ADAPTER), Segment("copied ACTG", COPIED_FIXED)]
    if a_tailed:
        top += [Segment("adapter 3-prime dA", "A")]
    bottom = [Segment("template ACTG", TEMPLATE_FIXED), tag("template duplex tag", TAG_ADAPTER),
              Segment("core complement", revcomp(CORE)),
              Segment("template Y arm", revcomp(il.TRUSEQ_READ2)[13:], "r2")]
    scene = Scene()
    scene.strand("primer", top, label="primer-derived strand")
    scene.anneal("template", bottom, to="primer", pair=("core complement", "paired core"),
                 unpaired=("template Y arm",), label="source template strand", mod5="/5phos/")
    if a_tailed:
        scene.overhang("primer", "adapter 3-prime dA", polarity="3-prime", owner="adapter",
                       text="unpaired 3′ dA; added after copying")
    scene.labels("primer")
    return scene


def dT_tailed_fragment(body):
    view = Scene()
    top_tail = Segment("top 3′ dT", "T")
    bottom_tail = Segment("bottom 3′ dT", "T")
    complement = complement_segments(body)
    view.strand("top", [*body, top_tail], label="Selected dT-tailed genomic duplex")
    view.anneal("bottom", [*complement, bottom_tail], to="top",
                pair=(complement[-1].name, body[0].name))
    for name, tail in (("top", top_tail), ("bottom", bottom_tail)):
        view.overhang(name, tail.name, polarity="3-prime", owner="substrate", text="unpaired 3′ dT")
    return view


def ligation_geometry(substrate, adapter):
    return AdapterLigationGeometry.known("cohesive", adapter, substrate,
        contact_pairs=tuple((adapter.overhangs[0], end) for end in substrate.overhangs),
        statement="Corrected original SI ligates separately dA-tailed Y adapters to dT-tailed DNA. "
                  "Both one-base tails are unpaired in the recovered ligation-ready substrates.")


def central_segments():
    return [tag("duplex tag α", TAG_ALPHA), Segment("left fixed read spacer", READ_SPACER),
            Segment("genomic insert", "X" * 38, placeholder=True),
            Segment("right fixed junction", revcomp(READ_SPACER)), tag("duplex tag β", TAG_BETA)]


def ligated_y_scene(substrate, adapter):
    """Ligate copies of the physical Y stock at the two recovered insert ends."""
    primer = adapter.strands["primer"].segs
    template = adapter.strands["template"].segs
    insert_top = substrate.strands["top"].segs
    insert_bottom = substrate.strands["bottom"].segs

    def product_strand(insert, left_tag, right_tag):
        return [*(replace(part, feature=left_tag) if part.feature == TAG_ADAPTER else part
                  for part in primer),
                *insert,
                *(replace(part, feature=right_tag) if part.feature == TAG_ADAPTER else part
                  for part in template)]

    scene = Scene()
    scene.strand("top", product_strand(insert_top, TAG_ALPHA, TAG_BETA),
                 label="one original strand and adapters")
    scene.anneal("bottom", product_strand(insert_bottom, TAG_BETA, TAG_ALPHA), to="top",
                 pair=(insert_bottom[0].name, insert_top[0].name),
                 unpaired=("primer Y arm", "template Y arm"),
                 label="complementary original strand and adapters")
    for name, insert in (("top", insert_top), ("bottom", insert_bottom)):
        scene.junction(name, primer[-1].name, insert[0].name)
        scene.junction(name, insert[-1].name, template[0].name)
    scene.labels("top")
    return scene


# The original top strand provides the template for a reverse-primer first copy.
# The copied duplex core acquires the P5-complement site used by the forward primer.
PCR_TEMPLATE = Construct([Segment("source primer-derived left arm", PRIMER_STRAND),
                          *central_segments(), Segment("source template-derived right arm", revcomp(il.TRUSEQ_READ2))],
                         name="Duplex core after the first PCR copy; original Y molecule shown separately")
PCR_GEOMETRY = PCRGeometry.exact(PCR_TEMPLATE,
    PCRPrimer("source 21-base forward primer", PCR_FORWARD, anneal_nt=21),
    PCRPrimer("source six-index reverse primer", PCR_REVERSE, anneal_nt=23),
    statement="The source reverse primer has a 23-base site on the original template-derived right arm. Its first extension copies the left primer arm, providing the inward-facing 21-base forward-primer site. This panel shows that copied duplex core; the reverse primer's P7/index overhang is shown separately. It does not make the pre-PCR Y arms complementary.")
FINAL_LIBRARY = Construct([*PCR_TEMPLATE.segments,
                           Segment("six-position sample index; reverse-complement orientation", "N" * 6, "i7",
                                   placeholder=True, feature=SAMPLE_INDEX),
                           Segment("P7 complement", revcomp(il.P7), "p7")],
                          name="Corrected-original Duplex Sequencing amplified library")
FINAL_CAPTION = "Each tag is followed in its sequencing read by the derived five-base CAGTA spacer, then genomic DNA. The right top-strand junction TACTG is the reverse complement of CAGTA. α/β identify the complementary tag pair; the six-position sample index is a separate feature."
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
mate_prefixes = tuple(
    sp.locate(FINAL_LIBRARY, primer, n=17).reads.upper()
    for primer in SEQ_PRIMERS if primer.role in ("Read 1", "Read 2")
)
if mate_prefixes != ("N" * 12 + READ_SPACER,) * 2:
    raise ValueError("Both original duplex mates must start with the tag and reported spacer")
SEQUENCING_INTRO = (
    "Corrected SI describes HiSeq 2000 sequencing without supplying a cycle count here. "
    f"Both genomic reads begin with <code>{mate_prefixes[0]}</code> in reading orientation: "
    "the 12-base tag and the five fixed bases at cycles 13–17. Processing removes these and "
    "the next four genomic bases. Reciprocal tag order pairs the two strand consensuses."
)
SHOW_READ_CONTENT = True


def oligos():
    return [f"Adapter primer strand: 5′-{PRIMER_STRAND}-3′",
            f"Adapter template strand: 5′-/5phos/{TEMPLATE_STRAND}-3′",
            f"PCR forward: 5′-{PCR_FORWARD}-3′",
            f"PCR reverse family (source XXXXXX = six-position fixed multiplexing index): 5′-{il.P7}[XXXXXX]{il.TRUSEQ_READ2[:23]}-3′"]


cleanup_ids = []


def bead_cleanup(g, ident, label, material, kept_label, *, state=None):
    """A corrected-SI AMPure XP purification; the source does not itemize removed species."""
    beads = g.input(ident + "_beads", "Agencourt AMPure XP beads", MaterialKind.SELECTION)
    kept = g.product(ident + "_kept", kept_label, MaterialKind.MOLECULAR, state=state)
    waste = g.product(ident + "_waste", "Bead supernatant and washes (unbound reaction components)", MaterialKind.WASTE)
    g.react(ident, label, StepKind.CLEANUP, ((material, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
            (kept, waste), changes_molecule=False)
    g.discard(waste, "Removed from the magnet-held AMPure XP beads; the source does not list the removed species.")
    cleanup_ids.extend((beads.id, ident, kept.id, waste.id))
    return kept


def adapter_precipitation(g, ident, material, label):
    ethanol = g.input(ident + "_ethanol", "Ethanol precipitation conditions", MaterialKind.SELECTION)
    kept = g.product(ident + "_kept", label, material.kind, state=material.state)
    waste = g.product(ident + "_waste", "Removed precipitation supernatant", MaterialKind.WASTE)
    g.react(ident, "Purify adapter by ethanol precipitation", StepKind.CLEANUP,
            ((material, InputRole.TEMPLATE), (ethanol, InputRole.SELECTION)),
            (kept, waste), changes_molecule=False)
    g.discard(waste, "Removed during ethanol precipitation. Exact contents unresolved.")
    cleanup_ids.extend((ethanol.id, ident, kept.id, waste.id))
    return kept


def protocol_graph():
    cleanup_ids.clear()
    g = ProtocolGraph(TITLE, authority=SOURCE)
    dna = g.input("dna", "Covaris-sheared genomic DNA (3 µg in 130 µL TE)", MaterialKind.MOLECULAR, primary=True)
    sheared = bead_cleanup(g, "shear_cleanup", "Purify sheared DNA with 2 volumes AMPure XP", dna,
                           "Sheared DNA retained on beads")
    end_repair = g.input("end_repair_kit", "NEB DNA End Repair kit", MaterialKind.CATALYST)
    insert = Construct([Segment("Genomic insert", "XXX...XXX", placeholder=True)])
    repaired = g.product("repaired", "End-repaired DNA", MaterialKind.MOLECULAR,
                         state=blunt_duplex_scene(insert))
    g.react("end_repair", "Repair sheared DNA ends", StepKind.END_REPAIR,
            ((sheared, InputRole.TEMPLATE), (end_repair, InputRole.CATALYST)), (repaired,))
    size_beads = g.input("size_beads", "AMPure XP beads, 0.7 then an additional 0.65 volumes", MaterialKind.SELECTION)
    selected = g.product("selected", "Size-selected fragments (~200–500 bp)", MaterialKind.MOLECULAR,
                         state=repaired.state)
    large_waste = g.product("size_waste", "Fragments >500 bp bound at 0.7 volumes", MaterialKind.WASTE)
    small_waste = g.product("size_waste_small", "Supernatant after the additional 0.65 volumes (fragments below ~200 bp)",
                            MaterialKind.WASTE)
    g.react("size_select", "Two-sided AMPure size selection", StepKind.SELECTION,
            ((repaired, InputRole.TEMPLATE), (size_beads, InputRole.SELECTION)), (selected, large_waste, small_waste))
    g.discard(large_waste, "Source: fragments larger than 500 bp bind to the 0.7-volume beads and are discarded; the supernatant is transferred.")
    g.discard(small_waste, "Source: the additional 0.65 volumes binds fragments of ~200 bp or greater, which are washed and eluted; the unbound remainder is not retained.")
    klenow = g.input("klenow", "Klenow exo− DNA polymerase", MaterialKind.CATALYST)
    dttp = g.input("dttp", "dTTP-only tailing condition", MaterialKind.CONDITION)
    t_tailed = g.product("t_tailed", "dT-tailed genomic duplexes", MaterialKind.MOLECULAR,
                         state=dT_tailed_fragment(selected.state.strands["top"].segs))
    g.react("tail_insert", "Add fragment 3′ dT tails", StepKind.TAILING,
            ((selected, InputRole.TEMPLATE), (klenow, InputRole.CATALYST), (dttp, InputRole.CONDITION)), (t_tailed,))
    t_clean = bead_cleanup(g, "tail_cleanup", "Purify dT-tailed DNA with 1.2 volumes AMPure XP", t_tailed,
                           "Purified dT-tailed genomic duplexes", state=t_tailed.state)
    adapter_primer = g.input("adapter_primer", "Source adapter primer strand", MaterialKind.OLIGO,
                            state=Construct([Segment("adapter primer strand", PRIMER_STRAND)]))
    adapter_template = g.input("adapter_template", "Source 5′-phosphorylated adapter template", MaterialKind.OLIGO,
        state=Construct([Segment("ACTG", TEMPLATE_FIXED), tag("random adapter tag", TAG_ADAPTER),
                         Segment("template read2 arm", revcomp(il.TRUSEQ_READ2))]))
    annealed = g.product("annealed_adapter", "Annealed source Y-adapter oligos", MaterialKind.MOLECULAR,
                         state=adapter_scene())
    g.react("anneal_adapter", "Anneal the two source adapter oligos", StepKind.HYBRIDIZATION,
            ((adapter_template, InputRole.TEMPLATE), (adapter_primer, InputRole.STRUCTURAL)), (annealed,))
    dntps = g.input("dntps", "dNTPs for adapter copying", MaterialKind.CONDITION)
    copied = g.product("copied_adapter", "Copied duplex-tag adapter; blunt/dA mixture", MaterialKind.MOLECULAR,
                       state=adapter_scene(copied=True))
    g.react("copy_adapter", "Copy the template's random tag and ACTG end", StepKind.EXTENSION,
            ((annealed, InputRole.TEMPLATE), (klenow, InputRole.CATALYST), (dntps, InputRole.CONDITION)), (copied,))
    copied_clean = adapter_precipitation(g, "adapter_copy_cleanup", copied,
                                         "Purified adapter mixture with blunt and dA-tailed ends")
    datp = g.input("datp", "dATP-only adapter-tail condition", MaterialKind.CONDITION)
    ready_adapter = g.product("tag_adapter", "dA-tailed Y adapter", MaterialKind.ADAPTER,
                              state=adapter_scene(copied=True, a_tailed=True))
    g.react("tail_adapter", "A-tail residual blunt adapter molecules", StepKind.TAILING,
            ((copied_clean, InputRole.TEMPLATE), (klenow, InputRole.CATALYST), (datp, InputRole.CONDITION)), (ready_adapter,))
    adapter_stock = adapter_precipitation(g, "adapter_tail_cleanup", ready_adapter,
                                          "Purified dA-tailed Y-adapter stock resuspended to 50 µM")
    ligase = g.input("ligase", "T4 DNA ligase", MaterialKind.CATALYST)
    tagged = g.product("tagged", "Original duplex with ligated Y adapters", MaterialKind.MOLECULAR,
                       state=ligated_y_scene(t_clean.state, adapter_stock.state))
    g.react("ligate_tags", "Ligate dA adapters to dT-tailed fragment ends", StepKind.LIGATION,
            ((t_clean, InputRole.TEMPLATE), (adapter_stock, InputRole.STRUCTURAL), (ligase, InputRole.CATALYST)),
            (tagged,), geometry=ligation_geometry(t_clean.state, adapter_stock.state))
    tagged_clean = bead_cleanup(g, "ligation_cleanup", "Purify ligation with 0.8 volumes AMPure XP", tagged,
                                "Purified adapter-ligated DNA", state=tagged.state)
    pcr_template = g.product("pcr_template", "40 amol purified adapter-ligated DNA for PCR",
                             MaterialKind.MOLECULAR, state=tagged_clean.state)
    remainder = g.product("unallocated_library", "Any remaining adapter-ligated DNA",
                           MaterialKind.MOLECULAR, state=tagged_clean.state)
    g.react("select_pcr_input", "Allocate 40 amol of purified adapter-ligated DNA", StepKind.SPLIT,
            ((tagged_clean, InputRole.TEMPLATE),), (pcr_template, remainder), changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, "Amount and fate of any balance unresolved."))
    forward = g.input("pcr_forward", "Source 21-base PCR forward primer", MaterialKind.OLIGO,
                       state=Construct([Segment("PCR forward", PCR_FORWARD)]))
    reverse = g.input("pcr_reverse", "Source six-index PCR reverse primer", MaterialKind.OLIGO,
        state=Construct([Segment("P7", il.P7), Segment("six-position multiplexing index", "N" * 6,
                         placeholder=True, feature=SAMPLE_INDEX), Segment("source 23-base read2 arm", il.TRUSEQ_READ2[:23])]))
    g.annotate(DetailView(pcr_template.id, "Conditional daughter duplex after copying the Y arms",
                          PCR_GEOMETRY.statement, state=PCR_GEOMETRY.rows()))
    kapa = g.input("kapa", "KAPA HiFi PCR polymerase", MaterialKind.CATALYST)
    library = g.product("library", FINAL_LIBRARY.name, MaterialKind.LIBRARY, state=FINAL_LIBRARY)
    g.react("library_pcr", "PCR-copy the Y arms and amplify strand families (40 amol template, 18–20 cycles)", StepKind.PCR,
            ((pcr_template, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
             (reverse, InputRole.STRUCTURAL), (kapa, InputRole.CATALYST)),
            (library,), geometry=StrandPCRGeometry(
                pcr_template.state,
                (PCRStrandContact("top", reverse.id, reverse.state, 23),),
                "The published reverse primer matches one original Y-tag arm. The forward "
                "site in the companion view is on a conditional first copy. The initial local "
                "contact leaves the opposite founding strand and its products unresolved.",
            ))
    g.sequence(library, SequencingPlan(
        library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
        acquired_roles=("Read 1", "Read 2"),
        unassigned_roles=("Index 1 (i7)",),
        read_uses={"Read 1": "extract_then_include", "Read 2": "extract_then_include"},
        limitation="The original HiSeq 2000 methods describe paired genomic reads and tag extraction. "
                   "Single-strand and duplex consensuses are derived records. "
                   "The sample-index footprint is represented, but its acquisition and exact cycle counts are unassigned."))
    g.declare_reviewed_scope(("dna", *cleanup_ids, "size_waste_small", "end_repair_kit", "end_repair", "size_beads", "size_select",
        "klenow", "dttp", "tail_insert", "adapter_primer", "adapter_template", "anneal_adapter",
        "dntps", "copy_adapter", "datp", "tail_adapter", "ligase", "ligate_tags", "pcr_forward",
        "pcr_reverse", "kapa", "select_pcr_input", "library_pcr", "library"), SOURCE)
    g.add_source_item(SourceItem("consensus", "Tag/spacer filtering, SSCS and DCS computation", SOURCE))
    g.cover_source_item(SourceCoverage("consensus", "excluded",
        reason="Computational processing removes read bases and rejects discordant observations; it does not physically remove library molecules."))
    return g.require_publishable()
