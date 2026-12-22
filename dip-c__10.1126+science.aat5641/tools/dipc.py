"""Tan et al. 2018 Dip-C chemistry."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
from restriction import MBOI
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from single_cell_hic import ContactWorkflow
from tagmentation import compact_gapped_duplex
from protocol_graph import Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import molecule, role
from assembly_geometry import pcr_product
from pcr import PCRGeometry, PCRPrimer
import illumina as il
import seqprimers as sp
WORKFLOW = ContactWorkflow("Dip-C", MBOI, "after ligation", "none", "META")
TITLE = "Dip-C — contact ligation followed by META amplification"
NOTES = "01_dip-c.html"
CITATION = (
    'Tan et al., <a href="https://doi.org/10.1126/science.aat5641"><i>Science</i> (2018)</a> '
    'and the <a href="https://www.ebi.ac.uk/biostudies/files/S-EPMC6360088/NIHMS1005600-supplement-All.pdf">'
    'original Supplementary Materials</a>, pp. 19–22.'
)
SUMMARY = "Dip-C combines proximity ligation with multiplex end-tagging amplification of contact DNA."
META_READ_PREFIX_NT = 39
META_MOSAIC_END = "AGATGTGTATAAGAGACAG"
META_TAG_NT = META_READ_PREFIX_NT - len(META_MOSAIC_END)
META_GAP_NT = 9
ORIGINAL_METHODS = (
    "Tan et al. 2018, NIHMS1005600 original supplementary methods, pp. 20–22"
)
INDEX_OLIGOS = (
    "Illumina-compatible NEB E7335/E7500/E7710/E7730 multiplex oligos, "
    "NEB manufacturer E7335 period manual pp. 7–9 and shared components"
)
META_TAG_1 = "AGAAGCCGTGTGCCGGTCTA"
META_TAG_2 = "ATCGTGCGGACGAGACAGCA"
META_PRIMER_CONTACT = "AGATGTGTATAAG"
META_READ2_PCR_ARM = "GACTGGAGTTCAGACGTGTGCTCTTCCGATCT"
I7 = feature("dipc_i7", "sample_index", "unknown",
             note="Six-base NEB indexed-primer family; study member and index acquisition open")
LIBRARY_CAVEAT = (
    "The diagram selects two different tags from the original twenty-member META pool and "
    "one productive orientation with a representative NEB E7335 Set 1 primer. The original Methods specify HiSeq "
    "2500 paired 250-base reads. The exact sample index and its acquisition remain open."
)


def contact_product():
    return WORKFLOW.junction()


def cut_contact_ends(digest):
    scene = Scene()
    left = Segment("left genomic flank", digest.left_flank, placeholder=True)
    right = Segment("right genomic flank", digest.right_flank, placeholder=True)
    left_complement = Segment("left flank complement", left.top, placeholder=True)
    right_complement = Segment("right flank complement", right.top, placeholder=True)
    left_tip = Segment("left cohesive end", revcomp(digest.enzyme.overhang))
    right_tip = Segment("right cohesive end", digest.enzyme.overhang)
    scene.strand("left top", [left])
    scene.anneal("left bottom", [left_tip, left_complement], to="left top",
                 pair=(left_complement.name, left.name), unpaired=(left_tip.name,))
    scene.overhang("left bottom", left_tip.name, polarity="5-prime", owner="substrate")
    scene.strand("right top", [right_tip, right])
    scene.anneal("right bottom", [right_complement], to="right top",
                 pair=(right_complement.name, right.name))
    scene.overhang("right top", right_tip.name, polarity="5-prime", owner="substrate")
    return scene


def _staggered_flank(side):
    return Segment(f"{side} staggered genomic interval", "X" * META_GAP_NT, placeholder=True)


def tagged_contact(parts):
    """Selected different-tag contact from the original META donor family."""
    mosaic = Segment("transferred mosaic end", META_MOSAIC_END, "me")
    left_tag = Segment("META tag 1", META_TAG_1, "cbc")
    right_tag = Segment("META tag 2", META_TAG_2, "cbc")
    sc = Scene()
    sc.strand("top", [left_tag, mosaic, _staggered_flank("left"), *parts],
              label="Representative tag 1 transfer")
    sc.anneal("bottom", [right_tag, mosaic, _staggered_flank("right"), *complement_segments(parts)],
              to="top", pair=(parts[1].name + "'", parts[1].name), label="Representative tag 2 transfer")
    complement = Segment("short mosaic-end strand", revcomp(META_MOSAIC_END), "me")
    sc.anneal("left short", [complement], to="top", pair=(complement.name, mosaic.name), mod5="p")
    sc.anneal("right short", [complement], to="bottom", pair=(complement.name, mosaic.name),
              above=True, mod5="p")
    return compact_gapped_duplex(sc, top="top", bottom="bottom", left_short="left short",
                                 right_short="right short", gap_nt=META_GAP_NT)


def donor_view():
    donors = Scene()
    for member, sequence in ((1, META_TAG_1), (2, META_TAG_2)):
        tag_name = f"Tag {member}"
        long = f"Tag {member} transfer strand"
        donors.strand(long, [
            Segment(tag_name, sequence, "cbc"), Segment("mosaic end", META_MOSAIC_END, "me"),
        ])
        donors.anneal(f"Tag {member} short strand", [
            Segment("short mosaic complement", revcomp(META_MOSAIC_END), "me"),
        ], to=long, pair=("short mosaic complement", "mosaic end"), mod5="p")
    return donors


def copied_contact(tagged, parts):
    opposite_end = tagged.strands["bottom"].segs[:-len(parts)]
    return Construct([
        *tagged.strands["top"].segs, *complement_segments(opposite_end),
    ], name="Copy-completed META sites on the retained contact")


def meta_primer(name, tag, tail=None):
    parts = [Segment(f"{name} tag", tag, "cbc"),
             Segment(f"{name} mosaic contact", META_PRIMER_CONTACT, "me")]
    if tail is not None:
        parts.insert(0, Segment(f"{name} library handle", tail))
    return Construct(parts, name=name)


def primer_pairs():
    return (
        (meta_primer("Tag 1 from the 20-primer mix", META_TAG_1),
         meta_primer("Tag 2 from the 20-primer mix", META_TAG_2),
         len(META_TAG_1 + META_PRIMER_CONTACT), len(META_TAG_2 + META_PRIMER_CONTACT)),
        (meta_primer("Read 1-tag 1 from the 40-primer mix", META_TAG_1, il.TRUSEQ_READ1),
         meta_primer("Read 2-tag 2 from the 40-primer mix", META_TAG_2, META_READ2_PCR_ARM),
         len(META_TAG_1 + META_PRIMER_CONTACT), len(META_TAG_2 + META_PRIMER_CONTACT)),
        (Construct([
            Segment("P5 outer bases", il.NEBNEXT_UNIVERSAL_PRIMER[:-len(il.TRUSEQ_READ1)], "p5"),
            Segment("Read 1 site", il.TRUSEQ_READ1, "r1"),
         ], name="NEB Universal primer"),
         Construct([
            Segment("P7", il.P7, "p7"), Segment("Six-base i7 in oligo", "N" * 6, "cbc", feature=I7),
            Segment("Read 2 site", il.TRUSEQ_READ2, "r2"),
         ], name="NEB E7335 Set 1 index primer family"),
         len(il.TRUSEQ_READ1), len(META_READ2_PCR_ARM)),
    )


def product_duplex(product):
    return Scene.duplex(product.segments, label=product.name)


def protocol_graph() -> ProtocolGraph:
    """Dip-C ligates before cell sorting, then uses META without biotin capture."""
    g = ProtocolGraph(TITLE, authority=CITATION)
    sample = g.input("sample", "fixed, permeabilized cells for the GM12878 MboI branch", MaterialKind.BIOLOGICAL,
                     state=molecule("fixed chromatin", (role("chromosomal DNA"),)),
                     primary=True)
    mboi = g.input("mboi", "MboI restriction enzyme", MaterialKind.CATALYST)
    digest = WORKFLOW.digest()
    cut = g.product("cut", "MboI-cut chromatin", MaterialKind.MOLECULAR,
                    state=cut_contact_ends(digest), chemical_state=digest, inferred=True)
    g.react("digest", "Digest chromatin with MboI", StepKind.DIGESTION,
            ((sample, InputRole.TEMPLATE), (mboi, InputRole.CATALYST)), (cut,))
    ligase = g.input("contact_ligase", "T4 DNA ligase from the defining Supplementary Methods",
                     MaterialKind.CATALYST)
    parts = list(contact_product())
    sealed = Scene.duplex(parts, label="Representative sealed contact for the depicted digest")
    sealed.junction("top", parts[0].name, parts[1].name, "Top-strand ligation")
    sealed.junction("bottom", parts[2].name + "'", parts[1].name + "'", "Opposite-strand ligation")
    contacts = g.product("contacts", "proximity-ligated contacts",
                         MaterialKind.MOLECULAR, state=sealed)
    g.react("contact_ligation", "Ligate compatible ends without biotin fill-in",
            StepKind.PROXIMITY_LIGATION,
            ((cut, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)), (contacts,))
    isolation = g.input("isolation", "40-µm filtration and single-cell flow sorting", MaterialKind.CONDITION)
    cell = g.product("sorted_cell", "one ligated cell", MaterialKind.MOLECULAR,
                        state=contacts.state)
    excluded = g.product("excluded", "other ligated cells", MaterialKind.WASTE)
    g.react("isolate", "Sort a single cell after contact ligation", StepKind.SAMPLING,
            ((contacts, InputRole.TEMPLATE), (isolation, InputRole.CONDITION)),
            (cell, excluded), changes_molecule=False)
    g.discard(excluded, "outside the retained single-cell reaction")
    release = g.input("cell_lysis", "Single-cell META lysis, protease treatment and heat", MaterialKind.CONDITION)
    released = g.product("released", "contact DNA released from the sorted cell", MaterialKind.MOLECULAR,
                        state=cell.state, inferred=True)
    g.react("release", "Release contact DNA from the sorted cell", StepKind.DEPROTEINIZATION,
            ((cell, InputRole.TEMPLATE), (release, InputRole.CONDITION)), (released,), source=ORIGINAL_METHODS)
    transposon = g.input("meta_transposon", "Original META twenty-member transposon family",
                       MaterialKind.ADAPTER, state=donor_view(), inferred=True, source=ORIGINAL_METHODS)
    transposase = g.input("meta_transposase", "META Tn5 transposase", MaterialKind.CATALYST,
                         source=ORIGINAL_METHODS)
    retained_contact = released.state.strands["top"].segs
    tagged = g.product("tagged", "Representative contact duplex after META transfer",
                       MaterialKind.MOLECULAR, state=tagged_contact(retained_contact), inferred=True)
    offproducts = g.product("meta_offproducts", "candidate META off-products; identities and fate unassigned",
                            MaterialKind.MOLECULAR, inferred=True, source=ORIGINAL_METHODS)
    g.react("meta_tag", "Tag contact DNA as part of META",
            StepKind.TAGMENTATION,
            ((released, InputRole.TEMPLATE), (transposon, InputRole.STRUCTURAL),
             (transposase, InputRole.CATALYST)), (tagged, offproducts))
    g.mark_terminal(Terminal(offproducts.id, Disposition.UNRESOLVED,
                             "The source reports partial and incompatible library arms. "
                             "End eligibility does not determine physical removal."))
    stop = g.input("meta_stop_mix", "Protease and salt/EDTA Stop Mix",
                   MaterialKind.CONDITION, source=ORIGINAL_METHODS)
    stopped = g.product("meta_stopped", "META contact after transposase removal",
                        MaterialKind.MOLECULAR, state=tagged.state)
    g.react("meta_stop", "Remove transposase while retaining tagged genomic DNA",
            StepKind.DEPROTEINIZATION, ((tagged, InputRole.TEMPLATE), (stop, InputRole.CONDITION)),
            (stopped,), source=ORIGINAL_METHODS)
    reference = copied_contact(stopped.state, retained_contact)
    completed = g.product("meta_completed", "META-tagged duplex after copy completion",
                          MaterialKind.MOLECULAR, state=product_duplex(reference), inferred=True)
    fill_source = g.input("meta_initial_hold", "Initial 72 °C hold in the first Q5 PCR",
                          MaterialKind.CONDITION, source=ORIGINAL_METHODS)
    first_mix = g.input("meta_pcr_1_mix", "Q5 in PCR Mix 1",
                        MaterialKind.CATALYST, source=ORIGINAL_METHODS)
    carried_q5 = g.product("meta_pcr_1_carried_q5", "Q5 carried in the same PCR Mix 1",
                           MaterialKind.CATALYST, source=ORIGINAL_METHODS)
    g.react("meta_fill", "Complete the copied META sites in the first PCR hold",
            StepKind.EXTENSION, ((stopped, InputRole.TEMPLATE), (fill_source, InputRole.CONDITION),
                                 (first_mix, InputRole.CATALYST)),
            (completed, carried_q5), source=ORIGINAL_METHODS)
    precursor = completed
    labels = (
        "Amplify the representative contact with the matching META tag primers",
        "Add the two sequencing-primer arms from the 40-primer mix",
        "Add the universal P5 and indexed P7 library arms",
    )
    for stage, ((left, right, left_contact, right_contact), label) in enumerate(
            zip(primer_pairs(), labels), 1):
        prefix = f"meta_pcr_{stage}"
        source = f"{ORIGINAL_METHODS}; {INDEX_OLIGOS}" if stage == 3 else ORIGINAL_METHODS
        forward = g.input(prefix + "_left", left.name, MaterialKind.OLIGO,
                          state=left, inferred=True, source=source)
        reverse = g.input(prefix + "_right", right.name, MaterialKind.OLIGO,
                          state=right, inferred=True, source=source)
        polymerase = (carried_q5 if stage == 1 else
                      g.input(prefix + "_mix", f"Q5 PCR Mix {stage}", MaterialKind.CATALYST, source=source))
        product_id = prefix + "_product"
        geometry = PCRGeometry.exact(
            reference, PCRPrimer(left.name, left.top(), left_contact, inferred=True),
            PCRPrimer(right.name, right.top(), right_contact, inferred=True),
            statement="Inferred productive geometry for the selected pair of distinct META tags. "
                      "The general pool contains additional tag and orientation products.",
            amplicon_id=product_id,
        )
        reference = pcr_product(geometry, left, right, name=f"Representative META PCR {stage} duplex",
                                whole_placeholders=True)
        product = g.product(product_id, reference.name, MaterialKind.MOLECULAR,
                            state=product_duplex(reference), inferred=True, source=source)
        g.react(prefix, label, StepKind.PCR,
                ((precursor, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)), (product,),
                geometry=geometry, source=source)
        precursor = product
        if stage == 3:
            break
        removal = g.input(prefix + "_removal", "Exonuclease I for unused primers",
                          MaterialKind.CATALYST, source=ORIGINAL_METHODS)
        removed = g.product(prefix + "_primer_products", "Primer-derived digestion products in the same tube",
                            MaterialKind.MOLECULAR)
        cleaned = g.product(prefix + "_retained", "META DNA after primer removal",
                            MaterialKind.MOLECULAR, state=product.state)
        g.react(prefix + "_remove_primers", "Digest unused primers before the next META PCR",
                StepKind.DIGESTION, ((product, InputRole.TEMPLATE), (removal, InputRole.CATALYST)),
                (cleaned, removed), source=ORIGINAL_METHODS)
        g.mark_terminal(Terminal(removed.id, Disposition.UNRESOLVED,
                                 "Primer digestion takes place in the same tube."))
        precursor = cleaned
    for key, label in (("column", "Recover amplified DNA from the cleanup column"),
                       ("size_select", "Select the retained library size fraction with AMPure")):
        selection = g.input(key + "_reagent", label, MaterialKind.SELECTION, source=ORIGINAL_METHODS)
        recovered = g.product(key + "_kept", label, MaterialKind.MOLECULAR, state=precursor.state)
        waste = g.product(key + "_waste", "Excluded fraction", MaterialKind.WASTE)
        g.react(key, label, StepKind.CLEANUP if key == "column" else StepKind.SELECTION,
                ((precursor, InputRole.TEMPLATE), (selection, InputRole.SELECTION)),
                (recovered, waste), changes_molecule=False, source=ORIGINAL_METHODS)
        g.discard(waste, "Outside the retained library fraction.")
        precursor = recovered
    qc = g.product("qpcr_aliquot", "Analytical library aliquot for qPCR", MaterialKind.QC,
                   state=precursor.state)
    library = g.product("library", "Retained full-ended META library", MaterialKind.LIBRARY,
                        state=precursor.state, inferred=True)
    g.react("allocate_qpcr", "Retain the library and reserve an aliquot for qPCR",
            StepKind.SPLIT, ((precursor, InputRole.TEMPLATE),), (library, qc),
            changes_molecule=False, source=ORIGINAL_METHODS)
    g.mark_terminal(Terminal(qc.id, Disposition.QC, "Measures full-ended molecules in the sample."))
    g.sequence(library, SequencingPlan(
        library=reference, primers=(sp.TRUSEQ["R1"], sp.TRUSEQ["R2"]),
        acquired_roles=("Read 1", "Read 2"), read_lengths={"Read 1": 250, "Read 2": 250},
        limitation=LIBRARY_CAVEAT,
    ))
    g.declare_reviewed_scope(tuple(g.steps) + tuple(g.materials), CITATION)
    return g.require_publishable()
