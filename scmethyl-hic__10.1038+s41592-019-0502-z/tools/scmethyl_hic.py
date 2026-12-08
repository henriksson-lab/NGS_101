"""scMethyl-HiC single-nucleus branch of Li et al., Nature Methods 2019."""
from __future__ import annotations

import html
import re
from dataclasses import replace
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))
from storage import data_root

import seqprimers as sp
import illumina as il
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, duplex_rows, feature, junction_row, panel, protocol_graph_panels, revcomp
from checks import Check, Source, have
from page import head, info
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import DetailView, Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import molecule, role
from restriction import DPNII
from single_cell_hic import ContactWorkflow

PAGE_FILE = "scmethyl-hic.html"
SOURCE = "https://doi.org/10.1038/s41592-019-0502-z"
SUPPLEMENT = "Li et al. 2019 Supplementary Protocol, MOESM1, pp. 5 and 15–18"
TITLE = "scMethyl-HiC — single-nucleus contacts and DNA methylation"

# Verbatim oligos from the original Supplementary Protocol, extracted lines 213–258.
# IDT's (N1:25252525) followed by eight (N1) positions is displayed as N9 below;
# the unusual synthesis notation and /5SpC3/ remain visible in the page and note.
P5_RANDOM_PREFIX = "TTCCCTACACGACGCTCTTCCGATCT"
INLINE_4PLEX = {"AD002": "CGATGT", "AD006": "GCCAAT",
                "AD008": "ACTTGA", "AD010": "TAGCTT"}
P5_PCR_TAIL = "ACACTCTTTCCCTACACGACGCTCT"
P7_PCR_TAIL = "GTGACTGGAGTTCAGACGTGTGCTCTT"
P5_INDEXES = {"D501": "TATAGCCT", "D502": "ATAGAGGC", "D503": "CCTATCCT",
              "D504": "GGCTCTGA", "D505": "AGGCGAAG", "D506": "TAATCTTA",
              "D507": "CAGGACGT", "D508": "GTACTGAC"}
P7_INDEXES = {"D701": "CGAGTAAT", "D702": "TCTCCGGA", "D703": "AATGAGCG",
              "D704": "GGAATCTC", "D705": "TTCTGAAT", "D706": "ACGAATTC",
              "D707": "AGCTTCAG", "D708": "GCGCATTA", "D709": "CATAGCCG",
              "D710": "TTCGCGGA", "D711": "GCGCGAGA", "D712": "CTATCGCT"}
P5_PCR = {name: il.P5 + index + P5_PCR_TAIL for name, index in P5_INDEXES.items()}
P7_PCR = {name: il.P7 + index + P7_PCR_TAIL for name, index in P7_INDEXES.items()}
P5_D501 = P5_PCR["D501"]
P7_D701 = P7_PCR["D701"]
WORKFLOW = ContactWorkflow("scMethyl-HiC", DPNII, "single nucleus after proximity ligation",
                           "biotin-fill", "bisulfite-PCR", capture=False)

POOL_FEATURE = feature("four_plex_inline_index", "sample_index", "whitelist",
                       whitelist="Li 2019 Supplementary Protocol AD002/006/008/010",
                       group="single_nucleus_pool")
I5_FEATURE = feature("p5_pcr_index", "sample_index", "unknown")
I7_FEATURE = feature("p7_pcr_index", "sample_index", "unknown")


def contact_product() -> Construct:
    return WORKFLOW.junction()


def restriction_end_view(*, filled: bool) -> Scene:
    """Representative opposing DpnII ends within the same chromatin preparation."""
    digest = WORKFLOW.digest()
    extension = digest.fill_in(biotin_base="A")
    left = Segment("locus A", digest.left_flank, placeholder=True)
    right = Segment("locus B", digest.right_flank, placeholder=True)
    left_overhang = Segment("left 5′ cohesive end", revcomp(DPNII.overhang), tag="me")
    right_overhang = Segment("right 5′ cohesive end", DPNII.overhang, tag="me")
    left_top = [left]
    left_bottom = [left_overhang, *complement_segments((left,))]
    right_top = [right_overhang, right]
    right_bottom = list(complement_segments((right,)))
    if filled:
        left_top.append(Segment("new left fill", extension.left_new_top, tag="me"))
        right_bottom.insert(0, Segment("new right fill", extension.right_new_bottom, tag="me"))

    view = Scene()
    view.strand("left top", left_top, label="left restriction fragment")
    view.anneal("left bottom", left_bottom, to="left top", pair=("locus A'", "locus A"),
                label="left restriction fragment")
    view.strand("right top", right_top, label="right restriction fragment")
    view.anneal("right bottom", right_bottom, to="right top", pair=("locus B'", "locus B"),
                label="right restriction fragment")
    if filled:
        view.mark("left top", "new left fill", "Klenow fill includes biotin-dA")
        view.mark("right bottom", "new right fill", "Klenow fill includes biotin-dA")
    else:
        view.overhang("left bottom", left_overhang.name, polarity="5-prime")
        view.overhang("right top", right_overhang.name, polarity="5-prime")
    return view


def random_primer(member: str = "AD002") -> Construct:
    if member not in INLINE_4PLEX:
        raise ValueError("random-primer member is outside the published four-plex set")
    return Construct((
        Segment("P5L 5′ handle", P5_RANDOM_PREFIX, tag="r1"),
        Segment("inline pool index", INLINE_4PLEX[member], tag="cbc", feature=POOL_FEATURE),
        Segment("random nonamer", "N" * 9, placeholder=True),
    ), name=f"/5SpC3/ P5L_{member} random primer")



P5_OVERLAP = next(n for n in range(len(P5_RANDOM_PREFIX), 0, -1)
                  if P5_PCR_TAIL.endswith(P5_RANDOM_PREFIX[:n]))


def converted_contact_parts(contact: Construct) -> tuple[Segment, ...]:
    """One selected strand in which both junction cytosines convert to deoxyuridine."""
    left, junction, right = contact.segments
    return (left, Segment("DpnII junction after complete conversion in the selected strand",
                           junction.top.replace("C", "U"), tag="me", inferred=True), right)


def contact_copy_parts(converted: tuple[Segment, ...]) -> tuple[Segment, ...]:
    left, junction, right = converted
    return (right, Segment("Copied converted DpnII junction", revcomp(junction.top),
                            tag="me", inferred=True), left)


def single_strand(name: str, parts: tuple[Segment, ...], *, mod5: str = "") -> Scene:
    strand = Scene()
    strand.strand("strand", parts, label=name, mod5=mod5)
    return strand


def adaptase_stub() -> tuple[Segment, ...]:
    """Split the successor's post-PCR adapter at the published P7L footprint."""
    full_adapter = revcomp(il.TRUSEQ_READ2)
    landing = revcomp(P7_PCR_TAIL)
    if not full_adapter.endswith(landing):
        raise ValueError("the candidate Adaptase stub does not contain the published P7L footprint")
    return (
        Segment("Inferred fixed Adaptase stub extension", full_adapter[:-len(landing)], inferred=True),
        Segment("Inferred Adaptase stub P7L template", landing, tag="r2", inferred=True),
    )


def adaptase_tail() -> Segment:
    return role("Variable synthetic Adaptase tail", inferred=True)


def index_primer(side: str) -> Construct:
    if side == "P5":
        flowcell, index, tail, identity, name = il.P5, P5_INDEXES["D501"], P5_PCR_TAIL, I5_FEATURE, "P5L_D501"
    else:
        flowcell, index, tail, identity, name = il.P7, P7_INDEXES["D701"], P7_PCR_TAIL, I7_FEATURE, "P7L_D701"
    return Construct((
        Segment(f"{side} flow-cell arm", flowcell, tag=side.lower()),
        Segment(f"{side} PCR index", index, tag="cbc", feature=identity),
        Segment(f"{side} PCR annealing arm", tail),
    ), name=name)



def final_library() -> Construct:
    """Representative published D501/D701/AD002 combination, not a claimed well assignment."""
    if not P5_D501.startswith(il.P5) or not P7_D701.startswith(il.P7):
        raise ValueError("published P5/P7 PCR primers disagree with canonical flow-cell arms")
    p5_index_start = len(il.P5)
    p5_index_end = p5_index_start + 8
    p7_index_start = len(il.P7)
    p7_index_end = p7_index_start + 8
    return Construct((
        Segment("P5 flow-cell arm", il.P5, tag="p5"),
        Segment("P5 PCR index, D501 example", P5_D501[p5_index_start:p5_index_end],
                tag="cbc", feature=I5_FEATURE),
        Segment("P5 PCR annealing arm", P5_D501[p5_index_end:], tag="r1"),
        Segment("copied random-primer handle", P5_RANDOM_PREFIX[P5_OVERLAP:], tag="r1"),
        Segment("inline pool index, AD002 example", INLINE_4PLEX["AD002"], tag="cbc",
                feature=POOL_FEATURE),
        Segment("random-primed tract", "N" * 9, placeholder=True),
        *contact_copy_parts(converted_contact_parts(contact_product())),
        Segment("Variable synthetic Adaptase tail", "...", placeholder=True, inferred=True),
        adaptase_stub()[0],
        Segment("P7 PCR annealing arm reverse complement", revcomp(P7_D701[p7_index_end:]),
                tag="r2"),
        Segment("P7 PCR index, D701 example, reverse complement",
                revcomp(P7_D701[p7_index_start:p7_index_end]), tag="cbc", feature=I7_FEATURE),
        Segment("P7 flow-cell arm reverse complement", revcomp(il.P7), tag="p7"),
    ), name="scMethyl-HiC dual-index library, representative published primers")


def protocol_graph() -> ProtocolGraph:
    g = ProtocolGraph(TITLE, authority=SOURCE)
    sample = g.input("sample", "crosslinked nuclei", MaterialKind.BIOLOGICAL,
                     state=molecule("nuclear chromatin", (role("chromosomal DNA"),)), primary=True)
    enzyme = g.input("dpnii", "DpnII", MaterialKind.CATALYST)
    cut = g.product("cut", "DpnII-digested chromatin", MaterialKind.MOLECULAR,
                    state=restriction_end_view(filled=False))
    g.react("digest", "Digest chromatin with DpnII", StepKind.DIGESTION,
            ((sample, InputRole.TEMPLATE), (enzyme, InputRole.CATALYST)), (cut,))
    biotin = g.input("biotin_dntp", "biotin-14-dATP fill-in nucleotide", MaterialKind.MOLECULAR)
    fill = g.input("fill_polymerase", "Klenow DNA polymerase I large fragment", MaterialKind.CATALYST)
    marked = g.product("marked", "biotin-filled restriction ends", MaterialKind.MOLECULAR,
                       state=restriction_end_view(filled=True))
    g.react("fill", "Fill restriction ends with biotin", StepKind.EXTENSION,
            ((cut, InputRole.TEMPLATE), (biotin, InputRole.STRUCTURAL),
             (fill, InputRole.CATALYST)), (marked,))
    ligase = g.input("contact_ligase", "T4 DNA ligase", MaterialKind.CATALYST)
    contact = g.product("contact", "proximity-ligated contacts", MaterialKind.MOLECULAR,
                        state=contact_product())
    g.react("proximity_ligate", "Join spatially adjacent restriction fragments",
            StepKind.PROXIMITY_LIGATION,
            ((marked, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)), (contact,))

    sorter = g.input("sorter", "DRAQ7-stained single-nucleus FACS sorting", MaterialKind.SELECTION)
    nucleus = g.product("nucleus", "one sorted contact-bearing nucleus", MaterialKind.MOLECULAR,
                        state=contact.state)
    excluded = g.product("other_nuclei", "other nuclei outside the traced well", MaterialKind.MOLECULAR)
    g.react("sort", "Sort one nucleus into each bisulfite well", StepKind.SAMPLING,
            ((contact, InputRole.TEMPLATE), (sorter, InputRole.SELECTION)),
            (nucleus, excluded), changes_molecule=False)
    g.mark_terminal(Terminal(excluded.id, Disposition.UNRESOLVED, "Other nuclei are outside this traced well; their later disposition is not represented."))
    bisulfite = g.input("bisulfite", "EZ-96 DNA Methylation-Direct conversion",
                        MaterialKind.CONDITION,
                        source="Li 2019 article Methods (D5020); Supplementary Protocol reagent list (D5023)")
    lambda_control = g.input("lambda_control", "0.5% sonicated unmethylated lambda DNA control", MaterialKind.MOLECULAR)
    lysis = g.input("lysis", "Zymo lysis buffer containing proteinase K (supplementary route)", MaterialKind.CONDITION)
    converted_parts = converted_contact_parts(nucleus.state)
    converted_view = single_strand("INFERRED — selected fully converted contact strand", converted_parts)
    converted_view.note("strand", "U denotes physical deoxyuridine. This example assumes conversion of "
                                 "both junction cytosines and leaves other methylation states open.")
    converted = g.product("converted", "bisulfite-converted contact DNA", MaterialKind.MOLECULAR,
                          state=converted_view)
    g.react("bisulfite_convert", "INFERRED — follow one converted DpnII junction",
            StepKind.CHEMICAL_CONVERSION,
            ((nucleus, InputRole.TEMPLATE), (lambda_control, InputRole.SPIKE_IN),
             (lysis, InputRole.CONDITION), (bisulfite, InputRole.CONDITION)), (converted,))

    primer_state = Scene()
    primer_state.strand("P5L_AD002", list(random_primer()), mod5="/5SpC3/")
    primers = g.input("random_primers", "published /5SpC3/ P5L indexed random-primer set",
                      MaterialKind.OLIGO, state=primer_state)
    klenow = g.input("klenow", "Klenow exo-minus", MaterialKind.CATALYST)
    junction_copy = contact_copy_parts(converted.state.strands["strand"].segs)
    primed = g.product("primed", "P5-tailed random-primed contact molecules",
                       MaterialKind.MOLECULAR,
                       state=single_strand("INFERRED — junction-spanning AD002 copy",
                                           (*random_primer(), *junction_copy), mod5="/5SpC3/"))
    dntps = g.input("random_priming_dntps", "dNTPs in the random-priming master mix",
                    MaterialKind.MOLECULAR)
    unused_primers = g.product("unused_random_primers", "Unincorporated P5L random primers",
                                MaterialKind.OLIGO, state=primer_state)
    unused_dntps = g.product("unused_priming_dntps", "Unincorporated random-priming dNTPs",
                              MaterialKind.MOLECULAR)
    g.react("random_prime", "INFERRED — one P5L random primer copies across the junction",
            StepKind.EXTENSION,
            ((converted, InputRole.TEMPLATE), (primers, InputRole.STRUCTURAL),
             (dntps, InputRole.STRUCTURAL), (klenow, InputRole.CATALYST)),
            (primed, unused_primers, unused_dntps))
    exo = g.input("exonuclease", "Exonuclease I", MaterialKind.CATALYST)
    sap = g.input("phosphatase", "shrimp alkaline phosphatase", MaterialKind.CATALYST)
    treated = g.product("enzyme_treated", "products after Exonuclease I/SAP treatment", MaterialKind.MOLECULAR, state=primed.state)
    g.react("enzyme_cleanup", "Digest residual primers with Exonuclease I and inactivate dNTPs with SAP",
            StepKind.CHEMICAL_CONVERSION,
            ((primed, InputRole.TEMPLATE), (unused_primers, InputRole.TEMPLATE),
             (unused_dntps, InputRole.TEMPLATE), (exo, InputRole.CATALYST), (sap, InputRole.CATALYST)), (treated,))
    spri = g.input("spri", "0.8x SPRI beads before four-plex pooling", MaterialKind.SELECTION)
    clean = g.product("clean", "AD002 reaction mixed with SPRI beads before washing", MaterialKind.MOLECULAR, state=primed.state)
    g.react("spri_binding", "Bind treated reaction to 0.8x SPRI beads before pooling",
            StepKind.BINDING, ((treated, InputRole.TEMPLATE), (spri, InputRole.SELECTION)), (clean,))
    # One AD002 well is traced above. The other three are parallel, separately
    # processed wells; make their material inputs explicit before pooling.
    other_plates = tuple(g.input(
        "clean_" + member.lower(), f"separately primed {member} reaction mixed with 0.8x SPRI beads",
        MaterialKind.MOLECULAR, state=single_strand(f"random-primed {member} copy",
                            (*random_primer(member), *junction_copy), mod5="/5SpC3/"),
        source=SUPPLEMENT + " (parallel indexed well population)")
        for member in ("AD006", "AD008", "AD010"))
    pooled = g.product("pooled", "four indexed reaction/bead mixtures pooled before washing",
                       MaterialKind.MOLECULAR, state=clean.state)
    g.react("pool_four", "Combine AD002, AD006, AD008 and AD010 plates for four-plex",
            StepKind.POOL, ((clean, InputRole.TEMPLATE),
                            *((plate, InputRole.TEMPLATE) for plate in other_plates)), (pooled,),
            changes_molecule=False)

    recovery_source = SUPPLEMENT + " (four-plex recovery, step 9)"
    washes = g.input("pool_washes", "80% ethanol for three pooled bead washes",
                     MaterialKind.CONDITION, source=recovery_source)
    washed = g.product("washed_pooled_beads", "Washed four-plex DNA on SPRI beads",
                       MaterialKind.MOLECULAR, state=pooled.state)
    wash_waste = g.product("pool_wash_waste", "Removed liquid and pooled bead washes",
                           MaterialKind.WASTE)
    g.react("wash_four_plex_beads", "Wash the pooled SPRI beads three times", StepKind.CLEANUP,
            ((pooled, InputRole.TEMPLATE), (washes, InputRole.CONDITION)),
            (washed, wash_waste), source=recovery_source)
    g.discard(wash_waste, "Removed while the retained DNA remains on the beads.")
    eb = g.input("pool_elution_buffer", "10 µL EB for four-plex DNA recovery",
                 MaterialKind.CONDITION, source=recovery_source)
    eluted = g.product("eluted_pool", "Recovered four-plex DNA eluate",
                       MaterialKind.MOLECULAR, state=washed.state)
    spent = g.product("pool_spent_beads", "SPRI beads excluded from the eluate",
                      MaterialKind.WASTE)
    g.react("recover_four_plex_eluate", "Elute the washed four-plex DNA",
            StepKind.CLEANUP, ((washed, InputRole.TEMPLATE), (eb, InputRole.CONDITION)),
            (eluted, spent), source=recovery_source)
    g.discard(spent, "Spent beads and unassigned retained material.")
    four_plex_scope = ("pool_washes", "wash_four_plex_beads", "pool_elution_buffer",
                       "recover_four_plex_eluate")
    g.declare_reviewed_scope(four_plex_scope, recovery_source)
    heat_chill = g.input("adaptase_denaturation_conditions", "Pre-Adaptase heat and immediate chill",
                         MaterialKind.CONDITION, source=SUPPLEMENT + " (step 11)")
    denatured = g.product("denatured_pool", "Denatured four-plex DNA ready for Adaptase",
                           MaterialKind.MOLECULAR, state=eluted.state)
    g.react("denature_before_adaptase", "Heat-denature and immediately chill the pooled eluate",
            StepKind.THERMAL_TREATMENT,
            ((eluted, InputRole.TEMPLATE), (heat_chill, InputRole.CONDITION)), (denatured,),
            source=SUPPLEMENT + " (steps 11–12)")
    adaptase = g.input("adaptase", "Swift Accel-NGS Adaptase Module 33096",
                       MaterialKind.CATALYST)
    stub = adaptase_stub()
    p7_stub = g.input("adaptase_p7_stub", "Candidate fixed stub inferred from the successor",
                      MaterialKind.ADAPTER, inferred=True,
                      state=single_strand("Inferred fixed stub sequence", stub),
                      source="IDT xGen Adaptase Module (2022), Appendices B and C; historical order unassigned")
    primed = denatured.state.strands["strand"].segs
    adapted_reference = Construct((*primed, adaptase_tail(), *stub),
                                   name="Inferred Adaptase-treated AD002 strand")
    adapted = g.product("adapted", "Adaptase-treated P7-side products",
                        MaterialKind.MOLECULAR, inferred=True,
                        source=SUPPLEMENT + " (tail and stub architecture inferred from IDT successor)",
                        state=single_strand(adapted_reference.name, tuple(adapted_reference),
                                           mod5="/5SpC3/"),
                        chemical_state=adapted_reference)
    g.react("adaptase_attach", "INFERRED — install a variable tail and fixed P7-side stub",
            StepKind.ADAPTER_ATTACHMENT,
            ((denatured, InputRole.TEMPLATE), (p7_stub, InputRole.STRUCTURAL),
             (adaptase, InputRole.CATALYST)), (adapted,))
    p5 = g.input("p5_pcr", "published P5L_D501–D508 PCR primer family",
                 MaterialKind.OLIGO, state=index_primer("P5"), source=SUPPLEMENT)
    p7 = g.input("p7_pcr", "published P7L_D701–D712 PCR primer family",
                 MaterialKind.OLIGO, state=index_primer("P7"), source=SUPPLEMENT)
    polymerase = g.input("pcr_polymerase", "KAPA HiFi HotStart PCR mix",
                         MaterialKind.CATALYST)
    p7_extension = PrimerExtension(
        adapted_reference, p7.state, len(P7_PCR_TAIL),
        "P7L binds the candidate stub derived from the same primer family’s successor library.",
    )
    p5_extension = PrimerExtension(
        p7_extension.product("INFERRED — first P7L-primed copy"),
        p5.state, P5_OVERLAP,
        "P5L binds the complement of the published random-primer handle on the preceding P7L copy.",
    )
    p7_copy = g.product("first_p7_copy", "inferred first P7L-primed daughter strand",
                        MaterialKind.MOLECULAR,
                        state=single_strand(p5_extension.template.name, tuple(p5_extension.template)),
                        chemical_state=p5_extension.template, inferred=True, source=SUPPLEMENT)
    native = g.product("adapted_parent", "Adaptase-treated parental strand retained in the PCR",
                       MaterialKind.MOLECULAR, state=adapted.state, source=SUPPLEMENT)
    g.react("first_p7_extension", "INFERRED — initial P7L copying within the indexing PCR",
            StepKind.EXTENSION,
            ((adapted, InputRole.TEMPLATE), (p7, InputRole.STRUCTURAL),
             (polymerase, InputRole.CATALYST)), (p7_copy, native), geometry=p7_extension)
    computed_copy = p5_extension.product("first P5L-primed copy")
    p5_product = Construct([replace(part, inferred=True) for part in computed_copy],
                           name=computed_copy.name)
    first_p5 = g.product("first_p5_copy", p5_product.name, MaterialKind.MOLECULAR,
                         state=single_strand(p5_product.name, tuple(p5_product)),
                         chemical_state=p5_product, source=SUPPLEMENT)
    paired = Scene()
    paired.strand("P5L copy", list(p5_product), label="P5L daughter")
    p7_strand = p5_extension.template
    paired.anneal("P7L copy", list(p7_strand), to="P5L copy",
                  pair=(p7_strand.segments[0].name, p5_product.segments[-1].name),
                  unpaired=tuple(part.name for part in p7_strand if part.is_role_token()),
                  label="representative preceding P7L daughter")
    first_p7_retained = g.product("retained_p7_copy", "P7L daughter retained after P5L extension",
                                  MaterialKind.MOLECULAR, state=p7_copy.state, source=SUPPLEMENT)
    g.react("first_p5_extension", "P5L copying within the same indexing PCR",
            StepKind.EXTENSION,
            ((p7_copy, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL),
             (polymerase, InputRole.CATALYST)), (first_p5, first_p7_retained), geometry=p5_extension,
            source=SUPPLEMENT)
    g.annotate(DetailView(first_p5.id, "INFERRED — P5L and P7L founding copies",
                          "The preceding and new copies share this overlap on a selected "
                          "molecule class. The historical Adaptase junction remains open.",
                          state=paired))
    library_model = final_library()
    for copied, displayed in zip(p5_product, library_model, strict=True):
        if (copied.placeholder != displayed.placeholder or copied.feature != displayed.feature
                or not copied.placeholder and copied.top != displayed.top):
            raise ValueError(f"Final library does not preserve the checked P5L copy at {displayed.name}")
    library = g.product("amplified", library_model.name, MaterialKind.MOLECULAR,
                        state=library_model, inferred=True,
                        source=SUPPLEMENT + " (representative D501/D701/AD002 primers)")
    g.react("index_pcr", "INFERRED P7L contact — continue the same indexing PCR (17 cycles total)",
            StepKind.PCR,
            ((first_p5, InputRole.TEMPLATE), (first_p7_retained, InputRole.TEMPLATE),
             (native, InputRole.TEMPLATE), (p5, InputRole.STRUCTURAL), (p7, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
            (library,), geometry=StrandPCRGeometry(
                first_p5.state,
                (PCRStrandContact("strand", p7.id, p7.state, len(P7_PCR_TAIL)),),
                "The P5L copy now includes the reverse complement of the supplied P7L tail. "
                "The first contact on Adaptase DNA uses the separately inferred successor-derived stub.",
                template_id=first_p5.id))
    selected = library
    for pass_number in (1, 2):
        prefix = f"final_cleanup_{pass_number}"
        beads = g.input(prefix + "_beads", f"Fresh SPRI beads for round {pass_number}",
                        MaterialKind.SELECTION, source=SUPPLEMENT)
        eluate = g.product(prefix + "_eluate", f"Indexed DNA recovered in round {pass_number}",
                           MaterialKind.MOLECULAR, state=selected.state, inferred=selected.inferred)
        excluded = g.product(prefix + "_excluded", "Fractions not recovered in the SPRI eluate",
                             MaterialKind.WASTE)
        g.react(prefix, f"Recover indexed DNA in SPRI round {pass_number}", StepKind.CLEANUP,
                ((selected, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                (eluate, excluded), source=SUPPLEMENT)
        g.discard(excluded, "Excluded during bead cleanup.")
        selected = eluate
    peers = g.input("peer_indexed_libraries", "Other independently prepared indexed libraries",
                    MaterialKind.MOLECULAR, source=SOURCE)
    sequencing_pool = g.product("indexed_library_pool", "Multiplexed scMethyl-HiC library pool",
                                MaterialKind.LIBRARY, state=library.state, inferred=True)
    g.react("pool_libraries", "Pool recovered indexed libraries for sequencing",
            StepKind.POOL, ((selected, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
            (sequencing_pool,), source=SOURCE)
    finishing_source = SOURCE + " (Single cell Methyl-HiC and Sequencing of DNA libraries)"
    size_rule = g.input("pooled_size_selection_rule", "Single-cell pool size selection; bounds unreported in Methods",
                        MaterialKind.SELECTION, source=finishing_source)
    size_selected = g.product("size_selected_pool", "Size-selected indexed scMethyl-HiC pool",
                              MaterialKind.LIBRARY, state=library.state, inferred=True)
    excluded = g.product("excluded_pool_sizes", "Material outside the retained size fraction",
                         MaterialKind.MOLECULAR)
    g.react("select_pool_sizes", "Size-select the pooled indexed libraries", StepKind.SELECTION,
            ((sequencing_pool, InputRole.TEMPLATE), (size_rule, InputRole.SELECTION)),
            (size_selected, excluded), changes_molecule=False, source=finishing_source)
    g.mark_terminal(Terminal(excluded.id, Disposition.UNRESOLVED,
                             "The single-cell Methods do not specify the fate of excluded sizes."))
    qc = g.product("pool_quantification_sample", "Library quantification sample", MaterialKind.QC)
    retained = g.product("library", "Size-selected pool retained for sequencing",
                         MaterialKind.LIBRARY, state=library.state, inferred=True)
    g.react("allocate_pool_quantification", "Reserve material for library quantification", StepKind.SPLIT,
            ((size_selected, InputRole.TEMPLATE),), (qc, retained), changes_molecule=False,
            source=finishing_source)
    quantification = g.input(
        "pool_quantification_method", "qPCR and TapeStation quantification reported in the sequencing Methods",
        MaterialKind.CONDITION, source=finishing_source)
    measurement = g.product("pool_quantification_result", "Analytical pool measurement",
                            MaterialKind.QC)
    g.react("measure_pool", "Measure the aliquot reserved for library quantification", StepKind.GENERIC,
            ((qc, InputRole.TEMPLATE), (quantification, InputRole.CONDITION)), (measurement,),
            changes_molecule=False, source=finishing_source)
    g.mark_terminal(Terminal(measurement.id, Disposition.QC,
                             "The single-cell supplement also allows fluorometry for cleaned eluate. "
                             "Aliquot volumes and assay assignments are unspecified."))
    g.sequence(retained, SequencingPlan(
        library=retained.state, primers=(sp.TRUSEQ["R1"], sp.TRUSEQ["R2"]),
        acquired_roles=("Read 1", "Read 2"),
        read_uses={"Read 1": "include", "Read 2": "include"},
        unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
        limitation="The published Methods report paired-end HiSeq 2500 or 4000 acquisition. "
                   "GEO GSM3359970/SRX4626260 identifies HiSeq 4000 for one pool of primed F123 "
                   "cells. The processed BED filenames identify demultiplexed members without "
                   "assigning physical index reads or cycle counts. The Read 1 site is reconstructed "
                   "from published orders. The compatible Read 2 site is inferred from the "
                   "successor stub and faces the variable synthetic tail."))
    g.declare_reviewed_scope(
        (target for target in (*g.steps, *g.materials) if target not in four_plex_scope), SOURCE)
    return g.require_publishable()


def render_page() -> str:
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations

    g = protocol_graph()
    contact = contact_product()
    rows = duplex_rows(contact, label="one contact")
    left_label = len("one contact") + 1 + len("5'- ")
    contact_rows = [*rows[:2], junction_row(contact, "locus A", "contact junction",
                    "ligation", prefix_width=left_label), *rows[2:]]
    inferred_stub_extension, _ = adaptase_stub()
    oligos = [("P5L_AD002 random primer", "/5SpC3/" + P5_RANDOM_PREFIX +
               INLINE_4PLEX["AD002"] + "(N1:25252525)(N1)×8"),
              ("P5L_D501 indexing PCR", P5_D501),
              ("P7L_D701 indexing PCR", P7_D701)]
    oligo_html = "".join(f'<li><strong>{html.escape(name)}</strong> <code>{html.escape(seq)}</code></li>'
                         for name, seq in oligos)
    plan, = g.sequencing.values()
    r1 = sp.section(plan.library, plan.primers, heading="Computed read sites on the representative library",
                    intro="The published P5L and random-primer handles form the Read 1 site. "
                          "The inferred fixed Adaptase stub supplies the compatible Read 2 site. "
                          "Read 2 faces the variable synthetic tail before the genomic insert.",
                    required_roles=plan.required_roles, show_read_content=False)
    readout = sp.read_content_table(
        plan.library, plan.primers, plan.read_lengths, plan.read_uses, plan.acquired_roles,
        unassigned_roles=plan.unassigned_roles, read_length_basis=plan.read_length_basis)
    return "\n".join((
        head(TITLE), '<div class="wrap" data-protocol-complete="true">',
        f'<h1>{html.escape(TITLE)}</h1>',
        '<p class="research-notes"><a href="01_scmethyl-hic.html">Research notes</a></p>',
        info(f'Defining source: <a href="{SOURCE}">Li et al., <i>Nature Methods</i> (2019)</a>; '
             'original Supplementary Protocol, single-cell branch and oligo table.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p><strong>Read 1 and Read 2</strong> identify contacting loci and provide '
        'the bases used to call DNA methylation. Read 1 passes the inline pool tag. '
        'Read 2 passes the inferred Adaptase tail. The P5 and P7 tags identify '
        'indexed material. Physical index acquisition remains unassigned.</p>',
        panel(duplex_rows(plan.library, label="library"), cls="long",
              caption="Representative D501, D701 and AD002 library. INFERRED — fixed "
                      "P7 stub, variable synthetic tail and copied converted junction."),
        info('The depicted P7 stub comes from a 2022 successor guide. '
             'The exact 2019 Swift reagent sequence and its synthetic tail remain unassigned.'),
        '<details><summary>Read settings and Adaptase reconstruction</summary>',
        readout,
        info(f'INFERRED — the 2022 successor manual prints the completed adapter and matching '
             f'P7L primer family. The inferred stub contains the adjacent fixed sequence '
             f'<code>{inferred_stub_extension.top}</code> and the P7L binding tract. The exact '
             f'2019 Swift reagent sequence, tail sequence and length, and assignment to wells remain open.'),
        '<p>' + html.escape(plan.limitation) + '</p>',
        '</details>',
        '<h2>From the DpnII contact junction to the indexed library</h2>',
        '<p>Filled DpnII ends form the contact junction. In the illustrated conversion, '
        'junction cytosines become deoxyuridine. The indexed P5L primer copies the '
        'converted strand, Adaptase adds the P7-side template, and indexing PCR completes '
        'both ends. Size selection retains the library for sequencing.</p>',
        info('The main Methods and supplementary reagent list specify DpnII. The shared '
             'fill-in step says to inactivate MboI. The model uses DpnII, and the intended '
             'heat-inactivation instruction remains open.'),
        protocol_graph_panels(g, cls="long", collapse_precursors=True, first_view=(
            ("contact", "cut"),
            ("primed", "nucleus"),
            ("pooled", "clean"),
            ("amplified", "denatured_pool"),
            ("size_selected_pool", "indexed_library_pool"),
        )),
        '<details><summary>Bisulfite kit and sorting source discrepancies</summary>',
        info("SOURCE DISCREPANCY — The article's single-cell Methods (PMC6765429 "
             "extracted line 85) names Zymo D5020; the Supplementary Protocol reagent "
             "list (MOESM1 lines 202–204) names D5023, deep-well format. The graph "
             "uses their shared EZ-96 DNA Methylation-Direct kit family; the catalogue "
             "number used for each preparation is unresolved."),
        info("SOURCE DISCREPANCY — The article's single-cell Methods describe 9 µL PBS per "
             "sorting well. The detailed protocol specifies 10 µL Zymo lysis buffer with "
             "proteinase K and fragmented lambda DNA. The graph follows the detailed protocol."),
        '</details>',
        '<details><summary>Reaction settings and analytical aliquot</summary>',
        '<p>The source specifies 17 index-PCR cycles and two final 0.8× SPRI purifications.</p>',
        info("A separate analytical aliquot represents qPCR and TapeStation quantification "
             "of the size-selected pool. The main Methods report those assays, and the "
             "single-cell protocol also permits fluorometry on a cleaned eluate. Production "
             "sequencing uses the independently retained pool."),
        '</details>',
        '<details><summary>Published oligos</summary>', '<ul>' + oligo_html + '</ul>',
        '<p>The source prints four P5L random-primer members, eight P5L PCR members and '
        'twelve P7L PCR members. The displayed three are representative published members, '
        'not a recorded assignment. The first random N uses the source’s synthesis notation.</p>',
        '</details>',
        '<details><summary>Contact product and primer landing sites</summary>',
        '<h2>Proximity-ligation product</h2>',
        panel(contact_rows, cls="small", caption="DpnII filled contact junction; ** marks the ligation."),
        render_annotations(g, AnnotationSlot.AFTER_WORKFLOW),
        r1,
        '</details>',
        '<details><summary>Source review and reagent version</summary>',
        '<p>Source boundary: two independent readers checked the article, every listed supplement, '
        'the 2021 Swift-to-IDT product mapping and the 2022 IDT Adaptase successor guide. '
        'The version-matched 2019 Swift manual remains unavailable; the successor guide describes '
        'a related stub and synthetic tail but does not establish the exact 2019 reagent sequence. '
        'The <a href="01_scmethyl-hic.html">source checklist</a> records each link and its status.</p>',
        '</details>',
        '</div>'))


def selftest() -> None:
    c = Check()
    c.section("scMethyl-HiC source and branch behavior")
    c("four published pool indexes", tuple(INLINE_4PLEX),
      ("AD002", "AD006", "AD008", "AD010"))
    data = data_root()
    original = Source(data / "sources" / HERE.parent.name /
        "s41592-019-0502-z_41592_2019_502_MOESM1_ESM.pdf.txt",
        "Li et al. 2019 Springer Supplementary Protocol, MOESM1; tools/get_sources.py --doi 10.1038/s41592-019-0502-z")
    if have(c, original, label="source transcription of single-cell primer families"):
        oligos = re.sub(r"\s+", "", original.path.read_text(encoding="utf-8"))
        c("all P5 and P7 PCR primer members transcribed",
          (all(seq in oligos for seq in P5_PCR.values()),
           all(seq in oligos for seq in P7_PCR.values())), (True, True))
        c("all four modified random primers present in source",
          all("/5SpC3/" + P5_RANDOM_PREFIX + value in oligos
              for value in INLINE_4PLEX.values()), True)
    c("D501 and D701 index slices are derived from P5/P7 arms",
      (next(s.top for s in final_library() if s.name == "P5 PCR index, D501 example"),
       revcomp(next(s.top for s in final_library()
                    if s.name == "P7 PCR index, D701 example, reverse complement"))),
      (P5_D501[len(il.P5):len(il.P5)+8], P7_D701[len(il.P7):len(il.P7)+8]))
    c("Read 1 lands on representative library", sp.locate(final_library(), sp.TRUSEQ["R1"]) is not None, True)
    read2 = sp.locate(final_library(), sp.TRUSEQ["R2"], min_anneal=len(sp.TRUSEQ["R2"].seq))
    c("Inferred full Read 2 contact reaches the variable Adaptase tail",
      (read2.free5, read2.reads_from), (0, "Variable synthetic Adaptase tail"))
    c.report()
