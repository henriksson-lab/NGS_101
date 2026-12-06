"""Safe-SeqS exogenous-UID library model (Kinde et al. 2011, CTNNB1 assay).

Oligo bases are transcribed from SI Table S4 (page 10 of 10, "CTNNB1 mutations in
DNA from normal human cells") as reproduced in the original-facsimile PTAB exhibit
(local download-documents.pdf, exhibit pages 0015-0016).  The table is an image, so
these strings were read visually from the rendered page (2026-10-17 bounded pass)
and are not reachable by the text-based source-oligo guard. The library-PCR
landing geometry is checked against the UID-tagged precursor.
"""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))

from batch_ngs import seg
from chemdraw import Construct, Scene, feature, inline_sequence, revcomp
import illumina as il
import seqprimers as sp

TITLE = "Safe-SeqS — single-strand UID-family consensus"
NOTES = "01_safe_seqs.html"
SOURCE = ('Defining source: <a href="https://doi.org/10.1073/pnas.1105422108">'
          'Kinde et al., <i>PNAS</i> 108:9530 (2011)</a>, Methods and SI Materials and '
          'Methods; oligos from SI Table S4 (CTNNB1 assay).')
SUMMARY = ("A random UID is installed by two cycles of target-specific PCR before bulk "
           "amplification. Redundant reads with one UID form a molecular family, so late "
           "PCR and sequencing errors can be rejected before rare variants are counted.")
CAVEAT = ("Oligo bases are a visual transcription of the image-only SI Table S4 (as "
          "reproduced in a patent-office exhibit of the original PNAS SI); they were visually "
          "checked again during the library-PCR audit and are not reachable by the repository's text-based transcription "
          "guard. The page draws the CTNNB1 exogenous-UID assay (14-nt UID, index on the "
          "reverse library primer). Other Table S4 assays differ: the polymerase-fidelity "
          "and mitochondrial assays place the index on the forward (P5-side) primer, and "
          "the endogenous-UID capture and inverse-PCR libraries use ligated adapters. "
          "The CTNNB1 amplicon interior between the two target arms is not given in the "
          "inspected sources and is drawn as a placeholder.")

# --- SI Table S4, CTNNB1 block, 5'->3' as printed ----------------------------------
FWD_TAG = "CGACGTAAAACGACGGCCAGT"          # black "universal sequence", UID primer 5' end
REV_TAG = "CACACAGGAAACAGCTATGACCATG"      # black universal sequence on the reverse primer
CTNNB1_FWD_ARM = "GCAGCAACAGTCTTACCTGGACT"  # blue: complementary to template
CTNNB1_REV_ARM = "TCCACATCCTCTTCCTCAGGATT"  # blue: complementary to template
UID_LENGTH = 14                             # green N run (12 or 14 N across the study)
# Library amplification rev-1 ... rev-10: P7 graft + purple experiment index + tag.
REV_INDICES = ("ATCACG", "CGATGT", "TGACCA", "GCCAAT", "CAGATC",
               "ACTTGA", "GATCAG", "TAGCTT", "GGCTAC", "CTTGTA")
SEQ_PRIMER = "CGACGTAAAACGACGGCCAGT"       # "to read UID and internal sequences"
INDEX_PRIMER = "CATGGTCATAGCTGTTTCCTGTGTG"  # "to read experiment indexes"
# Written forms with the two 3'-terminal phosphorothioate linkages (*).
LIB_FOR_WRITTEN = il.P5 + FWD_TAG[:-2] + "*" + FWD_TAG[-2] + "*" + FWD_TAG[-1]
LIB_REV_WRITTEN = (il.P7 + "{index}" + REV_TAG[:-2] + "*" + REV_TAG[-2]
                   + "*" + REV_TAG[-1])
if SEQ_PRIMER != FWD_TAG:
    raise ValueError("Table S4 sequencing primer should equal the forward universal tag")
if INDEX_PRIMER != revcomp(REV_TAG):
    raise ValueError("Table S4 index primer should be the reverse complement of the reverse tag")

UID = feature("safe_seqs_uid", "umi", "random",
              note="14 random nucleotides 5' of the CTNNB1 forward arm (Table S4)")
SAMPLE_INDEX = feature("safe_seqs_experiment_index", "sample_index", "fixed",
                       note="one of ten 6-nt indices on library amplification rev-1..rev-10")
_SRC = "Kinde et al. 2011 SI Table S4 (CTNNB1 block)"


def _uid():
    return seg(f"{UID_LENGTH}-nt UID", "N" * UID_LENGTH, "umi", placeholder=True, feature=UID)


def _interior():
    return seg("CTNNB1 amplicon interior (not given)", "X" * 24, placeholder=True)


def family_template() -> Construct:
    return Construct([
        seg("forward universal tag", FWD_TAG, "r1"),
        _uid(),
        seg("CTNNB1 forward arm", CTNNB1_FWD_ARM, "me"),
        _interior(),
        seg("CTNNB1 reverse arm (rc)", revcomp(CTNNB1_REV_ARM), "me"),
        seg("reverse universal tag (rc)", revcomp(REV_TAG), "r2"),
    ], name="UID-tagged CTNNB1 duplex")


def final_library() -> Construct:
    return Construct([
        seg("P5 grafting sequence", il.P5, "p5"),
        *family_template(),
        seg("experiment index (rc)", "I" * 6, "cbc", placeholder=True, feature=SAMPLE_INDEX),
        seg("P7 grafting sequence (rc)", il.P7_RC, "p7"),
    ], name="Safe-SeqS CTNNB1 sequencing library")


FINAL_LIBRARY = final_library()
SEQ_PRIMERS = (
    sp.custom("Read 1", "Safe-SeqS sequencing primer", SEQ_PRIMER, _SRC,
              "Reads the UID and then the CTNNB1 target."),
    sp.custom("Index 1 (i7)", "Safe-SeqS index primer", INDEX_PRIMER, _SRC,
              "Reads the experiment index adjacent to the P7 graft."),
)
_problems = sp.verify(FINAL_LIBRARY, SEQ_PRIMERS,
                      required_roles=tuple(p.role for p in SEQ_PRIMERS))
if _problems:
    raise ValueError("; ".join(_problems))
FINAL_CAPTION = ("Library as installed by the Table S4 primers: P5 graft, forward universal "
                 "tag, 14-nt UID, CTNNB1 amplicon, reverse universal tag, 6-nt experiment "
                 "index and P7 graft. The amplicon interior is a placeholder.")
SEQUENCING_INTRO = ("Illumina GA IIx; the SI reports read lengths of 36–73 bases across "
                    "experiments without assigning one to this assay, so no cycle count is "
                    "drawn. Table S4 lists a custom sequencing primer (equal to the forward "
                    "tag) and an index primer (reverse complement of the reverse tag); no "
                    "second genomic read is described.")


def oligos():
    rev1 = LIB_REV_WRITTEN.format(index=REV_INDICES[0])
    return (
        "<p>UID assignment amplification, for: "
        + inline_sequence(FWD_TAG + "N" * UID_LENGTH + CTNNB1_FWD_ARM) + "</p>",
        "<p>UID assignment amplification, rev: "
        + inline_sequence(REV_TAG + CTNNB1_REV_ARM) + "</p>",
        "<p>Library amplification, for: " + inline_sequence(LIB_FOR_WRITTEN) + "</p>",
        "<p>Library amplification, rev-1: " + inline_sequence(rev1)
        + " (rev-2…rev-10 replace the index " + REV_INDICES[0] + " with "
        + ", ".join(REV_INDICES[1:]) + ")</p>",
        "<p>Sequencing primer: " + inline_sequence(SEQ_PRIMER)
        + " · Index primer: " + inline_sequence(INDEX_PRIMER) + "</p>",
        "<p>* phosphorothioate linkage (Table S4 legend).</p>",
    )


def assignment_scene() -> Scene:
    template = [seg("CTNNB1 target body", "X" * 16, placeholder=True),
                seg("forward-arm site", revcomp(CTNNB1_FWD_ARM), "me")]
    primer = [seg("forward universal tag", FWD_TAG, "r1"), _uid(),
              seg("CTNNB1 forward arm", CTNNB1_FWD_ARM, "me")]
    sc = Scene()
    sc.strand("template", template, label="one CTNNB1 template strand")
    sc.anneal("UID primer", primer, to="template",
              pair=("CTNNB1 forward arm", "forward-arm site"),
              label="UID assignment primer (for)",
              unpaired=("forward universal tag", f"{UID_LENGTH}-nt UID"), above=True)
    sc.arrow("UID primer", "2 cycles, Phusion Hot Start II")
    sc.mark("UID primer", f"{UID_LENGTH}-nt UID", "one UID per template strand")
    sc.labels("UID primer")
    return sc




from pcr import PCRGeometry, PCRPrimer
from protocol_graph import Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
from protocol_model import molecule, role


def safe_seqs_graph(authority: str, final: Construct, primers) -> ProtocolGraph:
    graph = ProtocolGraph(TITLE, authority=authority)
    target = graph.input("target_dna", "genomic DNA (normal human cells), quantified by digital PCR",
                         MaterialKind.BIOLOGICAL,
                         state=molecule("target DNA", (role("CTNNB1 target strands"),)), primary=True)
    uid_primer = graph.input("uid_primer", "UID assignment amplification, for (tag-N14-CTNNB1 arm)",
                             MaterialKind.OLIGO)
    opposing = graph.input("opposing_primer", "UID assignment amplification, rev (tag-CTNNB1 arm)",
                           MaterialKind.OLIGO)
    assignment_pol = graph.input("assignment_polymerase", "Phusion Hot Start II (2 U)",
                                 MaterialKind.CATALYST)
    assignment_source = authority + " Supplementary Methods, UID assignment PCR"
    assignment_buffer = graph.input("assignment_hf_buffer", "Phusion HF buffer (1× final)",
                                    MaterialKind.CONDITION, source=assignment_source)
    assignment_dntps = graph.input("assignment_dntps", "dNTPs (0.25 mM)",
                                   MaterialKind.MOLECULAR, source=assignment_source)
    graph.declare_reviewed_scope((assignment_buffer.id, assignment_dntps.id), assignment_source)
    family = family_template()
    assigned = graph.product("uid_assigned", "UID-tagged CTNNB1 fragments",
                             MaterialKind.MOLECULAR, state=family)
    graph.react("assign_uid",
                "Assign UIDs: 98 °C 30 s, then 2 cycles of 98 °C 10 s / 61 °C 120 s / 72 °C 10 s",
                StepKind.PCR,
                ((target, InputRole.TEMPLATE), (uid_primer, InputRole.STRUCTURAL),
                 (opposing, InputRole.STRUCTURAL),
                 (assignment_pol, InputRole.CATALYST), (assignment_buffer, InputRole.CONDITION),
                 (assignment_dntps, InputRole.STRUCTURAL)), (assigned,),
                geometry=PCRGeometry.unavailable(
                    assignment_scene(), reason="The target-specific starting duplex is only locally represented."))
    exoi = graph.input("exonuclease_i", "Exonuclease I (60 U, Enzymatics)",
                       MaterialKind.CATALYST)
    cleared = graph.product("primer_cleared", "primer-cleared UID-tagged fragments",
                            MaterialKind.MOLECULAR, state=family)
    excess = graph.product("digested_primers", "digested excess UID-assignment primers",
                           MaterialKind.MOLECULAR)
    graph.react("remove_excess_primers",
                "Digest single-stranded primers with Exonuclease I, 37 °C 1 h; 98 °C 5 min",
                StepKind.DIGESTION,
                ((assigned, InputRole.TEMPLATE), (exoi, InputRole.CATALYST)),
                (cleared, excess))
    graph.mark_terminal(Terminal(excess.id,Disposition.UNRESOLVED,
                                 "Digestion products remain in the well before the second PCR."))
    forward_primer = PCRPrimer("Library amplification for", LIB_FOR_WRITTEN.replace("*", ""),
                               anneal_nt=len(FWD_TAG))
    reverse_order = LIB_REV_WRITTEN.format(index=REV_INDICES[0])
    reverse_primer = PCRPrimer("Library amplification rev-1 (representative)",
                               reverse_order.replace("*", ""), anneal_nt=len(REV_TAG))
    universal_f = graph.input(
        "universal_forward", "Library amplification for, with 3′ phosphorothioates",
        MaterialKind.OLIGO, state=Construct([seg("forward primer", forward_primer.sequence)]),
        chemical_state={"order": LIB_FOR_WRITTEN})
    universal_r = graph.input(
        "universal_reverse", "Library amplification rev-1, representative of rev-1…10",
        MaterialKind.OLIGO, state=Construct([seg("reverse primer", reverse_primer.sequence)]),
        chemical_state={"order": reverse_order})
    family_pol = graph.input("family_polymerase", "Phusion polymerase carried over from UID assignment",
                             MaterialKind.CATALYST)
    amplified = graph.product("amplified", "redundantly amplified UID families",
                              MaterialKind.MOLECULAR, state=final)
    graph.react("amplify_families",
                "Add 0.5 µM library primers; 25 cycles of 98 °C 10 s / 72 °C 15 s",
                StepKind.PCR,
                ((cleared, InputRole.TEMPLATE), (universal_f, InputRole.STRUCTURAL),
                 (universal_r, InputRole.STRUCTURAL), (family_pol, InputRole.CATALYST)),
                (amplified,), geometry=PCRGeometry.exact(
                    family, forward_primer, reverse_primer,
                    statement="Table S4 primers bind the inherited universal tags. "
                    "The indexed reverse primer shown is rev-1; the UID and "
                    "CTNNB1 interior remain symbolic."))
    peers = graph.input("other_amplified_wells", "Other indexed PCR wells",MaterialKind.MOLECULAR)
    pool = graph.product("consolidated_wells", "Consolidated Safe-SeqS amplicons",
                         MaterialKind.MOLECULAR,state=amplified.state)
    graph.react("pool_wells","Consolidate PCR wells",StepKind.POOL,
                ((amplified,InputRole.TEMPLATE),(peers,InputRole.TEMPLATE)),(pool,),changes_molecule=False)
    column = graph.input("cleanup_column","QIAquick PCR Purification Kit",MaterialKind.SELECTION)
    eluate = graph.product("column_eluate","Purified PCR pool in EB",MaterialKind.MOLECULAR,state=pool.state)
    waste = graph.product("column_waste","Removed column fractions",MaterialKind.WASTE)
    graph.react("purify_pcr_pool","Purify the consolidated PCR pool on a QIAquick column",StepKind.CLEANUP,
                ((pool,InputRole.TEMPLATE),(column,InputRole.SELECTION)),(eluate,waste),changes_molecule=False)
    graph.discard(waste,"Excluded from the column eluate.")
    gel = graph.input("page_gel","10% TBE polyacrylamide gel",MaterialKind.SELECTION)
    band = graph.product("excised_band","Excised expected-size fragments",MaterialKind.MOLECULAR,state=eluate.state)
    rejected = graph.product("gel_rejected","Fragments outside the excised band",MaterialKind.WASTE)
    graph.react("select_expected_band","Excise the expected-size PAGE band",StepKind.SELECTION,
                ((eluate,InputRole.TEMPLATE),(gel,InputRole.SELECTION)),(band,rejected),changes_molecule=False)
    graph.discard(rejected,"Left in the uncollected gel.")
    recovered = graph.product("recovered_library", "Size-selected Safe-SeqS CTNNB1 eluate",
                              MaterialKind.LIBRARY, state=band.state)
    residue = graph.product("gel_residue","Unrecovered gel residue",MaterialKind.WASTE)
    gel_elution = graph.input("gel_elution","Cited gel-elution workup",MaterialKind.CONDITION)
    graph.react("purify_library","Crush the excised gel and recover the library eluate",StepKind.EXTRACTION,
                ((band,InputRole.TEMPLATE),(gel_elution,InputRole.CONDITION)),(recovered,residue),changes_molecule=False)
    graph.discard(residue,"Excluded from the recovered library.")
    sequencing_source = "Kinde et al., Materials and Methods, Sequencing, and Supplementary Table S4"
    sequencer = graph.input("ga2x", "Illumina GA IIx flow cell", MaterialKind.CONDITION,
                            source=sequencing_source)
    library = graph.product("library", "Retained CTNNB1 library at sequencing",
                            MaterialKind.LIBRARY, state=recovered.state)
    graph.react("load_ga2x", "Submit the recovered library to the GA IIx flow cell",
                StepKind.GENERIC, ((recovered, InputRole.TEMPLATE), (sequencer, InputRole.CONDITION)),
                (library,), changes_molecule=False, source=sequencing_source)
    graph.declare_reviewed_scope(("ga2x", "load_ga2x"), sequencing_source)
    graph.sequence(library, SequencingPlan(
        library=library.state, primers=tuple(primers),
        acquired_roles=tuple(p.role for p in primers),
        read_uses={"Read 1": "extract_then_include", "Index 1 (i7)": "demultiplex"},
        limitation="Read 1 supplies the exogenous UID and target interval. UID-family grouping "
                   "follows acquisition. The supplement reports different read lengths across "
                   "experiments. CTNNB1-specific cycles and instrument index settings remain open."))
    graph.declare_reviewed_scope([
        "target_dna", "uid_primer", "opposing_primer", "assignment_polymerase",
        "assign_uid", "exonuclease_i", "primer_cleared", "digested_primers",
        "remove_excess_primers", "universal_forward", "universal_reverse",
        "family_polymerase", "amplify_families", "amplified", "other_amplified_wells", "pool_wells", "cleanup_column", "purify_pcr_pool",
        "page_gel", "select_expected_band",
        "gel_elution", "purify_library", "gel_rejected", "library"], authority)
    return graph.require_publishable()


def protocol_graph():
    return safe_seqs_graph(SOURCE, FINAL_LIBRARY, SEQ_PRIMERS)
