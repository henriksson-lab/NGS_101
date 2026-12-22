"""Shared topology and published oligos for Oxford Nanopore libraries.

The current ONT Chemistry Technical Document publishes several adapter and cDNA-kit
oligos, but not the complete motor-bearing assembly.  Keeping those two evidence states
separate here prevents pages from either hiding published sequence or inventing the
undisclosed motor/attachment structure.
"""
from __future__ import annotations

from dataclasses import dataclass

from chemdraw import Construct, Row, Scene, Segment
from protocol_graph import SequencingPlan


# Oxford Nanopore, Chemistry Technical Document CHTD_500 v1 rev AV (24 July
# 2026), section 15.  All strings are written 5' to 3'.
LA_TOP = "CCTGTACTTCGTTCAGTTACGTATTGCT"
LA_BOTTOM = "GCAATACGTAACTGAACGAAGTACAGG"
NATIVE_ADAPTER_BOTTOM = "ACGTAACTGAACGAAGTACAGG"
RAPID_ADAPTER = LA_TOP
RTP = "CTTGCCTGTCGCTCTATCTTCAGAGGAG"
CRTA = "CTTGCGGGCGGCGGACTCTCCTCTGAAGATAGAGCGACAGGCAAG"
SSPII_HANDLE = "TTTCTGTTGGTGCTGATATTGCT"
SSPII_UMI = "TTVVVVTTVVVVTTVVVVTTVVVVTTT"
SSPII_TERMINAL = "GGG"
SSPII_AS_WRITTEN = SSPII_HANDLE + SSPII_UMI + "mGmGmG"


def role(name: str, text: str, tag: str | None = None, **kw) -> Segment:
    if not (text.startswith("[") and text.endswith("]")):
        raise ValueError("an undisclosed Nanopore component must be a bracketed role token")
    return Segment(name, text, tag, placeholder=True, **kw)


def motor_library(payload: list[Segment], *, adapter: str, name: str) -> Construct:
    """Put the motor-bearing sequencing adapter before a validated payload."""
    if not payload:
        raise ValueError("a Nanopore motor adapter needs a DNA payload")
    return Construct([
        role("motor-loaded sequencing adapter", f"[motor + {adapter}]", "r2"),
        *payload,
    ], name=name)


def single_strand_rows(library: Construct, junctions=()) -> list[Row]:
    """Draw the strand in pore-entry order and mark declared covalent boundaries."""
    sc = Scene()
    sc.strand("pore-entry strand", list(library), label="pore entry")
    for left, right, label in junctions:
        names = [s.name for s in library]
        if left not in names or right not in names or names.index(right) != names.index(left) + 1:
            raise ValueError(f"{left!r} and {right!r} are not an adjacent junction")
        sc.junction("pore-entry strand", left, right, label)
    sc.labels("pore-entry strand")
    return sc.rows()


def no_primer_ending(adapter: str) -> str:
    return (f"No synthesis primer binds. The motor carried by the {adapter} docks at the "
            "nanopore and meters the attached DNA strand through the pore, adapter-bearing "
            "end first.")


def motor_sequencing_plan(library: Construct, *, limitation: str,
                          read_uses=None) -> SequencingPlan:
    """Build the primer-free sequencing endpoint shared by current ONT kits.

    A Nanopore library is sequenceable because its leading adapter carries a motor,
    not because a synthesis primer lands on the construct.  Requiring the first segment
    to be the motor-bearing adapter prevents a generic DNA product from being declared
    sequence-ready merely by supplying prose.
    """
    if not library.segments or "motor-loaded" not in library.segments[0].name:
        raise ValueError("a Nanopore sequencing endpoint must begin with the motor adapter")
    if not limitation.strip():
        raise ValueError("a proprietary motor endpoint needs a source limitation")
    return SequencingPlan(
        library=library, primers=(), acquired_roles=("Nanopore strand",),
        read_uses=read_uses or {"Nanopore strand": "include"},
        limitation=limitation)


# ---------------------------------------------------------------------------
# Per-kit adapter strands with evidence classes.  Research note:
# ref/concepts/ont_adapter_disclosure.md (2026-12-20); originals in
# $CHEM_DATA/sources/_ont_adapters/ (MANIFEST.tsv).  Classes: a = printed by ONT;
# b = ONT Dorado recognition template; c = ONT patent example (never kit sequence);
# d = computed or third-party inference; e = not published.  Patent (class c) constructs such as
# WO2018060740 SK007 are deliberately not provided: they are research examples, not kit sequence.
# ---------------------------------------------------------------------------

CHTD_LOCATOR = ("ONT Chemistry Technical Document CHTD_500_v1_revAV_24July2026, "
                "section 15 'Adapter sequences'")
CHTD_NB_LOCATOR = ("ONT Chemistry Technical Document CHTD_500_v1_revAV_24July2026, "
                   "section 14 native barcode flanking sequences")
CHTD_RB_LOCATOR = ("ONT Chemistry Technical Document CHTD_500_v1_revAV_24July2026, "
                   "section 14 rapid barcode flanking sequence (printed with the note that "
                   "these are not the full sequences)")
DORADO_LOCATOR = ("ONT Dorado v0.7.0 dorado/demux/AdapterDetector.cpp l.49-50 and master "
                  "651980f dorado/demux/adapter_primer_kits.cpp l.28 (read-trimming templates, "
                  "not oligo orders)")

# Sequenced duplex arm common to every ONT DNA ligation adapter since LSK109.
ADAPTER_ARM = "ACTTCGTTCAGTTACGTATTGC"
# Class b: Dorado LSK109 front/rear and LSK110 front/rear templates.
LSK109_FRONT = "AATGTACTTCGTTCAGTTACGTATTGCT"
LSK109_REAR = "AGCAATACGTAACTGAACGAAGT"
LSK110_FRONT = "CCTGTACTTCGTTCAGTTACGTATTGC"
LSK110_REAR = "AGCAATACGTAACTGAAC"
R9_LEAD = LSK109_FRONT[:5]          # AATGT
KIT14_LEAD = LA_TOP[:5]             # CCTGT
# Class a: Kit 14 barcode flanks (CHTD).
NB_FLANK_TOP = ("AAGGTTAA", "CAGCACCT")
NB_FLANK_BOTTOM = ("GGTGCTG", "TTAACCTTAGCAAT")
RB_LEADER = "GCTTGGGTGTTTAACC"
MUA_END = "GTTTTCGCATTTATCGTGAAACGCTTTCGCGTTTTTCGTGCGCCGCTTCA"
# Class a: direct-RNA RT adapter (ONT DSS_9197_v4_revK_29June2026 oligo table).
RTA_OLIGO_A = "GGCTTCTTCTTGCTCTTAGGTAGTAGGTTC"
RTA_OLIGO_B = "GAGGCGAGCGGTCAATTTTCCTAAGAGCAAGAAGAAGCCTTTTTTTTTT"
RTA_TETHER_SITE = "GAGGCGAGCGGTCAATTTT"     # class d: Oligo B 5' tail
RTA_LIGATION_OVERHANG = "TAGTAGGTTC"       # class d: Oligo A 3' overhang (Smith 2019)
RNA004_READ_ADAPTER = "GGTTGTTTCTGTTGGTGCTG"  # class b: Dorado rna_adapter template
MOTOR_NOT_PUBLISHED = "[motor protein + leader and spacers; ONT does not publish them]"
RAPID_JOINT_NOT_PUBLISHED = ("[Rapid Adapter attachment to the tag: ONT withholds the joining "
                             "chemistry]")


def _check() -> None:
    from chemdraw import revcomp
    if not (LSK109_FRONT == R9_LEAD + ADAPTER_ARM + "T" and LA_TOP == KIT14_LEAD + ADAPTER_ARM + "T"
            and LSK110_FRONT == KIT14_LEAD + ADAPTER_ARM):
        raise AssertionError("ONT adapter fronts no longer share the sequenced arm")
    if LSK109_REAR != "A" + revcomp(ADAPTER_ARM) or not revcomp(ADAPTER_ARM).startswith(LSK110_REAR[1:]):
        raise AssertionError("ONT rear templates no longer match the arm")
    if LA_BOTTOM != revcomp(KIT14_LEAD + ADAPTER_ARM):
        raise AssertionError("LA bottom strand is not the complement of the LA top strand")
    if NATIVE_ADAPTER_BOTTOM != LA_BOTTOM[5:]:
        raise AssertionError("NA bottom strand is not LA bottom without its 5' GCAAT")
    if revcomp(LA_TOP[-6:]) != NB_FLANK_BOTTOM[1][-6:]:
        raise AssertionError("native barcode bottom flank does not end in the NA cohesive complement")
    if revcomp(RTA_OLIGO_A[:20]) != RTA_OLIGO_B[19:39]:
        raise AssertionError("RTA oligo A/B duplex no longer pairs")


_check()

NA_COHESIVE_END = LA_TOP[len(NATIVE_ADAPTER_BOTTOM):]          # ATTGCT (class d)


@dataclass(frozen=True)
class LigationAdapter:
    """DNA strands of one ONT ligation adapter generation and their evidence state.

    ``inferred`` is true unless ONT printed these strands for the kit the study used;
    ``evidence`` states the source class and locator in page-ready words.
    """
    kit: str
    lead: str
    bottom_lead: bool
    inferred: bool
    evidence: str


def ligation_adapter(kit: str, *, used_kit_printed: bool = False) -> LigationAdapter:
    """Return the DNA strands ONT discloses for ``kit`` (class a or b).

    R9 kits (LSK108, LSK109, DCS109, PCS109, NBD103/104 AMII) start AATG (Dorado LSK109,
    class b); LSK110 and later start CCTG (Dorado LSK110, class b; CHTD LA, class a).
    The bottom strand beyond the 22-nt arm is drawn only where ONT prints it (Kit 14 LA).
    """
    k = kit.upper()
    if any(x in k for x in ("LSK108", "LSK109", "DCS109", "PCS109", "NBD103", "NBD104", "PCS108")):
        return LigationAdapter(kit, R9_LEAD, False, True,
                               f"INFERRED for {kit}: top strand {LSK109_FRONT} and the 22-nt "
                               f"partner from ONT's Dorado LSK109 templates ({DORADO_LOCATOR}); "
                               "the partner strand's 3′ continuation is not published")
    if "114" in k:
        return LigationAdapter(kit, KIT14_LEAD, True, not used_kit_printed,
                               f"{'Printed' if used_kit_printed else 'INFERRED (standard vendor chemistry)'} "
                               f"for {kit}: Ligation Adapter strands printed in {CHTD_LOCATOR}")
    if not any(x in k for x in ("LSK110", "LSK111", "LSK112", "NBD111", "NBD112")):
        raise ValueError(f"no ONT adapter generation is assigned to kit {kit!r}")
    return LigationAdapter(kit, KIT14_LEAD, True, True,
                           f"INFERRED for {kit}: CCTG top strand from ONT's Dorado LSK110 "
                           f"template ({DORADO_LOCATOR}); the 27-nt partner is the Kit 14 LA "
                           f"bottom strand printed in {CHTD_LOCATOR}, assumed unchanged since LSK110")


def adapter_top_segments(ad: LigationAdapter, *, prefix: str = "adapter",
                         tag: str = "r2", dT: bool = True) -> list[Segment]:
    """Top (motor-side, sequenced) strand 5'->3': lead, shared arm, optional 3' dT."""
    segs = [Segment(f"{prefix} 5′ {ad.lead[:4]} start", ad.lead, tag, inferred=ad.inferred,
                    note=ad.evidence),
            Segment(f"{prefix} top-strand arm", ADAPTER_ARM, tag, inferred=ad.inferred,
                    note=ad.evidence)]
    if dT:
        segs.append(Segment(f"{prefix} 3′ dT", "T", tag, inferred=ad.inferred, note=ad.evidence))
    return segs


def adapter_bottom_segments(ad: LigationAdapter, *, prefix: str = "adapter",
                            tag: str = "r2") -> list[Segment]:
    """Partner strand 5'->3' pairing the arm (and the lead where ONT prints it)."""
    from chemdraw import revcomp
    segs = [Segment(f"{prefix} bottom-strand arm", revcomp(ADAPTER_ARM), tag,
                    inferred=ad.inferred, note=ad.evidence)]
    if ad.bottom_lead:
        segs.append(Segment(f"{prefix} bottom-strand 3′ end", revcomp(ad.lead), tag,
                            inferred=ad.inferred, note=ad.evidence))
    return segs


def adapter_pair_names(prefix: str = "adapter") -> tuple[str, str]:
    """``Scene.anneal`` pair for a bottom strand from ``adapter_bottom_segments``."""
    return (f"{prefix} bottom-strand arm", f"{prefix} top-strand arm")


RAD_TAG_LOCATOR = ("ONT Dorado v0.7.0 dorado/demux/AdapterDetector.cpp l.66 (RAD114/ULK114 tag read "
                   "after the adapter) and CHTD_500 rev AV rapid barcode flank")


def rapid_tag_segments(kit: str, *, prefix: str = "rapid tag", inferred: bool = True) -> list[Segment]:
    """Transferred tag strand of an ONT rapid (FRA/RB) transposome, 5'->3' (class a/b bases).

    The 16-nt 5' part is read directly after the Rapid Adapter; whether it belongs to the
    tag or the adapter is not published.  The 50-nt 3' part is base for base the native
    MuA transposon end (US9834811B2 SEQ ID NO:1), whose transferred 3'-CA joins the genomic
    DNA (identification class d).  The complementary (non-transferred) strand is not
    published, so none is returned.
    """
    note = f"{kit}: {RAD_TAG_LOCATOR}; MuA identity inferred (ref/concepts/ont_adapter_disclosure.md)"
    return [Segment(f"{prefix} 5′ segment (read after RA)", RB_LEADER, "me", inferred=inferred, note=note),
            Segment(f"{prefix} MuA transposon end", MUA_END, "me", inferred=inferred, note=note)]


NA_STEM = ADAPTER_ARM[:-(len(NA_COHESIVE_END) - 1)]   # ACTTCGTTCAGTTACGT


def native_adapter_top(ad: LigationAdapter, *, prefix: str = "AMII", tag: str = "r2") -> list[Segment]:
    """Native-barcoding adapter top strand: lead, 17-nt stem, 6-nt ATTGCT cohesive end (class d)."""
    return [Segment(f"{prefix} 5′ {ad.lead[:4]} start", ad.lead, tag, inferred=ad.inferred, note=ad.evidence),
            Segment(f"{prefix} duplex stem", NA_STEM, tag, inferred=ad.inferred, note=ad.evidence),
            Segment(f"{prefix} ATTGCT cohesive end", NA_COHESIVE_END, tag, inferred=True,
                    note="6-nt 3′ overhang left by the truncated partner strand (computed, class d)")]


def native_adapter_bottom(ad: LigationAdapter, *, prefix: str = "AMII", tag: str = "r2") -> list[Segment]:
    """Partner strand pairing the 17-nt stem; for R9 AMII this is the NA analogy (class d)."""
    from chemdraw import revcomp
    segs = [Segment(f"{prefix} partner stem", revcomp(NA_STEM), tag, inferred=True,
                    note=(ad.evidence if ad.bottom_lead else
                          "Probable AMII partner by analogy with the printed Native Adapter bottom strand (class d)"))]
    if ad.bottom_lead:
        segs.append(Segment(f"{prefix} partner 3′ end", revcomp(ad.lead), tag, inferred=ad.inferred,
                            note=ad.evidence))
    return segs


def _check_na() -> None:
    from chemdraw import revcomp
    if NA_STEM + NA_COHESIVE_END != LA_TOP[5:] or NATIVE_ADAPTER_BOTTOM != revcomp(KIT14_LEAD + NA_STEM):
        raise AssertionError("Native Adapter stem no longer matches the printed NA strands")


_check_na()


def ligation_adapter_scene(ad: LigationAdapter, *, name: str = "AMX", prefix: str | None = None,
                           declare_end: bool = True) -> Scene:
    """Adapter-stock view: inferred/printed top strand with dT, partner strand, motor label.

    ``declare_end=False`` leaves the dT unmarked for graphs whose ligation geometry is
    still unavailable (the substrate end, not the adapter, is open there).
    """
    prefix = name if prefix is None else prefix
    sc = Scene()
    sc.strand(name, adapter_top_segments(ad, prefix=prefix), mod5=MOTOR_NOT_PUBLISHED,
              label=("INFERRED — " if ad.inferred else "") + f"{ad.kit} adapter top strand")
    sc.anneal(name + " partner", adapter_bottom_segments(ad, prefix=prefix), to=name,
              pair=adapter_pair_names(prefix),
              label=("INFERRED " if ad.inferred else "") + "partner strand"
                    + ("" if ad.bottom_lead else " (3′ continuation not published)"))
    if declare_end:
        sc.ligation_end(name, f"{prefix} 3′ dT", kind="cohesive", polarity="3-prime", owner="adapter")
    return sc
