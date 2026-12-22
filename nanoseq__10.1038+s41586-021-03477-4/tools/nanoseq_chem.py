"""NanoSeq molecular states (Abascal et al., Nature 2021, author manuscript Methods).

Source scope (author accepted manuscript, Cambridge repository; published Supplementary
Information Notes 2 and 4):
* HpyCH4V (TG^CA) fragmentation leaves blunt ends beginning 5'-CA (Methods "NanoSeq
  library preparation"; Supplementary Note 2; read-processing Methods "NNNTCA").
* A-tailing uses Klenow fragment (3'->5' exo-) with equimolar dATP/ddBTPs, so a strand
  extended from an internal nick terminates on a ddBTP and becomes unamplifiable
  (Supplementary Note 4).
* xGen Duplex Seq Adapters (IDT 1080799) carry a 3-nt random barcode followed by a 3' T
  overhang, optionally preceded by a spacer base (read-processing Methods). The full
  adapter strands are not printed in the inspected sources.
* INFERRED arms (2026-12-20 standard-chemistry rule): the published NanoPCR1/NanoPCR2
  qPCR primers are the 5' parts of TruSeq Read 1 and Read 2, the Protocol Exchange UDI
  primers end in the full TruSeq Read 1/Read 2 sites, and reads start directly with the
  NNN barcode.  The adapter top strand is therefore drawn as TruSeq Read 1-NNN-T and
  its partner as NNN'-TruSeq Read 2 complement (TruSeq-type Y fork).
"""
import illumina as il
from chemdraw import revcomp
from chemdraw import Construct, Scene, Segment, feature
from protocol_model import role
from endprep import EndPreparedDuplex, dA_tailed_scene



def _fragment_body() -> list[Segment]:
    return [Segment("HpyCH4V 5' end", "CA"),
            role("genomic insert; variable length"),
            Segment("HpyCH4V 3' end", "TG")]


def hpych4v_fragment() -> Scene:
    """Blunt HpyCH4V fragment: TG^CA cleavage leaves 5'-CA ... TG-3' on both strands."""
    from chemdraw import complement_segments
    body = _fragment_body()
    bottom = complement_segments(body)
    sc = Scene(); sc.strand("top", body, label="HpyCH4V-generated blunt genomic duplex")
    sc.anneal("bottom", bottom, to="top", pair=(bottom[-1].name, body[0].name),
              label="HpyCH4V-generated blunt genomic duplex",unpaired=tuple(x.name for x in bottom if x.is_role_token()))
    sc.note("top", "TG^CA cleavage: blunt ends, each strand starts 5'-CA")
    return sc


def a_tailed_product() -> EndPreparedDuplex:
    """Klenow exo- dA tail on each 3' end; 5'-phosphate from restriction cleavage (derived)."""
    return EndPreparedDuplex(Construct(_fragment_body(), name="HpyCH4V fragment"),
                             five_prime_phosphate=True, three_prime_overhang="A")


def a_tailed_fragment() -> Scene:
    return dA_tailed_scene(a_tailed_product(), "dA-tailed HpyCH4V fragment")


def ddbtp_blocked_nick() -> Scene:
    """Off-product: extension from an internal nick stops at an incorporated ddBTP.

    Drawn as two top-strand pieces: the 3' end at the nick now carries a ddBTP
    (no 3'-OH), so adapter ligation cannot seal it and the strand cannot be copied
    through (Supplementary Note 4). Position and length of the extension are schematic.
    """
    up = [Segment("upstream strand at nick", "X" * 14, placeholder=True,inferred=True),
          Segment("incorporated ddBTP", "X", placeholder=True, inferred=True)]
    sc = Scene(); sc.strand("upstream", up, label="nicked strand", mod3="ddBTP; no3′OH")
    sc.anneal("bottom", [Segment("intact partner strand", "x" * 31, placeholder=True,inferred=True)],
              to="upstream", pair=("intact partner strand", "upstream strand at nick"),
              label="partner strand")
    sc.anneal("downstream", [Segment("downstream strand", "X" * 16, placeholder=True,inferred=True)],
              to="bottom", pair=("downstream strand", "intact partner strand"), shift=15,
              above=True, label="nicked strand")
    sc.mark("upstream", "incorporated ddBTP",
            "ddBTP-terminated 3' end: strand unamplifiable (Supplementary Note 4)")
    return sc


def umi(name: str, ident: str) -> Segment:
    return Segment(name, "NNN", "umi", placeholder=True, length_bp=3,
                   feature=feature(ident, "umi", "random"))


STEM = 13   # TruSeq Read 1 3' end and Read 2-complement 5' end are complementary
R1_FORK = Segment("INFERRED Read 1 arm, single-stranded fork", il.TRUSEQ_READ1[:-STEM], "r1", inferred=True)
R1_STEM = Segment("INFERRED Read 1 arm, stem", il.TRUSEQ_READ1[-STEM:], "r1", inferred=True)
R2_STEM = Segment("INFERRED Read 2 arm complement, stem", revcomp(il.TRUSEQ_READ2)[:STEM], "r2", inferred=True)
R2_FORK = Segment("INFERRED Read 2 arm complement, single-stranded fork", revcomp(il.TRUSEQ_READ2)[STEM:], "r2", inferred=True)
assert revcomp(R1_STEM.top) == R2_STEM.top


def duplex_adapter_end() -> Scene:
    """Source-known ...NNN-T-3' overhang on inferred TruSeq-type Y arms."""
    top = [R1_FORK, R1_STEM,
           umi("3-nt random barcode", "nanoseq_adapter_umi"),
           Segment("adapter 3' T overhang", "T")]
    bottom = [Segment("barcode complement", "nnn", placeholder=True), R2_STEM, R2_FORK]
    sc = Scene(); sc.strand("adapter top", top, label="INFERRED — xGen Duplex Seq Adapter (TruSeq-type arms)")
    sc.anneal("adapter bottom", bottom, to="adapter top",
              pair=("barcode complement", "3-nt random barcode"),
              label="INFERRED — partner strand",
              unpaired=(R2_FORK.name,))
    sc.overhang("adapter top", "adapter 3' T overhang", polarity="3-prime", owner="adapter",
                text="3′ T")
    return sc


# Version of record, Methods “DNA quantification, dilution and PCR amplification”.
NANOQPCR1 = Construct([Segment("NanoPCR1", "ACACTCTTTCCCTACACGAC", "r1")], name="NanoPCR1")
NANOQPCR2 = Construct([Segment("NanoPCR2", "GTGACTGGAGTTCAGACGTGTG", "r2")], name="NanoPCR2")
NANOQPCR2_PROTOCOL = "GTGACTGGAGTTCAGACGTG"


def oligo_scene(con: Construct) -> Scene:
    sc = Scene(); sc.strand("oligo", list(con), label=con.name)
    return sc
