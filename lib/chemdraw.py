"""
chemdraw -- build character-aligned DNA construct diagrams in the scg_lib_structs idiom.

The point of this module is correctness. Hand-aligning a dozen near-identical duplex
ladders is exactly the kind of work that goes quietly wrong: a reverse complement written
backwards, a primer arrow two columns off, an annotation row that drifts once a segment
length changes. Here the construct is defined once as a list of Segments and every diagram
is derived from it, so changing a length re-aligns everything.

Conventions
-----------
* Duplex ladders draw the bottom strand as the plain COMPLEMENT of the top (not the
  reverse complement), written left-to-right and labelled 3'-...-5', so that complementary
  bases share a column. `revcomp()` is provided separately for working out primer sequences.
* Placeholder segments (barcodes, linkers, insert) are NOT complemented -- `AAAAAAAA` is
  barcode A, not eight adenines. This is a property of the Segment, never of the characters.
* Inferred segments render inside <inf>, which the stylesheet gives a dotted underline.
  Colour tags say what a region IS; <inf> says how well it is KNOWN. They nest freely.
"""

from __future__ import annotations

import html
import json
import math
import re
from dataclasses import dataclass, field
from typing import Iterable, Mapping, Sequence

from protocol_graph import (Disposition, Input as GraphInput, InputRole, Material, MaterialKind,
                            ProtocolGraph, Step, StepKind)

# --------------------------------------------------------------------------- bases

_COMPLEMENT = str.maketrans("ACGTUacgtuNn", "TGCAAtgcaaNn")

REAL_BASES = set("ACGTUNacgtun")


def complement(seq: str) -> str:
    """Plain complement, preserving order. Non-ACGTN characters pass through unchanged."""
    return seq.translate(_COMPLEMENT)


def revcomp(seq: str) -> str:
    """Reverse complement. Use for primer/landing-site arithmetic, not for drawing ladders."""
    return complement(seq)[::-1]


def is_real_dna(seq: str) -> bool:
    return bool(seq) and all(c in REAL_BASES for c in seq)


def gc_percent(seq: str) -> float:
    s = [c for c in seq.upper() if c in "ACGT"]
    if not s:
        return float("nan")
    return 100.0 * sum(c in "GC" for c in s) / len(s)


# SantaLucia (1998) unified nearest-neighbour parameters: (dH kcal/mol, dS cal/mol/K)
_NN = {
    "AA": (-7.9, -22.2), "TT": (-7.9, -22.2), "AT": (-7.2, -20.4), "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "TG": (-8.5, -22.7), "GT": (-8.4, -22.4), "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0), "AG": (-7.8, -21.0), "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2), "GC": (-9.8, -24.4), "GG": (-8.0, -19.9), "CC": (-8.0, -19.9),
}
_R = 1.987
TM_PRIMER_MOLAR = 0.5e-6
TM_NA_MOLAR = 0.05


def tm_model_parameters() -> dict:
    """Published DNA nearest-neighbour data for reusable browser calculators.

    This exports thermodynamic constants, not a reagent-specific buffer recipe.
    """
    return {"nearest_neighbours": {key: list(value) for key, value in _NN.items()}, "gas_constant": _R,
            "terminal_gc": [0.1, -2.8], "terminal_at": [2.3, 4.1],
            "symmetry_entropy": -1.4}


def tm(seq: str, primer_molar: float = TM_PRIMER_MOLAR,
       na_molar: float = TM_NA_MOLAR) -> float:
    """Nearest-neighbour melting temperature in degrees C.

    Absolute values depend on buffer (Q5 is not 50 mM Na+); use these comparatively.
    """
    s = seq.upper()
    if not is_real_dna(s) or len(s) < 2:
        raise ValueError(f"tm() needs real DNA of length >= 2, got {seq!r}")
    dh = ds = 0.0
    for i in range(len(s) - 1):
        h, d = _NN[s[i:i + 2]]
        dh += h
        ds += d
    for end in (s[0], s[-1]):                       # helix initiation
        if end in "GC":
            dh += 0.1
            ds += -2.8
        else:
            dh += 2.3
            ds += 4.1
    ds += 0.368 * (len(s) - 1) * math.log(na_molar)  # salt correction
    return (dh * 1000.0) / (ds + _R * math.log(primer_molar / 4.0)) - 273.15


def tm_javascript() -> str:
    """The browser equivalent of :func:`tm`, generated from the same parameters."""
    nn = json.dumps(_NN, separators=(",", ":"))
    return f"""function chemTm(sequence) {{
  const nn = {nn};
  const s = sequence.toUpperCase();
  if (!/^[ACGT]{{2,}}$/.test(s)) return null;
  let dh = 0, ds = 0;
  for (let i = 0; i < s.length - 1; i++) {{
    const pair = nn[s.slice(i, i + 2)];
    dh += pair[0]; ds += pair[1];
  }}
  for (const end of [s[0], s[s.length - 1]]) {{
    if (end === "G" || end === "C") {{ dh += 0.1; ds -= 2.8; }}
    else {{ dh += 2.3; ds += 4.1; }}
  }}
  ds += 0.368 * (s.length - 1) * Math.log({TM_NA_MOLAR!r});
  return (dh * 1000) / (ds + {_R!r} * Math.log({TM_PRIMER_MOLAR!r} / 4)) - 273.15;
}}"""


# ------------------------------------------------------------------------ segments

FEATURE_ROLES = (
    "umi",
    "cell_barcode",
    "sample_index",
    "feature_barcode",
    "spatial_barcode",
    "guide_barcode",
    "lineage_barcode",  # inherited recorder/scar; not a unique cell or molecule ID
    "linked_read_barcode",
    "molecular_complex_barcode",
    "inline_barcode",
)
# "random" is a free N-mer; "degenerate" is a constrained synthesis pattern such as
# NNWNNWNN, where some positions are restricted to a subset of bases.
FEATURE_ENCODINGS = ("random", "degenerate", "whitelist", "fixed", "combinatorial",
                     "unknown")
_FEATURE_ID = re.compile(r"^[a-z][a-z0-9_.-]*$")


@dataclass(frozen=True)
class MolecularFeature:
    """Machine-readable meaning of an identifier-bearing molecular region.

    This metadata is deliberately independent of ``Segment.tag`` (presentation), the
    displayed bases (which may be placeholders), and any particular interchange format.
    ``id`` is the stable logical identity carried through copying and strand transforms;
    multipart barcodes share ``group`` and use distinct ``part`` values.
    """

    id: str
    role: str
    encoding: str
    group: str = ""
    part: str = ""
    whitelist: str = ""
    note: str = ""

    def __post_init__(self) -> None:
        if not _FEATURE_ID.fullmatch(self.id):
            raise ValueError(
                f"feature id {self.id!r} must start with a lowercase letter and contain "
                "only lowercase letters, digits, '.', '_' or '-'"
            )
        if self.role not in FEATURE_ROLES:
            raise ValueError(f"unknown feature role {self.role!r}; choose from {FEATURE_ROLES}")
        if self.encoding not in FEATURE_ENCODINGS:
            raise ValueError(
                f"unknown feature encoding {self.encoding!r}; choose from {FEATURE_ENCODINGS}"
            )
        if self.encoding == "whitelist" and not self.whitelist:
            raise ValueError(f"whitelist feature {self.id!r} needs a whitelist reference")
        if self.whitelist and self.encoding not in ("whitelist", "combinatorial"):
            raise ValueError(
                f"feature {self.id!r}: a whitelist is incompatible with {self.encoding!r}"
            )
        if self.part and not self.group:
            raise ValueError(f"feature {self.id!r}: multipart feature needs a group")

    @property
    def label(self) -> str:
        return "UMI" if self.role == "umi" else self.role.replace("_", " ")


def feature(identifier: str, role: str, encoding: str, **kw) -> MolecularFeature:
    """Concise constructor used by protocol modules at the point a region is defined."""
    return MolecularFeature(identifier, role, encoding, **kw)


# Narrow exception to the library-ends gate (user decision, 2026-12-21): a direct-RNA
# strand has no 5′ adapter by design, and the motor adapter at its 3′ end is not fully
# published. Such a strand may declare its 5′-terminal placeholder as the native end and
# its 3′-terminal placeholder as the undisclosed adapter; the drawn bases next to that
# adapter must still be known. Scene validates the positions; presentation_audit reads
# the emitted data-chem-terminus marks.
TERMINUS_KINDS = ("native-5prime", "undisclosed-adapter")
TERMINUS_HOVER = {"native-5prime": "native 5′ end, no adapter attached",
                  "undisclosed-adapter": "vendor adapter, bases not published"}


@dataclass
class Segment:
    """One named region of a construct.

    name        label used in annotation rows ('' to leave unlabelled)
    top         top-strand text
    tag         colour element name, e.g. 'p7', 'cbc', 't7'; None for uncoloured
    placeholder stand-in text (barcodes, linkers, insert) -- never complemented
    inferred    wrap in <inf>; the region is a guess, not documented
    bottom      explicit bottom-strand text, overriding the computed complement
    note        free text, surfaced by describe()
    feature     optional format-neutral identifier semantics; preserved through transforms
    length_bp   known molecular length when ``top`` is only a schematic stand-in
    terminus    declared open molecular end for a placeholder: ``"native-5prime"`` (the
                untouched biological 5′ end of a direct-RNA strand) or
                ``"undisclosed-adapter"`` (a vendor adapter at that strand's 3′ end
                whose bases are not published). See TERMINUS_KINDS.
    """
    name: str
    top: str
    tag: str | None = None
    placeholder: bool = False
    inferred: bool = False
    bottom: str | None = None
    note: str = ""
    feature: MolecularFeature | None = None
    length_bp: int | None = None
    terminus: str = ""

    def __post_init__(self) -> None:
        if self.terminus and self.terminus not in TERMINUS_KINDS:
            raise ValueError(f"segment {self.name!r}: unknown terminus {self.terminus!r}")
        if self.terminus and not self.placeholder:
            raise ValueError(f"segment {self.name!r}: a declared open terminus must be a placeholder")
        if self.bottom is not None and len(self.bottom) != len(self.top):
            raise ValueError(
                f"segment {self.name!r}: bottom strand length {len(self.bottom)} "
                f"!= top strand length {len(self.top)}"
            )
        if not self.placeholder and self.top and not is_real_dna(self.top):
            raise ValueError(
                f"segment {self.name!r}: {self.top!r} is not real DNA -- "
                f"set placeholder=True if this is a stand-in"
            )
        if self.length_bp is not None and self.length_bp < 1:
            raise ValueError(f"segment {self.name!r}: length_bp must be positive")
        if (self.length_bp is not None and not self.placeholder and self.top
                and self.length_bp != len(self.top)):
            raise ValueError(
                f"segment {self.name!r}: declared length {self.length_bp} bp "
                f"!= concrete sequence length {len(self.top)}"
            )

    def __len__(self) -> int:
        return len(self.top)

    def bottom_text(self) -> str:
        if self.bottom is not None:
            return self.bottom
        if self.placeholder:
            if self.is_role_token():
                return self.top
            # lowercase marks "complement of a placeholder": AAAAAAAA (barcode A) -> aaaaaaaa,
            # which can never be mistaken for the dA/dT junction base or for real bases
            return self.top.lower()
        return complement(self.top)

    def is_role_token(self) -> bool:
        """Whether this placeholder is prose for a region, rather than molecular text."""
        return self.placeholder and self.top.startswith("[") and self.top.endswith("]")

    def hover_text(self) -> str | None:
        """Model-derived SVG tooltip for this region.

        A melting temperature is useful for a concrete annealing region, but not for a
        short linker, a placeholder, or an ambiguity-bearing region. The threshold avoids
        presenting physically unhelpful values for two- and three-base structural pieces.
        """
        if not self.name:
            return None
        parts = [self.name]
        if self.terminus:
            parts.append(TERMINUS_HOVER[self.terminus])
        if self.feature:
            identity = " · ".join(str(item) for item in (self.feature.label, self.feature.part) if item)
            if identity.casefold() != self.name.casefold():
                parts.append(identity)
        seq = self.top.upper()
        known_length = self.length_bp
        if self.is_role_token():
            stated = re.search(r"\b(\d+)\s*(?:-\s*)?bp\b", self.top, re.I)
            known_length = known_length or (int(stated.group(1)) if stated else None)
        elif (not self.placeholder or self.feature is not None) and seq and "." not in seq:
            known_length = len(seq)
        if known_length is not None:
            parts.append(f"{known_length} bp")
        if not self.placeholder and len(seq) >= 8 and set(seq) <= set("ACGT"):
            parts.append(f"Tm {tm(seq):.1f} °C")
        return " · ".join(parts)


# ----------------------------------------------------------------------- construct

class Construct:
    """An ordered list of Segments, with offset lookup so nothing is counted by hand."""

    def __init__(self, segments: Sequence[Segment], name: str = "") -> None:
        self.segments = list(segments)
        self.name = name
        seen: set[str] = set()
        features: dict[str, MolecularFeature] = {}
        for s in self.segments:
            if s.name and s.name in seen:
                raise ValueError(f"duplicate segment name {s.name!r} in construct {name!r}")
            if s.name:
                seen.add(s.name)
            if s.feature:
                earlier = features.setdefault(s.feature.id, s.feature)
                if earlier != s.feature:
                    raise ValueError(
                        f"feature id {s.feature.id!r} has conflicting definitions in "
                        f"construct {name!r}"
                    )

    def __len__(self) -> int:
        return sum(len(s) for s in self.segments)

    def feature_axis(self) -> tuple[MolecularFeature | None, ...]:
        """Place identifier annotations on the same display axis as top()."""
        return tuple(part.feature for part in self.segments for _ in part.top)

    def __iter__(self):
        return iter(self.segments)

    def top(self) -> str:
        return "".join(s.top for s in self.segments)

    def bottom(self) -> str:
        return "".join(s.bottom_text() for s in self.segments)

    def get(self, name: str) -> Segment:
        for s in self.segments:
            if s.name == name:
                return s
        raise KeyError(f"no segment named {name!r} in construct {self.name!r}")

    def span(self, name: str) -> tuple[int, int]:
        """(start, end) character offsets of a named segment, 0-based half-open."""
        pos = 0
        for s in self.segments:
            if s.name == name:
                return pos, pos + len(s)
            pos += len(s)
        raise KeyError(f"no segment named {name!r} in construct {self.name!r}")

    def offset(self, name: str) -> int:
        return self.span(name)[0]

    def slice(self, first: str | None = None, last: str | None = None,
              name: str = "") -> "Construct":
        """Sub-construct from segment `first` through segment `last`, inclusive."""
        names = [s.name for s in self.segments]
        i = names.index(first) if first else 0
        j = names.index(last) + 1 if last else len(self.segments)
        return Construct(self.segments[i:j], name=name or self.name)

    def describe(self) -> str:
        rows = [f"{'segment':24s} {'start':>6s} {'len':>5s} {'tag':<6s} flags"]
        pos = 0
        for s in self.segments:
            flags = ",".join(
                f for f, on in (("placeholder", s.placeholder), ("inferred", s.inferred)) if on
            )
            if s.feature:
                flags += (("," if flags else "")
                          + f"{s.feature.role}/{s.feature.encoding}:{s.feature.id}")
            rows.append(f"{s.name or '-':24s} {pos:6d} {len(s):5d} {s.tag or '-':<6s} {flags}")
            pos += len(s)
        rows.append(f"{'TOTAL':24s} {'':6s} {pos:5d}")
        return "\n".join(rows)


# ------------------------------------------------------------------------ rendering

def _wrap(text: str, tag: str | None, inferred: bool) -> str:
    out = html.escape(text)
    for t in reversed((tag or "").split("+")):      # "s5+unp" nests both elements
        if t:
            out = f"<{t}>{out}</{t}>"
    if inferred:
        out = f"<inf>{out}</inf>"
    return out


@dataclass
class Row:
    """One rendered line, optionally with geometry derived from molecular semantics.

    ``plain`` and ``html`` retain the character-grid representation for copying and the
    legacy renderer. SVG uses ``visual`` rather than inferring chemistry from punctuation.
    ``chunk_titles`` carries model-derived hover text for corresponding chunks.
    """
    chunks: list[tuple[str, str | None, bool]] = field(default_factory=list)
    indent: int = 0
    prefix: str = ""
    suffix: str = ""
    visual: ("StrandVisual | ComponentVisual | SpanVisual | ArrowVisual | CommentVisual | "
             "HairpinCapVisual | YAdapterVisual | CircleClosureVisual | tuple[StrandVisual | ComponentVisual | "
             "SpanVisual | ArrowVisual | CommentVisual | HairpinCapVisual | "
             "YAdapterVisual | CircleClosureVisual, ...] | None") = None
    chunk_titles: list[str | None] = field(default_factory=list)
    placeholder_chunks: frozenset[int] = frozenset()
    sequencing_primer: bool = False
    repeat_template: bool = False
    repeat_reads: tuple[tuple[int, int, int, int, tuple[int, ...]], ...] = ()
    repeat_dinucleotide_reads: tuple[tuple[int, int, tuple[str, ...]], ...] = ()
    repeat_chunks: range = field(default_factory=lambda: range(0))
    sequencing_template: bool = False
    terminus_chunks: tuple[tuple[int, str], ...] = ()

    def __post_init__(self) -> None:
        if self.sequencing_primer and self.sequencing_template:
            raise ValueError("A sequencing primer cannot also mark the sequenced template")
        if self.chunk_titles and len(self.chunk_titles) != len(self.chunks):
            raise ValueError("chunk_titles must be empty or parallel to chunks")
        if any(not 0 <= i < len(self.chunks) for i in self.placeholder_chunks):
            raise ValueError("placeholder chunk index is outside the row")

    def plain(self) -> str:
        return " " * self.indent + self.prefix + "".join(c[0] for c in self.chunks) + self.suffix

    def html(self) -> str:
        body = "".join(_wrap(t, g, i) for t, g, i in self.chunks)
        # escape < > & (arrows live here) but leave apostrophes as-is for readability
        esc = lambda t: html.escape(t, quote=False)
        return " " * self.indent + esc(self.prefix) + body + esc(self.suffix)


@dataclass(frozen=True)
class StrandVisual:
    """Arrow-shaped molecular strand spanning character columns ``start:end``."""
    start: int
    end: int
    direction: str
    strand: str = ""
    partner: str = ""
    pairing_scope: object | None = field(default=None, compare=False, repr=False)

    def __post_init__(self) -> None:
        if self.direction not in ("left", "right") or self.end <= self.start:
            raise ValueError("strand visual needs a non-empty span and left/right direction")


@dataclass(frozen=True)
class ComponentVisual:
    """Background span for one physical component in a newly ligated molecule.

    Reusing ``group`` on disjoint spans gives them the same fill.  This matters for a
    symmetric adapter ligated to both ends: the two copies are one component identity,
    not two unrelated colours.
    """
    start: int
    end: int
    group: str

    def __post_init__(self) -> None:
        if self.end <= self.start or not self.group.strip():
            raise ValueError("component visual needs a non-empty span and group")


@dataclass(frozen=True)
class SpanVisual:
    """A binding or annealing span located from segment coordinates."""
    start: int
    end: int
    label: str = ""

    def __post_init__(self) -> None:
        if self.end <= self.start:
            raise ValueError("span visual needs a non-empty span")


@dataclass(frozen=True)
class ArrowVisual:
    """Direction of synthesis or enzyme travel, located from a strand end."""
    start: int
    end: int
    direction: str
    label: str = ""
    label_after: bool = False

    def __post_init__(self) -> None:
        if self.direction not in ("left", "right") or self.end <= self.start:
            raise ValueError("arrow visual needs a non-empty span and left/right direction")


@dataclass(frozen=True)
class CommentVisual:
    """Prose annotation anchored to a molecular column."""
    start: int
    text: str


@dataclass(frozen=True)
class CircleClosureVisual:
    """A covalent return from the displayed 3′ boundary to the 5′ boundary.

    The boundaries are display coordinates on one reference row, not chemical
    cut sites or a claim that a duplex has two fully sealed strands.
    """
    start: int
    end: int
    label: str

    def __post_init__(self) -> None:
        if self.end<=self.start or not self.label.strip():
            raise ValueError('circle closure needs ordered row boundaries and a label')


@dataclass(frozen=True)
class HairpinCapVisual:
    """Covalent hairpin joining this row to the antiparallel row immediately below.

    ``column`` is the molecular end shared by the two rows.  Keeping the cap as typed
    geometry prevents a closed dumbbell from degenerating into punctuation or a label.
    """

    column: int
    side: str
    label: str
    sequence: str
    stem_length: int = 0
    overhang_length: int = 0
    title: str = ""
    placeholder: bool = False

    def __post_init__(self) -> None:
        if self.side not in ("left", "right"):
            raise ValueError("hairpin cap must be on the left or right molecular end")
        if not self.label.strip():
            raise ValueError("hairpin cap needs a visible label")
        if not self.sequence or self.stem_length < 0 or self.overhang_length < 0:
            raise ValueError("hairpin cap needs a sequence and non-negative geometry")
        if 2 * self.stem_length + self.overhang_length > len(self.sequence):
            raise ValueError("hairpin stem and overhang exceed its sequence")


@dataclass(frozen=True)
class YAdapterVisual:
    """An opened hairpin/Y adapter attached to a linear duplex end.

    The paired stem leaves the insert as two parallel paths before the single-stranded
    arms diverge. Exact arm sequences remain available through their generated titles.
    """

    column: int
    side: str
    upper_label: str
    upper_sequence: str
    upper_title: str
    lower_label: str
    lower_sequence: str
    lower_title: str
    stem_length: int
    placeholder: bool = False

    def __post_init__(self) -> None:
        if self.side not in ("left", "right"):
            raise ValueError("Y adapter must be on the left or right molecular end")
        if not self.upper_label.strip() or not self.lower_label.strip():
            raise ValueError("both Y-adapter arms need labels")
        if not self.upper_sequence or not self.lower_sequence or self.stem_length < 1:
            raise ValueError("Y-adapter arms need sequences and a paired stem")


@dataclass(frozen=True)
class LigationEndRecord:
    """A source-known terminal adapter end used for ligation."""
    strand: str
    first: str
    last: str
    kind: str
    polarity: str | None
    owner: str


@dataclass(frozen=True)
class MolecularState:
    """One rendered molecular state in an ordered reaction workflow."""
    name: str
    rows: tuple[Row, ...]

    def __post_init__(self) -> None:
        if not self.rows:
            raise ValueError(f"molecular state {self.name!r} has no drawing")


@dataclass(frozen=True)
class Reaction:
    """A transition whose input is always the preceding workflow state."""
    action: str
    before: MolecularState
    after: MolecularState
    note: str = ""

    def __post_init__(self) -> None:
        if not self.action.strip():
            raise ValueError("reaction action must not be empty")


class Workflow:
    """Construct a linear reaction path without separately maintained before/after links.

    ``react`` always consumes ``current`` and makes its output the next current state, so
    a renderer cannot accidentally connect a reaction to a stale or unrelated drawing.
    """

    def __init__(self, initial: MolecularState, *, track_graph: bool = True):
        self.initial = initial
        self.reactions: list[Reaction] = []
        self.current = initial
        self.graph_lineage: tuple[str, tuple[str, ...]] | None = None
        self.graph_start: str | None = None
        self.graph_sequencing_endpoint: bool | None = None
        # Every legacy linear workflow now has a process graph as well.  It is not
        # automatically publishable: generic transformations, authority, reagents and
        # terminal disposition still have to be made explicit.  Keeping it in lock-step
        # here lets pages migrate without maintaining a second reaction order.
        self.graph = ProtocolGraph(initial.name or "reaction workflow") if track_graph else None
        if self.graph is not None:
            self.graph.add_input(Material("state_0", initial.name or "starting material",
                                          MaterialKind.MOLECULAR, state=initial, primary=True))
        self._graph_current = "state_0"

    def _graph_transition(self, reaction: Reaction, kind: StepKind, *, geometry=None,
                          structural: tuple[tuple[str, str], ...] = ()) -> None:
        if self.graph is None:
            return
        number = len(self.reactions)
        inputs = [GraphInput(self._graph_current, InputRole.TEMPLATE)]
        for suffix, label in structural:
            reagent_id = f"reagent_{number}_{suffix}"
            material_kind = (MaterialKind.OLIGO if kind is StepKind.PCR
                             else MaterialKind.ADAPTER)
            self.graph.add_input(Material(reagent_id, label, material_kind,
                                           source=getattr(geometry, "statement", "")))
            inputs.append(GraphInput(reagent_id, InputRole.STRUCTURAL))
        output_id = f"state_{number}"
        output = Material(output_id, reaction.after.name or reaction.action,
                          MaterialKind.MOLECULAR, state=reaction.after)
        self.graph.add_step(
            Step(f"step_{number}", reaction.action, kind, tuple(inputs), (output_id,),
                 geometry=geometry, source=reaction.note),
            (output,),
        )
        self._graph_current = output_id

    def react(self, action: str, rows: Iterable[Row], *, name: str = "", note: str = ""):
        words = action.lower().replace("′", "'").replace("’", "'")
        if re.search(r"\b(?:d\s*a|a)[ -]?tail(?:ing)?\b", words) and "ligat" in words:
            raise ValueError(
                "dA-tailing and adapter ligation need separate molecular states; "
                "use endprep.react_dA_tail_then_ligate()"
            )
        after = MolecularState(name, tuple(rows))
        reaction = Reaction(action, self.current, after, note)
        self.reactions.append(reaction)
        self.current = after
        self._graph_transition(reaction, StepKind.GENERIC)
        return self

    def ligate_adapter(self, action: str, geometry, rows: Iterable[Row], *,
                        ready_name: str = "ligation-ready adapter ends",
                        name: str = "adapter-ligated product", note: str = ""):
        """Render a required adapter-end state, then the distinct sealed product.

        ``geometry`` is intentionally duck-typed to keep the core workflow independent
        of protocol helpers, but it must be an ``AdapterLigationGeometry``-like object.
        Its constructor has already required either semantic overhangs or an explicit
        source-limitation state.
        """
        if getattr(geometry, "availability", None) not in ("known", "unavailable"):
            raise TypeError("adapter ligation needs structured end geometry")
        ready = MolecularState(ready_name, tuple(geometry.rows()))
        preparation = Reaction("Adapter and substrate ends before ligation", self.current, ready,
                               geometry.statement)
        self.reactions.append(preparation)
        self.current = ready
        after = MolecularState(name, tuple(rows))
        reaction = Reaction(action, self.current, after, note)
        self.reactions.append(reaction)
        self.current = after
        self._graph_transition(reaction, StepKind.LIGATION, geometry=geometry,
                               structural=(("adapter", "adapter or ligating reagent"),))
        return self

    def pcr(self, action: str, geometry, rows: Iterable[Row], *,
            binding_name: str = "PCR primer binding",
            name: str = "PCR product", note: str = ""):
        """Render primer binding before a PCR product can enter the workflow.

        PCR is not represented by a product-only transition: callers must supply a
        structured ``PCRGeometry``-like object which has already established two
        inward-facing primer sites, or explicitly records why a site is unavailable.
        """
        if getattr(geometry, "availability", None) not in ("exact", "regional", "single_contact",
                                                            "unavailable"):
            raise TypeError("PCR needs structured primer-binding geometry")
        bound = MolecularState(binding_name, tuple(geometry.rows()))
        binding_action = ("Show one PCR primer contact" if geometry.availability == "single_contact"
                          else "Anneal PCR primers")
        preparation = Reaction(binding_action, self.current, bound,
                               geometry.statement)
        self.reactions.append(preparation)
        self.current = bound
        after = MolecularState(name, tuple(rows))
        reaction = Reaction(action, self.current, after, note)
        self.reactions.append(reaction)
        self.current = after
        if geometry.availability == "exact":
            structural = (("forward", geometry.forward.name),
                          ("reverse", geometry.reverse.name))
        elif geometry.availability == "regional":
            structural = (("forward", geometry.forward.name),
                          ("reverse", geometry.reverse_pool))
        elif geometry.availability == "single_contact":
            structural = tuple((name, primer.name if primer is not None else f"{name} PCR site unresolved")
                               for name, primer in (("forward", geometry.forward),
                                                    ("reverse", geometry.reverse)))
        else:
            structural = (("forward", "forward PCR primer not reported"),
                          ("reverse", "reverse PCR primer not reported"))
        self._graph_transition(reaction, StepKind.PCR, geometry=geometry,
                               structural=structural)
        return self

    @property
    def states(self) -> tuple[MolecularState, ...]:
        return (self.initial, *(r.after for r in self.reactions))


def workflow_from_sections(sections, *, initial_rows: Iterable[Row] | None = None,
                           initial_name: str = "Starting material") -> Workflow:
    """Adapt ordered ``(action, resulting rows, note)`` sections to a checked workflow.

    Existing protocol modules can therefore gain reaction rendering centrally. Modules
    with a known molecular input should pass ``initial_rows``; otherwise the renderer is
    explicit that the first input is only identified as starting material.
    """
    start = tuple(initial_rows or (Row(chunks=[("[starting material]", None, False)]),))
    workflow = Workflow(MolecularState(initial_name, start))
    for action, rows, note in sections:
        workflow.react(action, rows, note=note)
    return workflow


def _graph_material_state(material) -> MolecularState:
    """Turn one ProtocolGraph material into the drawing state stored on that node."""
    state = material.state
    if isinstance(state, MolecularState):
        return state
    if isinstance(state, Construct):
        unknown = tuple(s.name + "'" for s in state if s.is_role_token())
        return MolecularState(material.label,
                              tuple(Scene.duplex(list(state), label=material.label,
                                                 unpaired=unknown).rows()))
    if state is not None and callable(getattr(state, "rows", None)):
        return MolecularState(material.label, tuple(state.rows()))
    if isinstance(state, (tuple, list)) and all(isinstance(x, Row) for x in state):
        return MolecularState(material.label, tuple(state))
    return MolecularState(material.label,
                          (Row(chunks=[(f"[{material.label}]", None, False)]),))


def _same_drawn_state(a, b) -> bool:
    if a is None or b is None:
        return False
    if a is b:
        return True
    try:
        return bool(a == b)
    except Exception:  # states without a usable equality are compared by identity
        return False


def _display_spine(graph: ProtocolGraph, step, output: str, *, optional=False) -> tuple[str | None, bool]:
    """Choose the input drawn as ``output``'s lineage through ``step``.

    The first template input is the default display spine.  A step such as a pooled
    cleanup or size selection may carry several template classes through unchanged; if
    exactly one template has the output's own drawn state, that template is the output's
    display lineage. Returns the spine and whether this matching-state hint was used.
    This layout hint does not establish that the other templates did not contribute;
    their produced preparation lineages must remain visible.
    An unchanged view can draw its sole structural stock or measured analyte as
    the input. A calculation with only condition inputs follows one of them
    for display while preserving the other condition dependencies.
    """
    templates = [p.material for p in step.inputs if p.role is InputRole.TEMPLATE]
    if not templates:
        if step.kind is StepKind.GENERIC and not step.changes_molecule:
            analytes = [p.material for p in step.inputs if p.role is InputRole.ANALYTE]
            if len(analytes) == 1:
                return analytes[0], False
            if len(step.inputs) == 1 and step.inputs[0].role is InputRole.STRUCTURAL:
                return step.inputs[0].material, False
            if step.inputs and all(p.role is InputRole.CONDITION for p in step.inputs):
                return step.inputs[0].material, False
        if optional:
            return None, False
        raise ValueError(f"cannot draw step {step.id!r}: it has no template input")
    if len(templates) > 1:
        state = graph.materials[output].state
        same = [t for t in templates
                if _same_drawn_state(graph.materials[t].state, state)]
        if len(same) == 1:
            return same[0], True
    return templates[0], False


def _display_path(graph, terminal, stop_steps, *, optional=False):
    """Return the starting material and ordered steps of one display spine."""
    path = []
    current = terminal
    while ((step := graph.producer_of(current)) is not None
           and step.id not in stop_steps):
        spine, _ = _display_spine(graph, step, current, optional=optional)
        if spine is None:
            break
        path.append((step, current, spine))
        current = spine
    return current, list(reversed(path))


def _can_omit_handling(graph, step, output, spine):
    handling = step.kind in (StepKind.CLEANUP, StepKind.EXTRACTION, StepKind.POOL,
                             StepKind.SPLIT, StepKind.QUENCHING)
    documentary = step.kind is StepKind.GENERIC and not step.changes_molecule
    return ((handling or documentary) and step.geometry is None
            and _same_drawn_state(graph.materials[spine].state, graph.materials[output].state))


def _shows_sequenced_library(state, library):
    if _same_drawn_state(state, library):
        return True
    if isinstance(state, tuple):
        return any(_same_drawn_state(component, library) for component in state)
    return (isinstance(state, Scene) and isinstance(library, Construct)
            and any(tuple(strand.segs) == tuple(library.segments) for strand in state.strands.values()))


def _retained_sequencing_state(graph, material):
    """Recognize the drawn library before handling that preserves its structure."""
    pending = [(output, plan.library) for output, plan in graph.sequencing.items()]
    seen = set()
    while pending:
        output, library = pending.pop()
        if output == material:
            return True
        key = (output, id(library))
        if key in seen:
            continue
        seen.add(key)
        step = graph.producer_of(output)
        if step is None or step.geometry is not None:
            continue
        for port in step.inputs:
            if port.role is not InputRole.TEMPLATE:
                continue
            previous = graph.materials[port.material]
            if _can_omit_handling(graph, step, output, port.material):
                pending.append((port.material, library))
            elif not step.changes_molecule or step.kind is StepKind.SELECTION:
                previous_state = previous.chemical_state if previous.chemical_state is not None else previous.state
                if (_same_drawn_state(previous.state, graph.materials[output].state)
                        or _shows_sequenced_library(previous_state, library)):
                    pending.append((port.material, library))
    return False


def workflow_from_protocol_graph(graph: ProtocolGraph, terminal: str, *,
                                 stop_steps=frozenset(),
                                 omit_unchanged=frozenset()) -> Workflow:
    """Derive one display spine ending at any material in a validated graph.

    A workflow SVG remains linear, so the first template port is its display spine.
    Additional template inputs are named explicitly and produced contributing inputs are
    rendered as their own precursor workflows by :func:`protocol_graph_panels`.  The
    graph—not this display choice—retains the complete multi-input provenance.
    ``stop_steps`` names steps already drawn elsewhere on the page: the workflow then
    starts at the material such a step produced instead of repeating its lineage.
    ``omit_unchanged`` names handling steps shown separately in the full graph.
    Each must carry the same drawn molecular state through this spine. A pooled
    member can keep its drawing while the full graph records the other inputs.
    """
    if terminal not in graph.materials:
        raise ValueError(f"unknown protocol-graph material {terminal!r}")
    current, path = _display_path(graph, terminal, stop_steps)
    if omit_unchanged - {step.id for step, _, _ in path}:
        raise ValueError("omitted preparation step must be on the display spine")
    workflow = Workflow(_graph_material_state(graph.materials[current]), track_graph=False)
    if stop_steps:
        origin, lineage = _display_path(graph, terminal, frozenset(), optional=True)
    else:
        origin, lineage = current, path
    workflow.graph_lineage = (graph.name, (origin, *(output for _, output, _ in lineage)))
    workflow.graph_start = current
    workflow.graph_sequencing_endpoint = _retained_sequencing_state(graph, terminal)
    for step, output, spine_template in path:
        if step.id in omit_unchanged:
            if not _can_omit_handling(graph, step, output, spine_template):
                raise ValueError(f"{step.id}: omitted preparation must preserve the drawn state")
            continue
        geometry = step.geometry
        if (step.kind is StepKind.LIGATION
                and getattr(geometry, "availability", None) in ("known", "unavailable")
                and callable(getattr(geometry, "rows", None))):
            # The same ligation-ready state Workflow.ligate_adapter draws: the step's
            # declared adapter-end geometry (or its explicit source limitation).
            ready = MolecularState(getattr(geometry, "ready_label", "ligation-ready adapter ends"),
                                   tuple(geometry.rows()))
            workflow.reactions.append(Reaction(
                getattr(geometry, "action_label", "Adapter and substrate ends before ligation"),
                workflow.current, ready, getattr(geometry, "statement", "")))
            workflow.current = ready
        if step.kind is StepKind.EXTENSION and geometry is not None:
            from pcr import PrimerExtension

            if isinstance(geometry, PrimerExtension):
                ready = MolecularState("Primer annealed to the single strand", tuple(geometry.rows()))
                workflow.reactions.append(Reaction("Anneal the primer", workflow.current, ready,
                                                   geometry.statement))
                workflow.current = ready
        if (step.kind is StepKind.PCR and getattr(geometry, "availability", None) in
                ("exact", "regional", "single_contact", "strand_contacts")):
            bound = MolecularState("PCR primer binding", tuple(geometry.rows()))
            binding_action = {
                "single_contact": "Show one PCR primer contact",
                "strand_contacts": "Show checked PCR primer contacts",
            }.get(geometry.availability, "Anneal PCR primers")
            workflow.reactions.append(Reaction(binding_action, workflow.current,
                                               bound, geometry.statement))
            workflow.current = bound
        reagents = [graph.materials[p.material].label for p in step.inputs
                    if p.role is not InputRole.TEMPLATE and p.material != spine_template]
        notes = [("Inputs: " + "; ".join(reagents))] if reagents else []
        if step.kind is StepKind.TAGMENTATION and step.reason:
            notes.append(step.reason)
        if (step.kind is StepKind.PCR
                and getattr(geometry, "availability", None) == "unavailable"):
            notes.append("PCR geometry limitation: " + geometry.statement)
        if (step.kind is StepKind.CIRCULARIZATION
                and getattr(geometry, "availability", None) == "unavailable"):
            notes.append("Circularization geometry limitation: " + geometry.statement)
        other_templates = [graph.materials[p.material].label for p in step.inputs
                           if p.role is InputRole.TEMPLATE
                           and p.material != spine_template]
        if other_templates:
            notes.append("Additional template inputs: " + "; ".join(other_templates))
        other_outputs = []
        for other in step.outputs:
            if other == output:
                continue
            fate = graph.terminals.get(other)
            suffix = f" → {fate.disposition.value}" if fate is not None else ""
            other_outputs.append(graph.materials[other].label + suffix)
        if other_outputs:
            notes.append("Other outputs: " + "; ".join(other_outputs))
        note = ". ".join(notes)
        after = _graph_material_state(graph.materials[output])
        reaction = Reaction(step.label, workflow.current, after, note)
        workflow.reactions.append(reaction)
        workflow.current = after
    return workflow


def _workflow_start(graph: ProtocolGraph, terminal: str, stop_steps) -> str:
    """The material a stopped display spine starts from (see ``stop_steps``)."""
    return _display_path(graph, terminal, stop_steps)[0]


def _stop_at(graph, material):
    producer = graph.producer_of(material)
    return frozenset({producer.id}) if producer is not None else frozenset()


def _connected_first_view(graph, windows, production_materials):
    """Join consecutive windows when the graph proves a shared template route."""
    routes = []
    for endpoint, start in windows:
        if endpoint not in production_materials or start not in graph.materials:
            raise ValueError("first-view path needs a production endpoint and known start")
        if endpoint == start or _workflow_start(graph, endpoint, _stop_at(graph, start)) != start:
            raise ValueError("first-view start must precede the endpoint on its display spine")
        if routes:
            previous, origin, omitted = routes[-1]
            gap_start, gap = _display_path(graph, start, _stop_at(graph, previous), optional=True)
            if gap_start == previous:
                gap_handling = {step.id for step, output, spine in gap
                                if step.kind not in (StepKind.POOL, StepKind.SPLIT)
                                and _can_omit_handling(graph, step, output, spine)}
                routes[-1] = (endpoint, origin, omitted | gap_handling)
                continue
        routes.append((endpoint, start, frozenset()))
    return routes


def protocol_graph_panels(graph: ProtocolGraph, cls: str = "long", *,
                          annotations: bool = False,
                          paths: tuple[tuple[str, tuple[str, ...]], ...] | None = None,
                          first_view: tuple[tuple[str, str], ...] = (),
                          private_preview: bool = False,
                          collapse_precursors: bool = False) -> str:
    """Render sequencing lineages, produced precursors, and every other terminal.

    Linear SVGs stay readable while the graph may branch and join.  A non-spine input
    whose material was produced inside the protocol gets a separate precursor panel;
    unproduced reagents and samples remain explicit in the consuming reaction's notes.
    A produced input whose producing step is already drawn on the spine (a sibling output
    of that step) is named there and is not redrawn as a precursor.

    ``annotations=True`` also renders every graph annotation (including source
    discrepancies): intro and before-workflow slots ahead of the panels, after-workflow
    and sequencing slots after them.  Pages that place annotation slots themselves keep
    the default and must not combine both.

    ``paths`` optionally supplies ordered (endpoint, stop-step IDs) views. Every
    graph reaction must appear on at least one displayed spine. This changes only
    presentation: paths use the same graph states and cannot omit a branch reaction.

    ``collapse_precursors`` puts separately drawn precursors after the main
    spine in a closed disclosure. Their use still appears on the main spine.

    ``first_view`` supplies ordered (endpoint, starting material) windows.
    Consecutive windows on one display spine form one route. The renderer
    includes the intervening graph steps, with proven unchanged handling left
    in the full workflow disclosure. Validation and source annotations stay
    outside the disclosure.

    ``private_preview`` permits local rendering while graph requirements remain
    open. Publication metadata is emitted only after publication validation.
    """
    panels = []
    if not private_preview:
        graph.require_publishable()
        from model_completeness import markup as completeness_markup
        panels.append(completeness_markup(graph))
    if annotations:
        from protocol_views import render_annotations
        from protocol_graph import AnnotationSlot
        for slot in (AnnotationSlot.INTRO, AnnotationSlot.BEFORE_WORKFLOW):
            markup = render_annotations(graph, slot)
            if markup:
                panels.append(markup)
    # Imported here because the independent checker also reads chemdraw states.
    from chemistry_validation import warnings as validation_warnings
    warnings = validation_warnings(graph)
    if warnings:
        def warning_label(target: str) -> str:
            owner = target.split(":", 1)[0]
            if owner in graph.steps:
                return graph.steps[owner].label
            if owner in graph.materials:
                return graph.materials[owner].label
            return target

        items = "\n".join(
            f"<li><strong>{html.escape(warning_label(warning.target))}</strong> "
            f"({html.escape(warning.target)}): {html.escape(warning.message)}</li>"
            for warning in warnings)
        panels.append(
            '<aside class="validation-warnings"><h3>Validation warnings</h3>'
            f'<ul>{items}</ul></aside>')
    main_outputs = list(graph.sequencing) + [
        t.material for t in graph.terminals.values()
        if t.disposition is Disposition.CONSTRUCT]
    # Molecular inputs and reagents can support the production workflow,
    # including a prepared catalyst used directly in a production reaction.
    # An analytical output can affect conditions without contributing its aliquot.
    contributing_roles = {InputRole.TEMPLATE, InputRole.STRUCTURAL, InputRole.NUCLEOTIDES, InputRole.CATALYST,
                          InputRole.SELECTION, InputRole.SPIKE_IN, InputRole.SELF_PRIMER}
    production_materials = set()
    pending = list(main_outputs)
    while pending:
        material_id = pending.pop()
        if material_id in production_materials:
            continue
        production_materials.add(material_id)
        producer = graph.producer_of(material_id)
        if producer is not None:
            pending.extend(port.material for port in producer.inputs
                           if port.role in contributing_roles)

    routes = _connected_first_view(graph, first_view, production_materials)
    for endpoint, start, omitted in routes:
        material = graph.materials[endpoint]
        if len(routes) > 1:
            panels.append(f"<h3>{html.escape(material.label)}</h3>")
        panels.append(workflow_panel(
            workflow_from_protocol_graph(graph, endpoint, stop_steps=_stop_at(graph, start),
                                         omit_unchanged=omitted), cls=cls,
            caption=f'{graph.materials[start].label} → {material.label}'))
    if first_view:
        panels.append("<details><summary>Full preparation and material outcomes</summary>")

    if paths is not None:
        displayed = set()
        for endpoint, stop_steps in paths:
            if endpoint not in graph.materials or set(stop_steps) - set(graph.steps):
                raise ValueError("workflow path refers to an unknown material or stop step")
            current = endpoint
            while ((step := graph.producer_of(current)) is not None
                   and step.id not in stop_steps):
                displayed.add(step.id)
                current, _ = _display_spine(graph, step, current)
            material = graph.materials[endpoint]
            panels.append(f"<h3>{html.escape(material.label)}</h3>")
            panels.append(workflow_panel(
                workflow_from_protocol_graph(graph, endpoint, stop_steps=frozenset(stop_steps)),
                cls=cls, caption=f"{material.label} preparation",
                reference=endpoint not in production_materials))
        missing = set(graph.steps) - displayed
        if missing:
            raise ValueError("explicit workflow paths omit graph reactions: " + ", ".join(sorted(missing)))
        if not set(main_outputs) <= {endpoint for endpoint, _ in paths}:
            raise ValueError("explicit workflow paths omit a primary graph output")
    for material_id in (() if paths is not None else main_outputs):
        material = graph.materials[material_id]
        panels.append(f"<h3>{html.escape(material.label)}</h3>")
        rendered_precursors = set()

        def spine_steps(endpoint, stop=frozenset()):
            steps = set()
            current = endpoint
            while (step := graph.producer_of(current)) is not None and step.id not in stop:
                spine, _ = _display_spine(graph, step, current, optional=True)
                if spine is None:
                    break
                steps.add(step.id)
                current = spine
            return steps

        # Steps already drawn on this terminal's page section.  A precursor lineage is
        # drawn only until it reaches one of them, so a sibling output of a drawn step is
        # shown as its own state rather than as a repeat of the shared lineage.
        drawn = spine_steps(material_id)

        def precursor_endpoints(endpoint, stop=frozenset()):
            # Collected per spine step while walking upstream, returned source-first.
            groups = []
            current = endpoint
            while (step := graph.producer_of(current)) is not None and step.id not in stop:
                spine, _ = _display_spine(graph, step, current, optional=True)
                if spine is None:
                    break
                found = []
                groups.append(found)
                for port in step.inputs:
                    if port.material == spine or port.role not in {
                            InputRole.TEMPLATE, InputRole.STRUCTURAL,
                            InputRole.ANALYTE, InputRole.SPIKE_IN, InputRole.CONDITION}:
                        continue
                    producer = graph.producer_of(port.material)
                    if producer is None or port.material in rendered_precursors:
                        continue
                    if port.role is InputRole.CONDITION and (
                            producer.id in drawn
                            or _display_spine(graph, producer, port.material, optional=True)[0] is None):
                        continue
                    rendered_precursors.add(port.material)
                    prior = frozenset(drawn)
                    drawn.update(spine_steps(port.material, prior))
                    found.extend(precursor_endpoints(port.material, prior))
                    found.append((port.material, prior))
                current = spine
            return [entry for group in reversed(groups) for entry in group]

        precursor_panels = []
        for precursor, prior in precursor_endpoints(material_id):
            precursor_material = graph.materials[precursor]
            precursor_workflow = workflow_from_protocol_graph(graph, precursor,
                                                              stop_steps=prior)
            branch = graph.producer_of(_workflow_start(graph, precursor, prior))
            if branch is not None and branch.id in prior:
                heading = (f"{precursor_material.label} — continues from "
                           f"“{branch.label}”")
            else:
                heading = f"{precursor_material.label} — precursor"
            precursor_panels.append(f"<h4>{html.escape(heading)}</h4>")
            precursor_panels.append(workflow_panel(
                precursor_workflow, cls=cls,
                caption=f"{precursor_material.label} preparation",
                reference=precursor not in production_materials))
        if not collapse_precursors:
            panels.extend(precursor_panels)
        panels.append(workflow_panel(workflow_from_protocol_graph(graph, material_id), cls=cls,
                                     caption=f"{material.label} provenance"))
        if collapse_precursors and precursor_panels:
            panels.extend(("<details><summary>Supporting preparation workflows</summary>",
                           *precursor_panels, "</details>"))
    other_terminals = [terminal for terminal in graph.terminals.values()
                       if terminal.material not in main_outputs]
    if other_terminals:
        panels.append("<details><summary>Other material outcomes</summary>")
        for terminal in other_terminals:
            material = graph.materials[terminal.material]
            target = html.escape(material.id, quote=True)
            fate = html.escape(terminal.disposition.value)
            label = html.escape(material.label)
            reason = html.escape(terminal.reason)
            body = (f"<h4>{label} — {fate}</h4>"
                    + (f"<p>{reason}</p>" if reason else ""))
            if material.state is not None:
                body += panel(_graph_material_state(material).rows, cls=cls)
            else:
                body += "<p>Molecular structure is not represented in this graph.</p>"
            panels.append(
                f'<section data-graph-target="{target}" '
                f'data-graph-disposition="{html.escape(terminal.disposition.value, quote=True)}">'
                f'{body}</section>')
        panels.append("</details>")
    if first_view:
        panels.append("</details>")
    if annotations:
        for slot in (AnnotationSlot.AFTER_WORKFLOW, AnnotationSlot.SEQUENCING):
            markup = render_annotations(graph, slot)
            if markup:
                panels.append(markup)
    rendered = "\n".join(panels)
    example = ''
    if graph.representation == 'illustrative_example':
        example = ('<p class="info" data-protocol-representation="illustrative_example">'
                   '<strong>Illustrative example.</strong> '
                   + html.escape(graph.example_description) + '</p>')
    if graph.required_output is Disposition.CONSTRUCT:
        return (example + '<section data-protocol-complete="true" data-protocol-output="constructed DNA">'
                + rendered + '</section>')
    return example + rendered


def strand_row(con: Construct, strand: str = "top", indent: int = 0,
               prefix: str | None = None, suffix: str | None = None, *,
               repeat_template: bool = False) -> Row:
    """A full duplex strand. Defaults label top as 5'-...-3' and bottom as 3'-...-5'."""
    if strand not in ("top", "bottom"):
        raise ValueError("strand must be 'top' or 'bottom'")
    if prefix is None:
        prefix = "… " if repeat_template else ("5'- " if strand == "top" else "3'- ")
    if suffix is None:
        suffix = " …" if repeat_template else (" -3'" if strand == "top" else " -5'")
    segments = [s for s in con if len(s)]
    chunks = [
        ((s.top if strand == "top" else s.bottom_text()), s.tag, s.inferred)
        for s in segments
    ]
    start = indent + len(prefix)
    return Row(chunks=chunks, indent=indent, prefix=prefix, suffix=suffix,
               visual=StrandVisual(start, start + len(con),
                                   "right" if strand == "top" else "left"),
               chunk_titles=[s.hover_text() for s in segments],
               placeholder_chunks=frozenset(i for i, s in enumerate(segments)
                                            if s.placeholder),
               repeat_template=repeat_template,
               repeat_chunks=range(len(chunks)) if repeat_template else range(0))


def annotation_rows(con: Construct, indent: int = 0, prefix_width: int = 4,
                    gap: int = 2, *, mark_features: bool = False) -> list[Row]:
    """Label rows beneath a duplex, each label left-aligned under its segment.

    Labels that would collide are pushed down a level, so this never silently overlaps.
    """
    placed: list[list[tuple[int, str, str | None, bool]]] = []
    pos = 0
    for s in con:
        label = s.name
        if mark_features and s.feature:
            label = "^ " + (label or " · ".join(
                str(item) for item in (s.feature.label, s.feature.part) if item))
        if label:
            for level in placed:
                end = level[-1][0] + len(level[-1][1])
                if pos >= end + gap:
                    level.append((pos, label, s.tag, s.inferred))
                    break
            else:
                placed.append([(pos, label, s.tag, s.inferred)])
        pos += len(s)

    rows: list[Row] = []
    for level in placed:
        chunks: list[tuple[str, str | None, bool]] = []
        col = 0
        for start, label, tag, inf in level:
            if start > col:
                chunks.append((" " * (start - col), None, False))
            chunks.append((label, tag, inf))
            col = start + len(label)
        rows.append(Row(chunks=chunks, indent=indent + prefix_width))
    return rows


def feature_rows(con: Construct, indent: int = 0, prefix_width: int = 0, *,
                 labels: Mapping[str, str] | None = None) -> list[Row]:
    """Rows locating identifier semantics beneath a construct.

    One row per occurrence keeps multipart barcodes readable and makes the marker's
    starting column exact.  It is intentionally derived from ``Segment.feature`` rather
    than colour tags or prose names.
    """
    rows, pos = [], 0
    for s in con:
        if s.feature:
            f = s.feature
            details = [labels.get(f.id, f.label) if labels else f.label]
            if f.part:
                details.append(str(f.part))
            rows.append(Row(chunks=[("^ " + " · ".join(details), s.tag, s.inferred)],
                            indent=indent + prefix_width + pos))
        pos += len(s)
    return rows


def duplex_rows(con: Construct, label: str = "", *,
                bottom: Sequence[Segment] | None = None,
                unpaired: Sequence[str] = ()) -> list[Row]:
    """A final-library duplex with one aligned label per segment.

    Identifier labels use a caret on the segment's name at its exact starting
    column. The construct retains its independent identifier metadata.
    """
    scene = Scene.duplex(list(con), label=label, bottom=bottom, unpaired=unpaired)
    sequence_column = (len(label) + 1 if label else 0) + len("5'- ")
    return [*scene.rows(),
            *annotation_rows(con, prefix_width=sequence_column, mark_features=True)]


def junction_row(con: Construct, left: str, right: str, text: str = "ligation",
                 ch: str = "*", indent: int = 0, prefix_width: int = 4) -> Row:
    """Mark the exact boundary between two adjacent construct segments.

    Naming both sides makes the marker follow the chemistry when segment lengths change,
    and refuses to draw it if another segment is inserted at the claimed junction.
    """
    names = [s.name for s in con]
    try:
        i, j = names.index(left), names.index(right)
    except ValueError as exc:
        raise ValueError(f"ligation junction needs segments {left!r} and {right!r}") from exc
    if j != i + 1:
        raise ValueError(f"ligation junction segments are not adjacent: {left!r}, {right!r}")
    boundary = con.span(left)[1]
    marker = ch * 2 + (" " + text if text else "")
    return Row(chunks=[(" " * (boundary - 1) + marker, None, False)],
               indent=indent + prefix_width)


def primer_row(con: Construct, seq_segments: Sequence[Segment], anchor: str,
               direction: str = ">", indent: int = 0, prefix_width: int = 4,
               arrow: int = 8, label_5p: bool = True) -> Row:
    """A primer drawn above/below the construct, positioned by segment name.

    `anchor` is the segment the primer's 5'-most drawn base sits over (for '>'), so the
    column arithmetic is done here rather than by counting spaces in a heredoc.
    """
    start = con.offset(anchor)
    chunks: list[tuple[str, str | None, bool]] = []
    pre = "5'- " if label_5p else ""
    pad = start + prefix_width - len(pre)
    if pad < 0:
        raise ValueError(
            f"primer anchored at {anchor!r} starts before column 0 "
            f"(needs {-pad} more columns of indent)"
        )
    chunks.append((" " * pad, None, False))
    if pre:
        chunks.append((pre, None, False))
    for s in seq_segments:
        chunks.append((s.top, s.tag, s.inferred))
    chunks.append(("-" * arrow + (">" if direction == ">" else ""), None, False))
    return Row(chunks=chunks, indent=indent)


def panel_legacy(rows: Iterable[Row], cls: str = "long",
                 caption: str | None = None) -> str:
    """The original character-grid ``<pre>`` renderer, retained as a fallback."""
    body = []
    if caption:
        body.append(f"<i>{html.escape(caption)}</i>")
        body.append("")
    body.extend(r.html() for r in rows)
    return f'<pre>\n<align class="{cls}">\n' + "\n".join(body) + "\n</align>\n</pre>"


def _svg_classes(tag: str | None, inferred: bool) -> str:
    classes = [f"chem-{t}" for t in (tag or "").split("+") if t]
    if inferred:
        classes.append("chem-inferred")
    return " ".join(classes)


def routed_strand_polygon(points: Sequence[tuple[float, float]], *, width: float = 11.0,
                          arrow_at: str | None = None) -> str:
    """Return a constant-width polygon following an arbitrary strand centreline.

    This is the common geometry behind curved hairpins and branched Y adapters.  The
    caller declares only a route and molecular direction; it does not hand-build SVG
    corners. ``arrow_at`` may be ``start``, ``end`` or ``None`` for a covalent segment
    whose directional continuation is already visible in adjacent strand geometry.
    """
    route = [tuple(map(float, point)) for point in points]
    if len(route) < 2 or arrow_at not in (None, "start", "end"):
        raise ValueError("a routed strand needs two points and a valid arrow position")
    if arrow_at == "start":
        route.reverse()
        arrow_at = "end"

    tip = None
    if arrow_at == "end":
        tip = route[-1]
        dx, dy = tip[0] - route[-2][0], tip[1] - route[-2][1]
        length = math.hypot(dx, dy)
        if length < width:
            raise ValueError("last routed-strand segment is too short for an arrowhead")
        arrow_length = width * .9
        route[-1] = (tip[0] - dx / length * arrow_length,
                     tip[1] - dy / length * arrow_length)

    normals = []
    for first, second in zip(route, route[1:]):
        dx, dy = second[0] - first[0], second[1] - first[1]
        length = math.hypot(dx, dy)
        if length == 0:
            raise ValueError("routed strand cannot contain a zero-length segment")
        normals.append((-dy / length, dx / length))
    half = width / 2.0
    offsets = []
    for index in range(len(route)):
        if index == 0:
            nx, ny = normals[0]
        elif index == len(route) - 1:
            nx, ny = normals[-1]
        else:
            nx, ny = normals[index - 1][0] + normals[index][0], \
                     normals[index - 1][1] + normals[index][1]
            size = math.hypot(nx, ny)
            if size < 1e-9:
                nx, ny = normals[index]
            else:
                nx, ny = nx / size, ny / size
        offsets.append((nx * half, ny * half))
    left = [(x + dx, y + dy) for (x, y), (dx, dy) in zip(route, offsets)]
    right = [(x - dx, y - dy) for (x, y), (dx, dy) in zip(route, offsets)]
    polygon = left + ([tip] if tip is not None else []) + list(reversed(right))
    return " ".join(f"{x:.2f},{y:.2f}" for x, y in polygon)


def sample_routed_points(vertices: Sequence[tuple[float, float]], count: int
                         ) -> tuple[tuple[float, float], ...]:
    """Place readable base centres at equal intervals along a routed strand."""
    if count < 1 or len(vertices) < 2:
        raise ValueError("routed bases need a non-empty sequence and at least two vertices")
    lengths = [math.dist(a, b) for a, b in zip(vertices, vertices[1:])]
    total = sum(lengths)
    if total == 0:
        raise ValueError("routed bases need a non-zero path")
    points = []
    for index in range(count):
        wanted = total * (index + 1) / (count + 1)
        walked = 0.0
        for (first, second), length in zip(zip(vertices, vertices[1:]), lengths):
            if wanted <= walked + length:
                fraction = (wanted - walked) / length
                points.append((first[0] + (second[0] - first[0]) * fraction,
                               first[1] + (second[1] - first[1]) * fraction))
                break
            walked += length
    return tuple(points)


def _routed_base_text(sequence: str, points: Sequence[tuple[float, float]],
                      *, placeholder: bool = False) -> str:
    if len(sequence) != len(points):
        raise ValueError("one routed point is required for every displayed base")
    css_class = "chem-routed-base chem-placeholder" if placeholder else "chem-routed-base"
    return "".join(
        f'<text class="{css_class}" x="{x:.2f}" y="{y + 3.8:.2f}" '
        f'text-anchor="middle">{html.escape(base)}</text>'
        for base, (x, y) in zip(sequence, points)
    )


def _svg_row(row: Row, *, x: float, y: float, font: float, cell: float,
             pairing_scopes: dict | None = None) -> list[str]:
    """Render one row; molecular geometry comes from typed metadata, never ASCII art."""
    baseline = y + font
    visual = row.visual
    out: list[str] = []

    visuals = visual if isinstance(visual, tuple) else (() if visual is None else (visual,))
    for closure in (v for v in visuals if isinstance(v,CircleClosureVisual)):
        left=x+closure.start*cell-4;right=x+closure.end*cell+4
        middle=y+(font+3)/2;bottom=y+font*2.7
        out.append(f'<path class="chem-circle-closure" fill="none" stroke="var(--ink-muted)" '
                   f'stroke-width="1.6" d="M {right:.2f} {middle:.2f} '
                   f'Q {right+10:.2f} {middle:.2f} {right+10:.2f} {middle+10:.2f} '
                   f'V {bottom-8:.2f} Q {right+10:.2f} {bottom:.2f} {right+2:.2f} {bottom:.2f} '
                   f'H {left-2:.2f} Q {left-10:.2f} {bottom:.2f} {left-10:.2f} {bottom-8:.2f} '
                   f'V {middle+10:.2f} Q {left-10:.2f} {middle:.2f} {left:.2f} {middle:.2f}">'
                   f'<title>{html.escape(closure.label)}</title></path>')
    for strand_visual in (v for v in visuals if isinstance(v, StrandVisual)):
        x1 = x + strand_visual.start * cell - 4
        x2 = x + strand_visual.end * cell + 4
        top, bottom, middle = y - 1, y + font + 4, y + (font + 3) / 2
        head = min(10.0, max(5.0, (x2 - x1) / 4))
        if strand_visual.direction == "right":
            points = ((x1, top), (x2 - head, top), (x2, middle),
                      (x2 - head, bottom), (x1, bottom))
        else:
            points = ((x2, top), (x1 + head, top), (x1, middle),
                      (x1 + head, bottom), (x2, bottom))
        coords = " ".join(f"{a:.2f},{b:.2f}" for a, b in points)
        out.append(f'<polygon class="chem-strand-box" points="{coords}"/>')

    # Component fills sit over the neutral strand box but under selectable sequence text.
    # The palette is derived deterministically from identity, so the same adapter at both
    # ends always receives the same background without callers choosing colours.
    for component in (v for v in visuals if isinstance(v, ComponentVisual)):
        x1 = x + component.start * cell
        x2 = x + component.end * cell
        palette = sum((i + 1) * ord(ch) for i, ch in enumerate(component.group)) % 4 + 1
        out.append(f'<rect class="chem-component chem-component-{palette}" '
                   f'x="{x1:.2f}" y="{y - 1:.2f}" width="{x2 - x1:.2f}" '
                   f'height="{font + 5:.2f}" rx="2"><title>'
                   f'{html.escape(component.group)}</title></rect>')

    if isinstance(visual, SpanVisual):
        x1, x2 = x + visual.start * cell, x + visual.end * cell
        rule_y = y + 3.0
        out.append(f'<path class="chem-binding-span" d="M {x1:.2f} {rule_y + 4:.2f} '
                   f'V {rule_y:.2f} H {x2:.2f} V {rule_y + 4:.2f}"/>')
        if visual.label:
            out.append(f'<text class="chem-binding-label" x="{x2 + 7:.2f}" '
                       f'y="{baseline:.2f}">{html.escape(visual.label)}</text>')
        return out

    arrow_visuals = [v for v in visuals if isinstance(v, ArrowVisual)]
    for arrow_visual in arrow_visuals:
        x1, x2 = x + arrow_visual.start * cell, x + arrow_visual.end * cell
        line_y = y + font * .58
        tip = x1 if arrow_visual.direction == "left" else x2
        tail = x2 if arrow_visual.direction == "left" else x1
        out.append(f'<line class="chem-process-arrow" x1="{tail:.2f}" y1="{line_y:.2f}" '
                   f'x2="{tip:.2f}" y2="{line_y:.2f}"/>')
        sign = 1 if arrow_visual.direction == "left" else -1
        points = ((tip, line_y), (tip + sign * 7, line_y - 4),
                  (tip + sign * 7, line_y + 4))
        coords = " ".join(f"{a:.2f},{b:.2f}" for a, b in points)
        out.append(f'<polygon class="chem-process-arrowhead" points="{coords}"/>')
        if arrow_visual.label:
            after = arrow_visual.label_after or arrow_visual.direction == "right"
            label_x = x2 + 7 if after else x1 - 7
            anchor = "start" if after else "end"
            out.append(f'<text class="chem-process-label" x="{label_x:.2f}" '
                       f'y="{baseline:.2f}" text-anchor="{anchor}">'
                       f'{html.escape(arrow_visual.label)}</text>')
    if arrow_visuals and not any(isinstance(v, StrandVisual) for v in visuals):
        return out

    for cap in (v for v in visuals if isinstance(v, HairpinCapVisual)):
        attach_x = x + cap.column * cell
        top_y = y + (font + 3) / 2
        bottom_y = top_y + font * 1.42
        sign = 1.0 if cap.side == "right" else -1.0
        stem_bases = cap.stem_length or max(3, min(12, len(cap.sequence) // 4))
        loop_bases = len(cap.sequence) - 2 * stem_bases - cap.overhang_length
        stem_extent = max(48.0, stem_bases * 11.5)
        loop_vertical = max(42.0, bottom_y - top_y + 24.0)
        loop_path = max(loop_bases * 11.5, loop_vertical + 32.0)
        loop_run = (loop_path - loop_vertical) / 2.0
        outer_x = attach_x + sign * stem_extent
        far_x = outer_x + sign * loop_run
        if cap.side == "right":
            route = ((attach_x, top_y), (outer_x, top_y), (far_x, top_y),
                     (far_x, top_y + loop_vertical),
                     (outer_x, top_y + loop_vertical), (attach_x, bottom_y))
        else:
            # The closed strand reaches the left adapter on the bottom strand and exits
            # it onto the top strand, so sequence order is bottom-to-top at this end.
            route = ((attach_x, bottom_y), (outer_x, top_y + loop_vertical),
                     (far_x, top_y + loop_vertical), (far_x, top_y),
                     (outer_x, top_y), (attach_x, top_y))
        base_points = sample_routed_points(route, len(cap.sequence))
        title = html.escape(cap.title or cap.label)
        if cap.stem_length:
            left_stem = base_points[:cap.stem_length]
            end = len(base_points) - cap.overhang_length
            right_stem = base_points[end - cap.stem_length:end]
            for first, second in zip(left_stem, reversed(right_stem)):
                out.append(f'<line class="chem-y-adapter-rung" x1="{first[0]:.2f}" '
                           f'y1="{first[1]:.2f}" x2="{second[0]:.2f}" '
                           f'y2="{second[1]:.2f}"/>')
        out.append(
            f'<g><title>{title}</title><polygon class="chem-routed-strand chem-hairpin-cap" '
            f'points="{routed_strand_polygon(route)}"/>'
            f'{_routed_base_text(cap.sequence, base_points, placeholder=cap.placeholder)}</g>'
        )
        anchor = "end" if cap.side == "left" else "start"
        label_x = far_x + sign * 7.0
        out.append(f'<text class="chem-hairpin-label" x="{label_x:.2f}" '
                   f'y="{top_y + loop_vertical / 2 + 4:.2f}" text-anchor="{anchor}">'
                   f'{html.escape(cap.label)}</text>')

    for adapter in (v for v in visuals if isinstance(v, YAdapterVisual)):
        attach_x = x + adapter.column * cell
        upper_y = y + (font + 3) / 2
        lower_y = upper_y + font * 1.42
        sign = -1.0 if adapter.side == "left" else 1.0
        stem_extent = adapter.stem_length * 11.5
        stem_x = attach_x + sign * stem_extent
        upper_unpaired = max(1, len(adapter.upper_sequence) - adapter.stem_length)
        lower_unpaired = max(1, len(adapter.lower_sequence) - adapter.stem_length)
        upper_arm_x = stem_x + sign * upper_unpaired * 11.5
        lower_arm_x = stem_x + sign * lower_unpaired * 11.5
        upper_end_y, lower_end_y = upper_y - 28.0, lower_y + 28.0
        for rung in range(1, adapter.stem_length + 1):
            rung_x = attach_x + sign * rung * 11.5
            out.append(f'<line class="chem-y-adapter-rung" x1="{rung_x:.2f}" '
                       f'y1="{upper_y:.2f}" x2="{rung_x:.2f}" y2="{lower_y:.2f}"/>')
        upper_outward = ((attach_x, upper_y), (stem_x, upper_y),
                         (upper_arm_x, upper_end_y))
        lower_outward = ((attach_x, lower_y), (stem_x, lower_y),
                         (lower_arm_x, lower_end_y))
        # Molecular directions alternate around the formerly closed dumbbell: top runs
        # left-to-right and bottom right-to-left.  Hence one branch points inward and the
        # other outward at each end.
        upper_route = tuple(reversed(upper_outward)) if adapter.side == "left" else upper_outward
        lower_route = lower_outward if adapter.side == "left" else tuple(reversed(lower_outward))
        upper_points = sample_routed_points(upper_route, len(adapter.upper_sequence))
        lower_points = sample_routed_points(lower_route, len(adapter.lower_sequence))
        out.append(f'<g><title>{html.escape(adapter.upper_title)}</title>'
                   f'<polygon class="chem-routed-strand chem-y-adapter-arm" '
                   f'points="{routed_strand_polygon(upper_route, arrow_at="end")}"/>'
                   f'{_routed_base_text(adapter.upper_sequence, upper_points, placeholder=adapter.placeholder)}</g>')
        out.append(f'<g><title>{html.escape(adapter.lower_title)}</title>'
                   f'<polygon class="chem-routed-strand chem-y-adapter-arm" '
                   f'points="{routed_strand_polygon(lower_route, arrow_at="end")}"/>'
                   f'{_routed_base_text(adapter.lower_sequence, lower_points, placeholder=adapter.placeholder)}</g>')
        anchor = "end" if adapter.side == "left" else "start"
        label_x = (min(upper_arm_x, lower_arm_x) if adapter.side == "left"
                   else max(upper_arm_x, lower_arm_x)) + sign * 4.0
        out.append(f'<text class="chem-y-adapter-label" x="{label_x:.2f}" '
                   f'y="{upper_end_y - 3:.2f}" text-anchor="{anchor}">'
                   f'{html.escape(adapter.upper_label)}</text>')
        out.append(f'<text class="chem-y-adapter-label" x="{label_x:.2f}" '
                   f'y="{lower_end_y + font:.2f}" text-anchor="{anchor}">'
                   f'{html.escape(adapter.lower_label)}</text>')

    if isinstance(visual, CommentVisual):
        out.append(f'<text class="chem-comment" x="{x + visual.start * cell:.2f}" '
                   f'y="{baseline:.2f}">{html.escape(visual.text)}</text>')
        return out

    start = " " * row.indent + row.prefix
    pieces = [html.escape(start, quote=False)]
    titles = row.chunk_titles or [None] * len(row.chunks)
    for i, ((text, tag, inferred), title) in enumerate(zip(row.chunks, titles)):
        classes = _svg_classes(tag, inferred)
        if i in row.placeholder_chunks:
            classes = (classes + " chem-placeholder").strip()
        if title:
            classes = (classes + " chem-has-tip").strip()
        attr = f' class="{classes}"' if classes else ""
        if i in row.repeat_chunks:
            attr += ' data-chem-repeat-bases="true"'
        if kind := dict(row.terminus_chunks).get(i):
            attr += f' data-chem-terminus="{kind}"'
        tooltip = f"<title>{html.escape(title)}</title>" if title else ""
        pieces.append(f"<tspan{attr}>{tooltip}{html.escape(text, quote=False)}</tspan>")
    pieces.append(html.escape(row.suffix, quote=False))
    text_class = ' class="chem-strand-text"' if any(
        isinstance(v, StrandVisual) for v in visuals
    ) else ""
    native = [v for v in visuals if isinstance(v, StrandVisual)]
    pairing = ""
    if pairing_scopes is not None and len(native) == 1 and native[0].pairing_scope is not None:
        strand_visual = native[0]
        scope = pairing_scopes.setdefault(strand_visual.pairing_scope, len(pairing_scopes))
        strand = html.escape(strand_visual.strand, quote=True)
        partner = html.escape(strand_visual.partner, quote=True)
        pairing = (f' data-chem-pairing-scope="{scope}" data-chem-strand="{strand}"'
                   f' data-chem-partner="{partner}"'
                   f' data-chem-sequence-start="{strand_visual.start}"'
                   f' data-chem-sequence-end="{strand_visual.end}"')
    elif pairing_scopes is not None and len(native) > 1:
        spans = [
            (pairing_scopes.setdefault(v.pairing_scope, len(pairing_scopes)),
             v.strand, v.partner, v.start, v.end)
            for v in native if v.pairing_scope is not None
        ]
        if spans:
            pairing = f' data-chem-strand-spans="{html.escape(json.dumps(spans), quote=True)}"'
    seam = (' data-chem-ligation-seam="true"' if any(
        isinstance(visual, CircleClosureVisual) for visual in visuals
    ) else "")
    primer = ' data-chem-sequencing-primer="true"' if row.sequencing_primer else ""
    template = ' data-chem-sequencing-template="true"' if row.sequencing_template else ""
    repeat = ' data-chem-repeat-template="true"' if row.repeat_template else ""
    if row.repeat_template and len(native) == 1 and native[0].direction == "left":
        repeat += ' data-chem-repeat-direction="left"'
    if row.repeat_reads:
        ranges = html.escape(json.dumps(row.repeat_reads), quote=True)
        repeat += f' data-chem-repeat-reads="{ranges}"'
    if row.repeat_dinucleotide_reads:
        ranges = html.escape(json.dumps(row.repeat_dinucleotide_reads), quote=True)
        repeat += f' data-chem-repeat-dinucleotide-reads="{ranges}"'
    out.append(f'<text{text_class}{pairing}{seam}{primer}{template}{repeat} x="{x:g}" y="{baseline:.2f}" xml:space="preserve">'
               + "".join(pieces) + "</text>")
    return out


def panel_svg(rows: Iterable[Row], cls: str = "long",
              caption: str | None = None) -> str:
    """Render a selectable, fixed-scale SVG character grid.

    Every row remains one SVG text node, with coloured sequence regions as ``tspan``
    children.  Decorative geometry can therefore evolve without turning bases into
    paths or compromising copy/paste.  The intrinsic pixel width deliberately follows
    the longest row; CSS scrolls it instead of shrinking the font.
    """
    rows = list(rows)
    font = 11.8 if cls == "long" else 13.4
    cell = font * 0.602                 # IBM Plex Mono advance width
    line = font * 1.42
    pad_x, pad_y = 14.0, 12.0
    columns = max([len(r.plain()) for r in rows] or [1])
    width = max(280.0, pad_x * 2 + columns * cell)
    height = max(42.0, pad_y * 2 + max(1, len(rows)) * line)
    text_rows, _ = _svg_rows(rows, x=pad_x, y=pad_y, font=font, line=line)
    label = html.escape(caption or "Molecular construct diagram", quote=True)
    cap = (f'<figcaption>{html.escape(caption)}</figcaption>' if caption else "")
    svg = (f'<svg class="chem-svg {html.escape(cls)}" width="{width:.0f}" '
           f'height="{height:.0f}" viewBox="0 0 {width:.2f} {height:.2f}" '
           f'role="img" aria-label="{label}">\n' + "\n".join(text_rows) + "\n</svg>")
    return f'<figure class="chem-panel">{cap}<div class="diagram-scroll">{svg}</div></figure>'


def _svg_rows(rows: Sequence[Row], *, x: float, y: float, font: float,
              line: float) -> tuple[list[str], float]:
    """SVG elements for one state, returning elements and the next y coordinate."""
    out = []
    cell = font * 0.602
    pairing_scopes = {}
    for row in rows:
        out.extend(_svg_row(row, x=x, y=y, font=font, cell=cell, pairing_scopes=pairing_scopes))
        y += line
    return out, y


_SETTING_VALUE = re.compile(
    r"\b\d+(?:\.\d+)?(?:\s*[–/-]\s*\d+(?:\.\d+)?)*"
    r"(?:\s*(?:°\s*[CF]|seconds?|secs?|minutes?|mins?|hours?|hrs?"
    r"|cycles?|µl|μl|ml|rpm|rcf)|\s+[hs])(?!\w)", re.I)
_SETTING_ENVIRONMENT = re.compile(r"\b(?:on ice|room temperature|overnight|in the dark)\b", re.I)
_SETTING_WORD = re.compile(r"\b(?:at|for|and|then)\b", re.I)
_SETTING_SUFFIX = re.compile(
    r"\s+\(([^()]+)\)$|(?:\s+(?:at|for)\s+|[:,]\s+)([^():]+)$", re.I)


def _reaction_display(reaction: Reaction) -> tuple[str, str]:
    """Keep a settings-only suffix available in the note."""
    action, note = reaction.action, reaction.note
    for match in _SETTING_SUFFIX.finditer(action):
        settings = match.group(1) or match.group(2)
        if not (_SETTING_VALUE.search(settings) or _SETTING_ENVIRONMENT.search(settings)):
            continue
        remainder = _SETTING_WORD.sub("", _SETTING_ENVIRONMENT.sub("", _SETTING_VALUE.sub("", settings)))
        if re.search(r"[^\s,;/.–-]", remainder):
            continue
        label = action[:match.start()].rstrip()
        if label:
            return label, ". ".join(part for part in (settings, note) if part)
    return action, note


def workflow_panel(workflow: Workflow, cls: str = "long",
                   caption: str = "Reaction workflow", *, reference: bool = False) -> str:
    """Render molecular states once, connected by real vector reaction arrows.

    The SVG is derived only from ``Workflow``. Protocol pages do not draw arrows or copy
    input states themselves, and the workflow constructor guarantees every arrow starts
    at the immediately preceding molecular state. Reference workflows are
    visible but do not supply sequence evidence for publication.
    """
    font = 11.8 if cls == "long" else 13.4
    cell = font * 0.602
    line = font * 1.42
    pad_x, pad_y = 14.0, 12.0
    arrow_h, label_h = 54.0, 22.0
    states = workflow.states
    for before, reaction in zip(states, workflow.reactions):
        if reaction.before is not before:
            raise ValueError(f"{reaction.action}: reaction input must be the preceding state")
    row_columns = max((len(row.plain()) for state in states for row in state.rows), default=1)
    reaction_displays = [_reaction_display(reaction) for reaction in workflow.reactions]
    action_columns = max((len(label) for label, _ in reaction_displays), default=1) + 13
    width = max(420.0, pad_x * 2 + max(row_columns, action_columns) * cell)
    x_arrow = pad_x + 13.0
    y = pad_y
    elements = []

    if workflow.initial.name:
        elements.append(f'<text class="chem-state-label" x="{pad_x:g}" y="{y + font:.2f}">'
                        f'{html.escape(workflow.initial.name)}</text>')
        y += line
    block, y = _svg_rows(workflow.initial.rows, x=pad_x, y=y, font=font, line=line)
    elements.extend(block)

    for reaction, (action, note) in zip(workflow.reactions, reaction_displays):
        y += 7.0
        top, bottom = y, y + arrow_h
        elements.append(f'<line class="chem-reaction-arrow" x1="{x_arrow:g}" y1="{top:.2f}" '
                        f'x2="{x_arrow:g}" y2="{bottom - 8:.2f}"/>')
        elements.append(f'<path class="chem-reaction-arrowhead" d="M {x_arrow - 5:g} '
                        f'{bottom - 10:.2f} L {x_arrow:g} {bottom:.2f} L {x_arrow + 5:g} '
                        f'{bottom - 10:.2f} Z"/>')
        label_width = max(70.0, len(action) * cell + 16.0)
        label_y = top + (arrow_h - label_h) / 2
        if note:
            elements.append('<g class="chem-reaction-condition" tabindex="0" role="group" '
                            f'aria-label="{html.escape(action, quote=True)}">'
                            f'<desc>{html.escape(note)}</desc>')
        elements.append(f'<rect class="chem-reaction-box" x="{x_arrow + 14:g}" '
                        f'y="{label_y:.2f}" width="{label_width:.2f}" height="{label_h:g}" '
                        f'rx="6"/>')
        elements.append(f'<text class="chem-reaction-label" x="{x_arrow + 22:g}" '
                        f'y="{label_y + font + 3:.2f}">{html.escape(action)}</text>')
        if note:
            elements.append('</g>')
        y = bottom + 5.0
        block, y = _svg_rows(reaction.after.rows, x=pad_x, y=y, font=font, line=line)
        elements.extend(block)

    height = max(42.0, y + pad_y)
    label = html.escape(caption, quote=True)
    reference_attr = ' data-chem-reference="true"' if reference else ""
    lineage_attr = (f' data-chem-lineage="{html.escape(json.dumps(workflow.graph_lineage), quote=True)}"'
                    if workflow.graph_lineage else "")
    start_attr = (f' data-chem-start="{html.escape(workflow.graph_start, quote=True)}"'
                  if workflow.graph_start is not None else "")
    endpoint_attr = (f' data-chem-sequencing-endpoint="{str(workflow.graph_sequencing_endpoint).lower()}"'
                     if workflow.graph_sequencing_endpoint is not None else "")
    svg = (f'<svg{reference_attr}{lineage_attr}{start_attr}{endpoint_attr} '
           f'class="chem-svg chem-workflow {html.escape(cls)}" width="{width:.0f}" '
           f'height="{height:.0f}" viewBox="0 0 {width:.2f} {height:.2f}" role="img" '
           f'aria-label="{label}">\n' + "\n".join(elements) + "\n</svg>")
    return (f'<figure class="chem-panel reaction-panel"><div class="diagram-scroll">'
            f'{svg}</div></figure>')


def panel(rows: Iterable[Row], cls: str = "long", caption: str | None = None,
          renderer: str = "svg") -> str:
    """Render a diagram; SVG is default, ``renderer="legacy"`` keeps the old form."""
    rows = list(rows)
    if renderer == "svg":
        return panel_svg(rows, cls, caption)
    if renderer == "legacy":
        return panel_legacy(rows, cls, caption)
    raise ValueError("panel renderer must be 'svg' or 'legacy'")


def oligo(name: str, segments: Sequence[Segment], five: str = "5'-", three: str = "-3'",
          mods: str = "") -> str:
    """One raw-text line for ordering or copying an oligo sequence."""
    body = "".join(_wrap(s.top, s.tag, s.inferred) for s in segments)
    lead = f"{five} {mods} " if mods else f"{five} "
    return (f"<p>{html.escape(name)}: {html.escape(lead, quote=False)}"
            f"{body} {html.escape(three, quote=False)}</p>")


def inline_sequence(seq: str, name: str = "", five: str = "5'-", three: str = "-3'",
                    unit: str = "nt") -> str:
    """Copyable inline sequence with model-derived metadata in a native tooltip.

    This is for tables and prose, where a strand-shaped SVG would add visual weight and
    make ordering sequences less convenient to copy. Direction is explicit in the text;
    length and, for an unambiguous DNA annealing sequence, Tm stay available on hover.
    """
    parts = [name] if name else []
    parts.append(f"{len(seq)} {unit}")
    if len(seq) >= 8 and set(seq.upper()) <= set("ACGT"):
        parts.append(f"Tm {tm(seq):.1f} °C")
    title = html.escape(" · ".join(parts), quote=True)
    shown = html.escape(f"{five}{seq}{three}", quote=False)
    return f'<code class="chem-inline-sequence chem-has-tip" title="{title}">{shown}</code>'


# ------------------------------------------------------------------- loops
def bridge(left: int, right: int, inner: Sequence[Sequence[tuple]] = (),
           label: str = "", riser: int = 1) -> list[Row]:
    """Draw a loop joining two columns, with content carried inside it.

    Used where a molecule leaves the duplex, travels, and comes back -- a padlock
    probe's backbone arching from one annealed arm to the other, a hairpin, a lariat.
    `left` and `right` are the columns the two risers come down on, so the caller can
    anchor them to real sequence positions rather than eyeballing the width.

    Returns rows top-down: the arc, then one row per `inner` line, then `riser` plain
    rows. Each `inner` line is a sequence of (text, tag, inferred) chunks.
    """
    width = right - left + 1
    if width < 4:
        raise ValueError(f"bridge needs at least 4 columns, got {width}")
    body = width - 2
    if label:
        lab = f" {label} "
        if len(lab) > body:
            lab = lab[:body]
        pad = body - len(lab)
        bar = "-" * (pad // 2) + lab + "-" * (pad - pad // 2)
    else:
        bar = "-" * body
    rows = [Row(chunks=[(" " * left + "." + bar + ".", None, False)])]
    for line in inner:
        used = sum(len(c[0]) for c in line)
        if used > body:
            raise ValueError(f"bridge content {used} wide does not fit in {body}")
        lead = (body - used) // 2
        rows.append(Row(chunks=[(" " * left + "|" + " " * lead, None, False), *line,
                                (" " * (body - used - lead) + "|", None, False)]))
    for _ in range(riser):
        rows.append(Row(chunks=[(" " * left + "|" + " " * body + "|", None, False)]))
    return rows


def circle_rows(con: Construct, closure_label: str = "covalently closed") -> list[Row]:
    """Draw one circular strand opened at its last-to-first bond.

    The sequence stays linear and readable, while the return path makes the topology
    explicit.  Because the displayed break is always the boundary between the final and
    first segments, callers cannot accidentally mark some unrelated internal bond as the
    circularisation junction.
    """
    if not len(con):
        raise ValueError("a circle needs at least one base")
    molecule = strand_row(con, prefix="      ", suffix="   ")
    visual=molecule.visual
    assert isinstance(visual,StrandVisual)
    molecule.visual=(visual,CircleClosureVisual(visual.start,visual.end,closure_label))
    # Reserve the return path's vertical extent without treating ASCII marks as
    # geometry. Plain/copy rendering gets an explicit topology caption instead.
    return [molecule,Row(),Row(chunks=[(closure_label,None,False)],
                              visual=CommentVisual(visual.start,closure_label))]


# ------------------------------------------------------------------- pairing
# One rule for "may these two characters be drawn in the same column of a duplex", used both
# by Scene (refuses to build a wrong drawing) and by tools/lint_pairing.py (finds wrong
# drawings in already-generated pages).

_IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "U": "T", "N": "ACGT", "W": "AT",
          "S": "CG", "R": "AG", "Y": "CT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT",
          "H": "ACT", "V": "ACG"}
_WC = {"A": "T", "T": "A", "C": "G", "G": "C"}


def iupac_complement(seq: str) -> str:
    """Complement nucleotide classes, preserving order and case.

    This accepts IUPAC nucleotide symbols only. Schematic placeholders belong in
    placeholder segments and must not be interpreted as nucleotide classes.
    U is treated as T, matching the pairing alphabet. No fold or enzyme behavior
    follows from complementing a declared class.
    """
    symbols = {frozenset(bases): symbol for symbol, bases in _IUPAC.items()
               if symbol != "U"}
    out = []
    for letter in seq:
        bases = _IUPAC.get(letter.upper())
        if bases is None:
            raise ValueError(f"not an IUPAC nucleotide symbol: {letter!r}")
        paired = symbols[frozenset(complement(base) for base in bases)]
        out.append(paired.lower() if letter.islower() else paired)
    return "".join(out)


def bases_pair(a: str, b: str) -> bool:
    """True if `a` may sit opposite `b` in a drawn duplex.

    Real bases (and IUPAC codes) must be Watson-Crick compatible. Placeholders follow the
    repo convention: the complement of placeholder `X` is drawn `x`, so the same letter in
    opposite case pairs. `.` pairs with `.` (the `XXX...XXX` ellipsis).
    """
    if a == "." or b == ".":
        return a == b
    if a in "Xx" and b in "XxNn":
        return True                       # unknown DNA; some pages draw it X on both strands
    if b in "Xx" and a in "Nn":
        return True
    if a.isalpha() and b.isalpha() and a != b and a.upper() == b.upper():
        return True
    sa, sb = _IUPAC.get(a.upper()), _IUPAC.get(b.upper())
    if sa is None or sb is None:
        return False
    return any(_WC[x] in sb for x in sa)


# --------------------------------------------------------------------- scenes
# Hand-written indents are how drawings go wrong: an oligo-dT two columns into the cDNA, a
# GGG nowhere near its CCC. A Scene takes every strand 5'->3' as written on the order sheet,
# places it by saying WHICH SEGMENT PAIRS WITH WHICH, computes all columns itself, and
# raises if any drawn column does not base-pair. There is no indent argument anywhere.

@dataclass
class _Strand:
    name: str
    segs: list[Segment]          # 5'->3', as ordered
    col: int                     # column of the leftmost DRAWN base
    rev: bool                    # True: drawn 3'->5' left to right
    label: str
    unpaired: tuple[str, ...] = ()
    partner: str | None = None
    mod5: str = ""               # e.g. "p" -> drawn 5'-p / p-5'
    mod3: str = ""
    repeat_template: bool = False
    repeat_reads: list[tuple[str, tuple[int, int, int, int, tuple[int, ...]]]] = field(default_factory=list)
    repeat_dinucleotide_reads: list[tuple[int, int, tuple[str, ...]]] = field(default_factory=list)
    sequencing_template: bool = False

    def ends(self) -> tuple[str, str]:
        """(left label, right label) as drawn."""
        if self.repeat_template:
            return "… ", " …"
        f5 = "5'-" + self.mod5 + " " if not self.rev else " " + self.mod5 + "-5'"
        f3 = " -3'" + (" " + self.mod3 if self.mod3 else "") if not self.rev else \
            (self.mod3 + " " if self.mod3 else "") + "3'- "
        return (f5, f3) if not self.rev else (f3, f5)

    def terminus_chunks(self) -> tuple[tuple[int, str], ...]:
        """Row chunk indices (1-based after the end label) of declared open termini.

        Only the 5′-terminal segment may be the native 5′ end, only the 3′-terminal one
        the undisclosed adapter, and the adapter needs the native 5′ end as well.
        """
        segs = [s for s in self.segs if s.top]
        marked = [(i, s.terminus) for i, s in enumerate(segs) if s.terminus]
        if not marked:
            return ()
        kinds = dict((k, i) for i, k in marked)
        if len(marked) != len(kinds):
            raise ValueError(f"strand {self.name!r}: a terminus kind is declared twice")
        if kinds.get("native-5prime", 0) != 0:
            raise ValueError(f"strand {self.name!r}: the native 5′ end must be its first segment")
        if "undisclosed-adapter" in kinds:
            if "native-5prime" not in kinds:
                raise ValueError(f"strand {self.name!r}: an undisclosed 3′ adapter is accepted "
                                 "only on a strand with a declared native 5′ end")
            if kinds["undisclosed-adapter"] != len(segs) - 1:
                raise ValueError(f"strand {self.name!r}: the undisclosed adapter must be its 3′ segment")
        n = len(segs)
        return tuple(sorted(((n - i if self.rev else i + 1), k) for i, k in marked))

    def drawn(self) -> list[Segment]:
        if not self.rev:
            return self.segs
        return [Segment(s.name, s.top if s.is_role_token() else s.top[::-1],
                        s.tag, s.placeholder, s.inferred,
                        None if s.bottom is None else
                        (s.bottom if s.is_role_token() else s.bottom[::-1]), s.note,
                        s.feature)
                for s in reversed(self.segs)]

    def text(self) -> str:
        return "".join(s.top for s in self.drawn())

    def span(self, seg: str) -> tuple[int, int]:
        pos = self.col
        for s in self.drawn():
            if s.name == seg:
                return pos, pos + len(s)
            pos += len(s)
        raise KeyError(f"strand {self.name!r} has no segment {seg!r}")

    def end(self) -> int:
        return self.col + len(self.text())

    def cells(self) -> dict[int, tuple[str, str]]:
        """column -> (char, segment name)"""
        out, pos = {}, self.col
        for s in self.drawn():
            for ch in s.top:
                out[pos] = (ch, s.name)
                pos += 1
        return out


def complement_segments(segs: Sequence[Segment], suffix: str = "'") -> list[Segment]:
    """The strand that pairs with `segs` (given 5'->3'), itself returned 5'->3'.

    Real bases are reverse-complemented; placeholders become the reversed lowercase stand-in
    (X -> x), the same convention the duplex ladders use. A segment with an explicit
    `bottom` (e.g. a T:A junction placeholder) contributes exactly that bottom text.
    """
    out = []
    for s in reversed(segs):
        top = s.bottom_text() if s.is_role_token() else s.bottom_text()[::-1]
        out.append(Segment(s.name + suffix if s.name else "", top, s.tag,
                           s.placeholder, s.inferred, feature=s.feature,
                           length_bp=s.length_bp))
    return out


class Scene:
    """Strands placed by pairing, never by indent. Render with `rows()`.

        sc = Scene()
        sc.strand("mRNA", mrna_segs)                                # first strand: column 0
        sc.anneal("oligo-dT", dt_segs, to="mRNA", pair=("dT", "polyA"), shift=6)
        sc.mark("mRNA", "polyA", "anywhere in the tract")

    `anneal` draws the new strand antiparallel to its partner, with segment `pair[0]`'s
    drawn left edge `shift` columns right of `pair[1]`'s, then checks EVERY overlapping
    column with `bases_pair`. Segments listed in `unpaired` (e.g. a mismatched 5' tail)
    are exempt. A drawing that would put a T over an X cannot be produced.
    """

    def __init__(self) -> None:
        self.strands: dict[str, _Strand] = {}
        self.order: list[tuple[str, str]] = []      # ("strand"|"mark"|"arrow"|"blank", key)
        self.extras: dict[str, tuple] = {}
        self._same_line: list[tuple[str, str, bool]] = []
        self._footers: set[str] = set()
        self._components: dict[str, list[ComponentVisual]] = {}
        self._ligation_ends: list[LigationEndRecord] = []

    @classmethod
    def duplex(cls, top: Sequence[Segment], on: str | None = None, label: str = "",
               bottom: Sequence[Segment] | None = None, **kw) -> "Scene":
        """Strand "top" plus its pairing strand "bottom" (default: the full complement),
        paired on segment `on` (default: the first). kw (mod5=, unpaired=...) go to anneal."""
        on = top[0].name if on is None else on
        bottom = complement_segments(top) if bottom is None else bottom
        sc = cls()
        sc.strand("top", top, label=label)
        sc.anneal("bottom", bottom, to="top", pair=(on + "'", on), label=label, **kw)
        return sc

    # -- placement
    def strand(self, name: str, segs: Sequence[Segment], label: str | None = None,
               rev: bool = False, at: int = 0, mod5: str = "", mod3: str = "", *,
               repeat_template: bool = False, sequencing_template: bool = False) -> str:
        """Start a free strand or the root of a separate molecular group."""
        self._add(_Strand(name, list(segs), at, rev, name if label is None else label,
                          mod5=mod5, mod3=mod3, repeat_template=repeat_template,
                          sequencing_template=sequencing_template))
        return name

    def anneal(self, name: str, segs: Sequence[Segment], to: str, pair: tuple[str, str],
               shift: int = 0, label: str | None = None, above: bool = False,
               unpaired: Sequence[str] = (), mod5: str = "", mod3: str = "") -> str:
        p = self.strands[to]
        st = _Strand(name, list(segs), 0, not p.rev, name if label is None else label,
                     tuple(unpaired), to, mod5, mod3)
        mine, theirs = pair
        st.col = p.span(theirs)[0] + shift - (st.span(mine)[0] - st.col)
        self._verify(st, p)
        self._add(st, before=to if above else None, after=None if above else to)
        return name

    def _verify(self, a: _Strand, b: _Strand) -> None:
        ca, cb = a.cells(), b.cells()
        both = sorted(set(ca) & set(cb))
        if not both:
            raise ValueError(f"{a.name!r} is drawn against {b.name!r} but no column overlaps")
        bad = [c for c in both
               if ca[c][1] not in a.unpaired and cb[c][1] not in b.unpaired
               and not bases_pair(ca[c][0], cb[c][0])]
        if bad:
            c = bad[0]
            raise ValueError(
                f"{a.name!r} vs {b.name!r}: {len(bad)} drawn column(s) do not pair, first at "
                f"{a.name}:{ca[c][1]} {ca[c][0]!r} over {b.name}:{cb[c][1]} {cb[c][0]!r}\n"
                f"  {b.text()!r} @ {b.col}\n  {a.text()!r} @ {a.col}")

    def _add(self, st: _Strand, before: str | None = None, after: str | None = None) -> None:
        if st.name in self.strands:
            raise ValueError(f"duplicate strand {st.name!r}")
        self.strands[st.name] = st
        item = ("strand", st.name)
        keys = [k for _, k in self.order]
        if before is not None:
            self.order.insert(keys.index(before), item)
        elif after is not None:
            i = keys.index(after) + 1
            while i < len(self.order) and self.order[i][0] in ("mark", "arrow"):
                i += 1                                  # keep a strand's marks attached to it
            self.order.insert(i, item)
        else:
            self.order.append(item)

    # -- decorations, all positioned from segments
    def mark(self, strand: str, seg: str, text: str, ch: str = "^",
             through: str | None = None) -> None:
        """Underline segment `seg` (or `seg`..`through`, in drawn order) and label it."""
        st = self.strands[strand]
        a = st.span(seg)
        b = st.span(through) if through else a
        s, e = min(a[0], b[0]), max(a[1], b[1])
        self._decor("mark", strand,
                    (s, ch * (e - s) + (" " + text if text else ""),
                     SpanVisual(s, e, text)))

    def mark_repeat_read(self, strand: str, primer: str, bases: int, label: str, *,
                         primer_end: str = "3-prime", uncalled: tuple[int, ...] = ()) -> None:
        """Mark a primer-relative repeat read and any skipped internal positions."""
        template, bound = self.strands[strand], self.strands[primer]
        if (not template.repeat_template or bound.partner != strand
                or bound.unpaired or not re.fullmatch(r"[ACGTUacgtu]+", bound.text())
                or any(part.placeholder for part in bound.segs)):
            raise ValueError("repeat read requires a known primer paired to the repeated strand")
        if type(bases) is not int or bases <= 0 or primer_end not in ("3-prime", "5-prime"):
            raise ValueError("repeat read requires a positive length and a primer end")
        if (any(type(position) is not int or not 1 < position < bases for position in uncalled)
                or tuple(sorted(set(uncalled))) != uncalled):
            raise ValueError("uncalled repeat positions must be unique, ordered and internal to the read")
        to_left = bound.rev == (primer_end == "3-prime")
        start, stop = ((bound.col - bases, bound.col)
                       if to_left else (bound.end(), bound.end() + bases))
        if not template.col < min(start, bound.col) < max(stop, bound.end()) < template.end():
            raise ValueError("repeat read and primer must be internal to the drawn copies")
        cells = template.cells()
        unresolved = set(template.unpaired) | {part.name for part in template.segs if part.placeholder}
        if not all(base in "ACGTUacgtu" and name not in unresolved
                   for base, name in (cells[pos] for pos in range(bound.col, bound.end()))):
            raise ValueError("repeat read requires a concrete template contact")
        for part in template.segs:
            left, right = template.span(part.name)
            if left < stop and start < right and part.is_role_token():
                raise ValueError("repeat read span contains a region without basewise positions")
        template.repeat_reads.append((primer, (bound.col - template.col, bound.end() - template.col,
                                               start - template.col, stop - template.col,
                                               uncalled)))
        gaps = (*uncalled, bases + 1)
        for left, gap in zip((0, *uncalled), gaps, strict=True):
            right = gap - 1
            if left == right:
                continue
            first, last = (stop - right, stop - left) if to_left else (start + left, start + right)
            text = label if left == 0 else ""
            self._decor("mark", strand, (first, "^" * (last - first) + " " + text,
                                        SpanVisual(first, last, text)))

    def mark_repeat_dinucleotide_read(self, strand: str, first: str, last: str,
                                      pairs: tuple[str, ...], label: str) -> None:
        """Mark consecutive optical dinucleotide calls in template 5′→3′ order."""
        template = self.strands[strand]
        first_start, first_stop = template.span(first)
        last_start, last_stop = template.span(last)
        start, stop = min(first_start, last_start), max(first_stop, last_stop)
        if not template.repeat_template or not template.col < start < stop < template.end():
            raise ValueError("dinucleotide read must be internal to a repeated strand")
        window = []
        cells = template.cells()
        unresolved = set(template.unpaired) | {part.name for part in template.segs
                                              if part.placeholder or part.is_role_token()}
        for position in range(start, stop):
            base, part = cells[position]
            if base.upper() not in "ACGT" or part in unresolved:
                raise ValueError("dinucleotide read must have concrete template bases")
            window.append(base.upper())
        sequence = "".join(reversed(window) if template.rev else window)
        expected = tuple(sequence[index:index + 2] for index in range(len(sequence) - 1))
        if len(pairs) < 2 or pairs != expected:
            raise ValueError("dinucleotide calls must span the complete window in template order")
        template.repeat_dinucleotide_reads.append((start - template.col, stop - template.col, pairs))
        self.mark(strand, first, label, through=last)

    def overhang(self, strand: str, first: str, *, through: str | None = None,
                 polarity: str, owner: str = "adapter", text: str = "") -> LigationEndRecord:
        """Declare and mark a terminal single-stranded span used for ligation.

        ``polarity`` describes the molecular end, independent of drawing direction.
        Requiring the named span to touch that end prevents an internal region from being
        labelled as an overhang merely because a caption says so.
        """
        return self.ligation_end(strand, first, through=through, kind="cohesive",
                          polarity=polarity, owner=owner, text=text)

    def ligation_end(self, strand: str, first: str, *, through: str | None = None,
                     kind: str, polarity: str | None = None,
                     owner: str = "adapter", text: str = "") -> LigationEndRecord:
        """Declare and mark a terminal end in a ligation-ready reagent drawing."""
        if kind not in ("cohesive", "blunt", "splinted", "single-strand"):
            raise ValueError("unknown adapter-ligation end kind")
        if polarity not in (None, "5-prime", "3-prime"):
            raise ValueError("ligation-end polarity must be 5-prime, 3-prime or None")
        if kind in ("cohesive", "splinted", "single-strand") and polarity is None:
            raise ValueError(f"{kind} ligation end needs a polarity")
        if owner not in ("adapter", "substrate"):
            raise ValueError("ligation-end owner must be adapter or substrate")
        st = self.strands[strand]
        names = [s.name for s in st.segs]
        last = through or first
        try:
            i, j = names.index(first), names.index(last)
        except ValueError as exc:
            raise ValueError("overhang names a segment absent from its strand") from exc
        lo, hi = sorted((i, j))
        if polarity is not None:
            expected = 0 if polarity == "5-prime" else len(names) - 1
            if (lo if polarity == "5-prime" else hi) != expected:
                raise ValueError(f"{polarity} ligation end must touch that molecular strand end")
        elif lo != 0 and hi != len(names) - 1:
            raise ValueError("blunt ligation end must touch a molecular strand end")
        end_record = LigationEndRecord(strand, first, last, kind, polarity, owner)
        self._ligation_ends.append(end_record)
        end = polarity.replace("-prime", "′") if polarity else ""
        label = text or " ".join(x for x in (owner, end, kind, "end") if x)
        self.mark(strand, first, label, through=last)
        return end_record

    @property
    def ligation_ends(self) -> tuple[LigationEndRecord, ...]:
        return tuple(self._ligation_ends)

    @property
    def overhangs(self) -> tuple[LigationEndRecord, ...]:
        return tuple(e for e in self._ligation_ends if e.kind == "cohesive")

    def junction(self, strand: str, left: str, right: str, text: str = "ligation",
                 ch: str = "*") -> None:
        """Mark the exact boundary between two adjacent segments on a drawn strand."""
        st = self.strands[strand]
        drawn = [s.name for s in st.drawn()]
        try:
            i, j = drawn.index(left), drawn.index(right)
        except ValueError as exc:
            raise ValueError(
                f"ligation junction needs {left!r} and {right!r} on strand {strand!r}"
            ) from exc
        if abs(i - j) != 1:
            raise ValueError(
                f"ligation junction segments are not adjacent on {strand!r}: "
                f"{left!r}, {right!r}"
            )
        a, b = sorted((st.span(left), st.span(right)))
        if a[1] != b[0]:
            raise ValueError(f"ligation junction has a gap on strand {strand!r}")
        marker = ch * 2 + (" " + text if text else "")
        self._decor("mark", strand, (a[1] - 1, marker, None))

    def component(self, strand: str, first: str, last: str, group: str) -> None:
        """Shade a contiguous physical component on a ligation-product strand.

        Coordinates come from named segments and ``group`` is molecular identity.  Two
        copies of the same adapter therefore share a colour even when they occur on
        opposite sides of an insert.
        """
        st = self.strands[strand]
        a, b = st.span(first), st.span(last)
        start, end = min(a[0], b[0]), max(a[1], b[1])
        self._components.setdefault(strand, []).append(ComponentVisual(start, end, group))

    def note(self, strand: str, text: str) -> None:
        """A free line under the strand, starting at its first drawn base."""
        start = self.strands[strand].col
        self._decor("mark", strand, (start, text, CommentVisual(start, text)))

    def footer(self, text: str, strand: str, seg: str | None = None) -> None:
        """A line at the very bottom of the scene, starting at segment `seg` of `strand`
        (or the strand's first base). Unlike mark/note it never splits a duplex."""
        st = self.strands[strand]
        col = st.span(seg)[0] if seg else st.col
        key = f"mark{len(self.extras)}"
        self.extras[key] = (col, text, None)
        self.order.append(("mark", key))
        self._footers.add(key)

    def labels(self, strand: str, gap: int = 2) -> None:
        """Segment names as footer lines, each starting on its segment in `strand`, packed
        onto as few lines as possible (the Scene analogue of annotation_rows)."""
        st = self.strands[strand]
        lines: list[str] = []
        for s in st.drawn():
            if not s.name or not s.top:
                continue
            c = st.span(s.name)[0] - st.col
            for i, ln in enumerate(lines):
                if c >= len(ln) + gap:
                    lines[i] = ln.ljust(c) + s.name
                    break
            else:
                lines.append(" " * c + s.name)
        for ln in lines:
            self.footer(ln, strand)

    def stack(self, *names: str) -> None:
        """Reorder strands top-down as `names` (every strand exactly once); each strand keeps
        its own marks and arrows under it. Use when call order cannot express the layout,
        e.g. one primer above the top strand and another below the bottom strand."""
        groups: dict[str, list] = {}
        head: list = []
        cur = None
        feet = [it for it in self.order if it[1] in self._footers]
        for item in self.order:
            if item[1] in self._footers:
                continue
            if item[0] == "strand":
                cur = item[1]
                groups[cur] = []
            (groups[cur] if cur else head).append(item)
        if sorted(names) != sorted(groups):
            raise ValueError(f"stack() needs every strand exactly once: {sorted(groups)}")
        self.order = head + [it for n in names for it in groups[n]] + feet

    def same_line(self, host: str, guest: str, *, inner_ends: bool = True) -> None:
        """Draw two collinear but unjoined strands on one line (e.g. a Tn5 non-transferred
        strand 9 nt beyond a fragment's 3' end). Refuses at render if they would collide.
        For short gaps the inner end labels can be moved to the terminal sequence tooltips.
        """
        self._same_line.append((host, guest, inner_ends))

    def blank(self, before: str) -> None:
        """An empty line directly above strand `before`."""
        keys = [k for _, k in self.order]
        self.order.insert(keys.index(before), ("blank", f"blank{len(self.order)}"))

    def origin(self) -> tuple[int, int]:
        """(screen column of scene column 0, gutter width), as rows() lays it out -- for
        helpers that add rows aligned to the scene (e.g. a padlock bridge)."""
        lefts = [st.col - len(st.ends()[0]) for st in self.strands.values()]
        lefts += [value[0] for value in self.extras.values()]
        gutter = max(len(st.label) for st in self.strands.values()) + 1
        if not any(st.label for st in self.strands.values()):
            gutter = 0
        return gutter - min(lefts), gutter

    def arrow(self, strand: str, text: str, length: int = 8) -> None:
        """Extension arrow off the strand's 3' end, pointing the way synthesis goes."""
        st = self.strands[strand]
        if st.rev:
            body = f"{text} <" + "-" * length
            self._decor("arrow", strand,
                        (st.col - len(body), body,
                         ArrowVisual(st.col - length, st.col, "left", text)))
        else:
            self._decor("arrow", strand,
                        (st.end(), "-" * length + "> " + text,
                         ArrowVisual(st.end(), st.end() + length, "right", text)))

    def _decor(self, kind: str, strand: str, payload: tuple) -> None:
        key = f"{kind}{len(self.extras)}"
        self.extras[key] = payload
        # under the strand, but never between it and a strand annealed directly below it
        keys = [k for _, k in self.order]
        i = keys.index(strand) + 1
        while i < len(self.order):
            k, n = self.order[i]
            if k in ("mark", "arrow") or (k == "strand" and self.strands[n].partner == strand):
                i += 1
            else:
                break
        self.order.insert(i, (kind, key))

    # -- rendering
    def rows(self, omit: Sequence[str] = ()) -> list[Row]:
        """Rendered rows. Strands named in `omit` are left out (their marks stay) -- for
        helpers that redraw those strands themselves, e.g. two padlock arms on one row."""
        shift, gutter = self.origin()
        out: list[Row] = []
        keys: list[str | None] = []

        def root(name: str) -> str:
            while self.strands[name].partner is not None:
                name = self.strands[name].partner
            return name

        pairing_scope = object()
        groups = {name: root(name) for name in self.strands}
        suppress_left, suppress_right = set(), set()
        for host, guest, inner_ends in self._same_line:
            replaced = groups[guest]
            groups = {name: groups[host] if group == replaced else group
                      for name, group in groups.items()}
            if not inner_ends:
                left, right = sorted((host, guest), key=lambda name: self.strands[name].col)
                suppress_left.add(right)
                suppress_right.add(left)

        previous_group = None
        separated = False
        for kind, key in self.order:
            if kind == "strand":
                st = self.strands[key]
                if key not in omit:
                    group = groups[key]
                    if previous_group is not None and group != previous_group and not separated:
                        out.append(Row())
                        keys.append(None)
                    previous_group, separated = group, False
                l_end, r_end = st.ends()
                if key in suppress_left:
                    l_end = " " * len(l_end)
                if key in suppress_right:
                    r_end = ""
                label = "" if key in suppress_left else st.label
                lead = label.ljust(gutter) + " " * (shift - gutter + st.col - len(l_end))
                drawn = [s for s in st.drawn() if s.top]
                terminus_chunks = st.terminus_chunks()
                titles = [s.hover_text() for s in drawn]
                if key in suppress_left and titles:
                    titles[0] = f"{titles[0]} · {st.ends()[0].strip()}"
                if key in suppress_right and titles:
                    titles[-1] = f"{titles[-1]} · {st.ends()[1].strip()}"
                seq_start = len(lead) + len(l_end)
                seq_len = sum(len(s.top) for s in drawn)
                strand_visual = StrandVisual(seq_start, seq_start + seq_len,
                                              "left" if st.rev else "right", key,
                                              st.partner or "", pairing_scope)
                component_visuals = tuple(
                    ComponentVisual(shift + v.start, shift + v.end, v.group)
                    for v in self._components.get(key, ())
                )
                out.append(Row(chunks=[(lead + l_end, None, False)]
                               + [(s.top, (s.tag or "") + ("+unp" if s.name in st.unpaired
                                                            else ""), s.inferred)
                                  for s in drawn]
                               + [(r_end, None, False)],
                               visual=(strand_visual, *component_visuals),
                               chunk_titles=[None]
                               + titles + [None],
                               placeholder_chunks=frozenset(i for i, s in enumerate(drawn, 1)
                                                            if s.placeholder),
                               repeat_template=st.repeat_template,
                               repeat_reads=tuple(bounds for primer, bounds in st.repeat_reads
                                                  if primer not in omit),
                               repeat_dinucleotide_reads=tuple(st.repeat_dinucleotide_reads),
                               repeat_chunks=range(1, len(drawn) + 1) if st.repeat_template else range(0),
                               sequencing_template=st.sequencing_template,
                               terminus_chunks=terminus_chunks))
                keys.append(key)
            elif kind == "blank":
                out.append(Row())
                keys.append(None)
                separated = True
            else:
                c, text, visual = self.extras[key]
                if isinstance(visual, SpanVisual):
                    visual = SpanVisual(shift + visual.start, shift + visual.end, visual.label)
                elif isinstance(visual, ArrowVisual):
                    visual = ArrowVisual(shift + visual.start, shift + visual.end,
                                         visual.direction, visual.label, visual.label_after)
                elif isinstance(visual, CommentVisual):
                    visual = CommentVisual(shift + visual.start, visual.text)
                out.append(Row(chunks=[(" " * (shift + c) + text, None, False)],
                               visual=visual))
                keys.append(None)
        for host, guest, _ in self._same_line:
            hi, gi = keys.index(host), keys.index(guest)
            if self.strands[host].col > self.strands[guest].col:
                hi, gi = gi, hi
            left = out[hi].plain().rstrip()
            lead = out[gi].chunks[0][0]
            if lead[:len(left) + 1].strip():
                raise ValueError(f"{host!r} and {guest!r} overlap on one line")
            h = list(out[hi].chunks)
            h[-1] = (h[-1][0].rstrip(), h[-1][1], h[-1][2])
            host_titles = out[hi].chunk_titles or [None] * len(out[hi].chunks)
            guest_titles = out[gi].chunk_titles or [None] * len(out[gi].chunks)
            host_visuals = (out[hi].visual if isinstance(out[hi].visual, tuple)
                            else (out[hi].visual,) if out[hi].visual else ())
            guest_visuals = (out[gi].visual if isinstance(out[gi].visual, tuple)
                             else (out[gi].visual,) if out[gi].visual else ())
            out[hi] = Row(
                chunks=h + [(lead[len(left):], None, False)] + list(out[gi].chunks[1:]),
                visual=host_visuals + guest_visuals,
                chunk_titles=host_titles + [None] + guest_titles[1:],
                placeholder_chunks=out[hi].placeholder_chunks | frozenset(
                    len(h) + i for i in out[gi].placeholder_chunks),
                terminus_chunks=out[hi].terminus_chunks + tuple(
                    (len(h) + i, k) for i, k in out[gi].terminus_chunks),
            )
            out[gi] = None
        drop = {i for i, k in enumerate(keys) if k is not None and k in omit}
        return [r for i, r in enumerate(out) if r is not None and i not in drop]
