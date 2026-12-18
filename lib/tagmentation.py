"""Shared molecular geometry for Tn5 adapter loading and transfer."""
from __future__ import annotations

import nextera as nx
from chemdraw import Scene, Segment


def loaded_tn5_adapter(top: list[Segment], *, mosaic_end: str,
                       label: str = "Tn5 top oligo",
                       bottom_name: str = "Tn5MErev",
                       bottom_label: str = "Tn5 mosaic-end bottom",
                       bottom_sequence: str = nx.ME_RC,
                       mod5: str = "p", mod3: str = "") -> Scene:
    """Draw a loaded Tn5 adapter with only its terminal ME duplexed.

    The defining structural invariant is enforced here: the named mosaic end must be the
    3′-terminal segment of the top oligo and must carry the canonical 19-nt ME.  Any
    protocol-specific handle, barcode or connector therefore remains a real single-stranded
    overhang rather than accidentally appearing duplexed.
    """
    if not top:
        raise ValueError("a loaded Tn5 adapter needs a top oligo")
    if top[-1].name != mosaic_end:
        raise ValueError("the Tn5 mosaic end must be the 3′-terminal top segment")
    if top[-1].top != nx.ME:
        raise ValueError("the loaded Tn5 top oligo must end in the canonical 19-nt ME")
    if bottom_sequence != nx.ME_RC:
        raise ValueError("the Tn5 mosaic-end bottom must be the canonical reverse complement")
    sc = Scene()
    sc.strand("Tn5 top", top, label=label)
    sc.anneal("Tn5 bottom", [Segment(bottom_name, bottom_sequence, "me")],
              to="Tn5 top", pair=(bottom_name, mosaic_end), label=bottom_label,
              mod5=mod5, mod3=mod3)
    sc.labels("Tn5 top")
    return sc


def _check_geometry(scene, top, bottom, left_short, right_short, gap_nt):
    a, b, left, right = (scene.strands[name] for name in (top, bottom, left_short, right_short))
    if (a.rev or not b.rev or left.rev != b.rev or right.rev != a.rev
            or b.partner != top or left.partner != top or right.partner != bottom):
        raise ValueError("Tagmentation requires one antiparallel insert and its two short adapter strands")
    if not a.col < b.col < a.end() < b.end():
        raise ValueError("Tagmentation requires a shared insert and a recessed 3′ end on each side")
    if (b.col - left.end(), right.col - a.end()) != (gap_nt, gap_nt) or gap_nt <= 0:
        raise ValueError(f"Tagmentation must leave two {gap_nt}-nt gaps at the recessed 3′ ends")
    if not (a.col <= left.col < left.end() <= a.end()
            and b.col <= right.col < right.end() <= b.end()):
        raise ValueError("The short adapter strands must pair entirely to the transferred strands")
    for one, other in ((a, b), (a, left), (b, right)):
        if one.unpaired or other.unpaired:
            raise ValueError("A fully drawn tagmented duplex cannot exempt bases from pairing")
        scene._verify(one, other)


def compact_gapped_duplex(scene, *, top, bottom, left_short, right_short, gap_nt):
    """Draw the checked insert and its separate short strands together."""
    _check_geometry(scene, top, bottom, left_short, right_short, gap_nt)
    scene.stack(top, left_short, bottom, right_short)
    scene.same_line(top, right_short, inner_ends=False)
    scene.same_line(bottom, left_short, inner_ends=False)
    scene.footer(f"{gap_nt}-nt gap at each recessed 3′ end", top)
    return scene


def check_canonical_gapped_duplexes(state, *, partial_view_reason=""):
    """Check depicted canonical Tn5 products and require scope for a one-strand view."""
    if not isinstance(state, Scene):
        return
    if len(state.strands) == 1 and not partial_view_reason.strip():
        strand, = state.strands.values()
        sequence = "".join("N" * len(part) if part.placeholder else part.top.upper()
                           for part in strand.segs)
        if any(sequence.startswith(arm) and len(sequence) > len(arm)
               for arm in (nx.ADAPTOR_S5, nx.ADAPTOR_S7)):
            raise ValueError("A canonical transferred adapter followed by insert DNA needs "
                             "the opposite strand or an explicit partial-view explanation")
    short_by_partner = {
        strand.partner: name for name, strand in state.strands.items()
        if strand.partner and "".join(part.top for part in strand.segs) == nx.ME_RC
    }
    for bottom, strand in state.strands.items():
        top = strand.partner
        if top not in short_by_partner or bottom not in short_by_partner:
            continue
        left, right = short_by_partner[top], short_by_partner[bottom]
        _check_geometry(state, top, bottom, left, right, nx.TAGMENTATION_GAP)
        for extended, short in ((top, left), (bottom, right)):
            parent, adapter = state.strands[extended], state.strands[short]
            contact = parent.text()[adapter.col - parent.col:adapter.end() - parent.col]
            if contact != (nx.ME[::-1] if parent.rev else nx.ME):
                raise ValueError("The short adapter strand must pair to the transferred mosaic end")
        expected = [(top, right), (left, bottom)]
        rows = [row.visual if isinstance(row.visual, tuple) else () for row in state.rows()]
        matching = next(((a, b) for a, b in zip(rows, rows[1:])
                         if [tuple(v.strand for v in row) for row in (a, b)] == expected),
                        None)
        if matching is None:
            raise ValueError("Tagmentation must render the retained duplex on two adjacent rows")
        if any(following.start - first.end != nx.TAGMENTATION_GAP
               for first, following in matching):
            raise ValueError("Tagmentation must preserve both nine-base breaks in the drawing")
