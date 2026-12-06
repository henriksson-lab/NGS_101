"""Checked primer-binding geometry for PCR reaction states.

A PCR product alone hides which ends were selected and where primer extension starts.
This module makes the binding state mandatory data for ``Workflow.pcr``. Exact sites are
located from sequence; region-level sites are reserved for published primer pools whose
target class is stated but whose transcript coordinates are not supplied by the source.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Protocol, Sequence

import seqprimers
from circular import ClosedCircle
from chemdraw import (ArrowVisual, Construct, Row, Scene, Segment, SpanVisual, StrandVisual,
                      is_real_dna, iupac_complement, revcomp, strand_row)


@dataclass(frozen=True)
class PCRPrimer:
    name: str
    sequence: str
    anneal_nt: int = seqprimers.MIN_ANNEAL
    inferred: bool = False

    def __post_init__(self) -> None:
        sequence = self.sequence.upper()
        if not sequence or set(sequence) - set("ACGTRYSWKMBDHVN"):
            raise ValueError(f"PCR primer {self.name!r} must be an IUPAC DNA sequence")
        if not 1 <= self.anneal_nt <= len(sequence):
            raise ValueError("PCR primer annealing length must fit within the primer")


def _landing(template: Construct, primer: PCRPrimer) -> seqprimers.Landing:
    query = seqprimers.SeqPrimer("PCR", primer.name, primer.sequence)
    hit = seqprimers.locate(template, query, min_anneal=primer.anneal_nt)
    if hit is None:
        raise ValueError(f"PCR primer {primer.name!r} has no site on {template.name!r}")
    return hit


def _landing_on(template: Construct, primer: PCRPrimer,
                strand: str) -> seqprimers.Landing:
    """Locate one primer species uniquely on the requested template strand."""
    query = seqprimers.SeqPrimer("PCR", primer.name, primer.sequence)
    hits = [hit for hit in seqprimers.locate_all(
        template, query, min_anneal=primer.anneal_nt) if hit.strand == strand]
    if len(hits) != 1:
        raise ValueError(
            f"PCR primer {primer.name!r} has {len(hits)} {strand}-strand sites "
            f"on {template.name!r}; expected exactly one")
    return hits[0]


def _primer_row(template: Construct, primer: PCRPrimer, hit: seqprimers.Landing,
                *, gutter: int) -> Row:
    tag = "r1" if hit.strand == "bottom" else "r2"
    if hit.strand == "bottom":
        shown = Construct([Segment(primer.name, primer.sequence, tag,
                                   placeholder=not is_real_dna(primer.sequence),
                                   inferred=primer.inferred)], primer.name)
        row = strand_row(shown, "top", indent=gutter + hit.start - hit.free5,
                         prefix="5'- ", suffix=" -3'")
        strand = row.visual
        assert isinstance(strand, StrandVisual)
        row.visual = (strand, ArrowVisual(strand.end + len(row.suffix) + 2,
                                          strand.end + len(row.suffix) + 10,
                                          "right", primer.name))
        return row
    reference = iupac_complement(primer.sequence)[::-1]
    shown = Construct([Segment(primer.name, reference, tag,
                               placeholder=not is_real_dna(reference),
                               bottom=primer.sequence[::-1],
                               inferred=primer.inferred)], primer.name)
    row = strand_row(shown, "bottom", indent=gutter + hit.start,
                     prefix="3'- ", suffix=" -5'")
    strand = row.visual
    assert isinstance(strand, StrandVisual)
    row.visual = (strand, ArrowVisual(strand.start - 10, strand.start - 2,
                                      "left", primer.name))
    return row


class PCRTemplateView(Protocol):
    def rows(self) -> Sequence[Row]:
        """Draw the incoming material with its declared molecular state."""


@dataclass(frozen=True)
class PCRGeometry:
    template: Construct | PCRTemplateView
    forward: PCRPrimer | None
    reverse: PCRPrimer | None
    availability: str
    statement: str
    forward_hit: seqprimers.Landing | None
    reverse_hit: seqprimers.Landing | None
    reverse_region: str = ""
    reverse_pool: str = ""
    symmetric_species: bool = False
    amplicon_id: str = ""

    def __post_init__(self) -> None:
        if self.availability not in ("exact", "regional", "single_contact", "unavailable"):
            raise ValueError("invalid PCR geometry availability")
        if not self.statement.strip():
            raise ValueError("PCR geometry needs a source-scoped statement")
        if not isinstance(self.template, Construct) and self.availability != "unavailable":
            raise ValueError("a PCR template view supports unavailable geometry only")
        if self.availability == "exact":
            if (self.forward is None or self.forward_hit is None
                    or self.reverse is None or self.reverse_hit is None):
                raise ValueError("exact PCR geometry needs both primer sites")
            if self.forward_hit.strand != "bottom":
                raise ValueError("forward PCR primer must anneal to the bottom strand")
            if self.reverse_hit.strand != "top":
                raise ValueError("reverse PCR primer must anneal to the top strand")
            if self.forward_hit.end > self.reverse_hit.start:
                raise ValueError("PCR primers do not face inward around an amplicon")
        elif self.availability == "regional":
            if self.forward is None or self.forward_hit is None:
                raise ValueError("regional PCR geometry needs an exact forward site")
            if self.forward_hit.strand != "bottom":
                raise ValueError("forward PCR primer must anneal to the bottom strand")
            if self.reverse is not None or self.reverse_hit is not None:
                raise ValueError("regional geometry uses a named pool, not a false exact site")
            self.template.span(self.reverse_region)
        elif self.availability == "single_contact":
            contacts = ((self.forward, self.forward_hit, "bottom"),
                        (self.reverse, self.reverse_hit, "top"))
            declared = [(primer, hit, strand) for primer, hit, strand in contacts
                        if primer is not None or hit is not None]
            if len(declared) != 1 or self.reverse_region or self.reverse_pool or self.symmetric_species:
                raise ValueError("single-contact PCR geometry needs exactly one primer contact")
            primer, hit, strand = declared[0]
            if primer is None or hit is None or hit != _landing_on(self.template, primer, strand):
                raise ValueError("single-contact PCR geometry has an invalid primer landing")
        elif (self.forward is not None or self.forward_hit is not None
              or self.reverse is not None or self.reverse_hit is not None
              or self.reverse_region or self.reverse_pool):
            raise ValueError("unavailable PCR geometry cannot claim primer sites")

    @classmethod
    def exact(cls, template: Construct, forward: PCRPrimer, reverse: PCRPrimer,
              *, statement: str, amplicon_id: str = "") -> "PCRGeometry":
        return cls(template, forward, reverse, "exact", statement,
                   _landing(template, forward), _landing(template, reverse), amplicon_id=amplicon_id)

    @classmethod
    def symmetric(cls, template: Construct, primer: PCRPrimer, *,
                  statement: str) -> "PCRGeometry":
        """Exact inward sites for one physical primer species used at both ends.

        SMART/ISPCR and similar reactions use the same handle on both cDNA ends.  The
        reagent must be represented once even though its sequence has one forward-facing
        and one reverse-facing site on the template.
        """
        return cls(template, primer, primer, "exact", statement,
                   _landing_on(template, primer, "bottom"),
                   _landing_on(template, primer, "top"),symmetric_species=True)

    @classmethod
    def regional(cls, template: Construct, forward: PCRPrimer, *, reverse_pool: str,
                 reverse_region: str, statement: str) -> "PCRGeometry":
        if not reverse_pool.strip():
            raise ValueError("regional PCR geometry needs a reverse-primer pool name")
        return cls(template, forward, None, "regional", statement,
                   _landing(template, forward), None, reverse_region, reverse_pool)

    @classmethod
    def single_contact(cls, template: Construct, primer: PCRPrimer, *,
                       strand: str, statement: str) -> "PCRGeometry":
        """Check one reported template contact, leaving the other site unassigned."""
        if strand not in {"top", "bottom"}:
            raise ValueError("single primer contact needs a top or bottom template strand")
        hit = _landing_on(template, primer, strand)
        if strand == "bottom":
            return cls(template, primer, None, "single_contact", statement, hit, None)
        return cls(template, None, primer, "single_contact", statement, None, hit)

    @classmethod
    def unavailable(cls, template: Construct | PCRTemplateView, *, reason: str,
                    symmetric_species: bool = False) -> "PCRGeometry":
        """Record a PCR without declared usable primer/site information."""
        return cls(template, None, None, "unavailable", reason, None, None,
                   symmetric_species=symmetric_species)

    def rows(self) -> list[Row]:
        if not isinstance(self.template, Construct):
            # Preserve the incoming strand count and topology while sites are unassigned.
            return [*self.template.rows(), Row(chunks=[(
                "PCR primer sites unavailable — " + self.statement, None, False)])]
        label = "PCR template  "
        gutter = len(label)
        left_pad = (max(0, self.forward_hit.free5 - self.forward_hit.start)
                    if self.forward_hit is not None else 0)
        top = strand_row(self.template, "top", indent=left_pad,
                         prefix=label + "5'- ", suffix=" -3'")
        bottom = strand_row(self.template, "bottom",
                            indent=left_pad, prefix=" " * gutter + "3'- ", suffix=" -5'")
        rows = []
        if self.forward is not None and self.forward_hit is not None:
            rows.append(_primer_row(self.template, self.forward, self.forward_hit,
                                    gutter=gutter + left_pad))
        rows.extend((top, bottom))
        if self.reverse is not None and self.reverse_hit is not None:
            rows.append(_primer_row(self.template, self.reverse, self.reverse_hit,
                                    gutter=gutter + left_pad))
        if self.availability == "exact":
            assert self.reverse is not None and self.reverse_hit is not None
            start = self.forward_hit.start - self.forward_hit.free5
            end = self.reverse_hit.end + self.reverse_hit.free5
            sequence_col = left_pad + gutter + len("5'- ")
            rows.append(Row(chunks=[(" " * (sequence_col + start)
                                      + " " * max(1, end - start), None, False)],
                            visual=SpanVisual(sequence_col + start,
                                              sequence_col + end,
                                              "resulting amplicon boundaries")))
        elif self.availability == "regional":
            start, end = self.template.span(self.reverse_region)
            base = left_pad + gutter + len("5'- ") + start
            pool = f"[{self.reverse_pool}]"
            rows.append(Row(chunks=[(" " * base + pool, "r2", False)],
                            visual=(StrandVisual(base, base + len(pool), "left"),
                                    ArrowVisual(max(0, base - 10), max(1, base - 2),
                                                "left", self.reverse_pool))))
            rows.append(Row(chunks=[(" " * base + " " * max(1, end - start)
                                      + " exact transcript coordinates not reported",
                                      None, False)],
                            visual=SpanVisual(base, base + (end - start),
                                              "reverse primer pool region")))
        elif self.availability == "single_contact":
            missing = "forward" if self.forward is None else "reverse"
            rows.append(Row(chunks=[(f"{missing} primer site unresolved — " + self.statement,
                                     None, False)]))
        else:
            rows.append(Row(chunks=[("reverse primer site unavailable — " + self.statement,
                                     None, False)]))
        return rows


def _dna_primer_footprint(primer: Construct, anneal_nt: int,
                          deoxyuridines: tuple[int, ...]) -> str:
    sequence = primer.top().upper()
    if any(index < 0 or index >= len(sequence) or sequence[index] != "U"
           for index in deoxyuridines):
        raise ValueError("declared deoxyuridine positions must identify physical U residues")
    start = len(sequence) - anneal_nt
    footprint = sequence[start:]
    if any(base not in "ACGT" and not (base == "U" and index in deoxyuridines)
           for index, base in enumerate(footprint, start)):
        raise ValueError("Primer extension needs explicit DNA at the paired 3′ end")
    return footprint


def _validate_primer_mod5(material, reference: Construct, mod5: str) -> None:
    if not mod5:
        return
    scene = material.state
    if not isinstance(scene, Scene) or len(scene.strands) != 1:
        raise ValueError("PCR primer end chemistry needs its actual single-strand state")
    drawn, = scene.strands.values()
    if drawn.mod5 != mod5 or not PrimerExtension.matches_reference(Construct(drawn.segs), reference):
        raise ValueError(f"PCR primer {material.id!r} has different 5′ end chemistry or sequence")


@dataclass(frozen=True)
class PrimerExtension:
    """One verified primer extending on a physical single strand.

    The caller supplies the supported 3′ footprint. The template may contain
    symbolic regions outside that footprint. A terminal template modification
    is drawn on the original strand and is outside the copied sequence.
    """

    template: Construct
    primer: Construct
    anneal_nt: int
    statement: str
    template_mod3: str = ""
    primer_deoxyuridines: tuple[int, ...] = ()
    primer_mod5: str = ""

    def __post_init__(self) -> None:
        if not self.statement.strip() or not 0 < self.anneal_nt <= len(self.primer):
            raise ValueError("Primer extension needs a positive footprint and source scope")
        start, end = self.site()
        if start == 0:
            raise ValueError("No template remains beyond the paired primer 3′ end")
        self._split(self.template, start, end)

    def site(self) -> tuple[int, int]:
        suffix = _dna_primer_footprint(self.primer, self.anneal_nt, self.primer_deoxyuridines)
        self._split(self.primer, len(self.primer) - self.anneal_nt, len(self.primer))
        target = self.template.top().upper()
        site = revcomp(suffix)
        start = target.find(site)
        if start < 0 or target.find(site, start + 1) != -1:
            raise ValueError("Primer 3′ footprint must land uniquely on the physical strand")
        return start, start + len(site)

    @staticmethod
    def _split(reference: Construct, start: int, end: int):
        from assembly_geometry import dna_window

        prefix = dna_window(reference, 0, start, prefix="5′ / ", whole_placeholders=True)
        binding = dna_window(reference, start, end, prefix="site / ", whole_placeholders=True)
        suffix = dna_window(reference, end, len(reference), prefix="3′ / ", whole_placeholders=True)
        if any(part.placeholder for part in binding):
            raise ValueError("Primer footprint cannot use symbolic bases")
        return prefix, binding, suffix

    def product(self, name: str = "Copied strand") -> Construct:
        from dataclasses import replace
        from chemdraw import complement_segments

        copied, _, _ = self._split(self.template, *self.site())
        complement = []
        for source, part in zip(reversed(copied), complement_segments(copied), strict=True):
            if source.bottom is not None:
                # The new top is the old bottom reversed. Keep its explicit
                # complement available if this product is itself copied.
                part = replace(part, bottom=source.top[::-1])
            if part.placeholder and not part.is_role_token():
                part = replace(part, top=part.top.upper())
            complement.append(part)
        return Construct([*self.primer, *complement], name=name)

    @staticmethod
    def _reference(material):
        return material.chemical_state if material.chemical_state is not None else material.state

    @staticmethod
    def matches_reference(actual, reference: Construct) -> bool:
        """Compare the strand bases and identifier positions independent of labels."""
        if not isinstance(actual, Construct) or actual.top().upper() != reference.top().upper():
            return False
        return actual.feature_axis() == reference.feature_axis()

    def validate_inputs(self, graph, step) -> None:
        from protocol_graph import InputRole, MaterialKind

        templates = [graph.materials[port.material] for port in step.inputs
                     if port.role is InputRole.TEMPLATE]
        primers = [graph.materials[port.material] for port in step.inputs
                   if port.role is InputRole.STRUCTURAL
                   and graph.materials[port.material].kind is MaterialKind.OLIGO]
        if len(templates) != 1 or not self.matches_reference(self._reference(templates[0]), self.template):
            raise ValueError("the template does not match the declared single-strand copying geometry")
        matching_primers = [primer for primer in primers
                            if self.matches_reference(self._reference(primer), self.primer)]
        if len(matching_primers) != 1:
            raise ValueError("single-strand copying geometry requires exactly one matching primer input")
        _validate_primer_mod5(matching_primers[0], self.primer, self.primer_mod5)
        scene = templates[0].state
        if isinstance(scene, Scene):
            if len(scene.strands) != 1:
                raise ValueError("the tracked template scene must represent one physical strand")
            strand = next(iter(scene.strands.values()))
            if strand.mod3 != self.template_mod3 or not self.matches_reference(Construct(strand.segs), self.template):
                raise ValueError("the drawn strand or its terminal modification differs from the copying template")

    def validate_outputs(self, graph, step) -> None:
        expected = self.product()
        if not any(self.matches_reference(self._reference(graph.materials[key]), expected) for key in step.outputs):
            raise ValueError("no output preserves the primer and copied template region")

    def rows(self) -> list[Row]:
        template_5, template_site, template_3 = self._split(self.template, *self.site())
        primer_5, primer_site, _ = self._split(self.primer, len(self.primer) - self.anneal_nt, len(self.primer))
        scene = Scene()
        scene.strand("template", [*template_5, *template_site, *template_3],
                     label=self.template.name, mod3=self.template_mod3)
        scene.anneal("primer", [*primer_5, *primer_site], to="template",
                     pair=(primer_site[-1].name, template_site[0].name),
                     label=self.primer.name, mod5=self.primer_mod5,
                     unpaired=tuple(part.name for part in primer_5))
        scene.arrow("primer", "Copy the template toward its 5′ end")
        return scene.rows()


@dataclass(frozen=True)
class PCRStrandContact:
    """One primer input and its copy-initiating site on a named physical strand."""

    strand: str
    primer_id: str
    primer: Construct
    anneal_nt: int
    primer_deoxyuridines: tuple[int, ...] = ()
    primer_mod5: str = ""


@dataclass(frozen=True)
class CircularPrimerBinding:
    """An exact primer footprint on a closed DNA strand, without a copying claim."""

    template: ClosedCircle
    primer: Construct
    anneal_nt: int
    primer_deoxyuridines: tuple[int, ...] = ()
    primer_mod5: str = ""

    def paired_segments(self) -> tuple[tuple[Segment, ...], tuple[Segment, ...]]:
        from assembly_geometry import dna_window

        circle = self.template.linear
        if not 0 < self.anneal_nt <= min(len(circle), len(self.primer)):
            raise ValueError("circular PCR contact needs a footprint fitting both inputs")
        PrimerExtension._split(self.primer, len(self.primer) - self.anneal_nt, len(self.primer))
        primer_site = _dna_primer_footprint(self.primer, self.anneal_nt, self.primer_deoxyuridines)
        site = revcomp(primer_site)
        sequence = "".join("?" * len(part) if part.placeholder else part.top.upper()
                           for part in circle)
        around = sequence + sequence[:self.anneal_nt - 1]
        hits = [start for start in range(len(circle)) if around.startswith(site, start)]
        if len(hits) != 1:
            raise ValueError("circular PCR primer must have one exact site on the closed strand")
        start, = hits
        end = start + self.anneal_nt
        first = dna_window(circle, start, min(end, len(circle)), prefix="site / ",
                           whole_placeholders=True)
        second = ()
        if end > len(circle):
            second = dna_window(circle, 0, end - len(circle), prefix="site across closure / ",
                                whole_placeholders=True)
        if any(part.placeholder for part in (*first, *second)):
            raise ValueError("circular PCR contact cannot pair with an unknown interval")
        return tuple(first), tuple(second)

    def rows(self) -> list[Row]:
        first, second = self.paired_segments()
        tail, paired, _ = PrimerExtension._split(
            self.primer, len(self.primer) - self.anneal_nt, len(self.primer))
        scene = Scene()
        scene.strand("circle site", [*first, *second], mod5="…", mod3="…",
                     label="Local site on the closed strand")
        if second:
            scene.junction("circle site", first[-1].name, second[0].name, "Circle closure")
        scene.anneal("primer", [*tail, *paired], to="circle site",
                     pair=(paired[-1].name, first[0].name), label=self.primer.name,
                     mod5=self.primer_mod5, unpaired=tuple(part.name for part in tail))
        return scene.rows()


@dataclass(frozen=True)
class StrandPCRGeometry:
    """Local contacts on actual PCR inputs with unresolved full geometry."""

    template: Scene | ClosedCircle
    contacts: tuple[PCRStrandContact, ...]
    statement: str
    template_id: str = ""
    symmetric_species: bool = False

    availability = "strand_contacts"

    def __post_init__(self) -> None:
        assignments = {(contact.strand, contact.primer_id) for contact in self.contacts}
        if not assignments or len(assignments) != len(self.contacts) or not self.statement.strip():
            raise ValueError("PCR strand geometry needs distinct contacts and a source scope")
        self.bindings()

    def bindings(self) -> tuple[PrimerExtension | CircularPrimerBinding, ...]:
        bindings = []
        for contact in self.contacts:
            if isinstance(self.template, ClosedCircle):
                if contact.strand != "circle":
                    raise ValueError("a closed PCR input has one strand named circle")
                binding = CircularPrimerBinding(self.template, contact.primer, contact.anneal_nt,
                                                contact.primer_deoxyuridines, contact.primer_mod5)
                binding.paired_segments()
                bindings.append(binding)
                continue
            strand = self.template.strands.get(contact.strand)
            if strand is None:
                raise ValueError(f"unknown PCR template strand {contact.strand!r}")
            bindings.append(PrimerExtension(
                Construct(strand.segs, name=strand.label or contact.strand),
                contact.primer, contact.anneal_nt, self.statement,
                template_mod3=strand.mod3, primer_deoxyuridines=contact.primer_deoxyuridines,
                primer_mod5=contact.primer_mod5,
            ))
        return tuple(bindings)

    def validate_inputs(self, graph, step):
        from protocol_graph import InputRole, MaterialKind

        templates = {port.material: graph.materials[port.material]
                     for port in step.inputs if port.role is InputRole.TEMPLATE}
        if self.template_id:
            template = templates.get(self.template_id)
        elif len(templates) == 1:
            template, = templates.values()
        else:
            raise ValueError("PCR strand contacts need a named template input in a mixture")
        if template is None or not (
            template.state is self.template
            or (isinstance(self.template, ClosedCircle) and template.chemical_state is self.template)
        ):
            raise ValueError("PCR strand contacts require the actual template input")
        primers = {port.material: graph.materials[port.material] for port in step.inputs
                   if port.role is InputRole.STRUCTURAL
                   and graph.materials[port.material].kind is MaterialKind.OLIGO}
        if self.symmetric_species and len(primers) != 1:
            raise ValueError("single-species PCR strand geometry requires exactly one primer input")
        for contact in self.contacts:
            primer = primers.get(contact.primer_id)
            if primer is None or not PrimerExtension.matches_reference(
                    PrimerExtension._reference(primer), contact.primer):
                raise ValueError(f"PCR strand contact needs matching primer input {contact.primer_id!r}")
            _validate_primer_mod5(primer, contact.primer, contact.primer_mod5)
        self.bindings()
        return template

    def rows(self) -> list[Row]:
        rows = list(self.template.rows())
        for contact, binding in zip(self.contacts, self.bindings(), strict=True):
            rows.append(Row(chunks=[(f"Contact on {contact.strand}", None, False)]))
            rows.extend(binding.rows())
        return rows
