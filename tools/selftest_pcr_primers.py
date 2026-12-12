#!/usr/bin/env python3
"""Check primer assignment independently of binding geometry."""
from types import SimpleNamespace as Record

from audit_pcr_primers import has_primer_sequence, inspect_pcr
from chemdraw import Construct, Segment
from checks import Check
from pcr import PCRPrimer
from protocol_graph import InputRole, MaterialKind, StepKind

check = Check()
check("a known inferred arm with a variable index declares a primer",
      has_primer_sequence(Construct([Segment("arm", "ACGTACGT", inferred=True),
                                     Segment("index", "NNNNNNNN", placeholder=True)])), True)
check("a role token does not declare a primer",
      has_primer_sequence(Construct([Segment("primer", "[ordered sequence]", placeholder=True)])), False)
check("an IUPAC string can declare a primer", has_primer_sequence("ACGTRNN"), True)

def assess(reverse, *, geometry=None, exceptions=None):
    if geometry is None:
        geometry = Record(availability="unavailable")
    ports = tuple(Record(material=key, role=InputRole.STRUCTURAL)
                  for key in ("forward", "reverse"))
    step = Record(id="amp", kind=StepKind.PCR, geometry=geometry,
                  label="Amplify", inputs=ports, source="Fixture")
    materials = {key: Record(label=key, kind=MaterialKind.OLIGO, state=sequence,
                             chemical_state=None)
                 for key, sequence in (("forward", "ACGTACGT"), ("reverse", reverse))}
    return inspect_pcr(Record(steps={"amp": step}, materials=materials), exceptions or {})[0]

check("assigned primers do not require complete placement",
      assess("TTGGACGT")["assignment"], "assigned")
check("a geometry warning does not excuse a missing sequence",
      assess(None)["assignment"], "missing_primer")
check("an exact declared pair can supply a missing oligo drawing",
      assess(None, geometry=Record(availability="exact", forward=PCRPrimer("F", "ACGTACGT", 8),
                                   reverse=PCRPrimer("R", "TTGGACGT", 8)))["assignment"],
      "assigned_in_geometry")
check("a named exception applies only to its step",
      assess(None, exceptions={"amp": "The original source reports a patient-specific primer pool."})["assignment"],
      "explicit_exception")
check.raises("an exception for a fixed step cannot linger",
             lambda: assess("TTGGACGT", exceptions={"amp": "Stale fixture"}))
check.report()
