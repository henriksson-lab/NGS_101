#!/usr/bin/env python3
"""Audit typed PCR primer assignments across the NGS101 catalogue."""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import contextlib
import csv
import io
import json
from pathlib import Path
import re
import subprocess
import sys

from selftest_source_oligos import ROOT, graph_module_paths, load

from chemdraw import Construct, Scene, Segment
from protocol_graph import InputRole, MaterialKind, StepKind

PRIMER_BASES = re.compile(r"[ACGTRYSWKMBDHVNU]+", re.I)
FIXED_BASES = re.compile(r"[ACGTU]{3}", re.I)


def has_primer_sequence(state) -> bool:
    """Accept an ordered strand with a fixed stretch and optional fixed-width windows."""
    if isinstance(state, str):
        return bool(PRIMER_BASES.fullmatch(state) and FIXED_BASES.search(state))
    if isinstance(state, Scene):
        return any(has_primer_sequence(Construct(strand.segs)) for strand in state.strands.values())
    if isinstance(state, Construct):
        parts = state.segments
    elif isinstance(state, Segment):
        parts = (state,)
    elif isinstance(state, (tuple, list)):
        if not all(isinstance(part, Segment) for part in state):
            return any(has_primer_sequence(part) for part in state)
        parts = state
    else:
        return False
    return bool(parts) and all(
        PRIMER_BASES.fullmatch(part.top) and not part.is_role_token() for part in parts
    ) and any(not part.placeholder and FIXED_BASES.search(part.top) for part in parts)


def inspect_pcr(graph, exceptions):
    """Distinguish assigned primers from their placement on the incoming molecule."""
    steps = []
    used_exceptions = set()
    for step in graph.steps.values():
        if step.kind is not StepKind.PCR:
            continue
        geometry = step.geometry
        primers = {
            port.material: graph.materials[port.material] for port in step.inputs
            if port.role is InputRole.STRUCTURAL and graph.materials[port.material].kind is MaterialKind.OLIGO
        }
        missing = {key for key, material in primers.items()
                   if not any(has_primer_sequence(state)
                              for state in (material.chemical_state, material.state))}
        missing -= {contact.primer_id for contact in getattr(geometry, "contacts", ())}
        model_pair = (getattr(geometry, "forward", None), getattr(geometry, "reverse", None))
        fully_named_geometry = all(model_pair) and len(primers) <= 2
        if not missing:
            assignment = "assigned"
        elif fully_named_geometry:
            assignment = "assigned_in_geometry"
        elif step.id in exceptions:
            reason = exceptions[step.id]
            if not isinstance(reason, str) or not reason.strip():
                raise ValueError(f"{step.id}: primer exception needs a source-scoped reason")
            used_exceptions.add(step.id)
            assignment = "explicit_exception"
        else:
            assignment = "missing_primer"
        steps.append({
            "step": step.id, "label": step.label, "assignment": assignment,
            "geometry": getattr(geometry, "availability", None),
            "primer_inputs": {key: material.label for key, material in primers.items()},
            "inputs_without_sequence": sorted(missing),
            "exception": exceptions.get(step.id) if assignment == "explicit_exception" else None,
            "source": step.source,
        })
    if unused := exceptions.keys() - used_exceptions:
        raise ValueError(f"unused PCR primer exceptions: {', '.join(sorted(unused))}")
    return steps


def inspect_protocol(directory):
    paths = graph_module_paths(ROOT / directory)
    if not paths:
        return {"protocol": directory, "status": "no_graph", "graphs": []}
    graphs = []
    for path in paths:
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                module = load(path)
                sys.path.insert(0, str(path.parent))
                try:
                    graph = module.protocol_graph()
                finally:
                    sys.path.pop(0)
            rows = inspect_pcr(graph, getattr(module, "PCR_PRIMER_EXCEPTIONS", {}))
            graphs.append({"file": str(path.relative_to(ROOT)), "steps": rows})
        except Exception as error:
            graphs.append({"file": str(path.relative_to(ROOT)),
                           "error": f"{type(error).__name__}: {error}", "steps": []})
    return {"protocol": directory,
            "status": "load_failed" if any("error" in graph for graph in graphs) else "inspected",
            "graphs": graphs}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocols", nargs="*")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--queue", type=Path,
                        help="write the unresolved steps and coverage gaps as a compact TSV")
    parser.add_argument("--jobs", type=int, default=6)
    parser.add_argument("--worker", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        print(json.dumps(inspect_protocol(args.worker)))
        return 0
    with (ROOT / "catalogue/ours.tsv").open() as handle:
        catalogue = {row["dir"]: row["status"] for row in csv.DictReader(handle, delimiter="\t")}
    names = args.protocols or sorted(catalogue)
    if unknown := set(names) - catalogue.keys():
        parser.error("unknown protocols: " + ", ".join(sorted(unknown)))

    def run(name):
        try:
            completed = subprocess.run(
                [sys.executable, __file__, "--worker", name], capture_output=True,
                text=True, timeout=90, cwd=ROOT, check=True)
            result = json.loads(completed.stdout)
        except (subprocess.SubprocessError, ValueError) as error:
            result = {"protocol": name, "status": "load_failed", "graphs": [],
                      "error": getattr(error, "stderr", None) or str(error)}
        return {"catalogue_status": catalogue[name], **result}

    with ThreadPoolExecutor(max_workers=args.jobs) as workers:
        protocols = list(workers.map(run, names))
    coverage = Counter(p["status"] for p in protocols)
    assignments = Counter(step["assignment"] for p in protocols for graph in p["graphs"]
                          for step in graph["steps"])
    report = {"coverage": dict(coverage), "assignments": dict(assignments), "protocols": protocols}
    if args.queue:
        priority = {"documented": 0, "construct": 0, "assay": 0, "draft": 1, "disabled": 2}
        with args.queue.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(("protocol", "catalogue_status", "graph_file", "step", "finding",
                             "geometry", "inputs_without_sequence"))
            for protocol in sorted(protocols, key=lambda p: (
                    priority.get(p["catalogue_status"], 3), p["protocol"])):
                prefix = (protocol["protocol"], protocol["catalogue_status"])
                if protocol["status"] == "no_graph" or "error" in protocol:
                    writer.writerow((*prefix, "", "", protocol["status"], "—", "—"))
                for graph in protocol["graphs"]:
                    if "error" in graph:
                        writer.writerow((*prefix, graph["file"], "", "load_failed", "—", "—"))
                    for step in graph["steps"]:
                        if step["assignment"] == "missing_primer":
                            writer.writerow((*prefix, graph["file"], step["step"],
                                             step["assignment"], step["geometry"],
                                             ", ".join(step["inputs_without_sequence"])))
    if args.output:
        args.output.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")
    elif not args.queue:
        for protocol in protocols:
            for graph in protocol["graphs"]:
                for step in graph["steps"]:
                    if step["assignment"] == "missing_primer":
                        print(protocol["protocol"], step["step"],
                              ", ".join(step["inputs_without_sequence"]), sep="\t")
    print(f"{len(protocols)} entries, {dict(coverage)}, {dict(assignments)}")
    return int(bool(assignments["missing_primer"] or coverage["load_failed"]))


if __name__ == "__main__":
    raise SystemExit(main())
