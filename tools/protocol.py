#!/usr/bin/env python3
"""Build, self-test or audit one wrapper-free protocol module.

    python3 tools/protocol.py build <protocol-dir>
    python3 tools/protocol.py test <protocol-dir>
    python3 tools/protocol.py audit <protocol-dir>
"""
from __future__ import annotations

import argparse
from pathlib import Path
import runpy
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "lib"))
from protocol_pages import load_page_module, page_module  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("action", choices=("build", "test", "audit"))
    parser.add_argument("directory", help="protocol directory name")
    args = parser.parse_args()
    directory = (ROOT / args.directory).resolve()
    if directory.parent != ROOT or not directory.is_dir():
        parser.error("directory must name one protocol under the repository root")
    declared = page_module(directory)
    if declared is None:
        parser.error("protocol has no PAGE_FILE module")
    module = load_page_module(directory)
    if args.action == "test":
        if callable(getattr(module, "selftest", None)):
            module.selftest()
        else:
            runpy.run_path(str(directory / "tools" / "selftest.py"), run_name="__main__")
        return
    rendered = module.render_page()
    if not isinstance(rendered, str) or not rendered.strip():
        raise ValueError("render_page() must return nonempty HTML")
    if args.action == "audit":
        from audit_pcr_primers import inspect_pcr
        from lint_pairing import lint_text
        from presentation_audit import has_sequence_step, split_graph_flows

        graph = getattr(module, "protocol_graph", None)
        if not callable(graph):
            parser.error("protocol audit requires protocol_graph()")
        model = graph()
        problems = model.publication_problems()
        primer_audit = inspect_pcr(model, getattr(module, "PCR_PRIMER_EXCEPTIONS", {}))
        problems.extend(
            f"{row['step']}: PCR primers lack sequence declarations "
            f"({', '.join(row['inputs_without_sequence'])})"
            for row in primer_audit if row["assignment"] == "missing_primer"
        )
        for problem in problems:
            print(f"Graph: {problem}")
        visible_sequence = has_sequence_step(rendered)
        if not visible_sequence:
            print("Page: no visible reaction strand has three consecutive known bases")
        splits = split_graph_flows(rendered)
        for earlier, later in splits:
            print(f"Page: one retained graph lineage is split across open panels ending at {earlier!r} and {later!r}")
        pairing = lint_text(rendered)
        for caption, top, bottom, count in pairing:
            print(f"Pairing: {count} unpaired column(s) [{caption}]\n    {top}\n    {bottom}")
        print(f"{len(problems)} graph findings, visible sequence {'present' if visible_sequence else 'missing'}, "
              f"{len(pairing)} pairing findings")
        raise SystemExit(bool(problems or not visible_sequence or splits or pairing))
    out = directory / declared[1]
    out.write_text(rendered, encoding="utf-8")
    print(f"wrote {out}  ({out.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
