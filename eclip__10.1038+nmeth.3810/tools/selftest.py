#!/usr/bin/env python3
import build_page
from checks import Check

build_page.render(build_page.M)
graph = build_page.M.protocol_graph()
substrate = graph.materials["clean_cdna"].state
product = graph.materials["dual_adapter"].state
check = Check()
check("N10 ligation retains both original cDNA classes and appends the adapter",
      {name: strand.segs[:-2] for name, strand in product.strands.items()},
      {name: strand.segs for name, strand in substrate.strands.items()})
check.report()
