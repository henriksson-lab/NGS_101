#!/usr/bin/env python3
import build_page
from checks import Check
from chemistry_validation import check_graph, Status

model = build_page.M
build_page.render(model)
graph = model.protocol_graph()
check = Check()
check("both forming copies give a checked footprint amplicon",
      [claim.status for claim in check_graph(graph)
       if claim.target == "library_pcr" and claim.question == model.MolecularRelation.PCR_PRODUCT.value],
      [Status.CONDITIONAL])
check.report()
