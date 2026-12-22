#!/usr/bin/env python3
"""Check independent ATAC and targeted sequencing end states."""
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "lib")]

import chem
from checks import Check, Source, have
from presentation_audit import Presentation, sequencing_end_problems
from storage import sources_root

checks = Check()
graph = chem.protocol_graph()
atac = graph.materials["atac_library"].state
source = Source(sources_root() / HERE.parent.name /
                "CG000209_Chromium_NextGEM_SingleCell_ATAC_ReagentKits_v1.1_UserGuide_RevF.pdf.txt",
                "10x CG000209 Rev F printed p. 50")
if have(checks, source):
    appendix = source.path.read_text().split("Sample Index PCR\nProduct")[-1]
    figure = re.search(r"5ʹ-([^\n]+)-3ʹ", appendix).group(1)
    figure = re.sub(r"-{2,}insert-{2,}", "X" * 24, figure)
    figure = "".join(figure.split()).replace("-", "")
    checks("Reciprocal ATAC index PCR matches the guide's final strand", atac.top().upper(), figure)

checks("The parent ATAC and target aliquots share one recovered input",
       tuple(item.material for item in graph.steps["split_branches"].inputs), ("post_gem_eluate",))
checks("The first parent ATAC index copy uses the aliquot's represented ATAC strand",
       graph.steps["atac_first_index_extension"].geometry.template,
       graph.materials["atac_branch"].chemical_state)
checks("The second cleanup retains the indexed ATAC ends",
       graph.materials["atac_indexed_pool"].state is atac, True)
checks("Parent ATAC uses the independently calculated four standard Nextera contacts",
       chem.sp.verify(atac, graph.sequencing["atac_library"].primers), [])
checks("The targeted library retains its independent RPI-X-based right-hand arm",
       graph.materials["genotype_library"].state.segments[-3].top,
       chem.revcomp(chem.RPI_X_3PRIME))

page = chem.render_page()
presentation = Presentation()
presentation.feed(page)
presentation.close()
workflows = [diagram for _, diagram in presentation.open_workflows()]
checks("Both visible workflows are marked as sequencing endpoints",
       [diagram["sequencing_endpoint"] for diagram in workflows], ["true", "true"])
ends = [next(group for group in reversed(diagram["groups"]) if group["label"])["ends"]
        for diagram in workflows]
expected_ends = chem.illumina.P5, chem.revcomp(chem.illumina.P7)
checks("Both distinct visible workflows have physical 5′ and 3′ sequence ends",
       [expected_ends in pairs for pairs in ends], [True, True])
checks("Both final readout diagrams are present",
       [title in page for title in ("Targeted genotyping library with inferred P5 and RPI-X ends",
                                    "Parent ATAC library with 10x CG000209 Rev F termini")],
       [True, True])
checks("Both molecular readouts pass the sequencing-ends gate", sequencing_end_problems(page), [])
checks.report()
