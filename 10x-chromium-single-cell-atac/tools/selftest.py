#!/usr/bin/env python3
"""Import-time validation for the 10x Chromium scATAC model."""
from __future__ import annotations

import sys
from copy import deepcopy
from pathlib import Path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "lib"))

from chromium_atac import protocol_graph
from build_page import render
from checks import Check
from tagmentation import check_canonical_gapped_duplexes

check = Check()
graph = protocol_graph()
tagged = graph.materials["tagged"].state
filled = graph.materials["filled"].state
check("Gap fill extends each existing strand without swapping its orientation",
      [(filled.strands[name].rev, filled.strands[name].segs[:len(tagged.strands[name].segs)])
       for name in ("top", "bottom")],
      [(tagged.strands[name].rev, tagged.strands[name].segs) for name in ("top", "bottom")])
old_layout = deepcopy(tagged)
old_layout._same_line.clear()
with patch("chromium_atac.transposed_scene", return_value=old_layout):
    check.raises("The graph rejects a separated four-row tagmentation drawing", protocol_graph)
wrong_gap = deepcopy(tagged)
wrong_gap.strands["right ME bottom"].col += 1
check.raises("The graph guard rejects a shifted short adapter and wrong gap length",
             lambda: check_canonical_gapped_duplexes(wrong_gap))
page = render()
first_tagmentation = page.split('>Tagment accessible chromatin in intact nuclei', 1)[1]
first_tagged_state = first_tagmentation.split('class="chem-reaction-label"', 1)[0]
check("The public tagmentation step emits two strand rows with explicit pairing spans",
      (first_tagged_state.count('class="chem-strand-text"'),
       first_tagged_state.count("data-chem-strand-spans=")), (2, 2))
check("First sample-index copy uses DNA recovered through SPRIselect",
      graph.steps["index_copy"].inputs[0].material, "spri_cleanup_retained")
check("Continued PCR uses the copied complement of the bead P5 arm",
      (graph.steps["index_pcr"].inputs[0].material, graph.steps["index_pcr"].geometry.reverse.name),
      ("index_first_copy", "SI-PCR Primer B"))
check.report()
