# Sequencing readout audit, 2026-12-13

The [audit table](2026-12-13-sequencing-readout-audit.tsv) covers all 840
catalogue entries. It has 1,048 rows because protocols can have several
sequencing terminals. The audit loaded the available graphs, computed declared
primer landings and looked for the corresponding sequences and read labels in
the default-open portion of each locally rendered readout. For pages with
multiple terminals, the primer figure must also show the target library.
The audit tests presentation against the graph. Source review is a separate
step for uncertain reagent identity, acquisition and primers without a
computed contact.

| Documented terminal finding | Count |
|---|---:|
| All computed primer contacts visible | 89 |
| At least one computed contact missing from the open readout | 176 |
| No computed contact in the graph | 346 |

Of the 176 flagged documented terminals, 172 show at least one of the
missing contacts elsewhere on the page. These are the first migration
candidates. Verify each candidate's library, claimed acquisition and
limitations when moving its contacts into the open readout. For the 346
terminals without a computed contact, inspect the graph and source review
before assigning a primer or opening a primer diagram. The table keeps
disabled, assay and construct entries in scope and records cases without
a graph, sequencing terminal or rendered page.

The shared readout was applied to s3-ATAC, FIPRESCI, sci-ATAC-seq (2018),
SMART-seq2, Chromium Single Cell ATAC v1, HyDrop-ATAC, Pi-ATAC and Plate
scATAC-seq. Each has one open library diagram with its computed primer
contacts. Pi-ATAC's unassigned index acquisition is marked on the diagram.
SMART-seq2 identifies the drawn primers as compatible Nextera references.
The full primer tables are folded.

Reproduce the catalogue screen from rendered local pages with
`python3 tools/audit_sequencing_readouts.py --output /tmp/sequencing-readout-audit.tsv`.
