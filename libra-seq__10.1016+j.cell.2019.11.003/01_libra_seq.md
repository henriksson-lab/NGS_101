# LIBRA-seq — receptor sequences linked to antigen specificity

Setliff et al. (2019), *High-Throughput Mapping of B Cell Receptor Sequences to Antigen Specificity*, [10.1016/j.cell.2019.11.003](https://doi.org/10.1016/j.cell.2019.11.003).

## Bounded sources

The final-version author manuscript of the published article was read as
`j.cell.2019.11.003_PMC7158953.xml.txt`: antigen-barcode design, conjugation,
FACS, single-cell processing and read processing (198–220), plus Figure 1
caption (618). This is not an active preprint. The fetched source bundle was
scraped for oligos and relevant hits checked against these Methods. The six
linked PMC supplement routes were gated; none had a PMC Cloud counterpart.
Their contents are deferred, not confirmed missing. No challenge was bypassed.

## Source chemistry and distinct branches

🟢 Biotinylated antigen proteins receive 5′-amino DNA tags by Solulink
4FB/HyNic conjugation. Excess oligos are removed by FPLC. Tagged antigens are
complexed with streptavidin-PE, used to stain B cells, and antigen-positive cells
are sorted before Chromium B-cell Single Cell V(D)J processing.

🟢 The antigen tag contains a truncated small-RNA sequencing handle, antigen
identity and a sequence that anneals to the bead-delivered template-switch
oligo. It is **not** the poly(dA) reporter used by other protein assays.
Bead-delivered oligos index BCR transcripts and antigen tags in the same cells.
An additive antigen primer is included during cDNA amplification. SPRI separates
antigen reporter products from cellular cDNA; both branches are retained.
BCR preparation proceeds through the cited 10x V(D)J solution; antigen products
receive another 10–12 PCR cycles and 1.6× purification. Both libraries are
sequenced on NovaSeq6000. Detailed kit revision and complete molecular products
remain unassigned, rather than borrowed from a modern kit.

## Exact written antigen oligos

🟢 The common source pattern is
`CCTTGGCACCCGAGAATTCCANNNNNNNNNNNNNCCCATATAAGA*A*A`, with a 5′ amino
modification. The three starred bonds are preserved as phosphorothioates in the
source-written record. The additive primer is `CCTTGGCACCCGAGAATT*C*C`.
The prefix is imported from the reverse complement of canonical Illumina
small-RNA RA3 in the local model, after source verification.

The cell-line/NIAID45 branch uses 13-base antigen identifiers: BG505
`CATGATTGGCTCA`, CZA97 `TGTCCGGCAATAA`, influenza H1 New Caledonia
`GATCGTAATACCA`. The N90 branch instead lists 15-base identifiers. The current
graph represents the 13-base source branch; it does not silently apply its
window width to N90. No 10x cell-barcode length is supplied from memory.

🟢 The authors process reverse-complemented antigen R2 to locate the cell
barcode, then the immediately following ten-base UMI and antigen identifier.
That computational orientation is not automatically an exact physical read map.
Exact acquired cycles and terminal priming sites remain unassigned here.

## Scope and lineage

The graph separates antigen and BCR outputs; receptor heavy/light identities are
linked through cellular barcodes, not through an invented physical VH:VL junction.
Complete 10x V(D)J amplification/library chemistry and exact antigen library
primer geometry remain source-limited handoffs. The public page is a source-qualified partial published instance; it does not reconstruct complete historical kit molecules.

The Methods explicitly follows **CITE-seq** library preparation with more antigen
PCR cycles; this supports a component-scoped CITE-seq → LIBRA edge, not transfer
of CITE antibody or poly(A) capture chemistry. The cited Chromium B-cell V(D)J
solution is another explicit platform parent, with exact historical revision
unresolved. Deferred: supplements, cited CITE protocol version, 10x guide,
full bead/TSO/primer mapping, antigen panel variants and independent review.
No absence claim is accepted.

## Bounded public-page preparation

The same final-version author manuscript Methods 198–220 supports the public
13-base antigen branch. Whole version-of-record equivalence remains unestablished;
no supplements or historical kit guides were added to this pass. 4FB/S-HyNic
are molecular reactants, while FPLC is an apparatus-qualified operation with
unassembled column/mobile-phase inventory. Actual BCA/NanoDrop and conjugate
SDS-PAGE checks consume separate analytical allocations; no aliquot amounts
are invented. PBS/1% BSA and staining-marker contributions remain molecular
inputs. Streptavidin-PE is supplied incrementally from its actual stock at the
source 5:1 antigen:streptavidin molar ratio.

RT and the two PCR stages expose copresent enzyme/nucleotide/buffer functional
classes from their respective actual aggregate supplies. This bookkeeping
does not assert commercial premix packaging, new duplicate doses, exact
formulations or primer bodies. Final library loading allocations and unresolved
stock remainders stay separate for BCR and antigen outputs; no cross-branch
physical pool is inferred. The full workflow remains visible on the page.

## Generic cDNA amplification input

The defining Methods section “10X Genomics single cell processing and next generation sequencing” directly gives the additive oligo in the cDNA PCR. The public reaction shows the existing small-RNA-derived primer bases in the PCR inputs. Its full printed stock notation appears in the source oligo notes above. The cDNA template sequence, occupied primer sites, and finished amplicon remain open. The historical CITE-seq and Chromium library finishing references remain follow-up targets.

The two PCR inputs now refer to their respective graph materials. Figure 1A
and the defining Methods support the co-indexed pool before cDNA amplification.
The next PCR consumes the antigen reporter fraction recovered by SPRI after
that amplification. It is drawn as a representative paired interval with
unspecified sequence, full length and ends.

The [CITE-seq article](https://doi.org/10.1038/nmeth.4380), Methods section
“10× – CITE-seq,” and its published Supplementary Protocol (version
2017-07-11, pp. 4–5) establish the delegated order of cDNA amplification,
SPRI separation and separate reporter amplification. LIBRA-seq uses a
different reporter-capture design and reports its own second PCR cycle count
and final purification. The historical website protocol revision and Chromium
B-cell V(D)J guide remain open. No original CITE-seq oligos, capture geometry,
SPRI ratio or exact primer landing is assigned to these PCR inputs.

## Antigen-barcode library ends (2026-12-20 pass)

Sources added: Supplemental Figure 6 (`supplement-6.pdf.txt`), the CITE-seq
Supplementary Protocol version 2017-07-11 (`nmeth.4380_41592_2017_BFnmeth4380_MOESM3_ESM.pdf.txt`,
lines 214–287 and 403–444), and 10x CG000109 Rev D (2017), V(D)J assay configuration
(`scg_CG000109_AssayConfiguration_VDJ_RevD.pdf.txt`, Protocol Steps 1.5 and 4.1).

- 🟢 CG000109 Rev D prints the 5′ gel-bead oligo
  `CTACACGACGCTCTTCCGATCT-N16-N10-TTTCTTATArGrGrG` and the cDNA primers
  `CTACACGACGCTCTTCCGATCT` and `AAGCAGTGGTATCAACGCAGAG`.
- 🟡 The LIBRA tag ends `{{= libra.CAPTURE_TAIL }}`, the reverse complement of the bead switch
  arm `{{= libra.SWITCH_ARM }}`. This is how the Methods' "sequence capable of annealing to the
  template switch oligo" pairs. Extending the bead oligo copies the antigen identity and the
  small-RNA handle, which becomes the RA3 site `{{= illumina.TRUSEQ_SMALL_RNA_RA3 }}`. Whether
  the tag 3′ end is also extended is not shown.
- 🟢 The CITE-seq protocol (10x branch) amplifies the ADT fraction with the Illumina PE 1.0 P5
  oligo `{{= libra.PE1_P5_WRITTEN }}` and a TruSeq Small RNA RPIx primer (RPI1
  `{{= libra.RPI1 }}`), 8–12 cycles, then 1.6X SPRI. LIBRA-seq reports 10–12 cycles and 1.6X
  purification. 🟡 The page uses these primers as an inferred delegate. The website revision
  LIBRA-seq followed is not dated, and the study's RPI indices are not stated; RPI1 is an example.
- 🟢 Supplemental Figure 6: antigen libraries sequenced paired end, 150 + 150 cycles. fastp
  insert-size peaks 52 bp (Ramos, NIH45) and 54 bp (N90).
- 🟡 Computed: in the modelled library the interval between the end of the TruSeq Read 1 site
  and the RA3 site is {{= libra.INSERT_BETWEEN_ADAPTERS }} bases (cell barcode 16, UMI 10, switch
  arm 13, identifier 13). With the 15-base N90 identifiers it is 54. Both match the reported
  peaks. This supports the bead-capture geometry and the RA3 boundary. It does not identify the
  physical P7-side primer.

Still open: the Read 2 sequencing primer and any index read for the antigen library; the
study's i7 indices; the exact CG000086 user-guide revision; the BCR library, which follows the
10x V(D)J protocol and is not reconstructed. Supplemental Figures 1–5 were recovered but not
inspected in this pass.
