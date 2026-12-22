# scID-seq — plate-barcoded antibody-DNA detection

van Eijl et al. (2018), *Single-Cell ID-seq Reveals Dynamic BMP Pathway Activation Upstream of the MAF/MAFB-Program in Epidermal Differentiation*, [10.1016/j.isci.2018.11.009](https://doi.org/10.1016/j.isci.2018.11.009).

## Sources inspected

Three published originals: defining article XML (Results scID-seq workflow),
`j.isci.2018.11.009_supp_mmc1.pdf` Transparent Methods, antibody conjugation,
staining/sorting and library preparation (135–185), and published
`j.isci.2018.11.009_supp_mmc2.xlsx` Table S1, antibody/barcode overview.
The full source-bundle scraper was run; its scID primer hits were checked against
Transparent Methods. The separate bulk CEL-seq2 and ChIP-seq validation assays
are not the single-cell protein library and their primers are not substituted.

## Source workflow

🟢 dsDNA/antibody functionalization uses NHS-S-S-PEG4-tetrazine and
DBCO-PEG12-TCO, followed by conjugation and quenching. Cells are PFA-fixed,
glycine-quenched, permeabilized/stained, washed and single-cell sorted into
96-well plates with DTT release buffer under Vapor-lock. The source uses a
15-base UMI and antibody identities from its barcode dictionary.

🟢 PCR1 preamplifies reporters for 15 cycles **before** cell-specific barcoding.
PCR2 adds a well-specific barcode in five cycles. Material is pooled per plate,
oil removed, QIAquick-purified, treated with Exonuclease I and purified again.
PCR3 uses a common long forward and plate-specific reverse primer for another
five cycles, followed by cleanup. The expected library is approximately 185 bp
and is sequenced on NextSeq500. Exact well/plate index sequences and cycle spans
remain unresolved without the cited predecessor material.

## Verbatim scID primers and identity fragments

🟢 Forward amplification: `CACGACGCTCTTCCGATCT`.
Reverse amplification: `TCGCTTATCTGTTGACTGAT`.
Fw_long: `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT`.
The model imports canonical Illumina regions where they match these source
sequences. Table S1 assigns Actin barcode 1 `GTATCGTCGT`; this fragment and the
15-base UMI are shown separately, not joined into an invented full reporter.

The local graph begins at source-prepared, sorted wells and represents two
symbolic well classes to make plate pooling explicit. It does not invent
experimental well IDs or barcode bases. PCR1 shows the inferred Actin reporter tract. Later product geometries remain
partially assigned. Plate/well identity semantics are distinguished from antibody
identity and the UMI; the source's bulk RNA reads are not a second scID output.

## Scope and lineage

The Transparent Methods explicitly reuses downstream barcoding sequences from
ID-seq (van Buggenum et al., 2018) and cites van Buggenum et al. (2016) for
antibody–DNA conjugation. The published ID-seq Methods and Supplementary Note 1
describe the reporter design. Supplementary Data 3 gives its reagent sequences.
The `Production_barcode_template` sheet row FLD0001 contains the same Actin
identifier and both scID-seq PCR1 binding sites. It supports the inferred
Actin template and product drawn in the amplification step. The predecessor
`well_barcode` sheet confirms a shared reverse anchor with well-specific tails.
The `plate_barcode_adapter` sheet gives plate primer choices. Exact sample-to-primer
assignments and run settings remain open. The ID-seq two-PCR protocol is distinct
from the scID-seq three-PCR protocol. [Published ID-seq](https://doi.org/10.1038/s41467-018-04761-0)

The 2016 conjugation original describes tetrazine-functionalized antibody and
TCO-functionalized dsDNA, disulfide release, and conjugation conditions. It is the
upstream method for conjugation. The scID-seq Transparent Methods supplies its own
4-hour incubation and the downstream NGS preparation. [Conjugation original](https://doi.org/10.1038/srep22675)

## Public preparation view, 2026-10-30

The public representation is explicitly **illustrative_example**: two invented symbolic well classes illustrate the source per-well procedure and all-material per-plate pooling. They are not two experimental cell identities or a claim of96occupied wells. The source96wellplate capacity is stated separately. Input cells are already fixed, immunostained and sorted; manufacture/staining of the antibody reporters remains an explicit preparation boundary. Source Actinbarcode1 and UMI15 are separate identity fragments, not an assembled full reporter. DTT is a molecular contribution in the actual1uL releasebuffer under7uL Vaporlock. PCR1adds4uL enzyme/dNTP/buffer/primer mix; PCR2adds1uL buffer/forward/wellreverse mix and uses enzyme/nucleotide carryover. These component ports do not mean fresh independent additions at PCR2. PCR3after two purifications receives a fresh supply interface with enzyme identity/formulation unassigned in the inspected20uL recipe, rather than presumed PCR1enzyme carryover. Final agarose/BioAnalyzer material, retained library, loading aliquot and untransferred stock remain distinct.

NextSeq500 alone does not assign a readlength, acquired indexmask, sequencing-primer landing or complete well/plate barcode position. Exact experimental well and plate primer assignments remain unassembled; the known local amplification primers remain source-exact. No bulk RNA/ChIP validation library is used as an extra scID output.



Three selected published originals: mainPMC6249387 ResultsUMI/workflow; TransparentMethodsmmc1 text135–185 with actualPDFp12; TableS1mmc2 originalZIP/XML headers/Actinrow3. No predecessor original or bulkRNA/ChIP recipe adopted.

Source investigation closed before implementation; mandatory scrapers ran during the
read-only preflight. Literal curator source inventories include the stated technical
slot/pair counts, not graph-enumerated automatic coverage. Normal gates, source
transcription, physical-fate checks and full workflow rendering pass with unresolved
chemistry visible. No sequence-exact final product, assay performance, full independent
source audit or accepted missing-information claim is asserted.

## Inherited well and plate primer contacts

The defining scID-seq methods use the ID-seq barcoding orders. The ordered
well primers share a fixed tail and a 10-base variable interval, and the
ordered plate primers share a fixed 19-base terminal contact with the
copied PCR2 tail. The schematic carries the inferred Actin PCR2 product
through pooling and cleanup into PCR3, showing both contacts and the
six-base plate index interval. The study's approximate 185 bp QC
expectation applies to the prepared pool. Since the 2026-12-20 unresolved-primer round the
schematic draws representative ordered members verbatim from that workbook
(🟡 representative choice; the scID-seq source states that the barcoding used the
same sequences as ID-seq, Transparent Methods lines 162–175): illustrative well a
uses `ID-seq_well_barcode_151`
(`GACGTGTGCTCTTCCGATCACGCGACTCTTCGCTTATCTGTTGACTGAT`), well b uses
`ID-seq_well_barcode_152` and the plate uses `ID-seq_plate_barcode_25`
(`CAAGCAGAAGACGGCATACGAGATATCAGTGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC`). The study
does not print which well or plate member each cell received. The PCR3 recipe
names neither its polymerase nor its buffer.
[Published ID-seq and Supplementary Data 3](https://doi.org/10.1038/s41467-018-04761-0)

In each illustrative well, the polymerase and remaining nucleotides
from the first PCR now enter well barcoding from that well’s existing
reaction mixture. The second PCR adds the source primer/buffer mix.
Both primer contacts are drawn on the representative PCR1 product, with
the reverse contact supplied by that well's representative ID-seq well primer.
