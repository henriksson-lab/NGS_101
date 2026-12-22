# Linking T-cell receptor sequence to functional phenotype at the single-cell level

Defining publication: https://doi.org/10.1038/nbt.2938.

## Molecular distinction and scope

🟢 A sorted single T cell is assayed for TCRα/TCRβ and cytokine/transcription-factor transcripts. Separate amplicons are associated computationally through a common plate–row–column cell identity; they are not covalently fused. Source is the published study's final accepted manuscript in PMC and the publisher's published supplement. This is a bounded source pass, not a completed disclosure audit.

## Sources inspected

- Defining article, Online Methods: amplification reactions, primer design and sequencing analysis (XML text lines112–133).
- Published supplementary PDF MOESM24: SupplementaryFigure1 and its caption; rendered original page1 independently checked against the text layer. SupplementaryTables1/3 are present, including appended OCR, but their full pools were not transcribed or validated here.
- Article links Corrigendum PMC5800857 (2015,33:210; PMID25658286). Direct PMC retrieval returned a browser challenge. Its applicability remains unresolved; no claim that the correction leaves chemistry unchanged.

## Reaction and identities

🟢 OneStep RT-PCR (Qiagen) first reverse-transcribes at50°C30min and amplifies the multiplex TCR/phenotype panel25cycles. Two separate1µl aliquots enter TCR nestedPCR25cycles or phenotype nestedPCR35cycles (HotStarTaq). Oneµl of each nested reaction enters the corresponding barcodingPCR36cycles. The model keeps transferred and untransferred material distinct; the source does not specify the remainder's disposal.

🟢 The5′ barcoding primer carries plate5 and row5 components; the3′ primer carries column5. All three together identify the original cell. They are neither UMIs nor sequencer sample indices. The model draws these as separate components, never as a fictitious contiguous strand. Tumor/colon combinedα/β TCRPCR is the represented branch; the separateα/β variant is deferred.

🟢 PCR products are combined in equal volumes, run on1.2%agarose, and350–380bp gel material is extracted using QIAquick. MiSeq paired-end sequencing is reported. Run-cycle allocation and complete primer landing remain unassembled.

## Source literals and discrepancies

🟢 Common5′ handle: `CCAGGGTTTTCCCAGTCACGAC` (22bases). Phenotype3′ handle: `AGCGGATAACAATTTCACACAGGA`. Model transcription tests read the published supplement.

The main manuscript calls the former a23-base common sequence, whereas its printed literal and rendered SupplementaryFigure1 contain22bases. This model retains the literal; no additional base is invented. Main Methods also describes Cα as threefold excess while the paired numeric concentrations point in the opposite direction (0.15µM versus0.5µM respectively); that quantitative ratio remains unassigned. These are source-text discrepancies pending the linked corrigendum, not silently repaired publication values. The private preview repeats the notices.

## Deferrals and lineage

Full study-specific primer panels, barcode whitelist transcription, complete final strands/read primers, linked corrigendum and the article's cited three-reaction predecessor remain follow-up targets. Unknowns are unassembled, not confirmed absent. Source supports conceptual nested RT-PCR ancestry, but no exact predecessor component import is authorized in this pass.

## Completion and verification

Private incomplete source-local graph. Required source inventory explicitly retains unassembled full-strand chemistry; a valid local reaction contract does not establish source-review completion. Mandatory primer scraper was run against fetched sources and relevant hits checked in originals. No two-reader missing-information pass has been completed.

## Unlinked-page adjudication: correction and preparation holds retained

The bounded read-only pass on 30 October 2026 revisited the existing associated
accepted manuscript, Online Methods 112–133, and the existing published
supplement's identity/Figure 1 location. The image-only figure and complete
Tables 1–3 were not newly transcribed from OCR. Prior source-render checks stay
scoped as prior checks. No new original or source retry was performed.

The linked Corrigendum (PMC5800857, PMID25658286) remains unread after the
previously recorded direct PMC request returned a browser challenge. Its
applicability is unresolved; this pass neither retries it nor classifies it as
irrelevant or harmless. The main's common-handle length and combined-TCR
primer-ratio discrepancies remain explicit pending that source check.

The actual normal graph gate still reports the unaccounted authoritative source
item `unassembled_source`. Its primer-pool/intermediate/final-strand obligations
are retained. The actual third PCR contains both barcoding-primer classes and
Illumina paired-end primers at 0.5 µM each. Those source-positive primer
contributions must not be hidden by a generic two-primer reaction or supplied
from an assumed modern kit. The source's prepared OneStep reaction also needs
faithful copresent enzyme/nucleotide/buffer provenance without invented doses
or packaging.

Independent sorted-cell wells produce their own TCR and phenotype products
with plate, row and column identities. The equal-volume final pool must
represent actual independently prepared well contributions, not clone one
cell's completed products. Existing separate 1 µl transfers and unresolved
stock remainders should be preserved. Whole target molecules and acquired read
cycles remain unassembled. No covalent TCR–phenotype fusion or UMI is implied.

The model and private page remain unchanged. The unresolved linked correction
and required source/model scope prevent promotion in this bounded pass; this
is not an accepted missing-information claim.

The third PCR now shows the two common-handle contacts on a representative nested phenotyping duplex. The TCR branch uses the same forward contact and a regional Cα/Cβ contact. These views show the ends carried by the separate nested products through the physical aliquots before barcoding. Full primer tails, selected well indexes, and the native TCR reverse register remain open.

## Corrigendum and third-PCR primer inventory

The linked 2015 corrigendum was recovered. It corrects the
first-reaction V-region primer concentration to 0.06 µM per
primer. The nested TCR reaction retains the 0.6 µM reported
separately in Online Methods. The correction leaves the printed
handle-length and combined Cα/Cβ concentration discrepancies open.
Both third reactions now declare the two printed Supplementary Table 3
paired-end primers alongside their distinct barcoding primers. The
native landing sites, barcode members and acquisition remain open.
No reads were sampled.
[Corrigendum](https://pmc.ncbi.nlm.nih.gov/articles/PMC5800857/)

The GATA3 row of Supplementary Table 2 gives both first-round
phenotype primer orders. A selected GATA3 duplex shows their
derived terminal sequences and a symbolic interior. The phenotype
aliquot carries this duplex into the nested reaction. The native
first-round contact geometry, nested binding registers, full
primer panel and final sequencing primer sites remain open.

The published Online Methods combine equal volumes from the final TCR and phenotype PCRs before the 350–380 bp gel selection. The graph now draws separate contributions from the two post-PCR stocks. The source does not assign individual transfer volumes or the disposition of any untransferred material.

## Paired reads and submitted sequences

The published analysis combines overlapping mates, assigns each assembled
amplicon to a well by its plate, row and column tags, and then builds TCR
consensus sequences or scores phenotype transcript matches. These are
separate products linked by the well identity. The official GenBank
summary for KM004027 identifies a partial human TCR beta mRNA from one
clone. This submitted sequence record leaves acquisition layout open.
The earlier article cited as reference 13 was reachable as a bibliographic
JATS with abstract. The final PDF request returned HTTP 403, leaving its
relevant library Methods pending.
[Defining article](https://doi.org/10.1038/nbt.2938) ·
[GenBank record](https://www.ncbi.nlm.nih.gov/nuccore/KM004027) ·
[Cited reference 13](https://doi.org/10.1073/pnas.1311861110)

## Representative assembly through all three PCRs (2026-12-20)

Sources read for this pass: Online Methods lines 124–128; Supplementary Table 1
(rendered page 9, checked against the image), Supplementary Table 3 and
Supplementary Figure 1 (rendered pages 10 and 1); the GATA3 row of
Supplementary Table 2. The corrigendum text is now on disk.

🟢 Representative TCRα primers: TRAV12.2 reaction 1 `{{= chem.TRAV12_2_FIRST }}`,
TRAV12 reaction 2 `{{= chem.TRAV12_NESTED }}`, TRAC reaction 1
`{{= chem.TRAC_FIRST }}`, TRAC reaction 2 `{{= chem.TRAC_NESTED }}` and the
Cα column-primer contact `{{= chem.TCRA_COLUMN_CONTACT }}`. GATA3 reaction 2
primers: `{{= chem.GATA3_NESTED[0] }}` and `{{= chem.GATA3_NESTED[1] }}`.

🟡 The three TRAC primers lie on the same strand and overlap one another.
Each one extends further into the transcript than the one before. The nested
primer adds `{{= chem.TRAC_NESTED_EXTENSION }}`, and the column contact adds
`{{= chem.TRAC_COLUMN_EXTENSION }}`. Together they give the antisense
interval `{{= chem.TRAC_COMPOSITE }}`. `chem.nested_overlap` computes this
and fails if any primer does not overlap the one before it. The TRBC primers
nest the same way and give `{{= chem.TRBC_COMPOSITE }}`. This fixes the
register of the TRAC contacts in every reaction. The model now draws one
TRAV12-2 TCRα product and one GATA3 product through all stages: TRAC-primed
first-strand cDNA, the first multiplex PCR, nested PCR (exact geometry), the
barcoding PCR (exact geometry, with plate/row and column primer families and
PEprimer1/2) and the equal-volume pool. The V-region and GATA3 nested primers
bind inside the first amplicon by design. Their distances from the outer
primers are not reported, so those intervals stay symbolic. The other panel
members follow the same route and are not drawn.

The handle-length and Cα:Cβ ratio discrepancies are now declared on the page as
source discrepancies.

## Open: delegated reference 13

The Online Methods say the three nested PCRs were done "as described" in
reference 13 (Han et al., PNAS 2013; DOI 10.1073/pnas.1311861110; PMC3740842).
That paper's procedure is a delegated procedural original and has not been
read. It was retried on 2026-12-20. It is not in the PMC Cloud bucket. The
Europe PMC full-text service returned HTTP 500, and both the PNAS PDF and the
Europe PMC PDF returned browser challenges. The PMC host was in fetcher
cool-down and was not retried. The graph keeps it as the source item
`reference13_delegated_method`, so the protocol stays unpublishable until
someone reads it, for example by downloading it in an interactive browser.
This is not an absence finding.

## Corrected publisher PDF, 2026-12-20 (user-supplied)

The user supplied the Nature Biotechnology PDF (`user_han_nbt.2938.pdf`,
the version corrected after print on 14 January 2015) and MOESM24, which is
byte-identical to the copy already read. 🟢 Its Online Methods give the same
three-PCR procedure, primer concentrations, cycle programs, barcode design
and Cα:Cβ wording as the version the model follows. The first-reaction
V-primer concentration reads 0.06 µM, and the erratum on the last page states
that 0.6 µM was printed originally. That correction is now declared as a
published discrepancy. The Methods still say the three nested PCRs were done
"as described" in reference 13, so this delivery does not discharge
`reference13_delegated_method`. Still needed: Han et al., PNAS 2013,
[10.1073/pnas.1311861110](https://doi.org/10.1073/pnas.1311861110)
(PMC3740842). The PMC Cloud route again returned no file on 2026-12-20.

## Reference 13 retrieval, 2026-12-21

The publisher-version PMC article page for reference 13 (PMC3740842) was
read. Its Methods give no PCR detail. They say the three nested PCRs follow
its own reference 24 and that the full method is in SI Methods
(`1311861110_pnas.201311861SI.pdf`). PMC served that file through its download
gate and then a reCAPTCHA, and pnas.org returned HTTP 403. Tables S1–S4
(`st01`–`st04.docx`) were blocked in the same way. SI Methods is still
unread, so `reference13_delegated_method` stays open and the protocol stays
disabled.

## Reference 13 SI Methods read, 22 December 2026

The user supplied the Han et al. 2013 PNAS SI (`user_pnas.201311861si.pdf`). Its SI Methods, *TCR Sequencing*, describe the three-nested-PCR scheme that the defining Online Methods cite "as described13":

1. One-step RT and multiplex preamplification (Qiagen) with V- and C-region primers.
2. A nested V/C PCR with HotStarTaq on an aliquot. Its V primers carry a common 23-base 5′ sequence.
3. A third PCR on an aliquot, using the common primer and a third nested C primer (HiFi HotStar), then ExoSAP and Sanger sequencing from both ends.

The 2013 TCRβ primers are delegated to Su et al. 2013 (Immunity 38:373). TCRδ primers are in the 2013 Table S4.

🟢 The 2014 study prints its own primers for all three reactions: MOESM24 Supplementary Table 1 covers the first two PCRs and Table 3 the column barcoding primers. Its Online Methods give its own concentrations and cycling. The 2014 third reaction is the plate/row/column barcoding PCR read on a MiSeq; it replaces the 2013 common-tail PCR and Sanger readout. Reference 13 therefore supplies only the inherited reaction scheme, which the model already follows. Su et al. 2013 and the 2013 Tables S1–S4 are outside the procedural scope of the modelled route. The `reference13_delegated_method` hold is covered.
