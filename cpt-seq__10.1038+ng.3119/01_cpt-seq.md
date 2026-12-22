# CPT-seq: preserve fragment association until physical compartmentalization

Amini et al. (2014), *Haplotype-resolved whole-genome sequencing by contiguity-preserving transposition and combinatorial indexing*, [defining article](https://doi.org/10.1038/ng.3119).

This model follows a representative transposition-well and physical-well route. The historical PCR primers now have source-supported binding sites on that reference. The December 2026 hold review below discharged the remaining graph holds; the custom instrument program stays unassigned on the page.

## Three originals inspected

- Associated accepted manuscript `ng.3119_PMC4409979.xml.txt`: identity/manuscript flag; Results54–66; Methods104–130 covering input DNA, transposome assembly, transposition/EDTA, dilution/SDS, PCR and acquisition. It is not the final published article PDF.
- Publisher Supplemental Material `ng.3119_41588_2014_BFng3119_MOESM1_ESM.pdf`: correction notice; Figures1–4 captions; original Figures3–4 rendered and inspected on PDFpp4–5, including the molecular connector/index layout and reported cycle order.
- Corrected publisher Table4 workbook `ng.3119_41588_2014_BFng3119_MOESM2_ESM.xlsx`: both sheets, including the correction notice and every transferred oligo, run primer and phosphorylated ME complement.

The mandatory complete-bundle scraper was run with `--all`; all24 workbook oligos were checked against their original rows. Its24 matches are source transcriptions, not proof of transposition or PCR. The gated NIHMS Word supplement was not read or declared equivalent to the publisher documents. Investigation stopped at three originals; cited sources and historical kit originals were not followed.

## Correction and apparent connector difference

🟢 Both publisher supplement files carry a20May2015 notice: the first five rows of Supplementary Table4 were originally missing and are restored. The model uses that corrected workbook, not a truncated historical table.

The rendered Figure3 connectorA reads `TCGTCGGCAGCGTCTGCACCC` (ending `TGCACCC`; an earlier reading of `TCCACCC` was a misreading, corrected 2026-12-20 at 600 dpi), whereas the corrected Table4 oligos use `TCCACGC`. The model uses the complete workbook oligos. This apparent graphic-letter difference remains unadjudicated; no claim about the oligos actually manufactured follows. Both locations are identified on the schematic page and declared as a published discrepancy. Do not silently replace the workbook sequence with a diagram reading.

## Source-qualified route

1. 🟢 Anneal each indexed transferred oligo with phosphorylated19nt pMENTS. Load the source EZ-Tn5 stock and combine the8 P5-side and12 P7-side stocks into96 combinations. This does not establish an exact dimer-composition distribution.
2. 🟢 Transpose1ng HMW human DNA per20µL reaction with2.5pmol transposome,55°C10min. Add an equal volume of40mM EDTA,37°C15min. Bound transposase operationally preserves fragment association; EDTA quenching is not modelled as SDS-like protein removal.
3. 🟢 Pool indexed transposition reactions, dilute the25pg/µL pool to1pg/µL in TE, and distribute10pg into each physical well. The source starts with96 transposition combinations and uses96 physical wells. These define possible compartment codes, not an assertion that every code contains one unique molecule or has equal yield.
4. 🟢 Add SDS **after** physical allocation,55°C15min, to dissociate transposase-associated complexes. The source adds i7 PCR primer and BSA before this step; the i7 oligo also acts as a nonspecific surface blocker. Protein-held contiguity is not an unbroken covalent DNA backbone, and no source-specific fragment-size distribution is predicted here.
5. 🟢 Add historical Nextera i5 primer and PCR master mix. Initial extension72°C3min;98°C30s;20cycles98°C10s/63°C30s/72°C3min. The second indexing tier identifies physical compartments. The separate December 2026 follow-up below models an exact historical FC-121-1012 primer pair on the representative extended template. Same-end amplification outcomes remain open.
6. 🟢 Pool50µL per physical-well reaction, purify on the named Zymo500 column, wash twice and elute2mL; assess library quality. Only actual column flowthrough and washes are discarded.

🟡 `ContiguityState` records association before SDS and dissociation afterward. It does not specify a covalent join between independently drawn fragments, simulate the number of cut sites, calculate collision rates or predict survival. The precursor/well populations are symbolic representatives of the source's repeated operations, not fabricated experimental well identities.

## Corrected Table4 oligos

The model imports canonical shared sequence parts only where the workbook itself matches them. It owns the source-specific connectors, extended mosaic ends and index families locally. A1–A8 correspond to source `P5_i5_1–8_Universal_Connector_A_C15_ME`; B1–B12 correspond to `P7_i7_1–12_Universal_Connector_B_D15_ME`. pMENTS has5′ phosphate; no extra modification is printed on the transferred strands or run primers.

| Source oligo | Sequence5′→3′ |
|---|---|
| A1 | {{= cpt.transposon('A', cpt.T5[0]).top() }} |
| A2 | {{= cpt.transposon('A', cpt.T5[1]).top() }} |
| A3 | {{= cpt.transposon('A', cpt.T5[2]).top() }} |
| A4 | {{= cpt.transposon('A', cpt.T5[3]).top() }} |
| A5 | {{= cpt.transposon('A', cpt.T5[4]).top() }} |
| A6 | {{= cpt.transposon('A', cpt.T5[5]).top() }} |
| A7 | {{= cpt.transposon('A', cpt.T5[6]).top() }} |
| A8 | {{= cpt.transposon('A', cpt.T5[7]).top() }} |
| B1 | {{= cpt.transposon('B', cpt.T7[0]).top() }} |
| B2 | {{= cpt.transposon('B', cpt.T7[1]).top() }} |
| B3 | {{= cpt.transposon('B', cpt.T7[2]).top() }} |
| B4 | {{= cpt.transposon('B', cpt.T7[3]).top() }} |
| B5 | {{= cpt.transposon('B', cpt.T7[4]).top() }} |
| B6 | {{= cpt.transposon('B', cpt.T7[5]).top() }} |
| B7 | {{= cpt.transposon('B', cpt.T7[6]).top() }} |
| B8 | {{= cpt.transposon('B', cpt.T7[7]).top() }} |
| B9 | {{= cpt.transposon('B', cpt.T7[8]).top() }} |
| B10 | {{= cpt.transposon('B', cpt.T7[9]).top() }} |
| B11 | {{= cpt.transposon('B', cpt.T7[10]).top() }} |
| B12 | {{= cpt.transposon('B', cpt.T7[11]).top() }} |
| pMENTS | 5Phos/{{= cpt.nx.ME_RC }} |
| Read1 | {{= cpt.EXTENDED_A }} |
| Read2 | {{= cpt.EXTENDED_B }} |
| Index1 | {{= cpt.revcomp(cpt.EXTENDED_B) }} |

Four separate `linked_read_barcode` components share one group: transpositionT5/T7 and PCRP5/P7. They encode virtual/physical compartment provenance, not UMIs or four independent biological samples. The endpoint uses A1/B1 transposons and one illustrative N501/N701 physical-well primer pair. No experimental well is assigned.

## Acquisition and the unresolved physical-cycle map

🟢 Corrected Figure4 reports Read1 cycles1–51; Index1 cycles52–67 (T7 eight, then PCRi7 eight); Index2 cycles68–83 (PCRi5 eight, then T5 eight); Read2 cycles84–134. The associated manuscript specifies HiSeq2000 PE51 and a custom recipe, with custom Read1, Read2 and Index1 primers from Table4.

🟡 Figure3 and the workbook place universal connector sequence between the transposition and PCR index regions. A naive contiguous16-base walk from a single primer must not be labelled as both eight-base codes. How the source custom recipe handles those intervening connectors remains unassembled. No dark-cycle count, index2 primer or four-part cycle map is invented. The sequencing plan therefore records that acquisition limitation instead of claiming computed contiguous index spans. Physical molecular part order and reported acquisition-cycle order are separate facts.

## Lineage and remaining questions

The associated article cites Nextera/transposition predecessors Adey et al.2010 and Caruccio2011. This is limited support for the transposition approach, not evidence of equal source adapters, conditions or products. SCI-seq and later linked-read methods are not imported as parents merely because they also use combinatorial indexing.

Deferred: final published procedural applicability of the associated manuscript; historical FC-121-1012 primer members and exact PCR geometry; precise graphic/table connector comparison; custom recipe and physical-cycle mapping; quantitative cut/association/collision behavior; gated Word supplement identity/contents and linked-original review; independent reader. These are source/model tasks, not confirmed omissions.


## Public-page hold adjudication, 2026-10-30

**Hold: required molecular/physical-cycle scope remains unresolved.** The actual
normal graph still reports `authoritative source item
'historical_pcr_and_cycle_map' is not accounted for`. Its requiredness and
coverage are unchanged. A coarse preparation, exact local adapter pairing or
run-primer landing on the conditional A1/B1 reference does not satisfy that
obligation. No existing molecular result is promoted to a finished page.

The selected originals were: the associated NIHMS681868 manuscript
[PMC4409979](https://pmc.ncbi.nlm.nih.gov/articles/PMC4409979/),
`ng.3119_PMC4409979.xml(.txt)`, Methods104–130; publisher corrected
SupplementaryFigures `ng.3119_41588_2014_BFng3119_MOESM1_ESM.pdf`, original
Figures3/4 physicalPDFpp4–5; and publisher correctedTable4
`ng.3119_41588_2014_BFng3119_MOESM2_ESM.xlsx`, including originalZIP/XML
correction/header/restored rows. See external MANIFEST.tsv for exact URLs and
hashes. Accepted-manuscript and final procedural equivalence is not asserted.

The20May2015 correction notice states that the first five Table4rows were
originally missing and have been restored. Figure3 connectorA appears to end
`TCCACCC`; the corrected workbook rows print `TCCACGC`. The model uses the
workbook string and retains the unadjudicated graphic/workbook difference.
The notice about restored rows is not proof that this separate connector
difference was corrected or that an entire source version is equivalent.

Figure4 explicitly gives Read1cycles1–51, transposonT7cycles52–59, PCRi7
cycles60–67, PCRi5cycles68–75, transposonT5cycles76–83 and Read2cycles84–134.
That logical acquisition scheme does not by itself establish how the custom
physical recipe crosses the intervening connector sequences. Full historical
FC-121-1012PCR polymers, their applicability and complete intermediate/primer
geometry remain unassembled. Do not replace this with ordinary contiguous
16cycle indexing or an unreviewed newer Nextera recipe. These are open
component/model questions, not confirmed publication omissions.

An actual linked manuscript supplement,
[NIHMS681868 Figures and Tables DOC](https://pmc.ncbi.nlm.nih.gov/articles/instance/4409979/bin/NIHMS681868-supplement-Figures___Tables.doc),
is a manual retrieval-gate entry with no validated local body. Its identity
and content are unreviewed; the fetcher's “probably redundant” wording is not
source-equivalence evidence. It is not asserted to contain the desired PCR
polymers/custom recipe, and no fictional vendor disclosure document is added
for a desired value.

Additional source-backed model work remains if this hold is revisited. The20
transposons are loaded individually before making8×12combinations. Catalytic
Tn5 activity must come from the same actual loaded stock. Each transposition
contains20µL then receives20µLEDTA; the source pools selected20µL, leaving20µL
per well. PhysicalPCRwells contain200ngBSA and the same i7primer before SDS.
Each100µLPCR contributes selected50µL to the final pool, leaving50µL; other
co-present end products cannot be excluded by an intendedA/Breference. The
actual NPM components, BioAnalyzer material and source cluster/loading
stock boundaries also need explicit treatment. These observations do not
remove the required historical-primer/physical-cycle obligation.

Mandatory scrapers: `/tmp/unlinked-cpt7-scraper.log` and
`/tmp/unlinked-cpt7-scraper-all.log`; original Figures3/4 and workbook rows
were inspected. Thirty-one preflight checks passed; chemistry9steps,
4localpairingrelations,10unresolved,0contradictory. No code or graph gate
changed; tests were not repeated for this documentation-only adjudication.


## December 2026 follow-up on the PCR and readout

The final published Online Methods confirm the FC-121-1012 PCR index kit,
initial extension before indexed PCR, and the custom HiSeq 2000 recipe.
Illumina's 7 September 2012 customer letter lists the matching historical kit
primer strands and indexes on p. 3. The diagram uses N501/N701 as one example
and computes their landing on the A1/B1 extended template. N701 is shown in
primer-strand orientation. Oligonucleotide sequences © 2007-2012 Illumina, Inc.
All rights reserved. [Final article PDF](https://web.stanford.edu/class/gene211/pdfs/Amini-haplotype-resolved-whole-genome-nature-genetics-2014.pdf) · [Illumina September 2012 letter, p. 3](https://content.ilabsolutions.com/wp-content/uploads/2013/04/Illumina-adapter-Sequences.pdf#page=3)

The assembled reference has 21 connector bases between the i5-side index
parts and 27 between the i7-side parts. Supplementary Figure 4 defines the
reported logical index order. The original source-code archive's file inventory
and FASTQ Makefile describe downstream processing from per-partition inputs;
they add no physical index-cycle or primer-switch specification. Publication
remains blocked on that physical map. The gel, cluster loading and other
inventory follow-ups listed in the October adjudication remain open.

The catalogue entry is disabled pending resolution of the physical acquisition recipe and remaining required source review. The validated PCR geometry remains available in the private model.

## Library QC and supported read lengths

The final Online Methods describes High Sensitivity Bioanalyzer assessment after column purification. The graph allocates analytical material separately from the retained library stock. The sequencing plan records each 51-base genomic read and keeps the Figure 4 index windows visible as reported metadata. The Index 1 primer site is known, while the physical reads across both index windows still need the custom HiSeq recipe.

The article points to [BioProject PRJNA241346](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA241346) for per-partition FASTQ files for NA12878, NA12891 and NA12892. The paper describes these files after demultiplexing. Their partition assignments do not reconstruct how the instrument treated connector bases or switched primers. No public read subset was examined in this pass.

## Physical contributions to the two pools

The final Online Methods specify a 20 µL transposition reaction followed
by 20 µL EDTA, then transfer of 20 µL per well into the first pool. The
graph carries the selected portion forward while keeping the untransferred
20 µL represented. Tn5 and the transferred adapter ends are shown as
components of the same loaded transposome stock.

The second pool receives 50 µL per 100 µL PCR. The representative A/B
arrangement illustrates one product within that reaction mixture. The
aliquot can carry other co-present products forward, and the graph keeps
the untransferred PCR stock separate. The published physical cycle map
still requires the custom HiSeq recipe, and the linked NIHMS681868
Word supplement remains unread after the checked retrieval route
returned no inspectable document. No reads were sampled.
[Final online methods](https://web.stanford.edu/class/gene211/pdfs/Amini-haplotype-resolved-whole-genome-nature-genetics-2014.pdf#page=8)

Published Online Methods, Library preparation (PMC4409979 JATS line 126),
place column binding, two washes, and elution in that order. The graph
now follows the retained library through each operation and accounts for
the removed liquid before the eluted library is split for Bioanalyzer
assessment and sequencing.

🟢 The associated Methods specify initial dilution to 800 pM, paired volumes of library and NaOH, dilution with chilled HT1 and transfer into the cBot strip tube. The selected sequencing template follows this physical transfer while the historical cycle recipe remains unresolved.

### Checkpoint 3940 source follow-up

The clustering paragraph gives a final library concentration of 8 pM and a final custom Read 1 primer concentration of 0.5 µM. The graph carries both as source conditions on the transfer from the denatured strip-tube stock to the clustered flow cell. The physical connector/index cycle map still requires the custom HiSeq recipe. [Published Cluster generation and sequencing](https://pmc.ncbi.nlm.nih.gov/articles/PMC4409979/)

### Checkpoint 3980 source follow-up

The final Online Methods place 8% TBE gel quality assessment after formation of the individual transposome complexes. The graph now diverts an analytical aliquot before the representative working stock feeds tagmentation. The exact aliquot and custom sequencing/index cycle recipe remain open. [Final published Online Methods](https://web.stanford.edu/class/gene211/pdfs/Amini-haplotype-resolved-whole-genome-nature-genetics-2014.pdf)

The preloaded i7 primer, later i5 primer and master mix are all present before the 72 °C initial extension. The model keeps the same reaction inputs for indexing PCR. Their presence during the initial hold does not establish primer incorporation during that hold. The custom physical index-cycle mapping remains open. [Amini et al., Online Methods, PCR indexing](https://pmc.ncbi.nlm.nih.gov/articles/PMC4409979/)

### The six-read companion description

Adey et al. identify their GM12878 libraries as the same human libraries
used by Amini et al., with archive project PRJNA241346. The companion
supplement places dark cycles between transposase and PCR segments of
the numeric index and between PCR and transposase segments of the letter
index. This matches the component order in corrected Amini Figure 4.
The private view now distinguishes those documented positions from the
connector lengths computed on the selected molecule. The exact original
programmed durations and Index 2 primer remain open. No reads were sampled.
[Companion Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4248320/) ·
[Six-read companion supplement](https://genome.cshlp.org/content/suppl/2014/10/06/gr.178319.114.DC1/Supplemental_Material.pdf)

The matched NA12878 archive run SRR1554094 records one fixed 51-base
read in each direction on HiSeq 2000, consistent with the published
genomic read lengths. The index acquisition remains open.
[SRA run](https://www.ncbi.nlm.nih.gov/sra/SRR1554094)

### The Index 1 primer footprint

The private schematic now computes the two index positions along a
continuous extension from the published Index 1 primer on the selected
A1/B1 library. These positions are offsets from the primer's 3′ end.
Corrected Figure 4 reports the concatenated index bases and the companion
supplement identifies the intervening dark interval. The exact original
instrument program and Index 2 primer remain open.

A later SCI-seq implementation cites Amini for its custom sequencing
primers and reports 27 and 21 dark cycles in the two index reads. These
lengths agree with the connector spans computed for the CPT-seq
reference. Its NextSeq 500 run uses a different PCR-index width and
genomic read length. The 2014 HiSeq 2000 mask remains unassigned.
[WO2018018008A1, Library quantification and sequencing](https://patents.google.com/patent/WO2018018008A1/en)


## Hold review, 2026-12-20

Three graph holds were reviewed against the final published Online Methods, corrected Supplementary Figures 3–4, the companion Adey et al. supplement and the Illumina September 2012 index letter.

- 🟢 **Physical-well index pairs.** The final Methods use 8 i5 and 12 i7 PCR primers for 96 unique combinations. The companion supplement lists PCR A–H = `TAGATCGC … CTAAGCCT` and PCR 1–12 = `TAAGGCGA … GTAGAGGA`, which equal Nextera N501–N508 and N701–N712 (i7 in sample-sheet orientation). Each physical well carries one pair; N501/N701 is the representative well. Graph item `physical_well_index_pair` is covered as modelled by the indexed PCR.
- 🟡 **Index 2 priming.** The final Methods name custom primers for Read 1 (at clustering), Index 1 and Read 2 only. Corrected Figure 3 draws the Index 2 primer arrow over P5 reading into the P5 index. On a HiSeq 2000 with TruSeq v3 PE clustering, the forward-strand workflow primes the i5 read from the grafted flow-cell P5 oligo. The model declares that primer as inferred standard vendor chemistry (2026-12-20 rule). It reads PCR i5, then {{= cpt.index_connector_spans(cpt.final_reference())[1] }} connector bases, then T5, matching the Figure 4 order.
- 🟡 **Dark-cycle program.** Figure 4 gives logical cycles 52–67 and 68–83; the companion places dark cycles between the components of each index. Neither states programmed counts. The page shows the computed connector spans ({{= cpt.index_connector_spans(cpt.final_reference())[0] }} bases for Index 1, {{= cpt.index_connector_spans(cpt.final_reference())[1] }} for Index 2) and says that the original program is unassigned. Graph item `dark_cycle_program` is covered as excluded with that reason. This is not a confirmed-absence claim.
- The NIHMS681868 Word supplement is the accepted-manuscript version of the publisher supplements, which are read; it is set aside under the published-version-first rule.

The page now uses a connected workflow followed by the shared sequencing readout. Index read lengths are left unfixed in the read table.
