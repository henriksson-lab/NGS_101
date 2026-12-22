# iSeq — separate mouse brain RNA library inputs

Cattenoz et al., *Transcriptome-wide identification of A > I RNA editing sites by inosine specific cleavage*, [RNA 19, 257–270 (2013)](https://doi.org/10.1261/rna.036202.112).

## Library handoff

The [published Methods, p. 266](https://rnajournal.cshlp.org/content/19/2/257.full.pdf#page=10) describe two library inputs from one mouse brain total-RNA preparation. The RNase T1-released fraction is collected as I-RNA. The remaining bead-bound RNA is eluted separately with formamide as B-RNA. Both are deprotected by heating. The I-RNA then receives TAP and PNK treatment before 200 ng enters the TruSeq Small RNA workflow (RS-200-0012). A separate 500 ng B-RNA aliquot enters the TruSeq RNA workflow (FC-122-1001), whose fragmentation step removes the original tagged 3′ end from the sequenced fragments. Both libraries were sequenced as paired-end 65-nt reads on Genome Analyzer IIx.

## Published size-selection discrepancy

The Results (p. 259) describe no fragmentation or size selection for the I-RNA library. The Methods (p. 266) explicitly name an AMPure selection for I-RNA inserts over 100 nt. The library handoff above uses the Methods for the RNA allocations and kit identities. The I-RNA size-selection history is unresolved. The B-RNA Results describe both fragmentation and size selection.

## Source limits

The [linked Supplemental Protocol](https://rnajournal.cshlp.org/content/suppl/2012/12/10/rna.036202.112.DC1) was recovered on 2026-12-20; see below. The study does not identify which manual revision GeneWorks followed or assign individual sample indexes. No reads were sampled.

## Historical kit follow-up

The November 2010 TruSeq Small RNA guide (15004197 Rev. A, pp. 3–5, 10–11 and 17–24) identifies RS-200-0012 as Indices A and specifies ligation of RA3 and RA5 to RNA before reverse transcription. The vendor oligo table identifies RA3 (15013207) and RA5 (15013205), so the kit-defined I-RNA ligation products retain the input RNA between those two adapters. RT and PCR follow after ligation, with the index supplied by an RPI primer. The article’s AMPure/size-selection discrepancy remains open and the kit’s own gel-selection protocol does not settle it. [Illumina TruSeq Small RNA 15004197 Rev. A](https://genome.med.harvard.edu/documents/illumina/TruSeq_SmallRNA_SamplePrep_Guide_15004197_A.pdf) · [Illumina TruSeq Small RNA oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm)

- RA5 ordered bases, 5′→3′. `{{= illumina.TRUSEQ_SMALL_RNA_RA5.replace('T', 'U') }}`
- RA3 ordered bases, 5′→3′. `{{= illumina.TRUSEQ_SMALL_RNA_RA3 }}`

The contemporaneous TruSeq RNA guide (15008136 Rev. A, pp. 36–38, 44–51 and 55–64), linked from Illumina’s FC-122-1001 support record, shows a distinct B-RNA library route. Fragmentation precedes cDNA synthesis. The kit places indexed adapters on dA-tailed double-stranded cDNA before PCR. The kit inventory identifies the index adapter family as AR001–AR012. GeneWorks’ exact B-RNA input workup and index assignment remain unresolved. [Illumina TruSeq RNA 15008136 Rev. A](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqrna/truseq_rna_sampleprep_guide_15008136_a.pdf)

## Private molecular schematic

The graph starts with the published 30 µg mouse brain RNA input and traces separate material outputs from RNase T1 cleavage. The released I-RNA receives TAP and PNK before RA3 and RA5 ligation, RTP copying and RP1/RPI amplification. A distinct aliquot of the bead-retained B-RNA receives the TruSeq RNA fragmentation, duplex cDNA synthesis, end preparation and indexed ligation workflow. The B-RNA adapter family is assigned from the named kit documentation. Its selected duplex and exact junction remain open.

The two outputs end at the published paired 65-nt acquisition. Index acquisition, actual library PCR binding geometry and exact physical size-selection paths are unresolved. The publication gate requires the detailed Supplemental Protocol and resolution of the conflicting I-RNA size-selection descriptions.

The B-RNA end-preparation panels distinguish the kit’s blunt, 5′-phosphorylated
cDNA from its dA-tailed product. The ligation panel also shows the kit-defined
single 3′ dT on the adapter facing a substrate 3′ dA. These features come from
the end-repair control description and the adenylation section of guide 15008136
Rev. A. The exact AR member used by GeneWorks and the complete sealed construct
remain open. The I-RNA ligation uses a separate kit and reaction path.
[Illumina TruSeq RNA guide, Rev. A, p. 25](https://www.umassmed.edu/contentassets/7fa7f68e898e48bea56b6d58d839db50/truseq_rna_sampleprep_guide_15008136_a.pdf#page=25)

### Recovery of released I-RNA

The published Results (p. 258, The iSeq protocol) describe precipitation of the collected RNase T1 products. The Methods (p. 266, Preparation of the I-RNA and B-RNA) describe heating to remove glyoxal before TAP and PNK treatment. The private scheme carries the recovered I-RNA pellet into this treatment series and identifies terminal inosine in the representative RNA class. Detailed precipitation conditions and the divergent I-RNA size-selection descriptions remain open.

Illumina TruSeq Small RNA guide 15004197 Rev. A, p. 21, places RTP
annealing after both adapter ligations and before reverse transcriptase is
added. The private preparation now shows the RTP 3′ contact on RA3 and
its unpaired 5′ leader. Extension uses the primer already on that
representative template. The same paper's published PE65 layout applies;
the exact selected indexes and disputed I-RNA size selection remain open.

[Period Illumina guide](https://doczz.net/doc/6532724/truseq-small-rna-sample-preparation-guide)

Published Figure 1 separates RNA terminal oxidation from attachment of
biotin-11. The graph now follows the oxidized terminal ribose into
labeling and shows the biotin-bearing RNA before glyoxal treatment.
The named Supplemental Protocol remains necessary for the reagent-level
preparation. The original article still gives incompatible accounts of
I-RNA size selection in Results p. 259 and Methods p. 266. The
publisher Supplemental Material route did not yield a readable
attachment during this pass. No reads were sampled.

[Published Figure 1](https://rnajournal.cshlp.org/content/19/2/257/F1.expansion.html)


The Methods on page 266 submit the two libraries independently to Genome Analyzer IIx. The sequencing steps now retain their separate preparation states and paired 65-nt acquisition. The exact Supplemental Protocol remained inaccessible through the PMC article page and publisher supplement route. The conflicting I-RNA size-selection descriptions stay open.

For the B-RNA library, the period TruSeq RNA guide supplies the
enrichment oligos in one PCR Primer Cocktail. The graph gives both oligo
roles that common stock and carries the separate PCR Master Mix into
the same reaction. The individual oligo orders and their occupied sites
on the selected library remain unresolved.

[Illumina TruSeq RNA Sample Preparation Guide Rev. A, Enrich DNA Fragments](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseqrna/truseq_rna_sampleprep_guide_15008136_a.pdf)

## Locating the released end

The two 65-base mates are aligned together. The I-RNA pair locates the released RNA’s 3′ end, where a G call opposite reference A is candidate evidence of inosine. The B-RNA library is made separately from the retained fraction and supplies coverage and background information. The cited detailed Supplemental Protocol remains inaccessible. [Published library preparation and sequence analysis](https://rnajournal.cshlp.org/content/19/2/257.full.html)

## (2026-12-20) recovered source: Supplemental Protocol and VOR PDF

Recovered by browser download: the version-of-record PDF
(`RNA-2013-Cattenoz-257-70.pdf`) and the supplemental material
(`SuppMaterialREV.pdf`, `Supp_Tab3REV.xls`) from
[the publisher supplement record](https://rnajournal.cshlp.org/content/19/2/257/suppl/DC1).
The oligo scraper finds only the Supplemental Table 8 qPCR primers and one example
read; there are no library oligos in either file.

Supplemental Protocol, “Detailed protocol for the extraction of inosine-containing
RNA species followed by high-throughput sequencing”:

- 🟢 Oxidation: “Mix 30ug of RNA … with 75µL of 0.5M Na-acetate and 75µL of 50mM
  sodium periodate”, 90 min at room temperature in the dark.
- 🟢 Labeling: “Add 75µL of 40mM (~10mg/mL) biotin-hydrazide (Sigma B7639)”, 4 h.
- 🟢 Glyoxal: RNA with Na-phosphate pH 7, DMSO and 40% glyoxal, 45 min at 37 °C,
  then 1 M sodium borate and ethanol precipitation.
- 🟢 Capture: Dynabeads M-270 (Invitrogen #653-05) in Tris-borate.
- 🟢 Release: “Add 3µL of RNAseT1 (Ambion #AM2280)… Collect the supernatant (this
  is the I-RNA)”, MinElute column cleanup.
- 🟢 B-RNA: beads in “95% formamide and 10mM EDTA”, heated at 65 °C, “Collect the
  beads eluate (this is the B-RNA)”.
- 🟢 Glyoxal removal for both fractions: sodium phosphate pH 7.0 and DMSO,
  “3hrs at 65˚C”.
- 🟢 “the cleavage of the inosine by RNAse T1 leave a phosphorylated 3’end. It is
  important to treat the RNA from the supernatant with PNK … in order to be able
  to ligate adapters”. The page now draws the released I-RNA with a 3′ phosphate.
- 🟢 TAP (Epicentre #T19050), then “T4 polynucleotide kinase (NEB #M0201S)” in
  5X T4 DNA ligase buffer that “needs to contain ATP”. 🟡 With ATP, PNK also
  phosphorylates the 5′ end, so the repaired I-RNA is drawn 5′-phosphorylated
  with a 3′ hydroxyl, ready for RA3 and RA5 ligation.
- 🟢 The bead RNAs “contain a biotin and are oxidized on their 3’end which
  completely prevent a consecutive ligation of adapters … I suggest to reverse
  transcribe them with random hexamer”. This is consistent with the TruSeq RNA
  route the Methods name for B-RNA.
- 🟢 The protocol stops at “The I-RNA is ready for deep sequencing.” It has no
  adapter, index, PCR or size-selection step.

VOR PDF: confirms the existing reading of Results p. 259 (“The I-RNA was sequenced
without fragmentation or size selection”) and Methods p. 266 (AMPure “to select
for inserts >100 nt”). 🟡 The Results say I-RNA was “eluted and precipitated”;
the Supplemental Protocol recovers it on MinElute columns. The graph keeps one
recovery step and names both.

Model changes: reagent identities from the Supplemental Protocol, 3′ phosphate on
released I-RNA, PNK end states, Supplemental Protocol source item now accounted
for, RPI index drawn as a fixed six-base placeholder (vendor table) and an explicit
PCR-primer exception for the B-RNA primer cocktail.

Still open: the I-RNA size-selection discrepancy (the only remaining graph
publication gate), the selected RPI and AR indexes, the PPC oligo orders, and
the page layout. The readout audit reports no visible final library with known
ends, and the readout table currently comes before the workflow.

## Size-selection discrepancy coverage — 2026-12-21

The Results (p. 259, no size selection) and Methods (p. 266, AMPure selection for inserts over 100 nt) disagree. This is a published discrepancy. It is declared on the I-RNA selection step and shown on the page, and the source item is now counted as covered. The page now carries the three remaining items (2026-12-21 rebuild).

- 🟡 B-RNA: a forked TruSeq indexed adapter (universal strand with a 3′ T over a 12-base stem, indexed strand with a six-base index and the P7 arm) is ligated to the dA-tailed cDNA. The PCR Primer Cocktail oligo orders are not printed in guide 15008136 Rev. A. The cocktail is drawn as the terminal 20-base P5 and 21-base P7 primer pair that anneals to the adapter ends, labelled inferred. The AR member and its index are not assigned.
- 🟡 Readout: both libraries are drawn from their final constructs after the workflows, with primer sites located by computation. B-RNA: TruSeq Read 1 and Read 2. I-RNA: the vendor Small RNA sequencing primer for Read 1 (inferred; not printed in the guides on disk).
- 🔴 Read 2 of the I-RNA run: the Methods report paired 65-nt reads but name no Read 2 primer, and the Small RNA guides print none. Neither the TruSeq nor the PE Read 2 primer matches the RA3 end (checked by computation). The RPIx 3′ arm is drawn as a labelled candidate and the Read 2 role is declared unassigned.
