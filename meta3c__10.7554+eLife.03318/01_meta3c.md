# meta3C — research notes

## Citation and sources read

- 🟢 Marbouty M, Cournac A, Flot J-F, Marie-Nelly H, Mozziconacci J, Koszul R. Metagenomic chromosome conformation capture (meta3C) unveils the diversity of chromosome organization in microorganisms. *eLife* 2014;3:e03318. DOI `10.7554/eLife.03318` (published version; no preprint used).
- Original read: PMC4381813 JATS (`eLife.03318_PMC4381813.xml.txt`), with the eLife v1 XML checked for the same passages. Sections inspected in the 2026-10-17 capped pass: Results first meta3C paragraph (line 129) and no-enrichment statement (197); Materials and methods — bacterial library (356), yeast library (360–362), environmental library (364–366), Illumina sequencing (368–371), Table 1 (372–391), size selection/PCR/sequencing (393), processing of PE reads (395–397); river assembly read length (423). Table 2 (lines 427–446) lists PCR primers for Southern-blot probes of the PFGE experiment, not library oligos.
- The oligo scraper was run on the source bundle; its MM70/MM71/MM76/MM77 hits were checked against Table 1.

## Construct path

🟢 Mixed microbial cells are cross-linked with formaldehyde before lysis. The three libraries use different restriction enzymes: the bacterial mix HpaII (`C^CGG`, NEBuffer 1, 3 h 37 °C), the yeast mix DpnII (`G^ATC`, 3 h plus overnight with fresh enzyme) and the enriched river sediment HaeIII (`GG^CC`). Digested chromatin is diluted into 8 ml ligation buffer and ligated with T4 DNA ligase (16 °C, 4 h). Cross-links are reversed overnight at 65 °C with proteinase K in EDTA; DNA is isopropanol-precipitated, RNase-treated, phenol–chloroform extracted twice and ethanol-precipitated. 🟢 Unlike Hi-C, meta3C omits junction enrichment, so ~80 % of read pairs are ordinary paired-end shotgun sequence used for assembly, while contact chimeras group and scaffold contigs.

🟢 Library: 5 µg of each 3C library is sheared on a Covaris S220, purified on QIAquick columns and "processed using a commercial kit (Paired-End DNA sample Prep Kit — Illumina — PE-930-1001)". The DNA is then ligated to custom versions of the Illumina PE adapters (Table 1; 3 h RT, NEB T4 DNA ligase 400 U/µl, 4 µl of 10 µM adapter solution), followed by 65 °C for 20 min. Fragments of 400–800 bp are purified with a PippinPrep; test PCRs set the cycle number for eight large-scale PCRs; products are purified on Qiagen MinElute columns and sequenced on a HiSeq2000.

🔴 The kit revision, specific pre-ligation steps, production PCR orders and distal library ends remain open. The graph shows the documented kit-processing step and an inferred retained interval from ligation through the MinElute eluate. The PCR polymerase remains unassigned.

The model selects the bacterial MM76/MM77 route. The order sheet gives the two adapter strands separately. The retained interval carries their published sequences through size selection and PCR. The annealed adapters, kit-prepared DNA ends and sealed junction remain unresolved.

## Sequencing-library oligos

🟢 Table 1 ("custom-made Illumina adapters"), 5′→3′, no modifications printed:

- MM70 (11-yeast mix; river sediment): `GTANNNNNNAGATCGGAAGAGCGGTTCAGCAGGAATGCCGAG`
- MM71 (11-yeast mix; river sediment): `ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNNNNNTACT`
- MM76 (3-bacteria mix): `CAGNNNNNNAGATCGGAAGAGCGGTTCAGCAGGAATGCCGAG`
- MM77 (3-bacteria mix): `ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNNNNNCTGT`

🟢 Methods (line 397): reads are demultiplexed by "the small tag present at the beginning of each sequence (contained in the custom-made adapters)", and PCR duplicates are collapsed using "the six Ns present on each adapter". The model attaches an `inline_barcode` feature to the tag and a `umi` feature to each N6.

🟡 How the pair interlocks (computed, not stated in the paper): the reverse complement of the first nine bases of MM76 is `{{= revcomp("CAGNNNNNN") }}`, which matches MM77 bases 34–42 except at the random positions. MM77 then has one extra 3′ T, consistent with a T-overhang adapter for an A-tailed insert. The reverse complement of the rest of MM76 is `{{= revcomp("AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAG") }}`, the 3′ end of the Illumina PE Read 2 primer. MM77 begins with the 3′ part of the Read 1 primer site. Because the two N6 stretches are synthesized independently, they cannot base-pair except by chance. The paper does not say how the adapter solution was annealed, whether the oligos were phosphorylated, or whether the insert was A-tailed. The graph keeps them as separate ordering strands and does not draw an annealed adapter.

🟡 The candidate Read 1 entry uses a 33-base match to the printed MM77 interval. Read 2 uses the matching 33 bases at the reference primer’s 3′ end against MM76. Pairing of its four outer bases remains open. Both candidate entries put N6 before the three-base tag. The Methods describes a tag at the beginning of each read. The precise acquired register and both outer PCR-derived ends remain open. [Illumina historical paired-end oligos](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsPairedEndDNA.htm)

## Published discrepancy shown on the page

- Results line 129: the bacterial library was sequenced "Hiseq2000 − Paired End − 2 × 104 bp".
- Methods line 393: libraries were sequenced on a "HiSeq2000; PE 2 × 100".
- The eLife v1 XML gives the same two values. The model records both and does not assign one acquired cycle count. Line 423 reports "91 bp useful" for the river library, so effective lengths differ further after trimming. It is unresolved whether 104 counts extra cycles or 100 is a generic Methods value.

## Model corrections (2026-10-17 pass)

- Removed the former canonical Illumina endpoint, which drew two sample-index reads. The article describes PE-kit reads with inline adapter tags and gives no index reads. The final ends are now role tokens and no sequencing primers are declared.
- Added the source-stated QIAquick, PE-930-1001 kit boundary, PippinPrep 400–800 bp and MinElute steps, with their discarded column fractions. Named both T4 DNA ligases, the cross-link reversal and recovery chemistry, the adapter heat step and the test/large-scale PCR design.
- Selected the bacterial MM76/MM77 adapter pair as an explicit graph input, so the source guard checks both strands.

## Open questions (deferred, not confirmed absent)

- PE-930-1001 kit original: pre-ligation end processing, PCR primers PE 1.0/2.0 and their polymerase. Not obtained in this pass.
- The cited Oza 2009 original describes an EcoRI yeast 3C template and locus-specific PCR. It refers onward to Dekker 2002, which remains unread here. [Published Oza article](https://www.umassmed.edu/globalassets/peterson-lab/documents/oza-p-jaspersen-sl-miele-a-dekker-j-peterson-cl.-mechanisms-that-regulate-localization-of-a-dna-double-strand-break-to-the-nuclear-periphery.-genes-dev.-2009-apr-15-238-912-27.-pmid--19390086..pdf)
- Adapter annealing, phosphorylation and exact read cycle boundaries; which read length was acquired for the bacterial library.
- The yeast/river branches (DpnII/HaeIII digestion conditions, Precellys lysis) are not drawn.

## Standard PE PCR ends (2026-12-20)

Following the 2026-12-20 decision that standard vendor chemistry does not need an exact manual
revision, the PCR is drawn with the standard Illumina PE PCR Primers 1.0 and 2.0 (Illumina
adapter-sequence document). 🟡 Their 3′ 33 bases pair with the PE intervals printed in MM77
(Table 1) and MM76, so the library ends are P5 and P7. The paper
names the PE kit but does not print its PCR primers; the ends are inferred. The PE Read 2
candidate now pairs over all 37 bases. Request #227 (period PE manual) was withdrawn.
