# Nm-Mut-seq

Defining article: [Nm-Mut-seq: a base-resolution quantitative method for mapping transcriptome-wide 2′-O-methylation](https://doi.org/10.1038/s41422-023-00836-w).

🟢 Two originals selected: published SI2 detailed Methods4197–4254 and Extended protocols originalPDFpages35–38/printed24–27; final publisher HTML excerpt599–601 and supplement identities898–902. The publisher main exposes the RT-screening paragraph, not the complete article; its fluorescence-screening10µM dNTP condition is not substituted for the biological-library conditions. Mandatory scraper found213candidates across two extracted files. The first review deferred the supplemental workbook. The follow-up below records the inspected sheets. Original adapter orderings were checked in rendered pages35/36.

The distinctive preparation uses evolved RT-41B4 and matched restrictive/permissive nucleotide mixtures to produce Nm-associated misincorporation signatures. It remains separate from iterative oxidation/elimination Nm-seq and site-specific validation assays, and from RT-41B4 enzyme engineering itself. The private model starts with the source1µg already-enriched poly(A)RNA at ExtendedDay2; upstream purification is not reconstructed.

## Whole orderings and local interfaces

🟢 3′ adapter: `5′rApp-NNNNNTTAGGCAGATCGGAAGAGCACACGTCT-3′biotin`.

🟢 5′ adapter: `5′-GUUCAGAGUUCUACAGUCCGACGAUCNNNNN-3′`.

The fixed portions are derived from canonical Illumina bodies and complete raw source patterns are checked. Literal U is retained in the RNA5′ adapter. The terminal biotin does not add a nucleotide. RandomN5 windows are preserved without assigning molecule-UMI semantics automatically. Local Scenes show adapter3′ preadenylated5′/RNA3′OH and RNA5′P/adapter5′3′OH interfaces. The follow-up below shows selected sealed products and the workbook-confirmed primers. Whole indexed products and read landing remain unassembled.

## Selected ExtendedDay2/3 branch

🟢 Fragment1µg poly(A)RNA in45µl plus5µl1McarbonatepH9.2 at95°C8min/ice1min. OCC recover40µl. PNK40µlRNA+5µlbuffer+1µlenzyme37°C30min, then add5µl10mMATP and another1µlPNK37°C30min;65°C10min and OCC. Both actual enzyme additions and molecular phosphate donor are explicit.

🟢 Select3µl RNA; retain remaining stock with unspecified fate. Add0.5µl12µM3′ adapter70°C2min/ice, then5µlbuffer/1.5µlkit ligation enzyme25°C2h. Add0.5µlSR RT primer diluted2.75µl and incubate75°C5min/37°C15min/25°C15min. Add separately preheated1µl12µM5′ RNA adapter,0.5µlbuffer and1.25µlkit ligation enzyme25°C2h or overnight. OCC elute21µl. Kit ligation enzymes remain source-labelled stocks with exact identity unassembled; no enzyme identity is guessed from the kit name.

🟢 The RT table uses10µl RNA per arm,4µl5×buffer,4µl nucleotide solution,0.5µlRNase inhibitor and2µl10µM evolved enzyme. Permissive nucleotide solution is2µl10mMdNTP+2µlwater; restrictive is2µl20µMdNTP+2µl10mMdATP. The source's nucleotide-mixture preparation is retained without imposing a different each-versus-total convention.37°C1h/80°C10min. Previously annealed SR RT primer is represented as a retained component, with occupancy/recovery unresolved; no fresh RT primer stock is invented after column cleanup. Nucleotides are molecular structural substrates, separate from enzyme and buffer.

🟢 Take1µl cDNA for analytical qPCR and10µl for production PCR; remaining RT stock is unresolved. PCR adds0.625µl indexed primer and14.38µl mix containing12.5µl2×LongAmpTaq,0.625µlSR primer and1.25µlwater. The single bulk stock has explicit same-stock enzyme/nucleotide/buffer components. Gel select160–200bp on2.5% agarose, MinElute13µl and remove1µl for Qubit. NextSeq550 single-end75bp is reported in the short biological-library Methods.

## Published wording differences retained

The short poly(A)RNA paragraph starts with~50µg total RNA, then names100µg resulting RNA for enrichment; ExtendedDay1 instead specifies50µg. This pass models neither upstream allocation. It does not silently manufacture100µg from50µg.

ExtendedDay2 elutes21µl and Day3 says “equal halves”, while its RT table specifies10µl per arm. The graph uses the explicit two10µl transfers with nominal1µl remainder and leaves the wording reconciliation unresolved. It does not claim the source explicitly instructed saving that1µl.

PCR prose specifies15cycles permissive/21restrictive based on qPCR, whereas the adjacent thermocycling chart shows12–15cycles. Both are retained; the graph does not silently choose one as a universally established cycle count. The main excerpt's10µM screening experiment and biological library's2µM short-Methods recipe are distinct scopes, not automatically a published contradiction.

## Remaining scope

(Historical, superseded 2026-12-21: the complete main letter has since been read; see the end of these notes.) The indexed PCR primer and complete library/read geometry remain unassembled, along with quantitative recovery and interpretation of random windows. No source absence audit, full preparation equivalence or biochemical yield validation is claimed.

## Workbook-confirmed primers and adapter junctions

🟢 Supplementary Table S11 gives the actual biological-library SR-RT and SR forward primer orders. The SR-RT primer pairs with the fixed 3′ adapter suffix. The SR forward primer order retains its printed asterisk. S11 also lists two 3′ linker variants. The illustrated Extended route uses the TTAGGC and terminal /3Bio/ order from printed pages 24–25. The ATCACG and /3BioTEG/ order listed separately in S11 is another biological-library variant, with sample pairing unresolved.

🟡 The private schematic shows the sealed 3′ and 5′ joins, SR-RT primer landing, and the adapter-derived sequence of a selected full-length cDNA in each arm. The unknown RNA insert and individual misincorporation outcomes remain open. S11 assigns the separate RT-screening primer to the screen, so the sequence used for production comes from the explicitly named SR-RT row.

The defining publisher page points to the GSE174518 deposition, and S10 identifies deposited libraries. The exact historical indexed PCR primer order and library/read landing need a follow-up. The Extended kit catalogue/version and the short Methods' referenced prior RNA pretreatment are also open. [Published source](https://www.nature.com/articles/s41422-023-00836-w), [Study deposition](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE174518)

🟡 The Table S11 SR primer has a 21-base 3′ footprint on the copied 5′ adapter
of the representative full-length first-strand cDNA. The private preview now
shows the computed pairing and each RT branch through PCR. The actual
first-cycle contacts and the original indexed primer remain open.


## Conditional indexed-primer contact

The Extended protocol names the NEBNext Multiplex Small RNA Library Prep
Set for adaptor ligation and adds an indexed oligo in the later PCR.
The [historical NEBNext E7300 Set 1 manual](https://paperzz.com/doc/7038866/manual-nebnext-multiplex-small-rna-library-prep-set-for-i...)
gives a reference indexed-primer family on pp. 33–34. Its terminal fixed sequence has
the same orientation as the incorporated SR-RT primer in Supplementary
Table S11. Extension by the SR forward primer can create the complementary
site. The private page shows only this local conditional match. The
study's selected kit, index, physical occupancy and exact PCR copy ends
remain open.


The private preview now follows both libraries past the analytical Qubit allocation to the separate NextSeq 550 submissions described in the Extended protocol. The single-end read length is 75 bases. Primer coordinates and the purpose of both N5 windows remain unassigned.

The matched HeLa poly(A)+ replicate 1 input and treated records in
GSE174518 correspond to Supplementary Table S10 Samples 4 and 7. Both
run packages name NovaSeq 6000, use a single-end layout and identify one
original FASTQ. The first stored field is 83 bases and the second records
zero bases. The archive alone does not explain the platform or length
difference from the published poly(A)+ Methods. The two libraries supply
separate base-call measurements and the sequence model does not assign
any individual native RNA modification or observed mismatch.
[Input run](https://www.ncbi.nlm.nih.gov/sra/SRR14562314) ·
[Treated run](https://www.ncbi.nlm.nih.gov/sra/SRR14562317)

The readout compares aligned T substitutions in the restrictive library
with the permissive library. A candidate signal for 2′-O-methylated A, C
or G records a reverse-transcription copying outcome. The physical RNA
modification remains distinct from the aligned base. The human HeLa
archive reads and published acquisition description retain their separate
scopes.
[Published Nm-Mut-seq and supplement](https://www.nature.com/articles/s41422-023-00836-w)

## 2026-12-20 hold review and readout

🟢 Re-read the published supplement (MOESM2): Materials and Methods, NGS library preparation (printed pp. 9–11; the article's Methods are in this supplement, line 4109 "MATERIALS AND METHODS") and the Extended protocols Days 1–3 (printed pp. 23–27). The biological-library Methods delegate the step-by-step procedure to the Extended protocols, which are drawn. Day 1 (DNase I, MEGAclear, two Dynabeads poly(A)+ rounds) is upstream of the named 1 µg poly(A)+ RNA input and is not drawn.

🟢 Supplementary Table S11 SR-RT (`AGACGTGTGCTCTTCCGATCT`) and SR (`AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCG*A`) orders equal the NEBNext E7300 kit SR RT Primer and SR Primer orders letter for letter (E7300/E7330/E7560/E7580 manual, adaptor and primer table). The Extended protocol names the NEBNext Multiplex Small RNA Library Prep Set and an unnamed "indexed primer". The scraper finds no P7 (`CAAGCAGAAGACGGCATACGAGAT`) in any study source.

🟡 The page therefore draws the indexed primer as the standard NEBNext index-primer family (P7, a 6-nt index window, the Read 2 arm), and the Read 1 contact as the 5′ SR adapter site, both marked inferred under the 2026-12-20 standard-vendor-chemistry rule. Read 1 enters the 5′ random window and continues into the RNA-derived cDNA. The sample index is carried by the molecule; no index read is reported. The TTAGGC block in the Extended 3′ adapter is kept as fixed adapter sequence without an assigned role, as are both N5 windows.

Published discrepancies declared on the page (and in the central register; the 2026-12-21 restrictive-dNTP entry is below): total-RNA amounts (short Methods ~50 µg start then 100 µg into enrichment; Extended Day 1 80–100 µg treated, 50 µg enriched); ligation elution and RT allocation (Extended 21 µL, "equal halves", 10 µL per RT; short Methods 40 µL, 10 µL per RT); PCR cycles (prose 15 permissive / 21 restrictive; program 12~15); published NextSeq 550 SE 75 versus deposited NovaSeq 6000 SE 83 (SRX10905644/SRX10905647).

2026-12-21 update: the complete published letter (Cell Research 33:727–730) was supplied as a user browser download and read in full. It has no Methods section; the procedural Methods are in the supplement read above. The user-downloaded supplements are byte-identical to the cached copies, so every modelled fact stands. No missing-information claim is made.

## 2026-12-21 published main article

🟢 The main text defines the “restrictive RT condition” as 10 µM dNTP and 1 mM dATP and the permissive condition as 1 mM dNTP, from the fluorescence screen (Fig. 1d, e; p. 727), and then says the pipeline used “the optimized NGS conditions”. The supplement's Methods (printed p. 10) and Extended Day 3 §1 give 2 µM dNTP + 1 mM dATP (2 µL 20 µM dNTP + 2 µL 10 mM dATP in 20 µL). The model uses the supplement's library recipe; the difference is declared as a published discrepancy on the page and in the central register. The Data availability statement points to GSE174518 for the Table S10 libraries.
