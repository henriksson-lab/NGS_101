# ChIP-exo: source-qualified original SOLiD route

Rhee and Pugh2011, *Comprehensive genome-wide protein-DNA interactions detected at single-nucleotide resolution*, DOI10.1016/j.cell.2011.11.013.

## Originals and scope

🟢 Associated accepted manuscript NIHMS338311/PMC3243364, originalidentity checked; ExperimentalProcedures132, Results design/Fig1 read. The [final published Cell article, Experimental Procedures, p. 1417](https://www.cell.com/article/S0092867411013511/pdf#page=10) confirms ethanol precipitation, 95 °C denaturation and P2 primer extension in that order. The source explicitly points to full chemistry in SupplementaryInformation DOC; the exact chemistry DOC is now recovered through EMBL-EBI BioStudies. The XLS target is marked TDM/gated outside the available cloudobjects. Mandatory scraper1candidate/1mainfile, not evidence of unavailable oligos. No recursively cited sources followed after this cap.

## Source operations

🟢 Original SOLiD branch: start with immunoprecipitated crosslinkedDNA on Sepharose from the cited Venters and Pugh 2009 yeast ChIP; polish DNA, ligate P2adapter, lambda5′→3′digest onresin, elute DNA, reversecrosslinks/proteinaseK65°C, ethanolprecipitate, denature95°C, extend from P2primer, ligate P1adapter at the lambda-defined boundary, PCR, gelpurify and sequence on SOLiD. Exact adapter/primer bodies, modifications, ligation ends, enzymes/conditions beyond those named, cycles and read layout remain unreviewed. No later Illumina ChIP-exo or Nexus/iCLIP recipe supplies these.

🟡 A caller-selected resection reference retains both removedDNA and remainingDNA and creates a complementary copy without changing the native strand. The selected stop is inferred, not a factor-specific physical barrier/offset/yield prediction. Digestion fragments and protein remnants persist until the actual source elution/precipitation. Denaturation separates strands without destroying DNA. Peak-pair positioning and read-coordinate shifts are computational readouts, not physical editing.

This private incomplete graph includes source-known downstream operations through SOLiD acquisition. The chemistry DOC, deeper ChIP dependency and historical SOLiD reagent/oligo/run originals remain explicit later targets; no information is claimed absent and no full-source audit completed.

🟡 The regional model identifies the P2-defined side of the copy and the
exonuclease-defined P1 attachment boundary. The PCR view references this
P1/P2-bearing preparation. Exact strand geometry and primer landings
remain open.
## P2-primed copy in the published SOLiD route

The published Cell paper's Figure 1 (p. 1409) and Experimental
Procedures (p. 1417) confirm extension from P2 after denaturation,
followed by P1 ligation at the exonuclease-defined end. The
regional model shows the selected P2-primed DNA copy paired to its
retained strand. The genomic and adaptor bases remain unassigned.
The vendor's SOLiD 4 guide (pp. 14–15, Figures 3–4) confirms the
distinct P2 adaptor and library primer roles for its standard
fragment workflow. It does not identify the study's P2 reagent.
The exact Extended Experimental Procedures remain inaccessible in
the inspected PMC attachment and publisher routes.
[Published article](https://www.cell.com/article/S0092867411013511/pdf#page=10)
[SOLiD 4 guide](https://documents.thermofisher.com/TFS-Assets/LSG/Package-Inserts/SOLiD4_Library_Preparation_man.pdf#page=15)

The denaturation and P2 extension panels follow the same selected retained DNA strand. The first state shows it single-stranded in the denatured mixture. The extension adds a complementary copy. Other DNA classes remain co-present, and the exact P2 sequence and occupied contact remain unassigned.

The original Experimental Procedures put preparative gel purification
after PCR and before SOLiD sequencing. The graph now marks gel selection
and carries the retained library directly into acquisition. The exact
gel interval and recovery of individual molecular classes remain open.
[Original Experimental Procedures](https://pmc.ncbi.nlm.nih.gov/articles/PMC3243364/)

### Regional DNA geometry after λ exonuclease

The published Figure 1A (p. 1409) and Experimental Procedures (p. 1417)
place λ exonuclease after on-resin P2 ligation. The private graph shows a
selected duplex with opposing recessed 5′ borders, retained P2-bearing
3′ flanks and a paired genomic center. Released digestion products are
present before elution. The regional geometry represents a selected
barrier outcome. The exact barrier positions, native P2 ends and final
library primer sites remain open.
[Published article](https://www.cell.com/article/S0092867411013511/pdf#page=2)


## Delegated yeast ChIP handoff

The defining Experimental Procedures cite Venters and Pugh 2009 for standard ChIP. Its Chromatin immunoprecipitation subsection on p. 368 places sonication before antibody capture of sheared yeast chromatin. The ChIP-exo graph now follows the retained Sepharose material directly into on-resin end polishing. The exact resin antibody and the upstream Zanton and Pugh 2004 workup remain open. The predecessor's later LM-PCR and microarray preparation do not apply to this SOLiD route. [Venters and Pugh, p. 368](https://genome.cshlp.org/content/19/3/360.full.pdf#page=9)

The defining article identifies [SRA044886](https://www.ncbi.nlm.nih.gov/sra/?term=SRA044886) as the sequencing deposit. The Extended Experimental Procedures and historical library sources still block analysis of those reads for adapters and occupied sites. No reads were sampled.

## P2 copying reagent inventory in the SOLiD 2.0 reference

The [authors’ later ChIP-exo Basic Protocol 1, steps 50–51 and
Table 9](https://pmc.ncbi.nlm.nih.gov/articles/PMC3813302/) specifies
phi29, dNTPs, polymerase buffer and BSA for copying after P2 annealing.
The 2011 private schematic uses these as reference contributions to
the already represented extension. It does not import the later
SOLiD 5500-specific end tailing or assign those stocks to every
original sample. The 2011 Extended Experimental Procedures and
native oligo contacts remain open.

Zanton and Pugh’s 2004 [ChIP-Chip and Microarray Expression Assays](https://pmc.ncbi.nlm.nih.gov/articles/PMC534727/) documents sonication before antibody enrichment and a separate array input control. This records the upstream ChIP lineage. The ChIP-exo source defines its own retained material for end polishing, and the historical SOLiD adapter orders are now identified from the recovered supplement.

The regional P2-bearing duplex geometry of the λ-resection product remains visible through resin elution, proteinase K treatment and ethanol precipitation. The 95 °C step separates the P2-bearing strand for extension. The [2011 extended procedures attachment](https://pmc.ncbi.nlm.nih.gov/articles/instance/3243364/bin/NIHMS338311-supplement-01.doc) remained inaccessible when rechecked. The later SOLiD 2.0 oligo set remains a reference.

## First reading of the yeast SOLiD route

The preview opens with the SOLiD tags that locate the λ exonuclease
boundaries. It follows the retained yeast ChIP DNA through on-resin end
polishing, P2 ligation, resection and P2-primed copying before P1 ligation.
The full chromatin preparation and the later SOLiD 2.0 oligo comparison
are expandable. The 2011 article establishes the order and reagent roles.
The native historical orders are recovered. Loaded sites and cycle settings remain open
pending the extended methods and matched run evidence. No reads were
sampled. [Published Figure 1 and Experimental Procedures](https://www.cell.com/article/S0092867411013511/pdf#page=10)

## Native Reb1 sequence through library preparation

The private preview follows the `TTACCCG` site shown for native yeast Reb1 in Figure 1B. Figure 2A–B places the motif in the interval between opposing peaks. The drawing preserves that representative interval through λ resection, release from resin and protein removal, then shows its complementary copy in the P1/P2 library. Flank lengths and the distance from the illustrated ends to the motif remain schematic. The library readout reports genomic tags from the exonuclease boundary. Their paired peak calls come from alignment and strand-specific analysis. The recovered Extended Experimental Procedures gives the native 2011 P1/P2 oligo orders. Native occupied PCR and sequencing contacts and run cycles remain open. [Published Figures 1 and 2](https://www.cell.com/article/S0092867411013511/pdf#page=2) [Experimental Procedures](https://www.cell.com/article/S0092867411013511/pdf#page=10) [Extended Experimental Procedures attachment](https://pmc.ncbi.nlm.nih.gov/articles/instance/3243364/bin/NIHMS338311-supplement-01.doc)

### Retained duplex at the P1 ligation boundary

The exact 2011 Extended Experimental Procedures identifies the two P2 strands, the native P2 extension primer, the two P1 strands and the separate P2/P1 PCR primers. The native P2 extension primer is 23 bases, while its printed P2 PCR counterpart is 21 bases. The selected P2 extension contact pairs against a 23-base interval of the inferred adapter-derived strand. Its remaining template bases, the actual native P2 and P1 sealing registers and the presence of exact downstream PCR contacts are separate claims.

The regional P1 precursor reuses the opposing genomic strand and the daughter copied from the preceding P2-primed extension. The selected Reb1 motif and its complement stay paired. The recovered procedure also places nick repair before λ exonuclease, RecJf after λ, TEV recovery in yeast and AMPure recovery after P1 ligation. Study-specific acquisition instructions and programmed cycles remain open. [Published Cell Figure 1 and Experimental Procedures](https://www.cell.com/article/S0092867411013511/pdf) · [NIHMS338311 Extended Experimental Procedures](https://www.ebi.ac.uk/biostudies/files/S-EPMC3243364/NIHMS338311-supplement-01.doc)

## Seals, PCR contacts and deposited Reb1 runs (2026-12-20 review)

🟢 Extended Experimental Procedures steps 1–15 print the end state of every adapter strand:
P2 short `5′ OH-AGAGAATGAGG-OH 3′`, P2 long `5′ Phos-AACTGCCCCGGGTTCCTCATTCTCT-OH 3′`,
P2 extension primer `5′ OH-CTGCCCCGGGTTCCTCATTCTCT-OH 3′`, P1 `5′ OH-TCTCTATGGGCAGTCGGTGAT-OH 3′`
and `5′ OH-ATCACCGACTGCCCATAGAGAGG-OH 3′`, PCR primers
`5′ OH-CCACTACGCCTCCGCTTTCCTCTCTATGGGCAGTCGGTGAT-OH 3′` and `5′ OH-CTGCCCCGGGTTCCTCATTCT-OH 3′`.
Step 1 polishes with T4 DNA polymerase only.

🟡 Seals inferred from those states: at P2 only the long strand's 3′-OH can join a 5′-phosphorylated
DNA end; the 5′-OH short strand leaves a nick that the phi29 nick repair (step 3) displaces, giving
each strand a 3′ copy of the long P2 strand. λ exonuclease then starts at the long strand's 5′
phosphate. At P1 both strands are 5′-OH, so the blunt end can join only the 5′ phosphate left by λ
exonuclease on the retained strand; the partner strand stays nicked against the P2-primed copy.
The P1 PCR primer ends in the ligated P1 short-strand sequence and the P2 PCR primer pairs inside
the repaired P2 interval two bases from its genomic end; both contacts are computed. The library is
bounded by the two printed PCR primers.

🟢 SRA044886 (metadata fetched 2026-12-20 to `sra-SRA044886-full.xml`, no reads downloaded):
Reb1 replicate 2 (TCCC) and replicate 3 (TAGC) share SRR346400, a 35-base SOLiD System 3.0 F3 run
in which bases 1–4 are the barcode and 5–35 genomic; replicate 1 (GGGCTT) is in SRR346368 with a
10-base R3 read holding a 6-base barcode. The printed adapters carry no barcode. This is recorded
as a source discrepancy on the page. 🟡 The model draws replicate 2 with TCCC between the printed P1
sequence and the genomic boundary, the position implied by the F3 layout; the barcoded adapter
orders and the replicate 1 P2-side barcode construction remain unpublished (🔴). SOLiD run
preparation follows the manufacturer (standard vendor chemistry rule, 2026-12-20); the F3 primer
is not drawn.

🔴 Still held: the seals and contacts above are read from the NIHMS338311 author supplement. The
published Cell Supplemental Information (Extended Experimental Procedures,
https://www.cell.com/cell/fulltext/S0092867411013511, doi:10.1016/j.cell.2011.11.013) returned
HTTP 403 / a challenge page to automated retrieval on 2026-12-20 and must be downloaded
interactively and compared before the graph hold can be covered.
