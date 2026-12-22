# iCLIP: source-qualified first pass

König et al., *Nature Structural & Molecular Biology* (2010), [doi:10.1038/nsmb.1838](https://doi.org/10.1038/nsmb.1838).

This is a capped first source pass, not a finished protocol review. The current public graph follows the selected replicate-1 post-IP preparation through source circularization, BamHI reopening, PCR and sequencing. Whole occupied cDNA/PCR geometry remains unassembled; exact reconstruction is deferred, not declared unavailable.

## Sources actually inspected

- Article, published author manuscript `nsmb.1838_PMC3000544.pdf.txt`, Introduction lines 71–83; Results 87–110; Discussion 288–296. These establish UV CLIP, crosslink-induced RT truncation, circular cDNA recovery and random-barcode deduplication.
- Published Springer supplement `nsmb.1838_41594_2010_BFnsmb1838_MOESM21_ESM.pdf.txt`, Supplementary Methods 2048–2195; especially L3 ligation 2080–2084, RT 2106–2126, circularization/opening 2141–2158 and PCR/read mapping 2159–2195. Original PDF pages 15–16 (printed Supplementary Methods pp. 2–3) were visually inspected to verify wrapped primers and bold experiment identifiers.
- The separately cached NIHMS supplement is the author-manuscript counterpart, not an extra protocol. Its corresponding Methods 2024–2155 were compared with the publisher original. The publisher original is the transcription authority below.

The complete bundle oligo scraper was run before reading. Its primer hits were checked in the original passages; it also returns many unrelated validation primers, which are not library oligos. No source-absence conclusion is made.

## What is new

🟢 Crosslink-bound protein remnants often stop reverse transcriptase before the RNA 5′ end. Instead of requiring traversal of both RNA ligation adapters, iCLIP captures the truncated cDNA through self-circularization. The phosphorylated RT primer supplies two inverted PCR handles, a random barcode, an experiment identifier and a BamHI site. The circle is reopened at this internal site and amplified.

## Verbatim oligo inventory

🟢 Publisher Supplementary Methods pp. 2–4 prints:

| Oligo | As written, 5′ to 3′ |
|---|---|
| L3 linker | `5′phosphate-UGAGAUCGGAAGAGCGGTTCAG-3′-Puromycin` |
| RT replicate 1 | `5′-phosphate-NNNCAAGATCGGAAGAGCGTCGTGGATCCTGAACCGCTC-3′` |
| RT replicate 2 | `5′-phosphate-NNNGAAGATCGGAAGAGCGTCGTGGATCCTGAACCGC-3′` |
| RT replicate 3 | `5′-phosphate-NNNTGAGATCGGAAGAGCGTCGTGGATCCTGAACCGCTC-3′` |
| BamHI linearization oligo | `5′-GTTCAGGATCCACGACGCTCTTCAAAA-3′` |
| PCR, P7 side | `5′-CAAGCAGAAGACGGCATACGAGATCGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATCT-3′` |
| PCR, P5 side | `5′-AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT-3′` |

L3 uses mixed U/T notation in the original. It is preserved, without assuming that the notation identifies every sugar chemistry. The local DNA-copy arithmetic normalizes U to T only for complement calculation. The 5′ phosphate and 3′ Puromycin are retained explicitly in the L3 drawing. PCR oligos reuse canonical historical Illumina constants after comparison with the printed sequences.

🟢 `NNN` is a three-base random barcode; the bold two bases after it identify the experiment. 🟡 The replicate-1 terminal `GAACCGCTC` pairs exactly to an internal L3 interval, leaving two L3 3′ nucleotides beyond that interval. The extension adds the reverse complement of the upstream L3 portion and then the variable RNA. This is computed in `tools/iclip.py`, not eyeballed. The initial manual suspicion of an RT1 mismatch was rejected by this calculation; there is no such discrepancy.

The printed RT-primer codes `CA`, `GA` and `TG` reverse-complement to the reported read-code set `TG`, `TC` and `CA`. An exact P5-side Read 1 contact on the conditional amplicon places the selected replicate's `TG` at cycles 1–2 and the random barcode at cycles 3–5. This orientation inference uses the published primer orders and mapping section, and leaves the historical loaded sequencing primer unresolved. The shorter replicate-2 arm remains a distinct printed order. The model scopes the selected preparation to replicate 1.

## Reaction order

1. 🟢 UV-C irradiation of HeLa cells (100 mJ/cm²), RNase I partial digestion and hnRNP C immunoprecipitation precede the model's starting post-IP material.
2. 🟢 Shrimp alkaline phosphatase removes RNA 3′ phosphate (37 °C, 10 min). RNA ligase attaches the phosphorylated L3 linker overnight at 16 °C. L3's Puromycin blocks its other end.
3. 🟢 Gel electrophoresis and nitrocellulose transfer isolate the complexes. Proteinase K followed by urea/proteinase K extraction recovers peptide-bearing RNA.
4. 🟢 SuperScript III extends the phosphorylated RT primer. Heating and RNase A remove RNA. Denaturing-gel fractions contain 100–175 or 175–350 nt cDNA. The compact graph groups these source operations; it does not claim nucleotide-level peptide chemistry or quantitative recovery.
5. 🟢 CircLigase II joins the cDNA ends at 60 °C for 1 h with MnCl₂. The local circle preserves the complete primer and copied RNA order, with a structured circle-closure relation.
6. 🟢 A complementary oligo exposes the internal BamHI site; FastDigest BamHI acts for 30 min at 37 °C. Illumina paired-end PCR primers and Immomix amplify the linearized template (35 cycles), followed by G-25 desalting. The graph now declares these actual downstream operations with known primer polymers and explicitly unassembled whole occupied products.

## Reported readout and open work

🟢 The original reports one Illumina GA2 lane for three hnRNP C replicates, 54-nt sequence reads, experiment/random identifiers and genomic mapping after adapter removal. Calling the PCR primers “paired-end” does not establish that both reads were acquired. The graph declares the source sequencing endpoint with its reported 54-nt readout; it invents no acquired Read 2, separate index read or exact run-primer landing.

Deferred: explicit upstream biological/IP graph, complete paired RT scene, chemical RNA-removal states, gel kept/rejected branches, linearization oligo's nonmatching terminal tail, BamHI cut coordinates on the circular substrate, actual PCR binding/product calculation, replicate-2 reconciliation, and exact acquisition geometry. The source checklist in `catalogue/source_reviews/` records this first pass; a second reader and linked-source review are still required before any missing-information assertion.

## Ancestry candidates

The original explicitly describes extending earlier CLIP by recovering crosslink-truncated cDNA with circularization (article Introduction 71–83, Discussion 288–296). Its cited earlier CLIP originals are uninspected in this cap and have no established parent directory in this note. This supports a conceptual CLIP → iCLIP link with scope limited to crosslink/IP/RNA recovery, not inheritance of exact adapter chemistry.

Existing eCLIP notes name iCLIP predecessors but explicitly say they were not re-read. Candidate `iclip__10.1038+nsmb.1838` → `eclip__10.1038+nmeth.3810` therefore remains a lineage-review suggestion until the eCLIP defining source's specific inherited component is checked. Shared primers alone supply no ancestry claim.

## Source-qualified public preparation, 30 October 2026

The source-supported public schematic preserves the actual post-IP boundary and replicate-1 selection. It exposes bead-release residuals, other selected membrane/cDNA fractions, aqueous transfers, molecular carriers, primer/nucleotide-containing annealing mixture, RNA digestion products until physical cleanup, cDNA circle, source BamHI-site annealing and cleavage, actual two-primer/Immomix supplies and G-25 finishing. Unknown occupied products, primer sites and source efficiency remain explicit; no exact full amplicon has been invented.

The publisher original visibly prints **1 ml** of 10 mM dNTPs and **400 ml** TE; the RT mixture is called **6 µl** while its listed components sum to **7 µl**. The page retains these unresolved source quantities/conventions rather than silently changing units or endorsing an executable recipe. Source replicate-2 versus mapping-label comparison also remains open. The full graph and unresolved chemical checks are available in an expandable section. The original legacy builder/selftest entry points remain; only their publication-only negative assertion was replaced by the valid normal gate and new actual-source/provenance checks.

This bounded follow-up used only the closed original source set above. It is not a complete chemistry or missing-information audit.


## 2026-11-17 — original replicate1 circle-opening and PCR references

🟢 Re-read the original publisher Supplementary Methods, printedpp2–4 (PDFpp15–17;
text2087–2175), and inspected originalPDFp15 for the bold CA experiment identifier,
whole phosphorylated replicate1 RT primer and L3 modifications. Mandatory scraper
rerun. One original inspected; this is a bounded presentation pass, not a complete
missing-information or variant-reconciliation audit.

Nine connected visible molecular steps now show RNA3′dephosphorylation/L3 ligation,
protein–RNA band recovery, nonterminal RT landing, crosslink-truncated cDNA,
RNA digestion versus physical recovery, circularization, local BamHI duplex,
conditional reopening, PCR and selected loading. The original source primer is
retained, with random3 plus CA as separate structured identifiers. The BamHI-site
helper has a23nt complementary core and a retained unpaired3′AAAA tail; it is not
used as a polymerase extension primer.

🟡 A local single-opening reference rotates the entire cDNA at the designed
BamHI G^GATCC, using the repository pinned restriction catalogue's BamHI
GGATCC offsets1/5. The constructor conserves every source-derived segment and
both identifiers. It does not assume that an unknown RNA insert has no additional
BamHI sites or predict all short helper-strand fragments. Those are explicit
conditions/limits of the reference, not disclosure-absence claims.

The actual source paired-end PCR primers have20nt and19nt inward footprints on
that conditional opened reference. Their5′flowcell/read-primer contributions begin
as overhangs; a derived expected duplex preserves source primer/template sequence,
three random bases and CA. The actual preparation graph retains unavailable
occupied BamHI/PCR geometry, and exact acquisition primers/Read2/index mask are
not inferred from the phrase paired-end. The source reports54nt reads on GA2.
The source records retain the distinct replicate-2 arm and the printed volume discrepancies.

## Initial copying of the opened cDNA

The Supplementary Methods give the replicate-1 RT primer, the BamHI-site
oligo and the PE PCR primers. On the inferred single-opening reference,
P5 binds the native strand through 19 bases. P7 then binds the resulting
copy through 20 bases. The initial-copy views preserve the two identifiers
and distinguish single-stranded input from the completed PCR product.
Other cleavage products and the experimental read-primer layout remain open.

## G-25 column handoff

The published Supplementary Methods, printed p. 4, distinguish the spin that drains the resuspended G-25 column from the later spin that recovers desalted PCR products. The graph now tracks the prepared column, the removed preparation liquid and the recovered DNA eluate separately. The conditional two-primer library structure persists through desalting and loading. Actual library recovery and the exact sequencing-primer geometry remain open. [Published iCLIP article and Supplementary Methods](https://www.nature.com/articles/nsmb.1838)

The graph now displays the computed BamHI-site annealing view and the conditional opened strand at their own reactions. The opened strand with a 5′ phosphate and 3′ hydroxyl then passes through the source precipitation to PCR. The actual captured RNA and product distributions remain open.

## Exact hnRNP C iCLIP archive scope

The published human HeLa hnRNP C study is linked by
[GSE25681/E-MTAB-341](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25681).
Official ERP000308 RunInfo and
[ERX006813](https://www.ncbi.nlm.nih.gov/sra/ERX006813) run XML Statistics
show uniform 54-base single reads in ERR018282, ERR018283, and ERR018284 on
Illumina Genome Analyzer II. The archive confirms the represented read
role and length. It does not assign the chapter’s CA inline sequence to
one of those accessions or identify the loaded strand. No reads were sampled.

### Scope of the cited CLIP precedents

The first Nova CLIP report ligates linkers after recovery from the
membrane. The 2005 protocol moves 3′ ligation to the beads and proceeds
through a separate 5′ RNA linker and concatemer cloning. The selected
iCLIP path follows König's Supplementary Methods for on-bead L3 ligation,
cDNA circularization, BamHI reopening and Illumina PCR. The two Nova
papers provide the methodological background for that route.
[Ule et al. 2003](https://docente.unife.it/franco.pagani/lezione%204/Ule%20Nova%20primo%20articolo%202003%20copy.pdf) · [Ule et al. 2005](https://doi.org/10.1016/j.ymeth.2005.07.018)

## Read 1 contact and index acquisition (2026-12-20)

🟡 The Supplementary Methods report one GA2 lane with 54-nt reads and do not name the loaded sequencing primer. The P5 PCR primer (P5Solexa) carries the standard Illumina Read 1 sequencing-primer site, so the readout uses that standard site as the inferred Read 1 contact. No index read is reported, and the three archived runs of ERX006813 contain only uniform 54-base reads; the inline random barcode and experiment code are the only identifiers. Page wording now states this instead of an unassigned run primer and index mask.
