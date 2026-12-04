# Aza-IP

Khoddami and Cairns(2013), *Identification of direct targets and modified bases of RNA cytosine methyltransferases*, DOI https://doi.org/10.1038/nbt.2566 .

## Originals read

🟢 Cached PMC3791587 is an associated accepted manuscript (provenance17), not verified VOR. Read mechanism27–31, experimental description34–42, lysis/IP/fragmentation/extraction/library Methods82–100 and Fig2caption372. Publisher SI original MOESM18 PDF title/DOI, opening SupplementaryResult1 and validation-table identities were inspected; displayed tRNA/primer hits belong to MTase/bisulfite validation, not a sequencing-library adapter table. Mandatory complete-bundle scraper run, and relevant hits checked at those original source locations. Other SI figures/tables and result workbooks remain unreviewed. One capped pass; no absent-information conclusion or full publication applicability claim.

## Covalent trap and sequence signal

🟢 In RNA cytosine methylation catalysis, enzyme cysteine sulfur bonds to baseC6; 5-azacytidine substitution at ringC5 interferes with the normal release pathway. This is RNA5-aza-C trapping, distinct from a5-aza-deoxycytidine DNA assay. Tagged DNMT2/NSUN2 enrich associated RNA through IP and stringent washing. The source observes mainly reference-oriented C>G calls at enriched enzyme-target sites, with other base outcomes also present; it does not treat every cytosine or every m5C as converted to G.

🟡 Source Fig2f/g adapts a proposed ring-opening/release mechanism from earlier DNA-methyltransferase work to explain the RNA signal. That is explicitly a model, not a chemically proven universal pathway in this experiment. The local site helper records5-aza-C origin, initial enzyme-bound state, unassigned bond state after physical processing, and an explicitly inferred ring-open path. On that selected explanation, RNA pairs with first-strandDNA C and is reported as reference-oriented G after copying; the RNA residue is not physically guanosine. No deterministic target-enzyme identity or reaction yield is inferred from sequence alone.

## Local physical workflow

🟢 The graph begins with washed bead-bound IP RNP, not an invented metabolic-labeling reaction. Main experimental summary and detailed methods print different labeling durations (12h versus24h in described contexts); no single upstream duration is selected in this prefix. Fragmentation uses source Ambion reagent94°C5min, then ice/stop solution. The graph retains enzyme/bead-associated, released RNA and reaction products until the documented supernatant transfer. Bond cleavage/release efficiency is not assigned merely because the RNA can be sequenced.

Source collects/combines supernatant fractions within each replicate, ethanol-precipitates with GlycoBlue/sodiumacetate, washes, then Trizol-extracts RNA. The selected graph does not merge biological replicates or infer perfect removal of protein/adduct remnants. Remaining bead-associated material has an explicit unresolved fate rather than becoming automatic waste. Reaction and precipitation carrier material remains unquantified until physical extraction.

The manuscript names Illumina directional mRNA-Seq RNA-adapter ligation, RT, PCR and AMPure, followed by HiSeq2000SE50. This historical backend, exact RNA/cDNA end/primer geometry and read layout remain unassembled; no modern kit or iCLIP recipe is substituted. Separate RNA bisulfite/Sanger validation is not borrowed as the Aza-IP library route. Final VOR comparison, detailed2014 protocol10.1038/nprot.2014.014 and relevant linked originals remain pending. Notes status and no finished schematic.

## Bounded publication follow-up (2026-10-30)

Accepted-manuscript Methods100 explicitly supports RNA-adapter ligation → reverse transcription → PCR → AMPure cleanup → HiSeq2000 single-end50 sequencing. The current five-step graph instead stops at recovered RNA. A later implementation may use that positively stated route with unknown occupied polymers, but naming the endpoint does not satisfy the required `unreviewed_full_library` item or establish final-VOR equivalence. The defining final article, full historical directional-library scope and applicability of proposed processed-site chemistry remain unresolved; the detailed2014 follow-up is not assumed equivalent.

Retain the manuscript's literal accounting if extending the workflow: Methods84 prints6ml lysate plus18ml dilution buffer, calls it two-fold dilution and then specifies36 tubes of1ml. Methods96 prints1080µl supernatant plus40µl GlycoBlue and104µl acetate, followed by three346µl aliquots. These interfaces are unresolved; no corrected volumes are inferred. The source explicitly pools tubes within each replicate, not biological replicates together. GlycoBlue is an actual molecular carrier contribution.

The bounded preflight reread associated-manuscript Methods82–100 and ran the mandatory bundle scraper. One original was inspected; the prior published-SI scope was not expanded. No acquisition or model/build changes and no confirmed missing-information claim. Keep notes status with the real source obligation intact.


## Directional library follow-up

The private preview now follows the Aza-IP recovered RNA through the associated manuscript's directional adapter ligation, reverse transcription, PCR and AMPure cleanup to the HiSeq 2000 single-end endpoint. The 50 reported cycles describe acquisition. The exact historical oligos and their positions are still unassigned.

The period Illumina *Directional mRNA-Seq Library Prep* experienced-user card is a candidate for resolving the library boundary. Its title and ligation-first procedure fit the account, but the article gives no version or complete list of bought reagents. The card does not identify which adapters were used in this experiment. The final Version of Record Methods and full text of the detailed 2014 protocol remain follow-up originals. No public sequencing reads were sampled.

## Associated supplement and period directional guide

The associated NIHMS463348 supplement's “Library preparation and
high-throughput sequencing” section independently supplies the same
order as the manuscript: ligate directional adapters to fragmented
RNA, reverse transcribe, amplify, and clean up with AMPure. It reports
HiSeq 2000 single-end 50 cycles. The graph now represents each operation
separately, preserves RNA in the first-strand preparation, and assigns
the 50 cycles to Read 1. The source does not establish the index
acquisition. [Associated article and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC3791587/)

The Illumina *Directional mRNA-Seq Library Prep* experienced-user card
prints the v1.0 pre-release designation. Pages 5–7 describe the
candidate 3′-then-5′ RNA adapter order, followed by a dedicated RT primer
and two PCR primers. Aza-IP's associated supplement cites the
procedure by name without specifying that revision. The graph keeps
ligation ends, primer footprints, exact stock identities, and adapter
occupancy unresolved. No product from the distinct RNA bisulfite assay
was used here.
[Illumina directional card](https://www.encodeproject.org/documents/570c06c7-644e-4046-bf9e-bf92b76aff9a/%40%40download/attachment/Directional-RNA-Seq-Experienced-User-Card.pdf)

The authors' 2014 protocol landing page exposes the abstract and figure
material but gated the full text in this pass. The final publication
Methods and exact historical chemistry remain open. No study reads
were sampled. [2014 detailed protocol](https://doi.org/10.1038/nprot.2014.014)
