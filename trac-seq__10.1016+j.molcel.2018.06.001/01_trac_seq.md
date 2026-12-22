# TRAC-seq

Lin et al.(2018), *Mettl1/Wdr4-Mediated m7G tRNA Methylome Is Required for Normal mRNA Translation and Embryonic Stem Cell Self-Renewal and Differentiation*, DOI https://doi.org/10.1016/j.molcel.2018.06.001 .

## Source scope

🟢 Actual cached article PMC6086580 is explicitly an accepted manuscript (provenance79), not a verified VOR copy. Read Results99–107, discussion137, AlkB context345–349 and TRAC-Seq Methods351–353. Defining chemical supplements remain gated at the actual PMC originals. Mandatory full-bundle scraper returned zero hits in the available article; this is not an absence conclusion. No later2019 detailed protocol or current NEB kit was substituted for the defining2018 procedure. One capped source pass, not full source review.

## Actual molecular sequence

🟢 Isolated small RNA first receives wild-type/D135S AlkB pretreatment. Source states other dominant methylations are removed while m7G remains; removal fractions/sites are not predicted and no ARM-seq/DM-tRNA recipe is inherited. The local graph begins at the prepared AlkB-treated RNA boundary. Source2.5µg RNA is exposed to0.1MNaBH4 for30min on ice/in darkness, with1mM free m7GTP described as methylation carrier. Free carrier is a separate molecule in the reaction mixture, not an m7G residue incorporated into the RNA chain.

RNA is then ethanol-precipitated before treatment with water/glacial acetic acid/aniline7:3:1 for2h at room temperature in darkness. Source Results103 and discussion137 identify read starts after the selected m7G residue and a released3′RNA fragment bearing5′phosphate compatible with linker ligation. The chemical identity/fate of the site residue and upstream material is not fully reconstructed here; both remain tracked molecular material until physical purification. The local helper preserves original residue lineage across the downstream fragment plus non-downstream material rather than making the selected modified residue disappear.

The graph covers reduction, first precipitation, aniline cleavage and second precipitation. It retains both product classes and residual/uncut RNA as unquantified populations; purification does not imply perfect recovery or sole3′fragment selection. The measured cleavage-start score is computational comparison of treated/control read populations, not physical editing of every tRNA at a sequence motif. Caller-selected m7G sites are explicit: the model does not infer methylation merely from RAGGU or require all modified RNAs to obey one motif.

## Library and lineage boundary

🟢 The article reports adapter ligation/PCR and Illumina NextSeq500. The detailed source front-end, source-specific end repair, historical NEBNext small-RNA adapter polymers and actual read/index geometry remain unassembled. The antibody-based m7G-MeRIP branch is a distinct assay in the same paper, not the TRAC enrichment mechanism, and its conditions are not silently copied into TRAC.

Discussion137 cites ARM-seq/DM-tRNA-seq for AlkB-enabled sequencing and older reduction/aniline chemistry. This supports scoped component ancestry suggestions, not full library inheritance. Defining supplementary PDF original: https://pmc.ncbi.nlm.nih.gov/articles/instance/6086580/bin/NIHMS978370-supplement-1.pdf . Four associated workbook originals are also gated. Final VOR procedural applicability, linked originals, complete oligo/end/read architecture and independent review remain open. Notes status; no finished schematic or missing-information claim.

## Bounded publication follow-up (2026-10-30)

The current four-step graph ends at recovered RNA. Accepted-manuscript Methods353 states subsequent cDNA-library construction and NextSeq500 sequencing, but that endpoint statement does not implement a DNA-producing library. Adjacent Methods349 names NEBNext Small RNA for the separate meRIP assay; its complete component applicability to TRAC is not established by adjacency. The required `unreviewed_full_chemistry` source item remains uncovered. Defining supplementary originals and applicable older cleavage/AlkB/library sources remain relevant; no later detailed protocol or current kit substitutes for them. Final VOR equivalence remains unverified.

This read-only publication preflight rechecked the associated manuscript provenance79 and Methods345–353, and ran the mandatory bundle scraper (zero hits, not an absence finding). One original was inspected; no acquisition or model/build changes. Keep notes status until the real source and DNA-library obligations are fulfilled.

## Dataset-linked library reconstruction — 2026-12-03

The authors’ 2019 detailed protocol names NEBNext E7300S Kit Set 1 and specifies
3′ adaptor attachment, RT primer annealing, 5′ adaptor attachment, ProtoScript II
reverse transcription at 60 °C, indexed PCR and QIAquick purification. Step 62
explicitly uses the 2018 study’s GSE112670 mouse embryonic stem-cell TRAC-seq
samples as examples, mapping treated wild type to GSM3076144/SRR6936912 and
pairing it with AlkB-only GSM3076142/SRR6936910. This supports an inferred
library operation order for the 2018 graph. The 2019 protocol reports SE75,
while the 2018 manuscript methods only identify the NextSeq 500 instrument.
[Authors’ protocol, reagents and Steps 52–62](https://pmc.ncbi.nlm.nih.gov/articles/PMC8959837/)
[GSE112670](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112670)

The RNA prefix now feeds a DNA library in the graph. The original paper's
version of record and gated supplements, the historical E7300S guide and
oligo identities, the full AlkB front end and older cleavage procedure sources
remain open. Current kit documentation cannot establish the historical edition.
No sequencing reads were sampled while the source review remains open.

## Historical component reference

🟢 The [NEB E7300S/L Set 1 instruction manual v5.0, May 2018](https://s3.amazonaws.com/pr-journal/77pfw26.pdf)
shows primer hybridization between the two adapter ligations on printed p. 5.
Its p. 18 oligo table gives the 3′ adapter
`5′-rAppAGATCGGAAGAGCACACGTCT-NH2-3′`, the SR RT primer
`5′-AGACGTGTGCTCTTCCGATCT-3′`, and the 5′ RNA adapter
`5′-rGrUrUrCrArGrArGrUrUrCrUrArCrArGrUrCrCrGrArCrGrArUrC-3′`.

🟡 This dated Set 1 manual and the authors’ dataset-linked follow-up support a
conditional drawing of the selected adapter-ligated RNA, annealed RT primer,
and fully copied first strand. The kit manual’s default 50 °C RT schedule
does not replace the follow-up’s dataset-linked 60 °C step. The kit edition
and index primer actually used for the 2018 samples remain open.

The version-of-record ScienceDirect page and associated PMC supplementary PDF
could not be opened for procedural review. The cached archive still identifies
the main article as the accepted manuscript, and its available bundle returned
zero oligo-scraper hits. The full AlkB front end and older cleavage sources
remain to be checked. The private page builds locally. The protocol is still
disabled and no sequencing reads were sampled.

## Published supplement and PCR contact

The [published Volume 71 Supplemental Information](https://ars.els-cdn.com/content/image/1-s2.0-S109727651830443X-mmc1.pdf)
is now available through the publisher. Figure S2B describes the separate 18S
rRNA cleavage-site assay, Figure S3 reports tRNA cleavage scores, and Table S5
covers assay probes, cloning and qRT-PCR. Those sections do not assign primers
to the mESC TRAC sequencing library. The main version of record and linked
AlkB and cleavage methods remain open.

🟢 The dated NEB reference lists the SR PCR primer as
`5′-AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCG-s-A-3′`
on p. 18, where the terminal bond is phosphorothioate. The manual's PCR
instructions specify one of the twelve Set 1 index primers.

🟡 The private graph checks the 21-base 3′ arm of the SR primer against the
copy of the 5′ RNA adapter on selected fully extended cDNA. This kit-reference
contact leaves actual study primer occupancy, complete PCR geometry, and the
specific 2018 index assignment open. No public sequencing reads were sampled.

## Cited cleavage predecessor

Wintermeyer and Zachau (1975), §3.1 and Fig. 1, report RNA fragments
on both sides of the modified position after borohydride reduction and
aniline treatment in yeast tRNA. The private TRAC-seq diagram now
shows the inferred upstream RNA separately from the downstream
fragment and residual RNA. The study's own conditions apply. The
upstream terminus, site-derived chemical species and recovery remain
unassigned. The cited Zueva et al. original and applicable AlkB and
library dependencies remain open. No reads were sampled.
[Wintermeyer and Zachau, 1975](https://doi.org/10.1016/0014-5793(75)80285-7)

The selected library reference now marks both ligating end pairs. At the
first ligation an available RNA 3′ hydroxyl meets the SR adapter 5′ rApp.
At the second ligation the SR RNA adapter 3′ hydroxyl meets the
cleavage-derived RNA 5′ phosphate described in the original Results and
Discussion. The RT primer is already annealed on the opposite adapter
arm at that point. These geometries follow the dataset-linked authors’
protocol and the period E7300 guide. The study lot and the distribution
of ligation-compatible RNA termini remain unresolved.

The same kit reference prints Index Primer 1 on p. 18. The model
copies the selected first strand from the SR primer and checks the
indexed primer's 3′ tract on the copied RT-primer region. Index 1 is
a vendor example. The exact study oligos and occupied sites remain open.

## Size QC and single-end acquisition

The authors’ detailed protocol, steps 60–62, follows the purified
DNA through analytical sizing and single-end 75-base sequencing on
the NextSeq 500. Its example identifies the original murine TRAC-seq
dataset. The private page now follows a kit-reference PCR duplex
through cleanup and allocation of a size-QC aliquot, then identifies
the retained library as the single-end sequencing input. The illustrated
index is a NEB vendor example. Actual study index assignments and
sequencing-primer placement remain open.
[Authors’ detailed protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC8959837/)

Steps 60–62 of the dataset-linked protocol distinguish the analytical library size measurement from the retained production library. Bioanalyzer or ScreenTape sizing yields its own analytical output. The method used for each archived sample is unassigned.

The selected TRAC Methods identify both AlkB proteins before the reduction stage. The graph starts with isolated small RNA and includes this treatment. The neighboring meRIP recipe belongs to a different preparation. TRAC formulation, recovered substrate and site-level conversion remain open.

### Adapter read-through in the authors’ processing example

The dataset-linked protocol’s step 65 names
`AGATCGGAAGAGCACA` for trimming read-through in the selected original
wild-type mouse ES cell run SRR6936912. It matches the start of the
inferred vendor-reference 3′ adapter. It establishes the motif used in
processing and leaves the full adapter order and original stock open.
[TRAC-seq protocol, steps 62 and 65](https://pmc.ncbi.nlm.nih.gov/articles/PMC8959837/)

## SR primer contact on the modeled RT product

The dataset-linked procedure adds the SR and indexed PCR primers to the
first-strand mixture. The E7300 v5.0 printed SR primer supports a checked
local contact on the modeled cDNA copy of the 5′ adapter. The graph
shows the carried RNA separately and leaves its occupancy open. The
Index 1 return contact is a conditional comparison on the daughter
strand, and the 2018 study index and full PCR geometry remain open.
[Dataset-linked procedure, steps 57–59](https://pmc.ncbi.nlm.nih.gov/articles/PMC8959837/) ·
[NEB E7300 v5.0 manual, p. 18](https://s3.amazonaws.com/pr-journal/77pfw26.pdf)

The schematic keeps the first nucleotide after cleavage as a distinct
unknown base through the inferred 5′ adapter junction and both library
strands. The retained fragment starts one nucleotide after the selected
m7G site. The matched treated SRR6936912 and AlkB-only SRR6936910 archive
records name NextSeq 500, with one populated variable-length biological
read averaging 31.16 and 34.23 bases respectively. These stored lengths
leave the relation to the stated 75-base acquisition setting open.
[Treated run](https://www.ncbi.nlm.nih.gov/sra/SRR6936912) ·
[AlkB-only run](https://www.ncbi.nlm.nih.gov/sra/SRR6936910)

## Selected Phe-GAA cleavage start

The wild-type mouse tRNA-Phe-GAA example in Figure 2D–E identifies G46
and compares the fraction of site-covering reads that start at the expected
cleavage boundary in treated and AlkB-only libraries. The mature mouse tRNA
reference gives underlying bases UCC after m7G46, including 5-methylcytidine
at the third position. The private library draws the selected cDNA and reciprocal
strand inferred from that reference. The rest of the selected fragment remains
a paired unknown-length interval. The study's own oligo and index geometry
remains open.
[Published Figure 2](https://ars.els-cdn.com/content/image/1-s2.0-S109727651830443X-gr2.jpg) · [Murine mature tRNA reference 420](https://genesilico.pl/modomics/sequences/420/)

## Re-enable check — 2026-12-20

Under the 2026-12-20 user rule for standard vendor chemistry, the NEBNext E7300 kit
edition, standard adapters and SR/index primers no longer need the exact historical
manual; they can be drawn as inferred with the kit named. The
`unreviewed_full_chemistry` hold still stays for two reasons. First, the published
version of record has not been read: only the accepted manuscript is on disk, and the
cell.com full text returned HTTP 403. Second, the TRAC paragraph applies AlkB treatment
without its own conditions. The adjacent meRIP paragraph delegates those conditions to
Zheng et al. (2015), an unread procedural original. Wintermeyer and Zachau (1975) has
been read. Zueva et al. (1985) is cited beside locally stated reduction and aniline
conditions, so it is attribution rather than procedural inheritance. The protocol stays
disabled.
