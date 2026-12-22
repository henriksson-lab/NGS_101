# eccDNA Circle-Seq — research notes

## Sources read

- 🟢 Møller et al. 2015, DOI [10.1073/pnas.1508825112](https://doi.org/10.1073/pnas.1508825112), PMC4475933, full text and Methods.
- 2026-10-17 bounded pass: PMC article page text (Results "Circle-Seq, A Method for
  Genome-Scale Detection of eccDNA"; Methods "Purification and enrichment", "Digestion of
  remaining linear DNA", "Amplification", "PCR", "Sequencing", "Mapping of Reads").
  Not read: SI Appendix PDF and Datasets S1–S3 (PMC download gate; URLs in the
  source manifest), Plasmid Mini AX, REPLI-g Mini and Apollo 324 vendor documents, and
  the cited plasmid-purification predecessors (refs 26, 27).
- 2026-10-17 follow-up retrieval (round deferred-followup-02), SI still not obtained:
  PMC `bin/pnas.201508825SI.pdf` returns the JavaScript "Preparing to download" gate;
  PMC Cloud has no `PMC4475933` prefix; Europe PMC `supplementaryFiles` is empty,
  `fullTextXML` returns HTTP 500 and its `bin/` route HTTP 403; the PNAS
  `suppl_file/pnas.201508825si.pdf` route is behind Cloudflare (HTTP 403);
  OpenAlex/Unpaywall list only PMC and a University of Copenhagen research-portal
  record with no file. ENA PRJEB6368 run metadata give `library_construction_protocol`
  "eccDNA purification" only (HiSeq 2000, SINGLE). Takara's current PrepX DNA Library
  Protocol-At-A-Glance documents (2018/2019) exist, but the paper names no Apollo kit
  and those revisions postdate the work, so they were not used. Manual URL:
  https://www.pnas.org/doi/suppl/10.1073/pnas.1508825112/suppl_file/pnas.201508825si.pdf

- 2026-10-17 round deferred-followup-03: the maintainer hand-downloaded the published PNAS
  article PDF (`pnas.1508825112.pdf`, printed doi:10.1073/pnas.1508825112, Møller et al.)
  and the SI Appendix (`pnas.1508825112_pnas.201508825si.pdf`, header "Supporting
  Information Møller et al. 10.1073/pnas.1508825112", 10 pages). Read: article Results
  "Circle-Seq, A Method…" (`.txt` lines 280–327), Fig. 1 legend (270–271), Materials and
  Methods "Strains and Plasmids" through "Mapping of Reads" (700–788) and PCR (771–777,
  894–913); SI Appendix in full (Figs. S1–S10 legends, Dataset S1–S3 legends, lines
  1–147). The SI contains figure legends and dataset descriptions only, no additional
  library chemistry; Datasets S1–S3 are described there as eccDNA region, gene-copy and
  repeat analyses (still not downloaded; not chemistry by their legends). The scraper finds
  only the ACT1/qPCR and inverse-PCR validation primers (PDF lines 774, 906–909); none in
  the SI.

## Molecular order

🟢 Yeast cells (10<sup>10</sup>) are disrupted with glass beads in Plasmid Mini AX L1 solution;
the kit's alkaline treatment, protein precipitation and ion-exchange column separate
circular from chromosomal DNA. Before the column, plasmid spike-ins are added to the lysate
at 1:1 (pBR322), 1:50 (pUC19) and 1:2,500 (pUG72) per cell, assuming 8 × 10<sup>9</sup>
genomes; they serve as internal detection-limit standards (Fig. S5) and are now an input
of the purification step. The eluate (6–16 µg) is precipitated into TE. NotI
(1 FastDigest unit, 37 °C, 17 h, then 80 °C for 5 min) exposes more DNA ends.
Plasmid-Safe ATP-dependent DNase (37 °C, ATP and 16 U enzyme added every 24 h)
runs for 130 hours and is heat-inactivated (70 °C,
30 min). One percent (5 µL) of the enriched fraction is amplified with phi29 polymerase
by the REPLI-g Mini protocol (30 °C, 16 h). The product is sonicated to about 300 nt
(Covaris LE220); 300 ng is loaded on an Apollo 324 robot, which adds adapters and 6-base
barcode index labels, and libraries are sequenced single-end on HiSeq 2000.
The Methods take the REPLI-g aliquot directly from the heat-treated stock.
That aliquot can carry digestion products along with the circles.
🟡 Model correction (2026-10-17): the circle is no longer built by the shared ssDNA
circularisation helper, which implied a ligation that never happens; it is declared as a
pre-existing closed circle, one strand drawn. The former representative phi29 sequence/site has since been removed; REPLI-g
priming sites and sequence geometry remain unassigned in the current model.
🟡 The page shows the Apollo step as a warned boundary: the paper does not state the
joining chemistry or whether any library PCR follows. The earlier model's explicit
adapter ligation and library-PCR steps were model insertions and were removed.

🟢 Results report 141-nt single-end reads. Mapping of Reads says Cutadapt was used only
for the 215-nt subset from S2, Z4 and R1, and separately describes mapping 141-nt reads
to S288C. The archive comparison below describes the deposited read lengths. Reads were
demultiplexed by index barcode (0 mismatches in the first lane and 1 in later lanes).
The index acquisition layout remains open.

Published discrepancy (shown on the page): Methods "Sequencing" says samples were
"sequenced up to 100 Mb", whereas Results report 40–100 million reads per population;
100 Mb of 141-nt reads would be about 0.7 million reads. The model sets no depth.

## Boundary and uncertainty

Native circles are biological inputs. REPLI-g makes repeated copies, and sonication
sets the ends of the linear inserts sent to Apollo 324. The paper names adapters and
six-base barcode oligos for the linear HiSeq library. Its exact PCR, adapter and barcode
placement remain open.

🟢 The Methods also print ACT1 PCR/qPCR and inverse-PCR pairs for several confirmed
circles and spiked plasmids. Those oligos test exonuclease removal or validate
individual circles; none enters the sequenced library. No Apollo ordering table or
adapter lot is identified, so raw reads could at most support inferred adapter
sequence and index content, not chemical modification or reagent identity.

## Source-owned validation migration (2026-10-18)

This capped pass read two originals: the defining PMC4475933 article Results and
Methods (Circle-Seq purification/digestion/amplification, Sequencing and Mapping of
Reads), plus the published SI original identity and FigS1/FigS5 captions (linear-DNA
hydrolysis assay and independent plasmid spike-ins). Mandatory bundle primer-scraper
pointers were checked in these originals. Detailed predecessor plasmid methods,
REPLI-g primer chemistry and Apollo324 kit documents remain deferred.

`batch_ngs.truseq_library` and its assumed dA junction/standard arm placement are
removed. Apollo324 supplies source-named adapter reagents and six-base barcode
oligos, represented as a reagent inventory with unknown molecular placement.
The final molecule’s adapter/index arrangement and library PCR status remain
unassigned, rather than choosing a canonical TruSeq endpoint.

The arbitrary16-base native-circle sequence and8-base phi29 primer were removed.
Native eccDNA and independent plasmid standards retain source-qualified circular
roles; REPLI-g priming sequences, repeat count and branching geometry remain
unassigned. Different cellular DNA populations occupy separate Scene rows.
Plasmid-Safe hydrolysis produces an explicitly unresolved molecular product class,
not physically discarded waste. Source-described1%(5µl) sampling is explicit, with
remaining99% disposition unassigned. Subsequent sonication produces fragment roles
rather than retaining an unfragmented RCA drawing.

The source141base single-end reads and215base S2/Z4/R1 reads remain distinct sample
scopes. Six-base barcode oligos do not prove a six-cycle index acquisition. The
published100Mb versus40–100million-read depth discrepancy remains visible on the
page; it does not select a molecular endpoint. This is not a full source audit or
an accepted publication-absence claim.

## Visible NotI reaction and reagent-document follow-up

Re-read the defining article, Methods “Digestion of remaining linear DNA”,
“Amplification of eccDNA” and “Sequencing” (PDF text lines 759–787), and
checked the primer-scraper pointers against the defining manuscript and
supporting information. The printed ACT1 and inverse-PCR oligos belong to
validation. The actual NotI depletion reaction has fixed sequence information:
the [FastDigest NotI product sheet](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0012478_FastDigest_NotI_50uL_UG.pdf)
specifies the recognition site and staggered cuts. The diagram shows one
representative susceptible chromosomal duplex with symbolic genomic flanks and
the two derived 5′ GGCC cohesive ends. Surviving native and spike-in circles
are separate classes in the same treated mixture. The example makes no claim
about the sequence or cutting frequency of those circles.

[Qiagen's REPLI-g product documentation](https://www.qiagen.com/fr-hm/products/discovery-and-translational-research/pcr-qpcr-dpcr/preamplification/repli-g-kits)
describes random DNA hexamers with two terminal phosphorothioate linkages;
individual annealing sequences and the study's kit revision remain open.
The [IntegenX Apollo 324 System User Guide, 500002 Rev. B](https://genome.med.harvard.edu/documents/illumina/IntegenX_Apollo324_PrepX_1_8_Genomic-Seq_Protocol_10012012.pdf),
Chapter 1, pp. 4–5, describes end repair, A-tailing, ligation and bead cleanup
for its PrepX DNA workflow. The paper names the Apollo 324 platform and six-base
index oligos but gives no matching kit identifier or workflow revision. The
vendor guide therefore documents a candidate workflow; it does not establish
the study-specific adapter sequences, joining chemistry, or PCR. No public
reads were sampled while that assignment remains open.


## Linear production and the historical Apollo program

The published PNAS *Sequencing* Methods report phi29 products sheared to an
average of 300 nucleotides, adjusted to 20 ng/µL and loaded onto Apollo 324 at
300 ng per library. The source identifies the sonicated insert, adapters and
six-base barcode labels. The open workflow now shows sonication as its own
step with a linear product and traces that insert into the readout.

The January 2013 [PrepX ILM Guide P037482 Rev. A](https://content.equisolve.net/_7bd488182130a75dc1279b6a60757317/wafergen/db/221/1560/file/Apollo324_PrepX-ILM_Protocol_P037482_Rev.-A130.pdf)
describes 15 µL fragmented DNA at up to 20 ng/µL, consistent with the paper's
300 ng load. Its program uses end repair, dA tailing, adapter ligation, cleanup
and size selection. The instrument output can undergo subsequent PCR. For
indexed DNA libraries, the guide offers Illumina TruSeq and customer-supplied
adapters. Its PCR recommendations use primers matched to the chosen adapter
and allow little or no enrichment with suitable input. The guide names catalog
400044 in its overview (p. 1) and 400040 in the reagent-kit section (p. 3).
The paper identifies the Apollo 324 instrument and leaves the adapter choice,
specific kit, program and subsequent PCR open.

The guide specifically identifies the file `2012-09-18_IlluminaCustomerSequenceLetter.pdf`. An [exact archived copy](https://web.archive.org/web/20131202232833id_/http://supportres.illumina.com/documents/myillumina/6378de81-c0cc-47d0-9281-724878bb1c30/2012-09-18_illuminacustomersequenceletter.pdf) is now verified. The file itself is dated September 7. Its TruSeq DNA v1/v2/LT, RNA and ChIP section prints both molecular arms and index options for those reagent families.

The available published SI describes the three linked workbooks as analyses
of eccDNA regions and mapping, gene counts, and repeats at putative joins.
Those workbooks do not supply a procedural dependency for this diagram.

The published Methods place an 80 °C heat treatment after NotI and before
Plasmid-Safe DNase. A separate heat treatment inactivates the DNase before
the 1% aliquot goes into phi29 amplification. The graph preserves the cut
and surviving circular DNA through the first heat treatment and carries the
enriched fraction through the second.

The authors' [2016 JoVE protocol](https://backend.orbit.dtu.dk/ws/portalfiles/portal/139800892/BEFO_jove_protocol_54239_genome_wide_purification_extrachromosomal_circular_dna_from.pdf)
explains that the restriction digest can also open susceptible eccDNA circles,
exposing them to the exonuclease. The NotI diagram shows a chromosome as the
representative cut substrate. The downstream circle fraction contains survivors
from this selection. The JoVE sequencing examples use 141-base single-end reads
from separate CEN.PK preparations and leave adapter choice open.

The [2020 author protocol](https://doi.org/10.1007/978-1-0716-0323-9_15)
again lists Apollo 324 for adapter and index addition in section 3.7. Note 30
allows other kits. Its paired-end example applies to that later protocol.

### Technical sequence retained in the named yeast archives

The paper describes a 215-base long-read subset and routine 141-base mapped reads. The sampled ENA R1 and Z4 submissions contain 225-base records. From the first 4 MiB of compressed data per run, 22,047 and 24,255 complete reads were inspected. Both archives contain the full TruSeq-compatible opposite sequencing arm followed by a six-base sample word and the complete P7 complement. The dominant Q20 words are `AGTCAA` for R1 and `ACTGAT` for Z4. The diagram depicts Z4 downstream of sonication and Apollo library preparation. [R1 run ERR525230](https://www.ebi.ac.uk/ena/browser/view/ERR525230) · [Z4 run ERR525438](https://www.ebi.ac.uk/ena/browser/view/ERR525438)

The exact ENA experiment identifies Z4#03 as a single-end HiSeq 2000
library and links sample ERS471287 (SAMEA2730361). The deposited filename
is `Galaxy3-[Z4_Lane2].fastqsanger.gz`. The library and filename suffixes
leave the physical flow-cell lane open. The NCBI package lists that FASTQ as
the sole original submission and records one 225-base read per spot with
zero length variance across 22,825,327 spots. The archive leaves
the acquisition cycles, sample-index cycles and full preprocessing
unassigned. The Apollo kit or program revision and Read 1-side primer
and outer arm remain open. No additional reads were sampled.
[ENA experiment XML](https://www.ebi.ac.uk/ena/browser/api/xml/ERX490673) ·
[ENA run XML](https://www.ebi.ac.uk/ena/browser/api/xml/ERR525438) ·
[NCBI full experiment package](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=1500470&rettype=full&retmode=xml)

The original Illumina table lists those words as indexes 13 and 25 with two additional member-specific bases before the P7 arm. The matched read-through has the P7 complement immediately after the six-base word in each sample. Additional calls commonly begin with a run of As after the full P7 complement. The native stock order, exact origin of the extra calls, and the 5′ Read 1-side arm remain open. The single-end reads give direct evidence for the opposite terminal interval only.

## Inferred P5/Read 1 arm (2026-12-20)

Following the 2026-12-20 decision on standard vendor chemistry, the
Read 1-side end is now drawn 🟡 inferred as the Illumina universal
P5/Read 1 arm, `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT`
(Illumina document 1000000002694 v22). Reasons: the P037482 Rev. A Apollo
PrepX ILM program uses end repair, dA tailing and ligation of TruSeq or
customer-supplied Illumina adapters; the Z4 read-through shows the full
TruSeq Read 2-side arm after a dA junction, and that arm's paired core is
the complement of the universal adapter's 3′ end; and the single-end reads
start in the insert, as expected with the standard Read 1 primer. The same
arm is also supplied by the universal PCR primer of the PCR-indexing designs
of the period. The TruSeq Read 1 site is computed on the construct.

🔴 Still open: the native adapter stock and route. ACTGAT sits directly
against the P7 complement in the reads, whereas the TruSeq LT indexed
adapter with that index (index 25) carries two extra bases there. A
customer-supplied full indexed adapter and a PCR-added index both remain
possible, and the Apollo step stays an unresolved boundary in the graph.
The acquisition cycles and index read also remain open.

## Unresolved-primer round (20 December 2026)

Re-checked the Read 1-side adapter question against the Illumina customer sequence letter
(2012-09-18, `.pdf.txt` line 453: TruSeq LT index adapter carrying ACTGAT is
`…CCAGTCAC ACTGAT AT ATCTCGTATG…`) and the Apollo 324 PrepX ILM guide P037482 Rev. A
(TruSeq v1/v2/LT or customer-supplied adapters). 🔴 The paper names Apollo 324 (IntegenX)
adapters and six-base barcodes but prints no adapter sequence, program revision or ligation
chemistry; the Z4 read-through places ACTGAT directly against P7, without the `AT` that
follows it in the printed TruSeq LT adapter, so the stock is not that Illumina adapter and
a PCR-added index cannot be excluded. The P5/Read 1 universal arm stays an inference shared
by every TruSeq-compatible design. The visible text now states this precisely instead of
"remain unresolved". Next evidence: Read 2 or Read 1 read-through into the P5 side is not
available from this single-end deposit.
