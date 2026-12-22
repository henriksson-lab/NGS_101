# LIGR-seq — research notes

Defining source: Sharma *et al.*, [10.1016/j.molcel.2016.04.030](https://doi.org/10.1016/j.molcel.2016.04.030).

## Evidence used

- 🟢 LIGR-seq means LIGation of interacting RNA followed by high-throughput sequencing.
- 🟢 AMT photocrosslinking retains base-paired RNA duplexes; RNase R is used to deplete uncrosslinked linear RNA.
- 🟢 Proximity ligation joins the two RNA partners before crosslink reversal and cDNA library construction.
- 🟢 Step order (Experimental Procedures, coauthor-hosted PDF text lines 520–545; Supplemental Experimental Procedures lines 798–853; Figure 1A legend lines 249–251; Results lines 212–223): 293T cells + 20 µg/ml AMT, 365 nm for 30 min on ice → TRI-reagent extraction, TURBO DNase I → Ribo-Zero Gold depletion (4 µg) → limited S1 nuclease digestion of 400 ng (30 min room temperature, phenol–chloroform stop) → circRNA ligase (Epicentre) on 50 ng: 2 min 85 °C denaturation, ice, ATP + ligase 1 h 60 °C → RNase R (10 min 37 °C), phenol–chloroform, ethanol → 254 nm 10 min on ice, ethanol precipitation removes AMT → SMARTer stranded library. **Ligation precedes RNase R.**
- 🟢 Library preparation (Supplemental lines 838–853): "SMARTER strand library preparation kit (Clontech)" with modifications; first-strand primer adds a 5′ universal sequence; the RT adds nucleotides that anneal a universal forward primer for second-strand synthesis; PCR with primers to both added sequences, the reverse primer carrying a barcode index; 20 cycles (replicate 1) and 17 cycles (replicate 2); AMPure SPRI at 1:2 sample:beads after RT and PCR; 6% TBE PAGE, products above 200 nt excised and eluted overnight; Bioanalyzer check.
- 🟢 RNase R also resists circular ligation products (Figure S1A legend, lines 695–698), and Aligater detects circular products as concatemers of the two RNAs (Figure S1C, lines 708–710).
- 🟡 Model correction (2026-10-17): the previous schematic enriched with RNase R before ligation and drew a dual-indexed TruSeq shell with a dA ligation junction and 8-nt i5/i7 windows. None of that is supported: the source ligates first, and the cited kit is a SMART template-switching PCR library "without the need for … adapter ligations" (2013 components list). The library is now a role endpoint with the random barcode and kit index as structured features.
- 🟢 The paper describes a first-strand primer that adds a universal sequence, terminal-transferase activity followed by a universal second-strand primer, and indexed PCR. Its analysis explicitly trims a 5′ random barcode from single-end strand-specific reads.
- 🟢 The available 2013 Clontech *Product Components List* for catalog numbers 634836–634839 says the kit includes SMARTer Stranded RNA-Seq components and an Illumina Indexing Primer Set for Illumina-compatible libraries. Its second page points to a separate user manual.
- 🟢 An online transcript of the 2014 Clontech *SMARTer Stranded RNA-Seq Kit User Manual* (revision 050714, pp. 6–8) marks its SMARTer Stranded Oligonucleotide and N6 primer as proprietary sequences. It prints the twelve six-base Illumina Indexing Primer Set barcode values, including `ATCACG` for index 1. The original vendor PDF is unavailable in this source bundle. A 2019 Takara revision confirms the same kit family and lists a distinct HT index set; neither revision identifies which kit generation or index the LIGR-seq study used.
- 🟡 Not drawn: the proprietary SMARTer Stranded oligonucleotide and N6 primer. The complete reverse PCR primer and its insert-side junction are inferred from read-through (2026-12-20 section below). The two positive runs provide positive evidence for the selected index cores and P7-side interval below.

## Historical universal PCR primer

Sharma’s Supplemental Experimental Procedures, lines 838–853, names
the Clontech SMARTer stranded kit and describes indexing on the reverse
PCR primer. The 2013 components list (catalogue 634836–634839, p. 1)
identifies its Illumina Indexing Primer Set. The
[2014 Clontech manual 050714](https://doczz.net/doc/6546668/smarter%C2%AE-stranded-rna-seq-kit-user-manual),
pp. 6–8, lists a universal forward PCR primer and twelve indexed
reverse primers in this set. [Takara indexing FAQ 17](https://www.takara.co.kr/web01/product/productList.asp?lcode=D190704)
specifies that the universal forward PCR primer in the single-index
634836–634861 family matches the Illumina TruSeq Universal Adapter.
The [contemporaneous Illumina oligo document](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf)
(v00, “TruSeq Single Indexes”) prints its sequence.

🟡 The scheme draws 5′-{{= chem.P5_PRIMER.top }}-3′ as the inferred
universal forward **PCR** primer and carries its sequence into the
amplicon. The single-index vendor family matches the source’s reported
reverse-primer indexing. The exact study catalogue number, kit revision,
and primer’s initial contact on precursor cDNA remain open.

The earlier universal oligo is a separate reagent. Sharma describes it
as an annealed primer for second-strand cDNA synthesis. The 2014 kit
manual pp. 4–5 instead depicts the reverse transcriptase copying the
SMARTer oligonucleotide into first-strand cDNA. Sharma reports using
the kit with modifications. The model preserves the paper’s step
description and leaves the proprietary switch and priming strands open.
The [GSE80167 record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE80167)
identifies Illumina NextSeq 500 and distinguishes the 293T treatment groups.
The author’s [Aligater snapshot](https://github.com/timbitz/Aligater/tree/c9a1d16339eaa2cb2775aa64ff4b5aef44d7fa22)
aligns prepared FASTQ and can accept per-read barcode metadata during
reclassification. It supplies no trim length for these libraries.

## Protocol boundary

The page retains LIGR-seq's RNase R selection rather than presenting a generic RNA-duplex family schematic.

The 2014 manual p. 12 describes three leading bases from the SMARTer
oligo in its standard workflow. The modified paper reports a leading
random barcode, and the deposited sequences have variable lengths. The
diagram shows a candidate Read 1 entry at that leading interval without
assigning its length, exact molecular origin, or the instrument cycle count.
The article’s printed sequence list covers RNase-protection and RT-qPCR
validation primers. [2014 SMARTer manual, pp. 7 and 12](https://doczz.net/doc/6546668/smarter%C2%AE-stranded-rna-seq-kit-user-manual)

### P7-side read-through

The bounded check read the first 4,096 reads of each positive ENA FASTQ.
SRR3361013 matches GSM2113739, positive replicate 1. SRR3361017 matches
GSM2113743, positive replicate 2. The reads ranged from 32 to 150 bases in
the first subset and 26 to 155 in the second. Exact matching found the
complete P7-complement sequence in 14 and 47 reads, respectively. Ten
reads in replicate 1 and 44 in replicate 2 showed the immediately upstream
index cores `TGACCA` and `ACTTGA`. These match Clontech index 4 and 8.
Each run had two exact reads spanning the shared 28-base arm suffix,
its respective index and the complete P7 complement. The diagram shows
the replicate 2 interval inferred onto the strand reported by Read 1.
A larger 2026-12-20 sample (below) extends this to the full 34-base arm. Any separate
index-read acquisition remains open.
[ENA positive replicate 1](https://www.ebi.ac.uk/ena/browser/view/SRR3361013) [ENA positive replicate 2](https://www.ebi.ac.uk/ena/browser/view/SRR3361017)

## Bounded source pass 2026-10-17 (round breadth-first-12)

Inspected: coauthor-hosted article + Supplemental Experimental Procedures PDF (Results lines 210–230, Figure 1A legend 249–251, Discussion 483–498, Experimental Procedures 520–556, Figure S1 legend 690–725, Supplemental Experimental Procedures 798–866); 2013 Clontech components list for 634836–634839 (whole file). Publisher full text remains a manual download (manifest). Not followed: 2014/2019 SMARTer manual originals (both manifest rows HTTP 403), RNase R and psoralen predecessor references, GEO GSE80167 run metadata for read length.


## Native graph migration — 2026-10-18, batch02

This pass re-read the manifest-identified coauthor article plus complete supplement
(`Sterne-Weiler_MolCell_2016.pdf.txt`, Methods520–545, FigureS1A/C690–710,
Supplemental Experimental Procedures798–866). The bundle scraper found validation
oligos, whose source context was checked; they are not assigned as library reagents.
No vendor manual or predecessor was newly inspected.

The module now owns its metadata, molecular states, endpoint and reviewed-target list.
Unknown RNA lengths and paired extent are role tokens; no shared 24-base partner
recipe remains. The diagram distinguishes a representative linear chimera and the
source-reported circular class without inventing a closure sequence. DNase/RNaseR
hydrolysates and RT RNA-template recovery remain molecular or unresolved rather
than automatic physical discards. The PCR uses the actual cleaned cDNA state.
The source reports single-end reads and random-barcode trimming; index acquisition,
read length, native kit oligos and first-cycle copying remain unassigned.

**Published size wording:** Supplemental Library Preparation says the 1:2
sample:beads ratio obtains fragments **<100bp**, while the next paragraph selects
products **above200nt** by PAGE. The `<100` mark was verified in the rendered
original PDF page21; the above200nt text is on page22. The public schematic shows
both locations and values. The model uses the printed bead ratio without claiming
a SPRI size cutoff and retains the explicit final PAGE threshold. Whether the
<100bp phrase describes retained or excluded material remains unresolved.

This is a bounded ownership/native-graph migration, not a complete source review
or acceptance of missing information. Deferred targets remain the source-specific
kit revision/primers, read/index acquisition, RNaseR/psoralen linked originals,
and complete native copying/ligation/recovery proof.

### Final bead cleanup, gel selection and size verification

The [defining Supplemental Experimental Procedures, Library Preparation](https://doi.org/10.1016/j.molcel.2016.04.030) describe AMPure cleanup of the PCR product, selection of products above 200 nt on PAGE, and Bioanalyzer verification. The graph now treats these as separate operations. It retains the printed bead ratio without assigning a cutoff to the ambiguous SPRI size wording.

The second-strand view retains the first strand and separates the copied contribution with its universal primer sequence. The exact register remains unassigned. The indexed amplicon view continues through the PAGE-selected library and sequencing allocation.

## Unresolved-primer round, 2026-12-20 — read-through extended to the full Read 2 arm

A second bounded read sample used the first 200,000 reads of each positive run
(ENA SRR3361013, SRR3361017; FASTQ subsets under `$CHEM_DATA/reads/ligr-seq/`, outside the
checkout). Reads carrying the replicate index plus the complete P7 complement
(`TGACCA`/`ACTTGA` + `ATCTCGTATGCCGTCTTCTGCTTG`: 845 and 2,291 reads) were anchored at the last
`AGATC` before the index. In 672/845 and 1,703/2,291 of them the interval is 33 bases. It is
the 34-base TruSeq Read 2 complement `AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC` with one base missing.
The missing position varies between reads and is not tied to a fixed read cycle. Each position
of the 34-base sequence is present in most reads, and the bases before `AGATC` vary as insert
sequence does. No read in either subset carries the complete 34-mer exactly. This explains why
the earlier exact-match check stopped at 28 bases. The cause of the one-base deficit (oligo
synthesis, deposit processing or base calling) is not established.

🟡 The model now draws the full TruSeq Read 2-side arm directly after the insert. It uses the
complete TruSeq-style indexed reverse primer
5′-CAAGCAGAAGACGGCATACGAGAT-[index rc]-GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT-3′,
inferred from the read consensus together with the Takara FAQ 17 TruSeq compatibility statement.
The former "remaining reverse-primer-side junction bases" placeholder was removed.
The SMARTer Stranded N6 primer and SMARTer oligonucleotide remain undrawn because the 2014
Clontech manual marks them proprietary. The page labels now say this instead of "sequence not printed".
PCR cycle numbers moved from the polymerase label into a condition input.
