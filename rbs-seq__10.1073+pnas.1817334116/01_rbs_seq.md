# RBS-seq

Khoddami et al.(2019), *Transcriptome-wide profiling of multiple RNA modifications simultaneously at single-base resolution*. DOI https://doi.org/10.1073/pnas.1817334116 .

## Source identity and correction boundary

🟢 Published non-manuscript PMC6452723 main, provenance57, Fig1/chemical rationale63–89, Methods107–131; published SI original pnas.1817334116.sapp.pdf, methodspp3–6 and mechanistic-assay discussionpp9–11. Full-bundle scraper run; adapter-trimming strings and validation primers are not substituted for actual library oligos. Other data workbooks remain deferred. The follow-up below records the scoped Dataset S10 review.

The published [correction](https://pmc.ncbi.nlm.nih.gov/articles/PMC6500115/) adds NIH
grant R01 GM093099 to the acknowledgments. It leaves the experimental methods intact.
The 2026-10-30 audit's earlier retrieval failures are recorded in the source ledger.

## Distinct physical and copying paths

🟢 Complete BS/desulfonation workflow converts selected surviving RNA C to U, retains selected m5C, converts m1A to m6A by Dimroth rearrangement, and creates a stable pseudouridine-monobisulfite adduct. These changes do not replace RNA with its reported DNA base. A typed multi-site RNA helper preserves original residue identity and chemical state, allowing multiple modifications on one explicitly supplied synthetic molecule.

Copying RNA U gives complementary DNA A and reference-oriented T; copying m5C gives DNA G/referenceC; m6A derived from m1A gives DNA T/referenceA. Native m1A copy choices remain caller-supplied, not a deterministic mismatch. The selected single-Psi bypass path removes a position from cDNA, while the modified RNA residue and RNA length remain intact. Source also reports1–2base deletion signatures; the helper's single-site case does not predict every multi-base/ambiguous alignment outcome.

Source experiments show BS treatment alone does not create the characteristic Psi deletion signal: subsequent heated/Mg-containing library handling matters. The helper explicitly qualifies a selected heat/Mg-conditioned bypass path. Exact RNA sugar conformation and the Mg-assisted reorientation model remain mechanistic inference; source nucleoside structural data are not silently treated as a complete structure for every polymeric RNA site.

## Actual source workflow through sequencing

Three RNA fractions (small RNA, fragmented rRNA-depleted total RNA, fragmented poly(A) RNA) were prepared/processed separately; collective analysis is not a physical pooling step. About one-third of each was retained as NBS control. BS uses formamide95°C5min, then312µl5Mbisulfite stock plus3µl100mMhydroquinone stock in600µl total,50°C16h; the stock is not called a5M final reaction. NAP-10 cleanup is followed by mixing0.5ml sample with0.5ml2MTris stock pH9,37°C2h, then source ethanol recovery. The exact SI mixing instruction is retained rather than calling the diluted solution2M.

Antarctic phosphatase37°C30min/65°C5min precedes PNK+ATP37°C60min and RNeasy cleanup. Source v1.5 small-RNA3′adapter preannealing70°C2min precedes truncatedT4RNA-ligase2 reaction22°C1h with addedMgCl2. Separately heated5′adapter is ligated with T4RNA ligase20°C1h. SSII with source barcodedRTprimers, Phusion15cycles, AMPure cleanup, NaOH denaturation and HiSeq2000PE101 follow. The graph carries these known operations, including both BS/NBS branches, through reported sequencing metadata. Actual historical adapter/polymer/end/primer/index/run geometry and allocation of each relevant heat/Mg exposure remain unassembled; no later BID-seq buffer recipe is borrowed.

## Deferrals and lineage

Linked historical RNA-bisulfite and small-RNA library originals and independent
source review remain open. BID-seq explicitly cites RBS-seq for its Ψ-adduct
and deletion principle but changes chemistry and cytosine conversion. That
citation supports the scoped RBS→BID strategy relationship. The complete
library construction remains under review.

## Bounded physical-array correction with correction/geometry holds retained

The same closed published main and SI support actual molecular formamide,
sodium bisulfite and hydroquinone inputs, rather than condition-only labels.
The NAP-10 1 ml eluate is now physically divided into two 0.5 ml portions
before separate Tris desulfonation. Each actual preparation receives acetate
and GlycoBlue and is divided into three 377 µl precipitation portions. Six
independent precipitation/recovery operations each produce a 10 µl RNA
contribution, which are physically pooled afterwards into the source 60 µl
stock. This does not clone one completed reaction into supposed replicates.
Curator-written tube target inventories are declared independently of graph
node enumeration.

Thirteen focused checks pass. These physical corrections do not waive the
actual unread correction or complete library-geometry obligations. Both
`unread_correction` and `unreviewed_library_geometry` remain uncovered. The
previous actual correction HTTP/reCAPTCHA records remain history; no retry,
new failure or judgment that the correction is irrelevant was made. Remaining
RNA-fraction/control, adapter, RT/PCR stock, QA and full read-assembly scope
is still incomplete. There is no PAGE_FILE builder or finished-page claim.

Physical RNA residues and adducts retain their origins. A selected complementary
cDNA omission does not delete a Ψ-BS residue from RNA, and a native m1A copying
outcome is not silently predicted. No source absence claim follows from the
bounded pass.


## Correction and library handling review — 2026-12-03

The SI pp. 5–6 separates heating the RNA with the 3′ adapter before MgCl₂
addition from heating the 5′ adapter alone before ATP-dependent ligation.
These are explicit operations in the updated graph, with the Bioanalyzer
aliquot separate from the NaOH-denatured loading stock. None of those
steps assigns the exact conformational state of each Ψ adduct.

Dataset S10 sections A–C contain synthetic optimization RNA, oligos for
probing the deletion mechanism, and MiSeq validation amplicons and primers.
Their source-defined roles do not supply the actual transcriptome-wide
HiSeq library polymers. The historical adapter sequences and modifications,
barcoded RT and PCR geometry, and complete acquired run layout remain open.
This pass sampled no public reads.

## Transcriptome-wide trimming evidence and legacy adapter identity

🟢 The SI’s sequencing-library methods name Illumina v1.5 for the 3′ adapter
and an Illumina 5′ adapter. The same SI, p. 8, lists two transcriptome-wide
trimming strings, distinct from the MiSeq validation strings. The first
starts with `TGGAATTCTCGGGTGCCAAGG`. Illumina’s legacy oligo table instead
lists the v1.5 3′ adapter as `/5rApp/ATCTCGTATGCCGTCTTCTGCTTG/3ddC/`.
The methods identify a reagent while the analysis identifies a trimming
target. The actual 3′-end architecture remains open until those two records
can be reconciled. [Illumina legacy oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)

🟡 The second trimming string, `GATCGTCGGACTGTAGAACTCTGAAC`, is the reverse
complement in DNA notation of Illumina’s legacy `GUUCAGAGUUCUACAGUCCGACGAUC`
5′ RNA adapter. Together these sources support showing that candidate sequence
in the separately heated adapter, the selected ligation product and retained
RNA entering reverse transcription. The private page depicts one of the six
reported routes, bisulfite-treated poly(A) RNA. Complete study 3′ adapter,
barcoded RT and PCR geometry, and read-primer layout remain unresolved. No
public sequencing reads were sampled.

The published SI library Methods p. 6 specify a 10 µL aliquot of the
first-strand preparation for Phusion PCR. The graph now shows that aliquot
and the separate nucleotide, buffer and water inputs. It leaves the
remainder's fate and primer contacts open. The published correction changes
the funding acknowledgment and supplies no library amendment.
[PNAS correction](https://pmc.ncbi.nlm.nih.gov/articles/PMC6500115/)

## Physical preparation before bisulfite treatment

The SI partitions DNase-treated RNA into separate ribosomal-depletion,
poly(A) selection and small-RNA preparations. The selected poly(A) route
uses the named PolyA Spin kit's oligo(dT)25-cellulose and shows a compatible
poly(A) binding window. Elution supplies the selected RNA for fragmentation.
The ribosomal-depletion route also fragments RNA. The small-RNA route
proceeds directly to the split into treated and untreated material.
[Published SI](https://doi.org/10.1073/pnas.1817334116) ·
[NEB PolyA Spin procedure](https://www.neb.com/en-us/protocols/isolation-of-mrna-s1560)

The same 3′ adapter passes through joint heating into ligation. After
5′ ligation, an aliquot supplies the RT reaction. Dataset S10 presents
optimization, mechanistic and targeted validation oligos. The
transcriptome-wide RT and PCR primer orders remain open.
[Published SI and Dataset S10](https://doi.org/10.1073/pnas.1817334116)

🟢 The published SI, p. 6, specifies Bioanalyzer DNA-chip assessment, followed by NaOH denaturation and an adjustment printed as “15 pmol” before separate flow-cell lanes. The DNA chip consumes an analytical allocation separate from the stock sent to denaturation. Both complementary strands stay in the same loading preparation. The schematic preserves the printed unit and leaves loading volume and complete library sequences open.

### Candidate Illumina v1.5 ligation product

The vendor legacy table gives the preadenylated and ddC-blocked v1.5 3′ adapter named in the RBS-seq supporting Methods. The private page now shows the resulting candidate covalent junction to a selected RNA 3′ hydroxyl, with the terminal block retained and the activating group gone. The source's different trimming motif still prevents assigning this reference product as the native library. [Illumina legacy oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm).

### Membrane recovery before 3′ adapter ligation

The published SI Appendix names RNeasy MinElute cleanup and a 14 µL water eluate after RNA end repair. The QIAGEN handbook supports the conditional membrane-bound intermediate and separated flowthrough. The recovered RNA enters the joint heating step with the 3′ adapter. The handbook revision remains a comparator and does not settle the native adapter identity. [RNeasy MinElute handbook, January 2020](https://www.qiagen.com/en-US/resources/download/KitHandbook/hb-0486-004-hb-rny-minelutecleanup-0120-ww).

### Checkpoint 3720 source follow-up

Dataset S1 documents candidate calling and filtering, S2 documents GO enrichment, and S8 documents candidate-site validation. The selected transcriptome-wide route still needs the historical reverse-transcription and PCR input contacts. [Published supplemental datasets](https://pmc.ncbi.nlm.nih.gov/articles/PMC6452723/#supplementary-materials)

## 3′ ligation reagent contribution

The Supplementary Information Appendix, Sequencing-library preparation, names RNase inhibitor added alongside the magnesium, reaction buffer and truncated T4 RNA ligase 2 after heating RNA with the 3′ adapter. The graph accounts for this condition without changing the historical adapter and RT-primer uncertainty.
[Published SI Appendix](https://www.pnas.org/doi/suppl/10.1073/pnas.1817334116/suppl_file/pnas.1817334116.sapp.pdf)

## Conditional vendor RT primer contact

Illumina's obsolete Small RNA v1/v1.5 oligonucleotide table gives a 20-base RT primer that pairs to the suffix of its printed v1.5 adapter body. The RT detail shows this contact and the remaining terminal dideoxycytidine. The RBS-seq SI instead identifies the native reagent as a barcoded Illumina RT primer. The vendor view leaves the study stock, barcode and occupied contact unassigned.
[Illumina v1/v1.5 orders](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)

## Poly(A) acquisition records and unresolved RT order

GSE90963 identifies the poly(A) pair GSM2418443/GSM2418444. Their archive runs SRR5058078/SRR5058084 each have a mean 202 bases per paired spot and are listed as HiSeq 2500, while the published SI specifies HiSeq 2000 paired 101-cycle sequencing. The graph preserves the paired read lengths and records the model conflict. The authors’ linked RBSSeqTools repository inventory could be reached but its utility source listing could not be inspected in this pass. It has not been used to assign a trim interval, barcoded RT order or physical junction. No reads were sampled.
[GEO series and samples](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90963) · [Run metadata mirror](https://kb.yeolab.com/dataset/1480/) · [Author repository](https://github.com/HuntsmanCancerInstitute/RBSSeqTools)

## Alternative RT contact from the reported trim prefix

The first trim string in the published SI Appendix's bioinformatics section begins with the entire TruSeq Small RNA RA3 sequence. Illumina's TruSeq Small RNA table prints an RT primer complementary to that 20-base interval. The private RT detail shows this contact as a reference alongside the kit named in the wet methods. Neither source identifies the native barcoded RT primer, and a trimming pattern alone cannot assign the complete ligated adapter.
[Published SI Appendix](https://www.pnas.org/doi/suppl/10.1073/pnas.1817334116/suppl_file/pnas.1817334116.sapp.pdf) · [Illumina TruSeq Small RNA orders](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm)

## Conditional reference sequencing primer on the 5′ adapter copy

The original SI second trimming string supports the sequence of the 5′ adapter interval in complementary orientation. The Illumina v1/v1.5 table prints a sequencing primer whose 25-base 3′ suffix exactly matches that interval. The detail checks this partial pairing, leaving the primer’s upstream region unpaired in the example and the original run’s physical read primers unassigned.
[Published SI Appendix](https://www.pnas.org/doi/suppl/10.1073/pnas.1817334116/suppl_file/pnas.1817334116.sapp.pdf) · [Illumina v1/v1.5 oligos](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)

## RNA end eligible for 5′ adapter ligation

The SI Appendix places PNK with ATP upstream of the two adapter ligations. The second ligation geometry now shows a selected 5′-phosphorylated RNA as the partner of the candidate adapter's 3′ hydroxyl. The selected terminal chemistry leaves phosphorylation and ligation occupancy in the study population unassigned.
[Published SI Appendix, Sequencing-library preparation](https://www.pnas.org/doi/suppl/10.1073/pnas.1817334116/suppl_file/pnas.1817334116.sapp.pdf)

### Checkpoint 3960 source follow-up

The defining SI reports Bioanalyzer measurement of library concentration, followed by NaOH denaturation and adjustment to a 15 pmol lane input. The verified concentration result now accompanies the lane-adjustment operation while the physical QC aliquot stays outside the library. The source does not establish a loading buffer or volume beyond the stated input. [Published SI Appendix, High-throughput sequencing](https://www.pnas.org/doi/suppl/10.1073/pnas.1817334116/suppl_file/pnas.1817334116.sapp.pdf)

### Poly(A) processing after the lane

The defining paper, Bioinformatics Methods, describes adapter trimming and Novoalign mapping to standard and bisulfite hg19 reference indexes with chromosomes, scaffolds and splice junctions. It subsequently realigns selected small and repetitive RNA classes against a distinct reference. These operations apply to the observed reads and do not resolve competing physical adapter assignments. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6452723/)


### Checkpoint 13380

The SI Appendix supplies paired 101-cycle acquisition and distinguishes the primary library from separate analytical measurements. The private page now puts the acquired reads before the library reactions and moves the two Bioanalyzer views under a separate disclosure. The author-linked RBSSeqTools root lists a utilities directory, but its source listing could not be retrieved. No native adapter assignment follows from that inventory. [Published SI Appendix](https://www.pnas.org/doi/suppl/10.1073/pnas.1817334116/suppl_file/pnas.1817334116.sapp.pdf) · [Author repository](https://github.com/HuntsmanCancerInstitute/RBSSeqTools)

## SuperScript II source scope

The historical Invitrogen insert MAN0001342 (20 May 2010), pp. 2–3,
describes generic first-strand synthesis and treats RNA removal as
conditional. The published SI Appendix distinguishes the barcoded
Illumina primer for the sequencing library from the random hexamers for
targeted validation. The library graph retains the adapted RNA as an
independent molecule through RT and carries its depicted 5′ junction
forward. The actual barcoded primer, enzyme insert revision and occupied
primer geometry remain open.
[Published SI Appendix](https://www.pnas.org/doi/suppl/10.1073/pnas.1817334116/suppl_file/pnas.1817334116.sapp.pdf) ·
[Invitrogen insert](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/superscriptII_pps.pdf)

Illumina's September 2010 v1.5 guide identifies the 3′ adapter reagent
as part 15000263. The original component table prints its 5′ preadenylation
and terminal dideoxycytidine. The study supplement names v1.5 in the
preparative step and gives a distinct, TruSeq RA3-compatible trimming
prefix. The native occupied junction remains open. The cached original
SRR5058078 XML establishes fixed 101-base mates on HiSeq 2500, while
the preparative supplement names HiSeq 2000.
[Illumina legacy guide](https://www.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_legacy/SmallRNAv1.5_SamplePrep_Guide_15002615_E.pdf)
[Illumina original oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/OligoSeqsSmallRNA.htm)

## Library geometry drawn as TruSeq Small RNA chemistry — 2026-12-22

🟢 Illumina's v1.5 guide (15002615 Rev. E, p. 1) says v1.5 libraries
"should be loaded only on single‐read flowcells". Its 3′ adapter is the
P7-arm sequence itself, so it gives no Read 2 site. The published SI
reports paired 101-cycle sequencing (p. 6), and SRR5058078 has two
101-base mates. 🟢 The first SI trimming string (p. 8) is
`TGGAATTCTCGGGTGCCAAGG` + `AACTCCAGTCAC`. That is TruSeq Small RNA RA3
followed by the RPI arm. The second string is the reverse complement of RA5.

🟡 The page therefore draws the library as inferred TruSeq Small RNA
chemistry (named kit family: Illumina TruSeq Small RNA, standard vendor
chemistry under the 2026-12-20 rule). The parts are the adenylated RA3
3′ adapter, the RA5 5′ adapter, RTP on RA3, RP1 and the indexed RPI
family. Read 1 starts from RA5 and Read 2 from the RPI arm. The SI's
naming of the v1.5 3′ adapter is a published discrepancy shown on the
page and in the register. The SI's "barcoded RT primers" are not
printed. In the TruSeq kit the index enters with RPI, and either
placement gives the same final library. The sample index is carried but
no index read is reported, because each library had its own lane. An
optional bounded read check of SRR5058078 Read 1 3′ ends would confirm
the 3′ adapter. That check was not run in this round.

## Read check of the 3′ adapter (2026-12-22)

Bounded sample: the first 20,000 spots of SRR5058078, both 101-base mates. The download script, reads and manifest are in `/husky/temp/rbs-seq_reads/`, outside the repository.

- 🟢 (read observation) Mate 2 reads through `TGGAATTCTCGGGTGCCAAGG` (TruSeq Small RNA RA3) in 18,850 of 20,000 reads. Its continuation is the same in 16,790 reads: `AACTCCAGTCAC`, a 6-nt index (`CTTGTA`), then `ATCTCGTATGCCGTCTTCTGCTTG`. That is the RA3 → indexed RPI primer → P7 layout.
- 🟢 (read observation) Mate 1 reads through `GATCGTCGGACTGTAGAACTCTGAAC` and then `GTGTAGATCTCGGTGGTCGCCGTATCATT`. These are the reverse complements of the RA5 5′ adapter and of the P5/RP1 end.
- 🟡 Consequence: the reads confirm the inferred TruSeq Small RNA library, with RA5, RA3 and the indexed RPI primer. They rule out a v1.5 single-read 3′ adapter, so the SI's "v1.5" name stays a declared discrepancy. In the deposit, mate 1 is the read primed from the RA3 side, which is TruSeq Small RNA Read 2. The SRA mate numbering is therefore swapped relative to the drawn Read 1/Read 2. The index read was not deposited.
