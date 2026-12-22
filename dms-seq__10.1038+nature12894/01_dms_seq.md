# DMS-seq

**Defining source:** Rouskin *et al.*, *Nature* (2014), doi:10.1038/nature12894.
The [MIT-hosted final Nature reprint](https://compbio.mit.edu/publications/Rouskin_Nature_14.pdf)
and associated manuscript were checked against one another.

## Evidence used

- 🟢 DMS modifies solvent-accessible A and C and blocks reverse transcription.
- 🟢 The final Methods specify Zn²⁺ fragmentation, 60–70-nt RNA selection, PNK
  end repair, linker-1, and recovery of cDNA extensions 25–45 nt above the
  RT primer. CircLigase closure and PCR precede HiSeq 2000 sequencing.
- 🟢 In-vivo, refolded in-vitro and denatured controls distinguish cellular structure and bias.
- 🟡 Selected study-specific PCR and sequencing-primer geometry remain unassigned; the modified predecessor does not establish those choices.

The final Methods agree with Figure 1a on both size windows. The
associated PMC3966492 manuscript instead says 60–80 nt and 25–50 nt.
The updated schematic follows the final Methods and shows the original
RNA–linker template alongside the new cDNA until cDNA gel selection.

Read 1 in the matched in-vivo yeast replicate GSM1115749 (SRX261045,
SRR815612) is single-end on HiSeq 2000. NCBI reports one fixed 50-base
read per spot. The authors’ GEO record specifies CASAVA 1.7 base calling
and Bowtie alignment of the first 25 stored bases. Reads are aligned to
ribosomal RNA first. The remaining reads are aligned to the yeast genome,
where alignments must be unique and mismatch-free. The processed tracks
report the modified A or C coordinate using one-based numbering. The
alignment window starts at the stop-derived end of the stored insert.
The cycle schedule, physical primer register and index
acquisition remain open.
[GEO sample SOFT](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1115749&targ=self&form=text&view=full) ·
[NCBI run XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR815612&rettype=full&retmode=xml)

The original file entry in the exact SRR815612 run XML is
`TGACCA2July12Fu.txt.gz`. The exact second in-vivo yeast replicate
(GSM1115750, SRR815613) uses the same prefix in its original submitted FASTQ,
`TGACCA1une12Yea.txt.gz`. The repeated label leaves the physical index
register, acquired index and PCR stock open.
The normalized archive reports one 50-base read per spot.
[Replicate 1 NCBI run XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR815612&rettype=full&retmode=xml) · [Replicate 2 NCBI run XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=365926&retmode=xml)

The cited ribosome-profiling original lists indexed PCR examples in Table 2
and explains how the observed index is related to the ordered primer.
The yeast archive label `TGACCA` and its reverse complement `TGGTCA` are
absent from that table's forward index examples. The label alone leaves
selection of a native primer family open.
[Ingolia et al., 2012, Reagents and Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3535016/)

## Read-through evidence for the selected yeast library

In [SRR815612](https://www.ebi.ac.uk/ena/browser/view/SRR815612), all 4,096 sampled spots from in-vivo yeast replicate 1 (GSM1115749) contain one deposited 50-base read. The complete linker `CTGTAGGCACCATCAAT` appears in 790 of spots 1–2,048 and 822 of spots 2,049–4,096. In both batches its median start is cycle 31. Five reads extend through the complete linker into the same adjacent 21 bases, `TCGTATGCCGTCTTCTGCTTG` (three from the first batch and two from the second). Every read with at least 16 bases after a complete linker in these samples matches the first 16 bases of that continuation (ten and four reads).

The drawing marks the RNA-sense read direction from the stop-derived boundary toward the linker. The longer adjacent 21 bases match the end of the P7 reverse complement. Their physical origin, the complete arms and index structure, the ordered PCR oligos, the occupied sequencing-primer site and acquisition cycles remain open. The physical linker reagent contains 18 nucleotides, including the terminal dideoxycytidine denoted by `/3ddC/`. The sequenced interval contains the 17 bases preceding that block, followed by T in the P7-matching region. [IDT /3ddC/ modification entry](https://www.idtdna.com/site/Catalog/Modifications/Product/1175)

Sampling used SRA Toolkit 3.1.1 `fastq-dump -N FIRST -X LAST --split-spot --stdout SRR815612`. The two contiguous, disjoint spot windows were counted separately by exact linker match and contiguous suffix, with no additional trimming. The paper describes alignment filtering for the yeast reads. Its cited 2009 method describes post-acquisition alignment and length inference for a different poly(A)-tailed library. The 2012 library predecessor specifies the matching ligation linker and a circularization-compatible RT primer. The repeated linker-bearing tail establishes that this part of the adapter is still present in the sampled deposit. The preceding note records the earlier metadata-only review. [Published methods](https://compbio.mit.edu/publications/Rouskin_Nature_14.pdf) · [2012 source](https://doi.org/10.1038/nprot.2012.086) · [2009 alignment supplement](https://genetics.bwh.harvard.edu/courses/Biophysics205_2017_archive/Papers/All_papers/Ingolia_2009_supp.pdf#page=5)

### Boundary review for the selected yeast replicate, 2026-12-19

- The source-written linker is 17 bases before its terminal ddC. The prior
  note’s 16-base count was a transcription error. The sampled requirement of
  at least 16 bases **after** the linker is unchanged.
- The five 50-base reads that contain the full 17-base linker and adjacent
  21-base P7-matching region have room for at most 12 bases before the linker.
  The published yeast route targets cDNAs 25–45 bases longer than the RT primer.
  The read-through observation is shown separately from the depicted retained-band
  duplex. The origin of the short interval and whether it represents a
  minor library class remain open. No reads were resampled in this pass.
- The cited Ingolia RT oligo has the same linker-complementary end, followed
  in read orientation by `AGATCGGAAGAGCACACGTCT` over the next 21 bases if that
  block is preserved. The deposited motif here is `TCGTATGCCGTCTTCTGCTTG`.
  The compared RT oligo and indexed PCR design therefore remain a predecessor
  reference. The data support the adjacent motif without assigning a whole
  adapter arm or the original instrument primer.
- Rouskin’s dissertation, Chapter 1 Library Generation and Sequencing,
  repeats the associated manuscript’s 60–80 nt and 25–50 nt intervals
  and describes PCR without specifying the yeast oligos. The diagram
  follows the final Nature methods’ 60–70 nt and 25–45 nt intervals.

### Native linker overlap follow-up

Rereading the same 4,096 archived spots with the previously reviewed
procedural sources, an exact scan placed the complete linker after at
least 25 sequence bases in 763 reads from spots 1–2,048 and 805 from
spots 2,049–4,096. Of those with room for eight more bases, 20 of 20 and
17 of 17 contain `TCGTATGC` immediately after the linker. Six-base
matches were 155 of 155 and 143 of 144. A 50-base stored read can show at
most eight bases following a complete 17-base linker and a 25-base
prefix. All 37 reads with the eight-base overlap therefore have exactly
25 bases before the linker. The compatible duplex shows this observed eight-base interval
and keeps its origin and physical termini open. The five 21-base
matches belong to the separate shorter-prefix class.
[Selected native yeast run SRR815612](https://www.ebi.ac.uk/ena/browser/view/SRR815612)

Ingolia 2011 provides an older construction cited by the 2012 library
predecessor. Its Supplementary Experimental Procedures (printed p. S2)
give the terminal `CAAGCAGAAGACGGCATACGAATTGATGGTGCCTACAG` block of the
linker-binding RT primer oNTI225-Link1 and the reverse PCR primer oNTI231,
`CAAGCAGAAGACGGCATACGA`. The reverse complement of the RT block gives the
complete linker and all 21 observed downstream bases. The PCR primer
accounts for the same adjacent 21 bases. The reference string printed in
Footprint Sequence Alignment (p. S3) also gives the full match and includes
two further `A` bases after it. The yeast observations establish no such
continuation and do not resolve whether the matching bases came from RT,
PCR or both. The retained-band model continues to show its direct
eight-base support. The stop-side primer contact and both physical ends
remain open. No reads were resampled in this follow-up.
[Ingolia 2011, Supplementary pp. S2–S3](https://genetics.bwh.harvard.edu/courses/Biophysics205/Papers/All_papers/Ingolia2011.pdf#page=16)

The selected RNA diagram shows the internal window `GGUUCUAAGA` from
the source’s RPL33A structure in Fig. 3a, positions 3–12. This provides
a native RNA example through 3′ dephosphorylation and linker ligation.
The particular fragment endpoints and their relationship to the sampled
stop reads remain open. The GEO and paper differ in the stated quench
component percentages and sacCer2 assembly revision label. The selected
procedure follows the final published preparation and records the
author-deposited read processing separately.
[Nature version of record, Fig. 3a and Methods](https://compbio.mit.edu/publications/Rouskin_Nature_14.pdf) ·
[Author GEO sample SOFT](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1115749&targ=self&form=text&view=full)

Beaudoin and colleagues’ 2018 DMS-seq workflow cites and modifies the
original method and retains its 25–45-base cDNA selection. Its own
Supplementary Table 1 specifies barcoded linker stocks, four random
bases at the 5′ end of the RT primer and an indexed reverse PCR primer.
That RT primer has the same 17-base linker contact as the predecessor
but would give a different immediate continuation if its terminal
block were retained. This comparison does not assign the yeast stocks.
[Downstream version of record](https://compbio.mit.edu/publications/Beaudoin_NatureStructural%26MolecularBiology_18.pdf) ·
[Downstream Supplementary Table 1](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41594-018-0091-z/MediaObjects/41594_2018_91_MOESM3_ESM.xlsx)
  [Final Nature reprint](https://compbio.mit.edu/publications/Rouskin_Nature_14.pdf) · [Ingolia original](https://doi.org/10.1038/nprot.2012.086) · [Rouskin dissertation](https://escholarship.org/content/qt2f6600pg/qt2f6600pg.pdf) · [SRR815612](https://www.ebi.ac.uk/ena/browser/view/SRR815612)

## Cited library-primer source

🟢 The DMS-seq Methods explicitly call the library preparation a modified version of Ingolia *et al.*'s ribosome-profiling protocol, [doi:10.1038/nprot.2012.086](https://doi.org/10.1038/nprot.2012.086). That protocol (PMC3535016, “Reagents”) prints the same `/5rApp/CTGTAGGCACCATCAAT/3ddC/` linker and a circularization-compatible RT primer:

`5′-(Phos)-AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGC-(SpC18)-CACTCA-(SpC18)-TTCAGACGTGTGCTCTTCCGATCTATTGATGGTGCCTACAG-3′`

It also prints a forward library PCR primer, `5′-AATGATACGGCGACCACCGAGATCTACAC-3′`, and indexed reverse-primer pattern, `5′-CAAGCAGAAGACGGCATACGAGATNNNNNNGTGACTGGAGTTCAGACGTGTGCTCTTCCG-3′` (the source separates `AC GTG` typographically). The N run is the reverse complement of the Illumina index.

🟡 The cited Ingolia RT primer ends with the reverse complement of the same published linker. The schematic now shows that checked local contact as a reference and carries its inferred 17-base primer interval into the selected cDNA and circle.

🟡 RT primer reconstruction (2026-12-20, unresolved-primer round). The drawn cDNA and circle now carry an inferred full RT primer instead of an unassigned placeholder: `/5Phos/AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGC/iSp18/CACTCA/iSp18/CAAGCAGAAGACGGCATACGAATTGATGGTGCCTACAG`. The 5′ 49 bases are the cited Ingolia 2012 RT primer's; their reverse complement is the stop-side Read 1/P5 end already drawn on the library. The Sp18–CACTCA–Sp18 order is printed identically in Ingolia 2012 and in Ingolia 2011 oNTI225-Link1 (Supplementary p. S2). The 21 bases before the linker contact are oNTI225-Link1's terminal block `CAAGCAGAAGACGGCATACGA`; its reverse complement follows the linker in SRR815612 reads, whereas the 2012 primer would place a TruSeq adapter there. This hybrid is the minimal design consistent with the cited method and the deposit. Rouskin *et al.* print no RT order, so the whole primer is marked inferred; whether the read-through bases came from RT or PCR, and the PCR primer orders, remain open. Rouskin *et al.* describe a modified predecessor and print only the linker.

## Construct logic

The library preserves a termination coordinate rather than a full RNA fragment. A read end
immediately before A or C reports a DMS adduct; relative counts measure accessibility.

## Bounded curation round 4 (2026-10-16)

Inspected: Published PMC3966492 JATS42–60, DMS modification, Library Generation and sequencing.

Changed T4PNK end treatment to 3-prime dephosphorylation rather than phosphorylation; named SuperScriptIII52°C RT and 8–10 PCR cycles. Replaced unsupported broad primer-absence wording with unassigned model geometry.

Deferred: Original predecessor library protocol and source primer list, explicit 60–80nt RNA/25–50nt-above-primer cDNA gel selections, RNA recovery and exact read acquisition. This pass does not establish a complete source review or publication-wide absence.

## Local validation migration (2026-10-18)

Re-read PMC3966492 Methods text lines 48–58 and ran the source-bundle oligo
scraper. The graph follows the in-vivo 30 °C yeast branch: DMS treatment now precedes
quenching, RNA extraction and poly(A) selection. That earlier graph used the
associated manuscript's 60–80-nt RNA gel selection and stopped-cDNA band 25–50 nt
above RT-primer size, with their physically excluded fractions.

The linker reagent includes its terminal dideoxyC nucleotide as well as the printed
5′ rApp/3′ ddC end modifications. Its single-strand donor geometry and the RNA–linker
junction are explicit. SuperScript III, CircLigase and eight to ten PCR cycles are
local declarations. The actual selected RT/PCR members, circle junction, indexing
status and read acquisition remain unassigned; a modified predecessor method does
not establish those study-specific choices. PCR uses its incoming circle boundary,
without substituting the expected library as the substrate.

Verification: source-exact modified-linker test, native graph/page, source guard,
pairing and scoped chemistry pass. This migration leaves reaction relations and
the remaining source targets open; it is not a full chemistry or absence audit.

## Circle topology follow-up

The original Fig. 1a (PMC PDF, page 12) and Library Generation Methods show the selected first-strand DNA closing before PCR. The delegated Ingolia Methods identify a phosphorylated RT primer in Reagents and direct first-strand CircLigase closure in steps 45–46. The graph now joins the selected strand’s 3′ hydroxyl to its 5′ phosphate and passes that same ssDNA circle to PCR. The reviewed sources leave its terminal base identities and the DMS-seq-specific PCR sites open. [Defining paper](https://doi.org/10.1038/nature12894) · [Cited procedural original](https://doi.org/10.1038/nprot.2012.086)

Figure 1a labels the windows as 60–70 bp and 25–45 bp. The final
Library Generation Methods specify the RNA and cDNA-extension windows
in nucleotides and supersede the wider ranges in the associated
manuscript. [Final paper](https://compbio.mit.edu/publications/Rouskin_Nature_14.pdf)

## RNA gel recovery follow-up

Library Generation (PMC3966492, Methods line 54) specifies stopping the fragmentation
reaction and immediately chilling the mixture before PAGE. The selected RNA is
eluted from crushed gel, precipitated and resuspended before PNK treatment. The
Methods refer back to the same recovery procedure for linker-ligated RNA before
reverse transcription. The graph shows these two RNA recoveries independently of
the subsequent size selection of truncated cDNA. [Defining paper](https://doi.org/10.1038/nature12894)

## DNA continuity through reverse transcription and PCR

The reverse-transcription product shows the existing RNA–DNA-linker
template alongside the new stop cDNA. The cDNA fraction becomes the
retained material at the subsequent denaturing gel selection. The
circularization step closes that selected first strand. The PCR product
shows the copied stop-cDNA interval between symbolic Illumina-compatible
ends. The defining Methods leave the exact study primer junctions and
the hybrid occupancy after reverse transcription unassigned.
[Defining paper, Library Generation](https://pmc.ncbi.nlm.nih.gov/articles/PMC3966492/)

## Fate of the first-strand DNA

In the final Nature Methods, the modified RNA carries the 3′-blocked DNA
linker into reverse transcription. The new first-strand DNA and the original
RNA–DNA-linker population are shown separately in the RT output. The selected
band contains first strands 25–45 nt longer than the primer. The original
tagged RNA is outside that band. The selected first-strand interval is drawn
through CircLigase closure and into the PCR duplex. The supporting disclosure
identifies the excluded RNA and shows the possible unallocated original circles
after amplification.

Exact archive XML for SRR815612 identifies Saccharomyces cerevisiae, in-vivo
replicate 1 (GSM1115749), and HiSeq 2000. One stored read has mean 50 bases
with SD 0. The archive leaves the physical cycle schedule and index acquisition
open. The earlier linker/P7 read-through result supplies the adjacent sequence
evidence. [Final Nature reprint](https://compbio.mit.edu/publications/Rouskin_Nature_14.pdf) · [SRR815612](https://www.ncbi.nlm.nih.gov/sra/SRR815612)

The open route follows the recovered RNA fraction through library preparation
and HiSeq 2000 loading. The yeast GEO record uses the first 25 of the 50 stored
bases for alignment and counts stops at A and C. Its processed coordinates
report the modified RNA base. [GEO sample GSM1115749](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1115749)

The lead author's [2014 dissertation](https://escholarship.org/uc/item/2f6600pg),
chapter 2, reproduces the yeast study and identifies the same GSE45803 deposit.
Its Methods retain the manuscript-era 60–80-nt RNA and 25–50-nt cDNA-extension
windows. Use the final Nature version's 60–70-nt and 25–45-nt windows for
this diagram. The thesis's chapter 2 leaves the yeast RT and sequencing
primer orders open.

## Library ends (sequencing-ends repair, 2026-12-20)

🟡 The drawn library now has resolved termini, all marked inferred. Two sources support them: the
read-through in SRR815612 (the 21 bases after the linker equal the reverse complement of the first 21
bases of the standard Illumina P7, with no index window between linker and P7) and the cited Ingolia 2012
Reagents (RT primer first 49 bases plus forward PCR primer `AATGATACGGCGACCACCGAGATCTACAC` give the reverse
complement of the standard P5/TruSeq Read 1 primer at the stop side). The HiSeq 2000 flow cell requires
P5 and P7 at the molecule ends, so these are standard-vendor chemistry drawn inferred under the 2026-12-20 rule.
Remaining open: the Rouskin-specific RT and PCR orders (a modified predecessor), the index window beyond
the observed 21 P7 bases (the archive label TGACCA is not shown to be a physical index), index
acquisition and the cycle schedule. A native yeast stock list or run record would resolve these.
