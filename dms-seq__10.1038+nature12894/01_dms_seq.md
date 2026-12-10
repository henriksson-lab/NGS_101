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
SRR815612) is single-end on HiSeq 2000. ENA reports a mean of 50
deposited bases per read. The cycle schedule, physical primer register
and index acquisition remain open. No reads were sampled.
[GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1115749) ·
[ENA run](https://www.ebi.ac.uk/ena/browser/view/SRR815612)

## Read-through evidence for the selected yeast library

In [SRR815612](https://www.ebi.ac.uk/ena/browser/view/SRR815612), all 4,096 sampled spots from in-vivo yeast replicate 1 (GSM1115749) contain one deposited 50-base read. The complete linker `CTGTAGGCACCATCAAT` appears in 790 of spots 1–2,048 and 822 of spots 2,049–4,096. In both batches its median start is cycle 31. Five reads extend through the complete linker into the same adjacent 21 bases, `TCGTATGCCGTCTTCTGCTTG` (three from the first batch and two from the second). Every read with at least 16 bases after a complete linker in these samples matches the first 16 bases of that continuation (ten and four reads).

The drawing places the RNA-sense read from the stop-derived cDNA boundary toward the linker. The adjacent 21 bases match the end of the P7 reverse complement. The assignment to the P7 arm is inferred. The remaining arm and index structure, full ordered PCR oligos, occupied sequencing-primer site and acquisition cycles remain open. The C at the end of the blocked ligation stock is a separate dideoxynucleotide. The sequenced interval contains the 16-base linker followed by T in the P7-matching region.

Sampling used SRA Toolkit 3.1.1 `fastq-dump -N FIRST -X LAST --split-spot --stdout SRR815612`. The two contiguous, disjoint spot windows were counted separately by exact linker match and contiguous suffix, with no additional trimming. The paper describes alignment filtering for the yeast reads. Its cited 2009 method describes post-acquisition alignment and length inference for a different poly(A)-tailed library. The 2012 library predecessor specifies the matching ligation linker and a circularization-compatible RT primer. The repeated linker-bearing tail establishes that this part of the adapter is still present in the sampled deposit. The preceding note records the earlier metadata-only review. [Published methods](https://compbio.mit.edu/publications/Rouskin_Nature_14.pdf) · [2012 source](https://doi.org/10.1038/nprot.2012.086) · [2009 alignment supplement](https://genetics.bwh.harvard.edu/courses/Biophysics205_2017_archive/Papers/All_papers/Ingolia_2009_supp.pdf#page=5)

## Cited library-primer source

🟢 The DMS-seq Methods explicitly call the library preparation a modified version of Ingolia *et al.*'s ribosome-profiling protocol, [doi:10.1038/nprot.2012.086](https://doi.org/10.1038/nprot.2012.086). That protocol (PMC3535016, “Reagents”) prints the same `/5rApp/CTGTAGGCACCATCAAT/3ddC/` linker and a circularization-compatible RT primer:

`5′-(Phos)-AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGC-(SpC18)-CACTCA-(SpC18)-TTCAGACGTGTGCTCTTCCGATCTATTGATGGTGCCTACAG-3′`

It also prints a forward library PCR primer, `5′-AATGATACGGCGACCACCGAGATCTACAC-3′`, and indexed reverse-primer pattern, `5′-CAAGCAGAAGACGGCATACGAGATNNNNNNGTGACTGGAGTTCAGACGTGTGCTCTTCCG-3′` (the source separates `AC GTG` typographically). The N run is the reverse complement of the Illumina index.

🟡 The cited Ingolia RT primer ends with the reverse complement of the same published linker. The schematic now shows that checked local contact as a reference and carries its inferred 16-base primer interval into the selected cDNA and circle. The complete DMS-seq primer order, native contact and contribution to the PCR product remain open. Rouskin *et al.* describe a modified predecessor and print only the linker.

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
