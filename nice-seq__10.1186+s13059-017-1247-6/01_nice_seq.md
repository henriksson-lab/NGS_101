# NicE-seq

## Amplified library for the deposited HCT116 sample

The model follows the original 250,000-cell HCT116 preparation through
sonication, end repair, dA tailing, ligation, direct streptavidin capture
and PCR of the bead aliquot. The source says ten PCR cycles usually
sufficed. Internal biotin stays on the original molecules. The newly
copied sequence does not inherit the original chemical label.
[Ponnaluri et al., NicE-seq library construction](https://doi.org/10.1186/s13059-017-1247-6) ·
[GSM2579632](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2579632)

The HCT116 250,000-cell GEO record links SRX2741932. Its NextSeq 500
paired run, SRR5453766, provided 104,226 matched 76-base pairs from the
first 4 MiB compressed bytes of each ENA FASTQ. A read-through match
required an adapter at base offset 20 or later and reverse-complement
agreement of the preceding insert with its mate to within two
mismatches. Read 1 had 4,005 full 34-base opposite-primer intervals.
Read 2 had 4,458 full 33-base opposite-primer intervals. Among Read 1
matches spanning the next six bases, 1,524 carried **TGACCA**. The most
frequent continuation was `AT` (968 exact `TGACCAAT` strings), the
beginning of reverse-complemented P7. In 178 pairs, both mates covered
at least eight bases of their respective distal arms beyond the
opposite Read 1 site or the index adjacent to the opposite Read 2 site.
The matching insert prefixes and the complementary opposite arms
support library read-through. The sampled reads do not extend to both
physical flow-cell termini. The 76 bases describe archive mates.
Instrument cycles, index read acquisition and indexing settings remain open.
[SRR5453766](https://www.ebi.ac.uk/ena/browser/view/SRR5453766)

**Inferred amplified structure.** The 2017 article names an NEB Illumina
adaptor with E7370S at ligation and E7370S at PCR. The June 2016 E7370
guide lists the E7335 oligos among compatible sets. The April 2016 E7335
manual prints the universal primer on p. 7 and Index 4 on p. 8. The
vendor's Index 4 order carries `TGGTCA` in the ordered strand, which
explains the opposite strand's `TGACCA` and the observed flanks.
The compatible universal order supplies the outer P5 continuation.
The compatible indexed order supplies the outer P7 continuation.
These combined reagent and read-through findings support the depicted
amplified structure for this sample. The study's purchased stock and
lot remain open, as do the native pre-PCR hairpin state and the timing
of any USER treatment.

| NEB reference order | Sequence, 5′→3′ |
|---|---|
| E7337A adaptor | `/5Phos/GATCGGAAGAGCACACGTCTGAACTCCAGTC[dU]ACACTCTTTCCCTACACGACGCTCTTCCGATC*T` |
| Universal PCR primer E6861A | `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATC*T` |
| Index 4 PCR primer E7314A | `CAAGCAGAAGACGGCATACGAGATTGGTCAGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC*T` |

The asterisk marks the terminal phosphorothioate bond printed in the
vendor guide. The folded contact views show how the inferred primer
pair completes both ends if the recommended adapter opened. This is
a reference for the sequence transfer through PCR. The production
route preserves the article's direct capture and omits any unverified
USER timing or interposed cleanup.
[NEB E7370 v4.0 §§1.2 and 1.4](https://studylib.net/doc/18513683/neb-%23e7370s---new-england-biolabs) ·
[NEB E7335 v3.1 Figure 1 and pp. 5, 7–8](https://manualzz.com/doc/23807359/new-england-biolabs-nebnext-multiplex-oligos-for-illumina...)

## Earlier native graph review (2026-10-18)

The October graph preserved the defining direct ligation-to-streptavidin-capture route. The standard source resuspends beads in40µL and amplifies a4µL aliquot; the remaining suspension stays explicitly unresolved. Raw nuclei contain no adapters. Source-known dA-tailing now produces opposed3′A ends; historical5′ chemistry remains unassigned. The actual adapter-ligated bead-bound original molecules are the PCR substrate.

Internally biotinylated original DNA remains distinct from copied library daughters. Copying does not establish biotin incorporation into daughter DNA or physical removal of the original templates. Source-positive paired-end acquisition is declared, with unknown native read lengths, index scheme and primer landing; the paper's explicit75bp NextSeq statement belongs to its separate ATAC comparison.

The cached E7370 manual is Version9.1_1/23, an explicitly later reference. Its separate oligo-kit choices, conditional USER operation and generic cleanup route are not evidence of the2017 study's historical reagent choice. The defining article's direct capture after ligation is retained. Earlier independently located article/GEO differences remain public and historical; that GEO original was not re-read in this capped pass.

Source scope: Published PMC5488340 JATS Methods Open chromatin labeling157–158, native/libraryconstruction166–170 and comparisonATAC172–174; published MOESM1 opening FigS1–S4 captions; NEB E7370 original printed Version9.1_1/23 title, workflow/endprep and ligation/conditionalUSER sections88–205, recoveryreference350–397. Mandatory bundle scraper0hits reviewed; no-hit is not absence. Prior GEO comparisons remain historical source scope, not a fresh original-reading claim.

This is a capped migration pass, not full source review or accepted missing information.

## Earlier source audit and model description (historical)

The following records preserve earlier source readings and the former model.

Ponnaluri et al., *Genome Biology* (2017),
[doi:10.1186/s13059-017-1247-6](https://doi.org/10.1186/s13059-017-1247-6).

## Sources read

- 🟢 The defining open-access article and methods (PMCID: PMC5488340).
- 🟢 Original GSE97889 family metadata: all 14 sample headers and the five unique
  extraction/seven processing paragraphs were inspected. Nine NicE-seq records share
  the deposited labeling/library paragraph; four WGBS and one ATAC record describe
  separate branches. The large platform annotation table was not audited.
- 🟢 New England Biolabs, *NEBNext Ultra DNA Library Prep Kit for Illumina*, E7370
  manual, for the discontinued commercial end-prep and ligation workflow named by the
  paper. The fetched manual is **Version 9.1_1/23**, a later companion; it requires
  separate oligo kits and does not establish which historical oligos the study used.
- 🟢 All S1–S17 captions and a visual survey of their 17 embedded original figures:
  peak-caller comparisons, genomic tracks, Venn diagrams, heatmaps and biological
  results. This was a source-scope inspection, not a statistical reanalysis.

## What carries the accessibility signal

1. 🟢 Cells are either used natively or crosslinked in 1% formaldehyde for 10 min and
   quenched with 125 mM glycine. NP-40 cytosolic buffer isolates nuclei.
2. 🟢 Nt.CviPII recognizes `CCD` (`D` = A, G or T) and nicks one strand where chromatin
   permits access. The new 3′-OH primes *E. coli* DNA polymerase I. Polymerase extension
   coupled to 5′→3′ exonuclease activity translates the nick through a tract of DNA.
3. 🟢 The 200-µl labeling reaction contains 2.5 U Nt.CviPII, DNA polymerase I and 30 µM
   each dNTP, including 6 µM biotin-14-dATP and 6 µM biotin-16-dCTP. It runs for 2 h at
   37 °C with 800-r.p.m. mixing. Biotin is therefore internal to accessible DNA, not an
   adapter-end label.
4. 🟢 EDTA stops the reaction while RNase A removes RNA. Proteinase K and SDS reverse
   crosslinks at 65 °C, and phenol/chloroform extraction recovers covalently labelled
   genomic DNA.
5. 🟢 Covaris sonication makes approximately 150-bp fragments. The E7370 workflow
   end-repairs, dA-tails and ligates an Illumina-compatible adapter *before* enrichment.
6. 🟢 Adapter-ligated DNA is incubated with blocked streptavidin beads for 2 h in 2 M
   NaCl. Four B&W/Triton washes and a TE/Triton wash remove unlabelled molecules. PCR
   uses **4 µL of the 40-µL bead suspension**, usually ten cycles. The graph feeds
   only this aliquot into PCR and marks the remaining 36 µL as unresolved; it does not
   invent disposal or storage. The 25-cell branch instead sonicates all recovered DNA
   and uses 10 µL beads; that distinct variant is not merged into the standard aliquot.

This order matters: read endpoints are mechanical shear positions and do not identify
the original Nt.CviPII nick. Enrichment across the fragment reports proximity to an
internally biotinylated accessible-chromatin tract.

## Article/deposit differences

🟢 The article Methods and the nine deposited NicE-seq extraction paragraphs differ:

| Item | Article Methods | GSE97889 NicE-seq metadata, including GSM2579632 |
|---|---|---|
| Standard DNA polymerase I | 10 U | 50 U |
| SDS/proteinase K treatment at 65 °C | Overnight | 1 h |
| Triton X-100 in B&W washes | 0.05% | 0.005% |

The public page displays all three differences. It retains the shared operations without
selecting universal values. The separately described 25-cell branch uses 5 U polymerase I
in both sources; it is not evidence that either standard-reaction value is a typo. Whether
the differences represent run variants or transcription errors remains unresolved.

## Commercial-oligo and model boundaries

🟢 The article names E7370S for end repair, dA tailing, ligation and PCR. Its source-owned
order is ligation → **capture without further purification** → bead-bound PCR. The model
keeps that order and does not import the later vendor manual's intervening cleanup.
The 2023 vendor manual makes USER treatment conditional on use of NEBNext adapters;
its separate WGBS loop-adapter/USER recipe in GEO does not assign that adapter to NicE-seq.

The previous model used **role-level library ends**. The previous compatible six-base
single-i7 shell was a repository-selected example, not a recovered study oligo identity;
that example was removed. At that stage, no index width, index-read count, exact adapter arms or base-level
sequencing primer sites are assigned. Adapter ligation and PCR geometry remain explicitly
unavailable pending reconciliation of the study-specific oligos. These are open model
questions, not accepted claims that the authors never supplied the information.

The graph serializes nick creation and nick translation to explain molecular roles;
the original performs them in the same labeling mixture. RNase digestion, protein removal
and DNA extraction are distinct stages; actual extraction and capture/wash fractions are
shown as discarded material. The graph does not equate every unbound molecule with an
experimentally guaranteed absence of biotin.

## Sequencing

🟢 The NicE-seq GEO records name NextSeq 500 and paired-end processing. The article's
explicit 75-bp run statement describes the separate ATAC-seq comparison. A study-specific
NicE-seq run mask remains unassigned in this model; linked experiment metadata have not
yet been read. No read-cycle length or index architecture is inferred from the instrument.

## Remaining source obligations

The review remains in progress. The actual linked NEB oligo hub and relevant historical
manual identity and run settings require their own original-source dispositions. The
source and archive evidence above covers the displayed sample. The registered E7370 product page was readable on 2026-12-19 after the earlier HTTP 403. No blanket absence claim
is accepted from the scraper's empty article/supplement output.

## Bounded curation round 2 (2026-10-16)

Inspected: Published original PMC5488340 JATS160–170.

No correction identified in inspected scope:150bp sonication, NEB E7370S adapters before immediate streptavidin capture,4µL aliquot of40µL beads and usually10 PCR cycles agree with current graph.25-cell branch remains separately qualified.

Deferred: Remaining original Methods/supplements, reagent-specific kinetics and vendor adapter identities; existing article/deposit discrepancy evidence was not independently re-reviewed. This capped pass does not establish a complete source review or publication-wide absence.

## Visible Nt.CviPII sequence and nick-translation review

Re-read defining Results and Methods (PMC5488340 JATS lines 60–64,
140, and 157–170) and the original GSE97889 sample record GSM2579632 in
the deposited family metadata. The study specifies CCD recognition
(D = A, G or T) and names Nt.CviPII R0626S. The
[manufacturer's R0626 documentation](https://www.neb.com/en-us/products/r0626-ntcvipii)
places the nick immediately 5′ of the first C on the motif-containing
strand. The diagram shows one representative CCA motif in chromatin
DNA, the opposing intact strand, and the exposed upstream 3′ hydroxyl
and downstream 5′ phosphate. The next view shows the region Pol I can
copy using the source's biotin-dCTP and biotin-dATP inputs. The motif
instance and copy footprint are illustrative. The genomic flanks, the
final nick position, replacement length and biotin occupancy remain
unassigned.

Re-checked the [E7370 kit manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7370.pdf)
version 9.1_1/23, Figure 1 and §2. It documents dA-tailing and the choice
of separately supplied oligos. The defining article specifies direct
capture of the ligation product and does not identify a matching
historical oligo kit or USER treatment. Adapter and PCR landing
uncertainty therefore remain explicit. No public sequencing reads
were sampled.

## Historical adaptor follow-up

The study names the NEB Illumina adaptor with E7370S at ligation. The
June 2016 E7370 v4.0 manual §1.2 names the NEBNext Adaptor for Illumina
as the recommended ligation reagent across several separately purchased
oligo sets. A contemporary E7335 manual names E7370 as compatible and
prints E7337A on p. 5, with a 5′ phosphate, an internal dU, and a 3′ dT
on a phosphorothioate linkage. The sequence matches the library’s
canonical NEBNext hairpin model. The step shows the paired stem and the
two local sealed bonds for this candidate. The selected oligo set and
study adaptor lot remain unassigned. [E7370 v4.0 manual](https://studylib.net/doc/18513683/neb-%23e7370s---new-england-biolabs) · [2016 E7335 manual](https://manualzz.com/doc/23807359/new-england-biolabs-nebnext-multiplex-oligos-for-illumina...)

The historical E7370 instructions call for USER treatment specifically
with the NEBNext adaptor. The paper goes directly from ligation to
streptavidin capture and does not specify if or when USER was used.
The ligation illustration is confined to the stem. The model leaves
the distal loop state, PCR binding sites and sequencing index scheme
unresolved. No reads were sampled.

### Adaptor opening before capture (2026-12-20)

🟢 NicE-seq Methods (PMC5488340, NicE-seq library construction): fragments are "ligated with NEB Illumina adaptor (E7370S)" and, "without further purification", mixed with streptavidin beads; USER is not mentioned. 🟢 NEB E7370 v4.0 §§2.4–2.5: with NEBNext hairpin adaptors, 3 µl USER enzyme is added to the ligation mixture (37 °C, 15 min) before any cleanup. 🟡 The deposited SRR5453766 read-through shows both opened read arms and the TGACCA index, so the hairpin loop was opened. The model therefore places an inferred USER step in the ligation mixture, before capture (this needs no added purification), and draws the bead-bound substrate as the opened adaptor-flanked fragment. The library PCR now has exact NEBNext universal / Index 4 primer geometry on that substrate. 🔴 The Methods do not mention USER, so its timing is an inference from the named kit's procedure.
