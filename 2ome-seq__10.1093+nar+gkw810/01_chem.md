# 2OMe-seq: Method1 without fragmentation

Incarnato et al., **High-throughput single-base resolution mapping of RNA 2΄-O-methylated residues**, DOI10.1093/nar/gkw810.

## Current Method 1 sequencing-end model

The defining Method 1 names standard TruSeq primers after ligating
reverse RA5 to the cDNA stop end. Its printed RT primer supplies the
opposite, RA3-derived arm. The diagram shows an inferred TruSeq Small
RNA library for both high- and low-dNTP preparations. RP1 pairs to the
ligated reverse-RA5 arm. RPI then pairs to the copied RT handle on the
RP1 daughter. Reciprocal copying installs both outer flow-cell ends
while retaining the RT-stop-to-priming interval and the copied random
hexamer. The hexamer represents priming degeneracy. [Original Method 1](https://doi.org/10.1093/nar/gkw810)

The reference RP1 annealing arm is 21 bases. The RPI diagram uses
Illumina's reported six-base index family as a representative model.
The original study's selected primer member, actual index width and
instrument cycles remain open. The candidate Read 1 contact faces the
RT-stop end. The matched single-end high- and low-dNTP libraries average
75 deposited bases per spot. The source calculates stops from the mapped
read start with the five-base trim accounted for in analysis. [Illumina TruSeq Small RNA oligo table](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm)
[Matched source run inventory](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA295991)

Earlier bounded source-review notes below retain the original review
history before this inferred PCR reconstruction.

## Source scope and selected branch

🟢 Published PMC5388417 mainMethods70/Fig1 and the published supplement File006, Method2 lines215–277, were inspected. Two originals, investigation closed. Mandatory source-bundle scraper ran (54candidates/3files), with only selected original pointers adopted. The supplemental comparison is a different preparation route, not another protocol entry or a source of convenient steps to merge into Method1. Other supplementary tables/analytical methods remain uninspected. No full linked-source or absence audit is claimed.

🟢 Method1 compares AMV reverse transcription at high1mM versus low0.004mM dNTP, using random hexamers bearing a common sequencing handle. RNA degradation and cDNA-end library preparation preserve RT-stop positions. These effects are source-described enrichment/readout behavior, not a complete or perfectly quantitative modification-conversion claim. The two dNTP populations and their molecular contribution are explicitly separate from the AMV enzyme. The source's per-nucleotide-versus-total dNTP convention is not supplied by assumption.

## Source oligos and known local ends

🟢 RT primer: **`CCTTGGCACCCGAGAATTCCANNNNNN`**. The fixed body is the verified reverse complement of canonical TruSeq SmallRNA RA3. The six Ns are random priming degeneracy, not a UMI.

🟢 DNA adapter: **`5′-P-GATCGTCGGACTGTAGAACTCTGAAC-3′-C3 spacer`**. Its fixed body is the verified reverse complement of canonical SmallRNA RA5. CircLigaseII ligates its5′ phosphate to cDNA3′OH; the adapter's C3 terminus is a non-base blocker, not an extra C nucleotide or an unmodified3′OH. A partial Scene declares the known single-strand adapter5′P/cDNA3′OH interface. Complete cDNA sequences, sealed products and primer landing remain unassembled.

## Source sequence and physical fates

🟢 Selected spike-containing Method1 case:2µgRNA plus100ng in-vitro RNA spike mixture →20µlAMVRT0.5U/µl at42°C30min under either final dNTP condition →95°C10min →addRNaseH1µl and RNaseCocktail1µl/37°C30min →AMPure recovery →10%TBE-urea PAGE70–300nt →passive diffusionTE37°C16h →ethanol precipitation →CircLigaseII200U65°C6h with the modified DNA adapter →15cycle TruSeq PCR →AMPure →normalized aliquots for an equimolar pool →NextSeq500. Spike mixture sequences/proportions and actual sample indexes remain unassigned locally.

Actual unretained workup and gel material, residual gel recovery, sourceRNA stock and untransferred normalized-PCR stocks are recorded. Equimolar pooling does not implicitly consume the entire high/low PCR stocks; selected aliquots have unspecified normalization volumes, and remainders retain unresolved fates. Primer/enzyme/buffer components come from one source PCR bulk addition, avoiding double addition of both stock and free primers.

## Separate Method2 and remaining limits

🟢 Supplement215–277 describes fragmentation95°C5min in FirstStrandBuffer, T4PNK end repair, preadenylated3′RNA-adapter ligation,200–250nt RNA selection, adapter-specific RT and50–150nt cDNA selection, followed by the same class of DNA-end ligation and **18PCRcycles**. Its RNA adapter, gel thresholds and cycle count are not substituted into Method1. The source's RNaseH and alkaline-hydrolysis comparison experiments also remain separate.

Source names NextSeq500; precise run/read/index masks and full historical TruSeq PCR primer orderings are not assigned. No modern standard primer or whole-library endpoint is invented from a kit name. Complete target/cDNA/adapter/PCR structures, spike composition and linked CIRS-seq/vendor versions remain unassembled or unreviewed, not confirmed absent. No public schematic or finished status is claimed.


## Current source-qualified public preparation — 2026-10-30

The public page now records the source-positive Method1 high/low pair with optional source spike-in: actual RT, RNase workup,70–300nt cDNA recovery, known5P/3C3 adapter ligation,15-cycle PCR, cleanup/equimolar pooling and selected loading contribution. The original selected SourceItem is unchanged; it describes positive scoped source evidence, not an unread full-recipe obligation. Literal curator target suffixes expand the two source arms without inspecting graph nodes. An inferred-required nucleotide class comes from the same aggregate PCR supplies with unknown formulation. Full RT-stop/occupied molecules, PCR primer/index ordering and read masks remain visibly unassembled. Unknown index facets are not filled from a standard kit name. Fragmented18-cycle Method2 is kept separate. This is a source-qualified public preparation, not complete molecular validation or an accepted missing-information claim. No additional originals were acquired.


## 2026-11-17 — separate high/low molecular preparations

🟢 Re-read published PMC5388417 Method1 (text70) and Results102/Fig1, and
published supplement File006 Method1/Method2 boundary (text205–237). Mandatory
primer scraper rerun. Two originals inspected in this bounded pass, not a full
source-absence audit. Method2 is inspected only to preserve the route distinction.

The page now has two connected eight-step visible workflows, one for each
independent high/low RNA allocation. The source RA3-reverse-complement/random6
primer, primer-derived cDNA3′OH, RNaseH/cocktail digestion versus physical recovery,
70–300nt selection and RA5-reverse-complement5′P/3′C3 donor are explicit. Random6
is priming degeneracy, not a UMI. RNaseH after RT is template cleanup, not an
RNaseH protection assay. Despite its name, CircLigaseII here performs an
intermolecular adapter ligation, not circularization.

🟡 Conditional cDNA–adapter cores retain source primer/adapter sequences but
leave biological RNA, stop sites, occupied ligation and full PCR/index endpoints
unassembled. Low-dNTP pausing is an enrichment, not a deterministic site-to-stop
conversion; high dNTP is not a guarantee of complete readthrough. The source
statements about stopping relative to methylation and read starts relative to RT
stops remain distinct; no acquired run-primer footprint or exact mask is inferred.

The15-cycle Method1, passive gel diffusion and equimolar physical loading
contributions remain separate from fragmented Method2/18cycles. The actual
outer PCR/index polymers require later source-qualified assembly, rather than
being supplied by the phrase standard TruSeq primers. No missing-information
claim or complete chemistry validation is made.


## CircLigase II junction and indexing precursor

🟢 Published PMC5388417 Methods 70 and Fig. 1 caption establish direct attachment of
the 5′-phosphorylated, 3′-C3-blocked DNA adapter to the cDNA 3′ hydroxyl before
index PCR. The supplement File006 describes its corresponding DNA-end join in
other preparations. Those preparations remain separate from Method1.

🟡 Both Method1 arms show the same selected cDNA end class from ligation-ready
substrate through a marked cDNA–adapter junction. The ligated strand retains
the adapter 3′ C3 blocker and becomes the displayed PCR precursor. The exact
native RT-stop sequence, other ligation products, primer members, pairing and
occupied PCR products remain open. The bundle primer scraper was rerun.
## Conditional RP1 contact on Method 1 cDNA

The published Method 1 uses standard TruSeq primers after direct
attachment of the reverse-RA5 adapter. The vendor's TruSeq Small RNA
oligo list identifies RP1. Its 21-base 3′ end pairs with the reverse-RA5
end of the selected single-stranded cDNA. The diagram shows that
conditional contact, the unpaired P5 tail and the native 3′ C3 spacer.
The exact study primer order, indexed partner and complete product
remain open. [Illumina TruSeq Small RNA oligo list](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm)

The cited CIRS-seq Additional file 1, “CIRS-seq library preparation,”
uses the corresponding reverse-RA5 ligation and standard TruSeq PCR.
It installs its opposite adapter by a separate ligation. Method 1
already carries the opposite handle from its RT primer.
[CIRS-seq Additional file 1, pp. 3–4 of the PDF](https://media.springernature.com/original/springer-static/esm/art%3A10.1186%2Fs13059-014-0491-2/MediaObjects/13059_2014_491_MOESM1_ESM.pdf)

### Checkpoint 3800 source follow-up

The GSE73065 study record identifies GSM1881613 and GSM1881614 as the HeLa Method 1 high- and low-dNTP libraries. Their four linked runs report single-end NextSeq 500 sequencing with 75 mean deposited bases per spot. GEO describes trimming five bases from the 5′ end before clipping the Method 1 adapter. The graph declares the deposited R1 role. Exact instrument cycles, index settings and primer contacts remain open. [Official RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA295991) [GEO sample processing](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1881614)

### Method 1 processing and coordinates

The published Method 1 analysis uses RSF v1.1.0 to clip the matching
adapter and remove five 5′ bases before mapping. The cited RSF article
describes accounting for the 5′ trim when estimating stop positions.
The later RNA Framework documentation covers a successor implementation.
The exact legacy program remains an open source target, as do the
study-specific physical primer contacts and index mask.
[Original RNA Structure Framework](https://academic.oup.com/bioinformatics/article/32/3/459/1743396)
