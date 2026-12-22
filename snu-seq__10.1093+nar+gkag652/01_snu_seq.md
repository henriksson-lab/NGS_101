# SNU-Seq

[Gerlevik et al., NAR (2026)](https://doi.org/10.1093/nar/gkag652) enriches RNA containing pulse-incorporated 4sU, adds artificial poly(A) tails and uses a 3′-region RNA library kit. Intentional sonication is omitted. A labelled molecule may include pre-existing RNA tracts; enrichment does not prove that every nucleotide was synthesized during the pulse.

## Published source and version history

🟢 The published 2026 article Methods (JATS lines 118–120) and original Supplementary
Methods (text 306–429) are the authority: TT-seq capture without sonication, optional rRNA
depletion after streptavidin pulldown, **150 ng** thio-labelled RNA polyadenylated with
E. coli PAP for **45 min at 37°C**, isopropanol precipitation with 1/10 volume sodium
acetate and GlycoBlue, Lexogen QuantSeq **Ion Torrent or FWD for Illumina** with
**13 PCR cycles**, and single-end **100-nt** acquisition on Ion Proton or Illumina
NextSeq 2000. The graph selects this +bPAP route, with dated kit references qualified
below. The size-selected branch and no-bPAP/no-4sU/rRNA-depletion controls are separate
source variants.

History only (round 18 removed these from the page's authority list under the
published-version-first rule): bioRxiv v1, printed **July 14, 2021**, reports the Ion
route; the cached v2 is printed **October 24, 2025**. Neither is used to supply or
override a modelled value.

## Capture, release and PAP

The 2026 SNU route inherits its described TT-seq enrichment while omitting sonication: HPDP-biotinylation, cleanup before affinity capture, µMACS streptavidin-column washing, **DTT release**, miRNeasy recovery with on-column DNase I, then bacterial PAP and precipitation. The graph begins at recovered total RNA after the pulse and source spike-in addition.

The unbound/wash fractions are physical separations. The eluted fraction is enriched for pulse-labelled RNA; complete capture, release or separation of all transcript age classes is not established. Remaining column contents and individual RNA-degradation-product fates are explicitly unresolved.

### Source-version wash difference

The printed 2026 Supplementary Methods p. 18 (text line 338) specifies **1 mM NaCl** in the capture wash. The printed Dölken 2008 Methods p. 1970 (text 966–968) specifies **1 M NaCl**. Both original pages were visually inspected. The 2026 procedure explicitly includes modifications, so this is a qualified source-version difference, not a proven typographical error. The schematic displays both values and does not select a concentration.

The TT-seq 2016 supplement delegates purification to Dölken 2008 rather than printing this entire recipe itself. Dölken's original room-temperature capture and RNeasy recovery are not substituted for the 2026 conditions and miRNeasy recovery.

## Two kit-specific declarations

The [Ion Torrent guide 012UG036V0130](https://www.lexogen.com/wp-content/uploads/2018/06/012UG036V0130_QuantSeq-IonTorrent.pdf), printed June 13, 2018, describes:

- P1-side oligo(dT)-primed first-strand synthesis.
- RNA-template degradation with RS1/heat/RS2.
- A-side random-primed second-strand synthesis, introducing an inline barcode.
- Bead cleanup, PCR and post-PCR bead purification.

Its Appendix E prints the finished architecture and a `TCAG–barcode–CGAT–RNA` read start. The barcode family is 9–11 nt; no separate index read is required in this guide. The actual study barcode member and physical loaded sequencing primer remain unassigned.

The [Illumina FWD guide 015UG009V0260](https://www.lexogen.com/wp-content/uploads/2021/08/015UG009V0260_QuantSeq_Illumina_2021-08-16.pdf), revision table dated August 16, 2021, describes oligo(dT) first strand, RNA removal with RS/heat, random second strand using the Read 1 side, bead cleanup, PCR-introduced i7 and post-PCR purification. Appendix G supplies the finished library and complete sequencing-primer strings. The PDF also includes a separately numbered critical-recommendations insert; its presence does not change the main guide's printed revision identity. Optional UMI, UDI and REV/CSP modules are not selected.

**Inferred study assignment:** both displayed endpoint constructors use these source-positive dated guide architectures as conditional references. Exact experimental kit revisions, full ordered kit reagents and selected barcode/index members remain unassigned. This is model data awaiting assignment, not absence of published vendor architectures. Fixed reference bases default to inferred; biological RNA and copied poly(A) lengths stay variable. The two platform branches are joined by an explicit warning-producing comparison boundary, not a claim that one experimental sample was physically split.

## Readout and processing limits

Both chosen guide families read **towards poly(A)** from the random second-strand side. FWD does not use the REV/CSP read direction. A longer read can be needed to reach the native RNA 3′ boundary; the first acquired base does not universally identify it.

The 2026 analysis clips poly(A), masks genomic A-rich regions, filters alignments and computes the **aligned-read 3′ coordinate** using `bedtools genomecov -3`. Those operations do not prove native-end reach for every read or physically remove library molecules. The computed FWD reference preview stops at the variable biological interval instead of inventing read-through into a fixed tail.

## Linked source scope

The original GSM5240711 record confirms an Ion Torrent QuantSeq SNU sample with yeast spike-in, biotin capture and PAP. The three article-linked GEO series were scoped separately: GSE165251 contains nuclear/cytoplasmic polyadenylated-RNA controls, GSE172053 contains multiple Hep3B assays, and GSE179306 includes SNU, size-selected and TT-seq contexts. Their child sample/experiment bodies are not all inspected. No raw reads or result archives were downloaded.

The actual author repository landing and embedded README describe preprocessing and analysis for the later study; child script bodies, archived revision equivalence, further vendor sources and remaining supplementary contents remain open in the review. No missing-information claim is accepted.


## 2026-11-17 — visible capture/PAP and conditional FWD continuation

🟢 Re-read published2026 PMC13309788 Method120, original Supplementary Methods
TT/SNU sections text306–391, and dated Lexogen015UG009V0260 FWD process overview
and AppendixG/p28 (actual PDFp30 inspected). Mandatory primer scraper rerun.
Three originals at the cap; no Ion guide or older capture original is newly counted
as re-read in this pass. Their existing qualified endpoint/discrepancy declarations
remain preserved. Superseded preprints supply no active chemistry.

Nine connected visible steps now show internal4sU–HPDP capture, physical reagent
cleanup, streptavidin selection, DTT release, recovery/PAP and a conditional2021 FWD
first-strand/RNA-removal/second-strand/PCR path. DTT is corrected from a condition
to an actual molecular reducing reagent, with the source5min interval between the
two100µl elutions retained as a separate condition rather than a duplicate reagent.
Focused checks guard that role and both platform/annotation rendering boundaries.

🟡 The RNA reference leaves biological sequence, native endpoints and artificial
polyA length unassigned. No arbitrary polyT length or exact occupied primer pair is
invented. A label-containing molecule may include older RNA tracts. First-strand
cDNA keeps the copresent RNA template explicit; RNA-removal products are annotations
before physical purification; random second-strand synthesis has its own duplex
class before the final indexed endpoint. Proprietary removal solution is not
relabeled as a known RNase. PAP adds a tail after the retained nativeRNA3′boundary.

The conditionalFWD endpoint and computed source Read1 entry are preserved alongside
the separate Ion endpoint; the graph's platform comparison is not evidence for an
actual sample split. Actual study guide revisions, oligo/index members and complete
first-cycle geometry remain unassigned. Optional UMI/UDI/REV/CSP modules and
sonication are not added. Source13PCRcycles andSR100 do not establish that every
read reaches the nativeRNA3′end. The1mM/1Mwash-version difference remains public,
and no family/source-absence equivalence is asserted.

## Regional precursor in both dated guide branches

The kit-reference views now show an illustrative poly(A)/oligo(dT) contact
and a paired DNA window after random-primed synthesis and RNA removal. Both
branches retain the same illustrative primer-derived dT window through RNA removal
and on the first strand in the duplex entering PCR. The paired view checks
only the copied interior. The drawn window leaves the total
tail length, physical primer length, randomer register and ordered adapter
ends unassigned.

## Same-tube RNA degradation and Ion RS2

The dated Lexogen guides degrade the RNA template within the first-strand
reaction before second-strand synthesis. In the Ion guide, RNA Removal
Solution 1 and heat are followed by addition of Solution 2 to that same
reaction. The graph shows the Solution 2 addition as a distinct,
Ion-specific step. Both branches retain the degradation products in the
reaction through second-strand synthesis until the bead workup. Exact
reagent composition and recovery of those products remain unassigned.
[Ion guide, RNA Removal steps 5–7](https://www.lexogen.com/wp-content/uploads/2018/06/012UG036V0130_QuantSeq-IonTorrent.pdf)

Supplementary Methods pp. 19–20 report quality and quantity assessment
of labelled RNA before the QuantSeq preparation and library quality
assessment before sequencing. The graph separates both analytical
allocations from the retained material. Platform assignment and any
aliquot relationships between the two runs remain unassigned.

## Copied poly(A) junction (2026-12-20)

🟡 Both Lexogen guides place the oligo(dT) primer's adapter part directly after
the copied poly(A). The Ion guide puts P1 in the primer's 5′ part, and FWD
Appendix G shows `…Insert)-AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC-i7…`. Neither
guide discloses the oligo(dT) length.

A bounded read check used GSE179306, which the 2026 article cites. Two runs
were sampled from the ENA FASTQ files and kept under
`$CHEM_DATA/reads/snu-seq__10.1093+nar+gkag652/`.

- SRR15130589 (PL_SNU_WT, Ion Proton, first 100,000 reads). Fifty-five reads
  still carry P1 (`ATCACCGACTGCCC`). Before P1 they show runs of 12–18 A.
  Reads trimmed of P1 end in A runs with a mode of 15–16 nt.
- The Ion endpoint now draws an inferred 15-A copy directly before P1. Ion
  homopolymer calls are imprecise, so the exact count remains open.
- SRR15130590 (PL_size_selected_SNU_WT, NextSeq, first 200,000 reads). Most
  adapter-bearing reads have no A run before `AGATCGGAAG`. That deposit is
  therefore not the QuantSeq FWD architecture modelled here, and it was not
  used.
- The FWD endpoint keeps a labelled poly(A) placeholder, because the FWD
  oligo(dT) length is not disclosed.

The PCR primer exceptions are unchanged, because Lexogen does not print its PCR
primers.
