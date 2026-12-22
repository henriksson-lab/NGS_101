# ChAR-seq — research notes

## Sources read

- 🟢 Bell et al. 2018, DOI `10.7554/eLife.27024`, original eLife v2 Figure 1—figure supplement 1 and caption (source image; JATS lines 88–90). The published graphic is the active bridge authority; the superseded preprint is retained only as historical evidence.
- 🟢 Limouse et al. 2020, PMCID `PMC7607860`, *Methods in Molecular Biology* §2.3 (JATS lines 132–134), prints a **later bridge variant** with a three-base UMI and different geometry.

## Construct path

🟢 Crosslinked chromatin-associated RNA is fragmented and ligated in situ to the RNA-compatible end of a biotinylated bridge. The bridge’s opposite end is joined to nearby genomic DNA. RNA is converted to cDNA, material is fragmented and bridge-bearing junctions are affinity enriched before single-end library construction. The internal bridge provides the orientation used to distinguish RNA-derived from DNA-derived sequence.

## Bridge geometry

🟢 The defining 2018 figure prints the bridge top as `5′-App-AAAAAAACCGGCGTCCAAGGATCTAG-3′-Sp3`. The first six A bases form the single-stranded RNA-ligation tail; the seventh A enters the duplex. The activated 5′ end ligates specifically to fragmented RNA 3′-OH ends. This version has **no NNN UMI**. The 3′ Sp3 blocks circularization and is removed when DpnII opens the DNA-facing end.

🟢 The 2018 figure draws the bottom strand left to right as `3′-TGGCCGCAGGTTCCTAGATCCTAG-5′`, which must be reversed to order it 5′→3′ as `GATCCTAGATCCTTGGACGCCGGT`. Twenty bases pair with the top; the bottom has a four-base 5′ `GATC` extension. The figure labels an **internal desthiobiotin-TEG** attachment, but does not establish its exact nucleotide or internucleotide bond. The model marks the paired bottom segment as modified without assigning the attachment to a particular base.

🟢 **Version difference visible on the public page:** the later 2020 *Methods in Molecular Biology* §2.3 instead prints top `/5rApp/AANNNAAACCGGCGTCCAAGGATCTTTAATTAAGTCGCAG/3SpC3/` and bottom `/5Phos/GATCTGCGACTTAATTAAAGATCCTTGGACGCCGG/iBiodT/T`. Its `NNN` UMI, PacI segment and `/iBiodT/` belong to that later implementation. This page and model use the defining 2018 figure; neither source shows that the later oligos were used in the 2018 experiment.

🟢 The extended protocol in the same article (eLife v2 JATS lines 292–900) fixes the reaction order and reagents actually used: bridge ligation with T4 trKQ RNA ligase overnight at 23 °C in 25% PEG (step 5), Bst 3.0 first-strand synthesis (step 7), DpnII digestion in nuclei (steps 9–12), overnight T4 DNA ligase bridge-to-genome ligation (step 13), second-strand synthesis with E. coli DNA polymerase I and limiting RNase H (step 15), crosslink reversal with SDS/NaCl/proteinase K at 70 °C overnight and ethanol precipitation (steps 16–17), Covaris shearing to ~200 bp (step 19), capture on Dynabeads MyOne Streptavidin T1 (step 19), then on-bead NEBNext End Prep (step 20), on-bead adapter ligation with NEBNext Ultra II Ligation Master Mix plus USER (step 21), eight on-bead PCR cycles with the NEBNext Universal and Indexing primers (step 23), AMPure size selection and a qPCR cycle estimate (steps 24–25), and a second off-bead PCR of N further cycles (step 25). The model now shows the crosslink reversal and both amplification rounds.

🟢 DpnII digestion removes the blocked distal bridge piece and cuts nearby genomic DNA. T4 DNA ligase then joins compatible DpnII cohesive ends. RNase H and DNA polymerase I complete the cDNA-containing duplex, and sonication followed by streptavidin capture enriches only molecules retaining the bridge.

🟢 The published steps 21–25 (eLife v2 JATS lines 770–878) specify a 65-nt NEBNext USER hairpin and use one NEBNext Universal Primer and one Indexing Primer in both PCR rounds. The v8.0_6/24 [NEB single-index manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335_e7500_-e7710_e7730.pdf#page=5) prints the candidate primer orders and complementary USER-opened hairpin arms. The v6.0_6/24 [E7600 manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7600.pdf) describes pairs of indexed i5 and i7 primers, a different reagent description.

🟡 The candidate single-index architecture is supported by the 65-nt hairpin and named Universal and Indexing pair. It shows the two primer-derived ends on the PCR1 product, their candidate PCR2 contacts and their retention through size selection and submission. At the copied index arm the dA junction is drawn once. The historical adapter kit revision, actual first-cycle contacts and index member remain unassigned.

| Candidate order (5′→3′) | Family sequence |
| --- | --- |
| NEBNext Universal | `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATC*T` |
| NEBNext Indexing | `CAAGCAGAAGACGGCATACGAGATNNNNNNGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC*T` |

The asterisk marks the terminal phosphorothioate bond. The six variable bases represent the candidate family's index window. The defining run's index acquisition remains unassigned.

## Critical evidence review, 2026-10-17

🟢 The published PMC5962340 supplementary archive contains the original graphic
`elife-27024-fig1-figsupp1.jpg`. Its upper bridge diagram was visually re-read and
confirms both ordering strands above, including top App/Sp3 and the internal
desthiobiotin-TEG label. The superseded bioRxiv supplement is historical evidence
only; no preprint exception is needed. The automated source guard explicitly exempts
these two image-only strands from text matching, while the local suite pins their
visual transcriptions. This does not resolve the exact TEG attachment bond or the
historical library-kit member.


## Native-graph migration (2026-10-18)

Inspected two defining published originals: eLife v2 JATS Results 157–163 and
extended protocol steps 20–27 (756–901), plus the original
`elife-27024-fig1-figsupp1.jpg` in the PMC5962340 supplementary archive (upper
bridge diagram, visually read). The mandatory full-bundle scraper returned
13 hits in six files. Later-2020 and superseded-preprint hits were not substituted
for the published 2018 graphic. Its image-transcription guard exemption remains
explicit and is not counted as a text match.

The local conditional TruSeq-compatible reference replaces the shared recipe;
its kit assignment stays inferred and its i7 length/member remains unassigned.
Canonical Illumina constants establish a compatibility hypothesis, not the
identity of the historical NEBNext kit. The bridge and its retained DpnII junction
come from the defining original. The genomic 5′ GATC contribution is explicit;
no bridge UMI or additional acquired read is assigned.

The graph now retains the original bridge-bottom DNA primer after RNA ligation
and shows its Bst-copied tail/RNA complement separately from the RNA-bearing
strand. Nearby genomic DNA remains an independent population until DpnII
ligation. The ligated contact still contains RNA before RNase H/Pol I second-strand
synthesis; a complete DNA duplex is not drawn prematurely. The original
App/Sp3 modifications and uncertain internal desthiobiotin-TEG attachment
remain source-qualified. Detached cut products do not imply physical discard.

The USER-opened intermediate remains distinct from the conditional indexed
product first shown after PCR1. The source's post-USER bead wash, first 1:1 AMPure
selection, 5-µL qPCR versus 25-µL production aliquots, second PCR and final
0.5× then cumulative 1:1 AMPure selection are explicit. Fractions the protocol
says to save or set aside remain stored rather than discarded; physically removed
ethanol washes are separate. The final source target is approximately 100–500 bp.

Deferred: exact historical NEBNext kit/selected index and physical primer ends,
complete topology and native input-to-output molecular proof, precise internal
TEG bond, and the Hi-C/mock-ChAR/control variants. The reported biological read
is single-end 152 bases; index acquisition remains unassigned. This bounded
migration does not complete a source audit or accept any missing-information claim.

## Regional USER-hairpin join

The published v2 extended protocol (text lines 774–782 and 830) identifies
the NEBNext adapter, USER opening and the hairpin topology. The prepared
contact ends carry 3′ dA. The model shows an inferred local complementary
3′ dT and marks the contact-to-adapter bond. The complete hairpin arms,
selected NEBNext kit member and first-cycle primer contacts remain unassigned.

## Final library quality control

The published detailed protocol, steps 26–27 (v2 JATS lines 896–904),
places a High Sensitivity Bioanalyzer check and PhiX qPCR quantification
after elution from the final size selection. The schematic now allocates
analytical portions separately from the retained sequencing stock.
The original specifies a Bioanalyzer dilution but leaves the analytical
aliquot volumes unassigned.

## Sequencing readout and the retained bridge

The published Methods under Sequencing and Data processing specify a
152-base single-end read. Supplementary file 1, sheet `library metrics`,
gives that layout for Lib 1 through Lib 4B and gives paired 75-base reads
for the RNase control. The model follows the contact libraries. One read
can span the RNA-derived cDNA, bridge and nearby genomic DNA. Processing
uses the original read ID and bridge orientation to associate the two ends.

The bridge graphic places desthiobiotin-TEG on the lower strand. The mark
now follows that strand through the selected contact duplex and stays
with the bead-bound template during PCR. The compatible sequencing
reference reuses the retained bridge-bearing insert and its inferred local
adapter junction. The historical hairpin arms and index acquisition remain
unassigned.

[Defining paper](https://elifesciences.org/articles/27024)

## 2026-12-20: USER-opened adapter ends

🟡 The USER-opened contact now carries both NEBNext forks drawn from the
standard NEBNext Adaptor for Illumina (65-nt hairpin with dU at position 32,
`lib/illumina.py`): each strand begins with the opened Read 1 arm
`ACACTCTTTCCCTACACGACGCTCTTCCGATCT` and ends, after the insert dA, with the
opened Read 2 arm `GATCGGAAGAGCACACGTCTGAACTCCAGTC`; only the 12-base stems
and the T/dA junctions pair. Bell et al. (2018) name the NEBNext USER hairpin
adapter but do not print it, so the arms are inferred standard vendor
chemistry (2026-12-20 rule). The on-bead index PCR now records the checked
contact of the candidate NEBNext index-primer family across the insert dA and
opened Read 2 arm on both strands; the Universal primer acts on the copies.
The index member used and index-read cycles are not reported by the source.

