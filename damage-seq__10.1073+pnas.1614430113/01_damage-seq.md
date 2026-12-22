# Damage-seq: sequence a polymerase-stall boundary

## Defining SI recovered through Europe PMC BioStudies

The original SI Appendix is now available from BioStudies. Page 1
identifies the modified Ad1 and Ad2 orders, the 5′-biotinylated Bio3
primer and the Pu/Pi diagnostic pair with terminal phosphorothioate
bonds. Pages 3–4 assign Bio3 to the published extension and distinguish
Pu/Pi QC from E7350S Universal/Index 1 QC. The sample depositor also
lists Bio3U as an alternative. The drawn Bio3 state follows the
published preparation. Exact use of the alternative in the selected
replicate remains open.

The SI's sequence-analysis section reports paired 50-base reads and
assigns the lesion call to two reference bases upstream of the aligned
Read 1 start. Read 2 provides the opposite mate for the paired genomic
alignment. The matched HiSeq 2500 archive stores 48 bases per mate.
The published SI names the production primer family. Exact stock orders,
sample-index cycles and occupied contacts remain open.
[Original SI Appendix](https://www.ebi.ac.uk/biostudies/files/S-EPMC5068337/pnas.1614430113.sapp.pdf)
[Selected archive run](https://www.ncbi.nlm.nih.gov/sra/SRR3623538)



Hu et al. (2016), [Cisplatin DNA damage and repair maps of the human genome at single-nucleotide resolution](https://doi.org/10.1073/pnas.1614430113).

## Capped evidence and current boundary

One reader,28October2026; published main article PMC5068337, Results developing Damage-seq, Figure1 caption, lesion-coordinate interpretation and Materials/Methods. The full main HTML/text is available; generic EuropePMC XML returnedHTTP500. **SIAppendix pnas.1614430113.sapp.pdf remains unavailable through the fetched PMC download gate**, with exact locator in externalMANIFEST.tsv. No challenge bypass attempted. Mandatory full-bundle scraper returned no exact oligos; this is not evidence that the missing SI lacks sequences. No abstract-only claim is substituted for a detailed chemistry review: this pass reads the main full text but remains limited by the chemistry-relevant SI.

## Positive main-text workflow

Main Methods reports GM12878 cells,200µMcisplatin/oxaliplatin and1.5/3h treatments; exact drug/assay/run matching remains to be checked in SI rather than inferred from the compressed sentence. The separate XR-seq assay has additional chemistry and is not the same library. Main Results/figure establish the following order:

1. Isolate genomic DNA, sonicate, end-repair and ligate the first adapter.
2. Denature and immunoprecipitate Pt-adduct-bearing single-stranded DNA using anti-Pt antibodies. No perfect selection of damaged strands is implied.
3. Anneal a biotinylated primer to adapter1 and extend with NEBNextQ5. Bulky lesions block extension. The **new primer-derived strand stops adjacent to the lesion; the Pt adduct remains on the original template**, rather than being copied into the new DNA or chemically removed by polymerase. Undamaged/full-length extension products can also occur.
4. Streptavidin purification enriches biotinylated extension products, then adapter2 is ligated and indexedPCR forms the library. Exact oligo sequences, biotin position, ligation ends, strand-separation conditions and PCR geometry remain unassembled pendingSI; these are not claimed unpublished.
5. Source reserves1%ligation products for twoPCR quality tests. Different primer sets distinguish products associated with full-length/unblocked extension versus all products. Exact assay primers and library run mask remain unresolved in this pass.

## Molecular fate versus computational filtering

The model retains both stalled and unblocked extension classes through the source library endpoint. Full-length/undamaged-derived reads are discarded **after sequencing** when the read begins with adapter1's5′sequence; computational filtering is not a physical molecular discard during ligation. The source places the cisplatin lesion immediately5′upstream of the aligned read start, enrichingGG(and lesserAG) contexts. The reported boundary is an inferred lesion location, not the chemical identity of a nucleotide in the new strand. No fixed genomic position or universal single-nucleotide blocking efficiency is assumed.

The source notes this implementation does not detect rare Pt interstrand crosslinks. Its prediction of applicability to other bulky lesions is not equivalent to an experimentally modeled conversion for every adduct class.

## Related branch and deferreds

The same paper modifies UVXR-seq for platinum adducts by reversingPt withNaCN before amplification. This is an explicit **Pt-XR branch** inheriting components from UVXR-seq, not evidence that Damage-seq inherits the TFIIH capture/adapter/photolyase recipe. No constructor is imported from XR-seq.

Deferred: SIAppendix original and its linked chemistry sources, exact adapter/primer polymers and reagent/end details, molecular binding/stall/strand-retention validation, run configuration, and independent second reader. The partial graph is source-positive preparation order with unresolved chemistry, not a completed protocol review or missing-information acceptance.

## 2026-10-30 public preparation review

Reinspected the same published main original: Results developing Damage-seq, Figure 1 caption, lesion-coordinate interpretation and Methods. The bundle scraper was rerun; zero hits do not establish missing oligos. The chemistry-relevant SI access hold remains unchanged. The public page presents the positive main-text preparation with unresolved end chemistry, strand separation, exact oligos and run settings.

The extension now has an explicit unassigned molecular reagent supply. The PCR supply is conceptually partitioned into catalytic, nucleotide-bearing and nonincorporated portions of one unresolved supply; this is not a source-disclosed formulation, fresh extra additions or a verified kit recipe. Both stalled and unblocked molecular classes remain through library formation. The reserved 1% ligation-product QC aliquot stays analytical, and adapter-1-starting background read removal remains post-sequencing. No new absence claim or complete review is asserted.

## Sequence review follow-up

The defining paper delegates detailed Damage-seq preparation and read analysis to its own SI Materials and Methods. The published Methods' citation to the earlier UV-XR-seq paper applies to the distinct Pt-XR-seq branch. The supplement was still inaccessible through the PMC attachment, publisher supplemental URL and Europe PMC mirror during this pass. Its availability remains the prerequisite for resolving the original adapter and primer assignments. [Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC5068337/) · [PMC supplement](https://pmc.ncbi.nlm.nih.gov/articles/instance/5068337/bin/pnas.1614430113.sapp.pdf)

Two later studies identify Bio3U for the corresponding extension in their own preparations. The same-author human HS–Damage-seq paper calls its method modified for improved sensitivity. The mouse-organ cisplatin study uses a later preparation with its own methods. These sources identify a candidate primer family to compare with the original supplement. Its use in the 2016 human preparation remains unverified. [Human HS–Damage-seq](https://pmc.ncbi.nlm.nih.gov/articles/PMC5495279/) · [Mouse-organ Damage-seq](https://pmc.ncbi.nlm.nih.gov/articles/PMC6338751/)

## Ligation and PCR input follow-up

The published Results and Figure 1A establish first-adapter ligation to the
repaired fragments and second-adapter ligation to the recovered biotinylated
extension products. The private model shows the representative repaired duplex
with its first adapter stock and the recovered extension pool with its second
adapter stock. It carries the second-adapter-bearing stalled and unblocked
classes through the QC split into indexed PCR. The drawn adapter regions assign
no junction bases or occupied register.

The SI Appendix could not be inspected through the PMC attachment, Europe PMC
attachment, or publisher supplement links in the available web route. The
original supplement is still required for exact oligo orders and terminal
geometry. No public sequencing reads were sampled.

[Published article and supplementary-file index](https://pmc.ncbi.nlm.nih.gov/articles/PMC5068337/#sec19)

## Scope of the cited UV-XR-seq original

The published Damage-seq Materials and Methods assigns reference 13 to
Pt-XR-seq. In that original, the Materials and Methods sections
“Oligonucleotides and adaptors,” “XR-seq assay,” and “Sequencing and
genome alignment” give the adapter and primer assignments for excised
repair oligomers. Its adapters contact the captured oligomer's two ends.
The Damage-seq Results and Figure 1A instead assign the first adapter to
end-repaired genomic fragments and the second adapter to extension
products recovered through biotin. The shared two-adapter terminology is
insufficient to transfer the UV-XR-seq adapter or PCR primer assignments.
The defining article's SI Materials and Methods remains the outstanding
original for the Damage-seq handoff.
[Reference 13, published UV-XR-seq](https://pmc.ncbi.nlm.nih.gov/articles/PMC4421983/)

## Representative lesion and stalled daughter

The published “Cisplatin Damage-seq and XR-seq Products” section and
Figure 2 report an upstream GG enrichment and a preference for A
immediately before GG. The extension panel now depicts a selected
Pt-d(GpG) context with that upstream A. It shows the original
5′→3′ template, its strand-local Pt mark and the opposing copied
interval ending beside the damaged bases. The copied genomic interval
and the primer stay symbolic. The two products remain part of the
preparation alongside the unblocked background class.

This local view uses sequence evidence from the original figure and
Results. It does not assign a genomic coordinate, original primer
order or universal stall position. Publisher and PMC supplementary
routes remain blocked in the source review. No sequencing reads were
sampled.
[Published article, Figures 1 and 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5068337/)

## Polymerase-made end before second-adapter ligation

The defining Results and Fig. 1A carry the biotinylated Q5 extension products into streptavidin recovery and then second-adapter ligation. The recovered preparation now shows the stalled and unblocked products as separate primer-derived DNA strands, each with a polymerase-made terminal 3′ hydroxyl. Their paths continue into the corresponding adapter-bearing products. The drawing leaves the original Pt-bearing template as a separate molecular class. The sequence and modification state of adapter 2, any intervening handling of the DNA ends, and the occupied ligation geometry remain unresolved. The named SI Appendix remained inaccessible through the publisher, PMC and Europe PMC URLs in this pass. No reads were sampled. [Defining Results and Fig. 1A](https://pmc.ncbi.nlm.nih.gov/articles/PMC5068337/)


## Original cisplatin sample Ad2 record

The original GM12878 cisplatin Damage-seq sample record (GSM2186611, GSE82213),
Extraction protocol, specifies T4 DNA ligase for Ad2 attachment to the recovered
strand’s 3′ end. It prints a 5′-phosphorylated
`AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT` donor and a
`ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNNNN` splint, each with a 3′ SpC3 block.
The fixed sequences pair over the entire donor. The five randomized splint bases
extend beyond the donor’s ligating 5′ phosphate and can align with the copied
strand’s terminal bases. The schematic uses that geometry and shows the sealed
donor on each primer-extension product class. The occupied genomic bases and the
individual splint species remain unspecified. This resolves the Ad2 stock boundary
left open above for this sample. The defining SI and complete run geometry remain
open. No sequencing reads were sampled.
[Original sample preparation record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2186611)

The same GM12878 cisplatin sample record prints both Ad1 oligo orders
and identifies dA-tailing before Ad1 ligation. The ordered strands share
a 14-base paired region and leave the 3′ dT beside the opposite
phosphate. The shown junction class is inferred from this local register.
The record also specifies a phosphorothioate bond before dT and a
distal C3 spacer on the phosphorylated strand. Complete occupied seals
remain open. [GSM2186611, Extraction protocol](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2186611)

For the selected GM12878 cisplatin replicate, the depositor's Extraction
protocol records a HighPrep cleanup and dilute-TE elution after Ad1 ligation,
then urea and heat denaturation before antibody capture. The retained
antibody-bead fraction passes through PEXU, PEX, IP buffer and TE washes.
The eluted DNA is extracted and precipitated before Q5 extension. The model
traces these fractions without assigning recovery or binding efficiency.
[Study sample GSM2186611, Extraction protocol](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2186611)

## Conditional Bio3 landing at Ad1

The original GSM2186611 Extraction protocol prints a 5′-biotinylated
Bio3 primer, `TGACTGGAGTTCAGACGTGTGCTCTTCCGATCT`, and lists Bio3U as
the alternative for subtractive hybridization. Computing the complement
places Bio3 across the phosphorylated Ad1 strand and the genomic dA
immediately before it. The terminal primer dT pairs with that added dA,
so the local contact crosses the inferred ligation seal. The depositor
describes both options without identifying a replicate-specific choice.
The reference view leaves that choice and the complete library open.
[Study sample GSM2186611, Extraction protocol](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2186611)

## Extension workup in the cisplatin sample preparation

The [GSM2186611 Extraction protocol](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2186611)
places Exonuclease I digestion of excess primer immediately after Q5 extension.
It then describes HighPrep PCR bead recovery, heat denaturation and rapid
chilling, followed by capture on Dynabeads MyOne Streptavidin C1. The record lists this workup for
both primer alternatives, Bio3 and Bio3U. The graph follows the
recovered DNA through these operations and leaves residual free-primer amounts,
template carryover and the replicate-specific release branch unassigned.


The study deposit links GM12878 Cisplatin Damage-seq Rep1 (GSM2186611)
to SRX1818664. Its matching run SRR3623538 is paired-end HiSeq 2500.
The model records both acquired mates. The read lengths, index mask and
occupied primer contacts remain open. No reads were sampled.
[Study sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2186611) · [ENA run report](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRX1818664&result=read_run&fields=run_accession,experiment_title,library_layout,instrument_model)

## Indexed PCR and library recovery

The Damage-seq portion of the deposited extraction protocol records HighPrep
bead recovery after Ad2 ligation, indexed PCR using NEBNext Q5 Hot Start
HiFi PCR Master Mix and NEBNext Multiplex Oligos for Illumina, then a second
HighPrep bead cleanup before library quantification. The model now follows
both recoveries. The record gives the multiplex product family and leaves
the specific ordered primers and index assignment open. The defining SI
Materials and Methods remains required. Its PMC file and PNAS publisher
route did not yield the original during this review.
[Study sample GSM2186611, Extraction protocol](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2186611) ·
[Defining SI Appendix](https://pmc.ncbi.nlm.nih.gov/articles/instance/5068337/bin/pnas.1614430113.sapp.pdf)

🟢 The selected GM12878 cisplatin replicate GEO record reports 11–13 library PCR cycles, HighPrep cleanup and PicoGreen quantification before sequencing. The fluorescence aliquot is separate from the retained two-class library.

### Checkpoint 3940 source follow-up

Run SRR3623538 for the selected GM12878 cisplatin replicate lists paired HiSeq 2500 sequencing and 96 mean deposited bases per spot. The archive fields leave each mate length, exact cycle mask and loaded primers open. The linked defining SI remained inaccessible through the PMC, publisher and Europe PMC routes checked. [Source](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRR3623538)

### Checkpoint 3960 source follow-up

The exact sample record separates the Ad2 temperature-controlled hybridization from addition of the T4 ligase, buffer, PEG and water for overnight sealing. The graph follows the hybridized preparation into the ligation. The same record delegates an earlier damage-IP method and lists two extension-recovery alternatives. The defining SI remains inaccessible; the official PMC Cloud listing has no objects for PMC5068337. [GSM2186611 extraction protocol](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2186611&targ=self&form=text&view=full) [PMC Cloud listing](https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix=PMC5068337.)

### Extension DNA recovery before Ad2

GEO GSM2186611, Sample extract protocol, gives two release paths after streptavidin capture. Bio3 uses hot-water elution and ethanol precipitation. Bio3U uses USER and FastAP, subtractive selection and DNA recovery. The graph shows the handoff from bead-bound DNA to DNA in solution before Ad2, with the primer and release path for the selected replicate still unassigned. [GEO GSM2186611](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2186611)

### Recovered extension strand before Ad2

The selected preparation captures biotin-labeled extension products and
recovers extension DNA for Ad2 ligation. The corresponding view keeps both
extension end classes and labels any original DNA carryover as unresolved.
The two deposition-described release paths remain alternatives. The defining
SI Appendix is still required to establish native details.
[Published Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5068337/) ·
[Selected sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2186611)

### Fixed deposited mate lengths

The complete SRA run record for the original GM12878 cisplatin replicate
GSM2186611/SRR3623538 identifies two fixed 48-base reads. This resolves the
previous aggregate 96-base spot description. The acquisition cycle mask,
mate-specific lesion-boundary primer contact, and original SI Appendix
remain open. [SRR3623538](https://www.ncbi.nlm.nih.gov/sra/SRR3623538)

## NEBNext indexed library and publication review (2026-12-20)

The graph hold `native_indexed_library` asked for the production index primers
and occupied read sites. SI Appendix (Damage-seq preparation, text lines
~1085–1145 and the Sequencing section ~1400–1560, re-read) names NEBNext Q5 Hot
Start HiFi PCR Master Mix with "NEBNext Multiplex Oligos for Illumina" for 11–13
cycles, E7350S Universal/Index 1 for the Ad2 QC PCR, HiSeq 2500, ≤4 multiplexed
samples per lane and paired-end 50-nt reads. These are standard vendor primers;
under the 2026-12-20 rule they are drawn from `lib/illumina.py` as 🟡 inferred:

- 🟡 NEBNext Universal PCR Primer (P5 + Read 1 site) anneals to the Ad2 donor
  (Ad2 donor = reverse complement of the Read 1 site) on either retained class.
- 🟡 NEBNext Index Primer = P7 + 6-nt i7 window + Read 2 arm; its 3′ part matches
  Bio3 (Bio3 = Read 2 site without its first G), so it primes on the first copy.
- 🟡 Final library: P5–Read 1–genomic interval (template sense)–Read 2–i7–P7.
  Read 1 starts at the Ad2-derived end, so the lesion lies immediately 5′ of the
  aligned Read 1 start; unblocked products begin Read 1 with Ad1 (Pu) sequence,
  which matches the SI cutadapt filter on Pu.
- The i7 read is implied by multiplexing but its cycles are not reported; it is
  declared as an unassigned role. The archive stores 48 bases per mate.

The page now shows the workflow before the sequencing readout and carries the
graph-completion marker.
