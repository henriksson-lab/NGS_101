# Hi-C (original2009)

Defining DOI: https://doi.org/10.1126/science.1181369.

## Sources inspected

🟢 Associated author manuscript PMC2858594, main112–118 and Fig1caption320. Original cache: `/husky/henriksson/NGS101_papers/sources/hi-c-original__10.1126+science.1181369/science.1181369_PMC2858594.xml.txt`. Mandatory whole-bundle oligo scraper run; source hits checked against original text/table, not treated as independent evidence.

## Molecular scope

Main-only selected HindIII branch. Biotin nucleotide identity, enzyme/end geometry, cleanup recipe and final adapters require the linked gated Supplementary text. The NcoI replicate is separate. No in-situ or DNase Hi-C recipe is inherited.

1. 🟢 Formaldehyde crosslink spatially adjacent chromatin. Molecular representation: crosslinked DNA and associated protein complexes; no fixed genomic coordinates.

2. 🟢 HindIII digestion; source five-prime-overhang class. Molecular representation: crosslinked restriction fragments with source5′overhangs; small fragments retained.

3. 🟢 Fill overhangs including a biotinylated residue; nucleotide identity pending SI. Molecular representation: blunt genomic ends with incorporated biotinylated nucleotide; exact position and molecular assembly unreviewed.

4. 🟢 Source dilute blunt-end ligation. Molecular representation: ligation-product population including biotin-marked contact junctions and unligated/background classes.

5. 🟢 Source DNA purification, recipe pending SI. Molecular representation: purified ligation-product population; exact partition unquantified.

6. 🟢 Shear purified DNA. Molecular representation: sheared junction-containing and nonjunction DNA fragments.

7. 🟢 Source streptavidin selection. Molecular representation: streptavidin-selected biotin-containing DNA; no perfect contact-product specificity assumed.

## Readout and remaining work

Illumina Genome Analyzer paired-end contact-pair sequencing; full adapter/run/index geometry unassembled.

Supplementary text and Supplementary Figures linked from PMC2858594, canonical requests returned PMC preparing-download gates.

This capped pass is incomplete and makes no accepted missing-information claim. Local preview has no finished-publication marker.


## Bounded publication adjudication — 2026-10-30, batch 17

🟢 Selected HindIII contact-library concept is supported. Source describes biotin-marked ligation junctions, HindIII-site loss/NheI-site creation in caption, and paired-end IlluminaGenomeAnalyzer readout. No exact biotin nucleotide identity or full genomic/end sequence is supplied by a platform name or another Hi-C method. Contact matrices and dataset merging are computational, not physical ligation/pooling.

Formaldehyde and the biotin-containing fill supply are now physical molecular/structural contributions. Fixation conditions remain explicitly unassigned pending genuine SI. The biotin nucleotide identity, enzyme inventory, source doses, complete genomic end/ligation relation and final NGS producer remain unresolved; no other Hi-C recipe is inherited.

🟡 The required pending_assembly item remains uncovered. The original methods and historical paired-end oligo orders support the route shown. Actual occupied adapter junctions, complete PCR products and sequencing-primer contacts remain open.

Curator-written literal source inventory now records only the reviewed actual inputs/operations. It is not derived from graph calls, graph-node enumeration or the existence of an output. The original broad source item is untouched and uncovered. No endpoint is relabeled as a finished library and no source information is claimed confirmed absent.

Closed inspected scopes: Associated accepted manuscript PMC2858594 JATS: Main112–118 and completeFig1caption320: formaldehyde/restriction5overhang fill with biotin residue/dilute blunt ligation/shearing/streptavidin/pairedend; separateHindIII repeats versusNcoI and computational dataset combination.

No additional originals were acquired and no shared architecture was changed. Both private previews retain incomplete publication gates, without finished-page markers.

### HindIII fill-in and contact junction

Figure 1A identifies the HindIII 5′ overhang, blunt fill-in and creation of an NheI site after ligation. Using the HindIII cut at A/AGCTT, the private model derives the 5′ AGCT overhang and its fill-in. Joining two filled HindIII ends produces AAGCTAGCTT, which contains the NheI site GCTAGC. The drawing shows a representative end and junction with unknown genomic flanks. Exact biotin position, historical reagent identities and final library preparation remain open while the original supporting methods are inaccessible. [Defining article](https://doi.org/10.1126/science.1181369) · [NEB recognition and cleavage sites](https://www.neb.com/en/tools-and-resources/selection-charts/alphabetized-list-of-recognition-specificities)

## Supporting Online Material follow-up

The corresponding author’s lab hosts the DOI-labeled original Science
supporting material. Its Hi-C preparation and quality-control sections
(pp. 2–5) establish Klenow fill-in using biotin-14-dCTP and exonucleolytic
removal of biotin at unligated ends before shearing. The representative
HindIII fill-in now marks the newly incorporated cytosine. The graph also
shows the source post-shear end repair and column cleanup, Klenow exo-minus
3′ dA tailing, and recovery of 300–500 bp DNA before streptavidin selection.

The subsequent section identifies on-bead Illumina paired-end adapter
ligation, test PCR with PE1.0 and PE2.0, production PCR at the selected cycle
count, AMPure cleanup, and paired-end sequencing. The printed HindIII and
NcoI PCR oligos in the preceding section are junction quality-control
primers. The historical adapter polymers, PE1.0/PE2.0 binding sites and
complete producer graph remain open. The terminal is still a private
intermediate. [Original Science Supporting Online Material](https://www.aidenlab.org/papers/Science.Genome.Folding.Supplemental.pdf)

## Historical paired-end library finishing

The original Supporting Online Material, pp. 4–6, places Illumina PE
adapter ligation on the streptavidin beads, followed by removal of
unligated adapter. Its four PAGE optimization reactions use separate
bead-bound aliquots. The production PCR uses the material remaining
on the beads and the cycle count selected by the trial. A pre-cleanup
PCR aliquot and an AMPure-purified aliquot go to separate gel checks.
The reported alignment uses two 76-base reads per pair.
[Original Supporting Online Material](https://www.aidenlab.org/papers/Science.Genome.Folding.Supplemental.pdf)

The source names PE1.0 and PE2.0. Illumina's PE DNA table supplies the
matching whole primer orders and adapter strands. The model checks the
paired adapter stem and shows its 3′ dT beside the genomic
substrate's opposed 3′ dA tails. An inferred local view preserves the
end chemistry of the selected fragment. The actual sealed products,
first-cycle PCR contacts, and run-specific cycle selection remain open.
[Illumina Adapter Sequences #1000000002694 v16, p. 72](https://aphl.org/docs/default-source/global-health/illumina-adapter-sequences.pdf#page=80)

## Selected sealed paired-end adapter junction

The source places Illumina PE adapter ligation before the magnetic
washes. A selected end view now checks the dA:dT contact and marks
the two phosphodiester junctions from joining a compatible adapter
to the insert. The wash, pilot aliquots and production aliquot carry
that molecular view forward. The opposite end, actual adapter
occupancy and PCR primer contacts remain unassigned. No reads were
sampled.
[Science Supporting Online Material, p. 5](https://aidenlab.org/papers/Science.Genome.Folding.Supplemental.pdf#page=5)

## Original supplement library finishing review

The original Supporting Online Material sections I (Biotin pull-down and Paired End sequencing) and II (Read alignment and Heatmap generation) were rechecked. The separate 1% aliquots of production PCR before and after AMPure cleanup go onto a single analytical 5% polyacrylamide gel. The sequencing stock comes from the purified remainder. The supplementary read-alignment section confirms paired 76-base reads. [Original Supporting Online Material](https://www.aidenlab.org/papers/Science.Genome.Folding.Supplemental.pdf).

## Retained biotin marks through terminal stripping and end prep

The original Science Fig. 1 depicts the internal ligation-junction
mark. The [authors’ procedural companion, terminal biotin removal](https://pmc.ncbi.nlm.nih.gov/articles/PMC3149993/)
specifies T4 DNA polymerase treatment to remove unligated terminal
marks. The diagram now tracks both internal fill-derived biotin
positions through that treatment, shearing and subsequent end
preparation for one inferred retained contact molecule. Arbitrary
cut locations, internal mark accessibility and recovery across the
mixture remain unassigned.

The original Supporting Online Material calls for AMPure purification of production PCR. The diagram now carries the bound DNA through a separate wash and elution under a conditional vendor reference. The study bead ratio, reagent revision and native PCR footprints remain unassigned. [Original Supporting Online Material](https://www.aidenlab.org/papers/Science.Genome.Folding.Supplemental.pdf) · [Agencourt AMPure XP 000387v001](https://www.zoology.ubc.ca/~rieseberg/RiesebergResources/wp-content/uploads/2012/03/AMPureXPProtocol.pdf#page=6)


The private preview now follows the production fraction through the paired-end handoff after both independent comparison gel allocations. The original Supporting Online Material establishes the paired acquisition. Exact occupied primer contacts remain open.

The original supporting method separates the post-ligation bead transfer, binding-buffer and NEBuffer 2 washes, and final suspension before allocating the trial and production PCRs. Both PCR paths now show the checked regional PE2.0 contact on the retained adapter-bearing strand. The reciprocal PE1.0 contact and native paired assembly remain open. [Science Supporting Online Material, Biotin pull-down and Paired End sequencing](https://www.aidenlab.org/papers/Science.Genome.Folding.Supplemental.pdf#page=5).


### Archive and source scope at checkpoint 13440

The [GSM455133 text record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM455133&targ=self&form=text&view=quick) identifies the HindIII GM06990 sample and links SRX011608. [Original SRR027956 run record](https://www.ncbi.nlm.nih.gov/sra/SRR027956) identifies fixed 76-base forward and reverse reads on the Illumina Genome Analyzer. This matches the Supplementary Methods’ paired 76-base alignment inputs. The individual lane programs and occupied sequencing primers remain unassigned. No reads were sampled.

### Conditional PE1.0 contact after copying the opposite adapter

The existing local PE2.0 footprint starts on the retained representative
strand. A separate reference assumes a compatible PE adapter seal at
the distal end and copying through that arm. Its PE2.0 product exposes
the full 33-base PE1.0 contact. The conditional panel leaves the native
opposite seal, complete first-copy products and occupied sites unassigned.
The verified local PE2.0 contact remains on the production graph. The
readout still precedes the retained molecular workflow. No reads were
sampled. [Illumina PE DNA oligo table](https://aphl.org/docs/default-source/global-health/illumina-adapter-sequences.pdf#page=80)

The conditional two-ended daughter uses the checked PE1.0 contact after copying the opposite adapter. Both legacy sequencing primers from the same Illumina table bind this reference and face the two genomic ends. The separate one-ended PE2.0 copy retains the locally established precursor.

## Retained contact and acquisition scope

The original Supporting Online Material, Section I, describes EDTA stopping
the terminal-biotin removal reaction before DNA extraction and shearing.
The retained product after shearing has the internal contact junction. The
same supplement directly documents retaining PCR DNA on AMPure beads,
discarding the supernatant, and transferring the eluate after bead washing.
The diagram uses these source-described recovery steps.

Section II aligns the 76-base paired reads separately. The official
SRR027956 archive records two fixed 76-base reads for GSM455133. Its sample
and experiment labels identify the HindIII GM06990 preparation. The
checked record does not assign that run to either specific physical lane.

## 2026-12-20 hold review: paired-end assembly and acquisition

The two remaining graph holds (`native_paired_end_assembly`, `native_paired_end_acquisition`)
were reviewed against the published Supporting Online Material (Section I, “Biotin pull-down
and Paired End sequencing”, and Section II alignment), Illumina Adapter Sequences v16 (obsolete
Paired End DNA oligos) and the SRR027956 run record.

- 🟢 The SOM names unmodified Illumina Paired End adapters, Illumina PE1.0 and PE2.0 PCR primers
  and standard Illumina paired-end sequencing. It reports no study modification of these oligos.
- 🟡 Under the 2026-12-20 standard-vendor-chemistry rule, the PE adapter, PE1.0/PE2.0 and the PE
  Read 1/Read 2 sequencing primers are drawn from Illumina v16, marked inferred, with the kit named.
  One sealed adapter end represents the ligated population; this is a representative view, not
  a missing study disclosure.
- 🟢 SRR027956: Illumina Genome Analyzer, two fixed 76-base reads, matching the SOM's paired 76-base
  alignment.
- The PMC author-manuscript supplement copies (download-gated) are superseded by the published
  SOM, which was read in full.

Both holds are covered as modelled; the graph is publishable and the page carries the
graph-complete marker. Lane-to-run mapping is not recorded in the archive and does not change
the drawn chemistry. Earlier statements in this file that these contacts “remain open” are
historical.
