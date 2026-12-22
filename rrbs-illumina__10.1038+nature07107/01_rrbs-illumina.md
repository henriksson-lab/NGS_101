# RRBS (Illumina)

Meissner et al. (2008), Genome-scale DNA methylation maps of pluripotent and differentiated cells. DOI: https://doi.org/10.1038/nature07107

The catalogue entry represents the 2008 Illumina implementation of reduced representation bisulfite sequencing, not a claim that RRBS originated in 2008. MspI selects a reproducible CpG-rich genomic fraction before methylation-sensitive chemical conversion.

## Sources read

🟢 The defining article's associated accepted author manuscript, PMC2896277, Methods Summary (text lines 112–120), assay rationale lines 68–70. This is an author manuscript, not a verified publisher version of record.

🟢 Publisher Supplementary Information, `nature07107_41586_2008_BFnature07107_MOESM261_ESM.pdf`, Supplementary Figure S2 and its caption (text lines 1010–1186), Figure S1 caption and Table S2 sequencing context. The illustration supplies C→U chemical conversion and subsequent copy-strand sequencing; its illustrative short genome strings are not library oligos. Other fetched presentation slides were not inspected. The subsequently fetched supplementary-data workbook was sampled only at the HCP-state header (text lines1–5: methylation, expression and histone-state data); its full contents remain deferred. A final whole-bundle scraper rerun still gave only the same illustrative Figure S2 strings.

## Preparation and molecular interpretation

1. 🟢 Digest 1–10 µg mouse genomic DNA with 10–100 U MspI. Isolate 40–120 bp and 120–220 bp fractions; the selected genomic roles remain unbounded in the model, because a size interval is not an exact insert sequence.
2. 🟢 Fill in and add terminal 3′ A. Phenol extraction and ethanol precipitation follow this end processing. DNA and reaction components remain together until that physical workup.
3. 🟢 Ligate pre-annealed Illumina adapters containing 5-methylcytosine in place of cytosine using the specified Illumina DNA preparation kit/protocol. QIAquick cleanup follows. The present source pass does not assign the historical complete adapter polymers or infer them from later TruSeq libraries.
4. 🟢 Treat adapter-bearing DNA using the Qiagen EpiTect Bisulphite kit. The Figure S2 idealization shows unmethylated C becoming U and methylated C retained. Chemical U precedes PCR; the model does not relabel it as T before copying. Conversion efficiency and noncanonical cytosine species are not established by this class diagram.
5. 🟢 Preparative PCR, QIAquick cleanup, then a final 4% NuSieve agarose selection: 130–210 bp or 210–310 bp adapter-ligated products; QIAquick gel recovery.
6. 🟢 Illumina 1G Genome Analyser, 36 bp end reads. Align against a bisulfite-converted reduced representation reference; C/T evidence is interpreted relative to strand and reference. An individual C call alone does not establish complete methylation specificity.

## Evidence boundaries

🟡 A partial graph preserves the source order and separates chemical conversion from copying and readout. Its historical kit, exact adapter ligation geometry, PCR primer members and complete sequencing-primer landing sites remain unresolved. No adapter or index polymer is borrowed from another RRBS implementation. Unknown index/run settings are not a claim of absent indexes.

The PMC supplementary attachment is currently gated, while a publisher Supplementary Information PDF is available and inspected above. Exact equivalence of those two exports was not asserted. The exact Illumina kit revision used in the study, EpiTect workup detail, and cited 2005 RRBS precursor remain follow-up targets. This capped first pass is not a two-reader missing-information review.

## Lineage

The article explicitly cites Meissner et al. (2005), DOI 10.1093/nar/gki901, for RRBS/reduced representation; source scope is the restriction-selected bisulfite strategy. The 2008 Illumina adapter chemistry is owned here and is not inherited from that older method. Later RRBS-based methods may cite this paper; each child needs its own component evidence.

## Bounded publication assessment, 30 October 2026 — source hold

Private RRBS model now declares molecular nucleotide supplies for fill-in/3A extension and preparativePCR, aggregate kit ligating catalyst class, actual reactive bisulfite-containing supply and actual SYBR-green stain. The manual unavailable junction includes an inferred contextual source3A substrate-only Scene/typed3prime end, with opposite adapter/end and full junction unassembled. Source size-fraction collection selection and loading stock/remainders are explicit without asserting an unreported fraction pool. No full historical kit formula or polymer is invented.

The required SourceItem unreviewed_original remains unchanged: full publishedVOR comparison and original cited Illumina DNA preparation/EpiTectworkup instructions remain relevant and unreviewed. AssociatedAM+publishedSI are not fullVOR or original kit instruction equivalence. No excluded/not-applicable coverage was added.

The normal publication gate still rejects the source obligation. The generated page is a private source-scope preview, with no protocol-complete marker; this pass does not recommend catalogue promotion. Source acquisition was not expanded.


## December 2026 final publication and historical kit follow-up

The final Online Methods identify Klenow exo-minus, dATP, dGTP and 5-methyl-dCTP for combined fill-in and A-tailing, and keep the two size fractions separate through sequencing. They name genomic PCR primers 1.1 and 2.1, specify PfuTurbo Cx Hotstart, and describe the approximately 14-hour bisulfite schedule, elution and 18–24 preparative PCR cycles. [Final article PDF, Online Methods](https://www.whba1990.org/uploads/4/0/1/1/4011882/dna_methylation_4.pdf#page=6)

Illumina's 2007 *Preparing Samples for Sequencing Genomic DNA*, part 1003806 Rev. A, specifies the same PCR primer names and a single 3′ dT overhang on its adapter. The September 2012 Illumina genomic-DNA sequence section prints the corresponding single-end adapter and two PCR primer frameworks. The private page shows dA/dT ligation-ready geometry with an inferred forked DNA adapter based on that kit-family reference and the study's explicit methylcytosine substitution. The study's own polymerase and conversion procedure take precedence over the generic manual. Oligonucleotide sequences © 2007-2012 Illumina, Inc. All rights reserved. [Historical Illumina guide](https://ptacts.uspto.gov/ptacts/public-informations/petitions/1544165/download-documents?artifactId=xAxzG-Eq3GfNs340ETBkt_4JG-fmPAv0ufu-eqEPYKMLyX3uI1gIBjM) · [Illumina sequence letter, p. 10](https://content.ilabsolutions.com/wp-content/uploads/2013/04/Illumina-adapter-Sequences.pdf#page=10)

The source hold remains active. Open items include the precise historical kit revision, original EpiTect cleanup instructions, and the complete library and run-primer geometry. No public sequencing reads were examined.

## EpiTect workup

The April 2006 EpiTect Bisulfite Handbook identifies kit 59104 and describes
binding in Buffer BL to an EpiTect spin column, washing with BW, on-column
desulfonation with BD, and further BW washes. The final Online Methods
specify the study's extended conversion schedule and recovery in 20 µL
elution buffer. These study settings control the model. [QIAGEN handbook, kit contents](https://www.yumpu.com/en/document/view/4644642/epitect-bisulfite-handbook/4)
[QIAGEN handbook, cleanup steps 6–14](https://www.yumpu.com/en/document/view/4644642/epitect-bisulfite-handbook/18)
[Meissner et al., final Online Methods](https://www.whba1990.org/uploads/4/0/1/1/4011882/dna_methylation_4.pdf#page=6)

The workflow now distinguishes sulfonated uracil after the conversion
incubation from desulfonated uracil in the recovered PCR input. The first
column recovery and the final wash/elution each expose the removed
material. The experimental kit revision and carrier RNA use remain
unassigned. The publication gate still holds the exact stock applicability
and complete adapter–template and sequencing assignments open.

## Restriction window and 2005 predecessor

The 2005 predecessor used BglII-selected fragments, conversion-dependent
PCR primers and clone-based sequencing. The 2008 configuration uses its
locally specified MspI and Illumina preparation. The digest shows one
representative intact MspI site and the resulting 5′ CG overhang on a
selected daughter fragment, with unknown genomic flanks. Neither the old
primer set nor a genomic coordinate is assigned to this digest.
[2005 Methods and Figure 1](https://doi.org/10.1093/nar/gki901)
[NEB MspI cleavage specification](https://www.neb.com/products/r0106-mspi)

The private PCR view checks the historical primer 2.1 match across the selected insert-derived dA and retained methylated donor arm. Adapter C denotes 5mC in this conditional view. The genomic U illustrates a separate converted base outside the primer contact. Native occupancy of either primer and full study amplification remain unresolved. [Illumina Adapter Sequences, v22, p. 99](https://support-docs.illumina.com/SHARE/AdapterSequences/1000000002694_22_ilmn-adapter-sequences.pdf)


## MspI fragment ends before adapter ligation

Supplementary Figure S2 shows two 5′ CG overhangs on a retained
MspI fragment with an unknown genomic interior. The published Methods
specify Klenow fill-in with 5-methyl-dCTP as the cytosine nucleotide, and
3′ dA tailing. The schematic uses that mix to label the newly filled
cytosine on each strand as 5mC. Figure S2 depicts UUG/GUU after bisulfite
treatment at the illustrated CCG/GCC filled ends, including both
cytosines in those triplets. The reason for the difference between the
reagent list and the figure is unresolved.

### Recovery before methylated adapter ligation

After fill-in and 3′ dA tailing, the study extracts the DNA with phenol and
then precipitates it with ethanol. The schematic carries the DNA-containing
fraction through those two recoveries into adapter ligation. The exact
recovery and carryover by fragment class remain unassigned.
[RRBS library preparation Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC2896277/)

### Reciprocal PCR contact on a conditional first copy

The historical primer 1.1 has a 3′ suffix equal to the full 33-base
candidate long adapter strand. The model pairs that suffix to the
complement that would be produced if extension from the opposite junction
traversed the long arm. The remaining 5′ primer sequence is unpaired.
The study-specific adapter and extent of extension remain open.
[Illumina sequence letter, p. 10](https://content.ilabsolutions.com/wp-content/uploads/2013/04/Illumina-adapter-Sequences.pdf#page=10)

The final Online Methods describe a separate analytical PCR to choose
the preparative cycle count. The graph allocates 0.5 µl of converted
DNA to that assay, then follows the retained DNA into preparative PCR.
The analytical product has a QC terminal.
[Final Online Methods, MspI RRBS library construction](https://moodle2.units.it/pluginfile.php/465591/mod_folder/content/0/Meissner2008.pdf?forcedownload=1#page=6)

### The historical primer pair on one conditional molecule

The December 2008 Illumina Genome Analyzer letter corroborates the exact
genomic adapter and primer bodies previously checked in the 2012 letter.
The diagram now follows the inferred primer 2.1 copy from the retained
donor junction, across the converted insert, to the full complementary
long arm. Primer 1.1 pairs on that same computed daughter. The definite
vendor orders support the reference geometry, while the actual study
adapter stock and occupied primers remain unresolved.
[Illumina December 2008 letter, p. 1](https://www.seqanswers.com/filedata/fetch?id=303216#page=1)

### Recovery around initial size separation

The final Online Methods describe phenol extraction and ethanol
precipitation after MspI digestion, followed by recovery of unstained
preparative slices with Easy Clean spin filters. A second phenol
extraction and ethanol precipitation follows the spin-filter recovery
before Klenow fill-in. The schematic now shows the two recovery stages.
The 40–120 bp and 120–220 bp fractions remain separate through the run.
The preview follows one representative fraction.
[Final Online Methods, MspI RRBS library construction](https://moodle2.units.it/pluginfile.php/465591/mod_folder/content/0/Meissner2008.pdf?forcedownload=1#page=6)

GEO GSM278888 identifies the mouse embryonic fibroblast MspI RRBS
example and its SRA experiment SRX000295. All five runs list single-end
Genome Analyzer sequencing with mean length 36 bases, consistent with
the published Methods. The GEO sample describes alignment against a
bisulfite-converted reference of predicted MspI fragments. The archived
layout leaves the original adapter stock and exact instrument primer
contacts open. No reads were sampled.
[GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM278888)
[NCBI run metadata](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX000295)

The published Online Methods, “MspI RRBS library construction,” report
that analytical PCR selected the minimum cycle count needed for
preparative amplification. The graph now passes that decision into the
production PCR and keeps the analyzed material outside the library.
The study's selected count for each preparation remains unassigned.

[Published Online Methods](https://courses.cs.duke.edu/spring13/compsci662/pdf/meissner.2008.pdf#page=6)

The December 2008 Illumina Genome Analyzer letter identifies the genomic
DNA sequencing primer. Its entire 33-base body has a unique contact on
the conditional duplex, with extension into the adjacent genomic flank.
The comparator does not establish which primer stock was loaded for the
five study runs.
[Illumina Genome Analyzer letter, p. 1](https://www.seqanswers.com/filedata/fetch?id=303216#page=1)

### Checkpoint 3940 source follow-up

Published Online Methods separate excision of two SYBR-green-stained size classes from QIAquick recovery. The graph traces the selected size class within a gel slice through extraction and keeps other gel material outside the loaded branch. The two classes stay separate, and the historical QIAquick stock and native primer occupancy remain open. [Published Online Methods](https://courses.cs.duke.edu/spring13/compsci662/pdf/meissner.2008.pdf#page=6)

### Alignment copy and methylation calls

The published Online Methods, Sequence alignments and data analysis, describes converting residual read C to T for alignment against similarly converted 36-base ends of predicted 40–220 bp MspI fragments. The original C/T calls supply the methylation estimates. The alignment conversion is computational. [Published Online Methods](https://courses.cs.duke.edu/spring13/compsci662/pdf/meissner.2008.pdf#page=6)

The private preview follows the selected loading aliquot into the
Genome Analyzer context recorded for GSM278888 and SRX000295.
It keeps the 36-base single-end study read distinct from the separate
historical comparator primer. Visible reaction sequence is available,
but the exact historical kit applicability remains an open source item.

## Molecular state follow-up

The published MspI RRBS library preparation separates excision of an
unstained preparative size fraction from recovery with an Easy Clean spin
filter. The diagram now carries one of the two stated size classes through
these distinct operations. Its original 2008 adapter stock and occupied
primer sites remain unassigned.

The selected MEF acquisition declares Read 1 for sequence analysis.
The model uses the verifier's defined read-use value, while the
associated manuscript and sample metadata supply the reference and
single-end context. The exact study adapter stock and loading primer
remain open. [Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC2896277/)

The final PCR workup now separates electrophoretic resolution on preparative agarose from SYBR Green staining, band excision and recovery. The graph follows one of the source size fractions. [Published Online Methods](https://www.whba1990.org/uploads/4/0/1/1/4011882/dna_methylation_4.pdf#page=6)

The final Online Methods describe eight preparative PCR reactions per
selected size fraction. The schematic now follows eight separate
template aliquots through amplification. The products are shown entering
a shared cleanup, with the point of pooling marked as inferred. The
two insert-size fractions remain separate.
[Final Online Methods](https://www.whba1990.org/uploads/4/0/1/1/4011882/dna_methylation_4.pdf#page=6)

The preparative PCR products now carry the conditional legacy-primer
duplex through pooling, purification, gel selection and library
submission. This model carries the same inferred sequence into the
recovered band while retaining the source's converted-base classes.
The production kit revision and native read-primer assignment remain
open.


Illumina's February 2009 catalogue lists the genomic adapter mix and PCR primers 1.1 and 2.1 in both the full FC-102-1001 kit and the FC-102-1003 oligo-only kit. It lists the Genome Analyzer genomic sequencing primer separately in the cluster generation supplies. The paper's preparation primer names therefore identify the commercial family. The exact study preparation stock, loaded sequencing primer and occupied junctions remain open. [Illumina catalogue, printed pp. 60–61](https://www.illumina.com/content/dam/illumina-marketing/documents/products/guides/2009_product_guide_dna_sequencing.pdf#page=7)

## The MspI boundary in the conditional copied library

The final Online Methods supply 5-methyl-dCTP as the cytosine nucleotide
in the Klenow fill-in. The selected duplex marks each newly incorporated
5mC at its own position. In the conditional converted strand, a native
unmodified cytosine at the read-facing `CGG` boundary yields `UGG`,
which gives `TGG` after library amplification. At the opposite end the
fill-in cytosine remains represented as C beside the converted native
base. Supplementary Figure S2 gives a schematic conversion with both
cytosines converted. The displayed candidate uses the explicit nucleotide
mix in the final Methods and retains the figure discrepancy. Actual
conversion, sample methylation and native primer occupancy remain open.
[Final Online Methods](https://www.whba1990.org/uploads/4/0/1/1/4011882/dna_methylation_4.pdf#page=6)
[Supplementary Figure S2](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnature07107/MediaObjects/41586_2008_BFnature07107_MOESM261_ESM.pdf)

The five SRA runs of SRX000295 (GSM278888) have one deposited 36-base
read per spot with zero length standard deviation. This is consistent
with the published 36-base Genome Analyzer readout. The occupied
primer and historical run recipe remain unresolved. No reads were
sampled. [Original SRA XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRX000295&rettype=full&retmode=xml)

## Vendor-chemistry discharge (2026-12-20)

The three remaining holds concerned standard Illumina genomic-DNA chemistry:
the adapter revision, the preparative PCR primers 1.1 and 2.1, and the
Genome Analyzer sequencing primer. The published Online Methods (typeset
article, Methods paragraph on RRBS library construction) name the Illumina adapter
with 5mC in place of C, the Illumina DNA preparation kit and protocol, and primers
1.1 and 2.1 for the PCR. Under the 2026-12-20 rule for standard vendor chemistry,
these components are drawn from the Illumina oligonucleotide documents already
cited here, marked 🟡 inferred, without an exact historical revision. The study's
own change, 5mC in the adapter, stays drawn.

The model now carries concrete adapter sequence through ligation, bisulfite
conversion and desulfonation (adapter C is 5mC and is not converted), and the PCR
copies end in the primer 1.1 and 2.1 sequences. The final library is the
two-primer copy already checked here: Read 1 (36 bases, single end; matches the
five deposited MEF runs) starts at the converted MspI boundary (TGG).
The genomic bases between the boundaries stay schematic. The fill-in 5mC
discrepancy (Methods nucleotide mix versus Supplementary Figure S2 schematic)
remains declared and shown on the page.
