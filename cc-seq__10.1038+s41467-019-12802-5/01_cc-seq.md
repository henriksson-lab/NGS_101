# CC-seq: covalent cleavage-complex sequencing

Gittens et al. (2019), *A nucleotide resolution map of Top2-linked DNA breaks in the yeast and human genome*. [Defining article](https://doi.org/10.1038/s41467-019-12802-5).

## Selected source scope

🟢 Published PMC6813358 main Methods205–225 and calibrated-library paragraph261; Results53–63; published Supplementary Information Table5 actualPDFp17 and SupplementaryFig1 caption321–327. Two originals inspected in this bounded pass; mandatory oligo scraper run. Source identities, access and deferred work are in the source review. The source-data workbook exceeded the fetch limit; main identifies it as experimental source data, not the adapter table. Neither peer-review nor reporting-summary PDFs were read as chemistry authority.

## Preparation

🟢 Nonproteolysed DNA is isolated by ethanol fixation, SDS/phenol-chloroform extraction and ethanol precipitation, with RNaseA treatment. For the selected human component, source cells are distributed over three400µl aliquots; subsequently aliquots are combined to1ml. Physical remainder/allocation beyond the described amounts is unassigned. Yeast additionally uses Zymolyase spheroplasting; this is a separate source branch, not inferred nuclease digestion.

🟢 Sonicate300–400bp, dilute withTE, add high-salt Triton/sarcosyl buffer and distribute approximately20µg per silica column. Reapply flowthrough; sixTEN washes then100µlTES elution. This antigen-independent protein-affinity boundary differs from antibody capture. Eluates are pooled to500µl, proteolysed with1mg/mlProteinaseK30min60°C, precipitated with glycogen/NaOAc/ethanol, and resuspended52µl. Actual2µlQubit aliquot is separate from50µl production.

🟢 Historical NEBNextUltraII end repair/dA-tailing and customP7 ligation precede AMPure cleanup. TDP2 is then added to the50µl eluate plus50µl reaction buffer:3µl10µM recombinanthumanTDP2,1h37°C. After cleanup/elution52µl, customP5 is ligated WITHOUT another end-repair step. The source explains this avoids dephosphorylating3′phosphate termini from3′CCs. Whole historical kit composition/aliquot bridge and sealed products remain unassembled.

🟢 Final17µl eluate splits2µlQubit/15µlPCR. Source universalP5/indexedP7 primers and historical kit PCR have unassembled whole-orderings/cycles in the selected scope. AMPure cleanup,200–600bpBluePippin and Bioanalyzer precede multiplex pooling. SourceMiSeqKitv3–150cycles PE75 or NextSeq500Kitv2–75cycles PE42 are separate alternatives, not silently rounded. Computational aligner/terminalMapper and filtering are not physical library selection.

🟡 The PCR graph uses the 15 µL production aliquot and tracks the universal P5 primer, indexed P7 primer pool, and polymerase separately. The precursor view shows the two adapter regions of a representative amplifiable fragment. Exact primer pairing and the composition of the production aliquot remain open.

## Adapter structures

🟢 Table5 gives annealed P5/P7 and defines Ti as inverted dT joined through3′–3′phosphodiester. The opposite5′terminalA(P5) orG(P7) is a nucleoside with3′OH, as source states. The source structure, including all fixed bases and terminalmodifications, must remain distinct from an ordinary phosphorylated duplex. Model-owned constructors compute complementary placements; whole reaction products are unassembled.

## Scope and questions

🟡 This is a private partial molecular model, not full validation or a complete source audit. Main identifies the source mechanism, but exact historical kit internals and whole PCR/index/read landing remain unassembled. Calibrated yeast experiments add separately prepared human DNA after sonication at1:100 molar ratio; not imported into the selected human preparation. Spo11/Top2 are source branches of this single defining method, not additional collection entries. No confirmed publication-absence claim.

Computed modified-ordering inventory (actual5′→3′; nonstandardterminalnucleosidesdescribedabove):

- P5top: {{= chem.SOURCE_ORDERINGS["p5top"] }}
- P5bottom: {{= chem.SOURCE_ORDERINGS["p5bottom"] }}
- P7top: {{= chem.SOURCE_ORDERINGS["p7top"] }}
- P7bottom: {{= chem.SOURCE_ORDERINGS["p7bottom"] }}

Bothsourceadapters have a3′Tcohesiveligationend andoppositeblockedend. The invertedterminalTisretained asanucleotidewithnonstandard3′–3′linkage, not discardedtofit apair. SourceTable5pairs32bpP5/33bpP7; wholeproductsunassembled.

## TDP2 end after hydrolysis

The selected human TOP2-linked end is drawn with the 5′ phosphate
left by TDP2 hydrolysis. The graph carries that end through AMPure
recovery into P5 ligation. The Table 5 adapter provides a known 3′ T
end. The corresponding dA contact is conditional because the full
native partner-strand geometry at the newly unmasked end is open.
[Published CC-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6813358/)
[Original characterization of TDP2](https://pubmed.ncbi.nlm.nih.gov/19794497/)

## Sheared-end P7 seal

The published human CC-seq Methods and Supplementary Table 5 support
a representative linkage between the sheared fragment's dA-bearing
3′ hydroxyl and the modified P7 adapter's 5′ phosphate. The private
schematic carries that seal through AMPure recovery and TDP2 unmasking
of the opposite end. The companion genomic strand and the precise
P5 junction remain open.
[Published CC-seq Methods and Supplementary Table 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC6813358/)

## Post-PCR dilution before bead recovery

The published CC-seq Methods (PMC6813358 JATS line 221) describe adding 50 μL of 10 mM Tris-HCl to completed PCR reactions before AMPure XP isolation. The graph separates this dilution from bead cleanup and elution. The historical primer geometry remains open.

## Source follow-up

The NEB E7645/E7103 Ultra II manual version 6.1_5/20, PCR Enrichment p. 7, describes the Q5 master mix as one addition with separate universal and indexed oligos. The graph exposes the catalytic and nucleotide functions of the PCR mix. The vendor revision postdates the study, so the exact historical formulation and chosen oligo stock remain open. [NEB manual](https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7645.pdf?hash=E17CC0CF4BFB58B13509FFEE3883C024&la=en-us&rev=8b4c7f67ccca4b4a805ceed982ef49b6#page=7).

### Checkpoint 3920 source follow-up

The selected budding-yeast Top2 archive SRP186446 contains twelve paired runs. Six MiSeq runs average 148 deposited bases per spot and six NextSeq 500 runs average 83. The published Methods report paired 75-base and paired 42-base acquisition respectively. Exact archive processing, loaded primer contacts and index acquisition remain open. [Official NCBI RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRP186446)

### Inferred molecular continuity

🟡 The selected covalent junction puts the genomic dA just before the custom P7 core. Their contiguous bases supply the full compatible 34-base indexed-primer tract. The inferred first copy now carries that relation into library recovery. Historical P7 stock, opposite P5 end and primer occupancy, actual paired cycle mask and index remain open. Prior run record was yeast and does not apply to this human route.


## Paired-end readout of the selected human branch

The published Deep sequencing Methods describe paired 75-base MiSeq or
42-base NextSeq 500 acquisition and terminalMapper calls of the
protein-linked 5′ terminus. The source reports a physical 200–600 bp
BluePippin library selection before Bioanalyzer molarity assessment.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6813358/)

The human Top2 archive SRP187576 contains paired deposits of untreated
asynchronous wild-type RPE-1 replicates SRR8670109 on NextSeq 500 and
SRR8670118 on MiSeq. The original XML reports mean and standard deviation
of 41.49 ± 0.77 bases for both NextSeq mates and 74.49 ± 0.89 and
74.49 ± 0.94 bases for the MiSeq mates, respectively. These are deposited
length statistics. The actual cycle masks, index acquisition and occupied
sequencing-primer sites remain open.
[NextSeq replicate XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR8670109&rettype=full&retmode=xml) ·
[MiSeq replicate XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR8670118&rettype=full&retmode=xml)

## Silica enrichment and library source coverage

The original enrichment method reloads each column’s first flowthrough
onto that column before washing. The graph now follows the reload from the
first-pass flowthrough and the same membrane, then carries the retained
material into washing, TES elution and pooling. The checks cover the
selected column and its peers independently. The final unretained fraction
has no assigned later fate.

The source inventory covers the named Proteinase K and recovery supplies,
custom adapters, TDP2 treatment, PCR contributions and final allocation
for sequencing. The schematic distinguishes the formerly protein-linked
P5 end from the sheared P7 end of the untreated RPE-1 route. The historical
Ultra II revision and PCR stock, occupied sequencing sites and cycle
masks remain open. No raw reads were sampled.
[Published Methods and Supplementary Table 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC6813358/)

## Separate Ultra II end-preparation and ligation supplies

The E7645/E7103 guide v6.1 lists separate End Prep Enzyme Mix and End
Prep Reaction Buffer supplies. It adds the Ligation Master Mix after end
preparation. The CC-seq schematic uses that component boundary as a
same-kit inference and carries the resulting DNA directly into the
custom P7 ligation. The guide dates its v4.0 and v5.0 releases to April
and June 2018. It identifies changes to the kit component presentation
and PCR cycle recommendations between those versions. The study does
not specify which release applied. The investigated older NEB protocol
URL did not return the historical original.

The P7-side local seal stays visible through TDP2 and P5 ligation.
The exact historical PCR stock and acquired primer sites remain open.
[Published CC-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6813358/) · [NEB E7645/E7103 manual, §§1–2 and p. 14](https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7645.pdf?rev=8b4c7f67ccca4b4a805ceed982ef49b6)


## Library ends in the untreated human preparation

Supplementary Figure 1a,d depicts an added 3′ dA on the strand opposite
the covalently linked 5′ end before TDP2. TDP2 exposes the 5′ phosphate.
The 3′ dT on the Table 5 P5 adapter pairs with that pre-existing dA,
allowing ligation without another end repair. The figure assigns Read 1
to the P5-side former protein-linked terminus and Read 2 to the
P7-side sheared end. Figure 1b,c separately shows the library selection
against 3′ protein-linked ends and fragments with P7 at both ends.

The inferred diagram joins both strands at the P5 side of the eligible
5′-linked class and retains the local P7 seal. The compatible reference
PCR tracts pair across their respective adapter and genomic dA intervals.
The regional amplicon leaves the actual order and occupancy of the PCR
primers, the outer library ends and index acquisition open.
[Published CC-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6813358/) ·
[Supplementary Figure 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC6813358.1/41467_2019_12802_MOESM1_ESM.pdf#page=2) ·
[Supplementary Table 5](https://pmc-oa-opendata.s3.amazonaws.com/PMC6813358.1/41467_2019_12802_MOESM1_ESM.pdf#page=17)

## Reciprocal P7 continuity

The selected untreated RPE-1 schematic follows both P7-side seals in
the eligible class shown in Supplementary Fig. 1a,d. The genomic 3′ dA
joins the P7 5′ phosphate, and the companion genomic 5′ phosphate joins
the adapter 3′ hydroxyl. The latter phosphate is inferred from the
eligible end-prepared substrate and the ligated geometry. It belongs
to the sheared end, distinct from the phosphate unmasked by TDP2 at
the opposite end. The representative P7 joins carry through P5 ligation
and a regional PCR view. Native occupancy, the historical kit revision
and actual read-primer contacts remain open.
[Published Supplementary Fig. 1](https://doi.org/10.1038/s41467-019-12802-5)
[Manufacturer end-preparation description](https://www.neb.com/en-us/tools-and-resources/video-library/nebnext-ultra-ii-dna-library-prep-protocol)

## Library assembly review (2026-12-21)

🟢 Published Methods (PMC6813358 lines 217–225): the NEBNext Ultra II kit performs end repair and dA-tailing; the PCR step of the same kit uses the universal primer at the P5 end and indexed primers at the P7 end; libraries are sequenced paired-end on MiSeq (v3, 150 cycles, 75-base mates) or NextSeq 500 (v2, 75 cycles, 42-base mates).

🟡 The custom P5 core of Supplementary Table 5 is the TruSeq Read 1 sequence and the custom P7 core is the NEBNext/TruSeq Read 2 arm, so the standard NEBNext Universal PCR Primer and NEBNext Index Primers pair with them. Following the 2026-12-20 rule for standard vendor chemistry, the schematic draws those primers and the standard Illumina Read 1, Read 2 and Index 1 sequencing primers from `lib/illumina.py`, marked inferred, without an exact historical Ultra II manual revision. The final library is {{= len(chem.FINAL_LIBRARY) }} nt with a 16-nt insert placeholder and a 6-nt i7 window. Read 1 begins at the formerly TOP2-linked 5′ nucleotide; Read 2 begins at the sheared end.

🔴 The i7 index member and width used for each sample and the index cycles are not reported; the readout declares Index 1 as unassigned. The schematic draws the 42-base NextSeq layout.
