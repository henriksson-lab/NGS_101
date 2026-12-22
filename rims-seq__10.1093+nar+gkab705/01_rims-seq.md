# RIMS-seq: limited alkaline treatment between USER and PCR

Baum et al. (2021), **Rapid identification of methylase specificity (RIMS-seq) jointly identifies methylated motifs and generates shotgun sequencing of bacterial genomes**, [published defining article](https://doi.org/10.1093/nar/gkab705), [published PMC original](https://pmc.ncbi.nlm.nih.gov/articles/PMC8565308/).

Two originals inspected: published main Methods114–120, selected Results188–212 and the separate bisulfite comparison122–130; published SI Supplementarytext1 and FigS1 caption. Original SI pages2–3 were rendered during figure-location checking; no exact strand/primer geometry or performance claims are taken from those views. The mandatory scraper returned three candidates across three twins. One is the SI's modified 8-oxo-dG validation oligo; apparent long sequences in the main are motif strings, not an operational adapter inventory. Hits do not establish absence of primers or detailed kit instructions. The superseded preprint was not read; its automatic retrieval failures are not current source requests.

🟢 This is an actual library-preparation boundary rather than a different motif-calling algorithm: limited heat/alkaline treatment is inserted **after kit USER treatment and before PCR**. The historical unmethylated-loop-adapter route is source-qualified separately from the methylated-adapter/Q5U bisulfite control. No current NEB kit constructor is imported as if it proved the source's historical chemistry.

Selected source route:

1. Start with100ng isolated gDNA, sonicate in50µl1xTE using CovarisS2 nominal200bp insert setting. Actual fragment coordinates, genome sequence and methylation sites remain unassigned.
2. Follow the historical NEBNextUltraII E7645 manufacturer preparation through adapter ligation, using the regular **unmethylated loop-shaped adapter**, then include USER treatment. Exact kit revision, literal loaded adapter strands, end polarity/junctions and USER cleavage inventory remain unassembled from the inspected originals. These are open scope questions, not confirmed undisclosed information.
3. Add1MNaOHpH13stock to0.1Mfinal and incubate60C3hours. Cool immediately on ice and add1Macetic-acid stock to0.1Mfinal. The model preserves these as stock/final source values; it does not predict exact final pH or complete conversion. The tested0.5M/1M/time variants remain alternatives within the same protocol, not extra entries.
4. Purify neutralized material with ZymoOligoCleanandConcentratorD4060 and elute20µl0.1xTE. The discussion's proposed omission of this cleanup was explicitly untested; it is not adopted as the source route.
5. Amplify using the historical UltraII PCR protocol (printed ER7645) and E7337A multiplex oligos. The source optimizes cycles per sample; exact cycles, full primer/index sequences and polymerase identity are not assembled here. The source's separate bisulfite comparison explicitly names Q5U, which is not imported into RIMS-seq.
6. Perform0.9xNEBNextSamplePurificationBeads cleanup, elute25µl0.1xTE, allocate a separate TapeStationHighSensitivityDNA1000 QC aliquot and acquire paired-end Illumina reads. Actual instrument, run lengths, index-cycle mask and molecular primer-binding/read geometry remain unassembled.

🟢 The SI's source explanation distinguishes **m5C→T** from **C→U**. It attributes selective amplification to uracil intolerance and explains an R1 C→T versus reverse-complement R2 G→A imbalance. Chemical base products, polymerase compatibility, inherited library orientation and reported read bases are distinct claims. The private graph does not establish a perfect U gate, quantitative conversion, guaranteed strand origin or nucleotide-resolution calls for any particular specimen. Original U-bearing DNA and other reaction species are not physically deleted merely because they may fail amplification; all classes remain until an actual physical workup.

🟢 SI Supplementarytext1 investigates a separate 8-oxo-dG LC-MS substrate, written `/5FAM/TGGAGATTTTGATCACGGTAACC/i8oxodG/ATCAGAATGACAACAAGCCCGAATTCACCCAGGAGG/3Rox_N/` (line-wrap space in the ROX token removed). The FAM/internal8-oxo-dG/3′ROX identities are retained. This is **not an adapter or primer** in the selected library route and is not silently added to its sample. Optional XP12 validation/spike experiments and the bisulfite comparison's lambda spike remain separate from the generic RIMS sample. No absence of other damage is inferred from these controls.

No source-supported developmental parent is established by this bounded pass. Manufacturer delegation is an unresolved historical component, not permission to inherit the current site's NEB constructor. Read mapping, motif enrichment, downsampling and genome assembly are computational operations. The molecular model has no inferred native-variant repair or perfect unwanted-template removal.

The earlier capped pass left the adapter and readout geometry unassembled; that hold was discharged on 2026-12-21 with standard NEBNext chemistry (see the last section).

## PCR precursor and reagent identity

The RIMS-seq PCR input shows one strand of the cleaned treated DNA with opened adapter arms at both ends. The pre-publication E7645 version 6.1 (May 2020) manual shows USER opening the ligated hairpins before amplification (Figure 1, §2). The paper puts alkaline treatment and cleanup between USER and PCR. The model leaves strand occupancy, exact adapter bases and genomic conversion state unresolved.

The paper calls E7337A its multiplex-oligo product. NEB’s component tables identify E7337A as the adapter and list the universal and index PCR primers separately. The discrepancy leaves the study’s exact multiplex set and index assignment unresolved. The article labels its primary preparation kit E7645 and prints ER7645 in the PCR paragraph, while the NEB manual names E7645. The model uses E7645 for the documented adapter-opening topology.

## K-12 sample and amplification reference

The selected route uses the paper’s nonpathogenic *E. coli* K-12
MG1655 genomic DNA. Figure 2 and its Results report the endogenous
CCTGG context. The input drawing shows this local sequence with an
unassigned genomic coordinate. The article reports paired-end
acquisition for the corresponding RIMS-seq libraries.

The pre-publication E7645 v6.1 manual’s *PCR Enrichment of
Adaptor-ligated DNA* section specifies Ultra II Q5 Master Mix.
The graph identifies that catalyst as a manufacturer reference
for the delegated PCR. The printed oligo number E7337A corresponds
to the adapter in NEB’s component tables, so the actual selected
index set and both primer contacts remain open.
[Published article, Methods and Figure 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8565308/)
· [NEB E7645 manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7645.pdf)

### Indexed-primer contact on the historical E7337A reference

The 2016 NEB E7335 revision 3.1 manual prints the E7337A adaptor's
internal dU, the E6861A universal primer, and the shared indexed-primer
3′ tract with a phosphorothioate bond before its terminal dT. The graph
pairs that 32-base tract to the opened reference arm plus the insert's
dA. This checks a vendor reference junction. The article places E7337A
under PCR, and the actual adapter lot and index primer assignment remain
unresolved.
[NEB E7335 revision 3.1, pp. 5 and 7–9](https://doczz.net/doc/7811747/manual-nebnext-multiplex-oligos-for-illumina--index-prime...)

## TapeStation observation after library recovery

The [RIMS-seq library preparation Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8565308/)
place the High Sensitivity DNA1000 size observation after the final
purification and before sequencing. The graph tracks the analytical
aliquot into the measured profile and reserves the remaining physical
library for loading. The actual profile, assay amount and native
sequencing primer assignments remain unassigned.

## Declared end-preparation handoff

The defining Methods delegates all pre-USER steps to the named Ultra II
E7645 kit. [NEB E7645 manual v6.1_5/20, Figure 1 and End Prep](https://www.neb.com/-/media/nebus/files/manuals/manuale7645.pdf?rev=8b4c7f67ccca4b4a805ceed982ef49b6)
assigns end repair, phosphorylation and dA tailing to one preparation.
The selected duplex keeps opposing dA termini as it enters ligation.
This conditional reference leaves the original study revision and
covalent adapter junction unresolved.
## Native K-12 sequencing records

The SRA experiment list for SAMN02604091 assigns native K-12 3-hour RIMS-seq
to SRX10301008 and SRX10301015 on NovaSeq 6000. The sample also has independent
control libraries. The methods and experiment summaries support paired reads
for the selected treatment. The precise cycle mask, sample-index cycles and
occupied primers remain open. No reads were sampled.
[NCBI SRA sample experiment list](https://www.ncbi.nlm.nih.gov/sra?term=SAMN02604091)

## Deposited native K-12 runs

The native MG1655 3-hour sample and replicate, SRX10301008 and SRX10301015,
resolve to SRR13921556 and SRR13921549. Official RunInfo records 8,134,650
and 7,404,375 paired NovaSeq 6000 spots, respectively. Each averages
200 deposited bases per spot. The archive totals leave mate-specific
lengths, instrument cycle masks and index cycles open. The visible
molecular route follows adapter ligation, opening and limited genomic
deamination into PCR. No reads were sampled.
[Defining article](https://pmc.ncbi.nlm.nih.gov/articles/PMC8565308/)
[Official SRX10301008 RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX10301008)
[Official SRX10301015 RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX10301015)

The selected K-12 readout groups substitution contexts across each library.
The published motif analysis assigns R1 C-to-T and R2 G-to-A to the
foreground, with R1 G-to-A and R2 C-to-T as the background. The matching
NovaSeq records store fixed 100-base mates. The read orientation explains
the complementary substitution labels without assigning the physical
sequencing primer contacts.
[Published RIMS-seq Data Analysis and Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8565308/)

## Standard NEBNext library geometry (2026-12-21)

🟡 The paper names only standard NEBNext components: the Ultra II E7645
kit, the regular unmethylated loop-shaped adapter and NEBNext Multiplex
Oligos for Illumina. Under the 2026-12-20 standard-chemistry rule the
schematic now draws these from the NEB E7335 component orders, marked
inferred: the dU hairpin adapter seals to both dA-tailed ends, USER opens
both loops, and the alkaline treatment acts on the separated opened
strands. The index primer's 3′ tract pairs across the opened Read 2-side
arm and the insert dA of the T-bearing strand; the universal primer
pairs with the copy of the opposite arm. Ultra II Q5 stalls at uracil,
so the uracil-bearing strand is not drawn as an amplified copy. The
final library is the single-indexed NEBNext structure (P5, Read 1 arm,
insert, Read 2/Index 1 arm, 6-nt i7, P7). The index member and the
native cycle mask stay open. The E7337A component discrepancy is still
declared on the page. This discharges the earlier historical-kit hold;
it does not claim that the study used a particular kit revision.
