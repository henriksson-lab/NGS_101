# CLAPS-seq

Defining article: [CLAPS-seq](https://doi.org/10.1093/nar/gkab1022).

🟢 Read the actual published PMC8643665 main77–129 and published supplement TableS1 originalPDFp2/lines33–88. Two originals, counted before opening; the earlier worker's source selection and scraper are retained. Mandatory scraper found11candidates in one representation. All five whole production oligos/modifications were checked in the original rendered TableS1. This capped pass is not a complete linked-source or missing-information audit.

CLAPS-seq labels genomic8-oxoG (OG) with an amine-biotin reagent and uses captured template-dependent extension/complement recovery to prepare sequencing libraries. It is distinct from the paper's synthetic OG controls, ELISA, ordinary input libraries and other protocols that happen to use similar adapter bodies. The graph declares its own chemistry and imports only canonical fixed sequence constants, with no PADD constructor inheritance.

## Whole source orderings

🟢 AD1T: `Phos-GATCGGAAGAGCACACGTCTGAACTCCAGTCA-SpC3`.

🟢 AD1B: `NNNNNGACTGGTTCCAATTGAAAGTGCTCTTCCGATC*T`.

🟢 AD2T: `Phos-AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT-SpC3`.

🟢 AD2B: `ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNNNN-SpC3`.

🟢 Extension Primer: `TGACTGGAGTTCAGACGTGTGCTCTTCCGATCT`.

`SpC3` is a chemical3′ block, not another base; `*` is the source terminal phosphorothioate bond. The extension primer retains both its initial and terminal T beyond the imported reverse-complemented core. Whole-line source fixtures check these orderings rather than accepting a short substring of an original oligo. RandomN5 purposes/read-cycle mapping remain unassigned. The underlined `OG` in control OGT is one damaged guanine notation, not literal O+G bases in the selected genomic input.

🟢 The source anneals each adapter pair at100µM each in50µl hybridization buffer, boils2min then slowly cools25°C. Scenes check the Ad1 fixed14bp pairing stem and its terminalT opposite a source dA-tailed fragment end. Ad2 has the full source fixed duplex plus its random5nt3′ splint region. A conditional target-end segment represents a complementary member of that pool: selected bases/member and full released product are not assigned. The model shows the local dA–AD1T bond and the conditional extension-strand–AD2T bond. The full sealed products and the frequency of each register remain open. Prepared adapter stocks have selected reaction doses and untransferred remainders.

## Selected genomic preparation

🟢 Label8–10µg extracted HeLa genomicDNA using the same chemistry as main77:20mMamine-PEG11-biotin/5mMK2IrBr6 in100mMphosphatepH8, ice5min. G50column passage quenches/removes reagents; ethanol recover. The biotin probe is an actual molecular contribution. Labelled/unlabelled/background classes remain possible; no perfect selectivity or stoichiometric conversion is imposed. Selected endogenous or bromate-treated cohort identity is unassigned; extraction/ELISA are outside the model boundary.

🟢 Shear labelled DNA to average600bp using Q800sonication, then select the source up-to5µg purified-fragment input with remaining stock unresolved. The intervening purification method/fractions are unassembled; no new post-shear cleanup recipe is invented. End-repair/dA-tail with historical NEBE6040. Ligate Ad1 at100pmol perµg inputDNA using NEBNextT4QuickLigase4°Covernight;0.7×FragSelect cleanup/elute15µl0.1×TE. The graph does not invert the source's label-before-shear order.

🟢 Bind5µl streptavidinC1 beads in source buffer with10µg salmon sperm DNA4°C1h. Blocking DNA is a molecular input that can contribute background. Retain bead-bound material through the source B&W/II/III/TE wash sequence, resuspending6µl. Unretained affinity fractions remain physically distinct with unassigned subsequent fate.

🟡 In the representative Ad1-tagged template, the terminal 3′ T of the Extension Primer pairs to the ligated dA across the junction. The initial 5′ T pairs with the terminal A of AD1T. The model checks the entire printed primer footprint in this register.

🟢 Add30pmol ExtensionPrimer and extend with KAPAHiFi98°C21s/68°C2min. The source prepared extension reagent stock has explicit co-present KAPA catalyst and molecular nucleotide components. Its original nucleotide supply mode, doses and full buffer formulation remain unassembled; no separately supplied nucleotide dose or repeat primer addition is invented. Extension outcomes include stalled, readthrough and unextended classes without perfect stopping/recovery claims. Add1.5µlExoI37°C10min, then an equal volume1%SDS. The synthetic-model assay's15min ExoI treatment is not imported into the genomic10min recipe.

🟢 Wash B&W/II/III, then elute with fresh0.1MNaOH/0.1%CA630 at room temperature2min. Collect released complementary extension strands; biotinylated template/resin is an unresolved separate fraction. Neutralize using0.5Macetic acid and ethanol recover. The sequenced path is the released complement, not an assumed elution of the biotinylated OG-bearing template.

🟢 Ligate40pmolAd2 using InstantStick-endLigaseMasterMix4°Covernight;0.8×FragSelect cleanup. Send2% ligatedDNA to analytical library-quality inspection and the rest to production PCR using historical E7335L orE7600S multiplex oligos and NEBNextUltraIIQ5M0544S. The production PCR takes the retained Ad2-tagged extension product and models the forward and reverse primer roles separately from the Q5 polymerase. The exact kit members, landings and cycling program remain open. Qualified libraries have an unquantified selected loading aliquot and remaining stock; actual pooling combines it with other qualified library aliquots supplied at an explicit external boundary. Their stocks, identities and volumes are unassembled, without an equimolar claim, before HiSeqX/NovaSeq sequencing. The published sequencing and alignment Methods establish a genomic read pair, displayed as two mates in the private preview. Run lengths and complete primer/index landing remain open.

## Remaining scope

The named kit options differ: E7335L has a universal primer and an
indexed primer, and E7600S has both i5 and i7 primers. The terminal region
printed for the E7335 universal primer is also present at the E7600 i5
primers’ 3′ end. Both manuals show a phosphorothioate bond before the
terminal T. The model uses the shared sequence to infer the local Ad2T
contact for either kit and leaves the kit-specific 5′ primer region
unassigned. The complete E7335 first-copy model remains conditional.
The available 2024 manuals describe the same catalogue families. The
study's historical choice, lot, index members and occupied sites remain open.
[NEB E7335 manual, v8.0_6/24, p. 5](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335.pdf#page=5)
[NEB E7600 manual, v6.0_6/24, §1.1](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7600.pdf)

Whole end-prep/extension/PCR formulations, exact selectedN5 members, biological damage identities, complete sealed products, read masks and quantitative recovery remain open model questions. Control-OGT biochemical assays, input-kit libraries and computational duplicate/guanine-coordinate filters are separate scopes. They are not physical purification or validation of every modelled molecule. No additional disclosure document or confirmed absence is invented.

## Component ancestry and prepared inputs, 2 November 2026

🟢 The published Results (PMC8643665, text165) explicitly describes combining
and optimizing the selective OG-labeling strategy of OG-seq (reference22,
DOI10.1021/jacs.6b12604) with the DNA-polymerase-stalling strategy of Damage-seq
(reference28, DOI10.1073/pnas.1614430113). These are two distinct component
relationships. OG needs the bulky chemical label to produce the stalling readout;
neither the original lesion chemistry nor the complete library recipe is assumed
equal to its predecessor.

The input named “other qualified libraries” is a sequencing-pool contribution,
not a library imported for CLAPS chemistry. The same published Methods121
prepares each CLAPS library locally before qualifying and pooling it. Its exact
pool members and amounts remain unassigned; pooling does not identify another
protocol as their producer. The independently prepared genomic-input controls
in Methods125 remain separate from the selected CLAPS library route.

Two conditional PCR diagrams now show how a complete first copy from the AD2T contact creates the opposite site. The copied terminal sequence pairs to the 33-base E7335 indexed-primer footprint. The exact study kit, selected indexed primer and occupied products remain open. [NEB E7335 Set 1 primer table](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335_e7500_-e7710_e7730.pdf)

The selected product of the end-repair and dA-tailing step now shows an
unknown genomic duplex with opposed 3′ dA overhangs. This is the substrate
for the two-ended Ad1 ligation described in the published Methods. The
E6040 vendor procedure for user-supplied adapters supports the blunt
intermediate before dA-tailing. The graph leaves historical cleanup
details, 5′ groups and incompletely processed fragments unresolved.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8643665/)
[NEB E6040 user-supplied adapter procedure](https://www.neb.com/en/protocols/2012/05/30/protocol-for-use-with-end-user-supplied-primers-and-adaptors-e6040)

## Selected stalled extension and released complement

Published Figure 1A shows the selected extension ending one nucleotide
before labelled 8-oxoguanine. The “Affinity purification and primer
extension” Methods specify bead-bound extension, removal of excess
primers, and NaOH release of the complementary strand followed by
neutralization and ethanol recovery. The private page now shows the
Supplementary Table S1 primer in one selected extension duplex and
carries that sequence into the released strand. The labelled template
is depicted separately at the duplex stage and remains on the bead
side of the release. Genomic sequence, actual stall outcomes and
whole library PCR/read geometry remain open.

For the paper's alternative E7600S kit, the vendor reference i5 arm has the
same contact on Ad2T. A complete first extension would create a site for
33 bases at the E7600 i7 primer's 3′ end. One additional base of the vendor
i7 arm lies outside that local footprint. The 2024 manual supplies the
reference arms. The historical primer pair and native occupancy remain open.
[NEB E7600 manual v6.0, pp. 11–12](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7600.pdf?rev=cb9607f8d9b9466a834ef3c206ff2600#page=11)

### Checkpoint 4040 source follow-up

All ten HeLa records in GSE181312 report paired NovaSeq 6000 and a mean of 300 deposited bases per spot. These metadata cover the selected library types in the series and leave each mate length, exact acquisition cycles, and index or primer assignments open. [Official RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=GSE181312)

The selected HeLa sequencing pool now reaches a separate NovaSeq 6000 acquisition step based on the deposited study metadata. The exact read lengths and occupied sequencing primer sites remain open. [GSE181312 RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=GSE181312)

The qualified production aliquot now carries the representative PCR
duplex into the reported pool. It preserves the same molecular state
as the remaining stock. The native adapter arms and exact multiplex
primer assignments stay symbolic.

## Carryover from primer annealing and quality control

The bead-bound template entering extension retains the annealed primer
view and the primer already added to that tube. The ligation quality check
keeps its allocated molecular view separately from the retained production
stock. The source does not establish a molecular change during the quality
check or specify the selected indexing oligos.

### Inferred molecular continuity

🟡 Carry both previously checked ends of the first-copy reference into the selected amplified DNA class. The universal primer arm now remains visible alongside the Extension Primer-derived terminal interval. No stock choice between E7335/E7600, acquired index, exact cycles or full reaction occupancy assigned. Paired deposited application reads cannot distinguish the two compatible indexing kits.


## Genomic readout and retained extension product

The genomic HeLa readout follows the complementary extension strand collected during alkaline release. Published Data processing tests the reference base one nucleotide upstream of the oriented read boundary, using the start for forward alignments and the end for reverse alignments. The three endogenous HeLa-S3 records in GSE181312 (SRR15324464–SRR15324466) report paired NovaSeq 6000 and an average of 300 deposited bases per spot. The other records belong to genomic input and the distinct treated groups. These data describe the archive and do not assign per-mate cycles or the exact library PCR and read contacts. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8643665/) · [Study archive](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE181312)


## Retained strand through second adaptor ligation

Published Figure 1A, Methods lines 113–121 and Supplementary Table S1 support a selected extension that stops before the tagged lesion. In the illustrated strand, the five bases shown at the potential Ad2 contact are the terminal part of the same copied interval carried out of the alkaline release. Ligation and the conditional first PCR copy keep that interval. The genomic extension Methods name KAPA HiFi. The catalogue number printed separately for the synthetic OGT assay does not establish the stock used on genomic DNA. Historical multiplex primer choice, index, complete occupied contacts and native read layout remain open. No reads were sampled.

[Published article and Supplementary Table S1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8643665/)

## Genomic extension and library PCR use separate stocks

The published genomic extension Methods name KAPA HiFi. The synthetic OGT
assay specifies KM2605 and uses the same stated thermal program. This
supports a candidate for the genomic reaction, but stock identity and
formulation remain open for genomic DNA. The graph follows the dNTPs
as consumable input from the prepared extension reagent.

For library amplification, the study explicitly names NEB M0544S.
NEB's product information identifies Q5, dNTPs, magnesium and buffer in
that supplied master mix. The graph attributes those components to the
same stock. Study-specific oligo kit selection, the selected index,
and native PCR and sequencing contacts remain open. No reads were sampled.
[Published CLAPS-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8643665/)
[NEB M0544S Product Information](https://www.neb.com/en-us/products/m0544-nebnext-ultra-ii-q5-master-mix)

The run statistics for SRR15324464–SRR15324466 establish two 150-base
mates per deposited spot for each endogenous HeLa-S3 replicate.
The Methods leave the programmed cycle mask and acquired indexes
unassigned. The Results assign the lesion-adjacent boundary to Read 1.
The compact view follows the retained extension through release,
adapter ligation and PCR. The full preparation preserves recovery and
wash views. Native PCR and read contacts remain unresolved.

[Published Results and Data processing](https://pmc.ncbi.nlm.nih.gov/articles/PMC8643665/) · [First replicate](https://www.ebi.ac.uk/ena/browser/view/SRR15324464) · [Second replicate](https://www.ebi.ac.uk/ena/browser/view/SRR15324465) · [Third replicate](https://www.ebi.ac.uk/ena/browser/view/SRR15324466)

## What the two cited predecessors establish

The OG-seq Supporting Information describes labeling after fragmentation
and sequencing a recovered complementary strand with a Swift library kit.
CLAPS-seq labels before fragmenting and prepares its own sequenced strand
through primer extension. Damage-seq Figure 1A and its accompanying Results
explain how a blocked extension creates a lesion-adjacent read boundary.
Damage-seq enriches the lesion with an antibody and captures the extended
primer. CLAPS-seq captures the tagged genomic template and releases the
copied strand. Both citations support the component strategies. The
study-specific adapters, primer contacts and library finishing come from
the CLAPS-seq preparation. The historical E7600S instructions remain an
open procedural source, so no raw reads were sampled in this review.

[OG-seq Supporting Information pp. S2–S3](https://doi.org/10.1021/jacs.6b12604.s001) · [Damage-seq Figure 1A and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC5068337/) · [CLAPS-seq Methods and Figure 1A](https://pmc.ncbi.nlm.nih.gov/articles/PMC8643665/)

The amplified duplex in the open view shows the interval shared by
both candidate kit models after a complete first copy. The outer arms
remain unassigned. The current E7600S manual lists a 2024 update to its
adapter and primer section. Its reference contacts support the shared
model while the study-era oligos and acquired index roles remain open.

[NEB E7600S manual, primer tables and revision history](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7600.pdf)

### Retained Ad2 contact and matched reads

The selected complementary DNA ends immediately before the labelled guanine in the inferred stopping model. After release from the original template, a compatible member of the Ad2 N5 pool can hold that terminal window against the Ad2 arm. The product shows the annealed splint and the local covalent join. The exact native splint member, post-ligation occupancy and full PCR primer contacts remain open. The three endogenous HeLa-S3 archives each store fixed 150-base mates. Read 1 supplies the coordinate next to the candidate lesion and Read 2 maps the opposite end. The current E7600 manual’s revision history lists v4.0 in January 2020 and v5.0 in July 2022, with a revised primers and adapters section in v6.0. The v6.0 contact is a comparison and the exact study kit and printed revision remain open. [CLAPS Figure 1A, Methods and Supplementary Table S1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8643665/) · [NEB E7600 manual revision history](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7600.pdf#page=14)

## Library assembly review (2026-12-21)

🟢 Published Methods (PMC8643665 lines 117–121): KAPA HiFi extends the Extension Primer on the bead-bound genomic DNA; after Ad2 ligation the libraries are amplified with NEBNext Multiplex Oligos for Illumina (E7335L or E7600S) and NEBNext Ultra II Q5 (M0544S), then sequenced paired-end on HiSeq X or NovaSeq.

🟡 Ad2T is the reverse complement of the TruSeq Read 1 sequence, and the Extension Primer is bases 2–34 of the TruSeq Read 2 primer ({{= chem.EXTENSION == chem.TRUSEQ_READ2[1:] }}). The standard NEBNext Universal PCR Primer therefore pairs with Ad2 and the NEBNext Index Primer pairs with the copied Extension Primer. Under the 2026-12-20 rule for standard vendor chemistry the schematic draws the E7335 primers and the standard Illumina Read 1, Read 2 and Index 1 primers as inferred; the E7600S dual-index alternative changes only the outer index arms and stays as a PCR detail view. Read 1 begins one base 3′ of the labelled lesion. The Ad2 N5 splint is a degenerate pool that is not copied into the sequenced strand.

🔴 The i7 member used per sample and the index cycles are not reported; Index 1 is declared unassigned. Mate length (150) comes from the three HeLa-S3 NovaSeq archives.
