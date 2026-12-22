# TruePrime Single Cell WGA

**Source.** Picher et al., *Nature Communications* 7, 13296 (2016), [doi:10.1038/ncomms13296](https://doi.org/10.1038/ncomms13296), PMC5141293, Methods “Single-cell WGA” in `ncomms13296_PMC5141293.xml.txt`. A SYGNIS *TruePrime Single Cell WGA Kit version 2.0 Handbook* is available from a distributor [mirror](https://www.pacificscience.co.th/userfiles2/fckeditor/121912/file/Sygnis-TruePrime-Single-Cell-WGA-Handbook(1).pdf), pp. 10–12.

- 🟢 The paper puts one visually inspected HEK293 cell in 2.5 µl PBS, adds 2.5 µl Buffer L2, incubates 10 min on ice, adds 2.5 µl Buffer N, then adds 42.5 µl reaction mix. The mix is 26.8 µl water, 5 µl reaction buffer, 5 µl dNTPs, 5 µl TthPrimPol (Enzyme 1), and 0.7 µl phi29 polymerase (Enzyme 2). Incubation is 3 or 6 h at 30 °C followed by 10 min at 65 °C.
- 🟢 TthPrimPol synthesizes the short DNA primers de novo, then phi29 extends them by strand displacement. No synthetic random primer is added in this reaction.
- 🟢 The `GTCC`-bearing synthetic template in Figure 3a and the mycoplasma PCR primers in the Methods are assay and cell-culture reagents, respectively; neither is a primer added to the single-cell WGA reaction.
- 🟢 Methods “Sequencing” (`ncomms13296_PMC5141293.xml.txt` line 156): after amplification the DNA was ethanol-precipitated, then Covaris-fragmented, prepared with “NebNext (NEB)” and paired-end sequenced on HiSeq 2500 with v4 chemistry at GATC Biotech. Results (line 78) give a paired-read strategy with 125 bp read length. The schematic now draws the precipitation as a cleanup before fragmentation (added 2026-10-17). Precipitation and Covaris settings are not reported.
- 🟢 The paper-linked [ENA study SRP085855](https://www.ebi.ac.uk/ena/browser/api/xml/SRP085855) distinguishes TruePrime from the comparator runs. The [TruePrime experiment SRX2134246](https://www.ebi.ac.uk/ena/browser/api/xml/SRX2134246) identifies the paired HiSeq 2500 WGA library and links to run SRR4159313. Its library descriptor and spot layout supply no NEBNext catalogue number, adapter sequence, or index assignment.
- 🟡 The handbook version 2.0 differs at lysis: p. 11 says 5 min at room temperature then 1 min at 95 °C, followed by ice; p. 12 gives 3 h at 30 °C with 6 h optional. The paper gives 10 min on ice and does not identify the handbook revision used. The model follows the paper. This is a source-version difference, not evidence that either source is erroneous.
- 🟡 [SYGNIS announced version 2 on 11 July 2016](https://www.eqs-news.com/news/corporate/sygnis-ag-announces-global-launch-of-trueprimetm-single-cell-wga-kit-v2/b6944fd3-d5aa-471d-a00c-5203ce0835df_en), before the paper's publication. Publication order alone does not date the experiments or identify their kit revision.
- 🔴 The paper does not identify the NEBNext kit generation, chosen adapter or index oligos, or sequencing-primer landing sites. The unresolved vendor revision also limits extrapolation from the version 2.0 manual.

The separately modelled TruePrime purified-DNA WGA branch starts from extracted genomic DNA and Buffer D alkaline denaturation; it must not be substituted for intact-cell lysis.

The 2026-12-03 bounded source check re-read Figure 3a, Figure 9 and the published Single-cell WGA and Sequencing methods. Figure 3a’s printed oligonucleotide is a primase assay substrate. Figure 9 shows primer synthesis from variable genomic sites, so the single-cell path still has no source-assigned oligo sequence. No contemporaneous GATC library-preparation document tied to this experiment was identified in the checked routes.

The local model shows one representative paired priming interval and
the shared dNTP supply. The second reaction view includes both enzymes
because TthPrimPol reprimes newly exposed strands as phi29 extends
primers and displaces DNA. The 7–9-base range in Figure 3d describes
the separate pulse–chase experiment. The single-cell priming sites and
lengths remain unassigned. [Published Figure 9](https://www.nature.com/articles/ncomms13296/figures/9)

The exact NEBNext workflow used by GATC remains unidentified. The
deposit metadata identifies the paired run. Its read sequences were
left unsampled while the applicable library-preparation source remains
unresolved.

### From cultured cells to the selected WGA input

The published Single-cell WGA Methods describe an initial PBS rinse,
trypsin-EDTA detachment, resuspension in culture medium, pelleting and
a second PBS wash. The recovered cells are serially diluted and
counted before dispensing and visual inspection. The local schematic
now follows a selected 2.5 µl single-cell well into L2 lysis and
tracks the removed wash liquids separately. Other allocations remain
outside the selected path.
[Published Single-cell WGA Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5141293/)

The published Single-cell WGA Methods place the complete amplification
mix into the neutralized lysate before priming. The schematic now shows
that handoff with both enzymes, the dNTP stock, water and reaction buffer.
The two molecular views trace priming and strand displacement in that
same mixture.
[Published Single-cell WGA Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5141293/)

NCBI RunInfo for the matched TruePrime run SRR4159313 reports paired
HiSeq 2500 data and an average of 250 deposited bases per spot.
This agrees with the article's 125-base paired strategy. The
metadata does not establish a specific NEBNext workflow or index.
[NCBI RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRR4159313)

The private preview separates GATC's paired HiSeq 2500 acquisition
from the unresolved NEBNext library-preparation step, following the
published Sequencing Methods. The associated run record identifies
paired acquisition without resolving the NEBNext product or historical
oligo stock. The visible reaction sequence gate still fails.

The published Fig. 3a–b primase assay uses a defined short template and Fig. 3d uses M13mp18. The HEK293 single-cell WGA route instead primes its own genomic DNA. Methods gives Covaris fragmentation and NEBNext preparation at GATC Biotech without the exact kit or adapter. The published assay oligo and the separate cell-identity PCR primers do not supply a WGA or NEBNext reaction input.

## Paired reads on the selected single-cell library

The original SRR4159313 archive describes forward and reverse
application reads on HiSeq 2500. Both store exactly 125 bases per
spot, in agreement with the paired 125-base strategy in the paper.
The preview follows a de novo primer into a local strand-displacement
copy, then shows the amplified genomic fragment used in the
sequencing library. The displayed priming position and width are
schematic.
[Matched SRA run](https://www.ncbi.nlm.nih.gov/sra/SRR4159313)

The April 2016 NEB E7335 oligo manual v3.1 links the same oligo family
to E6000, E6040, E7370 and E7645 and prints both insert-facing flanks.
The later NEB oligo sheet independently lists the same two
flanks. These sources support an inferred local paired-read diagram.
The exact GATC kit, identity and location of any index,
native junctions and occupied contacts remain open. Archived read
sequences were left unsampled.
[Period NEB E7335 manual](https://manualzz.com/doc/23807359/new-england-biolabs-nebnext-multiplex-oligos-for-illumina...) · [NEB E7335 v8.0 manual](https://www.neb.com/-/media/nebus/files/manuals/manuale7335.pdf)

## Publication review (2026-12-20)

The `gatc_library_preparation` hold is discharged under the 2026-12-20
rule for standard vendor chemistry. The Methods name NEBNext library
preparation at GATC Biotech. The graph now models the standard NEBNext
route explicitly, replacing the earlier boundary step: end repair and
dA-tailing, ligation of the hairpin adapter with a 3′ dT, USER cleavage of
the uracil loop, and PCR with the NEBNext Universal and index primers.
These are drawn as 🟡 inferred from NEB E7335 v3.1 (already on disk), with
the kit family named. The GATC service record is not needed. The kit
generation and the sample-index member stay unassigned, and the Methods
report no index read.

The page declares one discrepancy (`SourceDiscrepancy`). The paper lyses
for 10 min on ice (Methods, Single-cell WGA). The SYGNIS handbook version
2.0, section B.3, uses 5 min at room temperature and then 1 min at 95 °C.
The graph follows the paper.

The WGA states carry no known bases, so the open route starts at the
dA-tailed fragment. Primer synthesis and strand-displacement amplification
sit in a closed disclosure above it.
