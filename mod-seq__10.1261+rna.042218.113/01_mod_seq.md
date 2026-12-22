# Mod-seq

Talkish et al. (2014), *Mod-seq: high-throughput sequencing for chemical probing of RNA structure*, DOI https://doi.org/10.1261/rna.042218.113 .

## Sources and official correction

🟢 Published archived PMC3988572 main, overview/Fig1 and Methods98–120 inspected. The actual downloaded EuropePMC supplementary ZIP contains only figure aliases (three figures and an equation), not the named chemistry/software Supplemental Files. Its inventory is not an inspected chemistry supplement. Mandatory scraper source pointers and modification strings were checked in main108–116. No sequence/reagent absence claim.

🟢 Official corrigendum (2019), DOI https://doi.org/10.1261/rna.072405.119 , primary publisher indexed full correction paragraph inspected at https://rnajournal.cshlp.org/content/25/9/1226_1.full . The archived original Methods116 prints reverse PCR arm `TGTACTGGAGTTCAGACGTGTGCTCTTCCG`; the correction explicitly replaces it with `GTGACTGGAGTTCAGACGTGTGCTCTTCCG`. The local model uses the corrected arm and preserves both written values. The correction says the online article was corrected; the cached PMC original still contains the earlier value, not a claim that today's publisher original still does. Local full correction retrieval failed (EuropePMC XML HTTP500, PMC HTML no articlecontent, DOI noopenfulltext); primary indexed correction reading is qualified rather than described as inspected original PDF/JATS. The source guard explicitly exempts only that corrected primer from matching the old local text. No finished schematic is generated; any affected preview or future public page must display this correction.

## Preparation and physical fates

Source branches are DMS-treated yeast, no-DMS control and STOP control (DMS added **after** quenching). DMS100mM30°C2min is followed by ice/β-mercaptoethanol/isoamyl-alcohol quench, cell wash, phenol extraction and ethanol RNA recovery. The source discusses RT-blocking m1A/m3C and weaker G-associated signals; the model does not make every DMS adduct a guaranteed stop or turn a reported DNA/reference base into a physical RNA substitution.

Source3µgRNA fragmentation uses Ambion reagents70°C3min, Zymo>17nt cleanup, PNK phosphatase37°C1h followed by separate ATP1mM/PNK5′ phosphorylation37°C1h and column cleanup. Full fragmented-end population is unassembled.3′ linker `rAppCTGTAGGCACCATCAAT–NH2` is adenylated and3′ blocked; NH2 is not a nucleotide. Rnl2truncated16°C overnight ligation precedes Zymo>200nt cleanup. The5′ End Acceptor17.93R is `ATCGTaggcaccugaaa`: uppercase DNA and lowercase RNA are distinct sugar blocks, not a homogeneous DNA adapter. Rnl1/QuickLigase buffer22°C overnight and a second Zymo>200nt cleanup follow.

The RNA capture probe `TTTCAGGTGCCTACGAT` carries **3′ Biotin-TEG** and hybridizes to the mixed-sugar5′ linker. Source90°C90s denaturation,37°C→RT annealing3°C/min and MyOneC1 capture precede80°C2min TE elution/immediate magnet recovery of the whole supernatant. Separated flowthrough/beads remain explicit unresolved companions; ideal specificity/release is not claimed.

SSII50°C RT primer is5′ phosphorylated and contains two `(SpC18)` non-nucleotide nodes: `AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGC-(SpC18)-CACTCA-(SpC18)-TTCAGACGTGTGCTCTTCCGATCTATTGATGGTGCCTACAG`. The actual RT mixture retains independent original RNA/unextended primer/reagent material before NaOH100mM98°C20min. Hydrolysis does not itself physically remove products; ethanol and8%ureaPAGE150–330bp recovery follow. CircLigase60°C1.5h closes selected cDNA while retaining both C18 nodes. The constructor refuses to flatten spacers into ordinary DNA bases. Circle-to-PCR polymerase traversal remains unassembled, not borrowed from similar irCLIP/LASER primers.

Subtractive cDNA probe `ATCGTAGGCACCTGAAA` has **5′ Biotin-TEG**, the opposite orientation to the RNA capture probe. MyOneC1 removes the bound full-runoff-linker cDNA fraction; remaining cDNA is ethanol recovered. This physical subtraction differs from later computational5′-adapter read filtering and does not guarantee every remaining molecule is a true DMS stop. Phusion/HF12cycles64°C, MinElute, TapeStation, pooling and HiSeq2000 follow. Corrected reverse PCR family is `CAAGCAGAAGACGGCATACGAGAT[index6]GTGACTGGAGTTCAGACGTGTGCTCTTCCG`; index meaning is structured, study member unassigned. Actual run cycles, sequencing primer landings and complete junction geometry remain unassembled.

## Component ancestry and limits

Main112 explicitly attributes the RT-primer component to Brar et al.2012; main108 attributes the5′ linker to Lau et al.2001. These are specific source-owned component leads, not evidence for importing a complete predecessor recipe. Direct originals and historical vendor guides remain pending. The linked genuine chemistry supplement is unreviewed; no two-reader absence audit, finished schematic or full-publication claim.

## Bounded public-page review, 2026-10-30

Rechecked one published archived main original, PMC3988572 identity1–3 and Methods106–116. Mandatory scraper completed19hits/2files; actual modified-oligo contexts were read. The old2019correction reading and retrieval history remain qualified history, not a newly obtained correction original. No source-absence claim is accepted.

Known DMS, quench and NaOH inputs are molecular contributions with exposure conditions separate. The two15U PNK doses are distinct; actual SUPERase-In, ATP and second-stage water/buffer additions are explicit, with the first enzyme already present in the preparation. RNA and3′linker are heated together before ligase addition. The5′linker is heated separately before meeting RNA. Source RNA/probe heating and cooling yield the actual mixture consumed by capture; no fresh probe or unheated adapter is substituted later.

The literal selected inventory covers only inspected end preparation/heating/capture/hydrolysis. Original `pending` remains: genuine chemistry supplements, named vendor/Brar/Lau sources and full C18-circle/PCR/read geometry. Source C18 nodes and mixed sugar/linker/biotin orientations remain intact. A temporary private workflow preview displays the correction and its historical source qualification; it has no publication marker or new builder.

## Adapter ligation and probe capture

The first ligation joins the prepared RNA 3′ hydroxyl to the adenylated DNA
linker, which retains its 3′ amino block. The second joins the mixed-sugar
linker’s RNA 3′ hydroxyl to the target’s 5′ phosphate. The capture probe
pairs across the mixed-sugar linker. Elution restores the representative
probe-free two-adapter material that enters reverse transcription. The
source does not quantify the occupancy or recovery of these classes.

The source RT primer's 3′ DNA block pairs over the full 16-base cloning
linker. This local view omits the upstream C18 nodes, which remain in the
full primer model. The circular cDNA PCR still requires a verified path
through its spacer-containing regions.

```
{{scene: chem.rt_linker_contact()}}
```

The private workflow now carries a 1 µL circular cDNA aliquot into PCR with
the separate nucleotide and buffer contributions stated in Methods. After
MinElute, TapeStation material leaves the sequencing contribution. The
publisher's correction confirms that the reverse-primer arm begins
`GTGACTGG`. Both C18 spacers remain on the incoming circle, and the full
copy endpoints remain unassigned. The conditional reverse-primer contact is shown below.

The published Methods (p. 718, reverse transcription through library
amplification) state that the RT oligo carries Illumina PCR primer sites
and specify the universal forward primer. Its last 20 bases pair to
the end of the first DNA block immediately before the first C18 spacer.
The private schematic shows this local contact on the circular cDNA,
with the upstream primer tail unpaired. The model still retains both
non-nucleotide spacers and leaves the complete copy path open.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC3988572/)
[Published corrigendum](https://rnajournal.cshlp.org/content/25/9/1226_1.full)


## Reverse-primer contact on a circular cDNA copy

The directly cited 2012 protocol is [Ingolia, Brar et al.,
10.1038/nprot.2012.086](https://www.beyondsciences.org/wp-content/uploads/Ingolia-et-al.-2012-The-ribosome-profiling-strategy-for-monitoring-tra.pdf).
It gives the same spacer-bearing RT order and the corrected fixed PCR
arms in Materials (p. 1539). Figure 1 and steps 45–46 and 55–64 put
cDNA closure before Phusion PCR. Mod-seq retains its own RNA selection,
reaction settings and study index assignments.

The universal primer extends toward the original 5′ end of the RT
backbone and crosses the covalent circularization junction. It can reach
the last DNA block from the other side of the circle before encountering
a C18 spacer. The conditional diagram pairs the corrected indexed
primer’s 3′ suffix with a copy of that block and carries the six-base
sample-code region into a representative daughter. Both C18 spacers
remain in the parental circle. The native insert, the exact copy endpoints
and sequencing-primer occupancy remain open.

## The cDNA subtraction contact

The published Methods (p. 718) specify two operations after circularization.
First, a 5′ Biotin-TEG DNA probe pairs to the copied 5′ linker on
cDNA that reached the RNA fragment end. Streptavidin beads then remove the
bound complexes from that same annealed mixture. The private model
shows the local 16-base duplex and carries the recovered circular cDNA
forward. The PCR and sequencing contacts remain open.

The publisher PDF identifies the separate Mod-seq supplemental package
at an exact URL. That page was inaccessible in this pass. The Europe PMC
ZIP inventory consists of the main article image assets. Lau et al.
(2001), notes 23–24, confirms the predecessor’s sequential ligation design
and directs readers to its supplementary methods. Mod-seq prints its own
mixed-sugar linker and specifies its own end preparation.
[Mod-seq supplements](https://rnajournal.cshlp.org/content/suppl/2014/03/03/rna.042218.113.DC1)
· [Lau et al. reprint](https://bartellab.wi.mit.edu/publication_reprints/Lau_Science01.pdf)

### Delegated yeast RNA extraction

Horsey et al., “Analysis of RNA,” p. 823, confirms phenol extraction,
ethanol precipitation and resuspension in RNase-free water. Mod-seq
uses that recovery sequence before its own fragmentation. The subsequent
sample-buffer addition and gel analysis in Horsey et al. are outside this
handoff. [Horsey et al. article](https://doi.org/10.1261/rna.5255804)

## Matched yeast read layout

The first wild-type DMS-treated and untreated runs in SRP029192, SRR955864
and SRR955862, each store one fixed 50-base read on HiSeq 2000. Figure 1B
shifts mapped read starts one nucleotide toward the RNA 5′ end to nominate
the preceding modification site. The instrument index mask and physical
sequencing-primer contacts remain open.
[DMS-treated run](https://www.ncbi.nlm.nih.gov/sra/SRR955864) ·
[Untreated run](https://www.ncbi.nlm.nih.gov/sra/SRR955862)

## Directly supported library steps and the final copy

The original Library preparation Methods document separate
additions of SUPERase-In in the 3′ and 5′ linker reactions.
The model records each preparation's buffer and inhibitor.
The readout shows the retained copied interval and the
six-base sample-index window. The RNA adduct affects the
endpoint of reverse transcription. The sequenced molecule
contains the copied DNA interval, and the original RNA
retains the adduct. The corrected reverse-primer
order supports a conditional PCR copy without crossing
either spacer. Native amplicon and instrument geometry
remain open.

## Publisher supplement package, 2026-12-20

The publisher package page (rnajournal.cshlp.org …/rna.042218.113.DC1)
still serves a Cloudflare challenge, and Europe PMC exposes only figure
aliases. The Internet Archive holds one package file, SuppFigLegends.docx
(capture of 8 March 2015 of the original URL). It is now in the source
store and was read. Figs. S1–S5 cover the DMS titration, CircLigase
efficiency (Fig. S2: linear cDNA disappears after circularization),
rRNA structure maps, primer-extension comparison and the rpl26Δ map.
None adds a library oligo or reaction. Tables S1–S3, the Mod-seeker code
and the package file list remain unread, so the `pending` hold stays.
The page remains unpublished.

## User-supplied supplements and corrected article, 2026-12-20

The user supplied the corrected publisher PDF of the article
(`user_modseq_RNA-2014-Talkish-713-20.pdf`, downloaded 20 December 2026),
Supplemental Table S1 and the replacement Tables S2 and S3. 🟢 The corrected
PDF's Methods print the reverse PCR primer with `GTGACTGG…`, and its last page
reproduces the 2019 corrigendum, which names the original `TGTACTGG…` as a
typographical error. The PMC3988572 archive copy keeps the original value.
The page now declares this as a published discrepancy and uses the corrected
arm. [Corrigendum](https://doi.org/10.1261/rna.072405.119)

Table S1 gives total, 5′-adapter and Mod-stop read counts for the four
wild-type/rpl26Δ samples with and without DMS. The 5′-adapter class is RT
run-off to the fragment end, as modelled. Tables S2 and S3 list
DMS-dependent sites. None adds an oligo or reaction. The Mod-seeker code is
the analysis implementation. The published Data analysis section states its
read handling (cutadapt removal of 5′ and 3′ adapters, removal of 5′-adapter
reads, trimming of untemplated 5′ mismatches), so the code is outside the
library chemistry and does not hold the page.

🟡 After circularization, the RT primer's `AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT…`
block sits next to the RT stop. Its copy carries the complete TruSeq Read 1
primer site, so the page draws the standard HiSeq Read 1 primer as inferred.
Read 1 starts at the cDNA end, consistent with the one-nucleotide shift in the
analysis. The corrected reverse arm is the TruSeq index-read site, but the
study does not report an index read; the archive runs store one fixed 50-base
read. The `pending` hold is discharged.
