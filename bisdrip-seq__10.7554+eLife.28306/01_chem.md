# bisDRIP-seq: source-qualified private model

Dumelie and Jaffrey (2017), **Defining the location of promoter-associated R-loops at near-nucleotide resolution using bisDRIP-seq**, eLife6:e28306. [Published original v2](https://doi.org/10.7554/eLife.28306).

🟢 Read the published v2 main Methods514–546 and584–592, with control identities556–582 and conceptual attribution56–74. This is one original; no preprint or unreviewed historical kit recipe is merged. The standard fetch acquired associated code, reporting form and result tables, which remain unreviewed. Mandatory scraper yielded3 candidates in one promoter-results workbook; their printed contexts resemble SCARNA gene-name expansions rather than adopted oligos. They are not used as sequences and do not establish sequence absence.

🟢 This method combines non-denaturing bisulfite during lysis with S9.6 RNA-DNA-hybrid capture. It preserves a chemical mark on exposed DNA before the hybrid is processed. This differs from ordinary DRIP-seq capture and from BisMapR's targeted nuclease release. Methods538 explicitly say the IP is modeled after Ginno2012 (bibliography930–932, DOI10.1016/j.molcel.2012.01.017); this establishes the S9.6 IP strategy scope, not equality of all precursor steps or a constructor import.

🟢 Standard source route: MCF7 dish →PBS wash/scrape/pellet →1.5ml bisulfite lysis preparation →two475µl aliquots each into25µl LDS →37°C30min dark →increased ammonium bisulfite/hydroquinone37°C2h dark →nominal200fold dialysis, then5000fold into ProteinaseK buffer →proteinaseK/SDS overnight37°C →two-tube phenol/chloroform/chloroform/ethanol workup and combination of precipitated DNA →restriction cocktail HindIII/EcoRI/BsrGI/XbaI/SspI37°Covernight.

The private graph selects one475µl tube as a scoped route. The other source475µl tube and arithmetic550µl remainder are explicitly unresolved, without inventing their final fate or rejoining them before a source-established pooling point. The model places the initial bisulfite exposure before the selected tube allocation. Later, the proteinase-treated sample divides into two extraction tubes. Each aqueous fraction proceeds through chloroform extraction and ethanol precipitation. Only the two precipitated DNA fractions are combined before the ethanol wash and restriction digest. These are separate tube allocations in the Methods.

🟢 Separate0.8%agarose and Quant-iT/SpectraMax measurements precede IP. Source samples were used only if digest mostly1–10kb; the graph does not predict a QC outcome. Source20µg digested DNA goes to20µgS9.6 IP overnight4°C, then150µl DynabeadsProteinG2h4°C, magnetic separation and three washes. Remaining digest and analytical aliquots remain separate physical fates.

🟢 On beads,150µl0.3NNaOH37°C20min completes the bisulfite reaction, followed by HCl/Tris neutralization. RNaseI50°C20min →RNaseH/Mg37°C20min →proteinaseK50°C1h precede magnetic supernatant transfer. Digested RNA/protein products physically remain until actual workup; no ideal protection or instant molecular deletion is claimed. Phenol/chloroform workup includes an actual400µl aqueous transfer, whose untransferred portion remains unresolved, then chloroform and glycogen-assisted ethanol precipitation48h.

🟢 Recovered DNA is sonicated to approximately300bp with CovarisS2. Historical Zymo Pico-MethylSeq random-priming/index/amplification is an opaque component. The source explicitly omits its bisulfite-treatment steps; the graph never adds a second kit conversion. Separate Bioanalyzer/Quant-iT QC precedes loading five or six libraries per lane. Acquisition is HiSeq2500, single-index100bp paired-end. Exact historical kit oligos, junctions, amplification and read landing remain unassembled.

Input-only, RNaseH/control and delayed-bisulfite variants are identified in the source but not fully modeled here. They are not additional counted protocols, nor silently merged into the standard IP route. The source RNaseH matched experiment physically splits one sample, whereas study replicates use independent dishes.

🟡 `SelectedDeamination` is an inferred, caller-selected DNA C-to-U witness. Its physical product retains U; a separate reported-reference view uses T. It neither converts RNA nor predicts accessibility, hybrid protection, methylation or conversion efficiency. Bismark conversion/read filtering is computational, not physical disappearance. No finished schematic or accepted missing-information claim.

Open scope: historical Pico-MethylSeq guide/revision; Yu2003 non-denaturing mapping and Hayatsu2004 conversion original scopes. No linked original is presumed unavailable merely because it was deferred.

## DRIP-seq predecessor

[Ginno et al. (2012), “Genome-wide R-loop profiling using DRIP-seq and DRIVE-seq”](https://pmc.ncbi.nlm.nih.gov/articles/PMC3319272/)
describes restriction fragmentation and S9.6 capture without denaturation.
Supplementary Figure S5A shows the DRIP validation workup with agarose A/G
beads, three washes, and proteinase K followed by organic extraction.
bisDRIP-seq specifies Protein G Dynabeads and adds completion of bisulfite
conversion and RNA digestion before proteinase K recovery. The graph follows
those local steps. Ginno's ordinary DRIP procedure delegates its MeDIP basis to
[Weber et al. (2005)](https://doi.org/10.1038/ng1598), whose published MeDIP Methods specify magnetic capture, three washes and proteinase K recovery. The bisDRIP-seq graph uses the details stated in its own Methods.

## Vendor-directed library preparation

The study's sequencing Methods direct the standard MCF-7 library route
to the Zymo Pico Methyl-Seq kit's library preparation steps and explicitly
skip kit bisulfite conversion. Sections 2–5 of the D5455/D5456 manual
specify PrepAmp random priming, column recovery, LibraryAmp amplification,
and index PCR, with column recovery after each amplification. The graph
now shows these stages individually. The study's exact manual revision,
primer orders, product ends and index assignment remain open.
[Published study](https://elifesciences.org/articles/28306)
[Vendor manual, sections 2–5](https://files.zymoresearch.com/protocols/_d5455_d5456_picomethylseq.pdf#page=5)

### PrepAmp cycle handoff

The published eLife v2 “DNA library preparation” section names the
Zymo Pico Methyl-Seq kit, follows its library preparation instructions,
and omits the kit's separate bisulfite treatment. The D5455/D5456
manual v1.2.0, §2, starts with DNA, random primer and priming buffer.
The first extension receives PrepAmp mix. After the same sample is
denatured and cooled again, the second extension receives fresh
polymerase alone. The maintenance graph now tracks those two
additions and the shared reaction into cleanup. The historical study
kit revision, primer sequences and occupied end geometry remain open.
[Zymo Pico Methyl-Seq manual, §2](https://files.zymoresearch.com/protocols/_d5455_d5456_picomethylseq.pdf#page=5)

GEO GSM2626678 identifies an MCF-7 control prepared with the standard
IP route and the Pico-Methyl kit library steps. Its deposit SRR5547798
reports paired HiSeq 2500 sequencing and a mean of 202 bases per spot.
The graph retains the Methods' reported 100 bases per mate and one
sample index. GEO also describes removal of ten 5′ bases before paired
alignment, with separate alignment passes for reads that do not map
as pairs. Index cycles and the underlying oligo geometry remain open.
No reads were sampled.
[GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2626678)
[NCBI run metadata](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX2815780)

🟢 The study measured library sizing by Agilent 2100 Bioanalyzer and concentration by Quant-iT on a SpectraMax M2. Both assays use allocations outside the retained library, which enters a five- or six-sample lane pool.

## Source follow-up

Zymo Pico Methyl-Seq manual v1.2.0, §2, lists the first extension addition as a separately prepared mix of PrepAmp polymerase, buffer and Pre-Mix. The three functions now feed one extension from that mixture. The second cycle still receives only the fresh enzyme specified by the reference. The study revision, primer sequences and occupied contacts remain open. [Zymo kit manual](https://files.zymoresearch.com/protocols/_d5455_d5456_picomethylseq.pdf#page=5).

The cited Ginno 2012 associated manuscript, “Genome-wide R-loop profiling using DRIP-seq and DRIVE-seq,” supplies the upstream S9.6 capture context. It describes a separate Illumina adapter-ligation library. The bisDRIP paper assigns its own Pico Methyl-Seq route. The model now retains the PrepAmp first-cycle preparation through the thermal reset and distinguishes the existing copies and companions carried into the second cycle. [Ginno et al. 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3319272/).

## Follow the RPPH1 read example

The published Figure 1 supplement 1A displays a non-template strand
interval at RPPH1 and an example read alignment. Four cytosines in the
shown 19-base portion are read as thymine. The physical uracils inferred
from those calls are carried through the representative recovered DNA
interval. Its complementary first copy carries adenine at those
positions. The diagram shows the copied duplex in reference orientation.
The figure does not identify this example's accession or mate. [Published figure](https://doi.org/10.7554/eLife.28306.004)

Sequencing reports paired 100-base reads and a single sample index. The
study trims ten leading bases from both mates before alignment. The
exact MCF-7 control record SRX2815780 / SRR5547798 now reports two fixed
101-base stored fields on HiSeq 2500. The archive leaves direction
unassigned. The 101-base stored fields and published 100-base acquisition
remain distinct. Historical Pico Methyl-Seq oligos, native primer contacts,
the physical index length and linked source details remain open. [Published Methods](https://elifesciences.org/articles/28306) · [SRA control](https://www.ncbi.nlm.nih.gov/sra/SRR5547798)
