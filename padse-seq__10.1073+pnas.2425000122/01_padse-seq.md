# PADSE-seq

[Published defining article](https://doi.org/10.1073/pnas.2425000122), *Proximity-activated DNA scanning encoded sequencing for massive access to membrane proteins nanoscale organization* (2025).

🟢 Two originals: publishedPMC12012555 mechanism121–135/165/177–179 and actualpublishedSI Methods133–187/NGSPCR124–131/TableS1originalp28/p29 rendered. Mandatory scraper run; extractedtable columns interleave names/bodies, so originalimages verified. Sourcefixed-cellroute is selected; syntheticDNAorigami, in-vitro fluorescent orSanger validations are not merged into it. Proteinpanel/probedistance/cellline alternatives are branches, not extra methods.

## Physical preparation

🟢 Sourceantibody10µl1mg/ml reacts with.5mMDBCO-sulfo-NHS1hRT andAmicon30kcleanup; add15µl15µMazideDNA4°Coneweek/rotation andAmicon30kcleanup/store4°C. DNA contributes physical barcode/scanning structure; DBCO andazide linkage are retained as modifications, not DNA bases. N₃ in TableS1 is an azide group, not three randomN nucleotides. HER2SPcel1 andHER1/EpCAM/PDL1BPcel1–3 define the selected~30nm sourcebranch; exactposition/ligandoccupancy and absolute reach are not established by a barcode map.

🟢10,000cells percollagenAcoatedcoverslip overnight;4%formaldehyde15minRT. Perwell20µl reaction, blockQuickBlock1hRT; HER2Ada highsalt dilutionstock(literal5MNaCl descriptor, finalconcentrationunassigned) overnight4°C. SourceAssori500nM,1µlspermDNA.5mg/ml,4µlformamide and2µl20xSSC mixture5h37°C blocksSPcel; otherAdas recognizeproximityproteins under sourceconditions. Threewashes withnextstepbuffer for each reaction are retained as physicalwashfractions.

🟢 Activate5UNt.BbvCI1xCutSmart3h37°C; TPcel1µM/spermDNA/formamide/2xSSC5h37°C; thenSDA10UNt.BbvCI/5UKlenow3′→5′exo−/500nMdNTP1xCutSmart3h37°C. Source scanningprobe is reused cyclically; activation/releasedBPprimer populations andfailed/free/backgroundclasses remain mixed, not perfect proximity-specific conversion. Collectactualsupernatant, leaving cell/surfacefraction, then80°C20min inactivation.

🟢 NGS uses same applicablePCR asorigamiNGS:1UHotStartTaq,100nMeachRPcel/FP142s,500nMdNTP;95°C10min,30×95°C15s/60°C30s/72°C20s,72°C5min. Select5ngPCRDNA forSangon sequencinglibraryprep/NGS, retaining untransferredPCRstock. This is a known outsourcedlibraryboundary, not permission to invent Illumina ends/indexes/runmask. Sanger-specifictwo-roundextensionPCR and fluorophore-qPCR recipes are excluded from this NGSroute.

## Inventory and limits

🟢 TableS1 giveswholemodifiedSPcel/BPcel probes,Assori,TPcel,RPcel/FP142s. TPcel contains a randommolecularID region; its intendedidentifierboundary is sourcequalified and not automatically an ordinaryUMI orsequencerindex. Knownlocalcomplementarysubstrands may be computed; whole nicked/SDA/bidirectionallyextendedproducts remain unassembled unless locallyproven. This protein-proximitymethod has DNA reporter libraries; it does not assay native genomicDNA simply because its barcode substrates areDNA. No confirmedmissing or fullchemistryclaim.

Computedwholemodifiedfixed-cellinputorderings: SPcel1 {{= chem.SOURCE_ORDERINGS["sp"] }}; BPcel1 {{= chem.SOURCE_ORDERINGS["her1"] }}; BPcel2 {{= chem.SOURCE_ORDERINGS["epcam"] }}; BPcel3 {{= chem.SOURCE_ORDERINGS["pdl1"] }}; TPcel {{= chem.TP }}; Assori {{= chem.ASSORI }}; FP142s {{= chem.FP }}; RPcel {{= chem.RP }}. The N3prefix is a chemicalazide; TP N30is a source molecularID window, not an inferredsequencerindex orordinaryUMI.


## Fixed-cell library follow-up

The defining article delegates experimental details to its SI. SI NGS Methods lines 124–131 name RPcel and FP142s and specify a 5 ng per-sample transfer to Sangon. The fixed-cell NGS Methods refer back to that PCR and library submission. Table S1 supplies the exact PCR primer orders. A private workflow preview now identifies these as reporter PCR reagents and retains the 5 ng handoff to library construction as a separate step. The two cited BioProjects, PRJNA1185922 and PRJNA1221128, are candidate sources for follow-up. The published submission description names the service and leaves its applicable workflow identifier open. The generic commercial service material has no demonstrated link to the study-specific preparation. Public sequence reads were not sampled in this pass.

### Deposited run metadata

The author-cited project PRJNA1221128 lists three human libraries
(MSK1-1 to MSK1-3, SRR32276557–SRR32276559) as paired-end NovaSeq 6000.
The sample records do not identify the selected proximity radius or
cell line, so the model leaves acquisition for the specific fixed-cell
reporter route unassigned. The metadata request for PRJNA1185922 timed
out in this pass. No reads were sampled.
[ENA project PRJNA1221128](https://www.ebi.ac.uk/ena/browser/view/PRJNA1221128)

On the representative complete-copy path, RPcel extends past the
TP molecular ID and copies the BP-derived FP142s interval. FP142s can
then pair on that daughter strand. The inferred two-primer duplex
retains the molecular ID in the 5 ng provider input view. The exact
native reporter junctions and Sangon library additions remain open.


### Second author-linked archive project

The [PRJNA1185922 NCBI run summary](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA1185922) returned 18 paired NovaSeq 6000 records with 300 mean deposited bases per spot. The archive summary supplies no verified mapping to the selected fixed-cell reporter route. The provider handoff remains separate from the unresolved molecular library preparation. No archived reads were sampled.

The original fixed-cell Supplementary Fig. S17 on PDF page 22 shows a 51-base analyzed interval for the approximately 30 nm case. Its first 21 bases are the protein field, followed by 30 molecular-ID bases. The HER1 example starts with `ACGTACGAGTCTTTATGTGCC`, matching the printed BPcel-1 order. The independent Sanger comparison in Fig. S15 marks the six-base HER1 barcode `ACGTAC`. The schematic infers that both fields survive in the selected reporter copy and leaves the exact native junction and instrument read placement open.

The experiment XML for the linked project identifies SK-BR-3, BT-474 and MCF-7 groups labelled CRE and DRE. The SK-BR-3 CRE1 and DRE1 examples each store two 150-base reads on NovaSeq 6000. The defining article and supplement leave those group labels unmapped to the specific HER2 proximity range and preparation shown here.

## Publication-hold review and bounded read check (2026-12-20)

The `unassembled` source item stays uncovered. The published article and SI
were rechecked for delegations. The SI NGS Methods (lines 124–132) end at
"5 ng converted DNA for each sample were sent to Sangon Biotech ... for
sequencing library preparation and sequencing" and cite no protocol, kit or
adapter set. No document discloses the provider's library additions, so the
sequenced construct's outer ends cannot be taken from a source.

🟡 Bounded raw-read check, kept distinct from any physical assignment. ENA
run SRR31346286 (SRX26723271, SK-BR-3 CRE1, paired NovaSeq 6000) was
checked. The first 4,000 Read 1 records were taken from a byte-range download
and deleted after counting. 3,614 begin at base 2 with FP142s
(`AACCAAATAAACAACAGTCTTTAA`). 3,534 contain the RPcel complement
`CTTGAGATGAAACTGAATGTGCTGA` immediately followed by
`TGGAATTCTCGGGTGCCAAGG`, the TruSeq small-RNA 3′ adapter motif, then
`AACTCCAGTCAC` and a recurring `GACTTA…` index-like window (3,594 reads).
768 carry the printed BPcel-1 HER1 field `ACGTACGAGTCTTTATGTGCC`. Read 2 was
not inspected. This suggests a provider library in which Read 1 starts at
the FP142s end and the RPcel end is followed by a small-RNA-type 3′ adapter
with an index. The observation does not yet establish the provider's 5′
adapter, the physical junctions, or that the CRE/DRE group labels match the
selected HER2 fixed-cell route.

Next step: map the CRE/DRE groups to the article's experiments. Then decide
whether the observed read motif supports a scoped, labelled inference of the
provider adapters at both ends, check Read 2 for the opposite junction, and
only after that cover the `unassembled` item.
