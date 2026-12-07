# Chem-seq — source-qualified bio-JQ1 capture

[Genome-wide localization of small molecules](https://doi.org/10.1038/nbt.2776), Anders et al., Nature Biotechnology32,92–96(2014). The inspected associated manuscript PMC4189815/NIHMS616754 is titled **Genome-wide determination of drug localization**. The published main PDF request returned HTML, so this note and model qualify the operational recipe to that manuscript; a title difference does not establish a publication error or complete final/manuscript equivalence.

Closed source set: published-main identity/access attempt; associated manuscript Methods114–120/Results60–64/actualFig1PDFp14; published Springer SupplementaryInformation MOESM5 actualp3 ligand-synthesis scheme. No preprint is used. The associated manuscript supplement, cited purification/sequencing methods33/34 and other linked originals were not inspected. Mandatory whole-bundle primer scan found no sequence hits; this does not establish sequence absence.

🟢 Select bio-JQ1(S), a prepared active-enantiomer ligand bearing a covalently attached PEG-linked biotin capture handle. PublishedSIp3 documents the synthesis and distinguishes inactive bio-JQ1(R); synthesis is outside the selected capture graph. Ligand–BET binding is not asserted to be a covalent drug–DNA bond. Formaldehyde stabilizes protein–DNA chromatin associations, while biotin–streptavidin affinity supplies retrieval. These distinct relationships are retained in local molecular-state descriptors; exact occupied sites, covalent atom maps, binding equilibria and off-targets remain unassembled.

🟢 In vivo route: exponentially growing MM1.S cells,2×10⁸/sample, receive5µM bio-JQ1 and1%formaldehyde **simultaneously** for20min. Quench with TRISpH7.5 to300mM; scrape/pellet/wash3×PBS. Lyse in sourceHEPES/NaCl/EDTA/glycerol/NP40/Triton/protease-inhibitor buffer, retain nuclei and wash once in Tris/200mMNaCl/EDTA/EGTA. Sonicate in sourceHEPES/140mMNaCl/EDTA/EGTA/1%Triton/.1%deoxycholate/.1%SDS buffer:18W,10×30s on ice,30s intervals. Clarify and retain the sonicated supernatant.

Prepare T1streptavidin Dynabeads by blocking in PBS/.5%BSA. BSA is a real molecular carrier/blocker contribution; no source-unstated preblock wash is invented. Capture16–20h4°C. Wash twice in sonication buffer, once with500mMNaCl sonication buffer, once with sourceLiCl buffer and once with10mMTRIS/.1mMEDTA. Actual unbound/wash fractions are separate from the retained bead preparation.

🟢 Elute protein–DNA complexes in source50mMTris8/10mMEDTA/**10%SDS**,65°C15min. Keep the eluate distinct from residual beads. Incubate the eluate overnight65°C to reverse formaldehyde crosslinks. Digest RNA and protein with sourceRNase and proteinaseK. DNA purification and sequencing are explicitly delegated to cited methods34/33 in the inspected manuscript. The model shows the source-linked Solexa library preparation and an inferred
adapter interval in its PCR product. The exact kit lot, primer sites,
PCR cycle count, and run setup remain open. DNA aliquot versus untransferred stock/loading fates are retained without invented volumes.

🟢 In vitro route is a separate actual preparation, selectable locally: untreated MM1.S cells receive1%formaldehyde20min, and nuclei/chromatin are prepared as above. T1beads are pre-incubated in PBS/.5%BSA with200µM bio-JQ1 for6h, then washed4×PBS/.5%BSA before addition to the clarified nuclear sonicate. Capture16–20h4°C and subsequent recovery follow the source's in-vivo procedure. This does not add a second free5µM drug dose to fixed cells or manufacture an in-vitro sample by splitting one completed in-vivo experiment. Bead-bound probe/unbound probe and wash BSA are physical inventory classes.

AT7519, psoralen/UVA/photoreversal, inactive enantiomer, vehicle and protein-antibody ChIP comparisons remain distinct source branches. Their1%SDS or other settings are not used to silently replace the selected JQ1 source10%SDS. Source similarities between in-vivo and in-vitro occupancy do not imply equal molecular substrates, exact yields or complete site specificity. No construct, oligo, crosslink-free DNA product, NGS-ready geometry or confirmed absence is supplied where this selected source scope does not justify it.


🟡 The graph distinguishes fixation, chromatin extraction and shearing,
affinity bead preparation, SDS elution, and subsequent crosslink
reversal. Both JQ1 routes carry the protein–DNA eluate into reversal,
with a separate residual bead fraction. The delegated library finishing
remains open.

## Cited DNA preparation and sequencing

The main author-hosted version of Marson et al. (2008), Experimental
Procedures, p. 530, identifies the delegated sequencing method as modified
Solexa genomic DNA preparation with end repair and linker-mediated PCR
using Illumina oligos. The authors' contemporaneous patent
WO2010017518A2, paragraph 166, corroborates dA tailing and the Illumina
Adaptor Oligo Mix for the cited method. Illumina's 2015 oligo reference
1000000002694 v00 identifies the 33-base Read 1 adapter interval in its
Legacy Genomic DNA family. The inferred interval is shown in the
selected amplified DNA, with exact study-specific adapters, primer
bodies, ligation geometry and acquisition still open. The 18 cycles
and 26-base acquisition in Marson are predecessor settings.
[Marson et al., published original](https://bartellab.wi.mit.edu/publication_reprints/Marson_Cell08.pdf)
[Marson et al., contemporaneous patent](https://patents.google.com/patent/WO2010017518A2/en)
[Illumina Adapter Sequences v00](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf)

The cited Lee et al. protocol is the DNA purification predecessor.
Its *Purification of DNA* steps 36–40 describe aqueous-phase recovery,
ethanol precipitation, a separate pellet wash and resuspension in Tris.
The schematic follows that order downstream of the Chem-seq RNase and
proteinase treatments. The exact study quantities remain unassigned.
The Marson supplement remains inaccessible through its PMC download route.
No public sequencing reads were examined.
[Lee et al. original](https://pmc.ncbi.nlm.nih.gov/articles/PMC3004291/)
[Marson supplement](https://pmc.ncbi.nlm.nih.gov/articles/instance/2586071/bin/NIHMS65551-supplement-01.pdf)

## Solexa preparation before library PCR

The delegated Solexa workflow and the contemporaneous patent's
paragraph 166 support separate end repair, single-base dA addition and
adapter ligation on the selected captured DNA. The graph shows the
representative blunt and dA-tailed duplexes before the ligated PCR
precursor. The 5′ end groups, native adaptor stock and sealed junctions
remain unassigned. The predecessor's PCR and sequencing settings stay
with that source.
[Cited predecessor's sequencing preparation](https://patents.google.com/patent/WO2010017518A2/en)

## Post-capture JQ1 bead washes

The associated manuscript specifies the same sequence of bead washes
after chromatin capture for both JQ1 routes. It uses two washes with
sonication buffer, then one each with high-salt sonication buffer, LiCl
buffer, and Tris–EDTA. The retained beads continue to the next wash and
then to SDS elution. The graph records the five wash liquids separately.
The ex vivo protocol's four PBS/BSA washes occur earlier, after probe
loading and before chromatin capture. Exact molecular recovery remains
unassigned.

The ChIP-seq section of the cited Marson paper places agarose size
selection after linker-mediated PCR. The inferred Chem-seq route now
shows the recovered band as the sequencing input and separates the
excluded fragments. Marson reports 150–300 bp for its own library.
The Chem-seq gel window remains open.
[Marson et al., published original, p. 530](https://bartellab.wi.mit.edu/publication_reprints/Marson_Cell08.pdf#page=10)

The matching MM1.S in vivo bio-JQ1S 20-minute sample records 18 linker-mediated PCR cycles and gel isolation of the 150–300 bp products followed by purification. Its linked HiSeq 2000 run records single-end 40-base average acquisition. The sample extraction field uses generic ChIP enrichment language, so the model continues to use the article for the Chem-seq affinity capture. Exact oligo order, primer contacts and index acquisition remain open. [GSM1078906](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1078906) · [SRR675382](https://www.ncbi.nlm.nih.gov/sra/SRR675382)
