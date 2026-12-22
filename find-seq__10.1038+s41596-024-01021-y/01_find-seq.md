# FIND-seq — research notes

## Active native migration, 2026-10-18

Selected demonstrated Smart-seq3 scFIND route. Native 5′acrydite-T6-ACGAGCATCAGCAGCATACGA-T30V is matrix linked; the 5′biotin-AGAGACAGATTGCGCAATG-N8-rGrGrG TSO is a separate physical oligo. Source forward primer ends A*T*G (two phosphorothioate bonds); reverse source typography “…AC*G*−3′” is retained rather than used to infer an unprinted bond. Copied TSO DNA retains UMI identity while shedding the original RNA/biotin chemical annotations.

Actual RNA and genomic DNA are independent populations. Matrix-bound ss cDNA is distinct from free WTA daughters. Source cold wash1, two wash2, two RT-buffer washes, EDTA stop and three Tween washes precede detection-PCR sorting. Diagnostic hydrolysis probes and marker PCR products are not sequencing barcodes or library arms. One sorted droplet is a single-cell allocation; bulk bins, validation aliquots and cycle-calibration reactions are separate experiments. Freeze/thaw/60°C aqueous recovery does not cleave the acrydite linkage. Actual recovered matrix-associated ss cDNA enters WTA, followed by source0.8X AMPure and20µl elution. Original/matrix/RNA/marker populations have unresolved species-specific bead recovery.

Step102 delegates to Nextera XT manufacturer instructions. The exact native guide revision, ATM inventory, run and cleanup/PCR internals are not established by this capped pass; a bounded commercial stage represents that genuine source boundary. A canonical final duplex or acquired index recipe is not substituted. Smart2 alternatives and source enrichment-marker optimization remain outside the selected graph.

This bounded pass read 3 originals and reran the mandatory bundle primer scraper. Original/source identity was checked in the external manifest. Historical review status and the two-reader missing-information gate are unchanged.

## Historical observations

The earlier observations below retain their original review scope; current source-owned declarations above replace earlier canonical endpoint and recipe defaults.


Primary protocol: Shin *et al.*, *Nature Protocols* (2024), [10.1038/s41596-024-01021-y](https://doi.org/10.1038/s41596-024-01021-y) ([open author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC11537836/)). Defining study: Clark *et al.*, *Nature* (2023), [10.1038/s41586-022-05613-0](https://doi.org/10.1038/s41586-022-05613-0).

## 1. What it is

Focused interrogation of cells by nucleic-acid detection and sequencing (FIND-seq) physically sorts rare cells using RNA- or DNA-specific TaqMan fluorescence, while preserving their polyadenylated transcriptomes for downstream bulk-bin or single-cell RNA sequencing.

## Sources read

- 🟢 2024 protocol, PMC11537836 JATS text (`s41596-024-01021-y_PMC11537836.xml.txt`): development overview and Experimental design (lines 87–115), Materials → Oligonucleotides (lines 155–183), drop breaking, RT reaction, bead counting and cDNA validation WTA (lines 600–727), bead re-injection, TaqMan thermocycling and droplet sorting (lines 733–861), WTA cycle calibration, WTA of sorted material and DNA library preparation (lines 863–931), Anticipated results (lines 979–987). Bounded pass 2026-10-17.
- The Materials list gives the Smart-seq2 and Smart-seq3 capture, template-switching and amplification oligos with their 5′ and terminal modifications, plus the env and Ψ TaqMan sets.
- 🟢 Clark et al. 2023 publisher Methods, PDF p. 11, scFIND-seq and scFIND-seq analysis, for the selected endogenous mouse astrocyte library. The 2024 protocol’s separately cited device and predecessor materials remain under review. [Publisher PDF](https://link.springer.com/content/pdf/10.1038/s41586-022-05613-0.pdf)
- The source fetch commands are `python3 tools/get_sources.py --doi 10.1038/s41596-024-01021-y` and `python3 tools/get_sources.py --doi 10.1038/s41586-022-05613-0`.

## Construct-changing and selection steps

1. 🟢 Acrydite-modified oligo(dT) is covalently linked to allyl agarose with APS/TEMED.
2. 🟢 A bubble-triggered microfluidic device co-encapsulates single cells, molten agarose and lysis buffer (1,000 mM LiDS, 2 μg/μl Proteinase K; 55 °C). Cooling at 4 °C gels a genome-capture bead: genomic DNA is physically entrapped and poly(A) RNA hybridizes to the oligo(dT) matrix (line 101).
3. 🟢 The emulsion is broken with 20% PFO and the beads are washed cold in high-salt buffer, then in 5× RT buffer; the washes remove LiDS/Proteinase K, which inhibit cDNA synthesis (lines 103, 600–625).
4. 🟢 RT on the beads: Maxima H Minus, 2 μM TSO, 1 M betaine, 7.5% PEG-8000, 6 mM MgCl₂; 30 min at room temperature then 90 min at 42 °C; stopped with EDTA (lines 635–665). The demonstrated run used the Smart-seq3 TSO (line 981). An aliquot is checked by WTA with 14/16/18 cycles (lines 691–727).
5. 🟢 Beads are re-injected (~70 μm drops) with multiplex TaqMan PCR (TaqPath ProAmp; demonstrated Ψ-FAM and env-VIC IPDA assays) and thermocycled 88 °C 10 min, then 55× (88 °C 30 s, 59 °C 1 min) (lines 733–795).
6. 🟢 Double-positive droplets are sorted either in bulk into one tube (FIND-seq) or singly into PCR strips or plates (scFIND-seq). The marker amplicon is a selection signal, not the transcriptome library.
7. 🟢 Sorted material is frozen at −80 °C, melted at 60 °C for 10 min, and the aqueous phase is amplified with the Smart-seq3 forward/reverse primers and KAPA HiFi (bulk 16–20 cycles, single-droplet 20–26 cycles to start). "Amplified double-stranded WTA products are free in solution, distinct from cDNA bound to agarose" and are purified with 0.8× AMPure XP (lines 863–925).
8. 🟢 Tagmentation and library preparation use the Nextera XT kit "following the instructions provided by the manufacturer" (line 931).

## Published oligos

- 🟢 The Materials list prints both TaqMan probes with an `MGBNHQ` quencher label (env: 5′-VIC-CCTTGGGTTCTTGGGA- MGBNHQ −3′; Ψ: 5′-FAM-TTTTGGCGTACTCACCAGTMGBNHQ-3′). The page reproduces that label as printed.
- 🟢 **Smart-seq2 branch:** 5′-acrydite-TTTTTTAAGCAGTGGTATCAACGCAGAGTAC(T)₃₀VN-3′ capture primer; 5′-AAGCAGTGGTATCAACGCAGAGTGAATrGrGrG-3′ template-switch oligo; 5′-AAGCAGTGGTATCAACGCAGAGT-3′ Smart PCR primer.
- 🟢 **Smart-seq3 branch:** 5′-biotin-AGAGACAGATTGCGCAATGNNNNNNNNrGrGrG-3′ template-switch oligo; 5′-acrydite-TTTTTTACGAGCATCAGCAGCATACGA(T)₃₀V-3′ capture primer; 5′-TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGATTGCGCAA*T*G-3′ forward primer and 5′-ACGAGCATCAGCAGCATAC*G*-3′ reverse primer. The source marks `*` as a phosphorothioate bond. The eight random bases in the Smart-seq3 TSO supply a UMI.
- 🟢 The same Materials list gives exact env and Ψ TaqMan primer/probe sets for the demonstrated viral-marker selection. They assay the bead before transcriptome library preparation and do not enter that library; other marker choices require their own primers and probes.

## Published naming discrepancy

- 🟢 Materials (lines 167–169) lists the acrydited Smart-seq3 oligo(dT) primer separately from the Smart-seq3 forward primer, which has a Nextera handle and no acrydite or dT. Anticipated results (line 981) says the agarose was "conjugated with the oligo dT primer (Smart-seq3 forward primer)".
- 🟡 The model treats the parenthesis as a naming slip, because only the acrydited oligo(dT) can be linked to allyl agarose and capture poly(A) RNA. The schematic page shows this discrepancy.

## Final library and read layout

- 🟢 The final transcriptome is a Nextera XT library made from Smart-seq3 WTA product. The procedure uses the Smart-seq3 primers; Smart-seq2 oligos are listed in Materials only.
- 🔴 The protocol text gives no sequencer, read lengths or UMI read layout within the inspected sections. The Smart-seq3 forward primer carries the Nextera Read 1 handle plus TSO sequence, so 5′ UMI fragments could be read without tagmentation of that end. This was not modelled because no read layout is stated.
- 🟡 The public page uses the standard Nextera primer geometry for the tagmented internal cDNA fragment, with no acquired cycle counts. Selection-target TaqMan primers do not become part of that library.

## Boundary

FIND-seq here means nucleic-acid cytometry for rare-cell transcriptomics, not the unrelated “full interrogation of nuclease DSBs” acronym.

## Astrocyte library boundaries

The template-switch and internal fragment diagrams represent the
single-cell mouse astrocyte study. The publisher scFIND-seq Methods
describe consecutive 2× and 0.7× AMPure XP recoveries of amplified
cDNA before Nextera XT FC-131-1096. The Bioanalyzer checked cDNA size
in sampled wells. Indexed well libraries were pooled and recovered
with 0.9× AMPure XP. The original reports dual 10-base indexes, two
NextSeq 150-base paired-end runs, and use of the eight-base Read 1
UMI for transcript counting.
Shin et al.'s 2024 Step 102 also specifies Nextera XT and directs
readers to the manufacturer’s instructions. Its independent run
settings remain open.
[2023 astrocyte study, publisher Methods, PDF p. 11](https://link.springer.com/content/pdf/10.1038/s41586-022-05613-0.pdf)

For the selected astrocyte gate, Clark et al. chose the Bio-Rad Aqp4 assay
`dMmuCPE5095061` and the Thermo Fisher Edem1 assay `Mm00551797_m1` after comparing
individual and multiplex assay curves. Their accepted manuscript identifies
the commercial primer and probe mixes by assay ID. The corresponding primer
orders and exact binding positions remain open. Their fluorescence identifies
the fraction that enters transcriptome library preparation. [Clark et al., accepted Methods p. 12](https://escholarship.org/content/qt1g5914gs/qt1g5914gs.pdf#page=12)
[2024 protocol](https://doi.org/10.1038/s41596-024-01021-y)

The selected WTA forward oligo contains S5 and its mosaic-end
sequence before the template-switch tag and UMI. A 5′ fragment
can therefore retain that PCR-installed arm and acquire a compatible
S7 arm by tagmentation. The illustrated internal fragment instead
receives S5 and S7 on its opposing strands and carries no transcript
UMI. The manufacturer's initial 72 °C amplification hold is
compatible with filling the tagmentation ends. The matching
S5 and S7 primer contacts then introduce the indexed P5 and P7 ends.
Both representative products remain in the same library during
pooling and cleanup.
[Illumina Nextera XT guide, 15031942 v07](https://support-docs.illumina.com/LP/NexteraXTRef/15031942_07_nextera-xt-product-documentation.pdf)

Illumina’s printed Nextera transposase and primer families support
the illustrated constant arms. The guide distinguishes compatible
10-base tagmentation UD index sets from the separately sold
Nextera XT and XT v2 eight-base indexes. The historical study gives
the 10-base width, while its precise index order and stock remain
unassigned. The NextSeq index cycle schedules also remain open.
[Illumina Adapter Sequences, Nextera and 10-base dual index families](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/Nextera_Illumina-Sequences.htm)

The article links GSE198971. The archive sample GSM5988826 lists an
eight-character pair in its name and HiSeq 4000 as its instrument.
Its metadata does not establish that it came from the selected
single-cell NextSeq example. This pass used the authors’ accepted
Methods for that example’s index width and read lengths. The
publisher PDF returned an institutional subscription page
(download request 211).
[GSE198971](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE198971)
