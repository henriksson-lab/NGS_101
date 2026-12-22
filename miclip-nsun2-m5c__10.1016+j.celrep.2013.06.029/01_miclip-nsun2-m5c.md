# NSUN2 m5C miCLIP — source-qualified partial preparation

[Defining publication](https://doi.org/10.1016/j.celrep.2013.06.029). Catalytic-mutant methylation-iCLIP differs from antibody m6A miCLIP and metabolic Aza-IP.

Sources read: published PMC3730056 main86–90/134/158; consolidated article/Supplemental Information mmc9 extendedmethods595–611 and actualFigS1p11; directly cited König2010 published Springer supplement2098–2121. Consolidated mmc9 repeats the main body, not independent confirmation; its supplemental appendix counts separately. Mandatory source-bundle and predecessor-supplement scrapers were run. No data workbook was opened or analytical qPCR primer assigned to the library.

🟢 Myc-NSUN2 C271A expression in HEK293/Lipofectamine2000/24h precedes lysis. Cys321 connects to the cytosine pyrimidine ring; C271A impairs release, without UV. Alanine271 is not the attacking residue. Exact linkage atom, methylation occupancy, cofactors and whole molecules remain unassembled.

🟢 Lyse50mMTris7.4/100mMNaCl/1%NP40/.1%SDS/.5%deoxycholate; highDNase/lowRNaseI (FigS1best1:1000). Clear13,000rpm15min4°C; retain supernatant for ProteinG/anti-Myc9E10 capture/stringent wash. T4PNK3′processing precedes preadenylated-linker/RNA-ligase joining; separate T4PNK/32P-ATP5′labeling precedes gel/nitrocellulose selection of higher-MW signal. ProteinaseK/3.5Murea recovery retains a residual peptide/RNA class, with exact remnant unresolved.

🟢 RT oligos contain inverse adapter arms, BamHI-compatible region and {{= chem.UMI_LENGTH }} random nucleotides in the5′barcode region for tracing individual cDNAs. UMI meaning is structured; whole primer and library positions are unassembled. TBE-urea selection, CircLigaseII, BamHI-region oligo annealing, BamHI cutting and25cyclePCR follow;35cycles is another condition. H/M/L selected-bin identity, GA2 read cycles, whole primers, indices, junctions and landing remain unresolved. Radioactive phosphate state is separate from the unresolved RT-stop/reporting offset.

🟡 The2010 supplement specifies three random bases plus two experiment-identifier bases. These are different versions. Follow2013five-random without calling this a publication error or importing a whole2010 primer. The scoped iCLIP lineage supports method development/delegated processing, not exact recipe/sequence inheritance.

This was originally a private incomplete graph; see the 2026-12-20 review below. It is not a full source or absence audit. TruSeq profiling, bisulfite validation, empty-vector and high-RNase controls remain separate. Sugimoto2012, actual study oligo provenance and historical reagents are ordinary unread targets, not invented unavailable disclosure documents. No accepted missing-information claim.

## Local cDNA circle opening

🟡 The defining miCLIP Methods and the deposited HEK293 replicate both describe annealing a cut oligo across a BamHI site in circular cDNA. The private preview shows the local recognition duplex and the two cDNA termini derived from the enzyme's cut positions. The remaining cut oligo and the inverse adapter-arm sequences are still open. The older iCLIP primer body remains outside the 2013 model. [Defining article](https://pmc.ncbi.nlm.nih.gov/articles/PMC3730056/), [BamHI site](https://www.neb.com/en-au/products/r0136-bamhi)

The defining Methods and supplemental Methods report 3.5 M urea for RNA recovery. The depositor's GSM1084150 record gives 7 M and also lists TruSeq mRNA library preparation alongside the custom circularization and BamHI workflow. The model uses the defining miCLIP Methods for urea recovery and library assembly. The reason for the differing urea concentration and applicability of the GEO TruSeq field remain unresolved. The 25- and 35-cycle branches are separate in the study, and exact deposited read masks and indexed primers remain open. [Author-deposited HEK293 sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1084150)

## Cited iCLIP cut-oligo reference

König et al. (2010), Supplementary Methods pp. 2–4, print the fixed
RT-primer body, cut oligo and paired-end PCR primers. Their 3-base
random barcode and two-base experiment code belong to that study.
The 2013 Extended Methods independently specify five random bases
for the NSUN2 reporter and use the same circularization and BamHI
strategy. Under the conditional fixed-handle example, the cited
cut oligo pairs over 23 bases across the restriction site, with four
tail bases outside the matched interval. The opened strand has the
two derived RT-handle ends and retains the 2013 five-base UMI. The
private graph follows it into the reported 25-cycle PCR with the
native primer contacts still unassigned.
[Cited 2010 Supplementary Methods](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnsmb.1838/MediaObjects/41594_2010_BFnsmb1838_MOESM21_ESM.pdf)

The cited Sugimoto et al. (2012) Methods describe the earlier COS7
C271A NSUN2 iCLIP experiment using anti-Myc 9E10 and a GAIIx, and
refer back to standard iCLIP for library preparation. Its Figure 3
describes the relationship of the read start to cDNA truncation in
that experiment. It does not settle the 2013 HEK293 fixed orders or
acquisition settings. The 2013 linker, RT, cut and PCR orders remain
unconfirmed for this preparation. No reads were sampled.
[Sugimoto et al., Figure 3 and Materials and methods](https://edoc.mdc-berlin.de/id/eprint/21800/1/21800oa.pdf)

The supplement’s miCLIP Methods (mmc9 lines 598–605) places RNA 3′
dephosphorylation before ligation of a preadenylated linker and 5′ radiolabelling
after ligation. The preview retains the same RNA–linker junction across
labelling and marks the labelled RNA 5′ end. The model now carries that
junction and label through gel/membrane selection and protease recovery
to the input for reverse transcription. The cited 2010 iCLIP supplement
(p. 2, “RNA linker ligation”) instead lists a 5′-phosphorylated L3 order with
3′ puromycin, so that order does not establish the 2013 linker sequence or
distal modification. [2010 iCLIP supplement](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnsmb.1838/MediaObjects/41594_2010_BFnsmb1838_MOESM21_ESM.pdf)

## Selected circularization and 25-cycle library boundary

The supplement's miCLIP Methods identify CircLigase II treatment before BamHI. The private preview now shows a selected closed topology with the conditional cited iCLIP handle and the study's five-random-base UMI region. Supplementary Table S8 distinguishes three HEK293 25-cycle sequencing entries from the 35-cycle entries. Their filenames leave the original oligo orders and exact run masks open.
[Published article and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC3730056/#supplementary-materials)

## Source review and publication readiness (2026-12-20)

🟢 The Supplemental Experimental Procedures (mmc9, miCLIP, text lines 594–611)
state that miCLIP "was subsequently performed as described previously (König
et al., 2010)", then list the 2013-specific changes: the C271A construct, no UV,
a five-nucleotide random barcode in the RT oligo, CircLigase II, BamHI opening,
25 or 35 PCR cycles and GA2 sequencing. This explicit delegation supports the
labelled use of the cited iCLIP RT handle and cut oligo in the circle-opening
view. The 2013 five random bases replace the 2010 three-random plus two-code
barcode; this is a method version change, not a publication error.

🟡 The PCR primers stay unassigned. The 2013 text says only "primers
complementary to the adaptor regions". The 2010 supplement (p. 4) prints the
Illumina paired-end primer mix that matches its own RT-primer arms, but the 2013
inverse adapter arms are not printed, so the whole predecessor primers are not
imported. This is recorded as a step-specific PCR primer exception.

🟢 Urea discrepancy, now declared as a source discrepancy on the page: mmc9
reports Proteinase K with 3.5 M urea; the author-deposited GEO GSM1084150 says
7 M. The cited 2010 procedure adds 130 µl of a PK/7 M urea stock to a 200 µl
proteinase K digest, so the deposited value may name the stock. The model uses
the published 3.5 M.

The `version_boundary` and `chemical_scope` source items are covered against
the RT primer and the trapping step, and every graph input and step now carries
the reviewed mmc9 scope. The selected HEK293 25-cycle graph is publishable.
Remaining open: the study linker, RT, cut and PCR orders, native PCR contacts,
H/M/L bin identity and GA2 cycle mask. No reads were sampled.
