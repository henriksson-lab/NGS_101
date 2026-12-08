# D-NAscent

Defining DOI: https://doi.org/10.1038/s41592-019-0394-y.

## Source scope

- `s41592-019-0394-y_PMC7617212.xml.txt`: Associated manuscript EMS82269 Methods96/102/106/114/118/124. Selected genomic HU/depletion versus synthetic/training/validation boundaries and native library/calling.
- `s41592-019-0394-y_supp_EMS82269-supplement-Supplementary_material_1.pdf.txt`: Associated SI Fig1–12/Table2–3 scope. Associated SI identity read; no whole-source equivalence assumed.
- `s41592-019-0394-y_41592_2019_394_MOESM1_ESM.pdf.txt`: Published SI selected figures/captions/library scope. Published supplementary identity preferred; TableS1 workbook not substantively inspected.

## Preparation and physical readout

🟢 Selected yeastE3087 HU/depletion route (Methods106): alpha-factorG1arrest;40µg/mlBrdU and200mMHU25min before pronaseSrelease;45minSphase then400µg/mlthymidine;15minlater freshYPD+400µg/mlthymidine. Replication continues during chase. Specific harvest times are assigned to linkedTableS1 and remain unreviewed here.400µg/mlBrdU hemi-labeling is another source experiment, not the selectedHU condition. Flow-cytometrySYTOX/RNase/PK is a separateQC assay.

🟢 GenomicDNA extraction namesphenol/chloroform,RNaseA,PK,ethanol. Exact inner order/partition is not reconstructed: one explicitly unresolved extraction envelope preserves this source information. No disposal is assigned toRNase/PK alone. Source Methods118 genomicHU/depletion library is unfragmentedHMWinput up to5µg, NEBE6050endrepair plusM6630FFPErepair,0.4xAMPure, original1DLSK109 adapter ligation byQuickT4DNA ligaseE6065,0.4xAMPure/proprietary long-moleculewash→MinIONMk1/R9.4. No unsourced dA-tail, barcode or arbitrary read length is inserted. Repair-site analogue retention remains unreviewed.

🟢 Synthetic2DLSK208/1D2LSK308,8kbG-tube/barcodedEXP-NBD103+LSK108training and BrdU-IPNextSeqSE80 validation are distinct source branches and not merged into the selected genomic route. Their control primers do not become genomic adapter donors.

🟡 Local BrdUDNA stores installed analogue at explicit referenceT sites and preserves chemicalBrdU independently of canonical referenceT calls. HMM/6mer segmentation and replication-fork direction are computational, with no perfect analogue detection/incorporation assumption.

Open targets: exact historical LSK109/E6050/M6630 assembly, published main applicability, TableS1 sampling workbook (already fetched but unreviewed). Superseded bioRxiv sources are excluded and their failed HTTP429 retrieval is not a relevant published chemistry blocker.

## Review limits

Capped first source/model pass, not a missing-information audit. Mandatory full-bundle scraper was run; hits are source pointers, not facts or evidence of absence. Historical kit/whole-polymer/read geometry remains open. Graph/private preview has explicit unreviewedSourceItem and no finished marker. No accepted missing-information claim.

## Bounded unlinked-page adjudication (2026-10-30)

🟢 Associated Methods106 identifies BrdU, HU, pronase-mediated release and the thymidine chase as actual physical contributions. The graph now exposes BrdU/HU/pronase classes from an aggregate supply inventory, without asserting a prepared premix. Thymidine-containing chase culture is a molecular contribution; replication still continues during chase. E6050/M6630 remain an honest molecular repair-supply inventory with internal composition/order unassembled. Native library cleanup retains the known library material kind.

The original unreviewed_assembly SourceItem remains uncovered. Exact historical kit/end/motor geometry and final-VOR applicability are unresolved. The current pass checked published TableS1 workbook sample_info header and the HU row18: t4HU(130min), LSK109,10percent nascent-DNA entry. That one reference sample does not establish every harvest schedule, Nanopore tab or actual study-library allocation, and is not automatically assigned as the graph's harvest time. Associated SI was not reopened or merged with published SI. No graph-generated source coverage, full-source equivalence or endpoint-only promotion is claimed.

## Genomic input to native library construction

The associated Methods (PMC7617212, line 118) name E6050 end repair and
additional M6630 nick repair for genomic DNA. Both reagents now feed the
typed repair step, and the repaired unsheared preparation carries into
the selected cleanup and LSK109 ligation. Their internal order, analogue
retention at repaired sites and historical adapter-facing geometry remain
unassigned.

The named NEB E6050 module defines the intended blunt duplex with
5′ phosphate and 3′ hydroxyl termini. The private page shows those
representative ends through cleanup and into the LSK109 ligation view.
The order of the two repair treatments, actual substrate distribution
and adapter-facing junction remain open.
[NEB E6050 product information](https://www.neb.com/en-us/products/e6050-nebnext-end-repair-module)

## Post-ligation library recovery

The associated manuscript’s Nanopore sequencing Methods distinguish
Quick T4 DNA ligase adapter attachment from the following AMPure XP
purification with ONT long-molecule enrichment wash buffer. The private
graph now tracks the bead-bound library preparation into the wash and
recovery. The selected genomic route still lacks source-backed bases in
a visible reaction. The synthetic and training control sequences are
outside this route. [Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC7617212/)

The selected yeast HU experiment adds thymidine to the existing culture,
then transfers the cells 15 minutes later to fresh YPD with thymidine.
The preview separates that transfer from the initial chase. Cell
separation mechanics, harvest time and nucleotide occupancy remain open.


## Selected archive metadata

GEO labels GSM3450329 as the t4 HU nanopore sample. The matching nonempty MinION run SRR8992077 is listed as single-read with a mean of 16,866 deposited bases per spot. The archive mean does not set a fixed length for the native yeast strand. This is separate from the training and corresponding short-read BrdU-IP data. No current signals or raw reads were sampled because relevant historical kit records remain open. [GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3450329) [NCBI run](https://www.ncbi.nlm.nih.gov/sra/SRR8992077)


## Matched genome preparation and workbook labels

The GEO extraction protocol for GSM3450329 places cell harvesting and resuspension before spheroplast formation and SDS, proteinase K and RNase A treatment. It places phenol–chloroform extraction after those treatments. The graph follows this order for the selected deposit and uses the associated manuscript for the ethanol precipitation. The GEO title and the published workbook sample_info and file download sheets label the 130-minute HU nanopore sample t4. The Nanopore and Mass_spec sheets label the 130-minute sample t5, and Mass_spec labels a separate 60-minute sample t4. The readout retains the 130-minute GEO accession and its single-read deposit. The historical SQK-LSK109, E6050 and M6630 protocols and native contacts remain open. No reads were sampled.

[GEO GSM3450329](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3450329) · [Published supplementary workbook](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41592-019-0394-y/MediaObjects/41592_2019_394_MOESM3_ESM.xlsx)
