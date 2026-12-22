# EP-Seq: published enzyme-proximity activity sorting readout

*Understanding activity-stability tradeoffs in biocatalysts by enzyme proximity sequencing*, DOI10.1038/s41467-024-45630-3(2024). Selected originals: publishedPMC10902396Methods176–206 and publishedSI1Table3originalp15, rendered and wholeF3–6/R3–6 orderings verified. Two originals; priorlibraryfactory/Zenodo8388902/fullnickingmutagenesis sources ordinaryunreviewed.

🟢 EP-Seq physically couples yeast-displayed DAOx catalyticactivity to surfacefluorescence through HRP-mediated phenoxylradical labeling, thenFACS andNGS. This is an activity-dependent preparation boundary, not merely a newmutationalpanel. Expressionlevel sorting with antiHis/Alexa594 is a parallelsourceassay; the selected graph covers the activity readout and preserves its pre-stainingsteps, without treating brightness as an exactreaction/yieldproof.

🟢 The sourcecalls the15Nupstreamplasmidtag aUMI. It was installed during initiallibraryPCR/cloning and inherited throughbacterial/yeastgrowth; PacBio establishes thevariant/tag lookup. It is therefore modeled as clone/variantidentity, not a fresh per-sequencingmolecule deduplicationUMI. StaggeredF3–6/R3–6 primerbases are read-diversityspacers, not identifiers. The lookup/mutagenesis/bacterialfactory/PacBiobranch is not silently reconstructed from the downstream Illumina amplicon recipe.

🟢 Sourceinducedyeastlibrary(48h20°C) is stained with antiHis1:50030minRT thenAlexa594secondary1:50030min4°C, withsource0.1%BSAwashbuffer. Activityassay uses25millioncells at500cells/ul, Alexa488tyramide1:200,56.8uMHRP,130mMD-alanine and0.75%sodiumalginate,20min25°C. Aftercentrifugation/washes, fouractualactivity bins are collected into0.5ml2x-Trpmedium/4%glucose/1%BSA. Samegatedpopulations are merged, thenpelleted/regrown48h30°C before50millioncell aliquots arestored. Individualbins remain separate; computational combiningofphenotypesis not physicalsamplepooling.

🟢 Each source50millioncell preparation receives20UZymolyase250ulminiprepresuspension37°C2h, thenGeneJETplasmidminiprep/elute15ul. The entire15ul enters50ulQ5PCR(25ulMasterMix/5ul each1uMforward/reversemix). FourstaggeredFprimers andfourRprimers aremixed equimolarly; sourceprogram includes18cycles98°C10s/72°C30s/72°C2min, followed byfinal72°C2min, keptliteral.1%agarose/gelDNApurification andDNAclean-and-concentrator precedeuniqueNexteraindexaddition, actualinter-samplepool andNovaSeq6000SE100readout. FulltargetDNA/uniqueindexrecipe/runlandings remain unassembled.

🟡 Knownfluorophore-antibody/tyramide, BSAcarrier, alginate and enzymaticDNA-walllysis contributions are kept as physicalstocks. Sourcefourbins/stockremainders/regrowth are not idealizedasquantitativeactivityclasses. Selectedactivityreadout/privatepartialgraph only; parallel expressionbranch/replicates and upstreammutant/barcodefactory arequalifiedunassembled boundaries. No fullsource/reaction/absenceaudit orpublicpromotion.

## Illumina barcode amplicon (2026-12-03)

The authors’ Zenodo v2 deposit 8388902 contains the Illumina barcode reference `ill_ref.fa`, MD5 `eb90cd3f9ab672591d421a95f78d5073`. The two invariant 3′ primer suffixes in Supplementary Table 3 map inwards on either side of the deposited 15-base clone-tag window. The private preview draws both sites on the deposited reference and the representative F3/R3 product with its fixed Nextera-compatible tails. F3 and R3 are the no-stagger members. All four forward and four reverse primers remain in their reported pools and share their respective landing sequences. [Authors’ Illumina reference](https://zenodo.org/records/8388902/files/ill_ref.fa?download=1).

The preview follows one activity bin through its separately indexed contribution to the sequencing pool. The deposited reference supports the local PCR geometry without assigning the complete plasmid, the additional Nextera index oligos or the final sequencing-primer landing. The indexing product draws only the retained internal barcode interval. The 14.3 GB Illumina archive, the upstream clone-library and PacBio lookup preparations, exact sample indexes and study-wide pool membership remain open. [Zenodo data record](https://zenodo.org/records/8388902).

## Activity-bin acquisition and conditional read primer site

The published expression Results specify a 100-base single-end
NovaSeq 6000 run. The activity Results refer back to that sequencing
description. The DNA preparation Methods confirm the NovaSeq 6000
platform after pool indexing. The private graph records the 100-base
read on the activity-bin route.

The representative F3/R3 product permits a full standard Nextera Read 1
primer match on the PCR-derived forward tail. The private reference
shows the computed site before indexing. This position would read the
20-base left interval before the 15-base clone tag in the no-stagger
F3 example. The exact study sequencing primer, final indexed termini
and index acquisition remain open.
[Published Results, Methods and Supplementary Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC10902396/)

### Amplicon gel selection and cleanup

The [published Methods, DNA prep for Illumina sequencing](https://pmc.ncbi.nlm.nih.gov/articles/PMC10902396/), place agarose separation before gel DNA recovery, concentration measurement and a second cleanup using DNA Clean and Concentrator-5. The private library schematic now shows separation and recovery as successive physical steps. The first purification kit, recovered gel interval and sample-index assignments remain open.

## Restoration review — 2026-12-20

🟢 Re-read the published PMC10902396 Methods lines 176–206, Results line 82 (SE100 NovaSeq 6000), the Data availability statement and Supplementary Tables 2–3. Each yeast display, staining, tyramide-labeling, sorting and regrowth input and step in the graph was checked against Methods lines 190–202. These are now declared as reviewed inventory.

🟡 Upstream nicking mutagenesis, F1/R1 barcoding, HiFi assembly and the PacBio SMRTbell tag-to-variant map prepare the starting yeast library and a separate long-read lookup. They do not act on the Illumina activity-bin molecules, so the page starts its open route at bin plasmid DNA and links the tag to the lookup in the readout text.

🟡 The Methods say only "unique Nextera indexing sequences". Under the 2026-12-20 standard-chemistry rule, the page draws standard Nextera-style dual-index PCR primers (P5–i5–S5 and P7–i7–S7) on the S5/S7 tails added by F3–F6/R3–R6. Nextera Read 1 and both index primers are placed on the indexed construct.

🟢 Bounded deposit check (Zenodo 8388902, `2309_Illumina_seq.zip`). This used the zip central directory and the first 1,628,560 records of activity replicate 1 bin 1 (`321771_09-Tyr1_1_S16_R1_001.fastq.gz`) and 531,523 of bin 2 (`321771_10-…`).

- The reads are untrimmed and 101 bases long.
- The headers carry 10-base i7 and 10-base i5 index reads, for example `GTCCGTAAGC+AAGATACACG` for bin 1. This fixes the index cycle lengths but not the kit.
- 98.6–98.7 % of reads begin with the F3 target arm (`GGCCTTTTGC`). Reads beginning with the T, AT or CAT stagger plus the arm total only 0.10 % in each file.

The probe bytes are kept under `$CHEM_DATA/sources/ep-seq__10.1038+s41467-024-45630-3/reads_probe/` with a manifest.

⚠️ Discrepancy between the Methods and the authors' deposit: the Methods describe equimolar staggered F3–F6/R3–R6 pools, but the deposited reads show almost no stagger. The page draws the no-stagger F3/R3 member, keeps all eight orders in the inventory, and declares the conflict as a `SourceDiscrepancy`. Its cause cannot be decided from the published text.

🔴 Not reported: the index kit, the index members per bin and the full pool membership.

The graph item `unassembled` is covered as `excluded` with this review as its reason. The page carries the finished-schematic marker, and the readout follows the workflow.
