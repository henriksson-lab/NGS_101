# Duplex-Repair

**Source.** Xiong et al., *Nucleic Acids Research* (2022), [doi:10.1093/nar/gkab855](https://doi.org/10.1093/nar/gkab855), PMCID PMC8755016; Methods and Supplementary Figures S2–S10. The bioRxiv preprint (10.1101/2021.05.21.445162) is superseded and is not used for active claims.

- 🟢 Step 1 excises damaged bases and removes single-stranded overhangs with EndoIV, Fpg, UDG, T4 PDG, EndoVIII and ExoVII (37°C, 30 min).
- 🟢 Step 2 adds T4 PNK and T4 DNA polymerase with ATP and all four dNTPs to blunt ends and fill only remaining short gaps and overhangs (37°C, 30 min).
- 🟢 Step 3 seals nicks with HiFi Taq DNA ligase while the cycler ramps from 35°C to 65°C over 45 min. Steps 1–3 are one pot (each step's enzymes are spiked into the previous mix); the products are then purified with a 3X Ampure cleanup and eluted in 17 µL 10 mM Tris before step 4 (published Methods, Duplex-Repair workflow).
- 🟢 Step 4 uses Klenow fragment (exo−) and Taq DNA polymerase with 0.2 mM dATP as the only nucleotide (room temperature 30 min, then 65°C 30 min). Restricting the nucleotide supply is what prevents templated extension during dA-tailing.
- 🟢 T4 DNA ligase (1000 U), 5′-deadenylase, 10% PEG 8000 and custom dual-index duplex-UMI adapters (IDT) are added to the step 4 mix (55 µL, room temperature 1 h); a 1.2X Ampure cleanup follows and the products are PCR-amplified.
- 🟢 Clinical libraries (10–20 ng cfDNA or sheared FFPE/buffy-coat gDNA) then went through two rounds of hybrid selection with IDT's pan-cancer panel (xGen hybridization and wash kit, xGen Universal blockers), were amplified after the second round, and were sequenced on a HiSeq 2500 rapid run (100 bp paired-end) or HiSeq X (151 bp paired-end) (published Methods, Clinical specimens). The article does not state between-round handling or the post-capture PCR primers; these remain unassigned in the graph.
- 🟢 Supplementary Figures S9–S10 legends: ligation to the NGS adapters adds 39–40 bp or 37–38 bp to the exposed 3′ and 5′ ends, because the unique molecular indices are 3 or 4 bp. This gives UMI lengths, not adapter bases. 🟡 The legends describe the adapters of those capillary-electrophoresis assays; that they are the same custom dual-index duplex-UMI adapters used for the sequenced libraries is inferred, not stated. In the inspected sources the article does not say whether the UMIs are random or a fixed set, nor where the UMIs and dual sample indexes sit in the custom adapters; the schematic attaches an unsized UMI feature with unknown encoding to each whole adapter role and does not place sample-index segments.
- The clinical custom adapter orders, their ligating termini, and the sequencing-primer sites remain open. The schematic shows a repaired duplex with opposed 3′ dA overhangs before ligation and marks each custom adapter by its reported role.
- 🟢 Supplementary PDF, “Quantification of library conversion efficiency by ddPCR,” prints adapter-flank **assay** primers `CACTCTTTCCCTACACGACG` and `AGTTCAGACGTGTGCTCTTC`. These amplify doubly ligated products for QC; they do not disclose the complete custom dual-index duplex-UMI adapter molecules or the library-amplification primers. Supplementary Table S1's modified oligos are synthetic damage/repair substrates for capillary electrophoresis, not the ligated library adapters.

The central distinction from ordinary combined end-repair/dA-tailing is reaction order: damaged ends are cleaned, limited fill-in is completed, and internal nicks are sealed before polymerases see the dATP-only tailing reaction.

### Procedural source review

- The published Methods, “Duplex-Repair” and “Clinical specimens,” describe the common repair workflow and clinical library preparation, respectively. Supplementary Text, “Quantification of library conversion efficiency by ddPCR,” and Figure S11 identify a separate gDNA conversion assay. Its two verified primer sequences establish an assay with adapter-flank binding on its own doubly ligated substrates. They do not establish which exact adapter components or library PCR primers were used for the clinical preparation.
- Clinical Methods references 24 and 28 were checked for their delegated sample preparation. Parsons et al., “DNA isolation and sequencing library preparation,” describes the FFPE shearing; Adalsteinsson et al., “Blood collection and DNA extraction,” describes the plasma and buffy-coat extraction. The local clinical Methods resumes with its own custom IDT duplex-UMI ligation after these delegated sample steps. [Parsons et al.](https://tbbcf.org/wp-content/uploads/2020/04/MRD-Clinical-Cancer-Research-3.2020.pdf) · [Adalsteinsson et al.](https://gavinhalab.org/pdfs/papers/adalsteinsson-ha-2017-natcomms-cfdna.pdf)
- The January 2020 IDT xGen Hybridization and Wash protocol explains the documented blocker-selection options and capture/wash operations. The exact study-specific blocker configuration and the handoff between the two reported capture rounds remain open. [IDT xGen protocol](https://idtsfprod.blob.core.windows.net/sitefinity/docs/default-source/protocol/xgen-hybridization-capture-of-dna-libraries.pdf)

### Clinical capture and conversion assay

The clinical route now represents each reported hybrid-selection round separately. Round two consumes the library retained by round one, and PCR follows round two. An inferred quantification aliquot keeps the retained stock distinct from the measurement, then the stock feeds the reported sequencing pool. The between-round procedure and the amounts transferred for quantification and pooling remain unassigned. [Clinical specimens, published Methods](https://doi.org/10.1093/nar/gkab855)

The published Supplementary Text and Figure S11 identify both primer sequences for the separate ddPCR conversion assay. The paired views below derive the complementary local target footprints for those primers. The assay establishes two adapter-flank contacts on its doubly ligated gDNA library class. Their arrangement in the complete clinical adapter or in either clinical library PCR remains unassigned. [Published supplementary file](https://pmc.ncbi.nlm.nih.gov/articles/PMC8755016/#supplementary-material)

```
{{scene: chem.ddpcr_contact_scene(1)}}
```

```
{{scene: chem.ddpcr_contact_scene(2)}}
```

The bounded recheck covered the published Duplex-Repair and Clinical specimens Methods and Data Availability statement, the supplement's ddPCR text and Figure S11, and accession-level access metadata. The mandatory scraper was rerun on the cached originals. The study names DUOS-00134 and dbGaP phs001977.v1.p1. The dbGaP record directs investigators to Authorized Access, and its SRA link returned a browser verification page. The DUOS record could not be opened by the web reader. No reads were sampled, and the clinical adapter and primer assignments remain open. [dbGaP study](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs001977.v1.p1)

### DNA end recovery within the ligation reaction

The published Duplex-Repair Methods add T4 DNA ligase and NEB M0331S
5′-deadenylase to the same tube. The vendor describes release of AMP
from a 5′-adenylated DNA end, leaving a 5′ monophosphate. Supplementary
Figure S7 examines ligation with the two enzymes. The detail views show
the possible end conversion in that mixture. Its occurrence on a
particular clinical adapter or insert strand, and the exact clinical
ligation junctions, remain unassigned. [NEB M0331](https://www.neb.com/en-us/products/m0331-5-deadenylase)

### PCR precursor and vendor reference

The first clinical library PCR consumes the AMPure-retained
adapter-ligation product. The drawing now carries the paired insert
window and the reported adapter roles into that reaction separately
from its amplified library product. The outer strand register remains
open. Supplementary Text and Figure S11 establish the ddPCR control
contacts on that assay substrate. They leave the clinical PCR contacts
open.

The January 2020 xGen guide, *Perform post-capture PCR* (pp. 18 and 28),
uses xGen Library Amplification Primer and KAPA HiFi HotStart ReadyMix
with bead-retained material in its reference workflow. The clinical
paper names the xGen capture and wash kit and describes PCR after
the second hybrid selection. It leaves the post-capture PCR reagents,
transfer from the capture beads and primer contacts on the clinical
adapters open. [IDT xGen guide](https://idtsfprod.blob.core.windows.net/sitefinity/docs/default-source/protocol/xgen-hybridization-capture-of-dna-libraries.pdf#page=18)

The Clinical specimens Methods place quantification after post-capture
PCR and before pooling. The schematic now shows the measurement result
at pooling and keeps the inferred analytical aliquot separate from
the retained stock. Both stated platform options use paired-end
reads. The source leaves the run choice for each modeled library
and the native adapter and primer assignments open.

The step 2 view shows the blunt paired duplex after restricted fill-in.
Residual internal nick locations remain unassigned until the ligase step.
