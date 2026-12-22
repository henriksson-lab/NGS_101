# lentiCRISPR v2 screening

Sanjana, Shalem and Zhang introduced the higher-titre lentiCRISPR v2 all-in-one vector and the GeCKO v2 libraries. Its guide cassette uses the same BsmBI cloning logic as v1, but its cPPT position changes which genomic-readout primer pairs make a short product.

## Sources read

- 🟢 Sanjana, Shalem & Zhang 2014, *Nature Methods*, [doi:10.1038/nmeth.3047](https://doi.org/10.1038/nmeth.3047) — defining v2 vector and libraries.
- 🟢 Addgene plasmid #52961 and the Zhang-lab cloning protocol — vector map and BsmBI guide cloning.
- 🟢 Joung et al. 2017, [doi:10.1038/nprot.2017.016](https://doi.org/10.1038/nprot.2017.016) — compatible vector-independent one-PCR readout.
- 🟢 Zhang-lab GeCKO readout-primer workbook, July 2014 (`GeCKO-plasmid-readout-primers-July2014.xlsx.txt`, sheet `GeCKO plasmid readout`: header notes lines 2–4, forward primers F01–F12 lines 6–18, reverse primers R01–R12 lines 19–32, v2 adaptor pair lines 33–36). Fetched into this protocol's own bundle on 2026-12-20 from the Internet Archive snapshot (2014-11-06) of the author-hosted `genome-engineering.org/gecko/wp-content/uploads/2013/12/`; the live host does not respond.

## Oligo scope

🟢 The Sanjana 2014 Supplementary Methods print the **ArrayF** and **ArrayR** primers
used to amplify the synthesized 74-nt GeCKO v2 guide-oligo pool (the PDF line-wrap
spaces are removed here):

```
ArrayF  TAACTTGAAAGTATTTCGATTTCTTGGCTTTATATATCTTGTGGAAAGGACGAAACACCG
ArrayR  ACTTTTTCAAGTTGATAACGGACTAGCCTTATTTTAACTTGCTATTTCTAGCTCTAAAAC
```

Those are **pool-construction primers**, not the PCR used to count guides from screened
cells. The supplement says Illumina adapters were added for library-representation
validation, but does not print that validation primer pair. The page's later Joung readout
is sourced to its own protocol rather than assigned to the original v2 experiment.

## The validation readout and the July 2014 workbook (2026-12-20)

🔴 The Supplementary Methods say only that the libraries "were PCR amplified for 16
cycles using Phusion Flash High-Fidelity (Thermo) with primers to add adaptors for Illumina
sequencing", "in duplicate and barcoded", then sequenced on a MiSeq with a v3 150-cycle kit
and 10% PhiX. It prints neither those primers nor the barcodes, and it does not say how many
reactions "16 cycles" refers to.

🟢 The GeCKO readout-primer workbook, now fetched into this protocol's own source
bundle, does cover v2. Its header is explicit, and it is about **plasmid** sequencing, which
is exactly what this paper's validation is:

> Notes for **plasmid sequencing**: For lentiCRISPRv1 and lentiGuide-Puro, perform a single
> PCR using the Forward and Reverse Illumina primers. [...] For lentiCRISPRv2, perform an
> initial PCR using the adaptor primers to add the needed sites for a second PCR with
> Illumina primers.

It then prints the v2 adaptor pair and twelve barcoded forward/reverse Illumina pairs.

🟡 **Why v2 needs the extra PCR, computed against the deposited maps.** `v2Adaptor_F`
is byte-identical to the F1 that the v1 paper prints for its own screen readout. Mapping
that pair onto both deposited vectors shows why one PCR no longer suffices:

| | lentiCRISPR v1 (#49535) | lentiCRISPR v2 (#52961) |
|---|---|---|
| forward primer site | 1883–1924 | 2156–2197 |
| reverse priming site | 3998–4023, inside cPPT/CTS | 1875–1900, **upstream of the forward primer** |

cPPT/CTS moved from downstream of the guide cassette in v1 to upstream of it in v2, so in v2
the two primers face away from each other and cannot amplify across the guide. `v2Adaptor_R`
solves this by carrying `TCTACTATTCTTTCCCCTGCACTGT` — the reverse Illumina priming site — as
a 5′ tail on a primer whose own 20-nt footprint lies downstream of the scaffold, installing
that site where v2 lacks it. This is the same cPPT/CTS reordering the section below describes,
measured.

🟡 The resulting two-reaction route and its product, in a cloned v2 plasmid:

- adaptor PCR: `v2Adaptor_F` at 2156 to the `v2Adaptor_R` footprint, a
  **{{= len(lenticrispr_v2.adaptor_amplicon()) }} bp** product once the 25-nt site is installed;
- barcoded PCR: the workbook forward pair binds the hU6 3′ end through the Pol III +1 G, the
  reverse binds the installed site, giving a
  **{{= len(lenticrispr_v2.qc_library(1)) }} bp** library with P5 and P7 ends.

🟢 Two independent checks from the workbook's own arithmetic confirm the register. Its
"length in read" column gives **33** for F01 and **26** for R01; the reconstruction above
puts exactly 33 bases (1 nt stagger + 8 nt barcode + 24 nt hU6 site) ahead of the guide and
exactly 26 (1 nt stagger + 25 nt installed site) ahead of the adaptor footprint.

🟡 **Scope and what stays open.** The link from this publication's "primers to add
adaptors" to this specific workbook pair is an **inference**, and the page marks the library,
both PCRs and their product INFERRED. It is supported by the workbook being an author
original of the same year, hosted on the resource this paper's own Supplementary Methods
direct readers to, with a header that names lentiCRISPRv2 and addresses plasmid sequencing.
It is not stated by the publication. 🔴 Which of the twelve pairs the duplicate reactions
used is not recorded anywhere read, so the drawn members stand for the replicates; the split
of 16 cycles across the two reactions, the split of 150 cycles across read roles, and whether
Read 2 was acquired all remain unassigned. 🟡 The two interior vector spans
({{= lenticrispr_v2.ADAPTOR_F_TO_U6_BP }} bp and
{{= lenticrispr_v2.SCAFFOLD_TO_ADAPTOR_BP }} bp) are measured placeholders whose lengths come
from the deposited map between the printed footprints; their bases are not asserted.

🟡 One further note: each workbook pair carries the **same** 8-nt barcode on both primers,
so the library holds it twice — once inline ahead of the hU6 site, where Read 1 reads it, and
once at the canonical i7 position between the Read 2 arm and P7. The source demultiplexes
computationally and reports no index read, so the page labels the inline copy as the
identifier and marks the i7-position copy as carried but not reported.

## Important distinction

The guide scaffold is not the v1/v2 difference. The cPPT/CTS moves from downstream of the guide cassette in v1 to upstream in v2. Readout primers must therefore be chosen from the actual vector geometry.

## Defining pooled construction (source audit, 2026-10-16)

🟢 Sanjana 2014 Supplementary Methods, “GeCKO library pooled synthesis and cloning”
(lines 286–319 in the extracted publisher supplement), starts with synthesized **74-nt
oligos**, amplifies them with ArrayF/ArrayR into **140-bp inserts**, and inserts those
into a **BsmBI-digested, FastAP-treated vector using Gibson assembly**. The same
paragraph appears in the original preprint (lines 586–618). The page and graph now
show this pooled front end. The former single-guide duplex ligation display described
an individual-guide cloning route and omitted these defining pooled-library operations;
that omission was a repository modelling error.

The primer strands are source-transcribed, but the graph does not yet reconstruct an
individual synthesized 74-nt member and its exact Gibson junctions. Its assembly step
therefore carries an explicit unresolved molecular-transition warning. This warning
records the present model scope and does not assert that the source omits the information.

## Reaction conditions and the paper's own sequencing endpoint (bounded pass, 2026-10-17)

🟢 Re-read of the same supplement paragraphs (publisher MOESM647 text lines 286–309 and
319–332) adds the conditions the graph was missing:

- pool PCR with **Phusion HS Flex (NEB)**, 0.1 µl template, **63 °C annealing, 15 s
  extension, 20 cycles**; the **140-bp amplicon is size-selected on a 2% agarose E-Gel EX**;
- backbone **BsmBI (Fermentas)** digestion, **FastAP at 37 °C for 2 h**, gel-purified on a
  1% E-Gel EX;
- **20 µl Gibson reaction (NEB)** with **10 ng insert and 25 ng vector** for lentiCRISPR v2
  (5 ng insert for lentiGuide-Puro, a vector this page does not draw);
- electroporation into **Lucigen electrocompetent cells**, enough parallel transformations
  plated on 245 × 245 mm **carbenicillin (50 µg/ml)** plates to give **30–200× coverage**,
  colonies scraped and combined, then **Endotoxin-Free Plasmid Maxiprep (Qiagen)**.

🟢 The only sequencing this paper performs on its own libraries is **representation QC**,
not a screen readout: the plasmid library is PCR-amplified for **16 cycles with Phusion
Flash High-Fidelity**, with primers that add Illumina adaptors, **in duplicate and
barcoded** to quantify PCR bias, and sequenced on a **MiSeq, v3 150-cycle kit, 10% PhiX**.
Reads are demultiplexed (FASTX-Toolkit), adaptor-trimmed (cutadapt) and aligned with
Bowtie allowing one mismatch. 🔴 The supplement prints neither the adapter-adding primer
strands nor the barcodes. That was left as an unresolved source question rather than an
accepted absence, with the GeCKO website named as the place still to check. 🟢 That check
has now been made: the author-hosted July 2014 readout-primer workbook covers v2 plasmid
sequencing, and the section above reconstructs the library from it as a scoped inference.

The Joung one-PCR library shown at the end of the page is a separately cited compatible
readout for this vector, not part of Sanjana et al.'s experiment; the page now says so.

The original preprint continues with “Supplementary Data” (line 650 onward), including
labelled lentiCRISPR v2 and lentiGuide-Puro sequence material. The local Addgene #52961
full map also remains available in the pooled-vector reference directory; its provenance
and restoration route are recorded in that directory's MANIFEST.md. The historic
`genome-engineering.org/gecko/` link could not be opened in the current check; that
failed route does not establish that the original library data are unpublished.


## Native graph migration (2026-10-18, batch11)

This graph follows the defining publication rather than attaching a later compatible
readout as the original experiment's sequencing product. The Joung readout remains
linked as a separate protocol. Empty deposited vector maps establish only the
invariant terminal hU6 and scaffold components and cPPT ordering; the synthesized
member, clone junctions and study-specific library choices do not come from those maps.
Copied or integrated representative guide states remain inferred. Independent native
polymers and unresolved original/unreacted classes retain their own physical lineage.

The native graph retains source array cleavage/deprotection, drying/resuspension,
column purification, actual single-stranded pool PCR input, 140bp selection, vector
digestion/dephosphorylation and backbone selection, bounded pooled Gibson assembly,
the actual 0.5µl assembly aliquot and its remainder, colony recovery and maxiprep.
The original excised filler remains present through digestion/dephosphorylation until
physical gel selection; possible co-migrating classes remain unresolved afterwards.
Two independent barcoded validation PCR aliquots receive actual plasmid templates;
the original plasmid remainder is not discarded merely because it is not sequenced.
MiSeq v3 150-cycle kit identity and 10% PhiX do not establish the actual read/index
cycle allocation. Exact QC primers and adapters remain unassigned.

This capped pass inspected three originals: published PMC4486245 main text/Fig1
caption for study scope; published MOESM647 SupplementaryMethods286–340 for pooled
construction and duplicate library validation; deposited Addgene52961 full map,
U6/scaffold/cPPT annotations and source-sequence comparison. It did not use the
superseded preprint or claim that its labelled sequence material is published absence.
Native synthesized member/overlap geometry, QC primer/index strands and run allocation,
SupplementaryData identity and original author-resource links remain follow-up targets.

Critical implementation review also checked structured guide identity through unplaced
intermediate/final inventories. Duplicate QC libraries have independent technical
barcode identities; unknown widths, sequences and cycle positions are not supplied.
