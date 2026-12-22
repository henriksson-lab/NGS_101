# MSCC: original restriction-tag counting routes

Ball et al.2009, *Targeted and genome-scale strategies reveal gene-body methylation signatures in human cells*, DOI10.1038/nbt.1533.

## Three-original bounded source pass

🟢 AssociatedAMNIHMS103254/PMC3566772 Methods151–167/Fig3; publishedMOESM19 TableS5–8, including tag/data-header descriptions; official publisher corrigendum DOI10.1038/nbt0509-485b, paragraph in cachedHTMLline642. The corrigendum adds YuanGao's omitted second affiliation (VirginiaCommonwealthUniversity ComputerScience); it does not amend a chemical parameter. Its identity and complete paragraph were read. Final published main applicability remains unreviewed; manuscript/published title differences are version scope, not invented chemistry conflicts.

Mandatory scraper found134 candidates in three converted files, with100 displayed; it skipped a61MB datafile at its10MB scan limit. PublishedTableS6 identifies that file's MSCC count/data columns; those values were not inspected. TableS1/BSPP and validation-primer material is not silently borrowed for MSCC. The whole custom adapter/primer sequence, modification and endpoint review remains open, not confirmed absent.

## NativeDNA and source channels

🟢 MSCC preserves genomic cytosines and counts methylation-sensitive cut representations; it does not bisulfite-convert nativeC. CustomadapterA has a5′CG end and anMmeI site; adapterB has a3′NN end. Their actual reported partial ends are represented, while full body/modifications/junctions remain unassembled. NN is a cohesive-end family, not a UMI. Bst-generated copies are chemically separate from native modified templates.

🟢 HpaII channel:2µgPGP1lymphocyteDNA,20UHpaII/buffer1 37°C2h/65°C20min; adapterA/T4DNA-ligase16°C4h/65°C15min; ethanol; Bstfragment/dNTP50°C20min/85°C20min; ethanol; MmeI/SAM37°C2h/80°C20min; adapterB/T4ligase16°C4h/65°C15min;6%nativeTBE-PAGE~140bpband; allocate~80% to8cycleiProofPCR, retain~20% independently; QIAquickcleanup. All MmeI daughterDNA/remnants persist until PAGE, without perfect molecular partition assumptions.

🟢 MspI control replaces initial digest with40UMspI/buffer2 and has **no amplification after gel purification**. The inverse channel firstHpaII-digests, treatsAntarcticphosphatase37°C1h/65°C15min, phenol/chloroform+ethanol recoversDNA, and then follows the MspI-control route. Masking is a selected5′P→5′OH class, not an assertion that every molecule is blocked or all genomic methylation is distinguishable. These are branches, not additional catalogue entries.

🟢 ActualIlluminaGenomeAnalyzer sequencing and all three channel readouts are verified by TableS7. The source18–19bp genomic tag is not the full raw run length. Counting/normalization, reference uniqueness filters and methylation calibration are computational observations, not physical DNA editing or guaranteed quantitative yields. Optional cut reference requires explicit complementary DNA plus two caller-selected cut coordinates, retains both complete strand inventories and is inferred by default; it has noMmeI motif/offset defaults.

Private incomplete graph. Mainpublished applicability and actual full adapter/primer/end/run geometry remain ordinary deferred original review. BSPP is a different chemistry in the same paper; no source-family recipe import or full-source/accepted missing-information audit.

## HpaII PCR substrate

The library Methods specify primers matching adapters A and B on the gel-purified DNA. The private model carries both representative 18- and 19-base genomic tag duplexes, with symbolic adapter arms, through gel purification and allocation to HpaII PCR. Complete oligo orders and binding registers remain open.

## Published Methods and patent primer comparison

The version of record (p. 367, MSCC Methods) assigns HpaII PCR
primers to adapters A and B. The Ball and Church patent's MSCC
Library Creation example matches that reaction's PGP1 material,
adapter order and iProof amplification. It prints the two SLXPCR
primers alongside the adapter-order examples. The panel checks their
local complementary contacts. The patent calls the Adapter B end
5′ in its prose, while its listed order and the journal describe
a 3′ end. These PCR contacts do not resolve that discrepancy or
assign a full ligated substrate or raw sequencing recipe.
[Version of record](https://arep.med.harvard.edu/pdf/Ball_09r.pdf#page=7)
[Patent, MSCC Library Creation](https://patents.google.com/patent/US20100273164A1/en)

```
{{scene: chem.patent_pcr_contact("AdA")}}
```

```
{{scene: chem.patent_pcr_contact("AdB")}}
```

## Adapter B overhang polarity

The published MSCC Methods specify a 3′ NN end. The patent's “MSCC
Library Creation” example contains a discrepancy. Its prose calls
the overhang 5′, but the explicit 5′→3′ oligo orders and the duplex
drawing place NN at 3′. The private ligation view follows the article
polarity and checks the ordered patent example as a paired duplex.
The matching MmeI partner ends, exact study lots and sealed junction
remain open.
[Published Methods](https://arep.med.harvard.edu/pdf/Ball_09r.pdf#page=7)
· [Patent adapter orders and duplex drawing](https://patents.google.com/patent/US20100273164A1/en)

## Original read archive locator

The published Accession numbers paragraph gives SRA008183. The NCBI RunInfo
and ENA read-run endpoints did not verify individual native MSCC runs or
channel assignments for that legacy submission. The 18–19-base value
describes the genomic tag within a read. Raw cycle count and read-primer
placement remain open. No reads were sampled.
[Published article, p. 367](https://arep.med.harvard.edu/pdf/Ball_09r.pdf#page=7)


Figure 3 defines the native PGP1 channel by HpaII cutting at unmethylated
CCGG sites. The published Methods report adapter-derived bases followed by
an 18–19-base genomic tag assigned to a candidate genomic CCGG site.
The tag describes the reported insert interval. The acquired cycle count
and mate allocation remain open for the original Genome Analyzer run.
[Published Fig. 3 and Methods](https://arep.med.harvard.edu/pdf/Ball_09r.pdf)

The MmeI comparison supports a representative cohesive two-base 3′ end.
A matching member of the reported Adapter B 3′ NN pool can pair at that end.
The adapter and tag bases, actual seals and their placement within the mapped
genomic tag remain open.
[NEB MmeI cleavage geometry](https://www.neb.com/en/products/r0637-mmei)

The complete SRA008183 experiment records assign the published HpaII
technical replicates to SRX003198 (SRR014404 and SRR014405) and SRX003202
(SRR014406). Each stores one forward 36-base application read per spot.
The 18–19-base genomic tag is the mapped portion of a read. Instrument
cycle settings and occupied primer sites remain open.
[HpaII replicate 1](https://www.ncbi.nlm.nih.gov/sra/SRX003198)
[HpaII replicate 2](https://www.ncbi.nlm.nih.gov/sra/SRX003202)

## Patent-printed library and readout (2026-12-22-drawing)

🟢 The authors' patent US 2010/0273164 A1 (now fetched as `en.html.txt` through a
`catalogue/extra_sources.tsv` row) has an example, "Methyl Sensitive Cut Counting (MSCC)
Library Creation", that repeats the published HpaII reaction on PGP1 DNA (20 U HpaII in
NEBuffer 1, 1.66 µl of 10 µM adapter A, ~140 bp PAGE band, 8-cycle iProof PCR at 67 °C).
It prints the four PAGE-purified IDT strands AdA, AdA_RC, AdB and AdB_RC, the primers
SLXPCR-AdA `CAAGCAGAAGACGGCATACGA` and SLXPCR-AdB `AATGATACGGCGACCACCGAG`, and labels the
Solexa genomic DNA sequencing primer inside Adapter B (written 3′→5′ as
`TCTAGCCTTCTCGCAGCACATCCCTTTCTCACA`). It also explains the Bst step: the adapters were not
phosphorylated, so only one backbone of each ligated, and Bst performed "nick repair".
The wave-3 statement that the adapter strands are printed nowhere was wrong; the patent
had been cited in these notes but was not on disk.

🟡 Computed from those orders: AdA ends `…TCCGA`, and ligation to the HpaII 5′-CGG end
completes the MmeI site TCCGAC. MmeI cuts 20/18 bases downstream, leaving GG + 18 genomic
bases on the top strand with a 3′ NN overhang. AdB (P5 + TruSeq Read 1 remainder + NN)
seals to the tag 5′ phosphate; AdB_RC stays nicked until the first PCR extension. Read 1
starts with the two bases paired by the AdB NN and reads the tag, CCG and Adapter A. The
schematic shows the 20-base register; the article also reports 19-base tags.

Published discrepancies (declared on the page and in the central register): the patent
prose calls the Adapter B overhang 5′ while its printed order and the article place NN at
3′; the patent gives 85 °C 25 min for Bst inactivation where the article gives 20 min.
The SRA runs store 36 bases per spot; the instrument cycle count remains unreported.
