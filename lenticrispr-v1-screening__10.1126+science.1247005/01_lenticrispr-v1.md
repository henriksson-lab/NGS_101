# lentiCRISPR v1 screening

Shalem et al. introduced the all-in-one lentiCRISPR v1 vector and used it for pooled loss-of-function screening. The page keeps guide cloning, vector organization, and library readout visually distinct.

## Sources read

- 🟢 Shalem et al. 2014, *Science*, [doi:10.1126/science.1247005](https://doi.org/10.1126/science.1247005) — defining v1 screen. Read as the PubMed Central author manuscript `science.1247005_PMC4089965.xml.txt` (abstract line 42, Results lines 53–69, Supplementary Material pointer lines 71–73, figure captions lines 255–267).
- 🟢 Addgene plasmid #49535 — deposited lentiCRISPR v1 map; retrieval details are in `ref/plasmids/MANIFEST.md`.
- 🟢 Joung et al. 2017, [doi:10.1038/nprot.2017.016](https://doi.org/10.1038/nprot.2017.016) — compatible one-PCR readout shown at the end of the page.
- 🟢 Shalem et al. 2014 **Supplementary Information** (`science.1247005_supp_NIHMS609112-supplement-Supplementary_Information.pdf.txt`): “Array oligo synthesis and pooled library cloning” lines 262–296, “Lentivirus production and purification” line 297, “Cell transduction using the GeCKO library” line 320, and “Genomic DNA sequencing” lines 369–407, which print F1/R1/F2/R2, the cycle counts and the instrument. Recovered 2026-12-20 through the authorized interactive browser route after the automated PMC download gate refused it; the manifest records the exact original URL.
- 🟢 Zhang-lab GeCKO readout-primer workbook, July 2014 (`GeCKO-plasmid-readout-primers-July2014_web20141106225441.xlsx.txt`, sheet `GeCKO plasmid readout`, header notes lines 2–4, forward primers F01–F12 lines 6–18, reverse primers R01–R12 lines 19–32, v2 adaptor pair lines 33–36). The author-hosted original was recovered on 2026-10-17 from the Internet Archive snapshot (2014-11-06) of `genome-engineering.org/gecko/wp-content/uploads/2013/12/`; the live URL still does not respond.

## Boundary

The original Shalem nested readout, the later one-PCR readout, and lentiCRISPR v2 are separate protocols. The older combined investigation remains in `90_combined_screen_research.md` for provenance, not as the public schematic.

## Oligo review boundary

The deposited Addgene map fixes the v1 vector cassette. 🟢 The original experiment's
own nested genomic-DNA readout is now read directly from the recovered Supplementary
Information (see “The screen's own genomic-DNA readout” below), so the page no longer
depends on either of the two compatible-but-separate primer sets: Joung's later one-PCR
library is its own protocol, and the Zhang-lab July 2014 workbook is a *plasmid*-readout
sheet whose own header sends genomic-DNA readout back to these Supplementary Methods.
Both remain separately scoped comparators.

## Screen parameters taken from the article (bounded pass, 2026-10-17)

🟢 From the accessible author manuscript: the GeCKO library targets **18,080 genes with
64,751 unique guide sequences**, 3–4 guides per gene (lines 42 and 59); transduction is at
**MOI 0.3** into A375 melanoma and HUES62 cells, with guide distributions compared **3 and
14 days** post-transduction and a 14-day vemurafenib (PLX) arm (lines 57, 61, 63, 255–261).
The EGFP pilot adds **puromycin selection** after transduction (line 57); the article text
does not restate a selection step for the pooled screen itself, so the page and graph do
not model one.

The author manuscript itself carries no Methods section: library amplification and the
nested two-PCR readout are in the Supplementary Information. That PDF sits behind PMC's
download gate, the PMC Cloud bucket `PMC4089965.1/` holds only JSON/TXT/XML, and the
Europe PMC supplementary endpoint rejects PMC4089965 as not open access, so no automated
route reached it. 🟢 It was retrieved on 2026-12-20 through the authorized interactive
browser route and is now read; the sections above record what it supplies. The earlier
note that the primers, barcode scheme and read lengths were unassigned reflected that
retrieval failure, not a gap in the publication.

## The screen's own genomic-DNA readout (recovered 2026-12-20)

🟢 Supplementary Information, "Genomic DNA sequencing" (lines 369-407), prints the whole
readout. Genomic DNA is extracted with a **Blood & Cell Culture Midi kit** (Qiagen). The
amplification is **nested, in two PCRs**. For the first, the gDNA input is scaled to **300x
coverage over the GeCKO library, which came to 130 ug per sample**, run as **13 separate
100 ul reactions with 10 ug each** using **Herculase II Fusion** (Agilent) for **18 cycles**;
the amplicons are then combined. The second PCR takes **5 ul of that product into 100 ul**
for **24 cycles** and "attach[es] Illumina adaptors and ... barcode[s] samples". The
amplicons are gel extracted, quantified, mixed and sequenced on a **HiSeq 2500**.

🟢 The four printed primers:

```
F1  AATGGACTATCATATGCTTACCGTAACTTGAAAGTATTTCG
R1  CTTTAGTTTGTATGTCTGTTGCTATTATGTCTACTATTCTTTCC
F2  AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT
    (1-9bp variable length sequence)(8bp barcode)tcttgtggaaaggacgaaacaccg
R2  CAAGCAGAAGACGGCATACGAGATGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT
    tctactattctttcccctgcactgt
```

🟢 Both second-PCR tails are canonical Illumina arms, asserted rather than retyped in
`tools/lenticrispr_v1.py`: F2's 58-nt tail is `{{= illumina.TRUSEQ_P5_FULL }}`
(P5 + the Read 1 arm) and R2's is `illumina.P7 + illumina.TRUSEQ_READ2`. F2's 3' site
`{{= lenticrispr_v1.HU6_SITE }}` is the hU6 3' end through the Pol III +1 G, derived from
`crispr.U6_UPSTREAM + crispr.U6_3PRIME` rather than typed. **The +1 G is therefore supplied
by the primer**, which is why this page's library shows it as a known base while the Joung
page, whose forward primer stops one base earlier, shows an inferred G.

🟡 Where the four primers sit, computed against the deposited #49535 map (0-based):

| Primer | Site on the map | Element |
|---|---|---|
| F1 | 1883-1924, perfect match over all 41 nt | vector, 7 bp upstream of hU6 |
| F2 3' site | 1942-1966 | hU6 3' end + Pol III +1 G |
| gRNA scaffold | 3846-3922 | annotated `gRNA scaffold` |
| R2 3' site | 3998-4023 (top strand) | inside the annotated `cPPT/CTS` 3969-4087 |
| R1 | 4008-4052 (top strand) | cPPT/CTS, nested outside R2 |

So the two pairs are **properly nested**: the second-PCR product (1942-4023) sits inside the
first (1883-4052). R1 and R2 share a 15-base 3' contact, `TCTACTATTCTTTCC`, and R2 reaches
10 bases further into cPPT/CTS than R1 does.

🟢 **This is the v1/v2 difference, and it is measurable.** The same F1 and R1 mapped onto
the v2 vector (#52961) land at 2156 and 1875-1904 - R1 now sits *upstream* of F1, because
cPPT/CTS moved to the other side of the guide cassette. The two primers therefore face away
from each other in v2 and cannot amplify across the guide. That is exactly why the July 2014
workbook tells v2 users to run an extra adaptor PCR that *adds* the reverse priming site
downstream, and why its `v2Adaptor_R` carries `TCTACTATTCTTTCCCCTGCACTGT` as a 5' tail. Its
`v2Adaptor_F` is byte-identical to this paper's F1.

🟡 Two interior spans of the amplicon are drawn as measured placeholders, their lengths
taken from the deposited map between the printed footprints: **7 bp** from the end of F1 to
hU6, and **{{= lenticrispr_v1.SCAFFOLD_TO_CPPT_BP }} bp** from the end of the scaffold to
the R2 site. Their bases are in the map but are not asserted on the page.

🔴 The supplement prints neither the 1-9 bp stagger members nor the 8 bp barcode members,
so both are placeholders and the drawn stagger length is representative; the guide's start
cycle moves with the member. It also prints no run length and does not say whether Read 2
was acquired, so Read 2 is declared with unresolved acquisition.

🟢 **The barcode is inline, not an index read.** It sits between the stagger and the hU6
site, so Read 1 crosses stagger + 8 + 24 = **33-41 bases** before reaching the guide, and one
read carries both sample and guide identity. The source's own processing matches: FASTX-Toolkit
demultiplexing, then trimming "to contain only the unique sgRNA sequence", then Bowtie. The
July 2014 workbook's independent "length in read" column gives the same 33-41 for its forward
primers, which corroborates the register even though that sheet is for plasmid readout.
R2 carries **no** barcode, so these libraries are singly barcoded; the workbook's R01-R12,
which do carry one, are a different and later primer set.

## GeCKO readout-primer workbook (recovered 2026-10-17)

The author-hosted workbook was obtained from the Internet Archive copy of the Zhang-lab
page and read directly. 🟢 Its header note states that **for lentiCRISPR v1 and
lentiGuide-Puro a single PCR with the forward and reverse Illumina primers is performed**,
with a mix of forward primers so that the stagger avoids monotemplate issues, while
**lentiCRISPRv2 needs a first adaptor PCR** to add the reverse priming site (lines 2 and
33–36). It is explicit that this note covers *plasmid* sequencing and that readout from
genomic DNA is described in the paper's Supplementary Methods (line 4) — so it does not
settle the screen's own gDNA amplification.

🟢 Architecture of the twelve primer pairs (lines 6–32):

- forward `F01`–`F12`: P5 + TruSeq Read 1 adapter, a 1–9 nt stagger, an **8-nt inline
  barcode**, then the 24-nt priming site `tcttgtggaaaggacgaaacaccg` (the hU6 3′ end plus
  the Pol III +1 G, the same site the drawn Joung forward primer uses), 91–99 nt total,
  33–41 nt of which are read.
- reverse `R01`–`R12`: P7 + an **8-nt inline barcode** + TruSeq Read 2 adapter + a 1–9 nt
  stagger + the 25-nt priming site `TCTACTATTCTTTCCCCTGCACTGT`, which is **not** inside
  the 76-nt guide scaffold (computed against `crispr.SCAFFOLD_V1`) but downstream of it in
  the vector; the historical comparison in `90_combined_screen_research.md` places it in
  cPPT, which is downstream of the guide cassette in v1 only.
- 🟡 Both sample barcodes are therefore **inline, read inside Read 1 / Read 2**, unlike the
  i7-indexed Joung library drawn on the page. The workbook prints no read lengths, no
  thermocycling and no Illumina index, so the acquired read layout of the 2014 screen is
  still unassigned.


## Native graph migration (2026-10-18, batch11)

This graph follows the defining publication rather than attaching a later compatible
readout as the original experiment's sequencing product. The Joung readout remains
linked as a separate protocol. Empty deposited vector maps establish only the
invariant terminal hU6 and scaffold components and cPPT ordering; the synthesized
member, clone junctions and study-specific library choices do not come from those maps.
Copied or integrated representative guide states remain inferred. Independent native
polymers and unresolved original/unreacted classes retain their own physical lineage.

Native vector DNA, particle-associated RNA and integrated genomic DNA are distinct;
a particle is not unchanged plasmid DNA. Source cell delivery does not guarantee one
cassette per cell. Intracellular conversion remains a bounded step.

That pass left the screen readout bounded at its then-unretrievable Supplementary
Methods, and recorded Joung2017 and the plasmid-only July2014 workbook as separately
scoped rather than substitutes. Both judgments stand; the readout itself no longer
depends on them.

## Readout migration (2026-12-20)

With the Supplementary Information recovered, the single bounded readout step is
replaced by the published route: extraction, the first enrichment PCR, allocation of
5 ul into the second PCR, the arm- and barcode-adding second PCR, and gel extraction
into the sequenced library. Both library ends are now source-printed rather than
regional, and the readout declares Read 1 as acquired with Read 2's acquisition
unresolved. The second PCR carries exact geometry: both of its printed sites are
located on the printed first-PCR amplicon, which the construction function checks.

The same supplement also prints the pooled array-synthesis and Gibson cloning route.
This pass records those conditions on the existing construction step rather than
rebuilding the front end; the sibling v2 page already models that published route
step by step. Reconstructing an individual synthesized 74-nt member and its exact
Gibson junctions here remains a named follow-up.

This pass inspected two originals: the recovered Supplementary Information, sections
listed under "Sources read"; and the deposited #49535 map, re-queried for the F1/R1/F2/R2
footprints and the cPPT/CTS and scaffold annotations. The #52961 map was consulted only
to locate the same F1/R1 pair for the v1/v2 comparison above. No original-screen
publication-absence claim is accepted.

Critical implementation review also checked that structured guide identity survives
the particle-RNA and native final-readout inventories without assigning sequence,
width or strand coordinates to those unplaced components.
