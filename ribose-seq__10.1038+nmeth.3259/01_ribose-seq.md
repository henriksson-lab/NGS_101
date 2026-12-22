# Ribose-seq: capture a ribonucleotide-bearing circular fragment

Koh et al. (2015), [Ribose-seq: global mapping of ribonucleotides embedded in genomic DNA](https://doi.org/10.1038/nmeth.3259), and [2019 Addendum](https://doi.org/10.1038/s41592-019-0505-9).

## Capped sources and revision identity

One reader,28October2026; three chemistry originals: article-associated accepted manuscript PMC4686381 (Results and Methods, especially “Ribose-seq library construction”, “DNA sequencing”, analysis); full published2019 Addendum; its corrected publisher Supplementary Information (Figure1/chemistry captions and Table8, physically rendered PDF page20). The article manifest identifies an author manuscript, not the published PDF. Corrected supplement is under the addendum's canonical DOI bundle; no copied source is kept in the checkout. Mandatory scraper was run on both protocol and addendum bundles. The2015 supplement remains historical, superseded for the corrected figures/tables by the2019 PDF.

🟢 **Addendum:** upstream/downstream coordinates in sequence-context plots were reversed. It replaces Fig3 context plots, Supplementary Figs5/6/8 and Table4, adjusts directional text, and changes the reverse-strand offset handling in `nuc_frequencies.py`. Use corrected positions; do not reproduce the original directional claims. This is an analysis correction, not a reversal of the physical capture strand. No whole-version equivalence beyond the correction's stated scope is assumed.

## Ordered preparation

1. 🟢 Extract yeast genomic DNA. Digest overnight37°C with SspI, DraI and EcoRV to500–3000bp, average about1.5kb. Klenow exo− and dATP A-tail fragments30min37°C; spin-column purify.
2. 🟢 T4DNA ligase attaches preannealed Adaptor.L/Adaptor.S overnight15°C. The adapter has one3′T overhang, eight random UMI bases and phosphorylated5′ ends. Adaptor.S is20nt with a terminal3′amine, not21nt: `Am` is a non-nucleotide modification, as Table8's rendered row and footnote establish. The scraper's21-base reading is rejected. AMPure purification follows this and subsequent recovery steps.
3. 🟢 Treat adapter-ligated DNA with0.3MNaOH2h55°C, neutralize and purify. This denatures DNA and cleaves at embedded ribonucleotides. The source describes2′,3′cyclic-phosphate and2′phosphate capture substrates and nonproductive3′phosphate ends; do not treat every cleaved fragment as ligatable or substitute a free3′OH.
4. 🟢 AtRNL with ATP self-ligates compatible rNMP-bearing fragments at30°C1h. The circle retains the rNMP and a residual2′phosphate at the newly formed junction. An AMPure purification follows AtRNL; remaining unclosed fragments are T5exonuclease substrates at37°C2h. Digestion products remain in the tube through Tpt1 treatment, not magically removed by catalysis. Tpt1 with NAD+ removes the junction2′phosphate30°C1h; source-described subsequent AMPure purification supplies the physical separation, without a quantitative removal guarantee.
5. 🟢 PCR uses PCR.2 and one of PCR.1.Index1–4 with Phusion or EconoTaq. These are source alternatives, not interchangeable proof of rNMP bypass. Check by6%PAGE, purify, pool and sequence on MiSeq,50-cycle single-end.

## Exact Table8 library oligos,5′→3′

`P` means phosphate; `Am` means terminal amino group, neither contributes a base. Bases and modifications were checked against the rendered corrected table.

| Name | Sequence |
|---|---|
| Adaptor.L | P-NNNNNNNNAGATCGGAAGAGCGTCGTGTAGGGAAAGAGGGAGTTCAGACGTGTGCTCTTCCGATCTAGCCAGCGCAGACCGTGAGGT |
| Adaptor.S | P-CCTCACGGTCTGCGCTGGCT-Am |
| PCR.1.Index1 | CAAGCAGAAGACGGCATACGAGATCGTGATGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC |
| PCR.1.Index2 | CAAGCAGAAGACGGCATACGAGATACATCGGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC |
| PCR.1.Index3 | CAAGCAGAAGACGGCATACGAGATGCCTAAGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC |
| PCR.1.Index4 | CAAGCAGAAGACGGCATACGAGATTGGTCAGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC |
| PCR.2 | AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT |

## Physical chemistry versus sequencing

🟢 Reads begin with eight UMI cycles, then genome-derived sequence. The source removes UMI before alignment and identifies the captured rNMP as the reverse complement of the first aligned read base. A retained ribonucleotide is not chemically replaced by a deoxynucleotide merely because PCR reports its complementary base. For a contiguous rNMP stretch the source states the5′most rNMP is captured; it does not claim independent detection of every base in that stretch.

🟡 The circle remains closed when PCR starts. The authors’ [2015 Protocol Exchange procedure](https://assets-eu.researchsquare.com/files/nprot-3903/v1/09fd11b5-31bd-4bdd-8764-0a20a062a316.pdf?c=1631825087), Reagents and Section I, prints the same relevant adapter and primer orders as Table 8 and directs PCR on the purified Tpt1-treated sample. The inferred linear copies preserve the capture junction. The modeled example leaves the run primer stock, index acquisition and native distribution of amplicons open.

## Ancestry and deferred work

🟢 The article cites Schutz, Hesselberth and Fields for cyclic-phosphate capture. The reviewed Materials and Methods establish the AtRNL ligation and NAD-dependent Tpt1 precedent. The ribose-seq article and detailed procedure specify the DNA circle workflow. [Schutz et al., pp. 621–631](https://doi.org/10.1261/rna.1934910)

The recovered publisher Online Methods confirm PCR on the purified circles, PAGE confirmation, pooling and 50 cycles of single-end MiSeq sequencing. The appended 2019 addendum corrects upstream and downstream coordinates in the analysis. The corrected Supplementary Table 8 gives the oligo orders. The exact run primers and index acquisition remain open. [Publisher PDF with appended addendum](https://link.springer.com/content/pdf/10.1038/nmeth.3259.pdf)


## Public preparation view, 2026-10-30

The public page declares a **published preparation instance**, qualified to the source
and selected molecular scope described above. Role-level molecular classes are not
particular genomic sequences or complete final-library assemblies. The existing
normal typed graph gate is preserved; computed unresolved chemistry stays visible
in the full workflow.

Source dATP, ATP and NAD+ are explicit molecular inputs rather than text hidden in enzyme names. The existing source-compatible AtRNL end classes and Tpt1 junction phosphate distinction remain unchanged. An analytical PAGE aliquot is separated from retained library material; its amount and gel recovery convention are unassigned. The source equimolar multi-library pool is now an actual pool operation with other library members/counts unresolved, a selected contribution and untransferred library remainder. The final loading aliquot leaves an explicit untransferred pool remainder. No exact amount, pool size, new primer or complete circular-PCR amplicon is inferred.

The source investigation was closed before implementation. This pass rechecked three originals: the associated2015 manuscript Methods105–125, associated2019 addendum manuscript correction text and published revised supplement original Table8p20. The historical direct publisher addendum reading is not replaced by a claim that the new manuscript representation is final-equivalent. The correction remains visible on the page. Printed Index1 is a source primer reference choice, not a reconstructed experimental sample identity.

Mandatory bundle scrapers ran in the read-only preflight. The explicit source inventory
was updated with literal curator-selected targets, not graph enumeration. Source and
material-fate checks were added. This is not a full linked-source audit or acceptance
of any missing-information claim. Earlier capped-review statements remain historical.

## Primer contacts on the circle and its copy

The library-construction Methods and corrected Supplementary Table 8 identify PCR.2 and four indexed PCR.1 oligos. The model computes a 30-base 3′ PCR.2 contact on the closed Adaptor.L arc. Extension in this orientation crosses the UMI and captured-ribonucleotide junction and can continue into the far Adaptor.L arc. A computed 27-base 3′ contact on that daughter allows PCR.1 to copy the opposite strand and supply the P7 and index arm. PCR.2 supplies P5. The mature duplex shown is the conditional PCR.1.Index1 example.

The 2010 predecessor shows AtRNL capture of terminal RNA cyclic phosphates
and NAD-dependent Tpt1 treatment. Ribose-seq uses the related junction
chemistry for a DNA circle containing the retained ribonucleotide. The
workflow now carries circles and the T5-digested linear material together
into Tpt1. The NAD-derived material stays in the reaction until AMPure
cleanup. The predecessor's RNA linker and sequencing orders are outside
this DNA workflow's source scope. [Schutz et al., 2010](https://doi.org/10.1261/rna.1934910)

### Connected primer copy reference

The PCR details now trace one continuous reference from the circular PCR.2 contact through the UMI, the captured-ribonucleotide position, and the unknown genomic interval to the far side of Adaptor.L. The computed DNA copy supplies the checked 27-base PCR.1 contact. The circular view retains the captured rNMP. Its complementary position in the daughter is modeled as part of ordinary DNA, with no assigned base. The window ends at the edge of the modeled traversal for display. It leaves polymerase stopping positions, repeated traversals and the distribution of native library products open. [Library Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4686381/) · [Corrected Supplementary Table 8](https://doi.org/10.1038/s41592-019-0505-9)

Schutz et al. Figure 1 and the Tpt1 results explain the upstream cyclic-phosphate capture and junction phosphate removal. They do not assign ribose-seq’s PCR route. No sequencing files were sampled. [Cited predecessor](https://doi.org/10.1261/rna.1934910)

The library-construction Methods report confirmation by 6% PAGE with
a 100 bp DNA ladder and SYBR Gold visualization. The schematic shows
the analytical aliquot separated alongside the reference lane and
then imaged under ultraviolet light. Retained PCR material proceeds
to library purification on its own branch.
[Associated manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC4686381/)

The library retains both computed terminal arms through bead recovery, pooling and the loading aliquot. The compatible Read 1 contact gives eight UMI cycles followed by the complementary base from the captured ribonucleotide. The printed Index1 example includes a compatible i7 landing. The source reports single-end MiSeq sequencing and leaves index-cycle timing open. No reads were sampled while the linked version-of-record Methods remained gated.
