# TLA: targeted locus amplification

De Vree et al. Targeted sequencing by proximity ligation for comprehensive variant detection and local haplotyping. Nature Biotechnology 32:1019–1025 (2014). [Published article](https://doi.org/10.1038/nbt.2959).

## Sources and scope

The published main article is available as an [author-institution PDF](https://www.hubrecht.eu/app/uploads/2017/11/DeLaat_Key_2014_DeVree_Targeted-sequencing-by-proximity-ligation-for-comprehensive-variant-deletion-and-local-haplotyping.pdf). The published Supplementary Text and Figures is available from [Springer's supplement](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnbt.2959/MediaObjects/41587_2014_BFnbt2959_MOESM1_ESM.pdf). Both originals and extracted text are external to the checkout; see the reference manifest.

The bounded review covers main Online Methods “TLA sample preparation” and “Bioinformatics: Sequence alignment”, Supplementary Figure 1 and the generic tissue-culture Supplementary Protocol through TLA PCR. This documentation pass directly checked main text lines 1097–1123, the Supplementary Figure 1 caption at lines 87–104, and the Supplementary Protocol heading. Detailed protocol reading was recorded by the initial curator; it is not an independent full-source pass.

The primer scraper was run on both originals and returned 66 candidates. Hits include study-specific primer-table entries; no source pair is selected in this generic locus model. Finding those entries does not assign their sites on an unspecified locus. Full target maps and target-specific applications remain outside the declared scope.

## Molecular definition

🟢 The published generic sequence of molecular classes is crosslinked genomic material, primary restriction fragments, proximity-ligated chimeric DNA, released DNA, secondary restriction fragments, circular chimeric templates and inverse-PCR products. Physical proximity is distinct from a covalent DNA junction before ligation.

🟢 The primary NlaIII recognition motif is CATG; the secondary NspI class RCATGY includes that core. The source explains how the secondary digestion retains more captured-fragment interiors. The module checks the declared motif relation without predicting genomic cut coordinates. Both enzymes cut to leave a 3′ CATG extension. [NEB Enzyme Finder](https://enzymefinder.neb.com/)

🟢 Source TLA primers are distinguished from the adapter-tailed primers in the Figure 1 comparison to 4C. TLA PCR products are subsequently randomly fragmented and prepared for sequencing using manufacturer protocols. The module therefore does not inherit a 4C sequencing endpoint or select a Nextera/TruSeq preparation recipe.

🟡 All example fragment order, circle closure positions, anchor primer boundaries and library ends are schematic inferred role segments. A target-specific primer pair and map are needed for base-resolved amplicons. No oligo sequence or modification is transcribed for an unselected target. The combined PCR-product population represents source pooling without inventing independent molecular substrates.

## Sequencing and model boundaries

🟢 Main Methods names Illumina MiSeq, HiSeq 2000 and HiSeq 2500 and paired-end acquisition. In the general analysis the ends were mapped independently because of sequence reshuffling; this is computational handling, not removal of a physical read.

Exact library kit, adapter/index geometry, sequencing primers and read-cycle lengths are unassigned in this generic graph. This is an explicit scope boundary, not a claim of confirmed published absence. The page declares paired Read 1/Read 2 acquisition with a sequencing-plan limitation. No ready-to-copy sample-sheet index is inferred.

Molecular validation checks the graph's declared relations and source scope. It does not establish ligation frequencies, yield, locus coverage, variant sensitivity or source completeness.

## Deferred source work

The main Methods cites Simonis et al., Nature Genetics 38:1348–1354 (2006), reference 10, and Splinter et al., Methods 58:221–230 (2012), reference 37, for predecessor procedures. These have not been followed in this bounded pass and are not judged irrelevant. The manufacturer's library-preparation document cannot be selected until a particular kit is assigned; an unassigned kit is not an identified unavailable document. A complete linked-source inventory and independent second reading remain pending. No missing-information claim is accepted.

## 2026-10-30 public generic-preparation review

The bounded source pass reinspected the same published main Online Methods and published SI Fig1/generic tissue-culture protocol through PCR. The mandatory scraper returned 66 candidates; no unselected target primer was adopted. The page remains a generic source preparation with inferred molecular order, not an identified experiment or invented literal DNA.

Distinct Roche ligase additions (20U at step24 and 100U at step44) replace reuse of one external enzyme supply. Diagnostic aliquots before/after primary digestion, after first ligation and after secondary digestion, plus a Qubit allocation, remain analytical. Optional failed-control repeats, including the source conditional fresh ATP addition, are outside this selected continuation. No success or complete conversion is asserted.

The source PCR setup uses 800ng template in 200µl, then divides into eight25µl reactions and pools them. Component inventory views expose the contents of those same aliquots; they are not physical fractionation or new additions. The printed combined primer-set contribution is not counted twice as two full doses. Source dNTP and buffer contributions are explicit. Unknown kit processing stays a magic boundary, and loading leaves an unresolved remaining library stock. No adapter recipe, target-specific amplicon or read-cycle count is assigned.

Seven focused checks, normal graph gate, build and pairing pass; 65 narrow claims remain unresolved, none contradictory. This is not a full linked-source/absence review.

## Visible molecular preparation — 17 November 2026

Bounded two-original re-read: published main Online Methods1097–1123, and published
supplement Fig1 explanation87–107 plus tissue-culture protocol3814–3954. Mandatory
bundle primer scraping was rerun. The generic tissue-culture preparation is retained;
no study target, genomic cut map or Table2 pair is assigned just to fill a diagram.
This follow-up does not use the later blood-cell preparation or an inferred current
NGS kit as the original generic route.

A connected reader-facing Workflow now shows separate genomic molecule classes,
fixation without DNA joining, NlaIII fragments, proximity-ligated chimeric DNA,
de-crosslinking, NspI trimming, dilute re-ligation into circles, inverse PCR and
separate sequencing-library preparation. Existing protocol-owned circular and
duplex class constructors are reused; exact ligation/primer geometry remains
unassigned. Critical conditions and the source’s eight-reaction setup/cycling are
explained alongside their molecular changes. The source prints a10µl10mM primer-set
contribution; this is retained as printed rather than silently changing units.

Primer-design guidance distinguishes the two outward TLA anchor primers from
adapter-tailed4C primers, and explains why the primary and secondary restriction
motifs overlap without asserting a selected target’s cleavage map. Final NGS ends
remain unknown in the generic source scope, so the drawn final class does not
invent a TruSeq/Nextera route or index. The source’s independent mapping of paired
ends is analysis of rearranged molecules, not a library-degradation step. No full
source audit or confirmed missing-information statement follows from this pass.

## Visible restriction and ligation chemistry

The NlaIII digest now displays the two separate products around one cut, with the CATG extension at the 3′ end of the corresponding strand on each product. The sealed primary junction shows CATG once, paired to its complement. The NspI step displays the corresponding products with the required degenerate R and Y flanks. These are local molecular classes. The schematic leaves the occupied genomic flanks, junction order, anchor primer pair and historical Illumina library kit open. [Published article](https://doi.org/10.1038/nbt.2959) · [NEB Enzyme Finder](https://enzymefinder.neb.com/)

## Published inverse-PCR primer example — 2026-12-04

The original Online Methods direct readers to Supplementary Table 2 for the
inverse-PCR primer orders. The printed table pairs both shown oligos in the
patient-derived CCR row for the PSD2 anchor. The PCR setup shows these as
separate reagent strands beside the generic circle. The published orders do
not determine their occupied sites or the captured fragments in that circle.

Simonis et al. (2006), Figure 1a and the 4C procedure, establish the
prior digestion, ligation and reverse-crosslinking workflow. That predecessor
uses HindIII and then DpnII with a microarray endpoint. TLA names NlaIII
and NspI and prepares a separate sequencing library after inverse PCR.
Splinter et al. (2012) and the study-specific Illumina preparation remain open.
[Simonis et al. original](https://doi.org/10.1038/ng1896)
[Splinter et al.](https://doi.org/10.1016/j.ymeth.2012.04.009)

### Fragmentation before library preparation

Supplementary Figure 1a, “NGS Library preparation,” describes random
fragmentation of the TLA PCR products before the manufacturer’s
sequencing-library procedure. The graph now shows the fragments of
the pooled PCR products as a separate DNA handoff to that procedure.
The displayed duplex is an interior region. The fragmentation method,
breakpoints, terminal geometry and selected Illumina library kit are
unresolved.

### PSD2 primer-derived product ends

The exact orders in Supplementary Table 2 give the terminal regions expected
if both printed PSD2 primers copy successfully. One displayed end carries the
forward oligo and the other carries the reverse-complement of the opposing
oligo on that same strand. The circle’s occupied sites, captured fragments,
and intervening product sequence remain unassigned.
[Published article and Supplementary Table 2](https://doi.org/10.1038/nbt.2959)


The visible inverse-PCR step includes a distinct conditional product from the printed PSD2 primer pair. The generic reaction and later random fragmentation do not assign an occupied PSD2 circle or claim the exact primer-derived ends survive in every library fragment. Exact occupied anchor sites, internal junctions and library-facing oligos remain unresolved. No reads sampled.

### The cited 4C template procedure and the TLA library

The defining Online Methods cite Simonis et al. 2006 and Splinter et al.
2012 for initial sample preparation. Simonis's figure 1a and “4C
technology” Methods start from a HindIII-based 3C template and refer
its preparation to Splinter et al. 2004. The TLA Methods specify their
own NlaIII proximity digestion and NspI re-digestion. The tertiary
digestion and array readout in the Simonis workflow do not carry into
TLA inverse PCR or the subsequent Illumina library preparation.
[Simonis et al. original](https://doi.org/10.1038/ng1896)

The publisher requires institutional access to download the 2012
Splinter paper from this environment. The delegated template handling
and the unnamed Illumina library kit remain open.
[Splinter et al. publisher article](https://www.sciencedirect.com/science/article/abs/pii/S1046202312001144)

The earlier Splinter, Grosveld and de Laat chapter describes how fixation and nuclear preparation preserve proximity before restriction and how reverse cross-linking releases ligated DNA afterward. That workup supplies the context for the older Simonis preparation. The TLA supplement supplies its own digestion and inverse PCR. The 2004 chapter’s analytical qPCR cannot establish the later library ends. [Splinter et al. 2004, pp. 493–500](https://www.academia.edu/13869881/3C_Technology_Analyzing_the_Spatial_Organization_of_Genomic_Loci_In_Vivo)

The public workflow follows the directly specified NlaIII digest, proximity ligation, NspI re-digestion, circular template, and subsequent fragmentation of the TLA amplicons. The paired-end readout is attached to the prepared linear Illumina library. The delegated 2012 preparation and the study’s unnamed Illumina library kit remain independent source questions. The publisher’s 2012 XML record returns the citation without the methods. [Splinter et al., publisher PDF](https://www.sciencedirect.com/science/article/pii/S1046202312001144/pdfft?isDTMRedir=true&download=true)

The retained fragments pass through separate restriction-enzyme stops before
the two ligations. The source heats the NlaIII digest at 65 °C for 20 min and
cools it on ice for 1 min before proximity ligation. It heats the NspI digest
at 65 °C for 25 min before dilute ligation. The same cohesive-end classes
enter both handoffs. The circular drawing places the restored NspI RCATGY
class across the return bond. The locus-specific R and Y residues remain open.
[de Vree et al., Supplementary Protocol, steps 20–24 and 43–45](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fnbt.2959/MediaObjects/41587_2014_BFnbt2959_MOESM1_ESM.pdf)
