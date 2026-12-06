# CRAC

Granneman et al.(2009), *Identification of protein binding sites on U3 snoRNA and pre-rRNA by UV cross-linking and high-throughput analysis of cDNAs*. DOI https://doi.org/10.1073/pnas.0901997106 .

## Actually inspected original

🟢 Published PMC2688437 HTML original: identity/abstract1105, rationale1123, Fig1caption1131, detailed library discussion1143–1149, Solexa branch1171–1179 and Methods1204–1212. The main article explicitly includes both Sanger-clone and direct high-throughput Solexa readouts. The latter establishes an NGS protocol distinct from subsequent CLASH RNA–RNA joining. Mandatory complete-bundle scraper returned zero long-sequence hits in the available main article; this does not establish that TableS5 oligos are absent. The actual linked SI index and PDF returned404 under standard retrieval; neither was inspected.

## Linker versions and noncanonical nucleotide blocks

🟢 Original linker discussion describes a3′DNA linker that is5′adenylated and terminates in blocked ddC; the later5′linker is a DNA–RNA hybrid with an inverted dideoxythymidine at its5′end, designed to suppress concatamers. These are nucleotides with end/backbone orientation properties, not non-nucleotide spacers. The local typed inventory preserves cytidine versus thymidine and normal versus reported-inverted orientation. It refuses to flatten an unassembled inverted/block-containing oligo into ordinary linear DNA.

Those descriptions accompany the initial/Sanger workflow. The article then explicitly states that linkers were modified for compatibility with Illumina Solexa. The exact Solexa sequences/end topology in TableS5 are unreviewed, so the graph does not silently transplant the Sanger linker inventory into the NGS library. It carries the source-known ligation order using distinct unassembled Solexa adapters. Shared unknown-end display factories that assert “not reported” are not used.

## Source-known NGS-route operations

The graph chooses the in-vivo crosslinked HTP-RNP route, beginning at the TEV-eluate boundary. It does not interchange this with the in-vitro branch's later UV exposure. Source partially digests RNA with RNaseA/T1, adds6Mguanidine, immobilizes His-tagged protein/RNA on nickel and washes. RNA2′/3′phosphates are removed, the3′linker is ligated on beads, RNA5′ends receive PNK/[γ-32P]ATP labeling, then the5′linker is ligated on beads. Molecular debris remains until a physical selection/wash; no complete RNA recovery or pure RNP population is predicted.

Source imidazole elution, TCA precipitation, NuPAGE/nitrocellulose selection and proteinaseK release follow. Residual peptide/adduct chemistry and detailed RNA recovery remain unassembled. RNA is then reverse-transcribed/PCR-amplified, gel-purified and subjected to source Solexa sequencing. The known operations are carried through that reported readout; exact RT/PCR reagents, primers, NGS-size selection and acquired read cycles remain uncovered source items. The mapped RNA lengths22–34nt are not assigned as run-cycle lengths. RT deletions/substitutions are inferred copying signatures, not physical deletion of bases from recovered RNA.

## Sources, ancestry and completion

Actual inaccessible SI originals: https://pmc.ncbi.nlm.nih.gov/articles/instance/2688437/bin/supp_106_24_9613__index.html and https://pmc.ncbi.nlm.nih.gov/articles/instance/2688437/bin/0901997106_0901997106SI.pdf . The failed EuropePMC XML route does not make the main article unavailable: its published HTML was read. Modern CRAC protocols, Sanger primers and later CLASH/HTP recipes are not substitutes for the original Solexa component version.

CLASH's defining Methods explicitly cites this CRAC source for purification/library strategy, supporting a scoped CRAC→CLASH edge. Main CRAC discusses earlier CLIP, RL5 and preadenylated-DNA ligation sources; they remain directly linked follow-ups, not imported recipes. The graph has an unassembled read plan and explicit uncovered SI/source inventory, no finished-publication marker and no absent-information claim.

## Bounded physical-reagent corrections with original SI hold retained

The same published main supports molecular guanidine-HCl and imidazole
contributions. TCA is now a molecular precipitation reagent with a physical
cleanup operation, rather than a selection matrix. RT and PCR supplies expose
aggregate copresent nucleotide/buffer functional classes without asserting
stock packaging, exact doses, enzyme identity or any uninspected Solexa recipe.

Nine focused checks pass. The actual `unreviewed_original_si` item and uncovered
NGS RT/PCR/workup/primer scope remain unchanged. Original SI index/PDF HTTP 404
records are prior availability history; no retry or new access claim was made.
The main remains an available published original, so the hold is specific to
the unresolved SI and modified Solexa components, not to all source evidence.

The Sanger DNA/ddC and DNA–RNA/inverted-ddT inventory remains separate from
the explicitly modified Solexa linkers. No Sanger body, block or size window
is assigned to the NGS route. RNA crosslink-associated copying errors are not
physical RNA mutations/deletions. There is no PAGE_FILE builder, complete-page
claim, source item exclusion or accepted missing-information audit.


## Publication readiness

The private preview now begins with the intact budding yeast route from Figure 1A. It follows UV crosslinking, cell extract, IgG capture and TEV release before the source-described Solexa steps. IgG flow-through has an unresolved fate, and the precursor capture/extraction workup remains partial. The Solexa adapter and PCR states retain unassigned bases until their orders can be verified.

The actual PNAS download and the PMC article's corrected attachment URL were identified and tried. Neither yielded a readable SI body in this pass. Table S5 therefore remains a source requirement for the Solexa oligos, and the detailed procedures are still open. The preview has no sequence-bearing reaction or finished marker. [PNAS supplement](https://www.pnas.org/doi/suppl/10.1073/pnas.0901997106/suppl_file/0901997106si.pdf) · [PMC attachment](https://pmc.ncbi.nlm.nih.gov/articles/instance/2701050/bin/0901997106_0901997106SI.pdf)

## Historical Solexa candidate contact

🟡 Daniela Hahn’s Edinburgh thesis, Table 2.16 and §2.12.11, describes
a CRAC route with the Solexa 5′ DNA–RNA linker, miRCat33 3′ linker and
miRCat33 RT primer. The table attributes the Solexa 5′ linker to Granneman
et al. 2009 and identifies miRCat33 as an IDT linker. The historical RT primer
pairs to the linker’s suffix in the private preview. The selected RNA view
preserves the DNA/RNA boundary, the 5′ inverted ddT of the Solexa linker,
and the 3′ ddC of the miRCat33 linker. These are candidate assignments for
the 2009 workflow. [Hahn thesis, Table 2.16](https://era.ed.ac.uk/server/api/core/bitstreams/afead521-6678-456b-b2ce-4380692542c6/content)

The corrected PMC PDF link still failed to open and the legacy PNAS
Table S5 link redirected to the main article. The historical candidate leaves
the original linker and primer orders, original detailed workup, PCR and
sequencing layout open. The protocol is still disabled. Public sequencing
reads were not sampled.

Wlotzka's Edinburgh thesis oligo table (printed p. 40) gives a 5′
Solexa PCR primer attributed to Granneman et al. 2009 and a
miRCat-to-Solexa PCR primer attributed to personal communication.
Their terminal regions match the candidate copied linkers over 21
and 20 bases, respectively. The preview shows those conditional
contacts. The actual 2009 orders and complete product remain
unresolved pending the named SI.
[Wlotzka thesis, CRAC oligonucleotides](https://era.ed.ac.uk/bitstream/handle/1842/5047/Wlotzka2011.pdf?isAllowed=y&sequence=1#page=53)

## Candidate first-strand linker copy

The 2010 CRAC follow-up's “Cross-linking and analyses of cDNA” methods
name the IDT 5′ Solexa and miRCat-33 linkers and cite the 2009 article for
those choices. This corroborates the candidate linker names. Exact 2009
oligo orders and handling still require the defining supplement, whose
PMC-linked PDF and Europe PMC route did not provide a readable file.
[2010 follow-up methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC2892368/)

The private RT step now carries the historical primer into a selected
first-strand window. It shows the bases first copied from the candidate
miRCat-33 linker upstream of the primer contact while retaining the
original RNA template. This conditional view leaves copied insert extent,
native occupancy and the PCR precursor unresolved. No reads were sampled.

## Candidate ligation-active ends

Figure 1C and the published linker discussion place 3′ dephosphorylation before the first ligation and PNK phosphorylation before the second. The preview labels both single-strand donor and acceptor ends. In the first candidate attachment, the repaired RNA 3′ hydroxyl receives the preadenylated miRCat33 5′ end. In the second, the Solexa candidate linker’s 3′ hydroxyl receives the PNK-installed RNA 5′ phosphate. The inverted ddT remains at the distal end of that linker. These views use the historical candidate orders. Exact Table S5 orders and the original Solexa reaction conditions remain open.

The original reference for preadenylated linker ligation, [Pak and Fire 2007](https://doi.org/10.1126/science.1132839), describes a separate small-RNA library strategy. Its main text supplies no Solexa sequence assignment for CRAC. The associated methods supplement and original CRAC Table S5 remain unresolved. No reads were sampled.

The published Results paragraph describing Figure 1C places guanidine-removing
washes between nickel capture and on-bead phosphatase treatment. The private
graph now follows the bead-bound complexes through the wash and accounts for
the removed liquid separately. The wash formulation is still open. The
current PMC attachment and Europe PMC supplement routes did not yield the SI
body or Table S5 in this pass.

🟢 Figure 2B reports a 2% TEV-eluate analytical sample for RNA extraction and Northern analysis of U3. The private workflow distinguishes that sample from the remaining production TEV fraction.
