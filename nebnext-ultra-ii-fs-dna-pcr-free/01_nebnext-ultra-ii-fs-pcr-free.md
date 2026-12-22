# NEBNext Ultra II FS DNA PCR-free

The native graph selects **100–500ng input,350bp target** in E7430/E7435 manual **v2.0_6/25**. The manifest identifies the official manual (md5 `68b1e931bd9880aa6e5e615158add33e`). September 2025 v3.0 is a documented revision of the companion oligo manual. The June 2025 E7430/E7435 instruction manual defines this workflow. Two originals were inspected in this capped pass, with the mandatory bundle primer scraper.

🟢 FS enzymes/buffer/DTT act at37°C10min then65°C30min for350bp; the450bp alternative uses37°C8min. The source coupled reaction fragments, end-prepares and produces3′A substrate. Separate displayed transformations preserve the known chemistry without assigning a particular hold exclusively to one enzyme action. Native5′ chemistry is unassigned.

🟢 Full-length UDI-UMI adapters named E7395/E7874/E7876/E7878 are ligated20°C15min. The selected high-input recovery adds40µl0.1XTE then50µl beads, discards supernatant, performs two ethanol washes, elutes102µl and transfers100µl. The selected350bp selection then adds65µl beads, discards supernatant/washes, elutes22µl and transfers20µl. The450bp58µl alternative and50–99ng route remain separate. There is no preparation PCR.

Figure 1 of the June 2025 preparation manual reports that the surviving
single-stranded adapter arms slow migration on a Bioanalyzer. The apparent
size overestimates the actual fragment size. The graph therefore keeps the
nominal 350 bp insert target separate from the assay result.

🟢 Primary-manual Figures 1 and 2 explicitly retain single-strand adapter regions. The physical endpoint is forked DNA. The drawing pairs the genomic core and the local dA/dT contact while retaining the unpaired arms. The companion sources support the relative i5 and i7–UMI windows on both strands. Native stem extent, exact offsets and terminal bases remain open. Other ligation products have unresolved actual recovery. Analytical qPCR does not physically eliminate them.

🟢 The **2025 PCR-free kit manual itself**, p. 1 “Adaptor trimming sequences,” prints the 33-base Read 1 and Read 2 read-through motifs. The 2026 adaptor manual prints the same read-through references. 🟡 The regional product view uses the internal 32 bases from each motif. For each strand read 5′→3′, the Read 2 interval is shown as its reverse complement before the insert and the Read 1 interval follows the insert. The leading A of each motif is omitted from this view because its physical assignment at the insert–adaptor seam remains open. This anchors local sequences while leaving stem extent, interval offsets and physical ends open.

🟢 A second, later original is the E7395/E7874/E7876/E7878 companion manual **v4.0_6/26**, md5 `e4e93f8126d2daa1d370111b4e8aa10c`: its overview describes TA-compatible adapters,12baseUMI and8baseUDI; its sequencing table specifies Index1=20withUMI/8without, Index2=8, user-defined biological reads. These are explicitly **2026 reference facts**, not proof of2025 lot identity, native widths, positions or acquired cycles. Its printed revision history records the removal of an inaccurate adaptor sequence under version 3.0 dated September 2025. That entry belongs to the **adaptor** manual’s history. It provides no validated native replacement or evidence of a matching PCR-free kit revision.

🔴 Selected historical adapter-lot original, exact native fork/stem, terminal sequences and identifier offsets remain deferred. The source-known logical UMI/index identities survive in the physical fork scene. No full duplex shell is generated for sequencing-primer landing, and no acquired run is assigned. Historical source-review status and absence gate are unchanged.

The 2026-12-03 recheck used these two original manuals and the defining bundle scraper. Historical native adaptor-lot identity and the old complete sequence remain open. No public sequencing reads were analyzed.

The archived web index of the [NEB E7395/E7874/E7876/E7878 companion manual, v3.0 September 2025](https://www.neb.cn/-/media/nebus/files/manuals/manuale7395_e7874_e7876_e7878.pdf?hash=9B29747B4443A84D5C19D042768ED9C9&rev=47659a4f817e482bbfcd8a515a1aee2c#page=4) provides the printed cover, workflow, trimming motifs, index tables, run table and revision history. The same URL currently delivers the June 2026 PDF when downloaded. The September 2025 workflow confirms the single-base TA contact and the same reference index cycles as the later guide. Its revision history records the withdrawal of an inaccurate adaptor sequence and identifies the validated order as proprietary. The diagram carries the supported dT:dA contacts without restoring that retired printed sequence.

### Read-through intervals on the regional forked product

The 2025 manual’s trimming references now appear on opposite sides of
the insert in both strands together with the local
dA/dT junctions. The Read 2 tract is shown as its reverse complement.
The view remains inferred. Unknown offsets preserve the distinction
between the trimming windows and the site of ligation, and the arms retain the source-supported forked geometry. The omitted leading
A, stem extent and offsets of the index and UMI windows remain open.

### Adapter topology and sequencing reference

Figure 1 of the June 2026 adaptor manual places BC2 toward the 5′
platform arm and BC1 beside the UMI toward the 3′ platform arm of each
drawn strand. The sequencing table assigns 8 bases to Index 2 (i5)
and either 8 or 20 to Index 1 (i7), depending on whether the 12-base
UMI is acquired. The 8-cycle index-only option and the Index 1
compound read support the i7-first interpretation in UMI mode.
The open diagram uses this regional architecture on both strands.
The actual oligo orders, junction offsets, plate member and executed
read cycles remain open.
[NEB companion adaptor guide](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7395_e7874_e7876_e7878.pdf)

NEB’s February 2021 Version 2.0 Set 1 manual lists the same E7395S/L
catalogue number. Its p. 2 workflow and p. 9 run table specify an 11-base
UMI and 19 Index 1 cycles with UMI. The 12-base diagram represents the
later design documented by the September 2025 and June 2026 combined
manuals. The catalogue number alone leaves the historical design and lot
unassigned.
[NEB E7395 Set 1 manual v2.0 February 2021](https://www.neb.com/-/media/nebus/files/manuals/manuale7395.pdf?hash=B328BE928B97FEEC309B4587B73AFE99&rev=6a15de3371b844ba88f1147b9e340b32)

NEB places the 12-base UMI 3′ of i7 for these catalogue sets.
[NEB UMI position FAQ](https://www.neb.com/en/faqs/how-long-are-the-umis-and-where-are-they-on-the-adaptors)

### E7395 well A1 and historical PCR-free geometry

The February 2021 E7395 table and June 2026 Set 1 Table 3.1 both list the expected A1 i7 read as `TTACCGAC`. They give `CGAATACG` for the forward-strand i5 workflow and `CGTATTCG` for the reverse-complement workflow. These are expected index reads for a vendor-defined example well. The physical strand register, complete adapter orders and actual acquisition conditions remain open.

NEB’s 2022 issue of *Cohesive Ends* explicitly pairs the E7430/E7435 PCR-free workflow with the E7395 adapter diagram showing an 11-base UMI. It ties the earlier UMI width to the PCR-free branch. The current diagram’s 12-base window follows the later companion manual. [NEB PCR-free product diagram, 2022, p. 13](https://www.neb.com/en-ca/-/media/nebca/files/cohesiveends_issue_ii_2022.pdf?rev=cbb9fb21af07499fbe3e4143f7955301&sc_lang=en-ca#page=13)

NEB’s sequencing-primer FAQ specifies TruSeq HT compatibility for the four
UDI–UMI DNA adapter sets. Some older Illumina single-read flow cells need
the separately supplied dual-index sequencing primer box to acquire both
indices. The exact occupied primer sites and complete physical ends remain
open. [NEB sequencing-primer guidance](https://www.neb.com/faqs/do-i-need-to-spike-in-custom-sequencing-primersith-nebnext-multiplex-oligos-for-illumina-when-sequencing-libraries-made-wunique-dual-index-umi-adaptors-dna-set-1-on-the-illumina-platforms)

The E7430 product page’s coverage benchmark reports 250 ng NA19240 DNA
input, NovaSeq 6000 S4 v1.5 paired-end 2 × 150 acquisition and downstream
fastp trimming. The separate 350 bp size-selection comparison in Figure 1A
reports yield. Both experiments leave the adapter lot open. The product page
gives no matching public raw run for the generic preparation in the diagram.
[NEB E7430 product data, Figs. 1–2](https://www.neb.com/en/products/e7430-nebnext-ultra-ii-fs-dna-pcr-free-library-prep-kit-for-illumina)

### Partial template contacts

The two trim references in the June 2025 manual use the same bases as
Illumina’s TruSeq CD recommendations. Leaving the leading A at its
unresolved junction, the reverse complement of the Read 2 trim tract
matches the first 32 bases of the standard Read 1 primer. In the
displayed 5′→3′ orientation, the complementary cluster copy would carry
that template contact. The Read 1 trim tract is complementary to the
middle 32 bases of the standard Read 2 primer. Both candidate 3′ primer
positions remain outside the represented tracts, as does the 5′ base
of the Read 2 primer. Illumina explicitly assigns the leading A to
A-tailing in its own TruSeq adapter. The local NEB dA:dT contact is
consistent with this explanation. The unassigned NEB offset and
terminal oligo sequences leave the complete native primer contacts open.
[Illumina TruSeq CD adapter and trimming references](https://support-docs.illumina.com/SHARE/AdapterSequences/Content/CDIndexes.htm)

## Standard adapter arms (2026-12-20)

Under the 2026-12-20 standard-chemistry rule, the forked library's outer arms are drawn as the
standard Illumina TruSeq-style full-length UDI adapter: P5 (`{{= illumina.P5 }}`), i5, the
Read 1 site ending in the ligating dT, the insert, the Read 2 arm, i7, the 12-base UMI and the
P7 complement. 🟡 NEB does not print the complete UDI–UMI adapter strands, so these arms are
inferred; NEB's published trim strings match the drawn read-through tracts. Request #225 (E7395
v1 specification) was withdrawn.

## Adapter stem and remaining vendor limits (2026-12-20)

🟡 Under the 2026-12-20 standard-chemistry rule the model draws the UDI–UMI adapter as the
standard Illumina TruSeq-style full-length adapter, inferred: P5–i5–Read 1 arm ending in the
ligating dT, and Read 2 arm–i7–UMI–P7 on the other strand. The ligation-ready adapter view now
shows the standard 12-base TruSeq stem (`{{= illumina.STEM_COMPLEMENT }}` on the Read 1 arm,
paired with `{{= illumina.STEM }}`) instead of a placeholder stem. These arms contain NEB's
printed trim strings, so the earlier statements above that stem extent, offsets and terminal
bases are open describe the vendor disclosure, not the drawing. What NEB does not print is the
complete physical strand order of its UDI–UMI adapters; the i5/i7 bases depend on the selected
well (none is selected for this generic preparation) and the UMI is random. The E7630 qPCR
primer orders are also not printed, so the analytical qPCR contacts stay undrawn.
