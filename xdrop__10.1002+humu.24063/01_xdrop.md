# Xdrop: Targeted sequencing of long DNA molecules from low input samples using droplet sorting

Defining DOI: https://doi.org/10.1002/humu.24063

## Identity, source scope and novelty

🟢 Madsen et al., Human Mutation41:1671–1679 (2020), DOI10.1002/humu.24063. Published, non-author-manuscript PMC7496172 article. Read Methods2.1,2.5–2.11 and Results3.2/3.4. SupplementHUMU-41-1671-s002 was screened for its breakpoint table and validation-sequence context; it was not comprehensively chemistry-reviewed. Mandatory scraper hits were checked in the canonical articlePDF and original renderedp1672, including complete TP53 oligos that PDF columns interleave. The interrupted XML was adopted by revalidation with an empty manifestURL, so it is used only for orientation; it is not the URL-qualified source authority. The canonical publishedPDF has recordedURL/MD5. Transcription tests check the PDF fragments separately; the rendered original establishes their ordering.

The model chooses TP53 in Jurkat cells. Its short PCR amplicon identifies a droplet carrying longer genomic DNA; the amplicon is neither a library insert replacement nor an adapter appended to that genomic molecule. Separate long-template and detector-product populations are explicit. Their survival is source-described qualitatively, not a computed amplification yield or guaranteed intact size.

## Source-positive workflow

🟢 About4ng genomicDNA enters the TP53 double-emulsion PCR branch. Source primers are `GGTGTGATGGGATGGATAAA` and `CCCTGCATTTCTTTTGTTTG`. The source dPCR mix is Samplix2×; after94°C2min, perform40cycles94°C3s/60°C30s. The model does not assign the complete genomic binding sites.

🟢 TP53 uses a DNA-intercalating DropletStain afterPCR. This differs from the HPV18 hydrolysis-probe branch; the model does not mix that probe with TP53. FACS enriches fluorescent double-emulsion droplets. All their carried DNA remains, including short detector products and unassigned co-encapsulated material. Positive gating is not perfect molecular target specificity.

🟢 Coalesce collected droplets with20µl PicoBreak, mix/centrifuge and transfer3–10µl aqueousphase into droplet MDA. The published Results explicitly identifies Phi29; Methods describes a supplied Samplix mixture, whose complete formulation is unassembled. Incubate30°C16h then65°C10min. Coalesce again and transfer about6µl into the second droplet-MDA round. Coalesce after that round too. The graph retains aliquot remainders with unresolved fates and does not assume that MDA selectively erases or cannot amplify detector-derived DNA.

## Sequencing boundary

🟢 TP53 material was used for a5kb SMRTbellTemplatePrepKit1.0 library from1µg enrichedDNA, sequenced on PacBioRSII with C4 chemistry/P6polymerase and240min movie. CCS computation follows sequencing; it does not physically ligate fragments or preserve their input modifications. The graph follows the selected enriched DNA into the kit input. The separate topology reference leaves exact adapter and end geometry open.

Separate source HPV18 routes use PacBio, Eurofins Illumina2×150, or ONT SQK-RAD003/MIN106R9.4; these are not interleaved into the TP53 recipe. Superseded preprint10.1101/409086 was not used.

## Deferrals and lineage

Full dMDA formulation, detector-template geometry, physical partition occupancy, complete supplement inspection and original SMRTbell1.0 instructions remain unresolved. Available-but-unread originals are not called inaccessible or absent. No two-reader absence audit has occurred. Source supports general droplet-PCR sorting followed by dMDA; comparisons to Cas9 enrichment do not establish reagent or construct inheritance, so no Cas9-family constructor is imported.

## Completion

Bounded original-source pass only. Catalogue remains notes. Private partial graphs retain explicit uncovered source inventory and unresolved terminal handoffs; passing structural/local checks does not complete source review. No two-reader missing-information pass has been performed.

## Bounded publication review, 30 October 2026

The canonical published article PDF (manifest URL and MD5 recorded above), Methods2.8–2.9, text335–435 was re-read. Mandatory bundle oligo scraping was repeated. This pass used one original, with no fresh oligo claim or reliance on the orphan XML as source authority. The actual TP53/Jurkat branch is distinct from HPV18/HeLa: 1 µg enriched TP53 DNA produces a source-described 5 kb SMRTbell1.0 library, sequenced on one SMRTcell/PacBioRSII/C4/P6 with a 240 min movie. These are positive source facts, not reconstruction of the kit's exact molecules.

The existing ten-step model still stops at enriched amplified DNA and retains required `unassembled_source`. Its broad remaining input/library/strand scope is not accounted for by attaching a sequencing label to that intermediate. Actual source-positive kit preparation, transfer/stock/QC/loading fates, full supplied dMDA functional inventory and final adapter topology/primer landing remain unassembled. Unknown manufacturer-guide identity/revision is an open source target, not an invented unavailable disclosure document. The real source names SMRTbellTemplatePrepKit1.0 and delegates its preparation to manufacturer instructions; no modern kit recipe is substituted.

The source 3–10 µl first-dMDA input, about 6 µl second-round transfer, 30°C16h/65°C10min conditions and 20 µl PicoBreak releases remain qualified to the selected branch. Detector-PCR products and long genomic material remain physically distinct carried populations; sorting/MDA does not establish purity or erase the detector products. No source absence, unavailable chemistry detail or full linked-source/absence review is claimed. The model/page remain private while this bounded source/model hold is recorded.

## SMRTbell 1.0 library topology for the Jurkat route

The [published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC7496172/) (§2.9) reports the preparation of a nominal 5 kb SMRTbell library from 1 µg enriched Jurkat DNA. The [manufacturer’s kit 1.0 insert](https://www.pacb.com/wp-content/uploads/2015/09/Insert-SMRTbell-Template-Prep-Kit-1.0.pdf), PN 100-222-300 rev. 02, identifies the blunt adapter (PN 100-348-100), end repair, ligase and exonuclease components. The [contemporary PacBio guide](https://www.pacb.com/wp-content/uploads/2015/09/Guide-Pacific-Biosciences-Template-Preparation-and-Sequencing.pdf#page=24) describes end repair and blunt ligation of pre-annealed hairpins (printed pp. 21–23, figs. 9–10). This supports a kit-family topology. The 5 kb checklist and exact revision applied by the authors remain open.

🟡 A representative doubly ligated library molecule has one continuous backbone traversing one insert strand, the first hairpin, the reciprocal insert strand and the second hairpin. The private page shows this ordered circle alongside the study’s enrichment workflow. The hairpin sequence, sequencing primer, loading handoff and precise size-selection conditions remain unresolved for the study. The topology projection is limited to the reported Jurkat library.

## TP53 detector contact on the reference

The bounded recheck used the published article's Methods 2.1, 2.5–2.9 and Results 3.5, the published supplemental breakpoint and validation-sequence context, and the versioned human TP53 RefSeqGene record. The mandatory scraper was rerun on the local bundle. The two printed detector primers match opposite strands uniquely within NG_017013.2 and delimit a 162-base reference amplicon on the reverse orientation of inclusive coordinates 16612–16773. This reference interval supports the reported intron 4 detector. The model leaves the actual Jurkat fragment and haplotype unassigned and does not infer a 162-base sequencing insert. [Defining article](https://pmc.ncbi.nlm.nih.gov/articles/PMC7496172/), [TP53 RefSeqGene](https://www.ncbi.nlm.nih.gov/nuccore/NG_017013.2)

```
{{scene: chem.detector_reference()}}
```

Coalescence and aliquot transfer now carry the known long-template and short-detector population roles into droplet MDA. The source lists sequencing data under PRJNA596918, but the contact check used only the public reference record. No study reads were sampled. The study's exact SMRTbell 5 kb kit procedure revision and sequencing primer geometry still require original-source review. [Study BioProject](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA596918)

## Enriched DNA allocation to library preparation

The published Methods §2.9 reports a 1 µg contribution of enriched Jurkat
DNA for its nominal 5 kb SMRTbell Template Prep Kit 1.0 library. The
private graph now allocates that input from the final recovered aqueous
dMDA preparation and keeps the untransferred stock separate. Both branches
preserve the possible co-carried DNA species. The study's exact library
construction and loading steps remain open.

## Jurkat SMRTbell end preparation and purification

The private Jurkat workflow now connects the selected enriched DNA to
the Kit 1.0 DNA damage repair, end repair, blunt hairpin ligation, exposed-end exonuclease
treatment and bead cleanup. The closed-template topology is carried through
these steps with a distinct physical cleanup reject. The manufacturer guide
and insert support these operations at kit-family scope. The historical 5 kb
checklist is named in PacBio's training material but remains unread. Its
study-specific fragmentation, adapter sequences, primer and loading details
remain unresolved. No public sequencing reads were sampled.
[PacBio template preparation guide, pp. 17–24](https://www.pacb.com/wp-content/uploads/2015/09/Guide-Pacific-Biosciences-Template-Preparation-and-Sequencing.pdf) ·
[Kit 1.0 insert, rev. 02](https://www.pacb.com/wp-content/uploads/2015/09/Insert-SMRTbell-Template-Prep-Kit-1.0.pdf)

## Jurkat library acquisition

The private graph designates the recovered SMRTbell preparation for
the sequencing acquisition reported in Methods §2.9. The Jurkat library
ran on one RS II SMRT Cell with C4 chemistry, P6 polymerase and a
240-minute movie. CCS was computed from the resulting data. The exact
loading preparation and sequencing primer contact remain open.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC7496172/)

The PacBio template-preparation training guide separates sequencing
primer annealing from polymerase binding. The Jurkat private graph
shows those guide-reference steps after closed-template recovery,
using the P6 polymerase named in the published Methods. The exact
5 kb checklist, primer order, occupied contact and loading parameters
remain open.
[PacBio template-preparation guide](https://www.pacb.com/wp-content/uploads/2014/04/TemplatePreparation.pdf)

## Source follow-up

The article’s Methods 2.9 reports one RS II SMRT Cell with C4 chemistry and P6 polymerase for the nominal 5 kb Jurkat TP53 library. The graph follows the selected loading contribution into that run separately from any untransferred material. Exact loading conditions and primer contact remain open. CCS is a computational read product.

The matched SRR10744030 archive stores variable-length consensus reads from the source file `ps_153_4_ccs.fastq`. Methods §2.14 and Figure 3b use aligned reads spanning both NG_017013.2 positions 16557 and 17606 to place the two substitutions on different alleles. The short detector selects droplets, while these phasing calls come from consensus reads of the longer SMRTbell inserts. The manufacturer’s legacy documentation lists the exact titled 5 kb checklist under Customer Portal or SampleNet. Its source revision and contents remain open. [Published Methods and Figure 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC7496172/) · [Selected archive](https://www.ncbi.nlm.nih.gov/sra/SRR10744030) · [PacBio checklist listing](https://www.pacb.com/wp-content/uploads/2014/04/TemplatePreparation.pdf#page=40)

The period PacBio end-repair diagram places T4 DNA polymerase polishing and T4 PNK phosphorylation before blunt-adapter ligation. The selected kit-family candidate therefore shows a 5′ phosphate on each end of the polished duplex. This is the period reference geometry, with the exact native 5 kb procedure and loading contact open. [PacBio template preparation, slide 8](https://www.pacb.com/wp-content/uploads/2014/04/TemplatePreparation.pdf#page=8)

## Publication review (2026-12-20)

The `unassembled_source` hold is discharged as follows. Methods §2.9 names
SMRTbell Template Prep Kit 1.0 and an RS II run with C4 chemistry and the
P6 polymerase. The Kit 1.0 insert and the 2015 template guide (already
reviewed) give damage repair, end repair, blunt hairpin ligation and the
exonuclease cleanup. Under the 2026-12-20 rule for standard vendor
chemistry, both caps are now drawn as the standard 45-base SMRTbell
hairpin (`lib/pacbio.py`), 🟡 inferred, with the kit named. The ligation
product is a closed `Dumbbell` with resolved seams, and the sequencing plan
follows its polymerase circuit. No exact 5 kb checklist revision is needed.
The RS II sequencing primer is not printed; it anneals in a hairpin loop.
The Samplix dMDA mixture is a proprietary amplification reagent that adds
no sequence to the library, so its formulation stays open without
affecting the drawn molecules.

The long Jurkat molecule is now drawn with the two TP53 detector primer
sites (🟢 published primers). A positive droplet requires both primers to
pair with the template. The flanks and the interval between the sites
remain placeholders.
