# Excision-seq

Defining DOI: https://doi.org/10.1101/gr.174052.114

Bryan et al. (2014), High resolution mapping of modified DNA nucleobases using excision repair enzymes.

## Source scope

🟢 Published open-access PMC4158761 main article (manifest author manuscript=False), Results Development of Excision-seq/Figure1 (text50–62), uracil post-digestion interpretation70, UV branches/Figure4 (78–88), Methods110–122. Source explicitly refers detailed recipes and oligonucleotides to Supplemental Methods. The fetched EuropePMC supplementary ZIP was inspected for original filenames; it contains only eight article figure JPG/GIFs, not that Methods document. This does not establish that the Methods are absent from publication or unreachable elsewhere.

## Two distinct uracil branches

🟢 Predigestion: UDG removes uracil, generating abasic sites; the main text names “T4 endonuclease IV” for gap production. That printed enzyme name is preserved as source wording and not silently substituted with another enzyme or a mechanistic recipe. At sufficiently high modification density, double-stranded fragments can be recovered and converted by end repair, A tailing, adapter ligation and PCR. Positions immediately upstream of mapped5′ read ends report removed uracil (referenceT), rather than sequencing a retained U base.

🟢 Post-digestion: mechanically shear genomic DNA and prepare adapter-ligated molecules before excision. Enzyme treatment interrupts strands containing the modified base; intact strands remain PCR-competent. Broken DNA and excision products are physically still in the tube unless removed by an actual documented workup. Lower sequenced coverage is an amplification-selection effect, not evidence that broken molecules were physically discarded at digestion. One surviving intact strand may still seed amplification. Relative coverage is inversely related to uracil content at fragment scale, not an exact basewise lesion call.

## Other source branches

🟢 For UV products, UVDE cleaves UV-damaged DNA at lesion-associated positions and separate CPD or6-4PP photolyases restore the corresponding damaged bases before ordinary library operations. Those enzyme conditions and lesion-end geometries require Supplemental Methods; the partial graph does not merge this route into uracil cleavage or borrow CPD-seq's later T4endoV/APE1 procedure.

The source sequences libraries on Illumina MiSeq or HiSeq2000. Read length, exact sequencing/adapter polymers, index architecture and reaction conditions remain unassembled in this pass. The main text shows chemical U→abasic→gap classes without fixing genomic coordinates or assuming complete conversion. A source-qualified private graph represents pre/post uracil branches and leaves the full library recipe unresolved. The preview has no finished marker.

## Deferred sources and lineage

The actual published Supplemental Methods original is the primary follow-up target; its attachment identity is not resolved from the current PMC export. Desired adapter/end specifications remain open questions, not fictional unavailable vendor documents. Defining main text cites enzyme predecessors and LM-PCR as context; neither a familiar base-excision enzyme nor similar library ends establishes parent chemistry. No component-specific existing-catalogue parent is accepted from this pass. No second-reader missing-information audit occurred.


## Public-page source-identity hold, 2026-10-30

The actual normal graph still requires `supplemental_methods`, which remains
unaccounted for, as well as a sequencing terminal. This source obligation was
neither excluded nor marked covered by the main article's coarse libraries.
No model code or publication gate changed.

The inspected defining original is the published article
[PMC4158761](https://pmc.ncbi.nlm.nih.gov/articles/PMC4158761/)
([defining DOI](https://doi.org/10.1101/gr.174052.114)),
`gr.174052.114_PMC4158761.xml(.txt)` and its originalFigure1, available in the
article PDF and alternate article-figure ZIP. The actual main version is
CCBY/non-author-manuscript, not a substitute preprint. Results50–62/Figure1
and Methods110–122 were read; the originalFig1JPG was inspected directly.

The main explicitly assigns strains, oligonucleotides and detailed library
recipes to **Supplemental Methods**. The identity of that actual cited
attachment remains unresolved in the local export. The particular downloaded
EuropePMCZIP contains only these article-figure representations:
`1534fig1.jpg`, `1534fig1.gif`, `1534fig2.jpg`, `1534fig2.gif`,
`1534fig3.jpg`, `1534fig3.gif`, `1534fig4.jpg`, `1534fig4.gif`. It is not the
Supplemental Methods. Local mainJATSlink attributes provide the defining
article DOI link but no exact methods attachment URI. This does not establish
that the methods are absent or unavailable elsewhere. No PDF/DOCXattachment
path is guessed, and the article DOI is not reported as a failed known
methods-download URL. Later authorized retrieval must resolve the actual
source-file identity.

The main supports actual predigestion and post-digestion DNA libraries,
including end polishing/adaptor ligation/PCR, sequenced on MiSeq or HiSeq2000.
ActualFig1predigestion also depicts chew-back/fill-in before polishing and
adaptor ligation. Specific enzymes/end states, oligos and reaction/workup
fates still require the named methods original; raw run masks are not
inferred from platform names. The main repeatedly prints “T4endonucleaseIV”,
while the diagram labels “UDG/EndoIV”. That literal name and unresolved
identity are retained. Neither E.coliEndoIV nor T4EndoV is silently substituted,
and no confirmed publication-error conclusion is made.

The physical input U denotes **deoxyuridine in DNA**, not RNA. UDG releases
free uracil nucleobase and leaves abasic DNA; subsequent cleavage/chew-back/
fill-in is not a direct U→Tconversion. In predigestion, the mapped referenceT
immediately upstream of a readstart represents the former uracil site; it is
not a retainedUbase in the sequence read. Post-digestion coverage reflects
relative survival/amplification: broken strands remain physical material
even when unable to seed the represented PCR. Species/sample and pre/post
preparations, rather than a fictitious universal allocation, remain open
where their detailed source identity is unresolved.

The bounded preflight ran the mandatory bundle scraper
(`/tmp/unlinked-excision9-scraper.log`), inspected actual source/figure/ZIP
identities and confirmed the actual normal gate failure. Zero oligo hits
is not an absence conclusion. Two existing source-boundary/no-marker checks
passed; chemistry8unresolved/0contradictory. No new original was fetched, and
tests/builds were not repeated for this documentation-only adjudication.


## Publication readiness

The final publisher PDF identifies the [official Supplemental Material landing page](https://genome.cshlp.org/content/suppl/2014/07/14/gr.174052.114.DC1). The linked page did not return a readable methods body in this pass. The local figure archive still contains only figures. The methods attachment itself, its strain and oligo table, and the precise enzymes and reaction conditions remain open.

The preview shows the deoxyuridine-containing illustrative DNA duplex printed in Figure 1B at the post-digestion adapter-preparation step, with unknown adapters. It now uses separate budding yeast DNA inputs for the pre- and post-digestion preparations and designates both documented libraries for sequencing. Per-library platform, read layout and primer/index geometry remain unresolved. The source's spelling of the gap-cleavage enzyme remains visible pending the Supplement.

## Library preparation shown in Figure 1

The predigestion view now shows end repair, opposing 3′ dA overhangs and
ligation before the library PCR boundary, in the order printed in Figure 1A.
The post-digestion view shows polishing and adapter ligation before excision
as in Figure 1B. Its polishing view depicts an internal paired interval,
with termini and ligation contacts open. The adapter stocks and PCR
inventory remain unresolved in both branches.

The final publisher PDF identifies the original Supplemental Material landing
page. A fresh request to that page and the full-article supplement references
returned inaccessible responses. The attached Supplemental Methods remain
unread and the publication gate still holds the protocol. [Publisher supplemental landing page](https://genome.cshlp.org/content/suppl/2014/07/14/gr.174052.114.DC1)

## Strand continuity in the Figure 1 examples

Figure 1A shows the selected interval after excision with three
consecutive A bases on one strand and one surviving opposite T at
their center. The model pairs these printed bases and keeps other
released material in the digest. The following end-preparation
boundary still carries unresolved chemistry outside that interval.

In Figure 1B, the original shows one adapter-bearing strand with
five uninterrupted genomic bases after excision. The model follows
that printed strand and shows its conditional duplex copy after
amplification. The interrupted opposite strand and released
molecules remain co-present. The original methods supplement
still had no readable body through the publisher landing page.
Exact enzymes, termini and occupied amplification/sequence primer
sites remain open. No reads were sampled.
[Published Figure 1 and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4158761/)


## Adapter stocks in the yeast uracil branches

Figure 1A shows the predigestion substrate with 3′ dA tails. A complementary
3′ dT adapter could pair at these ends. The adapter stock and its terminal
chemistry remain unassigned. Figure 1B documents adapter addition after
polishing in the post-digestion route and leaves the ligation-ready termini
open. The study deposit confirms the yeast pre- and post-digestion samples
GSM1243342 and GSM1243343. Their linked sample pages were inaccessible during
this pass. The published Supplemental Methods remain the procedural source
for these assignments. No sequencing reads were sampled.
[Defining article, Figure 1 and Methods](https://doi.org/10.1101/gr.174052.114)
[Study series GSE51361](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE51361)

The post-digestion branch now shows the same paired genomic interval
from the published Figure 1B example before and after adapter ligation.
This tracks the illustrated uracil-containing DNA through library
preparation while leaving termini and adapter contacts open.
[Published Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4158761/#F1)


The ENA run report for SRP031833 identifies both selected yeast uracil
libraries as single-end. The predigestion example, GSM1243342/SRR1015389,
is listed as Genome Analyzer II in the archive, whereas the article
generally lists MiSeq and HiSeq 2000. The post-digestion example,
GSM1243343/SRR1015390, is listed as MiSeq. The schematic uses these
sample-specific records. Actual read lengths and primer sites remain open.
The Supplemental Methods are still needed before sequence data can be sampled.
[Study deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE51361) ·
[ENA run report](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRP031833&result=read_run&fields=run_accession,experiment_title,library_layout,instrument_model)

## PCR in the selected yeast preparations

Figure 1A places PCR after ligation in the predigestion route. Figure 1B
places PCR after digestion and depicts the intact strand as the amplifiable
template. Both steps now identify the incoming template and the functional
PCR reagent roles. Exact primer identities, contacts and any associated
workup are still open. The final article's Methods direct the reader to
Supplemental Methods for these details. The publisher's linked supplement
failed to load, and the PMC archive supplement bundle contains figure
assets. This leaves the publication source requirement unresolved.
[Published article, Figure 1 and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4158761/#F1) ·
[Publisher Supplemental Material locator](https://genome.cshlp.org/content/suppl/2014/07/14/gr.174052.114.DC1)

The post-digestion graph now keeps the genomic backbone present after
uracil base excision and shows its interruption in a separate
endonuclease step. The intermediate tracks adapter-bearing DNA with
abasic positions and released uracil. Figure 1B provides the route order,
and the defining uracil Results provide the reference order of enzyme action. The post-digestion stock and timing remain unresolved. The exact
published supplement and the selected GEO and SRA run pages did not
yield new source detail in this pass. No reads were sampled.

Figure 1A shows the retained A:T interval after polishing and again
between the adapter symbols. The predigestion schematic carries that
illustrated interval through end preparation and into the adapted
duplex. The local example leaves genomic fragment length, adapter
orders and junction chemistry unresolved. The publisher's Supplemental
Material landing page was still inaccessible, and the archived PMC
supplement bundle contains only figure assets. No reads were sampled.
[Published Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4158761/#F1) ·
[Supplemental Material](https://genome.cshlp.org/content/suppl/2014/07/14/gr.174052.114.DC1)

The verified first-author dissertation describes separate adapter pairs
for yeast predigestion and post-digestion libraries in Chapter 2. Table
2.2 prints the orders and identifies the phosphorothioate bond. The
preview shows each pair's computed contact and terminal T, and lists
the PCR primers named for each branch. The link between those orders
and the exact published samples remains open. [Bryan dissertation, printed pp. 36–41](https://digitalcollections.cuanschutz.edu/works/publication-dissertation/qspj9-4z387)
