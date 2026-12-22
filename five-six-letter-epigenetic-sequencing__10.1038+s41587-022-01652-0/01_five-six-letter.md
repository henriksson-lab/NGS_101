# Five- and six-letter epigenetic sequencing

Defining publication: [Simultaneous sequencing of genetic and epigenetic bases in DNA](https://doi.org/10.1038/s41587-022-01652-0), 2023.

One protocol entry contains two source preparation branches. The private partial model selects80ng genomic DNA. The published main article121/123/185–195/203 and published SI (original Fig7 p8 control, captions and Tables1–3 identities) were inspected. Two originals were counted before opening; the source investigation is closed. Mandatory primer-scraper pointers were checked against the actual main orderings. Superseded preprints, comparator protocols and other originals are not authority for this model. Full linked-source/missing-information review remains unfinished.

🟢 Sonicated genetic DNA receives hairpins, then a linked unmodified copy before methylation protection and APOBEC conversion. Comparison of original and copied strands provides genetic/epigenetic information. Six-letter sequencing adds early5hmC glucosylation and DNMT5 methylation copying; it is a branch of this preparation, not another standalone entry. This is distinct from MASD-seq linking original Watson/Crick strands and overwriting sample CpG methylation. No MASD constructor is imported.

🟢 Source controls include unmethylated pUC19, methylated lambda and a synthetic5hmC duplex (SI Fig7 original inspected; green5hmC and gray CpG annotations are meaningful). The selected model starts with the source ground-truth spike stock; composition and component ratios for an individual library are unassigned. It does not assert that every library receives all three controls. Study DNA is not subjected to the lambda control's M.SssI methylation recipe.

🟢 The selected80ng gDNA is sonicated to approximately250bp; cfDNA preserves its native profile. Add1µl spike at0.5ng/µl for>=80ng input. The lower-input spike stock is a separate branch. End preparation uses3.5µl EndPrep buffer and1.5µl enzyme mix (NEB E7647),20°C30min then65°C30min. Detailed historical enzyme formulation and resulting substrate ends remain unassembled.

🟢 Adapter1 ordering (all C are5mC; U denotes deoxyuridine):

```
ATGACGATGCGTTCGAGCATCGUCAUT
```

No5′phosphate is invented. The candidate local hairpin fold is computed from the whole ordering and marked inferred. The shared Scene checks complementary fixed stem arms and shows the terminal3′T interface. Both U residues lie in the paired arm, not the loop. Accordingly the model does not reuse a generic USER-loop-opening recipe. Exact post-USER strand paths, released fragments and genomic junction/new-end geometry remain unassembled; chemical cleavage does not itself physically remove fragments.

🟢 Add3.75µl adapter1,0.5µl ligation enhancer and15µl ligation master mix E7647,20°C15min. SPRI, elute23.75µl. Add3µl10×rCutSmart and3.25µl USER,37°C30min. SPRI, elute12µl. Add2µl each10×NEB buffer4,10mM-each dNTPs,Klenow exo-minus and T4PNK,37°C30min. The source3′end-copying relation is retained as unassembled; no external primer stock or fabricated intramolecular primer port is added.

🟢 Six-letter branch adds2.5µl UDP-glucose and1µl T4BGT in that same PNK/Klenow reaction, before methylation copying. Both branches then heat95°C2min and cool−0.1°C/s to reanneal.

🟢 Adapter2 is a ready Y-adapter stock with whole orderings:

```
ACACTCTTTCCCTACACGACGCTCTTCCGATC*T
GATCGGAAGAGCACACGTCTGAACTCCAGTCA
```

All C are5mC; the top terminal phosphorothioate is retained, and source5′phosphorylation remains unassigned. The computed local terminal stem and3′T interface are checked with Scene. This establishes only adapter local compatibility; exact substrate ends and complete sealed products remain unassembled. Add2.5µl TOTAL ready adapter stock,0.5µl enhancer,15µl ligation mix and12µl water,20°C15min. Do not add2.5µl of each free strand or a second adapter stock. SPRI follows; five-letter eluate is30µl.

🟢 Six-letter branch then uses15µl DNA,3.95µl water,0.75µl100mMATP,1.5µl100mMMgCl2,0.4µlSAM,6µl5×DNMT buffer (250mMTris8/10mMDTT) and2.4µlDNMT5,37°C3h. DNMT5 occurs after adapter2 ligation, not before. Post-DNMT5 transfer/cleanup bookkeeping into the30µl protection input is unassembled. The model inserts no invented SPRI or perfect enzyme clearance.

🟢 Both branches protect30µl DNA with10µl TET2 fivefold supplement stock (10mMαKG/0.25MTris8/10mMATP),1µl UDP-glucose,1µl T4BGT,1µl100mMDTT and2µlTET2. Add5µl fresh1:1250 dilution of500mMFeSO4 and incubate37°C60min. The literal iron stock/dilution is preserved. This protection-stage BGT/UDP-glucose is a fresh source addition, distinct from the six-letter early reaction.

🟢 SPRI/elute31µl. Add12.75µlwater,17.5µl4×APOBEC buffer (200mMBisTris6.1/0.4%Tween stock),1.75µl100mMATP,3.5µl100mMMgCl2,2µlAPOBEC-A3A and2.5µlUvrD,37°C1.5h. SPRI/elute20µl. Protected cytosine derivatives and residual unprocessed substrate coexist with C-to-U products; no conversion yield is assumed. Chemical U is distinct from PCR-reported T.

🟢 PCR uses20µlDNA,5µlAbclonal UDI primer pair RK21624SetA and25µl2×KAPA HiFi Uracil+ KK2802. The two primer components come from one supplied5µl pair stock; their exact historical orderings and selected indexes are unassembled. Programme98°C30s, then6cycles98°C10s/62°C30s/65°C60s, then65°C5min for80nggDNA. The10ng and2ng cfDNA routes use7 and8cycles respectively and are not imposed on the selected genomic route. SPRI/elute15µl10mMTris8; TapeStationD5000 aliquot remains separate from production.

🟢 Dilute1.2–1.8nM; add8%PhiX to converted libraries. NovaSeqS4 run alternatives are111/8/8/111 or151/8/8/151; the selected run remains unassigned. Source R1 is P7-primed original, R2 P5-primed copy. Full molecular primer/cycle geometry remains unassembled. Computational N masking or filtering does not physically remove DNA.

Remaining work is source-qualified assembly of USER/copy/junctions, historical Abclonal primer orderings and six-letter DNMT5 transfer bookkeeping. SI Tables1–3 are results/fragment statistics in the inspected scope, not substitute primer recipes. Unreviewed historical kits and linked predecessor methods are deferred reading, not evidence that information is absent. MASD's source-documented adaptation can be curated as a scoped ancestry edge separately; matching adapter handles never authorizes shared constructor inheritance.


### Index PCR on the converted Y-armed library

🟢 The published five- and six-letter routes use ABclonal RK21624 Set A. Section 6 of the vendor guide N16F09v6.0 gives both primer families with eight-base index windows. The study-selected members remain unassigned.

🟡 On the modeled Y-armed precursor, the 33-base i5 foot matches the entire printed Y top strand. The reverse complement of the printed Y bottom matches bases 2–33 of the 34-base i7 foot. This supports an i7-side region assignment. The completed junction and full i7 landing remain open, including the terminal base at the extension end. The deaminated original, linked copy and residual species remain explicit unresolved classes.

[Published article](https://doi.org/10.1038/s41587-022-01652-0) · [ABclonal guide N16F09v6.0, section 6](https://abclonal-us.oss-us-east-1.aliyuncs.com/abclonal/Datasheet/NGS/RK21624.pdf)

### Genomic sample and sequencing loading

The selected 80 ng input comes from Coriell NA12878 genomic DNA,
identified under *Methods, Samples*. The *Sequencing* section specifies
physical addition of the PhiX control after dilution of converted
libraries. The graph now shows the two separate inputs to that pool
and records acquisition of both insert reads and both eight-cycle
index reads. The published 111- and 151-base insert-read alternatives
remain unassigned to the selected library. Exact read-primer landing
and sample-index members remain open.
[Published article, Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10567558/)

## Local original and copy geometry

The same selected original and newly copied DNA interval is shown as a
duplex after synthesis, as unpaired intervals after denaturation, and as
a duplex again after reannealing. The local view carries the paired
interior into the second adapter operation. The hairpin connection,
outer ends, and precise seals remain open.

## End preparation and carried sequencing material

The published five-letter Methods explicitly name end repair and A-tailing
before adapter 1. The schematic shows a representative genomic duplex with
opposed 3′ dA overhangs contacting the inferred hairpin's 3′ dT. Genomic
5′ groups and the finished hairpin seal remain open.

The local original and copy intervals carry through conversion as separately
shown intervals whose pairing and converted bases remain unassigned. The
PCR product shows the candidate primer-derived ends with both index members
variable. This representation continues through cleanup, QC allocation and
sequencing submission. The incoming i7 boundary and the full ligated product
remain open. GSE208549 is the source deposit, with read-level investigation
deferred pending review of the remaining library method dependencies.


## Deposited five-letter runs and computational trimming

The published Illumina sequencing and Data Processing sections describe
acquired PE151 five-letter data trimmed to PE111 for comparison. The
[GSE208549 family archive](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208549)
assigns replicate 1 GSM6348303 to SRX16351681 and replicate 2 GSM6348304
to SRX16351682. The exact SRA records
[SRR23360431](https://www.ncbi.nlm.nih.gov/sra/SRR23360431) and
[SRR23360433](https://www.ncbi.nlm.nih.gov/sra/SRR23360433) each specify
two per-spot biological reads of 151 bases with SD zero and 137,500,000
counts for each read. The [ENA project report](https://www.ebi.ac.uk/ena/browser/view/PRJNA860202)
labels the run layout SINGLE while giving 302 bases per spot. The schematic
uses the SRA per-read layout for the two named accessions and retains the
ENA label discrepancy. Neither deposit assigns the study index members,
native adapter junctions or primer contacts. No reads were sampled.
[Published article](https://doi.org/10.1038/s41587-022-01652-0)

## Library geometry review (2026-12-21)

🟢 Results (PMC10567558 line 123) and Fig. 1d: hairpins are ligated to both ends, the strands are separated, the 3′ end of each original strand is extended to make an original–hairpin–copy construct, and sequencing adapters are ligated to the open end; Read 1 (P7 primed) reports the original and Read 2 (P5 primed) the copy. Methods (line 193): USER after Adapter 1 ligation, then T4 PNK with Klenow exo- and dNTPs, 95 °C denaturation and slow cooling, then the T-overhang Y adapter. Supplementary Figure 5 (published SI): the final library is the duplicated original strand, the hairpin and the P5/P7 adapters.

🟡 Inferred from those reagents: USER (UDG + Endo VIII) excises both dU of the Adapter 1 3′ arm, so the original strand keeps `{{= chem.HAIRPIN_KEPT }}` at its 3′ end (T4 PNK removes the 3′ phosphate) and the adapter 3′ `{{= chem.REMNANT_T }}` at its 5′ end. The 3′ GCATCG folds onto CGATGC of the 5′ arm and primes Klenow, which copies `{{= chem.COPIED_ARM }}`, the dA tail, the genomic strand and the remnant T, and adds a non-templated 3′ A. The Y forward 3′ T pairs with that A and joins the original 5′ end; the Y reverse strand joins the copy 3′ end. After TET2/BGT protection and A3A deamination the unmethylated copied arm reads `{{= chem.deaminated(chem.COPIED_ARM) }}`, while the 5mC hairpin and Y adapters read as printed. Both reads are therefore expected to begin with the base from the adapter T before the genomic sequence; this was not checked against reads. The i5/i7 primers are the ABclonal RK21624 families (P5–i5–TruSeq Read 1; P7–i7–TruSeq Read 2), drawn as inferred under the 2026-12-20 standard vendor chemistry rule. The final library is {{= len(chem.FINAL_LIBRARY) }} nt with 12-nt original and copy placeholders.

🔴 The study's i5/i7 members are not reported. The six-letter DNMT5 transfer bookkeeping stays a source-qualified bridge in the six-letter graph, which is not the published page.
