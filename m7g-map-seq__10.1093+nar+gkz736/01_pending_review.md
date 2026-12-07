# m7G-MaP-seq — treated HeLa small-RNA library

Enroth et al. describe a small-RNA library route for treated human, yeast and
Arabidopsis RNA. This schematic follows the treated HeLa sample GSM3450081
from RNA isolation through library sequencing. The paper names the
NEBNext Multiplex Small RNA kit and describes its own pooled E-Gel selection,
ethanol recovery and NextSeq sequencing.
[Defining published article](https://doi.org/10.1093/nar/gkz736)

The vendor's July 2025 revision 9.0 gives a compatible adaptor family and
reaction order. The displayed 3′ adaptor carries its 5′ adenylate and 3′
amine block. The computed RT-primer pair covers the 21-base adaptor body
before the kit's 5′ RNA adaptor ligation. The graph follows the resulting
first-strand cDNA through PCR, pooling, gel selection and ethanol recovery.
The chemistry and oligos attributed to the vendor guide are conditional
because the 2019 article does not identify a kit revision or index member.
[NEBNext Multiplex Small RNA manual](https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7300_e7330_e7560_e7580.pdf?rev=d0964a2e637843b1afcb9f7d666d07b2)

The source-qualified TRIzol workup follows RNA into the aqueous phase
and through precipitation and recovery. The named Qiagen DNase set
supplies DNase I and Buffer RDD. Both solution and column formats are
available, and the study leaves that choice open. Historical kit ordering,
actual PCR primer occupancy, sample indexes and acquired cycles are also
open. This schematic covers the small-RNA route. The separate custom
total-RNA and mRNA routes use other preparation details.
[TRIzol user guide](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/trizol_reagent.pdf) ·
[Qiagen DNase product sheet](https://www.qiagen.com/en-US/resources/download/KitHandbook/hb-0456-004-1113572-ps-rnase-free-dnase-set-0518-ww)

## Conditional first PCR copy

The NEB manual, §5 and the primer table on p. 20, identifies the
universal SR primer and the indexed primer family. The reference
checks 21 bases of the SR primer against the copied 5′ adapter on
the first-strand cDNA. It then checks the 21-base shared suffix of
the indexed primer against the newly copied RT arm. The vendor
prints a terminal phosphorothioate bond in both PCR primer families.
The historical kit revision, actual index member and full product
remain unassigned. The sequenced interval below corroborates only the
3′ adapter body.
[NEBNext Multiplex Small RNA manual, primer table](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7300_e7330_e7560_e7580.pdf?rev=d0964a2e637843b1afcb9f7d666d07b2#page=20)

## What the public HeLa reads establish

After checking the selected library methods, the published supplement,
and the manufacturer guides, a bounded screen used the first 50,000
76-base single-end reads of SRR8130782 from treated HeLa small-RNA
sample GSM3450081. The source describes adapter and quality trimming
downstream of sequencing. The exact kit 3′ adapter body
`AGATCGGAAGAGCACACGTCT` occurred in 14,852 deposited reads. The full
kit 5′ adapter and the distinct regular-RNA 3′ adapter were absent
from this subset in either orientation.

The fresh raw-read observation supports the 3′ adapter bases drawn in
the workflow. The 5′ adapter, modifications and full duplex are
inferred from the named kit chemistry and its 2018 reference primers.
The schematic leaves the study-specific index bases and native primer
occupancy open.
[Matched ENA run](https://www.ebi.ac.uk/ena/browser/view/SRR8130782) ·
[2018 NEB E7300 guide](https://s3.amazonaws.com/pr-journal/77pfw26.pdf)
