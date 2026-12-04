# LM-Seq source retrieval

Published defining article: https://doi.org/10.1038/srep09570 (PMC4381617). Published supplement: https://www.nature.com/articles/srep09570#Sec10.

Use `python3 tools/get_sources.py --doi 10.1038/srep09570`. Originals and text twins belong in the external `sources/lm-seq__10.1038+srep09570/` directory, never in this checkout. The selected source pass used `srep09570_PMC4381617.xml.txt` and `srep09570_supp_srep09570-s1.pdf.txt`, checking actual Figure1 and SI original tables. The follow-up checked the [NEB E7490S/L manual v1.1, August 2012](https://de.scribd.com/document/136989962/NEB-mRNA-Lisolation-Manual), protocol pp. 3–4, steps 2–27, against Supplementary Methods step 1. The [NEB manual revision history, p. 9](https://www.neb.com/-/media/nebus/files/manuals/manuale7490.pdf#page=9) dates the later bead and handling changes.

The local HZG885 source-guard exception handles terminal `ddC` notation only: the shared parser strips that appended nucleotide, while the physical model retains its C. Direct local whole modified-ordering matching uses published main Methods91; no alternate source sequence or shared parser change is supplied.
