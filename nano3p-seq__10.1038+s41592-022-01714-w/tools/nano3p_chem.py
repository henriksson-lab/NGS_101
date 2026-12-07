"""Source-exact custom oligos for Nano3P-seq."""
from chemdraw import Segment, oligo

R_RNA = "GAAGAUAGAGCGACAGGCAAGUGAUCGGAAG"
D_DNA = "CTTCCGATCACTTGCCTGTCGCTCTATCTTCN"
COMPA_DNA = "GAAGATAGAGCGACAGGCAAGTGATCGGAAGA"


def oligos():
    return (
        "R_RNA — 5′-"+"".join("r"+base for base in R_RNA)+"/3SpC3/-3′",
        oligo("D_DNA", [Segment("TGIRT starter DNA", D_DNA)],
              five="5′-/5Phos/-", three="-3′"),
        oligo("CompA_DNA", [Segment("adapter-ligation complement", COMPA_DNA)]),
    )
