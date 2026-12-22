"""Xi Chen laboratory Modified SMART-Seq chemistry (Zheng et al. 2022, Methods Mol Biol 2520)."""
import illumina as il
import nextera as nx
import seqprimers as sp
from batch_ngs import seg
from copy import deepcopy
from protocol_model import role
from chemdraw import Construct, Scene, complement_segments, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from assembly_geometry import pcr_product
from protocol_graph import (Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan,
                            StepKind, Terminal)

TITLE="Modified SMART-Seq — 3′ counting with well barcodes and UMIs"
NOTES="01_modified-smart-seq.html"
SOURCE='Defining source: <a href="https://doi.org/10.1007/7651_2021_435">Zheng et al., <i>Methods in Molecular Biology</i> (2022)</a>.'
SUMMARY=("A barcoded oligo(dT) installs an 8-nt well barcode and 10-nt UMI during reverse transcription in each well; "
         "template switching and cDNA PCR follow. Wells of one plate are then pooled, column-purified and Exonuclease I-treated "
         "before tagmentation and a plate-indexed library PCR.")
CAVEAT=("Note 10 allows Illumina TDE1, other vendors' Tn5 or in-house Tn5, and the protocol prints no transposome oligos. "
        "The model draws the standard Illumina Nextera (TDE1) S5–ME and S7–ME adapters, marked inferred; the printed Library Index PCR Primer 3′ arm requires the S7–ME end. "
        "Other vendors' and in-house adapter sequences are not given by the protocol. The inferred cDNA has a symbolic template-switch register. "
        "The protocol does not describe fragments lacking the RT-primer handle; they cannot gain P5 from the Library PCR Universal Primer.")

# Table 1 oligos, 5'->3' (Zheng et al. 2022, p. 237).
RT="CTACACGACGCTCTTCCGATCT"                 # 5' handle of the Barcoded RT Primer = cDNA PCR Fwd Primer
TSO_DNA="AAGCAGTGGTATCAACGCAGAGTACAT"       # TSO DNA part; the protocol adds rGrGrG
CDNA_REV="AAGCAGTGGTATCAACGCAGAG"
UNIVERSAL="AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTC"
INDEX_5="CAAGCAGAAGACGGCATACGAGAT"          # before [8-bp plate barcode]
INDEX_3="GTCTCGTGGGCTCGG"                   # after [8-bp plate barcode]


def _overlap(primer, handle):
    """Longest suffix of the primer that equals a prefix of the handle."""
    for n in range(min(len(primer),len(handle)),0,-1):
        if primer[-n:]==handle[:n]:
            return n
    raise ValueError("library universal primer does not overlap the RT handle")


if not UNIVERSAL.startswith(il.P5):
    raise ValueError("Library PCR Universal Primer does not begin with P5")
_OV=_overlap(UNIVERSAL,RT)
PRIMER_ADDED=UNIVERSAL[len(il.P5):len(UNIVERSAL)-_OV]   # tail added 5' of the RT handle
if revcomp(INDEX_3)!=nx.S7_RC or revcomp(INDEX_5)!=il.P7_RC:
    raise ValueError("Library Index PCR Primer arms are not the Nextera i7 adapter / P7")

CDNA_INSERT = (
    seg("RT-primer handle",RT,"r1"),
    seg("well barcode","B"*8,"cbc",placeholder=True,feature=feature(
        "well_barcode","cell_barcode","whitelist",
        whitelist="Zheng et al. 2022, Table 2 well-barcode set")),
    seg("UMI","U"*10,"umi",placeholder=True,feature=feature("umi","umi","random")),
    seg("oligo(dT)","T"*25),
    seg("VN anchor","VN",placeholder=True),
    seg("transcript 3′ cDNA","X"*36,placeholder=True),
)

FINAL_LIBRARY=Construct([
    seg("P5",il.P5,"p5"),
    seg("universal-primer tail",PRIMER_ADDED,"r1"),
    *CDNA_INSERT,
    seg("mosaic end reverse complement",nx.ME_RC,"me"),
    seg("Nextera i7 adapter (from index primer 3′ arm)",revcomp(INDEX_3),"s7"),
    seg("plate index reverse complement","I"*8,"cbc",placeholder=True,feature=feature(
        "plate_index","sample_index","whitelist",
        whitelist="Zheng et al. 2022, Table 3 plate-index set")),
    seg("P7 reverse complement",revcomp(INDEX_5),"p7")],name="Modified SMART-Seq library")
SEQ_PRIMERS=(sp.TRUSEQ["R1"],sp.NEXTERA["I1"],sp.NEXTERA["R2"])
FINAL_CAPTION=("Read 1 begins with the well barcode and UMI, then the oligo(dT); Read 2 reads transcript sequence from the tagmented end. "
               "The TSO-derived 5′ cDNA end is not part of this 3′ library structure.")
SEQUENCING_INTRO=("The guide gives minimums of 18 cycles for Read 1 and 50 for Read 2. "
                  "Its typical Read 2 setting is 75 cycles, and the plate index uses eight cycles. "
                  "Note 13 makes the eight-cycle Index 2 optional and assigns it no barcode. "
                  "The inferred Nextera-like end comes from the printed indexing-primer overlap.")
READ_LENGTHS={"Read 1":18,"Index 1 (i7)":8,"Read 2":75}
SHOW_READ_CONTENT=True


def _tde1_adapters():
    """Standard Illumina Nextera (TDE1) loaded adapters, drawn as an inferred vendor default."""
    sc=Scene()
    for arm,seq,colour in (("S5",nx.S5,"s5"),("S7",nx.S7,"s7")):
        top=f"{arm}–ME top"
        sc.strand(top,[seg(f"{arm} arm",seq,colour,inferred=True),seg(f"{arm} mosaic end",nx.ME,"me",inferred=True)],
                  label=f"INFERRED — Nextera {arm}–ME transferred strand")
        sc.anneal(f"{arm}–ME bottom",[seg(f"{arm} ME complement",nx.ME_RC,"me",inferred=True)],to=top,
                  pair=(f"{arm} ME complement",f"{arm} mosaic end"),mod5="p",label="5′-phosphorylated ME complement")
    return sc


def oligos(): return [
 "<b>Barcoded RT primer</b> — 5′-CTACACGACGCTCTTCCGATCT[8-bp well barcode]NNNNNNNNNNTTTTTTTTTTTTTTTTTTTTTTTTTVN-3′",
 "<b>Template-switching oligo</b> — 5′-AAGCAGTGGTATCAACGCAGAGTACATrGrGrG-3′ (rG = riboguanosine)",
 f"<b>cDNA PCR forward / reverse</b> — 5′-{RT}-3′ / 5′-{CDNA_REV}-3′",
 f"<b>Library PCR universal</b> — 5′-{UNIVERSAL}-3′",
 f"<b>Library PCR index</b> — 5′-{INDEX_5}[8-bp plate barcode]{INDEX_3}-3′"]


def _oligo(name,seq):
    return Construct([seg(name,seq)],name=name)


def protocol_graph():
 source="Defining source: https://doi.org/10.1007/7651_2021_435"
 graph=ProtocolGraph("Modified SMART-Seq",authority=source)
 cell=graph.input("cell","single sorted cell in 2 µl PEG-8000/Triton X-100/RNase inhibitor/dNTP lysis buffer",MaterialKind.BIOLOGICAL,primary=True)
 rt_primer=graph.input("barcoded_rt_primer","Barcoded RT Primer (one well barcode per well)",MaterialKind.OLIGO)
 heat=graph.input("lysis_denature","1 µl of 2 µM Barcoded RT Primer per well; 72 °C 10 min",MaterialKind.CONDITION)
 primed=graph.product("primed_lysate","lysed cell RNA with barcoded oligo(dT)",MaterialKind.MOLECULAR)
 carried_rt_primer=graph.product("carried_rt_primer",
                                "Barcoded oligo(dT) retained in the lysed well",
                                MaterialKind.OLIGO,state=rt_primer.state)
 graph.react("lyse_denature","Lyse/denature with the barcoded RT primer in the well",StepKind.THERMAL_TREATMENT,
             ((cell,InputRole.TEMPLATE),(rt_primer,InputRole.STRUCTURAL),(heat,InputRole.CONDITION)),(primed,carried_rt_primer))
 rt=graph.input("reverse_transcriptase","Maxima H-minus RT (8 U/µl) in Tris/NaCl/MgCl2/GTP/DTT/RNase inhibitor mix",MaterialKind.CATALYST)
 tso=graph.input("tso","Template Switching Oligo with 3′ rGrGrG",MaterialKind.OLIGO)
 program=graph.input("rt_program","8 µM TSO in the RT mix; 42 °C 90 min; 10 × (50 °C 2 min, 42 °C 2 min); 85 °C 5 min",MaterialKind.CONDITION)
 first_strand=Construct([*CDNA_INSERT,
     seg("template-switch register","X"*4,placeholder=True,inferred=True),
     seg("copied TSO",revcomp(TSO_DNA),inferred=True)],name="Switched first-strand cDNA")
 first_view=Scene()
 first_view.strand("switched cDNA",list(first_strand),label="INFERRED — switched first strand")
 switched=graph.product("switched_cdna","well-barcode/UMI-tagged, template-switched first-strand cDNA",
                        MaterialKind.MOLECULAR,state=first_view,chemical_state=first_strand,inferred=True)
 graph.react("rt_template_switch","Reverse-transcribe and template-switch in one RT program",StepKind.REVERSE_TRANSCRIPTION,
             ((primed,InputRole.TEMPLATE),(carried_rt_primer,InputRole.STRUCTURAL),
              (tso,InputRole.STRUCTURAL),(rt,InputRole.CATALYST),(program,InputRole.CONDITION)),(switched,))
 cdna_forward=graph.input("cdna_pcr_forward","Table 1 cDNA PCR Fwd Primer",MaterialKind.OLIGO,state=_oligo("cDNA PCR Fwd Primer",RT))
 cdna_reverse=graph.input("cdna_pcr_reverse","Table 1 cDNA PCR Rev. Primer",MaterialKind.OLIGO,state=_oligo("cDNA PCR Rev. Primer",CDNA_REV))
 polymerase=graph.input("pcr_polymerase","KAPA HiFi HotStart ReadyMix",MaterialKind.CATALYST)
 cdna_program=graph.input("cdna_pcr_program","98 °C 5 min; 16 × 98/65/72 °C; 72 °C 5 min",MaterialKind.CONDITION)
 reverse_body=cdna_reverse.state
 first_copy=PrimerExtension(first_strand,reverse_body,len(CDNA_REV),
                            "The Table 1 reverse primer binds the copied TSO on the switched strand.")
 first_daughter=first_copy.product("Reverse-primed first complementary strand")
 paired=Construct(list(first_strand),name="Representative paired cDNA")
 expected_daughter=Construct(complement_segments(list(paired)))
 if first_daughter.top().upper()!=expected_daughter.top().upper():
     raise ValueError("The first cDNA copy does not fill the paired template")
 paired_state=Scene.duplex(list(paired),label="INFERRED — paired cDNA within amplification")
 paired_cdna=graph.product("paired_cdna","representative paired cDNA within PCR",
                           MaterialKind.MOLECULAR,state=paired_state,chemical_state=first_daughter,inferred=True)
 cdna_mix = (
     (cdna_forward, InputRole.STRUCTURAL), (cdna_reverse, InputRole.STRUCTURAL),
     (polymerase, InputRole.CATALYST),
 )
 graph.react("first_cdna_copy","INFERRED — first complementary copy within the source PCR",StepKind.EXTENSION,
             ((switched, InputRole.TEMPLATE), *cdna_mix),
             (paired_cdna,),geometry=first_copy)
 geometry=PCRGeometry.exact(paired,
     PCRPrimer("Table 1 cDNA forward primer",RT,anneal_nt=len(RT)),
     PCRPrimer("Table 1 cDNA reverse primer",CDNA_REV,anneal_nt=len(CDNA_REV)),
     statement="Both Table 1 oligos face inward around the paired cDNA with well barcode and UMI retained.")
 amplified_body=pcr_product(geometry,cdna_forward.state,reverse_body,
                            name="Primer-defined full-length cDNA",whole_placeholders=True)
 amplified=graph.product("amplified_cdna","well-tagged amplified full-length cDNA (per well)",
                         MaterialKind.MOLECULAR,state=Scene.duplex(list(amplified_body)),
                         chemical_state=amplified_body,inferred=True)
 graph.react("cdna_pcr","Amplify cDNA in each well",StepKind.PCR,
             ((paired_cdna, InputRole.TEMPLATE), *cdna_mix, (cdna_program, InputRole.CONDITION)),(amplified,),
             geometry=geometry)
 pool_source = "Zheng et al. published chapter §3.7 steps 1–7; QIAGEN QIAquick Spin Handbook 01/2020, vacuum procedure"
 peer_view = Scene()
 peer_view.strand("other wells", [role("Independent amplified cDNA from other wells on this plate")])
 peer_wells = graph.input("other_cdna_wells", "Amplified cDNA from other wells on the same plate",
                          MaterialKind.MOLECULAR, state=peer_view, source=pool_source)
 plate_view = deepcopy(amplified.state)
 plate_view.strand("other wells", peer_view.strands["other wells"].segs,
                   label="Independent well barcodes retained in the plate pool")
 plate_pool = graph.product("unpurified_plate_pool", "Combined well-tagged cDNA from one plate",
                            MaterialKind.MOLECULAR, state=plate_view, chemical_state=amplified.chemical_state)
 graph.react("pool_cdna_wells", "Pool the amplified wells within their original plate",
             StepKind.POOL, ((amplified, InputRole.TEMPLATE), (peer_wells, InputRole.TEMPLATE)),
             (plate_pool,), changes_molecule=False, source=pool_source)
 column=graph.input("qiaquick","5 vol Buffer PB, one QIAquick column per plate, 80% ethanol wash, 50 µl elution",MaterialKind.SELECTION)
 eluted=graph.product("purified_pool","column-purified plate pool of well-tagged cDNA",MaterialKind.MOLECULAR, state=plate_pool.state,
                      chemical_state=plate_pool.chemical_state)
 flow=graph.product("column_flowthrough","column flow-through and wash",MaterialKind.WASTE)
 graph.react("pool_column_purify","Purify the combined plate pool on one QIAquick column",StepKind.CLEANUP,
             ((plate_pool,InputRole.TEMPLATE),(column,InputRole.SELECTION)),(eluted,flow),
             changes_molecule=False,source=pool_source)
 graph.discard(flow,"Column flow-through and washes are discarded.")
 exo=graph.input("exonuclease_i","Exonuclease I in NEBuffer 3.1",MaterialKind.CATALYST)
 exo_cond=graph.input("exo_condition","1 U/µl; 37 °C 30 min, then 80 °C 2 min",MaterialKind.CONDITION)
 digested=graph.product("exo_treated","cDNA with residual single-stranded primers digested",MaterialKind.MOLECULAR, state=eluted.state,
                      chemical_state=eluted.chemical_state)
 graph.react("exo_digest","Digest leftover primers with Exonuclease I after pooling",StepKind.DIGESTION,
             ((eluted,InputRole.TEMPLATE),(exo,InputRole.CATALYST),(exo_cond,InputRole.CONDITION)),(digested,))
 spri1=graph.input("spri_07","0.7 vol SPRI beads, three 80% ethanol washes",MaterialKind.SELECTION)
 cleaned=graph.product("cleaned_cdna","purified full-length cDNA of one plate",MaterialKind.MOLECULAR, state=digested.state,
                      chemical_state=digested.chemical_state)
 waste=graph.product("spri1_supernatant","bead supernatant with primer digestion products and short material",MaterialKind.WASTE)
 graph.react("spri_cdna","Purify full-length cDNA with 0.7× SPRI beads",StepKind.CLEANUP,
             ((digested,InputRole.TEMPLATE),(spri1,InputRole.SELECTION)),(cleaned,waste),changes_molecule=False)
 graph.discard(waste,"The 0.7× bead supernatant is removed.")
 qubit=graph.product("cdna_qubit_sample","Qubit dsDNA HS concentration sample",MaterialKind.QC)
 sizing=graph.product("cdna_bioanalyzer_sample","Bioanalyzer cDNA integrity sample",MaterialKind.QC)
 retained=graph.product("measured_cdna","Full-length cDNA retained after assessment",MaterialKind.MOLECULAR, state=cleaned.state,
                      chemical_state=cleaned.chemical_state)
 graph.react("allocate_cdna_qc","Reserve cDNA for concentration and integrity checks",StepKind.SPLIT,
             ((cleaned,InputRole.TEMPLATE),),(qubit,sizing,retained),changes_molecule=False)
 graph.mark_terminal(Terminal(qubit.id,Disposition.QC,"Used for Qubit quantification."))
 graph.mark_terminal(Terminal(sizing.id,Disposition.QC,"Used for Bioanalyzer integrity assessment."))
 aliquot=graph.product("tagmentation_aliquot","50 ng full-length cDNA from the purified plate pool",
                       MaterialKind.MOLECULAR,state=retained.state,chemical_state=retained.chemical_state)
 reserve=graph.product("untagmented_cdna_reserve","cDNA stock outside the tagmentation aliquot",
                       MaterialKind.MOLECULAR,state=retained.state,chemical_state=retained.chemical_state)
 graph.react("allocate_tagmentation_cdna","Take the cDNA aliquot for tagmentation",StepKind.SPLIT,
             ((retained,InputRole.TEMPLATE),),(aliquot,reserve),changes_molecule=False)
 graph.mark_terminal(Terminal(reserve.id,Disposition.UNRESOLVED,"Outside the traced tagmentation aliquot."))
 stock=graph.input("loaded_tn5_stock","Tn5 transposome, drawn as Illumina TDE1 (one Note 10 option)",
                   MaterialKind.MOLECULAR)
 transposome=graph.product("transposome","INFERRED — Nextera S5–ME and S7–ME adapters of TDE1",
                           MaterialKind.ADAPTER,state=_tde1_adapters(),inferred=True)
 tn5=graph.product("tn5","Catalytic contribution of the same transposome",MaterialKind.CATALYST)
 graph.react("loaded_tn5_roles","Identify adapter and catalyst roles of the selected transposome",
             StepKind.GENERIC,((stock,InputRole.TEMPLATE),),(transposome,tn5),changes_molecule=False)
 td=graph.input("td_buffer","2× TD buffer",MaterialKind.CONDITION)
 tagged_end=seg("compatible transferred S7–ME",nx.ADAPTOR_S7,"me",inferred=True)
 tagged_view=Scene()
 tagged_view.strand("retained RT-side strand",list(CDNA_INSERT),
                    label="INFERRED — retained RT-side cDNA; stagger at the Tn5 end")
 tagged_view.strand("transferred arm",[tagged_end,seg("complementary cDNA","X"*24,placeholder=True)],
                    label="INFERRED — S7–ME on the complementary DNA at the tagged end")
 tagged=graph.product("tagmented_cdna","tagmented well-barcoded cDNA",MaterialKind.MOLECULAR,state=tagged_view,inferred=True)
 offtarget=graph.product("tagmentation_off_products","Tn5–Tn5 and Tn5–TSO-end fragments lacking the RT-primer handle",MaterialKind.MOLECULAR)
 tag_cond=graph.input("tagmentation_condition","55 °C, 5 min",MaterialKind.CONDITION)
 graph.react("tagment","Tagment pooled cDNA",StepKind.TAGMENTATION,
             ((aliquot,InputRole.TEMPLATE),(transposome,InputRole.STRUCTURAL),(tn5,InputRole.CATALYST),(td,InputRole.CONDITION),(tag_cond,InputRole.CONDITION)),
             (tagged,offtarget))
 sds=graph.input("tagmentation_sds","0.2% SDS stop at 55 °C",MaterialKind.CONDITION)
 stopped=graph.product("stopped_tagmentation","Stopped tagmentation mixture containing all fragment classes",
                       MaterialKind.MOLECULAR,state=tagged.state,inferred=True)
 graph.react("stop_tagmentation","Stop tagmentation with SDS before bead cleanup",
             StepKind.QUENCHING,((tagged,InputRole.TEMPLATE),(offtarget,InputRole.TEMPLATE),
                                 (sds,InputRole.CONDITION)),(stopped,),changes_molecule=False)
 spri2=graph.input("spri_08_tag","0.8 vol SPRI beads after tagmentation",MaterialKind.SELECTION)
 tagged_clean=graph.product("tagmented_clean","purified tagmented cDNA",MaterialKind.MOLECULAR,state=tagged.state,inferred=True)
 waste2=graph.product("spri2_supernatant","post-tagmentation bead supernatant",MaterialKind.WASTE)
 graph.react("spri_tagmented","Purify tagmented cDNA with 0.8× SPRI beads",StepKind.CLEANUP,
             ((stopped,InputRole.TEMPLATE),(spri2,InputRole.SELECTION)),(tagged_clean,waste2),changes_molecule=False)
 graph.discard(waste2,"The 0.8× bead supernatant is removed.")
 filled=Construct([
     *CDNA_INSERT,
     seg("copied compatible S7–ME",revcomp(tagged_end.top),"me",inferred=True),
 ],name="Representative RT-side fragment after gap fill")
 filled_view=Scene.duplex(list(filled),label="INFERRED — compatible duplex after gap filling")
 filled_cdna=graph.product("filled_cdna","representative gap-filled cDNA within indexing PCR",
                            MaterialKind.MOLECULAR,state=filled_view,chemical_state=filled,inferred=True)
 forward=graph.input("library_forward","Library PCR Universal Primer",MaterialKind.OLIGO,state=_oligo("Library PCR Universal Primer",UNIVERSAL))
 reverse_body=Construct([
     seg("P7 index primer flank",INDEX_5),
     seg("plate index","N"*8,placeholder=True,feature=next(
         part.feature for part in FINAL_LIBRARY if part.name=="plate index reverse complement")),
     seg("Nextera i7 index primer arm",INDEX_3),
 ],name="Representative Library PCR Index Primer")
 reverse=graph.input("indexed_reverse","Library PCR Index Primer (Nextera XT-type, one plate index per plate)",
                     MaterialKind.OLIGO,state=reverse_body)
 library_program=graph.input("library_pcr_program","0.5 µM each primer; 72 °C hold, 98 °C 2 min, 8 cycles",MaterialKind.CONDITION)
 library_pcr_mix = ((forward, InputRole.STRUCTURAL), (reverse, InputRole.STRUCTURAL),
                    (polymerase, InputRole.CATALYST), (library_program, InputRole.CONDITION))
 graph.react("library_gap_fill","INFERRED — fill the tagged end during the initial hold",
             StepKind.EXTENSION,((tagged_clean,InputRole.TEMPLATE), *library_pcr_mix),
             (filled_cdna,))
 index_geometry=PCRGeometry.exact(filled,
     PCRPrimer("Library PCR Universal Primer",UNIVERSAL,anneal_nt=_OV),
     PCRPrimer("Library PCR Index Primer",INDEX_5+"N"*8+INDEX_3,anneal_nt=len(INDEX_3)),
     statement="Conditional on the compatible S7–ME end, both printed 3′ primer arms bind inward on the gap-filled fragment.")
 indexed_body=pcr_product(index_geometry,forward.state,reverse_body,
                          name=FINAL_LIBRARY.name,whole_placeholders=True)
 if indexed_body.top().upper()!=FINAL_LIBRARY.top().upper().replace("I","N"):
     raise ValueError("The indexed cDNA product differs from the declared library")
 raw_library=graph.product("raw_library",FINAL_LIBRARY.name+" (unpurified PCR)",
                          MaterialKind.MOLECULAR,state=FINAL_LIBRARY,chemical_state=indexed_body)
 graph.react("library_pcr","Amplify the gap-filled RT-handle/Tn5 fragment and add the plate index",StepKind.PCR,
             ((filled_cdna,InputRole.TEMPLATE), *library_pcr_mix),(raw_library,),
             geometry=index_geometry)
 spri3=graph.input("spri_08_lib","0.8 vol SPRI beads after library PCR (repeat if primer leftover persists; Fig. 7)",MaterialKind.SELECTION)
 library=graph.product("library",FINAL_LIBRARY.name,MaterialKind.LIBRARY,state=FINAL_LIBRARY)
 waste3=graph.product("spri3_supernatant","library bead supernatant with primer leftover",MaterialKind.WASTE)
 graph.react("spri_library","Purify the library with 0.8× SPRI beads",StepKind.CLEANUP,
             ((raw_library,InputRole.TEMPLATE),(spri3,InputRole.SELECTION)),(library,waste3),changes_molecule=False)
 graph.discard(waste3,"The 0.8× bead supernatant is removed.")
 graph.sequence(library,SequencingPlan(
     library=library.state,primers=SEQ_PRIMERS,
     acquired_roles=tuple(p.role for p in SEQ_PRIMERS),read_lengths=READ_LENGTHS,
     read_uses={"Read 1":"extract","Index 1 (i7)":"demultiplex","Read 2":"include"},
     unassigned_roles=("Index 2 (i5)",), read_length_basis="recommended"))
 graph.declare_reviewed_scope(tuple(graph.materials)+tuple(graph.steps),source)
 return graph.require_publishable()
