"""OAK source-owned fixed-carrier recovery and mixed-input aliquot graph."""
from copy import deepcopy

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct,Scene,Segment,complement_segments,feature,revcomp
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_model import molecule,role
from pcr import PCRGeometry,PCRPrimer,PCRStrandContact,PrimerExtension,StrandPCRGeometry
from protocol_graph import DepositedReadLayout,DetailView,InputRole,MaterialKind,ProtocolGraph,SequencingPlan,StepKind,Terminal,Disposition,Highlight,SourceClaim,SourceDiscrepancy
import illumina as il
import nextera as nx
import seqprimers as sp
TITLE="OAK — overloading and unpacking droplet barcodes"
NOTES="01_oak.html"
SOURCE='Wu et al., NatureCommunications(2024), <a href="https://doi.org/10.1038/s41467-024-53227-z">doi:10.1038/s41467-024-53227-z</a>; published Methods OAKscRNA-Seq and paired snRNA/snATAC.'
SUMMARY = ("Aliquot indexes distinguish cells that share a droplet barcode. The two RNA "
           "libraries use 28/10/8/90 cycles in R1/i7/i5/R2 order, with the aliquot index "
           "in i5. Multiome ATAC uses 50/8/24/49 cycles, with the aliquot index in i7 "
           "and droplet identity in i5. Native barcode geometry is only partly assigned.")
CAVEAT="RNA-only methanol and paired formaldehyde fixation are distinct source recipes. The source prints representative secondary-index/P5/i7 primers and positive run cycles; it does not establish full historical commercial end assembly in this model. Prior CG000183RevA3′v3 bead architecture is a separately checked reference, not proof of the OAK-era Multiome bead revision. The 10x Multiome Rev A appendix supplies a compatible ATAC molecular model. Native first-cycle prep remains bounded. Mixed preamplified cDNA/ATAC enters both physical aliquots; no modality purification is inferred."
RNA_TSO_PCR="AAGCAGTGGTATCAACGCAGAGT"
RNA_ALIQUOT_I5="AATGATACGGCGACCACCGAGATCTACACAACGTGATACACTCTTTCCCTACACGACGCTCTTCCGATCT"
RNA_PARTIAL_P5="AATGATACGGCGACCACCGAGA"
RNA_LIBRARY_I7="CAAGCAGAAGACGGCATACGAGATCGCATGTTACGTGACTGGAGTTCAGACGTGT"

DROPLET=feature("droplet_barcode","cell_barcode","whitelist",whitelist="10x Chromium gel-bead barcode whitelist")
ALIQUOT=feature("aliquot_index","cell_barcode","combinatorial",group="cell_barcode",part="aliquot index")
UMI=feature("umi","umi","random")
LIBRARY_I7=feature("oak_library_i7","sample_index","whitelist",whitelist="published examplei7")
I5_VALUE=RNA_ALIQUOT_I5[len(il.P5):len(il.P5)+8]
I7_VALUE=RNA_LIBRARY_I7[len(il.P7):len(il.P7)+10]
R1_ARM=RNA_ALIQUOT_I5[len(il.P5)+8:]
if R1_ARM!=il.TRUSEQ_READ1:raise ValueError("Published aliquot primer differs from declared R1 arm")

def identities(*,v3=False):
    if v3:return [Segment("droplet barcode","N"*16,placeholder=True,feature=DROPLET),Segment("UMI","N"*12,placeholder=True,feature=UMI)]
    # CG000338 Rev A (Multiome), p. 17: GEX bead oligo = partial Read 1, 16 nt 10x Barcode,
    # 12 nt UMI, 30 nt poly(dT); OAK sequences Multiome RNA with the same 28-cycle Read 1.
    return [Segment("droplet barcode (Multiome Rev A, inferred)","N"*16,placeholder=True,inferred=True,feature=DROPLET),Segment("UMI (Multiome Rev A, inferred)","N"*12,placeholder=True,inferred=True,feature=UMI)]

def endpoint(label,*,v3=False):
    # CG000183 Rev A Appendix p. 54: the cDNA 3′ dA joins the PN 2000094 Read 2 strand,
    # whose 5′ GATCGGAAGAGC precedes the region bound by the published i7 primer.
    insert = [role("cDNA insert", inferred=True), Segment("cDNA 3′ dA", "A", inferred=True),
              Segment("Read 2 adapter arm (PN 2000094, inferred)", "GATCGGAAGAGC", inferred=True)]
    if v3:
        insert.insert(0, Segment("Poly(dT)-derived tract", "T" * 30, inferred=True))
    return Construct([Segment("P5",il.P5),Segment("aliquot i5",I5_VALUE,feature=ALIQUOT),Segment("source primer R1 arm",R1_ARM),*identities(v3=v3),*insert,Segment("source i7 primer binding complement",revcomp(RNA_LIBRARY_I7[len(il.P7)+10:])),Segment("sample i7 complement",revcomp(I7_VALUE),feature=LIBRARY_I7),Segment("P7 complement",il.P7_RC)],name=label)
RNA=endpoint("OAK RNA-only source-primer-derived reference",v3=True)
MULTI_RNA=endpoint("OAK MultiomeRNA source-primer-derived reference")
ATAC_SPACER = "CGCGTCTG"
PCR_PRIMER_EXCEPTIONS = {
    "multi_preamp_pcr": (
        "OAK adds 4 µL of the 10x Pre-Amp Primers; the publisher PDF and PMC article print "
        "different part numbers, and CG000338 Rev A lists Pre-Amp Primers PN 2000271. "
        "10x does not print the sequences of these primers in either guide."
    ),
    "atac_pcr": (
        "OAK Methods name Sample Index N PN 1000212 and print the partial P5 primer. "
        "CG000338 Rev A Step 8 and Appendix p. 80 support the eight-base index and "
        "finished library arm. The guide does not print the complete Sample Index N oligos "
        "and the Methods do not name the well used."
    ),
}
ATAC = Construct([
    Segment("Multiome P5", il.P5, "p5", inferred=True),
    Segment("ATAC droplet barcode", "N" * 16, "cbc", placeholder=True, inferred=True, feature=DROPLET),
    Segment("ATAC i5-side spacer", ATAC_SPACER, inferred=True),
    Segment("Multiome ATAC Read 1 arm", nx.READ1_PRIMER, "r1", inferred=True),
    role("Accessible genomic insert"),
    Segment("Multiome ATAC Read 2 arm complement", revcomp(nx.READ2_PRIMER), "r2", inferred=True),
    Segment("Sample Index N i7 window", "N" * 8, "cbc", placeholder=True, inferred=True, feature=ALIQUOT),
    Segment("Multiome P7 complement", il.P7_RC, "p7", inferred=True),
], name="Inferred OAK Multiome ATAC library with the named Index N family")
RP = (sp.TRUSEQ["R1"],)
AP = tuple(sp.NEXTERA[role] for role in ("R1", "I1", "I2", "R2"))
FINAL_LIBRARIES = (
    ("RNA-only library", RNA, RP, "Source-primer-derived ends of the RNA-only library.",
     "Published 28/10/8/90 run."),
    ("Multiome RNA library", MULTI_RNA, RP, "OAK RNA aliquot and library primers on the Multiome branch.",
     "RNA sequencing performed as OAK scRNA-Seq."),
    ("Multiome ATAC library", ATAC, AP, "Inferred Multiome ATAC ends with Sample Index N.",
     "Published 50/8/24/49 run."),
)
SHOW_READ_CONTENT=False
SEQUENCING_UNAVAILABLE="Read 1 sites derive from the published RNA aliquot primer. The i7 and Read 2 contacts follow the published i7 primer and the CG000183 Rev A adapter (inferred); the i5 index is the 8-base aliquot index on the published primer."
RNA_READS=(("Read 1",28),("Index 1 (i7)",10),("Index 2 (i5)",8),("Read 2",90))
ATAC_READS=(("Read 1",50),("Index 1 (i7)",8),("Index 2 (i5)",24),("Read 2",49))
RETINA_RNA_DEPOSIT = DepositedReadLayout(
    "SRR30903004", (("Read 1", 28), ("Read 2", 90)),
    "https://www.ncbi.nlm.nih.gov/sra/SRR30903004",
)
RETINA_ATAC_DEPOSIT = DepositedReadLayout(
    "SRR30902999", (("FASTQ R1", 50), ("FASTQ R2 (barcode)", 24), ("FASTQ R3", 50)),
    "https://www.ncbi.nlm.nih.gov/sra/SRR30902999",
)
READ_SPECS={name:tuple(sp.read_spec(read,cycles,content,use) for (read,cycles),(content,use) in zip(RNA_READS if name!="Multiome ATAC library" else ATAC_READS,(("16-base droplet barcode and 12-base UMI (Multiome Rev A bead, inferred)","extract"),("library i7 sample index","demultiplex"),("aliquot i5 index","extract_and_demultiplex"),("cDNA insert","include")) if name!="Multiome ATAC library" else (("genomic insert","include"),("aliquot index from Sample Index N","extract_and_demultiplex"),("Eight-base spacer followed by the 16-base droplet barcode in the reverse-complement i5 workflow","extract"),("genomic insert","include")))) for name,*_ in FINAL_LIBRARIES}
READ_SPECS["RNA-only library"]=(sp.read_spec("Read 1",28,"16-base droplet barcode and 12-base UMI (CG000183 Rev A 3′ v3 bead)","extract"),*READ_SPECS["RNA-only library"][1:])
READ_SPECS_NOTE="Published acquired cycle counts are positive source facts; physical barcode widths and unplaced primer geometry are separate model boundaries."

def oligos():return tuple(name+" —5′-"+value+"-3′" for name,value in (("TSO recognition primer",RNA_TSO_PCR),("representative aliquot i5 primer",RNA_ALIQUOT_I5),("partialP5 primer",RNA_PARTIAL_P5),("representative library i7 primer",RNA_LIBRARY_I7)))

V3_RT_HANDLE = 'CTACACGACGCTCTTCCGATCT'

def carrier(label,*,copied=False,atac=False,duplex=False):
    sc=Scene()
    sc.strand("chromatin",[role("independent "+("tagged/ATAC-derived" if atac else "genomic")+" DNA population")],label=label+" DNA population")
    parts=[role("cellular RNA")]
    if copied:
        if not atac:
            parts=[Segment("sourcev3 partialR1",V3_RT_HANDLE),*identities(v3=True),Segment("poly(dT)30","T"*30),role("first-strand antisense cDNA"),role("copied TSO end")]
        else:
            parts = [Segment("Compatible Rev A Multiome RNA bead handle", V3_RT_HANDLE, inferred=True),
                     *identities(),
                     role("RNA-derived cDNA and copied TSO end", inferred=True)]
    sc.strand("transcripts",parts,label=label+(" amplified cDNA strands" if duplex else " single-strand cDNA population" if copied else " independent RNA population"))
    if duplex:sc.strand("cDNA opposite strands",[role("complementary cDNA strands")],label="opposite amplified cDNA strands")
    return sc

def clean(g,key,template,recipe,library=False):
    selection=g.input(key+"_selection",recipe,MaterialKind.SELECTION)
    kept=g.product(key+"_clean","recovered "+template.label,MaterialKind.LIBRARY if library else MaterialKind.MOLECULAR,state=template.state)
    waste=g.product(key+"_waste","source removed liquid/wash fraction",MaterialKind.WASTE)
    g.react(key,"Recover source retained fraction",StepKind.CLEANUP,((template,InputRole.TEMPLATE),(selection,InputRole.SELECTION)),(kept,waste),changes_molecule=False);g.discard(waste,"Source physical emulsion/bead/centrifuge/wash transfer; not computational QC")
    return kept

def recovery(g,key,template):
    selection=g.input(key+"_recovery_selection","125 µL 10x Recovery Agent and physical aqueous transfer",
                      MaterialKind.SELECTION)
    aqueous=g.product(key+"_aqueous","Nuclei or cells retained in the aqueous fraction",
                      MaterialKind.MOLECULAR,state=template.state)
    separated=g.product(key+"_emulsion_waste","Removed emulsion fraction",MaterialKind.WASTE)
    g.react(key+"_recovery","Break the emulsion and transfer the aqueous fraction",StepKind.CLEANUP,
            ((template,InputRole.TEMPLATE),(selection,InputRole.SELECTION)),(aqueous,separated),
            changes_molecule=False)
    g.discard(separated,"Removed emulsion fraction; the Methods do not report carrier or molecule loss.")
    recovered=clean(g,key+"_carrier_wash",aqueous,
                    "800 µL 3× SSC, 650 g for 5 min; 1 mL 3× SSC wash; 215 µL resuspension")
    rule=g.input(key+"_aliquot_rule","10 µl counting sample; remainder divided evenly into aliquots of about 4,000 carriers",MaterialKind.CONDITION)
    aliquot=g.product(key+"_aliquot","chosen indexed carrier aliquot",MaterialKind.MOLECULAR,state=recovered.state)
    stored=g.product(key+"_stored","Other aliquots stored at −80 °C",MaterialKind.MOLECULAR,state=recovered.state)
    counting=g.product(key+"_counting","10 µl carrier counting sample",MaterialKind.MOLECULAR,state=recovered.state)
    g.react(key+"_redistribute","Count carriers and divide aliquots",StepKind.SPLIT,((recovered,InputRole.TEMPLATE),(rule,InputRole.CONDITION)),(aliquot,stored,counting),changes_molecule=False)
    g.mark_terminal(Terminal(stored.id,Disposition.STORED,"The Methods store aliquots at −80 °C until they are chosen for library preparation."));g.mark_terminal(Terminal(counting.id,Disposition.UNRESOLVED,"The Methods use 10 µl for counting and do not describe its later handling."))
    heat=g.input(key+"_heat","80 °C for 5 min",MaterialKind.CONDITION)
    released=g.product(key+"_released","released mixed cDNA/DNA populations",MaterialKind.MOLECULAR,state=aliquot.state)
    g.react(key+"_release","Heat the chosen aliquot to release cDNA and DNA",StepKind.THERMAL_TREATMENT,((aliquot,InputRole.TEMPLATE),(heat,InputRole.CONDITION)),(released,))
    return clean(g,key+"_silane",released,"Dynabeads Silane Viral NA purification; 35 µl elution")

def aliquot_indexed_cdna(*,multiome=False):
    sc=Scene()
    parts=[Segment("installed P5",il.P5),Segment("installed aliquot i5",I5_VALUE,feature=ALIQUOT),Segment("installed source R1 arm",R1_ARM),*identities(v3=not multiome)]
    parts += [role("cDNA insert",inferred=True),Segment("source TSO-primer complement",revcomp(RNA_TSO_PCR))]
    sc.strand("cDNA",parts,label="aliquot-indexed cDNA strand")
    sc.strand("opposite cDNA",[role("complementary amplified cDNA strand")],label="opposite amplified strand population")
    sc.strand("carried DNA",[role("ATAC fragments and chromatin DNA carried from the mixed preamplification" if multiome else "genomic DNA carried from the released aliquot")],label="carried independent DNA population")
    return sc

def annotate_rna_only_aliquot_priming(g, template, i5):
    representative = Construct([
        Segment("representative v3 partial R1 bead handle", V3_RT_HANDLE),
        *identities(v3=True), Segment("bead poly(dT)", "T"*30),
        role("first-strand cDNA and variable template-switch junction", inferred=True),
        Segment("inferred copied TSO site", revcomp(RNA_TSO_PCR), inferred=True),
    ], name="Representative switched first-strand OAK RNA cDNA")
    first = PrimerExtension(
        representative, Construct([Segment("TSO recognition primer", RNA_TSO_PCR)]),
        len(RNA_TSO_PCR), "The TSO primer pairs with the inferred copied TSO site.")
    second = PrimerExtension(
        first.product("Representative TSO-primed copy"), i5.state, len(V3_RT_HANDLE),
        "The aliquot primer's 3′ end pairs with the newly copied bead handle.")
    duplex = second.product("Representative aliquot-indexed RNA cDNA duplex")
    geometry = PCRGeometry.exact(
        duplex, PCRPrimer("aliquot i5", RNA_ALIQUOT_I5), PCRPrimer("TSO recognition", RNA_TSO_PCR),
        statement="Both primers face inward on the representative RNA-only duplex derived in two successive copies.")
    for title, copying in (
        ("TSO recognition on representative first strand", first),
        ("Aliquot primer on newly copied bead handle", second),
    ):
        g.annotate(DetailView(template.id, "INFERRED — "+title,
                              copying.statement, state=copying.rows()))
    g.annotate(DetailView(template.id, "INFERRED — paired RNA-only aliquot PCR sites",
                          geometry.statement, state=geometry.rows()))



def rna_reference_adapter_views(body, a_tail):
    """Regional right-side ligation in the cited v3 reference."""
    arm = "GATCGGAAGAGCACACGTCTGAACTCCAGTCA"
    paired = Segment("Reference adapter paired arm", arm[:12], inferred=True)
    overhanging = Segment("Reference downstream Read 2 arm", arm[12:], inferred=True)
    opposite = Segment("Complementary adapter arm", revcomp(paired.top), inferred=True)
    d_t = Segment("Adapter 3′ dT", "T", inferred=True)

    adapter = Scene()
    adapter.strand("Read 2 arm", [paired, overhanging], label="Rev A adapter PN 2000094")
    adapter.anneal("opposite adapter arm", [opposite, d_t], to="Read 2 arm",
                   pair=(opposite.name, paired.name), unpaired=(d_t.name,))
    adapter.overhang("opposite adapter arm", d_t.name, polarity="3-prime", owner="adapter")

    product = Scene()
    product.strand("joined fragment", [*body, a_tail, paired, overhanging],
                   label="INFERRED — representative adapter–cDNA junction")
    opposite_body = complement_segments(body)
    product.anneal("joined opposite strand", [opposite, d_t, *opposite_body],
                   to="joined fragment", pair=(opposite.name, paired.name),
                   unpaired=tuple(part.name for part in opposite_body if part.is_role_token()))
    product.junction("joined fragment", a_tail.name, paired.name)
    product.junction("joined opposite strand", d_t.name, opposite_body[0].name)
    return adapter, product


def rna_finish(g,key,template,final):
    i5=g.input(key+"_i5","Aliquot-index primer (published example, i5 AACGTGAT)",MaterialKind.OLIGO,state=Construct([Segment("P5",il.P5),Segment("aliquot i5",I5_VALUE,feature=ALIQUOT),Segment("R1",R1_ARM)]))
    tso=g.input(key+"_tso","TSO recognition primer (published)",MaterialKind.OLIGO,state=RNA_TSO_PCR)
    pol=g.input(key+"_cdna_pol","10x Amp Mix (standard Chromium 3′ v3 cDNA amplification, inferred)",MaterialKind.CATALYST)
    amplified=g.product(key+"_cdna","aliquot-indexed cDNA target plus carried mixed background",MaterialKind.MOLECULAR,state=aliquot_indexed_cdna(multiome=key=="multi_rna"))
    if key == "rna":
        annotate_rna_only_aliquot_priming(g, template, i5)
        boundary = ("The recovered material precedes the two conditional first-cycle copies. "
                    "The paired sites on their derived duplex remain a reference view.")
    else:
        boundary = ("Mixed preamplified cDNA and ATAC enter this Multiome aliquot. Its cDNA ends "
                    "were made by the 10x Pre-Amp Primers, whose sequences 10x does not print, "
                    "so the first-cycle contacts are drawn only for the RNA-only route.")
    geometry = PCRGeometry.unavailable(template.state, reason=boundary)
    g.react(key+"_cdna_pcr","Amplify cDNA with the aliquot-index and TSO primers",StepKind.PCR,((template,InputRole.TEMPLATE),(i5,InputRole.STRUCTURAL),(tso,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(amplified,),geometry=geometry)
    guide = ("OAK Methods, PMC11499997 JATS lines 191 and 200, and 10x Chromium Single Cell "
             "3′ v3 CG000183 Rev A, steps 3.1–3.4 and Appendix p. 54")
    fragmentation_input = amplified
    if key == "rna":
        pooling_source = "OAK scRNA-Seq Methods, PMC11499997 JATS line 190"
        peer = g.input("rna_peer_cdna", "Second amplified cDNA aliquot with independent i5",
                       MaterialKind.MOLECULAR, source=pooling_source)
        pooled_view = deepcopy(amplified.state)
        pooled_view.strand("additional aliquot", [
            role("independently amplified cDNA bearing a second aliquot i5")
        ], label="Second cDNA aliquot")
        fragmentation_input = g.product(
            "rna_sub_library_cdna_pool", "cDNA from two aliquots for one sublibrary",
            MaterialKind.MOLECULAR, state=pooled_view, source=pooling_source,
        )
        g.react("rna_pool_cdna", "Pool two amplified cDNA aliquots for one sublibrary",
                StepKind.POOL, ((amplified, InputRole.TEMPLATE), (peer, InputRole.TEMPLATE)),
                (fragmentation_input,), changes_molecule=False, source=pooling_source,
                reason="The Methods permit pooling, typically two to four aliquots. "
                       "The detail shows one constituent; the Methods print only one example i5.")
        g.declare_reviewed_scope((peer.id, "rna_pool_cdna"), pooling_source)
    end_mix = g.input(key + "_fragmentation_mix", "Reference v3 fragmentation and end-conditioning mix",
                      MaterialKind.CATALYST, source=guide)
    transcript = Segment("Transcript cDNA fragment", "XXX...XXX", placeholder=True)
    indexed_parts = amplified.state.strands["cDNA"].segs
    tract = (Segment("Poly(dT)-derived tract", "T" * 30, inferred=True),) if key == "rna" else ()
    body = (*indexed_parts[:5], *tract, transcript)
    a_tail = Segment("3′ dA", "A", inferred=True)
    view = dA_tailed_scene(
        EndPreparedDuplex(Construct(body), five_prime_phosphates=(None, None),
                          three_prime_overhang="A", overhang_inferred=True),
        label="INFERRED — dA-tailed GEX fragment",
    )
    precursor = g.product(key + "_prepared_ends", "Representative dA-tailed GEX cDNA fragment",
                          MaterialKind.MOLECULAR, state=view, inferred=True)
    g.react(key + "_fragment_and_prepare", "INFERRED — fragment, repair and dA-tail GEX cDNA",
            StepKind.FRAGMENTATION,
            ((fragmentation_input, InputRole.TEMPLATE), (end_mix, InputRole.CATALYST)),
            (precursor,), source=guide)
    adapter_view, product_view = rna_reference_adapter_views(body, a_tail)
    adapter = g.input(key + "_reference_adapter", "Reference v3 adapter oligos PN 2000094",
                      MaterialKind.ADAPTER, state=adapter_view, inferred=True, source=guide)
    ligase = g.input(key + "_reference_ligase", "Reference v3 DNA ligase",
                     MaterialKind.CATALYST, inferred=True, source=guide)
    ligated = g.product(key + "_ligated", "GEX cDNA with a representative adapter junction",
                       MaterialKind.MOLECULAR, state=product_view, inferred=True, source=guide)
    g.react(key + "_construct", "INFERRED — ligate the reference adapter to dA-tailed cDNA",
            StepKind.LIGATION,
            ((precursor, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
             (ligase, InputRole.CATALYST)), (ligated,), source=guide,
            geometry=AdapterLigationGeometry.known(
                "cohesive", view, adapter_view,
                statement="The Rev A reference pairs a cDNA 3′ dA with the adapter 3′ dT. "
                          "The view shows this end; the opposite end carries the installed P5, aliquot i5 and Read 1 arm."))
    if key == "rna":
        g.annotate(SourceDiscrepancy(
            key + "_construct", "Rev A adapter distal end in the oligo and product drawings",
            (
                SourceClaim("CG000183 Rev A Appendix p. 54, Adaptor Oligos PN 2000094",
                            "Partial Read 2 strand ends in …TCA"),
                SourceClaim("CG000183 Rev A Appendix p. 54, Ligation Product",
                            "Corresponding product strand ends in …TCAC"),
            ),
            model_choice="The stock view uses the oligo drawing and the product view shows the local ligation junction.",
            evidence="The two drawings agree at the ligating end.",
            uncertainty="10x prints both versions; the guide does not say which distal end the stock carries.",
        ))
    ligated = clean(g, key + "_ligation_cleanup", ligated,
                    "Reference v3 post-ligation SPRIselect cleanup and EB elution")
    g.declare_reviewed_scope((
        key + "_fragmentation_mix", key + "_fragment_and_prepare", key + "_construct",
        key + "_reference_adapter", key + "_reference_ligase", key + "_ligation_cleanup",
        key + "_ligation_cleanup_selection",
    ), guide)
    p5=g.input(key+"_p5","Partial P5 primer (published)",MaterialKind.OLIGO,state=RNA_PARTIAL_P5)
    i7=g.input(key+"_i7","i7 index primer (published example, i7 CGCATGTTAC)",MaterialKind.OLIGO,state=Construct([Segment("P7",il.P7),Segment("sample i7",I7_VALUE,feature=LIBRARY_I7),Segment("Read 2 binding arm",RNA_LIBRARY_I7[len(il.P7)+10:])] ))
    lp=g.input(key+"_lib_pol","10x Amp Mix (standard Chromium Sample Index PCR, inferred)",MaterialKind.CATALYST)
    indexed = g.product(key + "_indexed" if key == "rna" else key + "_library", final.name,
                        MaterialKind.MOLECULAR if key == "rna" else MaterialKind.LIBRARY, state=final)
    adapter_arm = ligated.state.strands["joined fragment"].segs[-2:]
    named_read2_arm = "".join(part.top for part in adapter_arm)
    paired_bases = len(i7.state.segments[-1]) - 1
    if revcomp(i7.state.top()[-paired_bases:]) not in named_read2_arm:
        raise ValueError("The Rev A stock drawing must support the partial i7 primer contact")
    local_geometry = StrandPCRGeometry(
        ligated.state, (
            PCRStrandContact("joined fragment", i7.id, i7.state, paired_bases),
        ), "The source i7 order pairs by its final 20 bases to the retained Rev A stock-based Read 2 arm. "
           "The partial P5 primer then pairs with the copied P5 at the opposite end.",
    )
    g.react(key+"_library_pcr","INFERRED — amplify the RNA-library reference",StepKind.PCR,
            ((ligated,InputRole.TEMPLATE),(p5,InputRole.STRUCTURAL),(i7,InputRole.STRUCTURAL),
             (lp,InputRole.CATALYST)),(indexed,),geometry=local_geometry)
    library = indexed
    if key == "rna":
        assay = g.product("rna_final_qc", "RNA-only sublibrary analytical material", MaterialKind.QC)
        retained = g.product("rna_checked_sublibrary", "Indexed sublibrary retained after QC allocation",
                             MaterialKind.MOLECULAR, state=indexed.state)
        g.react("rna_allocate_final_qc", "Reserve indexed RNA sublibrary material for QC",
                StepKind.SPLIT, ((indexed, InputRole.TEMPLATE),), (assay, retained), changes_molecule=False)
        g.mark_terminal(Terminal(assay.id, Disposition.QC, "Source QC before sequencing pool assembly."))
        peers = g.input("rna_peer_sublibraries", "Other QC-checked sublibraries with distinct i5/i7 combinations",
                        MaterialKind.MOLECULAR)
        library = g.product("rna_library", "RNA-only sequencing pool with one representative sublibrary shown",
                            MaterialKind.LIBRARY, state=retained.state)
        g.react("rna_pool_sublibraries", "Pool QC-checked uniquely indexed RNA sublibraries",
                StepKind.POOL, ((retained, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)), (library,),
                changes_molecule=False)
        g.declare_reviewed_scope(("rna_allocate_final_qc", "rna_peer_sublibraries", "rna_pool_sublibraries"),
                                 SOURCE)
    name = "RNA-only library" if key == "rna" else "Multiome RNA library"
    g.sequence(library, SequencingPlan(
        library=final, primers=RP, acquired_roles=tuple(role for role, _ in RNA_READS),
        read_lengths={"Read 1": dict(RNA_READS)["Read 1"]}, read_uses={"Read 1": "extract"},
        unplaced_reads=tuple(row for row in READ_SPECS[name] if row.read != "Read 1"),
        deposited_reads=(RETINA_RNA_DEPOSIT,) if key == "multi_rna" else (),
        limitation=SEQUENCING_UNAVAILABLE,
    ))

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    starting=g.input("starting","Cells (RNA-only route) or nuclei (Multiome route)",MaterialKind.BIOLOGICAL,state=carrier("input"),primary=True)
    rna_start=g.product("rna_input","Cells for the RNA-only route",MaterialKind.MOLECULAR,state=starting.state)
    multi_start=g.product("multi_input","Nuclei for the paired Multiome route",MaterialKind.MOLECULAR,state=starting.state)
    g.react("assay_routes","Separate the RNA-only and Multiome routes",StepKind.SPLIT,((starting,InputRole.TEMPLATE),),(rna_start,multi_start),changes_molecule=False)
    for key,atac in (("rna",False),("multi",True)):
        sample=rna_start if not atac else multi_start
        fix=g.input(key+"_fix_condition","Methanol, −20 °C for 30 min" if not atac else "0.3% formaldehyde on ice for 10 min, then wash",MaterialKind.CONDITION)
        fixed=g.product(key+"_fixed","Fixed cells or nuclei",MaterialKind.MOLECULAR,state=sample.state)
        g.react(key+"_fix","Fix the cells or nuclei",StepKind.CROSS_LINKING if atac else StepKind.CHEMICAL_CONVERSION,((sample,InputRole.TEMPLATE),(fix,InputRole.CONDITION)),(fixed,))
        current=fixed
        if atac:
            adapter=g.input("multi_transposome","Illumina TDE1 Tn5 loaded with Nextera adapters (kit 20034197; standard Nextera chemistry, inferred)",MaterialKind.ADAPTER)
            tn5=g.input("multi_tn5","Tn5 transposase (TDE1)",MaterialKind.CATALYST)
            tn5_condition=g.input("multi_tn5_condition","3 µl TDE1 + 7 µl ATAC Buffer B per 12,000 nuclei in 15 µl; 37 °C for 1 h",MaterialKind.CONDITION)
            tagged=g.product("multi_tagged","fixed nuclei retaining tagged chromatin and RNA",MaterialKind.MOLECULAR,state=carrier("transposed",atac=True))
            other=g.product("multi_tn5_other","other transposition end classes",MaterialKind.MOLECULAR)
            g.react("multi_tagment","Bulk transpose before GEM formation",StepKind.TAGMENTATION,((fixed,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(tn5,InputRole.CATALYST),(tn5_condition,InputRole.CONDITION)),(tagged,other))
            g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,"Amplification compatibility does not establish physical removal; the Methods do not report recovery through nuclei pelleting."))
            current=clean(g,"multi_tagment_recovery",tagged,"500 g for 5 min; remove most supernatant and keep 15 µl of nuclei")
        condition=g.input(key+"_overload_rule","Overloaded Chromium GEM generation; several fixed carriers may share a droplet barcode",MaterialKind.CONDITION)
        bead=g.input(key+"_bead","Chromium Multiome ATAC + GEX gel bead (structure from CG000338 Rev A)" if atac else "Chromium 3′ v3 gel bead (structure from CG000183 Rev A)",MaterialKind.OLIGO)
        gem=g.product(key+"_gem","Overloaded GEMs with their carriers and molecules",MaterialKind.MOLECULAR,state=carrier("GEM",atac=atac))
        other=g.product(key+"_gem_other","other GEM occupancy outcomes",MaterialKind.MOLECULAR)
        g.react(key+"_partition","Overload fixed carriers into GEMs",StepKind.PARTITION,((current,InputRole.TEMPLATE),(bead,InputRole.STRUCTURAL),(condition,InputRole.CONDITION)),(gem,other),changes_molecule=False)
        g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,"Occupancy/cell-QC classification is not physical discard."))
        if atac:
            gem_source = ("OAK Methods, PMC11499997 line 198; delegated Chromium Multiome "
                          "CG000338 Rev B, pp. 17–18 and §§2.5–2.6")
            rt = g.input("multi_gem_reagents", "Multiome GEM Master Mix including RT reagents",
                         MaterialKind.CATALYST, source=gem_source)
            gex_primer = g.product("multi_gem_gex_primer", "Released poly(dT) GEX oligo class",
                                  MaterialKind.OLIGO)
            atac_oligo = g.product("multi_gem_atac_oligo", "Released spacer-bearing ATAC oligo class",
                                  MaterialKind.OLIGO)
            prepared = g.product("multi_gem_prepared", "Transposed DNA and RNA in the same loaded GEM",
                                 MaterialKind.MOLECULAR, state=gem.state)
            g.react("multi_gem_oligo_release", "Release both bead oligo classes within the GEM",
                    StepKind.GENERIC, ((gem, InputRole.TEMPLATE), (bead, InputRole.STRUCTURAL)),
                    (prepared, gex_primer, atac_oligo), source=gem_source, changes_molecule=False)
            dual_state = carrier("GEM-barcoded", copied=True, atac=True)
            atac_bead_interval = (
                Segment("Rev A ATAC bead P5 arm", il.P5, "p5", inferred=True),
                Segment("ATAC barcode window", "N" * 16, "cbc", placeholder=True,
                        feature=DROPLET, inferred=True),
                Segment("ATAC bead spacer", ATAC_SPACER, inferred=True),
                role("Read 1 arm and transposed genomic DNA",
                     inferred=True),
            )
            dual_state.strand("ATAC barcode-bearing products", atac_bead_interval,
                              label="Inferred transferred Rev A ATAC bead interval")
            copied = g.product("multi_copied", "Barcoded expression cDNA and ATAC DNA in the same GEM",
                               MaterialKind.MOLECULAR, state=dual_state, inferred=True)
            g.react("multi_gem_barcode", "INFERRED — make expression cDNA and barcode the ATAC fragments",
                    StepKind.EXTENSION,
                    ((prepared, InputRole.TEMPLATE), (gex_primer, InputRole.STRUCTURAL),
                     (atac_oligo, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)), (copied,),
                    source=gem_source,
                    reason="Both products arise during the same incubation. The guide distinguishes "
                           "poly(dT)-primed RT and spacer-mediated ATAC barcoding without assigning "
                           "OAK-specific oligo occupancy or the complete ATAC covalent geometry.")
            g.declare_reviewed_scope(
                ("multi_gem_oligo_release", "multi_gem_reagents", "multi_gem_barcode"), gem_source)
        else:
            rt = g.input("rna_gem_reagents", "In-GEM reverse transcription reagents", MaterialKind.CATALYST)
            rt_condition = g.input("rna_gem_rt_condition", "53 °C for 45 min", MaterialKind.CONDITION)
            copied = g.product("rna_copied", "Barcoded cDNA beside independent chromatin populations",
                               MaterialKind.MOLECULAR, state=carrier("GEM-barcoded", copied=True))
            g.react("rna_gem_barcode", "Reverse-transcribe the RNA-only GEM analytes",
                    StepKind.REVERSE_TRANSCRIPTION,
                    ((gem, InputRole.TEMPLATE), (bead, InputRole.STRUCTURAL), (rt, InputRole.CATALYST),
                     (rt_condition, InputRole.CONDITION)),
                    (copied,))
        if atac:
            quencher=g.input("multi_gem_quench_stock","Standard Multiome protocol quench (10x Quenching Agent PN 2000269)",
                             MaterialKind.CONDITION)
            quenched=g.product("multi_gem_quenched","Quenched Multiome GEM reaction",
                               MaterialKind.MOLECULAR,state=copied.state)
            g.react("multi_gem_quench","Quench GEM barcoding before emulsion recovery",StepKind.QUENCHING,
                    ((copied,InputRole.TEMPLATE),(quencher,InputRole.CONDITION)),(quenched,),
                    changes_molecule=False)
            copied=quenched
        recovered=recovery(g,key,copied)
        if not atac:rna_finish(g,"rna",recovered,RNA)
        else:
            primer_mix=g.input(
                "multi_pre_mix", "10x Pre-Amp Primers, 4 µL (sequences not published by 10x)",
                MaterialKind.MOLECULAR)
            pre=g.product("multi_pre_primers", "Primer contribution from the pre-amplification mix",
                          MaterialKind.OLIGO)
            pre_other=g.product("multi_pre_other", "Opposite primer role from that same mix",
                                MaterialKind.OLIGO)
            g.react("multi_pre_components", "Track both primer roles from one commercial mix",
                    StepKind.GENERIC, ((primer_mix,InputRole.TEMPLATE),), (pre,pre_other),
                    changes_molecule=False)
            pre_source = "OAK Methods, PMC11499997 line 200, Multiome library preparation"
            pre_mix = g.input("multi_pre_pol", "50 µL NEBNext High-Fidelity 2× PCR Master Mix (M0541S)",
                              MaterialKind.MOLECULAR, source=pre_source)
            pol = g.product("multi_pre_polymerase", "Polymerase in the allocated master mix",
                            MaterialKind.CATALYST)
            mix_components = g.product("multi_pre_mix_components", "Other components of the same master mix",
                                       MaterialKind.MOLECULAR)
            g.react("multi_pre_mix_inventory", "Identify co-present master mix contributions",
                    StepKind.GENERIC, ((pre_mix,InputRole.TEMPLATE),), (pol,mix_components),
                    changes_molecule=False, source=pre_source)
            preamp_view = carrier("Preamplified mixed products", copied=True, atac=True, duplex=True)
            preamp_view.strand("ATAC barcode-bearing products", atac_bead_interval,
                               label="Inferred retained Rev A ATAC bead interval")
            amp = g.product("multi_preamp", "Preamplified mixed cDNA and ATAC populations",
                            MaterialKind.MOLECULAR, state=preamp_view)
            preamp_program = g.input("multi_preamp_program", "10 cycles in a 100 µL reaction",
                                     MaterialKind.CONDITION, source=pre_source)
            g.react("multi_preamp_pcr","Pre-amplify both modalities together",StepKind.PCR,
                    ((recovered,InputRole.TEMPLATE),(preamp_program,InputRole.CONDITION),(pre,InputRole.STRUCTURAL),
                     (pre_other,InputRole.STRUCTURAL),(pol,InputRole.CATALYST),
                     (mix_components,InputRole.STRUCTURAL)),(amp,),
                    geometry=PCRGeometry.unavailable(recovered.state,reason="The 10x Pre-Amp "
                        "Primers act on the recovered mixed cDNA and ATAC preparation. 10x does not "
                        "print their sequences, so their contacts on either modality cannot be drawn."), source=pre_source)
            g.annotate(SourceDiscrepancy(
                "multi_preamp_pcr", "Part number for the Multiome pre-amplification primers",
                (
                    SourceClaim("OAK Methods, archived PMC11499997 PDF and JATS", "PN 20002714"),
                    SourceClaim("OAK Methods, publisher PDF p. 9", "PN 2000207"),
                    SourceClaim("10x CG000338 Rev A, step 4, pp. 43–44", "Pre-Amp Primers PN 2000271"),
                ),
                model_choice="The model uses one 4 µL addition of the 10x Pre-Amp Primers without choosing a part number.",
                evidence="The vendor guide calls PN 2000207 Nuclei Buffer and lists PN 2000271 as the "
                         "primer mix. The corresponding Pre-Amp Mix in one kit size is PN 2000274.",
                uncertainty="The article copies disagree, and no run record identifies the tube. 10x "
                            "does not print the Pre-Amp Primer sequences in either guide."))
            amp=clean(g,"multi_preamp_cleanup",amp,"1.6× SPRI; 40 µl EB elution")
            ra=g.product("multi_rna_aliquot","RNA preparation aliquot; mixed cDNA/ATAC retained",MaterialKind.MOLECULAR,state=amp.state)
            aa=g.product("multi_atac_aliquot","10 µl ATAC preparation aliquot; mixed cDNA/ATAC retained",MaterialKind.MOLECULAR,state=amp.state)
            g.react("multi_split","Split preamplified mixed material for library preparation",StepKind.SPLIT,((amp,InputRole.TEMPLATE),),(ra,aa),changes_molecule=False)
            rna_finish(g,"multi_rna",ra,MULTI_RNA)
            p5=g.input("atac_p5","Partial P5 primer (published)",MaterialKind.OLIGO,state=RNA_PARTIAL_P5)
            ip=g.input("atac_i7","Sample Index N PN 1000212; four eight-base indexes per well",MaterialKind.OLIGO)
            atac_mix = g.input("atac_pol", "50 µL NEBNext High-Fidelity 2× PCR Master Mix (M0541S)",
                               MaterialKind.MOLECULAR, source=pre_source)
            atac_enzyme = g.product("atac_polymerase", "Polymerase in the ATAC indexing master mix",
                                    MaterialKind.CATALYST)
            atac_components = g.product("atac_mix_components", "Other components of the same ATAC master mix",
                                        MaterialKind.MOLECULAR)
            g.react("atac_mix_inventory", "Identify co-present ATAC master mix contributions",
                    StepKind.GENERIC, ((atac_mix,InputRole.TEMPLATE),), (atac_enzyme,atac_components),
                    changes_molecule=False, source=pre_source)
            water = g.input("atac_pcr_water", "36.9 µL nuclease-free water for ATAC indexing",
                            MaterialKind.CONDITION, source=pre_source)
            program = g.input("atac_pcr_program", "98/67/72 °C cycling; count selected for the sample",
                              MaterialKind.CONDITION, source=pre_source)
            g.declare_reviewed_scope(("multi_pre_mix_inventory", "atac_mix_inventory",
                                      water.id, program.id),
                                     pre_source)
            indexed_atac = Scene.duplex(
                tuple(ATAC), label="Indexed ATAC product class",
                unpaired=tuple(segment.name + "'" for segment in ATAC if segment.is_role_token()),
            )
            indexed_atac.strand("cDNA background", [
                role("cDNA carried from the mixed preamplification")
            ], label="Possible cDNA carryover")
            ap=g.product("atac_amplified","ATAC indexed candidate from the named Single Index Kit N, plus possible carried cDNA",
                         MaterialKind.MOLECULAR,state=indexed_atac,inferred=True)
            g.react("atac_pcr","Index ATAC preparation aliquot",StepKind.PCR,
                    ((aa,InputRole.TEMPLATE),(p5,InputRole.STRUCTURAL),(ip,InputRole.STRUCTURAL),
                     (atac_enzyme,InputRole.CATALYST),(atac_components,InputRole.STRUCTURAL),
                     (water,InputRole.CONDITION),(program,InputRole.CONDITION)),(ap,),
                    geometry=PCRGeometry.unavailable(aa.state,reason="The mixed preamplified aliquot "
                        "enters ATAC PCR. The Rev A appendix supports the compatible P5/P7 product for the "
                        "named Single Index Kit N. The guide does not print the complete Sample Index N oligos, "
                        "and the Methods do not name the well used."), source=pre_source)
            ap=clean(g,"atac_size",ap,"Double-sided SPRIselect size selection (standard Chromium protocol)",library=True)
            # The physically selected material is the library endpoint.
            g.sequence(ap,SequencingPlan(library=ATAC,primers=AP,acquired_roles=tuple(k for k,_ in ATAC_READS),read_lengths=dict(ATAC_READS),
                                         read_uses={"Read 1": "include", "Index 1 (i7)": "extract_and_demultiplex",
                                                    "Index 2 (i5)": "extract", "Read 2": "include"},
                                         deposited_reads=(RETINA_ATAC_DEPOSIT,),
                                         limitation="The Rev A named-kit arms and primer contacts are inferred. "
                                                    "The Methods do not name the Sample Index N well used. "
                                                    "Methods report 49 cycles for Read 2. The archive has 50 bases."))
    g.annotate(Highlight("rna_gem_barcode","RNA template after RT","The RT output tracks cDNA beside DNA; the Methods do not report what happens to the RNA template."))
    g.declare_reviewed_scope(REVIEWED_TARGETS,SOURCE)
    return g.require_publishable()

REVIEWED_TARGETS=("starting","assay_routes","rna_fix_condition","rna_fix","rna_overload_rule","rna_bead","rna_partition","rna_gem_reagents","rna_gem_rt_condition","rna_gem_barcode","rna_recovery_selection","rna_recovery","rna_carrier_wash_selection","rna_carrier_wash","rna_aliquot_rule","rna_redistribute","rna_heat","rna_release","rna_silane_selection","rna_silane","rna_i5","rna_tso","rna_cdna_pol","rna_cdna_pcr","rna_p5","rna_i7","rna_lib_pol","rna_library_pcr","rna_library","multi_input","multi_fix_condition","multi_fix","multi_transposome","multi_tn5","multi_tn5_condition","multi_tagment","multi_tagment_recovery_selection","multi_tagment_recovery","multi_overload_rule","multi_bead","multi_partition","multi_gem_quench_stock","multi_gem_quench","multi_recovery_selection","multi_recovery","multi_carrier_wash_selection","multi_carrier_wash","multi_aliquot_rule","multi_redistribute","multi_heat","multi_release","multi_silane_selection","multi_silane","multi_pre_mix","multi_pre_components","multi_pre_primers","multi_pre_other","multi_pre_pol","multi_preamp_program","multi_preamp_pcr","multi_preamp_cleanup_selection","multi_preamp_cleanup","multi_split","multi_rna_i5","multi_rna_tso","multi_rna_cdna_pol","multi_rna_cdna_pcr","multi_rna_p5","multi_rna_i7","multi_rna_lib_pol","multi_rna_library_pcr","multi_rna_library","atac_p5","atac_i7","atac_pol","atac_pcr","atac_size_selection","atac_size","atac_size_clean")
