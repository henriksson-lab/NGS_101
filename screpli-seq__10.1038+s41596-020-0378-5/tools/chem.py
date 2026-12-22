"""Miura2020 source-owned scRepli-seq: independent cells and native library states."""
from types import SimpleNamespace
from chemdraw import Construct, Scene, Segment, complement_segments, feature, oligo, revcomp
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_graph import (DetailView, Disposition, InputRole as I, MaterialKind as M,
                            ProtocolGraph, SequencingPlan, StepKind as K, Terminal)
import seqprimers as sp

TITLE = "scRepli-seq — single-cell DNA replication sequencing"
AUTHORITY = "Miura et al., Nature Protocols2020, doi:10.1038/s41596-020-0378-5; published Procedure17–79, Reagents, WGA overview and Library preparation/sequencing"
SEQPLEX_SOURCE = ("Sigma-Aldrich SeqPlex Enhanced DNA Amplification Kit (SEQXE) "
                  "technical bulletin, SeqPlex Process and Amplification")
SOURCE = '<a href="https://doi.org/10.1038/s41596-020-0378-5">Miura et al., Nature Protocols (2020)</a>; published Procedure17–79 and Reagents.'
SUMMARY = "Individual S-phase and G1 control cells undergo SeqPlex WGA, Eco57I adaptor digestion, KAPA LTP preparation, NEXTflex index-adaptor ligation and TPC1/TPC2 library PCR. Genomic copy number reports replication timing."
CAVEAT = (
    "The compatible NEXTflex 514104 library uses the manufacturer's V13.05 oligo orders and "
    "the study's TPC1 and TPC2 primers. The physical stock revision, index member, acquired "
    "index cycles, SEQXE oligo orders and recovery of residual handles remain open."
)
NEXTFLEX_SOURCE = "Bioo Scientific NEXTflex DNA Barcodes–48, 514104, revision V13.05, Appendix A"
PCR_CONTACT_SCOPE = (
    "Compatible fully ligated NEXTflex product. TPC2 binds the original P7-complement limb, "
    "then TPC1 binds the P5 region copied into the TPC2 daughter."
)


# Miura et al. Step 82(ii) prints the SEQXE adaptor sequence predicted from reads
# carrying CTGAAG in their first 50 bp: TGGTGTGTTGGGTGTGTTTCTGAAGNNNNNNNNN. The
# invariant 25-nt prefix is used as the inferred universal SeqPlex end; CTGAAG is
# the Eco57I site (cut 16/14 nt 3' of it). Read-derived, not a kit order.
SEQXE_UNIVERSAL = "TGGTGTGTTGGGTGTGTTT"
ECO57I_SITE = "CTGAAG"
SEQXE_SOURCE = "Miura et al. Step 82(ii), predicted SEQXE adaptor from read analysis"


def seqxe_primer():
    return Construct([Segment("SEQXE universal region", SEQXE_UNIVERSAL, inferred=True),
                      Segment("Eco57I site", ECO57I_SITE, inferred=True)],
                     name="INFERRED SeqPlex universal end (Step 82 read prediction)")


def released_seqxe_adaptor():
    """Eco57I CTGAAG(16/14) product: 16 top-strand and 14 bottom-strand bases beyond the site."""
    parts = [Segment("SEQXE universal region", SEQXE_UNIVERSAL, inferred=True),
             Segment("Eco57I site", ECO57I_SITE, inferred=True),
             Segment("copied bases to the bottom-strand cut", "N" * 14, placeholder=True),
             Segment("2-nt 3′ overhang", "N" * 2, placeholder=True)]
    return Scene.duplex(parts, label="INFERRED — released SEQXE adaptor end (~40 bp)",
                        unpaired=("2-nt 3′ overhang'",))


TPC1 = "AATGATACGGCGACCACCGAG"
TPC2 = "CAAGCAGAAGACGGCATACGAG"
def sample_index(label):
    key = {"S-phase cell": "s_phase_index", "G1 control": "g1_index"}[label]
    return feature(key, "sample_index", "whitelist", group=key,
                   whitelist="Bioo Scientific NEXTflex DNA Barcodes–48 V13.05",
                   note="Ligated six-base catalogue index slot; actual member and acquired cycles open.")


def role(name, *, molecular_feature=None):
    return Segment(name, "[" + name + "]", placeholder=True, feature=molecular_feature)


def tpc(name):
    seq = {"TPC1": TPC1, "TPC2": TPC2}[name]
    return Construct([Segment(name, seq, note="Source Reagents: phosphorothioate bond immediately before terminal G; HPLC grade")],name=name)


NEXTFLEX_TOP = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT"
NEXTFLEX_BOTTOM_PREFIX = "GATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
NEXTFLEX_BOTTOM_SUFFIX = "ATCTCGTATGCCGTCTTCTGCTTG"


def p5_arm():
    return [
        Segment("P5 arm", NEXTFLEX_TOP[:-13], "p5", inferred=True),
        Segment("P5-side stem", NEXTFLEX_TOP[-13:-1], "r1", inferred=True),
        Segment("Adapter 3′ dT", NEXTFLEX_TOP[-1], inferred=True),
    ]


def p7_complement_arm(label):
    return [
        Segment("P7-side stem", NEXTFLEX_BOTTOM_PREFIX[:12], "r2", inferred=True),
        Segment("Index 1 entry arm", NEXTFLEX_BOTTOM_PREFIX[12:], "r2", inferred=True),
        Segment("i7", "N" * 6, "cbc", placeholder=True, inferred=True, feature=sample_index(label)),
        Segment("P7 complement", NEXTFLEX_BOTTOM_SUFFIX, "p7", inferred=True),
    ]


def nextflex_adapter(label):
    top = p5_arm()
    bottom = p7_complement_arm(label)
    ready = Scene()
    ready.strand("adapter", top, label="NEXTflex 514104 P5-side oligo")
    ready.anneal("adapter opposite", bottom, to="adapter", pair=(bottom[0].name, top[1].name),
                 unpaired=tuple(part.name for part in bottom[1:]), label="P7-side indexed oligo")
    ready.ligation_end("adapter", top[-1].name, kind="cohesive", polarity="3-prime")
    return ready


def wga_insert(label):
    return Segment(label + " WGA insert", "N" * 24, placeholder=True,
                   note="The genomic bases, length and potential residual SEQXE motif vary.")


def ligated_strand(label, insert):
    return [
        *p5_arm(), insert,
        Segment("Recipient 3′ dA", "A", inferred=True),
        *p7_complement_arm(label),
    ]


def ligated_forks(label):
    insert = wga_insert(label)
    opposite, = complement_segments([insert])
    top = ligated_strand(label, insert)
    bottom = ligated_strand(label, opposite)
    sc = Scene()
    sc.strand("ligated top", top, label="Representative DNA with sealed NEXTflex forks")
    sc.anneal("ligated bottom", bottom, to="ligated top", pair=(opposite.name, insert.name),
              unpaired=("P5 arm", "Index 1 entry arm", "i7", "P7 complement"),
              label="Opposite strand with independently ligated forks")
    sc.junction("ligated top", "Adapter 3′ dT", insert.name, "Adapter-to-insert seal")
    sc.junction("ligated top", "Recipient 3′ dA", "P7-side stem", "Insert-to-adapter seal")
    return sc


def tpc_daughters(label):
    template = Construct(ligated_strand(label, wga_insert(label)), name="Representative ligated strand")
    reverse = PrimerExtension(template, tpc("TPC2"), len(TPC2), PCR_CONTACT_SCOPE)
    forward = PrimerExtension(reverse.product("TPC2 daughter"), tpc("TPC1"), len(TPC1), PCR_CONTACT_SCOPE)
    return reverse, forward


def final_library(label):
    reverse, forward = tpc_daughters(label)
    product = forward.product(label + " indexed NEXTflex library")
    if not PrimerExtension.matches_reference(product, reverse.template):
        raise ValueError("The reciprocal TPC products must retain both NEXTflex arms and the index.")
    return Construct(list(reverse.template), name=product.name)


def amplified_duplex(label):
    reference = final_library(label)
    top = list(reference)
    bottom = complement_segments(top)
    sc = Scene()
    sc.strand("library", top, label="TPC1-initiated daughter")
    sc.anneal("library complement", bottom, to="library",
              pair=(bottom[-1].name, top[0].name), label="TPC2-initiated daughter")
    sc.note("library complement", "Each supplied TPC primer retains its original terminal "
            "phosphorothioate bond. Copying produces ordinary DNA.")
    return sc


def state(label, stage):
    sc = Scene()
    if stage in {"cell", "fragmented"}:
        sc.strand("genomic", [role(label+" genomic DNA" if stage=="cell" else label+" heat-fragmented genomic DNA; native ends unassigned")],label="genomic population within this one cell lineage")
    elif stage in {"preamp", "wga"}:
        sc.strand("copies", [
            role("universal SEQXE end"),
            role(label + " DNA copies"),
            role("opposite universal SEQXE end"),
        ], label="Representative pre-amplification product" if stage=="preamp"
                 else "SeqPlex WGA daughter population")
        sc.note("copies", "The kit describes one universal primer for both ends. "
                          "Native sequence, strand geometry and site occupancy are unassigned.")
        sc.strand("originals", [role("possible carried original genomic DNA and primers; native recovery unassigned")],label="independent possible carried populations")
    elif stage in {"repaired", "tailed"}:
        fragment = wga_insert(label)
        if stage == "repaired":
            sc = Scene.duplex([fragment], label="Representative blunt end-repaired DNA")
        else:
            sc = dA_tailed_scene(EndPreparedDuplex(Construct([fragment]),
                                                   five_prime_phosphate=None),
                                 label="Representative dA-tailed WGA DNA")
        sc.strand("carried", [role("Possible carried genomic originals and residual primers")],
                  label="Independent possible carried populations")
    elif stage == "digested":
        fragment = wga_insert(label)
        other, = complement_segments([fragment])
        top_end = Segment("top 3′ overhang", "NN", placeholder=True)
        bottom_end = Segment("bottom 3′ overhang", "NN", placeholder=True)
        sc.strand("dna", [fragment, top_end], mod5="p",
                  label="INFERRED complete SEQXE handle-removal product")
        sc.anneal("cut_bottom", [other, bottom_end], to="dna",
                  pair=(other.name, fragment.name), mod5="p")
        sc.overhang("dna", top_end.name, polarity="3-prime", owner="substrate",
                    text="3′ two-base overhang")
        sc.overhang("cut_bottom", bottom_end.name, polarity="3-prime", owner="substrate",
                    text="3′ two-base overhang")
        sc.strand("carried", [role("possible carried genomic originals and residual primers; class recovery unassigned")],label="independent possible carried originals")
    elif stage in {"ligated", "pcr"}:
        sc = ligated_forks(label) if stage == "ligated" else amplified_duplex(label)
        sc.strand("carried", [role("possible carried original DNA, unligated products and residual primers/adaptors; class recovery unassigned")],label="independent possible co-carried molecular populations")
    else:
        raise ValueError(stage)
    return sc


def protocol_graph():
    g=ProtocolGraph("scRepli-seq",authority=AUTHORITY)
    # Explicit source mapping stays local and is not derived from whatever nodes exist.
    reviewed=["sorted_cells","separate_cells"]
    inputs=Scene()
    inputs.strand("s",[role("one sorted S-phase cell genome")],label="independent S-phase cell")
    inputs.strand("g1",[role("one separately sorted G1 control genome")],label="independent G1 control cell")
    cells=g.input("sorted_cells","separately sorted S-phase and G1 cells (Steps17–18)",M.BIOLOGICAL,state=inputs,primary=True)
    s=g.product("s_cell","individual S-phase cell",M.MOLECULAR,state=state("S-phase","cell"))
    g1=g.product("g1_cell","individual G1 control cell",M.MOLECULAR,state=state("G1","cell"))
    g.react("separate_cells","Keep independently sorted cells in separate wells throughout preparation",K.SPLIT,((cells,I.TEMPLATE),),(s,g1),changes_molecule=False)

    def branch(prefix,cell,label):
        def inp(key,text,kind,**kw):
            key=prefix+"_"+key; reviewed.append(key)
            return g.input(key,label+": "+text,kind,**kw)
        def prod(key,text,stage=None,kind=M.MOLECULAR):
            return g.product(prefix+"_"+key,label+": "+text,kind,state=state(label,stage) if stage else None)
        def react(key,text,kind,ins,outs,**kw):
            key=prefix+"_"+key; reviewed.append(key)
            return g.react(key,text+" ("+label+")",kind,ins,outs,**kw)
        def unresolved(x,why):
            g.mark_terminal(Terminal(x.id,Disposition.UNRESOLVED,why))
        def cleanup(key,x,description,stage):
            beads=inp(key+"_reagent",description,M.SELECTION)
            y=prod(key+"_retained","physical retained cleanup fraction",stage)
            waste=prod(key+"_waste","removed supernatant/washes; molecular composition not fully assigned",kind=M.WASTE)
            react(key,"Recover source bead-bound DNA fraction",K.CLEANUP,((x,I.TEMPLATE),(beads,I.SELECTION)),(y,waste),changes_molecule=False)
            g.discard(waste,"Physical supernatant/washes removed. Individual original/daughter/primer class recovery is not inferred.")
            return y
        def aliquot(key,x,amount,stage):
            y=prod(key,"source aliquot "+amount,stage)
            rest=prod(key+"_remainder","remaining source material; quantity and subsequent use unassigned",stage)
            react(key+"_split","Allocate "+amount+" for the next source operation",K.SPLIT,((x,I.TEMPLATE),),(y,rest),changes_molecule=False)
            unresolved(rest,"Remainder is physically separate from selected aliquot; subsequent storage/use unassigned.")
            return y
        lysis=inp("lysis","6 µl Single Cell Lysis & Fragmentation Buffer with proteinase K; 55 °C 1 h, 99 °C 4 min",M.CONDITION)
        x=prod("fragmented","heat-fragmented genomic DNA","fragmented")
        react("lyse","Lyse and heat-fragment single-cell genomic DNA",K.FRAGMENTATION,((cell,I.TEMPLATE),(lysis,I.CONDITION)),(x,))
        prep=inp("seqplex_prep","SeqPlex Library Preparation Buffer/Enzyme",M.CATALYST)
        prep_program=inp("seqplex_prep_program","95 °C 2 min, then 16/24/37 °C 20 min each, 75 °C 5 min (Steps 20–22)",M.CONDITION)
        pre=prod("preamp","native pre-amplification population","preamp")
        react("preamp_step", "Copy DNA fragments with SeqPlex pre-amplification reagents",
              K.EXTENSION, ((x,I.TEMPLATE),(prep,I.CATALYST),(prep_program,I.CONDITION)), (pre,),
              reason="The kit describes semi-degenerate priming and strand displacement; "
                     "the ordered oligos and individual copied strands remain unassigned.",
              source=SEQPLEX_SOURCE + "; " + AUTHORITY)
        mix = inp("wga_mix", "5× SeqPlex Amplification Mix", M.MOLECULAR, source=SEQPLEX_SOURCE)
        primer = g.product(prefix + "_wga_primer",
                           label + ": INFERRED universal SeqPlex end primer in the amplification mix",
                           M.OLIGO, state=seqxe_primer(), inferred=True, source=SEQXE_SOURCE)
        other_mix = prod("wga_mix_components", "Other components of the same amplification mix",
                         kind=M.CONDITION)
        react("wga_components", "Identify the universal primer contribution of the 5× mix",
              K.GENERIC, ((mix,I.TEMPLATE),), (primer,other_mix), changes_molecule=False,
              source=SEQPLEX_SOURCE)
        enzyme = inp("wga_polymerase", "DNA Polymerase for SeqPlex", M.CATALYST)
        wga=prod("wga","SeqPlex WGA population","wga")
        react("wga_step", "Whole-genome amplify for 24 cycles with the universal primer (Steps 23–25)",
              K.PCR, ((pre,I.TEMPLATE),(primer,I.STRUCTURAL),(other_mix,I.CONDITION),
                      (enzyme,I.CATALYST)), (wga,),
              geometry=PCRGeometry.unavailable(
                  pre.state, symmetric_species=True,
                  reason="One universal primer species primes both ends. Its sequence is inferred from the "
                         "Step 82 read prediction; Sigma-Aldrich does not print the SeqPlex oligos, and the "
                         "pre-amplified strands are drawn as populations, so the sites are not placed."),
              source=SEQPLEX_SOURCE + "; " + AUTHORITY)
        x=cleanup("wga_cleanup",wga,"1.7×AMPure XP;Steps26–32","wga")
        x=aliquot("digestion_input",x,"500–800ng (Step34)","wga")
        eco=inp("eco57i","Primer Removal Enzyme Eco57I / Buffer / Solution",M.CATALYST)
        eco_program=inp("eco57i_program","37 °C 1 h, then 65 °C 20 min (Step 35)",M.CONDITION)
        dna=prod("digested","Eco57I-digested WGA genomic population","digested")
        cuts=g.product(prefix+"_cut_adaptors",label+": INFERRED released SEQXE adaptor ends (universal region, Eco57I site, 16/14 nt beyond)",
                       M.MOLECULAR,state=released_seqxe_adaptor(),inferred=True,
                       source=SEQXE_SOURCE+"; Eco57I CTGAAG(16/14); ~40-bp digested adaptors (Steps 36–43)")
        react("digest", "INFERRED — digest universal SEQXE adaptors", K.DIGESTION,
              ((x, I.TEMPLATE), (eco, I.CATALYST), (eco_program, I.CONDITION)), (dna, cuts),
              source=SEQPLEX_SOURCE + "; " + AUTHORITY)
        beads=inp("adaptor_removal_reagent","1.8×AMPure XP;repeat if~40bp fragments remain;Steps36–43",M.SELECTION)
        x=prod("adaptor_removed","retained100–500bp WGA population; residual handles possible","digested")
        waste=prod("adaptor_removal_waste","physical supernatant/washes including digested SEQXE adaptors",kind=M.WASTE)
        react("adaptor_cleanup","Physically deplete short digested adaptors",K.CLEANUP,((dna,I.TEMPLATE),(cuts,I.TEMPLATE),(beads,I.SELECTION)),(x,waste),changes_molecule=False)
        g.discard(waste,"Source short-adaptor depletion; incomplete recovery is allowed (Step43 repeat). Computational SEQXE trimming later does not remove molecules.")
        x=aliquot("end_repair_input",x,"20–40ng (Step44)","digested")
        repair=inp("repair_mix","KAPA LTP End Repair Enzyme Mix",M.CATALYST)
        repair_program=inp("repair_program","20 °C 30 min",M.CONDITION)
        y=prod("repaired","native end-repaired WGA DNA","repaired")
        react("end_repair","End repair source WGA aliquot",K.END_REPAIR,((x,I.TEMPLATE),(repair,I.CATALYST),(repair_program,I.CONDITION)),(y,))
        x=cleanup("repair_cleanup",y,"1.7×AMPure XP;retain beads for on-bead A-tailing;Steps46–50","repaired")
        tail=inp("tail_mix","KAPA LTP A-Tailing Enzyme/Buffer on beads",M.CATALYST)
        tail_program=inp("tail_program","30 °C 30 min",M.CONDITION)
        y=prod("tailed","native A-tailed population with representative dA overhangs","tailed")
        react("a_tail","A-tail DNA on the retained beads",K.TAILING,((x,I.TEMPLATE),(tail,I.CATALYST),(tail_program,I.CONDITION)),(y,))
        x=cleanup("tail_cleanup",y,"1.8×PEG/NaCl,retain beads;Steps53–57","tailed")
        adapter_end = nextflex_adapter(label)
        adapter = inp("adaptor", "NEXTflex DNA Barcodes–48, 1 µL of 5 µM adapter",
                      M.ADAPTER, state=adapter_end, inferred=True, source=NEXTFLEX_SOURCE)
        ligase=inp("ligase","KAPA LTP DNA Ligase",M.CATALYST)
        ligation_program=inp("ligation_program","20 °C 15 min",M.CONDITION)
        y=prod("ligated","native NEXTflex-ligated reaction","ligated")
        react("ligation","Ligate native source single-index NEXTflex adaptor",K.LIGATION,((x,I.TEMPLATE),(adapter,I.STRUCTURAL),(ligase,I.CATALYST),(ligation_program,I.CONDITION)),(y,),geometry=AdapterLigationGeometry.known(
                  "cohesive", x.state, adapter_end,
                  statement="The source on-bead dA tail and the ordered NEXTflex 514104 arms "
                            "support the complementary 3′-A/3′-T contact. The illustrated retained "
                            "class assumes successful sealing at both ends."))
        x=cleanup("ligation_cleanup",y,"1.0×PEG/NaCl;elute11µlBufferEB;Steps60–65","ligated")
        q=prod("qpcr_input","1.5µl ligated eluate for real-time cycle determination","ligated")
        bulk=prod("bulk_input","7µl ligated eluate for library PCR","ligated")
        reserve=prod("eluate_remainder","remaining ligated eluate; subsequent use unassigned","ligated")
        react("pcr_allocation","Allocate distinct1.5µl diagnostic and7µl bulk-PCR aliquots from11µl eluate",K.SPLIT,((x,I.TEMPLATE),),(q,bulk,reserve),changes_molecule=False)
        unresolved(reserve,"Unused eluate after the two specified aliquots; no disposal is asserted.")
        tpc_source = AUTHORITY + "; Reagent Setup (TPC primer mix), Procedure Steps 66 and 70"
        tpc_stock = inp("tpc_working_mix", "10 µM TPC working primer mix",
                        M.MOLECULAR, source=tpc_source)
        diagnostic_mix = prod("diagnostic_primer_mix", "0.35 µL TPC mix for diagnostic PCR")
        production_mix = prod("production_primer_mix", "0.5 µL TPC mix for library PCR")
        primer_reserve = prod("primer_mix_reserve", "Working mix outside the two allocations")
        react("allocate_tpc_mix", "Dispense separate portions of the TPC working mix",
              K.SPLIT, ((tpc_stock, I.TEMPLATE),), (diagnostic_mix, production_mix, primer_reserve),
              changes_molecule=False, source=tpc_source)
        unresolved(primer_reserve, "The protocol does not state what happens to the TPC working mix left after the two portions.")

        def tpc_components(stock, inventory_id, part_prefix):
            first = g.product(prefix + part_prefix + "_tpc1", "TPC1 in the dispensed working mix",
                              M.OLIGO, state=tpc("TPC1"))
            second = g.product(prefix + part_prefix + "_tpc2", "TPC2 in the dispensed working mix",
                               M.OLIGO, state=tpc("TPC2"))
            react(inventory_id, "Identify primer components in the same dispensed portion",
                  K.GENERIC, ((stock, I.TEMPLATE),), (first, second),
                  changes_molecule=False, source=tpc_source)
            return first, second

        def retained_tpc2_contact(template, primer):
            return StrandPCRGeometry(
                template.state,
                tuple(PCRStrandContact(strand, primer.id, primer.state, len(primer.state))
                      for strand in ("ligated top", "ligated bottom")),
                PCR_CONTACT_SCOPE,
            )

        qf, qr = tpc_components(diagnostic_mix, "diagnostic_tpc_components", "_diagnostic")
        pf, pr = tpc_components(production_mix, "tpc_mix_components", "")
        diagnostic_water = inp("qpcr_water", "3.15 µL water added separately to the diagnostic PCR", M.CONDITION,
                               source=AUTHORITY + "; Procedure Step 66")
        def mix_components(stock_id, label, scope):
            stock = inp(stock_id, label, M.MOLECULAR, source=scope)
            enzyme = prod(stock_id + "_polymerase", "Polymerase contribution in this stock", kind=M.CATALYST)
            other = prod(stock_id + "_other", "Other co-present contributions in this stock")
            react(stock_id + "_inventory", "Identify components supplied together",
                  K.GENERIC, ((stock, I.TEMPLATE),), (enzyme, other),
                  changes_molecule=False, source=scope)
            return enzyme, other
        diagnostic_source = AUTHORITY + "; Procedure Steps 66–69"
        qenzyme, qother = mix_components("qpcr_mix", "5.0 µL 2× KK2702 HiFi HotStart real-time PCR master mix",
                                         diagnostic_source)
        qprogramme = inp("qpcr_programme", "Real-time assay programme from Step 68",
                         M.CONDITION, source=diagnostic_source)
        qc=prod("qpcr_product","Amplified analytical aliquot with its fluorescence trace","pcr",kind=M.QC)
        react("qpcr","Amplify the diagnostic aliquot and record the fluorescence trace",K.PCR,
              ((q,I.TEMPLATE),(qf,I.STRUCTURAL),(qr,I.STRUCTURAL),(qenzyme,I.CATALYST),
               (qother,I.STRUCTURAL),(diagnostic_water,I.CONDITION),(qprogramme,I.CONDITION)),(qc,),
              geometry=retained_tpc2_contact(q, qr),
              source=diagnostic_source)
        standard = inp("qpcr_standard", "Standard 2 fluorescence threshold measured in separate control wells",
                       M.CONDITION, source=diagnostic_source)
        cycle_choice = prod("production_cycle_choice",
                            "Production cycle count from the Standard 2 threshold and the 5–7 cycle limits",
                            kind=M.CONDITION)
        assayed = prod("diagnostic_assayed", "Assayed diagnostic DNA", "pcr", kind=M.QC)
        react("interpret_qpcr", "Select the production cycles from the standard 2 threshold",
              K.GENERIC, ((qc,I.TEMPLATE),(standard,I.CONDITION)), (assayed,cycle_choice), changes_molecule=False,
              source=AUTHORITY + "; Procedure Steps 68–71")
        g.mark_terminal(Terminal(assayed.id,Disposition.QC,
                                 "Physically separate diagnostic PCR aliquot; not returned to bulk library."))
        _, tpc1_copy = tpc_daughters(label)
        g.annotate(DetailView(bulk.id, "TPC1 contact in the TPC2 daughter",
                              PCR_CONTACT_SCOPE, state=tpc1_copy.rows()))
        enzyme, mix_other = mix_components("pcr_mix", "7.5 µL KAPA HiFi HotStart ReadyMix KK2602",
                                           AUTHORITY + "; Procedure Steps 70–71")
        program = inp("production_pcr_program", "Production cycling conditions from Procedure Step 71",
                      M.CONDITION, source=AUTHORITY + "; Procedure Step 71")
        amplified=prod("pcr_product","TPC-initiated library daughters and possible carried originals","pcr")
        react("library_pcr","Amplify separate bulk-library aliquot with TPC1/TPC2",K.PCR,
              ((bulk,I.TEMPLATE),(pf,I.STRUCTURAL),(pr,I.STRUCTURAL),(enzyme,I.CATALYST),
               (mix_other,I.STRUCTURAL),(program,I.CONDITION),(cycle_choice,I.CONDITION)),(amplified,),
              geometry=retained_tpc2_contact(bulk, pr))
        x=cleanup("post_pcr_cleanup",amplified,"0.9×AMPure XP;repeat if adaptor dimers remain;Steps72–78","pcr")
        library=prod("library","individual indexed library retained for pooled sequencing","pcr",kind=M.LIBRARY)
        qc=prod("final_library_qc","Material for library size and concentration checks",kind=M.QC)
        react("library_recovery","Allocate material for size and concentration checks",
              K.SPLIT,((x,I.TEMPLATE),),(qc,library),changes_molecule=False)
        qc_source = AUTHORITY + "; Procedure Step 78"
        assay_methods = inp("final_library_qc_methods",
                            "MultiNA or TapeStation sizing; Qubit, PicoGreen, TapeStation or real-time PCR quantification",
                            M.CONDITION)
        assessment = prod("final_library_assessment", "Library size and concentration assessment", kind=M.QC)
        react("assess_final_library", "Check the indexed library size and concentration",
              K.GENERIC, ((qc,I.TEMPLATE),(assay_methods,I.CONDITION)), (assessment,),
              changes_molecule=False, source=qc_source)
        g.mark_terminal(Terminal(assessment.id, Disposition.QC,
                                "The protocol lists alternative assays. Sample volumes are unspecified."))
        peers = inp("pool_peers", "Other independently indexed cell libraries; lane assignment open",
                    M.LIBRARY)
        pool = g.product(prefix + "_pooled_cell_libraries",
                         "Representative sequencing pool containing the selected " + label + " library",
                         M.LIBRARY, state=library.state)
        react("pool_for_sequencing", "Combine selected cell libraries for sequencing",
              K.POOL, ((library,I.TEMPLATE),(peers,I.TEMPLATE)), (pool,), changes_molecule=False)
        loading_source = AUTHORITY + "; Procedure Step 79 and HiSeq 1500 equipment"
        sequencer = inp("hiseq_1500", "HiSeq 1500 receiving the indexed-cell pool",
                        M.CONDITION, source=loading_source)
        submitted = g.product(prefix + "_sequencing_pool", "Cell-library pool submitted to the HiSeq 1500",
                              M.LIBRARY, state=pool.state)
        react("submit_pool", "Present the retained indexed-cell pool to the HiSeq 1500",
              K.GENERIC, ((pool,I.TEMPLATE),(sequencer,I.CONDITION)), (submitted,),
              changes_molecule=False, source=loading_source)
        reviewed.extend((library.id, pool.id, submitted.id))
        g.sequence(submitted, SequencingPlan(
            library=final_library(label), primers=SEQ_PRIMERS,
            acquired_roles=("Read 1", "Index 1 (i7)"), read_lengths={"Read 1": 80},
            read_uses={"Read 1": "include", "Index 1 (i7)": "demultiplex"},
            limitation="The published HiSeq 1500 example uses 80 bases. Step 79 recommends "
                       "longer reads. The depicted library enters a representative pool. "
                       "The source describes approximately 40 cell libraries per lane. Actual "
                       "pool membership, acquired index cycles and the exact index member remain open."
        ))
    branch("s_phase",s,"S-phase cell")
    branch("g1",g1,"G1 control")
    g.declare_reviewed_scope(reviewed,AUTHORITY)
    return g.require_publishable()


SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"])


def oligos():
    yield oligo("Catalogue NEXTflex 514104 P5-side arm", p5_arm())
    yield oligo("Catalogue NEXTflex 514104 indexed arm", p7_complement_arm("S-phase cell"))
    yield "TPC1 5′-AATGATACGGCGACCACCGA*G-3′ (* terminal phosphorothioate, study Reagents)"
    yield "TPC2 5′-CAAGCAGAAGACGGCATACGA*G-3′ (* terminal phosphorothioate, study Reagents)"


SPEC = SimpleNamespace(NOTES="01_screpli_seq.html")
