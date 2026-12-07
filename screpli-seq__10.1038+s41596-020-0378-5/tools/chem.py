"""Miura2020 source-owned scRepli-seq: independent cells and native library states."""
from types import SimpleNamespace
from chemdraw import Construct, Scene, Segment, feature, revcomp
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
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
CAVEAT = "The matched NEXTflex catalogue manual supports a representative duplex end and regional TPC footprints. Exact study adapter members, universal SeqPlex primer sequences, native cut coordinates, residual handles and complete first-cycle PCR geometry remain unassigned. The predicted SEQXE and single-index trimming patterns are analysis observations, not synthesized oligos or a measured index width. No canonical TruSeq shell is substituted. Independent original DNA and modified-primer-derived PCR daughters remain distinct; component-specific cleanup recovery is unresolved."
TPC1 = "AATGATACGGCGACCACCGAG"
TPC2 = "CAAGCAGAAGACGGCATACGAG"
def sample_index(label):
    key = {"S-phase cell": "s_phase_index", "G1 control": "g1_index"}[label]
    return feature(key, "sample_index", "unknown", group=key,
                   note="Native ligated NEXTflex index identifies this individual cell library; placement, width and member unassigned")


def role(name, *, molecular_feature=None):
    return Segment(name, "[" + name + "]", placeholder=True, feature=molecular_feature)


def tpc(name):
    seq = {"TPC1": TPC1, "TPC2": TPC2}[name]
    return Construct([Segment(name, seq, note="Source Reagents: phosphorothioate bond immediately before terminal G; HPLC grade")],name=name)


NEXTFLEX_TOP = "AATGATACGGCGACCACCGAGATCTACACCTCTTTCCCTACACGACGCTCTTCCGATCT"
NEXTFLEX_BOTTOM_PREFIX = "GATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
NEXTFLEX_BOTTOM_SUFFIX = "ATCTCGTATGCCGTCTTCTGCTTG"


def nextflex_adapter():
    # The manufacturer diagram and oligo table constrain one regional T/A
    # interface. The selected index and terminal modification inventory do not.
    stem = 12
    tip = Segment("adapter 3′ thymidine", NEXTFLEX_TOP[-1:], inferred=True)
    ready = Scene()
    ready.strand("adapter", [
        Segment("P5 arm", NEXTFLEX_TOP[:-stem-1], inferred=True),
        Segment("adapter stem A", NEXTFLEX_TOP[-stem-1:-1], inferred=True),
        tip,
    ], label="INFERRED representative NEXTflex 514104 adapter")
    ready.anneal("adapter opposite", [
        Segment("adapter stem B", NEXTFLEX_BOTTOM_PREFIX[:stem], inferred=True),
        Segment("unpaired Read 2 arm", NEXTFLEX_BOTTOM_PREFIX[stem:], inferred=True),
        Segment("catalogue i7 window", "N" * 6, placeholder=True, inferred=True),
        Segment("distal P7 arm", NEXTFLEX_BOTTOM_SUFFIX, inferred=True),
    ], to="adapter", pair=("adapter stem B", "adapter stem A"),
       unpaired=("unpaired Read 2 arm", "catalogue i7 window", "distal P7 arm"))
    ready.ligation_end("adapter", tip.name, kind="cohesive", polarity="3-prime")
    return ready


def nextflex_tpc_footprint(name):
    if name == "TPC1":
        window = revcomp(NEXTFLEX_TOP[:len(TPC1)])
        label = "INFERRED window copied from the catalogue P5 arm"
    elif name == "TPC2":
        window = NEXTFLEX_BOTTOM_SUFFIX[-len(TPC2):]
        label = "INFERRED window on the catalogue P7-complement strand"
    else:
        raise ValueError(f"Unknown TPC primer {name!r}")
    scene = Scene()
    scene.strand("template", [Segment("adapter window", window, inferred=True)], label=label)
    scene.anneal("primer", list(tpc(name)), to="template", pair=(name, "adapter window"))
    return scene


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
        fragment = Segment(label + " WGA duplex interior", "X" * 24, placeholder=True)
        if stage == "repaired":
            sc = Scene.duplex([fragment], label="Representative blunt end-repaired DNA")
        else:
            sc = dA_tailed_scene(EndPreparedDuplex(Construct([fragment]),
                                                   five_prime_phosphate=False),
                                 label="Representative dA-tailed WGA DNA")
        sc.strand("carried", [role("Possible carried genomic originals and residual primers")],
                  label="Independent possible carried populations")
    elif stage == "digested":
        fragment = Segment(label + " WGA duplex interior", "X" * 24, placeholder=True)
        other = Segment("complementary WGA duplex interior", "X" * 24, placeholder=True)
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
        if stage=="ligated":
            sc.strand("native", [role(label+" native NEXTflex-indexed WGA DNA; full strand ends, junctions, residual SEQXE and index position/width unassigned", molecular_feature=sample_index(label))],label="native ligated DNA; feature belongs to this polymer population, coordinates unassigned")
            sc.strand("local_join", [
                role("representative recipient flank"),
                Segment("recipient dA", "A", inferred=True),
                Segment("adapter-side window", NEXTFLEX_BOTTOM_PREFIX[:12], inferred=True),
                Segment("catalogue distal Read 2 arm", NEXTFLEX_BOTTOM_PREFIX[12:], inferred=True),
                Segment("unassigned catalogue index member", "N" * 6, placeholder=True,
                        inferred=True, feature=sample_index(label)),
                Segment("catalogue P7-complement arm", NEXTFLEX_BOTTOM_SUFFIX, inferred=True),
            ], label="INFERRED local ligation product; complete junction population unassigned")
            sc.junction("local_join", "recipient dA", "adapter-side window",
                        "recipient 3′ end joined to adapter 5′ end")
            sc.note("local_join", "The catalogue adapter orientation is retained on this "
                    "regional product. The actual index member, whole native geometry "
                    "and occupied PCR sites remain unassigned.")
        else:
            for name in ("TPC1","TPC2"):
                sc.strand(name,list(tpc(name))+[role(label+" extended ordinary DNA copy; native insert/distal end and index position unassigned",molecular_feature=sample_index(label))],label=name+"-initiated physical daughter; terminal primer bond remains phosphorothioate")
            sc.note("TPC1", "Physical supplied primers retain their phosphorothioate bond upon extension. Copying the opposite template makes ordinary DNA and does not copy backbone modifications; these rows do not assert annealed strand geometry.")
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
        lysis=inp("lysis","6µl Single Cell Lysis & Fragmentation Buffer plus proteinase K;55°C1h,99°C4min",M.CONDITION)
        x=prod("fragmented","heat-fragmented genomic DNA","fragmented")
        react("lyse","Lyse and heat-fragment single-cell genomic DNA",K.FRAGMENTATION,((cell,I.TEMPLATE),(lysis,I.CONDITION)),(x,))
        prep=inp("seqplex_prep","SeqPlex Library Preparation Buffer/Enzyme;95°C2min then16/24/37°C20min each,75°C5min",M.CATALYST)
        pre=prod("preamp","native pre-amplification population","preamp")
        react("preamp_step", "Copy DNA fragments with SeqPlex pre-amplification reagents",
              K.EXTENSION, ((x,I.TEMPLATE),(prep,I.CATALYST)), (pre,),
              reason="The kit describes semi-degenerate priming and strand displacement; "
                     "the ordered oligos and individual copied strands remain unassigned.",
              source=SEQPLEX_SOURCE + "; " + AUTHORITY)
        mix = inp("wga_mix", "5× SeqPlex Amplification Mix", M.MOLECULAR, source=SEQPLEX_SOURCE)
        primer = prod("wga_primer", "Universal SeqPlex PCR primer in the amplification mix",
                      kind=M.OLIGO)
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
                  reason="The SeqPlex pre-amplified material carries the kit-defined universal end regions. "
                         "One universal primer species is used here. The exact ordered primer, occupied sites and native first-copy geometry remain open."),
              source=SEQPLEX_SOURCE + "; " + AUTHORITY)
        x=cleanup("wga_cleanup",wga,"1.7×AMPure XP;Steps26–32","wga")
        x=aliquot("digestion_input",x,"500–800ng (Step34)","wga")
        eco=inp("eco57i","Primer Removal Enzyme Eco57I / Buffer / Solution;37°C1h,65°C20min",M.CATALYST)
        dna=prod("digested","Eco57I-digested WGA genomic population","digested")
        cuts=prod("cut_adaptors","released~40bp SEQXE adaptor polymers; exact strands/cut coordinates unassigned")
        react("digest", "INFERRED — digest universal SEQXE adaptors", K.DIGESTION,
              ((x, I.TEMPLATE), (eco, I.CATALYST)), (dna, cuts),
              source=SEQPLEX_SOURCE + "; " + AUTHORITY)
        beads=inp("adaptor_removal_reagent","1.8×AMPure XP;repeat if~40bp fragments remain;Steps36–43",M.SELECTION)
        x=prod("adaptor_removed","retained100–500bp WGA population; residual handles possible","digested")
        waste=prod("adaptor_removal_waste","physical supernatant/washes including digested SEQXE adaptors",kind=M.WASTE)
        react("adaptor_cleanup","Physically deplete short digested adaptors",K.CLEANUP,((dna,I.TEMPLATE),(cuts,I.TEMPLATE),(beads,I.SELECTION)),(x,waste),changes_molecule=False)
        g.discard(waste,"Source short-adaptor depletion; incomplete recovery is allowed (Step43 repeat). Computational SEQXE trimming later does not remove molecules.")
        x=aliquot("end_repair_input",x,"20–40ng (Step44)","digested")
        repair=inp("repair_mix","KAPA LTP End Repair Enzyme Mix;20°C30min",M.CATALYST)
        y=prod("repaired","native end-repaired WGA DNA","repaired")
        react("end_repair","End repair source WGA aliquot",K.END_REPAIR,((x,I.TEMPLATE),(repair,I.CATALYST)),(y,))
        x=cleanup("repair_cleanup",y,"1.7×AMPure XP;retain beads for on-bead A-tailing;Steps46–50","repaired")
        tail=inp("tail_mix","KAPA LTP A-Tailing Enzyme/Buffer on beads;30°C30min",M.CATALYST)
        y=prod("tailed","native A-tailed population with representative dA overhangs","tailed")
        react("a_tail","A-tail DNA on the retained beads",K.TAILING,((x,I.TEMPLATE),(tail,I.CATALYST)),(y,))
        x=cleanup("tail_cleanup",y,"1.8×PEG/NaCl,retain beads;Steps53–57","tailed")
        adapter=inp("adaptor","NEXTflex DNA Barcodes–48 index adaptor, 1 µl of 5 µM stock; exact member unassigned",M.ADAPTER)
        adapter_end = nextflex_adapter()
        ligase=inp("ligase","KAPA LTP DNA Ligase;20°C15min",M.CATALYST)
        y=prod("ligated","native NEXTflex-ligated reaction","ligated")
        react("ligation","Ligate native source single-index NEXTflex adaptor",K.LIGATION,((x,I.TEMPLATE),(adapter,I.STRUCTURAL),(ligase,I.CATALYST)),(y,),geometry=AdapterLigationGeometry.known(
                  "cohesive", x.state, adapter_end,
                  statement="Source on-bead dA-tail geometry and the NEXTflex 514104 manual Fig. 2 "
                            "support the representative cohesive end. Native full adapter, index "
                            "member, terminal modifications and precise seal occupancy remain open."))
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
        unresolved(primer_reserve, "Further use of any remaining primer stock is unassigned.")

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
                (PCRStrandContact("local_join", primer.id, primer.state, len(primer.state)),),
                "The written TPC2 order pairs to the retained catalogue-based P7-complement "
                "window on this aliquot. The TPC1 contact and full native first-cycle geometry remain open.",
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
        for primer in ("TPC1", "TPC2"):
            g.annotate(DetailView(bulk.id, "INFERRED — "+primer+" footprint on a NEXTflex window",
                                  "This regional pairing leaves whole first-cycle geometry open.",
                                  state=nextflex_tpc_footprint(primer)))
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
            acquired_roles=("Read 1","Index 1 (i7)"), read_lengths={"Read 1":80},
            limitation="Published HiSeq 1500 single-read example uses 80 bases; "
            "Step 79 recommends longer reads. "
            "The depicted indexed cell library enters a representative pool. The source "
            "describes approximately 40 cell libraries per lane, with actual membership "
            "and joint assignment of the S-phase and G1 examples open. Index cycles "
            "and native primer sites remain unassigned. Demultiplexing, read trimming "
            "and G1 normalization are downstream computational steps. The GSE138634 G1 sample "
            "GSM4114723 (SRX6969063) supports the HiSeq 1500 instrument. Its processing "
            "note about using only R1 when paired reads exist does not establish a paired "
            "acquisition for the 80-base protocol example."))
    branch("s_phase",s,"S-phase cell")
    branch("g1",g1,"G1 control")
    g.declare_reviewed_scope(reviewed,AUTHORITY)
    return g.require_publishable()


def oligos():
    return ("TPC1:5′-AATGATACGGCGACCACCGA*G-3′ (*terminal phosphorothioate;Reagents)",
            "TPC2:5′-CAAGCAGAAGACGGCATACGA*G-3′ (*terminal phosphorothioate;Reagents)")

SPEC=SimpleNamespace(TITLE=TITLE,NOTES="01_screpli_seq.html",SOURCE=SOURCE,SUMMARY=SUMMARY,
    CAVEAT=CAVEAT,FINAL_LIBRARY=None,SEQ_PRIMERS=(),protocol_graph=protocol_graph,oligos=oligos,
    SEQUENCING_ENDING="Native individual NEXTflex–48 libraries;published80bp single-read HiSeq1500 example; index cycles unassigned.",
    READ_SPECS=(sp.read_spec("Read 1",80,"Genomic WGA DNA;possible residual SEQXE;computational trimming then G1-normalized copy number","include"),sp.read_spec("Index 1 (i7)",None,"Ligated sample index identifies one cell library;native width and cycle count unassigned","demultiplex")))
