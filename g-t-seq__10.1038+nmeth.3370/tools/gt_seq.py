"""Macaulay et al. G&T-seq separation and branch model."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
import illumina as il
import nextera as nx
from tagmentation import compact_gapped_duplex, loaded_tn5_adapter
from protocol_graph import (Disposition, Highlight, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)
from protocol_model import molecule,role
import seqprimers as sp

TITLE="G&T-seq — separate genome and transcriptome from one cell"
NOTES="01_g-t-seq.html"
SOURCE=('Defining source: <a href="https://doi.org/10.1038/nmeth.3370">Macaulay et al., <i>Nature Methods</i> (2015)</a>; '
        '<a href="https://zenodo.org/records/895966">accepted author manuscript with Online Methods (Zenodo 895966)</a>; '
        '<a href="https://www.pure.ed.ac.uk/ws/files/181359881/Separation_and_parallel_sequencing_of_the_genomes_and_transcriptomes_of_single_cells_using_G_T_seq.pdf">authors\' detailed protocol, <i>Nature Protocols</i> (2016)</a>.')
SUMMARY=("The transcriptome library reports cDNA, and the genome library reports amplified genomic DNA "
         "from the same cell. The selected Nextera XT route pools individually barcoded libraries for "
         "HiSeq 2500 fast mode or MiSeq. The original does not assign individual read cycles to these branches.")
CAVEAT="G&T-seq separates one cell into genome and transcriptome branches. The original 2015 Online Methods print the capture, template-switch and PCR oligos. Their TSO is AAGCAGTGGTATCAACGCAGAGTACrGrG+G (accepted-manuscript Online Methods, extracted lines 336–337); the authors' 2016 detailed protocol prints AAGCAGTGGTATCAACGCAGAGTACATrGrG+G (oligo list lines 652–653), adding AT immediately before rGrG+G. The model uses the 2015 value for this defining version; the 2016 recipe is a separately scoped later version, not a correction or replacement of the defining2015 oligo. Downstream selected Nextera XT index members and WGA kit-specific oligos still need source checks. INFERRED — the template-switch panel draws untemplated C additions pairing with the TSO rGrG+G end; that mechanism and its length are not printed. The drawn capture oligo and TSO residues are the printed 2015 oligos."
CAPTURE_HANDLE="AAGCAGTGGTATCAACGCAGAGTAC"
CAPTURE_POLYT="T"*30
TSO_DNA="AAGCAGTGGTATCAACGCAGAGTAC"
TSO_WRITTEN=TSO_DNA+"rGrG+G"
TSO_2016="AAGCAGTGGTATCAACGCAGAGTACATrGrG+G"
ISPCR="AAGCAGTGGTATCAACGCAGAGT"
XT_ORDERS = "Illumina Adapter Sequences 1000000002694 v00 pp. 10–13"
XT_PRIMERS = tuple(sp.NEXTERA[role] for role in ("R1", "I1", "I2", "R2"))
SEQUENCING_UNAVAILABLE = (
    "These contacts follow the named Nextera XT families. The 2015 Methods report HiSeq 2500 fast mode "
    "or MiSeq. The actual index members, acquired mates and index reads, and cycle counts remain unassigned."
)


def tag_arms(arm, side):
    return [Segment(side, arm, side, inferred=True),
            Segment("mosaic end", nx.ME, "me", inferred=True)]


def xt_fragment(origin):
    """Model the dual-arm class of one interior Nextera XT fragment."""
    core = Segment(origin + " insert interior", "X" * 34, placeholder=True)
    left = Segment("left stagger", "X" * nx.TAGMENTATION_GAP, placeholder=True)
    right = Segment("right stagger", "X" * nx.TAGMENTATION_GAP, placeholder=True)
    s5, s7 = tag_arms(nx.S5, "s5"), tag_arms(nx.S7, "s7")
    tagged = Scene()
    tagged.strand("top", [*s5, left, core], label="Transferred s5 strand")
    tagged.anneal("bottom", [*s7, *complement_segments([core, right])], to="top",
                  pair=(core.name + "'", core.name), label="Transferred s7 strand")
    for short, parent in (("left short adapter", "top"), ("right short adapter", "bottom")):
        tagged.anneal(short, [Segment("mosaic-end complement", nx.ME_RC, "me")],
                      to=parent, pair=("mosaic-end complement", "mosaic end"),
                      above=parent == "bottom")
    compact_gapped_duplex(tagged, top="top", bottom="bottom", left_short="left short adapter",
                         right_short="right short adapter", gap_nt=nx.TAGMENTATION_GAP)
    filled = Scene.duplex([*s5, left, core, right, *complement_segments(s7)],
                          label="Gap-filled " + origin + " fragment")
    return tagged, filled


def xt_indexed(duplex, branch):
    i5 = Construct([
        Segment("P5", il.P5, "p5", inferred=True),
        Segment("i5", "N" * 8, "cbc", placeholder=True,
                feature=feature(branch + "_i5", "sample_index", "unknown")),
        Segment("s5", nx.S5, "s5", inferred=True),
    ], name="Nextera XT i5 primer family")
    i7 = Construct([
        Segment("P7", il.P7, "p7", inferred=True),
        Segment("i7", "N" * 8, "cbc", placeholder=True,
                feature=feature(branch + "_i7", "sample_index", "unknown")),
        Segment("s7", nx.S7, "s7", inferred=True),
    ], name="Nextera XT i7 primer family")
    geometry = StrandPCRGeometry(duplex, (
        PCRStrandContact("bottom", branch + "_xt_carried_i5", i5, len(nx.S5)),
        PCRStrandContact("top", branch + "_xt_carried_i7", i7, len(nx.S7)),
    ), "The fixed Nextera XT primer arms face inward at the filled s5 and s7 sites.")
    forward, reverse = geometry.bindings()
    top = PrimerExtension(reverse.product(), i5, forward.anneal_nt, geometry.statement).product(
        "Indexed " + branch.upper() + " Nextera XT library")
    bottom = PrimerExtension(forward.product(), i7, reverse.anneal_nt, geometry.statement).product()
    if not PrimerExtension.matches_reference(bottom, Construct(complement_segments(top.segments))):
        raise ValueError("Reciprocal Nextera XT copies must produce a matching indexed duplex")
    return top, geometry, i5, i7


def capture_scene(*,with_dna=False):
    rna=[Segment("mRNA body","X"*28,placeholder=True),Segment("poly(A)","A"*30)]
    oligo=[Segment("biotin capture handle",CAPTURE_HANDLE,"w1"),
           Segment("poly(dT)",CAPTURE_POLYT),Segment("3′ VN anchor","VN",placeholder=True)]
    sc=Scene(); sc.strand("mRNA",rna,label="cellular mRNA")
    sc.anneal("capture oligo",oligo,to="mRNA",pair=("poly(dT)","poly(A)"),
              label="biotin-oligo(dT)",unpaired=("3′ VN anchor",))
    if with_dna:sc.strand("genomic population",[role("genomic DNA in supernatant")],label="independent genomic DNA")
    sc.mark("capture oligo","biotin capture handle","streptavidin bead capture")
    return sc

def template_switch_local_scene():
    """Bead-captured RT and template switch drawn from the printed G&T oligos.

    The first strand is primed by the capture oligo itself. The untemplated C
    additions that pair with the TSO rGrG+G end are a mechanistic inference; their
    number is not printed by the source and the segment is marked inferred.
    """
    rna=[Segment("mRNA body","X"*30,placeholder=True),Segment("poly(A)","A"*30)]
    first=[Segment("capture handle",CAPTURE_HANDLE,"w1"),Segment("poly(dT)",CAPTURE_POLYT),
           Segment("3′ VN anchor","VN",placeholder=True),
           Segment("reverse-transcribed cDNA","X"*28,placeholder=True),
           Segment("untemplated C additions","CCC",inferred=True)]
    sc=Scene(); sc.strand("mRNA",rna,label="bead-captured mRNA")
    sc.anneal("first strand",first,to="mRNA",pair=("poly(dT)","poly(A)"),
              label="capture-oligo-primed cDNA",
              unpaired=("3′ VN anchor","reverse-transcribed cDNA","untemplated C additions"))
    sc.mark("first strand","capture handle","5′ biotin-TEG capture/RT oligo")
    sc.anneal("TSO",[Segment("TSO DNA handle",TSO_DNA,"w1"),Segment("3′ rGrG+G","GGG")],
              to="first strand",pair=("3′ rGrG+G","untemplated C additions"),label="2015 TSO")
    sc.mark("TSO","3′ rGrG+G","rGrG+G: two RNA G then one LNA G (printed residues)")
    return sc

def oligos():
    return [
        "Original 2015 Online Methods (accepted manuscript), extracted lines 319–342:",
        f"Biotinylated oligo-dT30VN: 5′-Biotin-TEG-{CAPTURE_HANDLE}{CAPTURE_POLYT}VN-3′",
        f"Template switching oligo: 5′-{TSO_WRITTEN}-3′",
        f"PCR primer: 5′-{ISPCR}-3′",
        f"2016 author protocol TSO: 5′-{TSO_2016}-3′ (extra AT before rGrG+G; model uses 2015 TSO; separately scoped later version)",
    ]

def first_parts(*,switched=False):
    parts=[Segment("capture handle",CAPTURE_HANDLE),Segment("poly(dT)30",CAPTURE_POLYT),
           Segment("VN anchor","VN",placeholder=True,bottom="BN"),role("reverse-transcribed transcript; variable length")]
    if switched:parts.extend((Segment("untemplated C additions","CCC",inferred=True),Segment("copied2015TSO",revcomp(TSO_DNA))))
    return parts


SWITCHED_REFERENCE = Construct(first_parts(switched=True), "Switched first-strand cDNA")
WTA_PRIMER = Construct([Segment("ISPCR", ISPCR)], "2015 universal PCR primer")
FIRST_COPY = PrimerExtension(
    SWITCHED_REFERENCE, WTA_PRIMER, len(WTA_PRIMER),
    "The 2015 primer pairs to the copied TSO on the actual switched strand.")
COMPLEMENTARY_COPY = FIRST_COPY.product("ISPCR copy with a site from the capture handle")
SECOND_COPY = PrimerExtension(
    COMPLEMENTARY_COPY, WTA_PRIMER, len(WTA_PRIMER),
    "The same primer species pairs on the new strand at the copied capture handle.")
WTA_REFERENCE = SECOND_COPY.product("Representative duplex with two ISPCR sites")


def _wta_duplex():
    unpaired = tuple(s.name + "'" for s in WTA_REFERENCE if s.placeholder)
    return Scene.duplex(list(WTA_REFERENCE), label=WTA_REFERENCE.name, unpaired=unpaired)



def lysate_scene():
    sc=Scene();sc.strand("genomic population",[role("genomic DNA")],label="independent genomic-DNA population")
    sc.strand("RNA population",[role("poly(A) RNA")],label="independent poly(A)-RNA population")
    return sc


def protocol_graph():
    source="Macaulay etal. defining2015 accepted manuscript OnlineMethods319–368; later2016protocol not substituted"
    g=ProtocolGraph(TITLE,authority=SOURCE)
    lysate=g.input("lysate","single-cell RLTPlus lysate with ERCC spike-in",MaterialKind.BIOLOGICAL,state=lysate_scene(),primary=True)
    capture=g.input("capture_oligo","2015 5′Biotin-TEG oligo(dT)30VN, bead-conjugated",MaterialKind.OLIGO,
        state=molecule("capture/RT oligo",(Segment("handle",CAPTURE_HANDLE),Segment("dT30",CAPTURE_POLYT),Segment("VN","VN",placeholder=True))),source=source)
    bead=g.input("streptavidin","Dynabeads carrying capture oligo",MaterialKind.SELECTION)
    capture_conditions=g.input("capture_conditions", "20 min with mixing", MaterialKind.CONDITION,
                               source=source)
    hybrid=g.product("hybrid","bead-captured mRNA alongside genomic-DNA supernatant",MaterialKind.MOLECULAR,state=capture_scene(with_dna=True))
    g.react("hybridize","Capture poly(A) RNA on the oligo(dT) beads",StepKind.HYBRIDIZATION,
        ((lysate,InputRole.TEMPLATE),(capture,InputRole.STRUCTURAL),(bead,InputRole.SELECTION),
         (capture_conditions,InputRole.CONDITION)),(hybrid,),source=source)
    dna_view = molecule("DNA-containing liquid fractions",
                        (role("genomic DNA; recovery and purity unassigned"),))
    supernatant = g.product("dna_supernatant", "Initial genomic-DNA-containing supernatant",
                            MaterialKind.MOLECULAR, state=dna_view)
    captured = g.product("retained_rna_beads", "mRNA held on the magnet with its capture oligo",
                         MaterialKind.MOLECULAR, state=capture_scene())
    g.react("separate", "Hold the mRNA beads on a magnet and transfer the genomic-DNA supernatant",
            StepKind.CLEANUP, ((hybrid, InputRole.TEMPLATE),), (captured, supernatant),
            changes_molecule=False, source=source)
    wash = g.input("wash_condition", "Four washes in Tris/KCl/MgCl₂/DTT/Tween buffer with RNase inhibitor",
                   MaterialKind.CONDITION)
    rna = g.product("rna_fraction", "Washed bead-retained mRNA/capture-oligo hybrid",
                    MaterialKind.MOLECULAR, state=capture_scene())
    washes = g.product("dna_bead_washes", "Four collected bead wash fractions",
                       MaterialKind.MOLECULAR, state=dna_view)
    tips = g.product("used_separation_tips", "Used tips with any residual sample",
                     MaterialKind.MOLECULAR)
    g.react("wash_rna_beads", "Recover a genomic-DNA fraction in the bead washes",
            StepKind.CLEANUP, ((captured, InputRole.TEMPLATE), (wash, InputRole.CONDITION)),
            (rna, washes, tips), changes_molecule=False, source=source)
    tip_buffer = g.input("tip_wash_buffer", "10 µL of wash buffer for the used tips",
                         MaterialKind.CONDITION)
    tip_rinse = g.product("dna_tip_rinse", "Collected pipette-tip rinse",
                          MaterialKind.MOLECULAR, state=dna_view)
    g.react("rinse_separation_tips", "Rinse the tips used for collection and retain the rinse",
            StepKind.EXTRACTION, ((tips, InputRole.TEMPLATE), (tip_buffer, InputRole.CONDITION)),
            (tip_rinse,), changes_molecule=False, source=source)
    dna = g.product("dna_fraction", "Combined genomic-DNA supernatant, bead washes and tip rinse",
                    MaterialKind.MOLECULAR, state=dna_view)
    g.react("pool_dna_fractions", "Combine the supernatant, bead washes and tip rinse from one cell",
            StepKind.POOL, ((supernatant, InputRole.TEMPLATE), (washes, InputRole.TEMPLATE),
                            (tip_rinse, InputRole.TEMPLATE)), (dna,),
            changes_molecule=False, source=source)
    rt=g.input("rt","SuperScriptII;42°C60min,50°C30min,60°C10min",MaterialKind.CATALYST,source=source)
    first=g.product("first_strand","single-strand oligo(dT)-primed cDNA",MaterialKind.MOLECULAR,state=molecule("first-strand cDNA",tuple(first_parts())))
    g.react("reverse_transcribe","Reverse-transcribe capturedmRNA using its bound oligo",StepKind.REVERSE_TRANSCRIPTION,
        ((rna,InputRole.TEMPLATE),(capture,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(first,),source=source)
    tso=g.input("tso","defining2015 TSO rGrG+G (twoRNA/LNA terminalG)",MaterialKind.OLIGO,
        state=molecule("2015TSO",(Segment("TSODNA",TSO_DNA),Segment("rGrG+G","GGG",note="twoRNA G then oneLNA G"))),source=source)
    switched=g.product("switched","INFERRED switched single-strand cDNA",MaterialKind.MOLECULAR,state=molecule("switched first-strand cDNA", tuple(SWITCHED_REFERENCE)),
                     chemical_state=SWITCHED_REFERENCE)
    g.react("template_switch","INFERRED — template-switch across untemplated C additions",StepKind.TEMPLATE_SWITCHING,
        ((first,InputRole.TEMPLATE),(tso,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(switched,),source=source)
    ispcr=g.input("rna_wta_primer","one physical2015 universalPCR primer species",MaterialKind.OLIGO,state=WTA_PRIMER,source=source)
    kapa=g.input("rna_wta_polymerase","KAPAHiFiHotStart;18×(98°C15s,67°C20s,72°C6min)",MaterialKind.CATALYST,source=source)
    copied = g.product("wta_first_copy", COMPLEMENTARY_COPY.name, MaterialKind.MOLECULAR,
                       state=molecule(COMPLEMENTARY_COPY.name, tuple(COMPLEMENTARY_COPY)),
                       chemical_state=COMPLEMENTARY_COPY)
    g.react("wta_copy_tso", "Extend ISPCR from the copied TSO end",
            StepKind.EXTENSION, ((switched, InputRole.TEMPLATE), (ispcr, InputRole.STRUCTURAL),
                                 (kapa, InputRole.CATALYST)), (copied,), geometry=FIRST_COPY, source=source)
    duplex = g.product("wta_duplex", WTA_REFERENCE.name, MaterialKind.MOLECULAR,
                       state=_wta_duplex(), chemical_state=WTA_REFERENCE)
    g.react("wta_copy_capture", "Reuse the same primer on the copied capture handle",
            StepKind.EXTENSION, ((copied, InputRole.TEMPLATE), (ispcr, InputRole.STRUCTURAL),
                                 (kapa, InputRole.CATALYST)), (duplex,), geometry=SECOND_COPY, source=source)
    rwta = g.product("rna_wta", "Amplified cDNA duplexes", MaterialKind.MOLECULAR,
                     state=duplex.state, chemical_state=WTA_REFERENCE)
    g.react("amplify_rna", "Amplify the duplex class in the same WTA reaction",
            StepKind.PCR, ((duplex, InputRole.TEMPLATE), (ispcr, InputRole.STRUCTURAL),
                           (kapa, InputRole.CATALYST)), (rwta,), geometry=PCRGeometry.symmetric(
                WTA_REFERENCE, PCRPrimer(ispcr.label, ISPCR),
                statement="Both full inward sites are present in the selected duplex reference."),
            source=source)
    rbeads=g.input("rna_cleanup_beads","1:1AMPure,25µlEB eluate",MaterialKind.SELECTION)
    rclean=g.product("rna_clean","purified WTAcDNA",MaterialKind.MOLECULAR,state=rwta.state)
    rwaste=g.product("rna_cleanup_waste","WTAAMPure supernatant/washes",MaterialKind.WASTE)
    g.react("rna_cleanup","Clean WTA product with1:1AMPure",StepKind.CLEANUP,((rwta,InputRole.TEMPLATE),(rbeads,InputRole.SELECTION)),(rclean,rwaste),changes_molecule=False,source=source)
    g.discard(rwaste,"sourceAMPure supernatant/wash removal; exact component recovery unassigned")
    dbeads=g.input("dna_precipitation_beads","0.6×AMPure precipitation from pooledDNAfractions",MaterialKind.SELECTION)
    dclean=g.product("dna_precipitated","Genomic DNA retained on AMPure beads",MaterialKind.MOLECULAR,state=dna.state)
    dwaste=g.product("dna_precipitation_waste","0.6×AMPure removed supernatant/washes",MaterialKind.WASTE)
    g.react("dna_precipitation","Precipitate retained genomicDNA with0.6×AMPure",StepKind.CLEANUP,((dna,InputRole.TEMPLATE),(dbeads,InputRole.SELECTION)),(dclean,dwaste),changes_molecule=False,source=source)
    g.discard(dwaste,"sourcebead precipitation removes liquidfractions; not rejection by sequence amplification")
    wga_reference = ('GE GenomiPhi V2 25-6600-30WP Rev B (2006), kit principle; '
                     'MacAulay et al. 2015, Genomic DNA precipitation and amplification')
    wga_kit=g.input("wga_kit","GenomiPhi V2 mixture for the selected MDA branch",MaterialKind.MOLECULAR)
    conditions = g.product("wga_conditions", "Conditions in the same WGA mixture", MaterialKind.CONDITION)
    hexamers = g.product("wga_hexamers", "Random hexamer priming population", MaterialKind.OLIGO)
    phi29 = g.product("wga_phi29", "Phi29 polymerase component", MaterialKind.CATALYST)
    g.react("wga_inventory", "Identify the priming and polymerase roles in the GenomiPhi mixture",
            StepKind.GENERIC, ((wga_kit, InputRole.TEMPLATE),), (conditions, hexamers, phi29),
            changes_molecule=False, source=wga_reference)
    g.declare_reviewed_scope(("wga_inventory",), wga_reference)
    wga_scope = source + "; Online Methods, Genomic DNA precipitation and amplification"
    wga_input = g.product("wga_input", "Bead eluate directly in the selected WGA reaction mixture",
                          MaterialKind.MOLECULAR, state=dclean.state)
    wga_residue = g.product("wga_elution_residue", "AMPure beads and any material outside the eluate",
                            MaterialKind.MOLECULAR)
    g.react("elute_genomic_dna", "Elute the genomic DNA directly into the selected WGA reaction mix",
            StepKind.EXTRACTION, ((dclean, InputRole.TEMPLATE), (conditions, InputRole.CONDITION)),
            (wga_input, wga_residue), source=wga_scope)
    g.mark_terminal(Terminal(wga_residue.id, Disposition.UNRESOLVED,
                             "Material outside the transferred eluate; genomic carryover is unassigned."))
    g.declare_reviewed_scope(("elute_genomic_dna",), wga_scope)
    wga=g.product("wga","Whole-genome-amplified DNA from the selected MDA branch",MaterialKind.MOLECULAR,
                  state=molecule("MDA population",(role("genome-derived amplified DNA; actual branch points and ends unassigned"),)))
    g.react("amplify_dna","Extend random primers by Phi29 strand-displacement amplification",StepKind.EXTENSION,
            ((wga_input, InputRole.TEMPLATE), (hexamers, InputRole.STRUCTURAL),
             (phi29, InputRole.CATALYST)), (wga,), source=wga_reference)
    g.declare_reviewed_scope(("amplify_dna",), wga_reference)
    wbeads=g.input("wga_cleanup_beads","1:1AMPure,25µlEB",MaterialKind.SELECTION)
    wclean=g.product("wga_clean","purified WGAproduct",MaterialKind.MOLECULAR,state=wga.state)
    wwaste=g.product("wga_cleanup_waste","WGAAMPure supernatant/washes",MaterialKind.WASTE)
    g.react("wga_cleanup","Purify WGA product with1:1AMPure",StepKind.CLEANUP,((wga,InputRole.TEMPLATE),(wbeads,InputRole.SELECTION)),(wclean,wwaste),changes_molecule=False,source=source)
    g.discard(wwaste,"sourcephysicalAMPure purification")
    guide = ('Illumina Nextera XT Sample Preparation Guide 15031942 Rev. C (October 2012), '
             'Tagmentation of Input DNA, PCR Amplification and PCR Clean-Up')
    for prefix, template in (("rna", rclean), ("dna", wclean)):
        allocation_scope = source + "; Online Methods, Library preparation and sequencing"
        selected = g.product(prefix + "_xt_input", "Selected 1–5 ng of purified amplified material",
                             MaterialKind.MOLECULAR, state=template.state)
        remainder = g.product(prefix + "_xt_source_remainder", "Material outside the selected input",
                              MaterialKind.MOLECULAR, state=template.state)
        g.react(prefix + "_xt_allocate", "Select the reported Nextera XT input from the purified stock",
                StepKind.SPLIT, ((template, InputRole.TEMPLATE),), (selected, remainder),
                changes_molecule=False, source=allocation_scope)
        g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                 "Untransferred amount and fate remain open."))
        g.declare_reviewed_scope((prefix + "_xt_allocate",), allocation_scope)
        transposase = g.input(prefix + "_xt_transposase", "Amplicon Tagment Mix transposase contribution",
                              MaterialKind.CATALYST, source=guide)
        stock = loaded_tn5_adapter(tag_arms(nx.S5, "s5"), mosaic_end="mosaic end")
        stock.strand("s7 transferred oligo", tag_arms(nx.S7, "s7"), label="s7 transposome arm")
        stock.anneal("s7 mosaic partner", [Segment("s7 mosaic-end complement", nx.ME_RC, "me")],
                     to="s7 transferred oligo", pair=("s7 mosaic-end complement", "mosaic end"), mod5="p")
        oligos = g.input(prefix + "_xt_oligos", "Inferred Nextera XT loaded adapter pair",
                        MaterialKind.ADAPTER, source=XT_ORDERS, state=stock, inferred=True)
        buffer = g.input(prefix + "_xt_buffer", "Tagment DNA Buffer", MaterialKind.CONDITION, source=guide)
        origin = "Transcript-derived cDNA" if prefix == "rna" else "MDA-amplified genomic DNA"
        gapped, filled = xt_fragment(origin)
        final, pcr, i5_primer, i7_primer = xt_indexed(filled, prefix)
        tagged = g.product(prefix + "_xt_tagged", "Tagmented " + prefix + " with opposing transferred arms",
                           MaterialKind.MOLECULAR, state=gapped, inferred=True)
        g.react(prefix + "_xt_tagment", "Transfer s5 and s7 to opposite 5′ ends at staggered cuts",
                StepKind.TAGMENTATION, ((selected, InputRole.TEMPLATE),
                    (transposase, InputRole.CATALYST), (oligos, InputRole.STRUCTURAL),
                    (buffer, InputRole.CONDITION)), (tagged,), source=source + "; " + XT_ORDERS,
                reason="The representative duplex carries both arms needed by the two indexing primers.")
        stop = g.input(prefix + "_xt_stop", "Neutralize Tagment Buffer", MaterialKind.CONDITION, source=guide)
        stopped = g.product(prefix + "_xt_stopped", "Neutralized tagmentation preparation",
                            MaterialKind.MOLECULAR, state=tagged.state)
        g.react(prefix + "_xt_neutralize", "Neutralize the tagmentation reaction",
                StepKind.QUENCHING, ((tagged, InputRole.TEMPLATE), (stop, InputRole.CONDITION)),
                (stopped,), source=guide)
        i5 = g.input(prefix + "_xt_i5", "Nextera XT i5 primer family",
                     MaterialKind.OLIGO, state=i5_primer, source=XT_ORDERS)
        i7 = g.input(prefix + "_xt_i7", "Nextera XT i7 primer family",
                     MaterialKind.OLIGO, state=i7_primer, source=XT_ORDERS)
        pcr_mix = g.input(prefix + "_xt_pcr_mix", "Nextera PCR Master Mix stock",
                          MaterialKind.CATALYST, source=guide)
        carried_i5 = g.product(prefix + "_xt_carried_i5", "i5 primer in the same PCR tube",
                               MaterialKind.OLIGO, state=i5_primer)
        carried_i7 = g.product(prefix + "_xt_carried_i7", "i7 primer in the same PCR tube",
                               MaterialKind.OLIGO, state=i7_primer)
        carried_mix = g.product(prefix + "_xt_carried_mix", "PCR mix in the same tube", MaterialKind.CATALYST)
        filled_product = g.product(prefix + "_xt_filled", "Filled " + prefix + " fragment",
                                   MaterialKind.MOLECULAR, state=filled, inferred=True)
        g.react(prefix + "_xt_gap_fill", "Fill both recessed DNA ends in the initial extension",
                StepKind.EXTENSION, ((stopped, InputRole.TEMPLATE), (i5, InputRole.STRUCTURAL),
                                    (i7, InputRole.STRUCTURAL), (pcr_mix, InputRole.CATALYST)),
                (filled_product, carried_i5, carried_i7, carried_mix), source=guide)
        amplified = g.product(prefix + "_xt_amplified", "Indexed " + prefix + " preparation",
                              MaterialKind.MOLECULAR, state=Scene.duplex(final.segments), inferred=True)
        g.react(prefix + "_xt_pcr", "Reciprocal PCR adds both indexed flow-cell arms", StepKind.PCR,
                ((filled_product, InputRole.TEMPLATE), (carried_i5, InputRole.STRUCTURAL),
                 (carried_i7, InputRole.STRUCTURAL), (carried_mix, InputRole.CATALYST)),
                (amplified,), geometry=pcr, source=source + "; " + guide)
        beads = g.input(prefix + "_xt_cleanup_beads", "Post-PCR bead cleanup", MaterialKind.SELECTION, source=guide)
        library = g.product(prefix + "_library", "Individually indexed " + prefix + " library",
                            MaterialKind.LIBRARY, state=amplified.state)
        removed = g.product(prefix + "_xt_removed", "Removed post-PCR material", MaterialKind.WASTE)
        g.react(prefix + "_xt_cleanup", "Recover the indexed library after bead cleanup", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (library, removed), source=guide)
        g.discard(removed, "Outside the library eluate; exact partition remains unassigned.")
        g.declare_reviewed_scope(tuple(prefix + suffix for suffix in (
            "_xt_transposase", "_xt_oligos", "_xt_buffer", "_xt_tagment", "_xt_stop",
            "_xt_neutralize", "_xt_i5", "_xt_i7", "_xt_pcr_mix", "_xt_gap_fill", "_xt_pcr",
            "_xt_cleanup_beads", "_xt_cleanup", "_library",
        )), source + "; " + guide)
        peer_state = molecule("Independent indexed library populations",
                              (role("Other ordered sample indexes and library composition unassigned"),))
        peers = g.input(prefix + "_pool_peers", "Other indexed samples in the represented pool",
                        MaterialKind.MOLECULAR, source=source, state=peer_state)
        selected_rows = library.state.rows()
        pool = g.product(prefix + "_pool", "Multiplexed pool containing the selected " + prefix + " library",
                         MaterialKind.LIBRARY, state=(*selected_rows, *peer_state.rows()))
        g.react(prefix + "_pool_samples", "Pool individually barcoded libraries for sequencing",
                StepKind.POOL, ((library, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)),
                (pool,), changes_molecule=False, source=source)
        g.declare_reviewed_scope((prefix + "_pool_peers", prefix + "_pool_samples", prefix + "_pool"), source)
        acquisition = g.input(prefix + "_sequencer", "HiSeq 2500 fast mode or MiSeq",
                              MaterialKind.CONDITION, source=allocation_scope)
        loaded = g.product(prefix + "_submitted_pool", "Indexed pool presented for sequencing",
                           MaterialKind.LIBRARY, state=pool.state)
        handoff = prefix + "_sequencing_handoff"
        g.react(handoff, "Present the multiplexed Nextera XT pool for the reported acquisition",
                StepKind.GENERIC, ((pool, InputRole.TEMPLATE), (acquisition, InputRole.CONDITION)),
                (loaded,), source=allocation_scope, changes_molecule=False)
        g.declare_reviewed_scope((acquisition.id, handoff, loaded.id), allocation_scope)
        g.sequence(loaded, SequencingPlan(
            library=final, primers=XT_PRIMERS, acquisition="unspecified",
            limitation=SEQUENCING_UNAVAILABLE + " The source does not assign the branch libraries to specific pools."))
    g.annotate(Highlight(
        "rna_xt_tagment", "Nextera XT library reference",
        "Both branches use the manufacturer's tagmentation, neutralization, PCR and cleanup order. "
        "Illumina guide 15031942 Rev. C and the vendor's v00 sequence reference support this model. "
        "The study guide revision and chosen index members remain open."))
    g.annotate(Highlight("reverse_transcribe","RNA-template fate is unassigned","The output tracks first-strandcDNA. Subsequent physicalRNA recovery/degradation is not assigned or called a discard."))
    g.declare_reviewed_scope(("lysate","capture_oligo","streptavidin","capture_conditions","hybridize","wash_condition","separate","wash_rna_beads","tip_wash_buffer","rinse_separation_tips","pool_dna_fractions","rt","reverse_transcribe","tso","template_switch","rna_wta_primer","rna_wta_polymerase","wta_copy_tso","wta_copy_capture","amplify_rna","rna_cleanup_beads","rna_cleanup","dna_precipitation_beads","dna_precipitation","wga_kit","wga_cleanup_beads","wga_cleanup"),source)
    return g.require_publishable()
