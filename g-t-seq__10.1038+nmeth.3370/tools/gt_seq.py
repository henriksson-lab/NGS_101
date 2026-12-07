"""Macaulay et al. G&T-seq separation and branch model."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
from chemdraw import Construct, Scene, Segment, feature, revcomp
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from nextera import ME
from protocol_graph import (Disposition, Highlight, InputRole, MaterialKind, ProtocolGraph,
                            SequencingPlan, StepKind, Terminal)
from protocol_model import molecule,role
import seqprimers as sp

TITLE="G&T-seq — separate genome and transcriptome from one cell"
NOTES="01_g-t-seq.html"
SOURCE=('Defining source: <a href="https://doi.org/10.1038/nmeth.3370">Macaulay et al., <i>Nature Methods</i> (2015)</a>; '
        '<a href="https://zenodo.org/records/895966">accepted author manuscript with Online Methods (Zenodo 895966)</a>; '
        '<a href="https://www.pure.ed.ac.uk/ws/files/181359881/Separation_and_parallel_sequencing_of_the_genomes_and_transcriptomes_of_single_cells_using_G_T_seq.pdf">authors\' detailed protocol, <i>Nature Protocols</i> (2016)</a>.')
SUMMARY="A biotinylated oligo(dT) captures a cell's poly(A) RNA on streptavidin beads, physically separating it from genomic DNA; the two fractions then undergo Smart-seq2-like WTA and MDA/PicoPLEX WGA, respectively."
CAVEAT="G&T-seq separates one cell into genome and transcriptome branches. The original 2015 Online Methods print the capture, template-switch and PCR oligos. Their TSO is AAGCAGTGGTATCAACGCAGAGTACrGrG+G (accepted-manuscript Online Methods, extracted lines 336–337); the authors' 2016 detailed protocol prints AAGCAGTGGTATCAACGCAGAGTACATrGrG+G (oligo list lines 652–653), adding AT immediately before rGrG+G. The model uses the 2015 value for this defining version; the 2016 recipe is a separately scoped later version, not a correction or replacement of the defining2015 oligo. Downstream selected Nextera XT index members and WGA kit-specific oligos still need source checks. INFERRED — the template-switch panel draws untemplated C additions pairing with the TSO rGrG+G end; that mechanism and its length are not printed. The drawn capture oligo and TSO residues are the printed 2015 oligos."
CAPTURE_HANDLE="AAGCAGTGGTATCAACGCAGAGTAC"
CAPTURE_POLYT="T"*30
TSO_DNA="AAGCAGTGGTATCAACGCAGAGTAC"
TSO_WRITTEN=TSO_DNA+"rGrG+G"
TSO_2016="AAGCAGTGGTATCAACGCAGAGTACATrGrG+G"
ISPCR="AAGCAGTGGTATCAACGCAGAGT"
RNA=Construct([role("NexteraXT transcript-library physical adapter/index architecture unassigned",inferred=True,
    molecular_feature=feature("gt_rna_sample_index","sample_index","unknown",note="Libraries individually barcoded per2015Methods"))],name="G&T2015 transcriptome endpoint (bounded)")
DNA=Construct([role("NexteraXT WGA-library physical adapter/index architecture unassigned",inferred=True,
    molecular_feature=feature("gt_dna_sample_index","sample_index","unknown",note="Libraries individually barcoded per2015Methods"))],name="G&T2015 genome endpoint (bounded)")
RNA_P=DNA_P=()
FINAL_LIBRARIES=(("Transcriptome library",RNA,RNA_P,"2015 bead-captured RT/WTA and NexteraXT library; no later kit/index oligos substituted.","Historical NexteraXT physical read/index geometry remains unassigned."),
 ("Genome library",DNA,DNA_P,"Selected 2015 GenomiPhi V2 MDA branch followed by Nextera XT library construction. PicoPLEX is a separate reported alternative.","Historical NexteraXT physical read/index geometry remains unassigned."))
READ_SPECS={name:(sp.read_spec("Sequencing output",None,"amplified "+label+" insert; native priming and exact run layout unassigned","undetermined"),) for name,label in (("Transcriptome library","transcript"),("Genome library","genomic"))}
READ_SPECS_NOTE = {
    "Transcriptome library": "The RNA analysis trims adapter sequence before alignment. "
                             "The selected transcriptome read cycles remain unassigned.",
    "Genome library": "In the Nextera genomic alignment, the authors clipped 23 bases "
                      "from the 5′ end before mapping. Separately prepared TruSeq genomic "
                      "reads were clipped by 6 bases in SNV analysis. These are analysis "
                      "settings; no target or deep-WGA acquisition is assigned to this endpoint.",
}
SEQUENCING_UNAVAILABLE="2015 Methods use NexteraXT/HiSeq2500 fast mode or MiSeq; selected physical index members/lengths, acquired reads and cycle counts are unassigned. Deep-WGA and targeted SureSelect runs are separate source branches."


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
    hybrid=g.product("hybrid","bead-captured mRNA alongside genomic-DNA supernatant",MaterialKind.MOLECULAR,state=capture_scene(with_dna=True))
    g.react("hybridize","Capture poly(A)RNA20min with mixing",StepKind.HYBRIDIZATION,
        ((lysate,InputRole.TEMPLATE),(capture,InputRole.STRUCTURAL),(bead,InputRole.SELECTION)),(hybrid,),source=source)
    dna_view = molecule("DNA-containing liquid fractions",
                        (role("genomic DNA; recovery and purity unassigned"),))
    supernatant = g.product("dna_supernatant", "Initial genomic-DNA-containing supernatant",
                            MaterialKind.MOLECULAR, state=dna_view)
    captured = g.product("retained_rna_beads", "mRNA held on the magnet with its capture oligo",
                         MaterialKind.MOLECULAR, state=capture_scene())
    g.react("separate", "Hold the mRNA beads on a magnet and transfer the genomic-DNA supernatant",
            StepKind.CLEANUP, ((hybrid, InputRole.TEMPLATE),), (captured, supernatant),
            changes_molecule=False, source=source)
    wash = g.input("wash_condition", "Tris/KCl/MgCl₂/DTT/Tween wash buffer with RNase inhibitor",
                   MaterialKind.CONDITION)
    rna = g.product("rna_fraction", "Washed bead-retained mRNA/capture-oligo hybrid",
                    MaterialKind.MOLECULAR, state=capture_scene())
    washes = g.product("dna_bead_washes", "Four collected bead wash fractions",
                       MaterialKind.MOLECULAR, state=dna_view)
    tips = g.product("used_separation_tips", "Used tips with any residual sample",
                     MaterialKind.MOLECULAR)
    g.react("wash_rna_beads", "Wash the mRNA beads four times and retain the wash liquids",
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
    mix_source = ("Illumina Nextera XT 15031942 v07, Kit Contents and Amplify Libraries. "
                  "Contemporary comparator for an NPM addition separate from the indexes.")
    for prefix, template, final in (("rna", rclean, RNA), ("dna", wclean, DNA)):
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
        oligos = g.input(prefix + "_xt_oligos", "Loaded tagmentation oligo classes",
                         MaterialKind.ADAPTER, source=guide)
        buffer = g.input(prefix + "_xt_buffer", "Tagment DNA Buffer", MaterialKind.CONDITION, source=guide)
        transferred_region = None
        if prefix == "rna":
            transferred_region = Scene()
            transferred_region.strand("partial XT transfer", (
                role("Outer transferred arm; native assignment open"),
                Segment("XT shared mosaic end", ME, inferred=True),
                role("Transcript-derived cDNA; fragment boundary open"),
            ), label="INFERRED — regional cDNA tag after tagmentation")
            transferred_region.note(
                "partial XT transfer", "Illumina Adapter Sequences 1000000002694 v00 prints "
                "the shared Nextera transposase interval. The study-selected adapter end is open.",
            )
        tagged = g.product(prefix + "_xt_tagged", "Tagmented " + prefix + " material",
                           MaterialKind.MOLECULAR, state=transferred_region)
        g.react(prefix + "_xt_tagment", "Tagment 1–5 ng of the amplified material",
                StepKind.TAGMENTATION, ((selected, InputRole.TEMPLATE),
                    (transposase, InputRole.CATALYST), (oligos, InputRole.STRUCTURAL),
                    (buffer, InputRole.CONDITION)), (tagged,), source=source + "; " + guide)
        stop = g.input(prefix + "_xt_stop", "Neutralize Tagment Buffer", MaterialKind.CONDITION, source=guide)
        stopped = g.product(prefix + "_xt_stopped", "Neutralized tagmentation preparation",
                            MaterialKind.MOLECULAR,
                            state=tagged.state or molecule(
                                "Tagmented fragments", (role("actual strand ends unresolved"),)))
        g.react(prefix + "_xt_neutralize", "Neutralize the tagmentation reaction",
                StepKind.QUENCHING, ((tagged, InputRole.TEMPLATE), (stop, InputRole.CONDITION)),
                (stopped,), source=guide)
        i5 = g.input(prefix + "_xt_i5", "Nextera XT i5 primer contribution; member unassigned",
                     MaterialKind.OLIGO, source=guide)
        i7 = g.input(prefix + "_xt_i7", "Nextera XT i7 primer contribution; member unassigned",
                     MaterialKind.OLIGO, source=guide)
        pcr_mix = g.input(prefix + "_xt_pcr_mix", "Nextera PCR Master Mix stock",
                          MaterialKind.MOLECULAR, source=mix_source, inferred=True)
        polymerase = g.product(prefix + "_xt_polymerase", "Polymerase in Nextera PCR Master Mix",
                               MaterialKind.CATALYST, inferred=True)
        nucleotides = g.product(prefix + "_xt_nucleotides", "Nucleotides in Nextera PCR Master Mix",
                                MaterialKind.MOLECULAR, inferred=True)
        graph_buffer = g.product(prefix + "_xt_pcr_buffer", "Buffer in Nextera PCR Master Mix",
                                 MaterialKind.CONDITION, inferred=True)
        g.react(prefix + "_xt_mix_inventory", "INFERRED — identify PCR master-mix roles",
                StepKind.GENERIC, ((pcr_mix, InputRole.TEMPLATE),),
                (polymerase, nucleotides, graph_buffer), changes_molecule=False, source=mix_source)
        duplex = Scene.duplex(
            [Segment("Unassigned library sequence", "XXXX", placeholder=True, inferred=True)],
            label="INFERRED — selected indexed library duplex",
        )
        if prefix == "rna":
            _, mosaic_end, insert = stopped.state.strands["partial XT transfer"].segs
            duplex = Scene.duplex((mosaic_end, insert), unpaired=(insert.name + "'",),
                                  label="INFERRED — local copied XT interval on the selected RNA branch")
        g.declare_reviewed_scope((pcr_mix.id, prefix + "_xt_mix_inventory"), mix_source)
        amplified = g.product(prefix + "_xt_amplified", "Indexed " + prefix + " preparation",
                              MaterialKind.MOLECULAR, state=duplex, inferred=True)
        g.react(prefix + "_xt_pcr", "Amplify and index the neutralized fragments", StepKind.PCR,
                ((stopped, InputRole.TEMPLATE), (i5, InputRole.STRUCTURAL),
                 (i7, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST),
                 (nucleotides, InputRole.STRUCTURAL), (graph_buffer, InputRole.CONDITION)), (amplified,),
                geometry=PCRGeometry.unavailable(
                    stopped.state,
                    reason="This input is the neutralized tagmentation preparation from the selected "
                           f"{prefix.upper()} branch. The Nextera XT guide identifies index-primer roles, "
                           "but the original transposase-loaded strands and selected primer orders "
                           "do not establish occupied sites in this preparation."),
                source=source + "; " + guide)
        beads = g.input(prefix + "_xt_cleanup_beads", "Post-PCR bead cleanup", MaterialKind.SELECTION, source=guide)
        library = g.product(prefix + "_library", "Individually indexed " + prefix + " library",
                            MaterialKind.LIBRARY, state=amplified.state)
        removed = g.product(prefix + "_xt_removed", "Removed post-PCR material", MaterialKind.WASTE)
        g.react(prefix + "_xt_cleanup", "Recover the indexed library after bead cleanup", StepKind.CLEANUP,
                ((amplified, InputRole.TEMPLATE), (beads, InputRole.SELECTION)), (library, removed), source=guide)
        g.discard(removed, "Outside the library eluate; exact partition remains unassigned.")
        g.declare_reviewed_scope(tuple(prefix + suffix for suffix in (
            "_xt_transposase", "_xt_oligos", "_xt_buffer", "_xt_tagment", "_xt_stop",
            "_xt_neutralize", "_xt_i5", "_xt_i7", "_xt_pcr",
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
            library=final, acquisition="unspecified",
            limitation=SEQUENCING_UNAVAILABLE + " The source does not assign the branch libraries to specific pools."))
    g.annotate(Highlight(
        "rna_xt_tagment", "Nextera XT library reference",
        "Both branches use the manufacturer's tagmentation, neutralization, PCR and cleanup order. "
        "Illumina guide 15031942 Rev. C is a period reference. The study guide revision and "
        "exact adapter and index stocks remain open."))
    g.annotate(Highlight("reverse_transcribe","RNA-template fate is unassigned","The output tracks first-strandcDNA. Subsequent physicalRNA recovery/degradation is not assigned or called a discard."))
    g.declare_reviewed_scope(("lysate","capture_oligo","streptavidin","hybridize","wash_condition","separate","wash_rna_beads","tip_wash_buffer","rinse_separation_tips","pool_dna_fractions","rt","reverse_transcribe","tso","template_switch","rna_wta_primer","rna_wta_polymerase","wta_copy_tso","wta_copy_capture","amplify_rna","rna_cleanup_beads","rna_cleanup","dna_precipitation_beads","dna_precipitation","wga_kit","wga_cleanup_beads","wga_cleanup"),source)
    return g.require_publishable()
