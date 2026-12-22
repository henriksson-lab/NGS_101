"""mNET-seq 2015 owns its capture route and inferred TruSeq Small RNA library states."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"lib"))
import seqprimers as sp
import illumina as il
from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, feature, MolecularState, Workflow, workflow_panel, revcomp
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import Highlight, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, SourceClaim, SourceDiscrepancy, StepKind, AnnotationSlot, DetailView, Disposition, Terminal
from protocol_model import Drawing, role

TITLE="mNET-seq — mammalian native elongating transcript sequencing"
NOTES="01_mnet_seq.html"
SOURCE=('Defining source: <a href="https://doi.org/10.1016/j.cell.2015.03.027">Nojima et al., Cell (2015)</a>, '
        'Methods and original Extended Experimental Procedures; '
        '<a href="https://doi.org/10.1038/nprot.2016.012">2016 successor protocol</a> distinguished below.')
DATED_RA3 = "https://emea.support.illumina.com/content/dam/illumina-support/documents/documentation/software_documentation/basespace/small-rna-v1-0-release-notes-15061994-a.pdf#page=2"
SUMMARY=("MNase solubilizes native chromatin. Pol II immunoprecipitation recovers protected RNA; on-bead phosphorylation "
         "prepares its 5′ end before extraction and gel selection. TruSeq Small RNA library preparation supports paired reads whose "
         "Read 2 first base reports the RNA 3′ end, including cotranscriptional processing intermediates.")
CAVEAT=("The 2015 mNET-seq route draws the standard TruSeq Small RNA RA3, RA5, RTP, RP1 and RPI sequences as inferred vendor "
        "chemistry; the RA3 bases are confirmed in dated April 2015 Illumina documentation. Nojima et al. do not report the RPI "
        "index used for each sample or the acquisition cycle counts, and Illumina does not print the adapters' terminal "
        "modifications. Dated 2011 and current manufacturer documents supply the kit-family sequences. "
        "The 2016 successor specifies reagents and gives additional transfer/gel details that are not automatically assigned to 2015. "
        "No publication absence is accepted from these model gaps.")
ACQUIRED_ROLES=("Read 1","Read 2")
SEQUENCING_CONTACTS = (
    sp.custom("Read 1", "Compatible RA5-side footprint", il.TRUSEQ_SMALL_RNA_RA5,
              "Illumina TruSeq Small RNA oligo tables, RA5 and RP1"),
    sp.custom("Read 2", "Compatible RA3-side footprint", il.TRUSEQ_SMALL_RNA_PCR_ARM,
              "Illumina TruSeq Small RNA oligo tables, RNA PCR index primer 3′ arm"),
)


def state(name,*parts):
    return Construct([role(p) for p in parts],name=name)


RNA=state("selected RNA","variable protected RNA with informative 3-prime hydroxyl")
RA3 = Segment("TruSeq Small RNA RA3", il.TRUSEQ_SMALL_RNA_RA3, inferred=True)
PROTECTED_INSERT = role("variable protected RNA")
LINKED3 = Construct((PROTECTED_INSERT, RA3), name="3′-adapter-ligated RNA")
RA5_STOCK = Segment("TruSeq Small RNA RA5", il.TRUSEQ_SMALL_RNA_RA5.replace("T", "U"),
                    inferred=True)
LIGATED = Construct((RA5_STOCK, *LINKED3.segments), name="two-adapter RNA")


def oligos():
    # These are literal positive vendor-family references, not assigned 2015 inputs.
    return ["Manufacturer family comparator only — not selected 2015 oligos: RA5 (RNA, 5′→3′) "
            +il.TRUSEQ_SMALL_RNA_RA5.replace('T','U'),
            "Manufacturer family comparator only: RA3 (DNA, 5′→3′) "+il.TRUSEQ_SMALL_RNA_RA3]



def kit_rt_contact(substrate=None):
    scene = Scene()
    contact = Segment('RTP complementary arm', revcomp(RA3.top), inferred=True)
    leading = Segment('Vendor RTP 5′ G', 'G', inferred=True)
    template = list(LIGATED) if substrate is None else substrate.strands['molecule'].segs
    scene.strand('adapter-ligated RNA', template, label='Conditional kit-family substrate')
    scene.anneal('RTP', [leading, contact], to='adapter-ligated RNA',
                 pair=(contact.name, RA3.name), unpaired=(leading.name,),
                 label='Kit-family RNA RT Primer')
    scene.note('RTP', 'The leading G is outside the documented RA3 base interval.')
    return scene

def ra3_ligation_ready(substrate):
    scene = Scene()
    scene.strand("rna", list(substrate), mod5="P", mod3="OH",
                 label="Eligible class of the recovered RNA")
    scene.strand("ra3", (RA3,), label="INFERRED — kit-family RA3")
    scene.ligation_end("rna", list(substrate)[-1].name, kind="single-strand",
                       polarity="3-prime", owner="substrate")
    scene.ligation_end("ra3", RA3.name, kind="single-strand", polarity="5-prime",
                       owner="adapter")
    return scene


def ra5_adapter_scene():
    scene = Scene()
    scene.strand("ra5", (RA5_STOCK,), label="Kit-family 5′ RNA adapter")
    scene.ligation_end("ra5", RA5_STOCK.name, kind="single-strand",
                       polarity="3-prime", owner="adapter", text="3′ joining end")
    return scene


def ra5_ligation_ready(substrate, adapter):
    scene = Scene()
    scene.strand("rna", tuple(substrate), mod5="P", label="3′-adapter-ligated RNA")
    scene.ligation_end("rna", PROTECTED_INSERT.name, kind="single-strand",
                       polarity="5-prime", owner="substrate", text="5′-phosphate joining end")
    return AdapterLigationGeometry.known(
        "single-strand", scene, adapter,
        statement="The source prepares a phosphorylated RNA 5′ end. Illumina 15004197 Rev. C "
                  "describes adding RA5 after RA3. The exact ordered RA5 and its modifications remain open.")


def ra5_ligated_scene():
    scene = role_scene(LIGATED, "INFERRED — selected RNA with both adapters")
    scene.junction("molecule", RA5_STOCK.name, PROTECTED_INSERT.name, "RA5-to-RNA junction")
    return scene


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    chromatin=g.input("native_chromatin","native chromatin containing Pol II/RNA complexes",MaterialKind.BIOLOGICAL,
                      primary=True,state=state("native chromatin","chromatin","Pol II-protected RNA"))
    mnase=g.input("mnase","micrococcal nuclease (NEB) in 1× MNase buffer, 40 U/µl, 37 °C, 90 s, 1,400 rpm",MaterialKind.CATALYST)
    digest=g.product("digest","digested chromatin mixture",MaterialKind.MOLECULAR)
    g.react("mnase_digest","Digest native chromatin with MNase",StepKind.DIGESTION,
            ((chromatin,InputRole.TEMPLATE),(mnase,InputRole.CATALYST)),(digest,))
    egta=g.input("egta","25 mM EGTA added immediately to stop MNase",MaterialKind.CONDITION)
    stopped=g.product("stopped_digest","MNase-inactivated mixture",MaterialKind.MOLECULAR)
    g.react("stop_mnase","Stop digestion with EGTA",StepKind.QUENCHING,
            ((digest,InputRole.TEMPLATE),(egta,InputRole.CONDITION)),(stopped,))
    spin=g.input("fractionation","13,000 rpm centrifugation, 5 min",MaterialKind.SELECTION)
    soluble=g.product("soluble_chromatin","soluble chromatin supernatant",MaterialKind.MOLECULAR)
    pellet=g.product("insoluble_pellet","insoluble chromatin pellet",MaterialKind.WASTE)
    g.react("recover_soluble","Collect the soluble supernatant",StepKind.SELECTION,
            ((stopped,InputRole.TEMPLATE),(spin,InputRole.SELECTION)),(soluble,pellet),changes_molecule=False)
    g.discard(pellet,"The selected mNET-seq route proceeds with the soluble chromatin supernatant.")
    antibodies=g.input("polii_beads","Pol II antibody-conjugated beads (40 µg antibody) in NET-2",MaterialKind.SELECTION)
    captured=g.product("polii_capture","Pol II/RNA immunoprecipitate before buffer washes",MaterialKind.MOLECULAR)
    unbound=g.product("unbound","Material outside the captured bead fraction",MaterialKind.WASTE)
    g.react("immunoprecipitate","Capture the selected Pol II CTD state at 4 °C",
            StepKind.AFFINITY_CAPTURE,
            ((soluble,InputRole.TEMPLATE),(antibodies,InputRole.SELECTION)),(captured,unbound))
    g.discard(unbound,"Outside the retained antibody bead fraction.")
    wash_buffer=g.input("pre_kinase_buffers","Six NET-2 washes, then one PNKT wash",MaterialKind.CONDITION)
    selected=g.product("polii_ip","Washed Pol II/RNA immunoprecipitate in the pre-kinase preparation",
                       MaterialKind.MOLECULAR)
    removed=g.product("pre_kinase_washes","Removed NET-2 and PNKT wash fractions",MaterialKind.WASTE)
    g.react("wash_before_kinase","Wash immunoprecipitated beads in NET-2 and then PNKT",
            StepKind.CLEANUP,((captured,InputRole.TEMPLATE),(wash_buffer,InputRole.CONDITION)),
            (selected,removed),changes_molecule=False)
    g.discard(removed,"Removed wash fractions; component-specific recovery remains unresolved.")
    kinase=g.input("rna_kinase","T4 PNK, 3-prime phosphatase minus",MaterialKind.CATALYST)
    atp=g.input("atp","ATP molecular phosphate donor for the on-bead kinase reaction",MaterialKind.MOLECULAR)
    phosphorylated=g.product("phosphorylated_ip","on-bead RNA with phosphorylated 5-prime ends",MaterialKind.MOLECULAR)
    g.react("phosphorylate","Phosphorylate RNA 5′ ends on the IP beads",StepKind.PHOSPHORYLATION,
            ((selected,InputRole.TEMPLATE),(kinase,InputRole.CATALYST),(atp,InputRole.STRUCTURAL)),(phosphorylated,))
    wash = g.input("post_kinase_buffer", "1 ml NET-2 buffer for the post-kinase wash",
                   MaterialKind.CONDITION)
    washed = g.product("washed_kinase_beads", "Washed immunoprecipitate retained on the beads",
                       MaterialKind.MOLECULAR)
    wash_waste = g.product("post_kinase_wash_waste", "Removed post-kinase wash solution",
                           MaterialKind.WASTE)
    g.react("wash_after_kinase", "Wash the kinase-treated beads once in NET-2",
            StepKind.CLEANUP, ((phosphorylated, InputRole.TEMPLATE), (wash, InputRole.CONDITION)),
            (washed, wash_waste))
    g.discard(wash_waste, "Removed solution outside the retained bead fraction.")
    extraction = g.input("rna_extraction", "TRIzol RNA extraction reagent", MaterialKind.CONDITION)
    rna = g.product("extracted_rna", "Extracted immunoprecipitated RNA", MaterialKind.MOLECULAR,
                    state=RNA)
    residue = g.product("rna_extraction_waste", "Nonretained bead and extraction material",
                        MaterialKind.WASTE)
    g.react("extract_rna", "Extract RNA from the washed beads with TRIzol", StepKind.EXTRACTION,
            ((washed, InputRole.TEMPLATE), (extraction, InputRole.CONDITION)), (rna, residue))
    g.discard(residue, "Material outside the retained RNA fraction.")
    size=g.input("rna_size_rule","35–100-nt interval from an 8% acrylamide/7 M urea gel; elution in 1 M NaOAc/1 mM EDTA and ethanol precipitation",MaterialKind.SELECTION)
    sized=g.product("sized_rna","35–100-nt protected RNA",MaterialKind.MOLECULAR,state=RNA)
    excluded=g.product("excluded_rna","gel-excluded RNA sizes",MaterialKind.WASTE)
    g.react("select_rna","Gel-select the source 35–100-nt RNA interval",StepKind.SELECTION,
            ((rna,InputRole.TEMPLATE),(size,InputRole.SELECTION)),(sized,excluded))
    g.discard(excluded,"RNA outside the selected gel interval is excluded from the excised band.")
    adapter3=g.input("adapter3","TruSeq Small RNA RA3; kit-family bases inferred in this study",
                     MaterialKind.ADAPTER, inferred=True,
                     state=role_scene(Construct((RA3,)), "INFERRED — kit-family RA3"))
    ligase3=g.input("ligase3","kit-family 3-prime RNA-adapter ligase",MaterialKind.CATALYST)
    linked3=g.product("linked3", LINKED3.name, MaterialKind.MOLECULAR, state=LINKED3)
    g.react("ligate3","INFERRED — ligate the kit-family RA3 sequence at the RNA 3′ end",StepKind.LIGATION,
            ((sized,InputRole.TEMPLATE),(adapter3,InputRole.STRUCTURAL),(ligase3,InputRole.CATALYST)),(linked3,),
            geometry=AdapterLigationGeometry.known("single-strand", ra3_ligation_ready(sized.state),
                statement="The published route names TruSeq Small RNA. The 2011 kit guide establishes "
                          "3′ adapter ligation, and Illumina April 2015 release notes establish "
                          "the family bases. Actual terminal modifications and reagent lot remain open."))
    adapter5=g.input("adapter5","TruSeq Small RNA RA5 5′ adapter (standard Illumina sequence, inferred)",MaterialKind.ADAPTER, state=ra5_adapter_scene())
    ligase5=g.input("ligase5","kit-family 5-prime RNA-adapter ligase with ATP",MaterialKind.CATALYST)
    linked5=g.product("linked5",LIGATED.name,MaterialKind.MOLECULAR,state=ra5_ligated_scene())
    g.react("ligate5","Ligate the kit-family 5′ RNA adapter",StepKind.LIGATION,
            ((linked3,InputRole.TEMPLATE),(adapter5,InputRole.STRUCTURAL),(ligase5,InputRole.CATALYST)),(linked5,),
            geometry=ra5_ligation_ready(linked3.state, adapter5.state))
    kit_contact = kit_rt_contact(linked5.state)
    rt_reference = Construct(kit_contact.strands["RTP"].segs, name="Conditional kit-family RTP")
    rtprimer = g.input("rt_primer", "TruSeq Small RNA RT primer RTP (standard Illumina sequence, inferred)",
                       MaterialKind.OLIGO, state=rt_reference, inferred=True)
    rt=g.input("rt_enzyme","kit reverse transcriptase (not named in the 2015 paper; the 2011 kit guide supplies SuperScript II)",MaterialKind.CATALYST)
    rt_source = "Illumina TruSeq Small RNA guide 15004197 Rev. C, Perform Reverse Transcription pp. 23–24"
    primed = g.product("primed_two_adapter_rna", "Two-adapter RNA in the primer annealing preparation",
                       MaterialKind.MOLECULAR, state=kit_contact, inferred=True)
    carried = g.product("carried_rt_primer", "RTP already added to the same tube",
                        MaterialKind.OLIGO, state=rtprimer.state, inferred=True)
    g.react("anneal_rtp", "Anneal the supplied RTP before adding the RT mixture",
            StepKind.HYBRIDIZATION, ((linked5,InputRole.TEMPLATE),(rtprimer,InputRole.STRUCTURAL)),
            (primed,carried), source=rt_source)
    g.declare_reviewed_scope(("anneal_rtp",),rt_source)
    rt_copy = PrimerExtension(
        Construct(primed.state.strands["adapter-ligated RNA"].segs),
        carried.state, len(RA3.top), "Conditional kit-family RTP contact on the retained RA3 region."
    ).product("Conditional first strand from dual-adapted RNA")
    rt_preparation = Scene()
    copied_parts = [
        replace(part, name="protected RNA-derived cDNA", top="[protected RNA-derived cDNA]",
                inferred=True)
        if part.is_role_token() and PROTECTED_INSERT.name in part.name
        else replace(part, inferred=True)
        for part in rt_copy
    ]
    rt_preparation.strand("cDNA", copied_parts,
                          label="INFERRED — representative first-strand cDNA")
    rt_preparation.strand("RNA template", linked5.state.strands["molecule"].segs,
                          label="Co-carried RNA template after reverse transcription")
    cdna=g.product("cdna",rt_copy.name,MaterialKind.MOLECULAR,state=rt_preparation,inferred=True)
    g.react("reverse_transcribe","Reverse-transcribe the primed RNA in the same tube",StepKind.REVERSE_TRANSCRIPTION,
            ((primed,InputRole.TEMPLATE),(carried,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(cdna,))
    ra5_contact = il.TRUSEQ_SMALL_RNA_RA5[:21]
    reference = Construct(cdna.state.strands["cDNA"].segs, name="Conditional kit-family first-strand cDNA")
    rp1_reference = Construct((
        Segment("RP1 flow-cell tail", il.P5, inferred=True),
        Segment("RP1 3′ contact", ra5_contact, inferred=True),
    ), name="Reference RP1")
    rp1_contact = PrimerExtension(reference, rp1_reference, len(ra5_contact),
                                  "Reference RP1 pairs within the copied RA5 interval.")
    rpi_reference = Construct((
        Segment("RPI flow-cell tail", il.P7, inferred=True),
        Segment("Reference sample index", "N" * 6, placeholder=True, inferred=True,
                feature=feature("sample_index", "sample_index", "unknown")),
        Segment("RPI 3′ arm", il.TRUSEQ_SMALL_RNA_PCR_ARM, inferred=True),
    ), name="Reference RPI family")
    rpi_contact = PrimerExtension(
        rp1_contact.product("RP1 daughter carrying the copied RTP interval"),
        rpi_reference, len(RA3.top), "The RPI 3′ arm pairs to the copied RTP interval.",
    )
    final_copy = PrimerExtension(
        rpi_contact.product("RPI daughter with a reference six-base i7 window"),
        rp1_reference, len(rp1_reference), "The next RP1 copy carries the P7 complement.")
    final_library = final_copy.product("Inferred TruSeq Small RNA library for mNET-seq")
    rp1 = g.input("pcr_forward", "TruSeq Small RNA RP1 primer (standard Illumina sequence, inferred)", MaterialKind.OLIGO,
                  state=rp1_reference, inferred=True)
    rpi = g.input("pcr_index", "TruSeq Small RNA RPI index primer (standard form, inferred; the paper does not report the index used)",
                  MaterialKind.OLIGO, state=rpi_reference, inferred=True)
    polymerase=g.input("pcr_enzyme","kit PCR mix (formulation not named in the 2015 paper)",MaterialKind.CATALYST)
    amplified = g.product("amplified_cdna", "Amplified TruSeq-family cDNA before gel recovery",
                          MaterialKind.MOLECULAR, state=final_library, inferred=True)
    library = g.product("library", final_library.name, MaterialKind.LIBRARY,
                        state=final_library, inferred=True)
    g.react("library_pcr", "Amplify and index the cDNA using the source-named kit", StepKind.PCR,
            ((cdna, InputRole.TEMPLATE),(rp1, InputRole.STRUCTURAL),(rpi, InputRole.STRUCTURAL),
             (polymerase, InputRole.CATALYST)), (amplified,),
            geometry=StrandPCRGeometry(cdna.state, (
                PCRStrandContact("cDNA", rp1.id, rp1_reference, len(ra5_contact)),),
                "INFERRED — the standard RP1 3′ contact pairs within the copied RA5 interval of the "
                "first-strand cDNA; the RPI arm then pairs to the copied RTP interval of the RP1 "
                "daughter (detail view). Standard TruSeq Small RNA sequences, not 2015 orders."))
    g.annotate(DetailView(
        "library_pcr", "INFERRED — RP1 and RPI contacts on successive kit-family copies",
        "The current Illumina family sequences give an RP1 contact on the copied RA5 "
        "interval and an RPI contact on its daughter. Nojima et al. do not report which RPI "
        "index each sample used.",
        state=Drawing(tuple(rp1_contact.rows() + rpi_contact.rows() + final_copy.rows())),
    ))
    gel_source = "Illumina TruSeq Small RNA guide 15004197 Rev. C, Purify cDNA Construct"
    gel=g.input("library_gel","TruSeq-family gel purification and cDNA elution",
                MaterialKind.SELECTION,source=gel_source)
    excluded=g.product("gel_excluded","Material outside the retained cDNA gel fraction",
                       MaterialKind.WASTE)
    g.react("recover_library","Recover the amplified cDNA by kit-family gel purification",
            StepKind.SELECTION,((amplified,InputRole.TEMPLATE),(gel,InputRole.SELECTION)),
            (library,excluded),changes_molecule=False,source=gel_source)
    g.discard(excluded,"Source guide retains the excised cDNA fraction.")
    g.declare_reviewed_scope(("library_gel","recover_library"),gel_source)
    validation_source = "Illumina TruSeq Small RNA guide 15004197 Rev. C, Validate the Library, p. 36"
    validation_aliquot = g.product("validation_aliquot", "Kit-reference analytical library aliquot",
                                   MaterialKind.QC, state=library.state, inferred=True)
    retained = g.product("retained_library", "Gel-purified stock outside the analytical aliquot",
                         MaterialKind.LIBRARY, state=library.state, inferred=True)
    g.react("allocate_validation", "INFERRED — reserve a kit-reference Bioanalyzer aliquot",
            StepKind.SPLIT, ((library, InputRole.TEMPLATE),), (retained, validation_aliquot),
            changes_molecule=False, source=validation_source)
    bioanalyzer = g.input("validation_bioanalyzer", "Agilent 2100 Bioanalyzer with a DNA chip",
                          MaterialKind.CONDITION, source=validation_source)
    validated = g.product("validation_qc", "Analytical DNA chip material", MaterialKind.QC)
    g.react("validate_library", "INFERRED — assess library size, purity and concentration",
            StepKind.GENERIC,
            ((validation_aliquot, InputRole.TEMPLATE), (bioanalyzer, InputRole.CONDITION)),
            (validated,), changes_molecule=False, source=validation_source)
    g.mark_terminal(Terminal(validated.id, Disposition.QC,
                             "Kit-guide recommendation. Actual 2015 chip and use remain open."))
    g.declare_reviewed_scope(("allocate_validation", bioanalyzer.id, "validate_library"),
                             validation_source)
    acquisition_source = "Nojima et al. 2015, RNA-Seq Methods, PMC4410947 JATS line 149"
    platform = g.input("hiseq", "Illumina HiSeq 2000 or 2500 (per-sample instrument not stated)",
                       MaterialKind.CONDITION, source=acquisition_source)
    loaded = g.product("loaded_library", "Gel-purified mNET-seq library presented for acquisition",
                       MaterialKind.LIBRARY, state=library.state)
    g.react("load_library", "Present the recovered library for sequencing",
            StepKind.GENERIC, ((retained, InputRole.TEMPLATE), (platform, InputRole.CONDITION)),
            (loaded,), changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((platform.id, "load_library", loaded.id), acquisition_source)
    g.sequence(loaded, SequencingPlan(
        library=final_library, primers=SEQUENCING_CONTACTS, acquired_roles=ACQUIRED_ROLES,
        read_uses={"Read 1": "include", "Read 2": "extract"},
        limitation="The compatible TruSeq Small RNA footprints are inferred. "
                   "The processed one-base signal does not fix acquisition cycles or identify the loaded primers."))
    g.annotate(Highlight("phosphorylate","On-bead kinase preserves the informative end",
        "The 2015 source explicitly uses T4 PNK 3′ phosphatase minus plus ATP before RNA extraction. The Pol II-protected RNA 3′ hydroxyl is retained. "
        "No generic RNA end-repair or 3′ dephosphorylation step is substituted."))
    g.annotate(Highlight("library_pcr","Vendor family and later protocol remain distinct",
        "The March 2011 manual and current sequence table describe a six-base RPI family, not the previous model's eight-base default. "
        "The 2011 guide supplies SuperScript II; the 2016 successor instead names SuperScript III and gives a 150–230-bp final gel interval with 120–125-bp background exclusion. "
        "Those later transfer amounts, enzyme selection and gel cutoffs are not assigned to the defining 2015 experiment."))
    g.annotate(Highlight("library","Paired read semantics and computational filtering",
        "Read 2's first base gives the RNA 3′ end; Read 1 provides directionality. Processing trims adapters, drops short/unpaired reads and keeps the informative nucleotide computationally. "
        "These operations do not physically remove RNA or library molecules. Processing-intermediate signals are not all interpreted as polymerase positions. "
        "Nojima et al. do not report the acquisition cycle counts."))
    g.annotate(SourceDiscrepancy("phosphorylate", "PNKT wash-buffer concentration differs between deposited sources",
        (SourceClaim("2015 article JATS line 201 and original Document S1 text line 2502", "The PNKT bead wash contains 0.1% Triton X-100."),
         SourceClaim("GSE60358 original extraction metadata, repeated mNET-seq paragraph", "The PNKT bead wash contains 0.05% Triton X-100.")),
        "The graph preserves the wash and on-bead phosphorylation order without selecting a Triton concentration.",
        "Defining article, original supplemental methods and deposited GEO extraction metadata, independently read.",
        "The actual experimental wash concentration is unresolved; no typographical error or dose correction is assumed."))
    g.annotate(SourceDiscrepancy("mnase_digest", "MNase-buffer chromatin wash volume differs between deposited sources",
        (SourceClaim("2015 article JATS line 201 and original Document S1 text line 2498", "Isolated chromatin was washed in 100 µl of 1× MNase buffer."),
         SourceClaim("GSE60358 original extraction metadata, repeated mNET-seq paragraph (18 samples)", "Isolated chromatin was washed in 1 ml of 1× MNase buffer.")),
        "The graph keeps MNase digestion in MNase buffer without selecting a wash volume.",
        "Defining article JATS, original supplemental methods PDF text and deposited GEO extraction metadata.",
        "The actual wash volume is unresolved. The GEO paragraph also writes other microlitre/microgram amounts as ml/mg (for example 500 ml PNKT, 40 mg antibody), so its unit rendering is not used to infer any reaction dose."))
    g.declare_reviewed_scope(("native_chromatin","mnase","mnase_digest","egta","stop_mnase","fractionation","recover_soluble",
        "polii_beads","immunoprecipitate","pre_kinase_buffers","wash_before_kinase","rna_kinase","atp","phosphorylate","post_kinase_buffer","wash_after_kinase","rna_extraction","extract_rna","rna_size_rule","select_rna",
        "adapter3","ligase3","ligate3","adapter5","ligase5","ligate5","rt_primer","rt_enzyme","reverse_transcribe",
        "pcr_forward","pcr_index","pcr_enzyme","library_pcr","library"),SOURCE)
    return g.require_publishable()


def protected_rna_scene(*,phosphorylated=False,isolated=False,cleaved=True):
    sc=Scene();sc.strand('rna',[role('protected PolII-associated RNA',inferred=True)],
        mod5='P' if phosphorylated else 'OH' if cleaved else '',mod3='OH (informative class)',label='INFERRED — selected RNA end class')
    if not isolated:sc.note('rna','RNA remains associated with selected Pol II complex')
    return sc


def role_scene(con,label):
    sc=Scene();sc.strand('molecule',list(con),label=label);return sc


def walkthrough(graph):
    w=Workflow(MolecularState('0 · Native chromatin; selected PolII/RNA end reference',tuple(protected_rna_scene(cleaved=False).rows())),track_graph=False)
    def add(action,sc,name,note):w.react(action,sc.rows(),name=name,note=note)
    add('1 · MNase solubilizes chromatin while protected RNA remains associated',protected_rna_scene(),
        'INFERRED — selected protected3′OH RNA class; actual sequence unassigned',
        'The defining Results state that MNase-generated RNA5′ends are hydroxylated while PolII retains the nascent3′OH. Start from source isolated chromatin derived from about1.6×10^8cells. MNase40U/µl,37°C90s/1400rpm. The reference shows informative PolII-associated RNA, not a guarantee that every fragment is a nascent active-site end. No global RNA end-repair or inherited human NET-seq linker/circularization route is inserted. Source wash-volume discrepancy remains displayed below.')
    add('2 · Stop MNase and collect soluble chromatin',protected_rna_scene(),
        'INFERRED — RNA-containing soluble complex class',
        'Add25mM EGTA immediately; centrifuge13000rpm5min. Retain soluble supernatant and dilute in9mlNET-2; the insoluble pellet is a real separated fraction. Quenching enzyme activity does not itself purify RNA or dissociate all complexes.')
    add('3 · Immunoprecipitate the selected PolII CTD state',protected_rna_scene(),
        'INFERRED — bead-associated protected RNA class',
        'Source40µg PolII antibody,4°C1h. Wash six times with1mlNET-2 and once withPNKT before the kinase reaction. Selected CTD/antibody experiments must remain separate sample choices; no universal antibody state or complete purity is implied. The0.1%versus0.05%Triton source discrepancy is retained, not silently resolved.')
    add('4 · Phosphorylate RNA5′ends on beads, preserving3′OH',protected_rna_scene(phosphorylated=True),
        'INFERRED — intended5′P/3′OH RNA class',
        'T4PNK3′phosphatase-minus plus1mM ATP in source100µl reaction,37°C6min/1400rpm. ATP is a molecular phosphate donor, not merely a temperature/buffer condition. The phosphatase-minus enzyme choice preserves the informative3′end class; no generic phosphatase-containing RNA end repair is substituted. The source-printed0.05U/ml enzyme concentration remains qualified; no unit correction is invented.')
    add('5 · Wash, extract and select35–100nt RNA',protected_rna_scene(phosphorylated=True,isolated=True),
        'INFERRED — recovered source RNA end class',
        'Wash once in1mlNET-2 after kinase, thenTrizol extraction.8%acrylamide/7M urea gel; recover35–100nt interval using1MNaOAc/1mMEDTA and75%ethanol precipitation. Physical selection excludes other gel fractions; mapping/trimming later is a separate computation. Kinase occurs before extraction, not on a newly added isolated-RNA stock.')
    linked3 = graph.materials['linked3'].state
    add('6 · Attach RA3 to the informative RNA 3′ end', role_scene(linked3, 'INFERRED — protected RNA joined to RA3'),
        'INFERRED — kit-family RA3 bases immediately follow the RNA end',
        'The defining paper delegates library preparation to the TruSeq Small RNA kit. Illumina documentation dated April 2015 names the same RA3 bases as the current sequence table. The precise terminal modifications of the ordered adapter remain open.')
    w.ligate_adapter('7 · Attach the 5′ adapter', graph.steps['ligate5'].geometry,
        graph.materials['linked5'].state.rows(), name='INFERRED — retain RA3 as the opposite 5′ adapter is added',
        note='The 2011 kit guide describes ligation of the 5′ adapter after RA3. '
             'The standard RA5 sequence is drawn; Illumina does not print its terminal modifications.')
    add('8 · Anneal the kit-family RT primer',graph.materials['primed_two_adapter_rna'].state,
        'INFERRED — conditional RNA RT Primer contact on RA3',
        'The TruSeq manual combines RTP with the dual-adapter RNA. The manufacturer '
        'sequence table gives an RTP with a 21-base complementary arm against RA3. '
        'Its leading G is shown outside the RA3-paired interval. The study prints no '
        'primer, so the standard Illumina RTP is drawn as inferred vendor chemistry.')
    add('9 · Reverse-transcribe the adapter-bearing RNA',
        graph.materials['cdna'].state,
        'INFERRED — retained adapter-copy interval and variable RNA-derived sequence',
        'The named kit converts the RNA to first-strand cDNA before amplification. '
        'The adapter-family copy is a reference for the selected 2015 workflow.')
    add('10 · Amplify and index the first-strand cDNA',
        role_scene(graph.materials['amplified_cdna'].state,
                   'INFERRED — TruSeq Small RNA library from RP1 and RPI'),
        'INFERRED — standard RP1 and RPI primers add P5 and P7',
        'The named kit amplifies the cDNA with RP1 and a six-base RPI index primer (standard Illumina sequences, inferred). The paper does not report which RPI index each sample used, so the index stays N6. No eight-base default or UMI is introduced.')
    add('11 · Reserve a kit-reference DNA chip aliquot',
        role_scene(graph.materials['retained_library'].state,
                   'Gel-purified stock retained outside the analytical assay'),
        'INFERRED — the manufacturer recommends Bioanalyzer validation',
        'The kit guide uses a separate DNA chip aliquot to assess size, purity and concentration. '
        'The defining 2015 experiment does not identify a chip or affirm this optional assessment.')
    add('12 · Paired sequencing reports the protected RNA3′end',
        role_scene(graph.materials['loaded_library'].state, 'Same library before acquisition'),
        'Read 2 first base reports the RNA 3′ end',
        'The defining study reports paired HiSeq2000/2500 data. Read2 first base gives the informative RNA3′end andRead1 gives strand direction. Nojima et al. do not report cycle counts or index reads; the separate ChrRNA-seq51base statement is not borrowed. RNA-processing intermediates can also contribute3′ends, so not every mapped end is equated to an elongating polymerase. Adapter trimming/read filtering do not physically remove library molecules.')
    return w


def retained_route(graph):
    start = graph.materials["sized_rna"]
    selected = Scene()
    selected.strand("rna", tuple(start.state), mod5="P", mod3="OH",
                    label="Selected protected RNA end class")
    workflow = Workflow(MolecularState(start.label, tuple(selected.rows())), track_graph=False)
    for endpoint, title, note in (
        ("linked3", "Add the adapter at the informative RNA 3′ end",
         "The selected RA3 interval uses the documented kit-family sequence."),
        ("linked5", "Add the opposite RNA adapter",
         "Its 3′ end joins the phosphorylated RNA 5′ end. The opposite junction is retained."),
        ("primed_two_adapter_rna", "Anneal the RT primer at the 3′ adapter",
         "The pairing shown uses the documented kit-family contact."),
        ("cdna", "Copy the two-adapter RNA",
         "The copied 3′ boundary becomes the end used by the paired readout."),
        ("amplified_cdna", "Amplify and index the library",
         "Successive inferred RP1 and RPI copies supply the P5 and P7 ends."),
        ("loaded_library", "Recover the amplified library for sequencing",
         "Gel recovery carries the indexed molecule into the loaded HiSeq library."),
    ):
        material = graph.materials[endpoint]
        state = material.state
        if endpoint in ('amplified_cdna', 'loaded_library'):
            scene = Scene.duplex(list(state), label=material.label,
                                 unpaired=tuple(seg.name + "'" for seg in state if seg.is_role_token()))
        else:
            scene = role_scene(state, material.label) if isinstance(state, Construct) else state
        workflow.react(title, scene.rows(), name=material.label, note=note)
    return workflow_panel(workflow, cls="long")


def render_page():
    from page import head, info
    from protocol_views import SequencingReadout, SourceRead, WorkflowSection, assemble_page

    graph = protocol_graph().require_publishable()
    return assemble_page(graph, [
        head(TITLE), '<div class="wrap" data-protocol-complete="true"><h1>mNET-seq</h1>',
        '<p>Profile RNA associated with native human RNA polymerase II. '
        '<a href="https://doi.org/10.1016/j.cell.2015.03.027">Nojima et al. (2015)</a>.</p>',
        '<p>The paper and GEO metadata give different chromatin wash volumes and bead-wash '
        'detergent concentrations. The selected graph retains the operation order.</p>',
        '<h2>Retained molecular route</h2>',
        '<p>On-bead phosphorylation prepares the RNA 5′ end for ligation. '
        'The retained 35–100-nt fraction carries the protected 3′ end.</p>',
        retained_route(graph),
        '<details><summary>Full chromatin preparation, RNA selection and library workup</summary>',
        WorkflowSection("Complete molecular preparation"),
        '</details>',
        '<details><summary>Source discrepancies, manufacturer versions and supporting molecular views</summary>',
        info(SOURCE), info(CAVEAT),
        info(f'<a href="{DATED_RA3}">Illumina Small RNA v1.0 release notes, April 2015</a> report '
             'the RA3 bases for the named kit family.'),
        AnnotationSlot.INTRO,
        AnnotationSlot.BEFORE_WORKFLOW,
        AnnotationSlot.AFTER_WORKFLOW,
        workflow_panel(walkthrough(graph)),
        *['<p>' + entry + '</p>' for entry in oligos()],
        '</details>',
        SequencingReadout(
            'loaded_library', caption='INFERRED — mNET-seq library using the source-named TruSeq Small RNA kit',
            note='Read 1 assigns transcriptional strand. The first nucleotide of aligned Read 2 '
                 'maps to the original protected RNA 3′ end. These ends include transcription '
                 'and RNA processing intermediates. Nojima et al. do not report the RPI index used.',
            reads=(
                SourceRead('Read 1', 'not reported', 'Protected-RNA-derived sequence for paired alignment', 'include'),
                SourceRead('Read 2', 'not reported', 'First base retained computationally as the RNA 3′ end', 'extract'),
            )),
        AnnotationSlot.SEQUENCING,
        '<p class="research-notes"><a href="01_mnet_seq.html">Research notes</a></p></div>',
    ], collapse_detail_views=True)
