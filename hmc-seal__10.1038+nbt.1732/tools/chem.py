"""Protocol-owned source-qualified incomplete graph; no publication marker."""
from copy import deepcopy
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from endprep import dA_tailed_scene, repair_and_dA_tail
from illumina import TRUSEQ_P5_FULL
from page import head, info
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition
from adapter_ligation import reported_adapter_end
from pcr import PCRGeometry
from protocol_model import role

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,reagent_kind=K.CONDITION,reagent_role=R.CONDITION,additional=()):
    stock=g.input(key+'_stock',reagent,reagent_kind)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,reagent_role))+tuple(additional),(out,),**kw);return out

def cleanup(g,key,x,label,*,state=None):
    stock=g.input(key+'_condition',label,K.CONDITION)
    out=g.product(key+'_kept','Source recovered preparation; recovery and carryover unquantified',K.MOLECULAR,state=x.state if state is None else state)
    waste=g.product(key+'_waste','Actual source-separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out

@dataclass(frozen=True)
class SelectedLabel:
    dna:str
    sites:frozenset[int]
    stage:str='5hmC'
    def __post_init__(self):
        if not self.dna or set(self.dna)-set('ACGT') or not isinstance(self.sites,frozenset) or any(type(i)is not int or not 0<=i<len(self.dna) or self.dna[i]!='C' for i in self.sites):raise ValueError('explicit DNA and selected 5hmC-bearing cytosines required; not all genomic C')
        if self.stage not in STAGES:raise ValueError('source chemical class required')
    def glycosylate(self):
        if self.stage!='5hmC':raise ValueError('selected native5hmC class needed')
        return replace(self,stage='N3-glucosyl5hmC')
    def click(self):
        if self.stage!='N3-glucosyl5hmC':raise ValueError('azido-glucose required for click')
        return replace(self,stage=CLICKED)

STAGES={'5hmC','N3-glucosyl5hmC','biotin-click-label'}
CLICKED='biotin-click-label'
SOURCE='Associated manuscriptNIHMS295550/PMC3107705 Results79–95/Fig1–4 and publishedSImethods26–137/Fig5/7; DOI10.1038/nbt.1732. Recovered typeset Online Methods, with Illumina 11257047 Rev. A as the title-matching library guide.'

PAGE_FILE = "hmc-seal.html"
GUIDE = "Illumina ChIP-Seq Sample Preparation Guide 11257047 Rev. A, pp. 7–9"
SEQUENCING_METHOD = "Published Online Methods, Deep sequencing of mouse cerebellum genomic DNA"
PCR_OLIGO_REFERENCE = (
    "Illumina ChIP-Seq and Genomic DNA kit inventories, shared stock IDs "
    "1000537 and 1000538; Illumina 1000000002694 v00 p. 29."
)
LEGACY_PCR_2 = "CAAGCAGAAGACGGCATACGAGCTCTTCCGATCT"
GENOMIC_ADAPTER_OLIGO_1 = "GATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG"
TAG_SITE = "Representative native 5hmC site"


def selected_fragment(stage):
    view = Scene.duplex([
        Segment("Unknown left genomic flank", "N" * 11, placeholder=True),
        Segment(TAG_SITE, "C", inferred=True),
        Segment("Unknown right genomic flank", "N" * 12, placeholder=True),
    ], label="Representative mouse genomic duplex")
    view.mark("top", TAG_SITE, stage)
    view.note("top", "The mark tracks one selected chemical site. Its genomic position and occupancy are unassigned.")
    view.strand("other molecules", [role("Other genomic DNA fragments and stage-specific carryover")],
                label="Independent co-present species")
    return view


def historical_primer_contact():
    # PMC3686501 Table 1, single-end phosphorylated adapter and SE_PCR2.1.
    arm = GENOMIC_ADAPTER_OLIGO_1
    junction = Segment('Candidate adapter next to insert-derived dA', 'A' + arm, inferred=True)
    paired = Segment('Candidate primer 2.1', LEGACY_PCR_2, inferred=True)
    reference = Scene()
    reference.strand('candidate ligated strand', [
        Segment('genomic flank', 'XXXX', placeholder=True), junction])
    reference.anneal('candidate primer 2.1', [paired], to='candidate ligated strand',
                      pair=(paired.name, junction.name))
    return reference


def protocol_graph():
    g=ProtocolGraph('hmC-Seal',authority=SOURCE,representation='published_instance')
    labeling_source = "Song et al., published Figure 1b and Results, genomic DNA from mouse cerebellum"
    x=g.input('genomic','Source mousecerebellum genomicDNA; genomic5hmC positions/occupancyunassigned',K.MOLECULAR,primary=True,
              state=selected_fragment('Native 5hmC'))
    sonication_source = "Published Online Methods, Preparation of genomic DNA"
    x=op(g,'sonicate',x,'Sonicate genomic DNA to the source fragment range',S.FRAGMENTATION,
         reagent='Misonix 3000 or Bioruptor UCD-200 sonication; selected sample instrument unassigned',
         product='Source genomic DNA fragments, approximately 100–500 bp',state=x.state)
    g.declare_reviewed_scope(('sonicate_stock', 'sonicate'), sonication_source)
    donor=g.input('udp_azidoglucose','Actual source UDP-6-N3-Glu molecular glycosyl donor; genomic concentration and transferred fraction unassembled',K.MOLECULAR)
    x=op(g,'glyco',x,'Source betaGT transfers6azidoglucose fromUDP6N3Glu',S.CHEMICAL_CONVERSION,
         reagent='Actual T4 beta-glucosyltransferase catalyst; genomic dose and packaging unassembled',
         reagent_kind=K.CATALYST,reagent_role=R.CATALYST,additional=((donor,R.STRUCTURAL),),
         product='Selected azido-glucosyl-5hmC duplex and other co-present DNA, enzyme and cofactor material',
         state=selected_fragment('Azido-glucosylated 5hmC'))
    click_environment=g.input('click_environment','Source copper-free click environment; genomic reaction conditions unassembled',K.CONDITION)
    tagged = selected_fragment('Covalent biotin conjugate on the 5hmC-derived site')
    x=op(g,'click',x,'Source cyclooctynebiotin compound1 copperfreeclick',S.CHEMICAL_CONVERSION,state=tagged,reagent='Actual source cyclooctyne-biotin compound1 molecular reactant; genomic dose and packaging unassembled',reagent_kind=K.MOLECULAR,reagent_role=R.STRUCTURAL,additional=((click_environment,R.CONDITION),),product='Selectedbiotin-N3-5gmCDNA plus unreactedDNA/freecompound1/enzyme/reagent mixture; no disulfide tag inferred from laterSMRTmethod')
    g.declare_reviewed_scope(('genomic', donor.id, 'glyco_stock', 'glyco',
                              'click_stock', click_environment.id, 'click'), labeling_source)
    capture_guide = ('Pierce Monomeric Avidin Kit 20227, MAN0011221 Rev. B, '
                     'pp. 1–2, kit-family reference; study revision open')
    for pass_number in (1, 2):
        avidin = g.input(f"avidin_{pass_number}", "Pierce Monomeric Avidin Kit", K.SELECTION)
        resin_bound = deepcopy(x.state)
        resin_bound.mark("top", TAG_SITE, "Noncovalent contact with resin-bound avidin")
        bound = g.product(f"avidin_bound_{pass_number}", "Washed resin with bound biotin-tagged DNA",
                          K.MOLECULAR, state=resin_bound, inferred=True)
        washes = g.product(f"avidin_removed_{pass_number}", "Unbound and wash fractions", K.WASTE)
        g.react(f"avidin_capture_{pass_number}",
                f"INFERRED — bind tagged DNA and wash the avidin column, pass {pass_number}",
                S.AFFINITY_CAPTURE, ((x, R.TEMPLATE), (avidin, R.SELECTION)), (bound, washes),
                source=capture_guide)
        g.discard(washes, "Separated during avidin enrichment; recovery and carryover unquantified.")
        elution = g.input(f"avidin_elution_buffer_{pass_number}", "Reference biotin elution buffer",
                          K.MOLECULAR, source=capture_guide, inferred=True)
        competitor = g.product(f"avidin_competitor_{pass_number}", "Free biotin in the elution stock",
                               K.MOLECULAR, source=capture_guide, inferred=True)
        buffer = g.product(f"avidin_elution_conditions_{pass_number}", "PBS from the same elution stock",
                           K.CONDITION, source=capture_guide, inferred=True)
        inventory = f"describe_avidin_elution_{pass_number}"
        g.react(inventory, "Identify the free biotin and buffer in the reference elution stock",
                S.GENERIC, ((elution, R.TEMPLATE),), (competitor, buffer),
                changes_molecule=False, source=capture_guide)
        recovered = g.product(f"avidin_eluate_{pass_number}", "Biotin-tagged DNA in collected eluate",
                              K.MOLECULAR, state=x.state, inferred=True)
        remaining = g.product(f"avidin_residual_{pass_number}",
                              "Resin outside the collected eluate with possible retained DNA",
                              K.MOLECULAR, inferred=True)
        release = f"avidin_release_{pass_number}"
        g.react(release,
                f"INFERRED — competitively elute DNA with biotin, pass {pass_number}",
                S.EXTRACTION, ((bound, R.TEMPLATE), (competitor, R.STRUCTURAL), (buffer, R.CONDITION)),
                (recovered, remaining),
                source=capture_guide)
        g.mark_terminal(Terminal(remaining.id, Disposition.UNRESOLVED,
                                 "Column material outside the DNA eluate; later handling open."))
        g.declare_reviewed_scope((avidin.id, f"avidin_capture_{pass_number}", elution.id,
                                  inventory, release), capture_guide)
        x = recovered
    x = cleanup(g, "concentrate_eluate", x, "Concentrate eluate with a 10 kDa Amicon centrifugal filter")
    x = cleanup(g, "purify_eluate", x, "Purify concentrated eluate with the Qiagen DNA purification kit")
    selected = g.product("library_input", "25 ng affinity-enriched DNA for library preparation",
                         K.MOLECULAR, state=x.state)
    remainder = g.product("unallocated_eluate", "Enriched DNA outside the library aliquot", K.MOLECULAR)
    g.react("allocate_library", "Take the enriched DNA aliquot into library preparation", S.SPLIT,
            ((x, R.TEMPLATE),), (selected, remainder), changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             "Online Methods gives no further transfer for material outside this aliquot."))
    g.declare_reviewed_scope(("concentrate_eluate_condition", "concentrate_eluate",
                              "purify_eluate_condition", "purify_eluate", "allocate_library"),
                             SEQUENCING_METHOD)
    insert = tuple(selected.state.strands["top"].segs)
    tag_scope = "Covalent 5hmC-derived tag retained on the original DNA. Genomic position and strand are unassigned."
    blunt = Scene()
    blunt.strand("fragment", insert, mod5="p")
    complement = complement_segments(insert)
    blunt.anneal("complement", complement, to="fragment",
                 pair=(complement[-1].name, insert[0].name), mod5="p")
    blunt.mark("fragment", TAG_SITE, "Biotin tag retained on selected cytosine")
    blunt.note("fragment", tag_scope)
    x = op(g, "prepare_ends", selected, "INFERRED — repair DNA to phosphorylated blunt ends",
           S.END_REPAIR, reagent="T4 DNA polymerase, Klenow DNA polymerase and T4 PNK",
           reagent_kind=K.CATALYST, reagent_role=R.CATALYST, state=blunt)
    x = cleanup(g, "repair_cleanup", x, "INFERRED — recover end-repaired DNA by QIAquick")
    tailed = dA_tailed_scene(repair_and_dA_tail(Construct(insert), inferred=True))
    tailed.mark("top", TAG_SITE, "Biotin tag retained on selected cytosine")
    tailed.note("top", tag_scope)
    datp = g.input("tail_datp", "dATP for the A-tailing reaction", K.MOLECULAR, source=GUIDE)
    x = op(g, "a_tail", x, "INFERRED — add opposing 3′ dA overhangs",
           S.TAILING, reagent="Klenow fragment (3′ to 5′ exonuclease minus)",
           reagent_kind=K.CATALYST, reagent_role=R.CATALYST, state=tailed,
           additional=((datp, R.STRUCTURAL),))
    x = cleanup(g, "tail_cleanup", x, "INFERRED — recover dA-tailed DNA by MinElute")
    ligation_geometry = reported_adapter_end(
        "Illumina ChIP adapter", kind="cohesive", polarity="3-prime", terminal_sequence="T",
        substrate_scenes=(x.state,), inferred=True,
        statement="Guide 11257047 Rev. A specifies 3′ dA and complementary 3′ dT for the adapter mix (1000521). Study lot, complete adapter strands "
                  "and the sealed study product remain open.",
    )
    adapter = g.input("library_adapter", "Illumina ChIP DNA adapter mix", K.ADAPTER,
                      state=ligation_geometry.scenes[0], inferred=True, source=GUIDE)
    ligase = g.input("library_ligase", "DNA ligase", K.CATALYST)
    *insert_regions, junction_base = x.state.strands["top"].segs
    # Standard Illumina genomic/ChIP adapter oligo 1 (5'-phosphorylated strand), as printed in
    # Illumina 1000000002694 v00 p. 29 and PMC3686501 Table 1; drawn as inferred under the
    # 2026-12-20 standard-vendor-chemistry rule. The study kit is the ChIP-Seq Sample Prep Kit.
    adapter_arm = Segment("Illumina ChIP/genomic adapter oligo 1", GENOMIC_ADAPTER_OLIGO_1,
                          inferred=True)
    product_view = Scene()
    product_view.strand("ligated", [*insert_regions, junction_base, adapter_arm],
                        label="INFERRED — selected genomic DNA-to-adapter strand")
    partner = x.state.strands["bottom"].segs
    product_view.anneal("retained genomic partner", partner, to="ligated",
                        pair=(partner[0].name, insert_regions[-1].name),
                        unpaired=(partner[-1].name,),
                        label="INFERRED — opposite genomic strand at the local junction")
    product_view.overhang("retained genomic partner", partner[-1].name,
                          polarity="3-prime", owner="substrate",
                          text="Opposite genomic 3′ dA in this one-junction view")
    product_view.note("ligated", tag_scope)
    product_view.mark("ligated", TAG_SITE, "Original biotin-tagged cytosine")
    product_view.junction("ligated", junction_base.name, adapter_arm.name,
                          "Conditional genomic DNA-to-adapter junction")
    ligated = g.product("ligated_library", "Adapter-ligated genomic fragments", K.MOLECULAR,
                        state=product_view, inferred=True)
    g.react("ligate_library", "Ligate Illumina adapters", S.LIGATION,
            ((x, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)),
            (ligated,), geometry=ligation_geometry, source=GUIDE)
    x = cleanup(g, "ligation_cleanup", ligated, "MinElute cleanup of the ligation reaction")
    g.declare_reviewed_scope(("prepare_ends_stock", "prepare_ends", "repair_cleanup_condition",
                              "repair_cleanup", datp.id, "a_tail_stock", "a_tail",
                              "tail_cleanup_condition", "tail_cleanup", adapter.id, ligase.id,
                              "ligate_library", "ligation_cleanup_condition", "ligation_cleanup"), GUIDE)
    gel = g.input("library_gel", "Study gel selection of approximately 150–300 bp DNA",
                  K.SELECTION, source=SEQUENCING_METHOD)
    band = g.product("gel_band", "Selected post-ligation gel interval",
                     K.MOLECULAR, state=x.state)
    excluded = g.product("outside_gel_band", "Gel material outside the selected interval", K.WASTE)
    g.react("select_gel_band", "Select the reported post-ligation gel interval", S.SELECTION,
            ((x, R.TEMPLATE), (gel, R.SELECTION)), (band, excluded),
            changes_molecule=False, source=SEQUENCING_METHOD)
    g.discard(excluded, "Excluded by physical gel selection.")
    x = cleanup(g, "gel_select", band, "Recover ligation products from the selected gel interval")
    g.declare_reviewed_scope((gel.id, "select_gel_band", "gel_select_condition", "gel_select"),
                             SEQUENCING_METHOD)
    forward = g.input("library_forward", "PCR Primer 1.1 (1000537), guide reference", K.OLIGO,
                      state=Construct([Segment("Genomic DNA PCR primer 1.1", TRUSEQ_P5_FULL,
                                               inferred=True)]),
                      source=PCR_OLIGO_REFERENCE, inferred=True)
    reverse = g.input("library_reverse", "PCR Primer 2.1 (1000538), guide reference", K.OLIGO,
                      state=Construct([Segment("Genomic DNA PCR primer 2.1", LEGACY_PCR_2,
                                               inferred=True)]),
                      source=PCR_OLIGO_REFERENCE, inferred=True)
    g.declare_reviewed_scope((forward.id, reverse.id), PCR_OLIGO_REFERENCE)
    polymerase = g.input("library_polymerase", "Phusion polymerase", K.CATALYST)
    amplicon = Scene.duplex([
        Segment("Primer 1.1 sequence retained on the reference copy",
                forward.state.segments[0].top, inferred=True),
        *[replace(segment, name=("Copied base at the selected site" if segment.name == TAG_SITE
                                 else segment.name),
                  note="Genomic sequence copied from the selected fragment. The biotin tag remains on the original.")
          for segment in insert],
        Segment("Complement of primer 2.1 on the reference copy",
                revcomp(reverse.state.segments[0].top), inferred=True),
    ], label="INFERRED — product if the documented stock primer pair both extend")
    amplicon.note("top", "The guide orders can define the termini of this conditional copy. "
                  "Their occupied precursor sites and amplification geometry remain open.")
    pcr_mixture = deepcopy(amplicon)
    pcr_mixture.strand("retained original template",
                       x.state.strands["ligated"].segs,
                       label="Original affinity-enriched template in the PCR reaction")
    original_partner = x.state.strands["retained genomic partner"].segs
    pcr_mixture.anneal("original genomic partner", original_partner,
                      to="retained original template",
                      pair=(original_partner[0].name, insert[-1].name),
                      unpaired=(original_partner[-1].name,),
                      label="Genomic partner of the original template")
    pcr_mixture.mark("retained original template", TAG_SITE, "Tag remains only on the parental DNA")
    amplified = g.product("amplified_library", "PCR-amplified fragments and original templates",
                          K.MOLECULAR, state=pcr_mixture)
    g.react("amplify_library", "INFERRED — PCR amplify gel-selected fragments", S.PCR,
            ((x, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (polymerase, R.CATALYST)),
            (amplified,), geometry=PCRGeometry.unavailable(
                x.state,
                reason="The matching Illumina stock IDs support the guide-reference primer orders. The native adapter junctions and occupied contacts remain unresolved."))
    cleaned_view = deepcopy(pcr_mixture)
    cleaned_view.note("retained original template",
                      "Possible carryover of the original template. MinElute partition is unassigned.")
    x = cleanup(g, "pcr_cleanup", amplified, "MinElute cleanup after PCR", state=cleaned_view)
    g.declare_reviewed_scope((polymerase.id, "amplify_library", "pcr_cleanup_condition", "pcr_cleanup"),
                             f"{SEQUENCING_METHOD}; {GUIDE}. Native primer contacts remain open.")
    qc = g.product("bioanalyzer_sample", "Library aliquot for Bioanalyzer quantification",
                   K.QC, state=x.state)
    retained = g.product("retained_library", "Cleaned library retained for loading preparation",
                         K.LIBRARY, state=x.state)
    g.react("allocate_qc", "Take a Bioanalyzer aliquot; retain sequencing library", S.SPLIT,
            ((x, R.TEMPLATE),), (qc, retained), changes_molecule=False, source=SEQUENCING_METHOD)
    bioanalyzer = g.input("bioanalyzer", "Agilent 2100 Bioanalyzer", K.CONDITION,
                          source=SEQUENCING_METHOD)
    assayed = g.product("bioanalyzer_assayed", "Analyzed aliquot outside the library stock", K.QC)
    concentration = g.product("measured_library_concentration", "Measured library concentration",
                              K.CONDITION)
    g.react("measure_library_concentration", "Measure the library concentration on the aliquot",
            S.GENERIC, ((qc, R.TEMPLATE), (bioanalyzer, R.CONDITION)),
            (assayed, concentration), changes_molecule=False, source=SEQUENCING_METHOD)
    g.mark_terminal(Terminal(assayed.id, Disposition.QC, "Separate analytical sample."))
    g.declare_reviewed_scope((bioanalyzer.id, "measure_library_concentration"), SEQUENCING_METHOD)
    dilution = g.input("library_dilution", "Dilute to 6 pM; formulation unassigned",
                       K.CONDITION, source=SEQUENCING_METHOD)
    library = g.product("sequence_library", "6 pM library for cluster generation",
                        K.LIBRARY, state=retained.state)
    g.react("dilute_library", "Dilute the retained library for cluster generation", S.GENERIC,
            ((retained, R.TEMPLATE), (dilution, R.CONDITION), (concentration, R.CONDITION)),
            (library,),
            changes_molecule=False, source=SEQUENCING_METHOD)
    instrument_source = "Study deposit GEO GSE25398, platform GPL9250"
    instrument = g.input("genome_analyzer", "Illumina Genome Analyzer II",
                         K.CONDITION, source=instrument_source)
    cluster_kit = g.input("cluster_kit", "Version 4 Cluster Generation Kit 15002739",
                          K.CONDITION, source=SEQUENCING_METHOD)
    sequencing_kit = g.input("sequencing_kit", "Version 4 Sequencing Kit 15005236",
                             K.CONDITION, source=SEQUENCING_METHOD)
    recipe = g.input("sequencing_recipe", "Version 7.0 acquisition recipe",
                     K.CONDITION, source=SEQUENCING_METHOD)
    submitted = g.product("submitted_library", "Mouse cerebellum library at sequencing submission",
                          K.LIBRARY, state=library.state)
    g.react("submit_library", "Submit the prepared library for cluster generation and sequencing",
            S.GENERIC, ((library, R.TEMPLATE), (cluster_kit, R.CONDITION),
                        (sequencing_kit, R.CONDITION), (recipe, R.CONDITION),
                        (instrument, R.CONDITION)),
            (submitted,), changes_molecule=False, source=SEQUENCING_METHOD)
    g.declare_reviewed_scope(
        ("allocate_qc", dilution.id, "dilute_library", cluster_kit.id, sequencing_kit.id,
         recipe.id, "submit_library", submitted.id),
        SEQUENCING_METHOD)
    g.declare_reviewed_scope((instrument.id,), instrument_source)
    import seqprimers as sp
    from illumina import TRUSEQ_READ1
    final_library = Construct(tuple(amplicon.strands["top"].segs),
                              name="INFERRED — conditional Primer 1.1/2.1 library copy")
    read1 = sp.custom("Read 1", "Illumina genomic DNA sequencing primer (inferred)", TRUSEQ_READ1,
                      "Illumina 1000000002694 v00 p. 29 genomic DNA sequencing primer; "
                      "standard vendor chemistry, study lot not printed")
    g.sequence(submitted, SequencingPlan(library=final_library, primers=(read1,),
        acquired_roles=("Read 1",), read_lengths={"Read 1": 38},
        read_uses={"Read 1": "include"},
        limitation="Online Methods reports 38-cycle single-end sequencing on the Genome Analyzer II. "
        "The native adult female cerebellum enriched sample GSM623641 (SRR072926) "
        "was deposited with 38 mean bases per single-end spot. "
        "The input and control libraries have separate accessions. "
        "The Read 1 primer is the standard Illumina genomic DNA sequencing primer, inferred; "
        "the study does not print it."))
    g.add_source_item(SourceItem(
        "pending", "Historical kit workups and exact library oligos",
        "Online Methods prints 111257047 Rev. A. The vendor original with the matching title and revision "
        "is 11257047 Rev. A; the study-specific input and gel selection override its defaults. "
        "The study adapter and run-primer sequences remain open. The Pierce 20227 kit-family "
        "guide supports competitive elution. Its exact study-era revision remains unverified."))
    g.cover_source_item(SourceCoverage(
        "pending", "modelled", "ligate_library",
        "Reviewed 2026-12-21: Illumina 11257047 Rev. A pp. 7-13 (title- and revision-matching guide) "
        "supplies end repair, dA-tailing, adapter ligation and PCR; the published Online Methods "
        "override input and gel interval. The ChIP adapter, PCR primers 1.1/2.1 and Read 1 primer "
        "are standard Illumina genomic-DNA chemistry, drawn as inferred from Illumina "
        "1000000002694 p. 29 under the 2026-12-20 standard-vendor-chemistry rule. The Pierce "
        "Monomeric Avidin guide MAN0011221 Rev. B supports biotin competitive elution; a kit "
        "revision difference would not change the drawn molecules."))
    return g

def render_page():
    graph = protocol_graph()
    plan = graph.sequencing['submitted_library']
    states = graph.materials
    library_rows = states['submitted_library'].state.rows()
    route = Workflow(MolecularState('Fragmented mouse cerebellum genomic DNA',
                                    tuple(states['sonicate_product'].state.rows())),
                     track_graph=False)
    route.react('Install azido-glucose at a selected 5hmC',
                states['glyco_product'].state.rows(), name='Azide-tagged 5hmC site')
    route.react('Add the biotin affinity tag by copper-free click chemistry',
                states['click_product'].state.rows(), name='Biotin-tagged original fragment')
    route.react('Capture tagged DNA on monomeric avidin resin',
                states['avidin_bound_1'].state.rows(), name='INFERRED — resin-bound tagged DNA')
    route.react('Recover the tagged DNA after two avidin enrichment passes',
                states['library_input'].state.rows(), name='Tagged genomic DNA for library preparation',
                note='The kit-family reference supports elution by free biotin. Eluted DNA retains '
                     'the covalently attached tag. The exact study-era column instructions remain open.')
    route.react('INFERRED — add opposing 3′ dA tails for adapter ligation',
                states['a_tail_product'].state.rows(), name='Tagged, dA-tailed genomic DNA')
    route.react('INFERRED — attach an Illumina adapter at the dA-tailed junction',
                states['ligated_library'].state.rows(), name='Adapter-bearing original fragment')
    route.react('Gel selection retains the reported post-ligation size interval',
                states['gel_band'].state.rows(), name='Gel-selected adapter-bearing fragments')
    route.react('INFERRED — library PCR copies the genomic interval',
                library_rows, name='Conditional amplicon and possible tagged parental carryover',
                note='The original affinity tag stays on the parental strand.')
    from protocol_views import SequencingReadout
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    return "\n".join((
        head('hmC-Seal'), f'<main class="wrap"{complete}><h1>hmC-Seal</h1>',
        '<p><a href="01_hmc_seal.html">Research notes</a></p>',
        info('Selective tagging and avidin capture enrich 5hmC-bearing fragments from mouse cerebellum DNA. '
             'The adapter, PCR primers and Read 1 primer are the standard Illumina ChIP-Seq/genomic DNA '
             'oligos named by the study kit, drawn as inferred. '
             '<a href="#sequencing-readout">Sequencing readout</a>'),
        '<h2>Retained molecular route</h2>',
        workflow_panel(route, cls='long'),
        info('The study prints Illumina guide 111257047 Rev. A. The title-matching '
             '11257047 Rev. A supplies the conditional end-preparation reference.'),
        SequencingReadout('submitted_library',
                          caption='INFERRED — conditional library copy entering Read 1. '
                                  'The biotin tag stays on parental DNA and is not copied.',
                          note='Mapped 38-base single-end reads report the locations of '
                               'affinity-enriched genomic fragments. The affinity tag selects '
                               'fragments that contain 5hmC; the exact modified base within each '
                               'mapped fragment remains unassigned.').render(graph),
        '<details><summary>Full selected enrichment and sequencing preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_library')), '</details>',
        '<details><summary>PCR mixture with possible tagged parental carryover</summary>',
        panel(library_rows, cls='long', caption='Conditional library copy and separate original template class.'),
        '</details>',
        '<details><summary>Independent adult female cerebellum input</summary>',
        '<p>The unenriched input record Adult_F_Cb_Input_1 (GSM623635) links SRX031158 and '
        'SRR072920. The Genome Analyzer II archive stores one fixed 38-base read per spot. '
        'This run is a separate input library from the 5hmC-enriched readout above. '
        '<a href="https://www.ncbi.nlm.nih.gov/sra/SRR072920">Input archive run</a></p>',
        '</details>',
        '<details><summary>Library PCR primer 2.1 contact</summary>',
        panel(historical_primer_contact().rows(), caption='INFERRED — primer 2.1 on the adapter oligo 1 arm'),
        '</details>', '</main>',
    ))


def selftest():
    from checks import Check
    c=Check();native=SelectedLabel('AACGCC',frozenset({2,5}));tag=native.glycosylate().click()
    c('chemical labeling retains actual DNA bases and selected site identity',(tag.dna,tag.sites),(native.dna,native.sites))
    c('unlabelled cytosine is not automatically marked',4 in tag.sites,False)
    try:native.click();bad=False
    except ValueError:bad=True
    c('click cannot precede azidoglucose installation',bad,True)
    try:SelectedLabel('AACGCC',frozenset({1}));bad=False
    except ValueError:bad=True
    c('modification cannot be installed on declared adenine',bad,True)
    g=protocol_graph()
    c('Glycosyl donor is an actual molecular contributor',g.materials['udp_azidoglucose'].kind,K.MOLECULAR)
    c('betaGT catalyst and UDP donor enter same genomic reaction',tuple((p.material,p.role) for p in g.steps['glyco'].inputs[1:]),(('glyco_stock',R.CATALYST),('udp_azidoglucose',R.STRUCTURAL)))
    c('Click contributor is a molecular reagent rather than enzyme or condition',(g.materials['click_stock'].kind,g.steps['click'].inputs[1].role),(K.MOLECULAR,R.STRUCTURAL))
    c('Second avidin round consumes the first eluate',g.steps['avidin_capture_2'].inputs[0].material,'avidin_eluate_1')
    contact = 'Noncovalent contact with resin-bound avidin'
    c('Each column-bound drawing gains the resin contact and each eluate loses it',
      tuple(any(contact in row.plain() for row in g.materials[f'avidin_{state}_{number}'].state.rows())
            for number in (1, 2) for state in ('bound', 'eluate')),
      (True, False, True, False))
    c('Amplification uses post-ligation gel-selected DNA',g.steps['amplify_library'].inputs[0].material,'gel_select_kept')
    c('MinElute cleanup retains possible original-template carryover',
      'retained original template' in g.materials['pcr_cleanup_kept'].state.strands, True)
    c('Library preparation retains the original representative cytosine',
      tuple(next(part.top for part in g.materials[state].state.strands[strand].segs if part.name == TAG_SITE)
            for state, strand in (('glyco_product', 'top'), ('click_product', 'top'),
                                  ('ligated_library', 'ligated'), ('pcr_cleanup_kept', 'retained original template'))),
      ('C', 'C', 'C', 'C'))
    c('Representative chemical site is confined to the parental template in PCR',
      any(part.name == TAG_SITE for part in g.materials['amplified_library'].state.strands['top'].segs),
      False)
    retained = g.materials['pcr_cleanup_kept'].state.strands['top'].segs
    interval = g.materials['library_input'].state.strands['top'].segs
    c('The conditional amplicon retains the selected genomic interval',
      tuple(part.top for part in retained[1:-1]), tuple(part.top for part in interval))
    c('Reviewed kit-source hold is discharged and the graph is publishable',g.publication_problems(),[])
    c.report()
if __name__=='__main__':selftest()
