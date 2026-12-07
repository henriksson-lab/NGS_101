"""2010 CAP-seq affinity chemistry and bounded predecessor stages."""
from copy import deepcopy
from chemdraw import Construct, Scene, Segment, complement_segments, revcomp
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRGeometry, PrimerExtension
from protocol_model import role
from protocol_graph import DetailView, ProtocolGraph,MaterialKind as M,InputRole as I,StepKind as K,SequencingPlan,SourceItem,SourceClaim,SourceDiscrepancy,DepositedReadLayout,Disposition,Terminal
from adapter_ligation import reported_adapter_end
import illumina as il
import seqprimers as sp
TITLE="CAP-seq — native CXXC affinity purification"
NOTES="01_cap_seq.html"
SOURCE = (
    '<a href="https://doi.org/10.1371/journal.pgen.1001134">Illingworth et al. (2010)</a>, '
    'DNA chromatography and Solexa sequencing Methods. '
    '<a href="https://ars.els-cdn.com/content/image/1-s2.0-S1097276510001103-mmc1.pdf">'
    'Skene et al. (2010) Supplemental Experimental Procedures</a>, '
    'Methyl-Specific DNA Chromatography and Library Preparation and Illumina Solexa Sequencing. '
    '<a href="https://doczz.net/doc/7675532/preparing-samples-for-paired-end-sequencing">'
    'Illumina 1005063 Rev. A</a> and '
    '<a href="https://www.seqanswers.com/filedata/fetch?id=303239#page=2">'
    'December 2008 Illumina PE oligo circular</a> (period stock references).'
)
SUMMARY="Solexa adapters precede CXXC enrichment of native genomic DNA. Salt washes and elution enrich clustered unmethylated CpGs without converting DNA bases."
CAVEAT = (
    "Selected human 600 mM wash route. The defining Methods cites Skene 2010 for "
    "MAP-seq input and Solexa library preparation. The cited supplement supports "
    "end repair, 3′ dA tailing, paired-end adapter stock, and post-capture PCR and "
    "gel selection. The representative 3′ dA/dT ends follow the cited MAP preparation "
    "and the vendor’s corresponding legacy PE family. The 2009 Illumina product guide "
    "lists the PE adapter mix and two separate PCR primer stocks. This is a period reference "
    "for the cited Skene library preparation. "
    "The selected blood sample record gives an approximate library band. Exact adapter and primer strands "
    "remain unassigned."
)
CAP_HUMAN_WASH_MM=600
CAP_MOUSE_WASH_MM=560
SEQ_PRIMERS=()
FINAL_LIBRARY=Construct([role('native Solexa endA'),role('native CXXC-enriched genomicDNA; methylation unchanged'),role('native Solexa endB')],name='CAP native library componentreference')
FINAL_CAPTION="Native adapter roles; complete predecessor strand assembly unassigned."
DEPOSITED_RUNS = (
    ('SRR040502', 72),
    ('SRR040503', 36),
    ('SRR040504', 36),
    ('SRR040505', 37),
    ('SRR040506', 54),
)
SEQUENCING_ENDING = (
    'Human blood sample GSM535953 was deposited as five single-end Genome Analyzer runs. '
    'Published Table S1 groups the same sample code, h_Blood_CXXC_M, into three replicates '
    'sequenced across five lanes. The mapping of individual lanes to archived run accessions '
    'remains open. Each run has a fixed deposited read length. The loaded primer, '
    'instrument cycle mask and index acquisition remain open. A mapping score of at least '
    '30 is a computational filter. A screen of the first 10,000 spots in SRR040502 and '
    'SRR040506 found '
    'an exact match to the legacy PE donor body preceded by A in 1,277 reads of SRR040506. '
    'The same screen found no match in SRR040502. This identifies a sequenced interval '
    'in the 54-base run. Native adapter stock and occupied primer sites remain open.'
)

PE_DONOR = "GATCGGAAGAGCGGTTCAGCAGGAATGCCGAG"


def pe_end_reference(*, sealed=False):
    """One legacy PE adapter end before ligation or after local sealing."""
    donor_core = Segment("PE donor paired core", PE_DONOR[:len(il.STEM)], inferred=True)
    donor_arm = Segment("PE donor divergent arm", PE_DONOR[len(il.STEM):], inferred=True)
    partner_core = Segment("PE partner paired core", revcomp(donor_core.top), inferred=True)
    partner_arm = Segment("PE partner divergent arm", il.TRUSEQ_READ1[:-(len(il.STEM) + 1)],
                          inferred=True)
    dt = Segment("Adapter-derived dT", il.TRUSEQ_READ1[-1], inferred=True)
    da = Segment("Insert-derived dA", "A", inferred=True)
    if not sealed:
        scene = Scene()
        scene.strand("PE donor", (donor_core, donor_arm), mod5="P",
                     label="INFERRED — legacy PE DNA adapter")
        scene.anneal("PE partner", (partner_arm, partner_core, dt), to="PE donor",
                     pair=(partner_core.name, donor_core.name),
                     unpaired=(partner_arm.name,))
        scene.overhang("PE partner", dt.name, polarity="3-prime", owner="adapter",
                       text="Legacy adapter 3′ dT")
        return scene

    body = Segment("Genomic insert", "X" * 24, placeholder=True)
    opposite = Segment("Opposite genomic insert", "x" * 24, placeholder=True)
    scene = Scene()
    scene.strand("Selected donor strand", (body, da, donor_core, donor_arm))
    scene.anneal("Selected opposite strand", (partner_arm, partner_core, dt, opposite),
                 to="Selected donor strand", pair=(partner_core.name, donor_core.name),
                 unpaired=(donor_arm.name, partner_arm.name))
    scene.junction("Selected donor strand", da.name, donor_core.name)
    scene.junction("Selected opposite strand", dt.name, opposite.name)
    return scene


def legacy_pe_reference_copies(selected_insert):
    """Compute two reference copies assuming two vendor-reference adapter ends."""
    template = Construct([
        Segment("Legacy PE adapter arm", il.TRUSEQ_READ1, inferred=True),
        selected_insert,
        Segment("Ligation-side dA", "A", inferred=True),
        Segment("Opposite legacy PE adapter arm", PE_DONOR, inferred=True),
    ])
    reverse = Construct([Segment("PE PCR Primer 2.0", il.PE_PCR_PRIMER_2, inferred=True)])
    first = PrimerExtension(template, reverse, 1 + len(PE_DONOR),
                            "Reference first copy from the legacy adapter and junction dA.")
    forward = Construct([Segment("PE PCR Primer 1.0", il.TRUSEQ_P5_FULL, inferred=True)])
    second = PrimerExtension(first.product(), forward, len(il.TRUSEQ_READ1),
                             "Reference second copy through the copied opposite arm.")
    return first, second


def dna_state(genomic=None, *, adapted=False):
    sc = Scene()
    if genomic is None:
        genomic = Segment('Paired genomic interval; CpG methylation retained', 'N' * 24,
                          placeholder=True, inferred=True, note='Schematic span.')
    opposite, = complement_segments((genomic,))
    left = role('Native Solexa adapter A; exact junction unassigned')
    right = role('Native Solexa adapter B; exact junction unassigned')
    top = (left, genomic, right) if adapted else (genomic,)
    opposite_ends = (role('Opposite end B; continuity open'), role('Opposite end A; continuity open'))
    bottom = (opposite_ends[0], opposite, opposite_ends[1]) if adapted else (opposite,)
    sc.strand('DNA', top, label='Selected native DNA class')
    sc.anneal('opposite', bottom, to='DNA', pair=(opposite.name, genomic.name),
              unpaired=tuple(part.name for part in opposite_ends) if adapted else ())
    sc.strand('residuals', [role('Possible co-carried input polymers and off-affinity DNA')])
    return sc

def protocol_graph():
 source = ('https://doi.org/10.1371/journal.pgen.1001134, Methods 218/226; '
           'Skene 2010 Supplemental Experimental Procedures, lines 149–174')
 g=ProtocolGraph(TITLE,authority=source,representation="published_instance")
 raw=g.input('genomic_dna','original genomicDNA sample',M.BIOLOGICAL,state=dna_state(),primary=True)
 sonication = g.input("sonication", "Sonication as in the cited MAP preparation", M.CONDITION)
 fragments = g.product("fragments", "Sonicated CAP input DNA", M.MOLECULAR, state=dna_state())
 g.react("fragment", "Sonicate the input genomic DNA", K.FRAGMENTATION,
         ((raw, I.TEMPLATE), (sonication, I.CONDITION)), (fragments,))
 insert = Construct(fragments.state.strands["DNA"].segs)
 repair = g.input("repair", "Cited MAP polynucleotide kinase and end-repair polymerases", M.CATALYST)
 blunt = g.product("blunt", "Blunt phosphorylated duplex after end repair", M.MOLECULAR,
                   state=Scene.duplex(list(insert), label="Blunt phosphorylated duplex", mod5="p"))
 g.react("repair_ends", "Phosphorylate and repair fragment ends", K.END_REPAIR,
         ((fragments, I.TEMPLATE), (repair, I.CATALYST)), (blunt,))
 stop_source = 'Cited Skene et al. 2010 Supplementary Methods, Methyl-Specific DNA Chromatography'
 heat = g.input("end_prep_heat", "Reference 75 °C for 20 min", M.CONDITION,
                inferred=True, source=stop_source)
 stopped_repair = g.product("stopped_repair", "Blunt DNA in the heat-inactivated repair mixture",
                            M.MOLECULAR, state=blunt.state)
 g.react("stop_repair", "INFERRED — heat-inactivate repair enzymes before precipitation",
         K.THERMAL_TREATMENT, ((blunt, I.TEMPLATE), (heat, I.CONDITION)), (stopped_repair,),
         changes_molecule=False, source=stop_source)
 repair_workup = g.input("repair_workup", "Cited MAP ethanol precipitation", M.CONDITION)
 recovered_blunt = g.product("recovered_blunt", "End-repaired duplex recovered by ethanol precipitation",
                              M.MOLECULAR, state=stopped_repair.state)
 repair_waste = g.product("repair_waste", "Removed end-repair workup fraction", M.WASTE)
 g.react("recover_blunt", "Recover the heat-treated DNA by ethanol precipitation", K.CLEANUP,
         ((stopped_repair, I.TEMPLATE), (repair_workup, I.CONDITION)),
         (recovered_blunt, repair_waste), source=source)
 g.discard(repair_waste, "Separated during the cited MAP precipitation.")
 klenow = g.input("klenow", "Klenow fragment (3′–5′ exo−)", M.CATALYST)
 datp = g.input("tail_datp", "dATP supplied in the cited MAP tailing reaction", M.MOLECULAR)
 tail_buffer = g.input("tail_buffer", "NEB Buffer 2 for the cited MAP tailing reaction", M.CONDITION)
 duplex = EndPreparedDuplex(Construct(recovered_blunt.state.strands["top"].segs),
                            overhang_inferred=True)
 tailed = g.product("tailed", "Duplex with opposed 3′ dA overhangs", M.MOLECULAR,
                    state=dA_tailed_scene(duplex), chemical_state=duplex)
 g.react("a_tail", "INFERRED — representative 3′ dA-tailed duplex before ligation", K.TAILING,
         ((recovered_blunt, I.TEMPLATE), (klenow, I.CATALYST), (datp, I.STRUCTURAL),
          (tail_buffer, I.CONDITION)), (tailed,))
 stopped_tail = g.product("stopped_tail", "A-tailed DNA in heat-inactivated Klenow mixture",
                          M.MOLECULAR, state=tailed.state, chemical_state=duplex)
 g.react("stop_tail", "INFERRED — heat-inactivate Klenow before precipitation",
         K.THERMAL_TREATMENT, ((tailed, I.TEMPLATE), (heat, I.CONDITION)), (stopped_tail,),
         changes_molecule=False, source=stop_source)
 g.declare_reviewed_scope((heat.id, "stop_repair", "stop_tail"), stop_source)
 tail_workup = g.input("tail_workup", "Ethanol precipitation from the cited MAP method",
                       M.CONDITION)
 clean_tail = g.product("clean_tail", "Recovered dA-tailed duplex", M.MOLECULAR,
                        state=tailed.state, chemical_state=duplex)
 removed_tail = g.product("tail_waste", "Removed dA-tailing workup fraction", M.WASTE)
 g.react("recover_tailed", "Recover the heat-treated A-tailed DNA",
         K.CLEANUP, ((stopped_tail, I.TEMPLATE), (tail_workup, I.CONDITION)),
         (clean_tail, removed_tail), source=source)
 g.discard(removed_tail, "Physically separated by the MAP preparation’s precipitation.")
 end_geometry = reported_adapter_end(
     "Legacy Illumina paired-end adapter", kind="cohesive", polarity="3-prime",
     terminal_sequence=il.TRUSEQ_READ1[-1], inferred=True,
     substrate_scenes=(clean_tail.state,),
     statement="The cited MAP method names annealed Illumina PE adapters for its dA-tailed DNA. "
               "The manufacturer's legacy PE orders support this 3′ dT. Complete CAP adapter "
               "stock and occupied junctions remain open.",
 )
 adapters = g.input("adapters", "Illumina paired-end adapter family named in the cited MAP preparation",
                    M.ADAPTER, state=end_geometry.scenes[0], inferred=True)
 ligase = g.input("ligase", "T4 DNA ligase named in the cited MAP preparation", M.CATALYST)
 ligation_buffer = g.input("map_ligation_buffer", "Cited MAP ligation buffer with PEG-6000",
                           M.CONDITION, source=stop_source)
 genomic, _ = clean_tail.state.strands["top"].segs
 adapted = g.product("adapted", "Adapter-ligated genomic DNA before CAP", M.MOLECULAR,
                     state=dna_state(genomic, adapted=True))
 g.react("ligate", "INFERRED — representative 3′ dA/dT ends at adapter ligation", K.LIGATION,
         ((clean_tail, I.TEMPLATE), (adapters, I.STRUCTURAL), (ligase, I.CATALYST),
          (ligation_buffer, I.CONDITION)), (adapted,),
         geometry=end_geometry)
 g.annotate(DetailView(
     "ligate", "INFERRED — ligating end of the legacy PE DNA adapter reference",
     "The vendor orders form a fork with a 5′-phosphorylated donor opposite a "
     "single 3′ dT. The dT is complementary to the representative insert 3′ dA.",
     pe_end_reference(),
 ))
 g.annotate(DetailView(
     "ligate", "INFERRED — one sealed end using a legacy PE DNA adapter reference",
     "The cited MAP procedure uses adenylated DNA and annealed Illumina PE adapters. "
     "The vendor's obsolete PE DNA orders support this selected local junction. "
     "The exact CAP stock and its native junctions remain open.",
     pe_end_reference(sealed=True),
 ))
 protein_state=Scene();protein_state.strand('protein',[role('purified recombinantCXXC protein')]);protein_state.strand('bacterialDNA',[role('possible contaminatingbacterialDNA targetedbyDNaseI')])
 protein=g.input('cxxc_protein','CXXC reagentpreparation withpossiblebacterialDNA;100mg source amount',M.MOLECULAR,state=protein_state)
 dnase=g.input('dnase','DNaseI700U;roomtemperature90min; acts on CXXC preparation, not sampleDNA',M.CATALYST)
 treated_state=Scene();treated_state.strand('protein',[role('originalCXXC protein; not aDNaseIsubstrate')]);treated_state.strand('DNAproducts',[role('bacterialDNA/DNaseIdigestionproducts; hydrolysisnotphysicalremoval')])
 treated=g.product('dnase_treated_cxxc','CXXC preparation after bacterialDNA digestion',M.MOLECULAR,state=treated_state)
 g.react('clean_cxxc','Digest bacterialDNA in CXXC reagent preparation',K.DIGESTION,((protein,I.TEMPLATE),(dnase,I.CATALYST)),(treated,))
 ni=g.input('nickel','nickel-charged Sepharose;50mgCXXC/mlbeadvolume',M.SELECTION)
 immobilized=g.product('immobilized_cxxc','DNaseI-treated CXXC on nickelSepharose; reagentDNAfragmentretentionunassigned',M.SELECTION,state=treated_state)
 g.react('immobilize','Immobilize recombinantCXXC on nickelSepharose',K.BINDING,((treated,I.TEMPLATE),(ni,I.SELECTION)),(immobilized,))
 buffer=g.input('binding_buffer','columnbuffer0.1MNaCl',M.CONDITION)
 bound_state = deepcopy(adapted.state)
 bound_state.note('DNA', 'CXXC selection retains the original adapter-bearing DNA. The exact junctions remain open.')
 bound_state.strand('reagent residuals', [
     role('Possible CXXC preparation DNA fragments and other reagent remnants'),
 ])
 bound = g.product('bound', 'CXXC-bound adapter-bearing DNA population',
                   M.MOLECULAR, state=bound_state)
 flow = g.product('flowthrough', 'Physically unbound column fraction', M.WASTE)
 g.react('bind','Bind adapterDNA toCXXCmatrix in0.1MNaCl',K.AFFINITY_CAPTURE,((adapted,I.TEMPLATE),(immobilized,I.SELECTION),(buffer,I.CONDITION)),(bound,flow));g.discard(flow,'Columnflowthrough physically separated; no complete methylationclass specificity asserted.')
 wash=g.input('wash_buffer','selectedhuman600mMNaCl; mouse560mM is separate',M.CONDITION)
 washed=g.product('washed','salt-washed retainedDNA',M.MOLECULAR,state=bound.state);waste=g.product('wash_waste','physically removed washfractions',M.WASTE)
 g.react('wash','Wash CXXCcolumn with600mMNaCl',K.CLEANUP,((bound,I.TEMPLATE),(wash,I.CONDITION)),(washed,waste));g.discard(waste,'Actual columnwash fractions; no CpGbase is chemically changed.')
 salt=g.input('elution','1MNaCl elutionbuffer',M.CONDITION)
 fraction = g.product('cap_elution_fraction', 'Representative 1 M NaCl CAP eluate fraction',
                      M.MOLECULAR, state=washed.state)
 other_fractions = g.product('cap_other_fractions', 'Other eluate fractions from the same column',
                             M.MOLECULAR, state=washed.state)
 spent_matrix = g.product('spent_cxxc_matrix','Used CXXC matrix with possible retained DNA',
                          M.MOLECULAR)
 g.react('elute', 'Collect the CAP eluate fractions with 1 M NaCl',
         K.EXTRACTION, ((washed, I.TEMPLATE), (salt, I.CONDITION)),
         (fraction, other_fractions, spent_matrix))
 g.mark_terminal(Terminal(spent_matrix.id, Disposition.UNRESOLVED,
                          'The used matrix is outside the collected eluate. Remaining DNA is unassigned.'))
 eluate = g.product('eluate', 'Combined 1 M NaCl CAP eluate', M.MOLECULAR, state=fraction.state)
 g.react('pool_eluate', 'Pool the fractions from the same CAP column',
         K.POOL, ((fraction, I.TEMPLATE), (other_fractions, I.TEMPLATE)), (eluate,),
         changes_molecule=False)
 g.declare_reviewed_scope(('pool_eluate',), 'Published CAP Methods, PMC2944787 JATS 218')
 filter_stock = g.input('concentration_filter', 'Amicon Ultra 30 kDa centrifugal filter',
                        M.SELECTION, inferred=True, source=source)
 concentrated = g.product('concentrated_eluate', 'Retained concentrated column eluate',
                          M.MOLECULAR, state=eluate.state, inferred=True)
 filtrate = g.product('concentration_filtrate', 'Centrifugal filtrate', M.WASTE)
 g.react('concentrate', 'INFERRED — concentrate the pooled eluate on the cited MAP filter',
         K.CLEANUP, ((eluate, I.TEMPLATE), (filter_stock, I.SELECTION)),
         (concentrated, filtrate), source=source)
 g.discard(filtrate, 'Separated filtrate; exact composition remains open.')
 precip = g.input('concentration_precipitation', 'Ethanol precipitation as cited for MAP',
                  M.SELECTION, inferred=True, source=source)
 recovered = g.product('recovered', 'Recovered CAP DNA', M.MOLECULAR, state=concentrated.state)
 sup = g.product('precip_supernatant', 'Physically unretained precipitation fraction', M.WASTE)
 g.react('precipitate', 'Recover CAP DNA by ethanol precipitation', K.CLEANUP,
         ((concentrated, I.TEMPLATE), (precip, I.SELECTION)), (recovered, sup), source=source)
 g.discard(sup, 'Precipitation supernatant; class-specific purity and recovery unassigned.')
 sample_source = "GEO GSM535953, h_Blood_CXXC_M, Extracted molecule and extraction protocol"
 pre_pcr_column = g.input("blood_pre_pcr_column", "MiniElute cleanup named for blood CAP DNA",
                          M.SELECTION, source=sample_source)
 pcr_template = g.product("blood_pcr_template", "MiniElute-recovered adapter-bearing blood CAP DNA",
                          M.MOLECULAR, state=recovered.state, source=sample_source)
 column_exclusions = g.product("blood_pre_pcr_exclusions", "Excluded pre-PCR column fractions", M.WASTE)
 g.react("blood_pre_pcr_cleanup", "Recover the selected blood CAP DNA by pre-PCR MiniElute",
         K.CLEANUP, ((recovered, I.TEMPLATE), (pre_pcr_column, I.SELECTION)),
         (pcr_template, column_exclusions), changes_molecule=False, source=sample_source)
 g.discard(column_exclusions, "Physical MiniElute workup fractions; molecular recovery remains unassigned.")
 g.declare_reviewed_scope((pre_pcr_column.id, "blood_pre_pcr_cleanup"), sample_source)
 genomic_interval = pcr_template.state.strands["DNA"].segs[1]
 first_copy, second_copy = legacy_pe_reference_copies(genomic_interval)
 primer_reference = "Illumina paired-end DNA sample preparation oligo table, PCR primers 1.0 and 2.0"
 primer_a = g.input("primer_a", "Reference candidate for the native end-A PCR primer", M.OLIGO,
                    state=second_copy.primer, inferred=True, source=primer_reference)
 primer_b = g.input("primer_b", "Reference candidate for the native end-B PCR primer", M.OLIGO,
                    state=first_copy.primer, inferred=True, source=primer_reference)
 premix = g.input("pcr_premix", "One Phusion 2× premix from the cited Solexa preparation",
                  M.MOLECULAR)
 polymerase = g.product("polymerase", "Phusion polymerase in the premix", M.CATALYST)
 nucleotides = g.product("pcr_nucleotides", "Nucleotides in the premix", M.MOLECULAR)
 conditions = g.product("pcr_conditions", "Buffer in the premix", M.CONDITION)
 cycle_source = "Skene et al. (2010), Supplemental Experimental Procedures, Library Preparation and Illumina Solexa Sequencing"
 cycle_program = g.input("pcr_cycle_program", "Cited Skene reference: 10–12 cycles",
                         M.CONDITION, source=cycle_source, inferred=True)
 g.declare_reviewed_scope((cycle_program.id,), cycle_source)
 g.react("pcr_premix_components", "Identify components of the same PCR premix", K.GENERIC,
         ((premix, I.TEMPLATE),), (polymerase, nucleotides, conditions),
         changes_molecule=False, source=source)
 amplified_reference = second_copy.product("INFERRED — legacy PE reference amplicon")
 library_view = Scene.duplex(list(amplified_reference), label=amplified_reference.name)
 amplified_view = Scene.duplex(list(amplified_reference), label=amplified_reference.name)
 amplified_view.strand("reference founding copy", first_copy.product().segments,
                       label="INFERRED — first copy on the legacy PE reference")
 amplified_view.strand("original CAP template", pcr_template.state.strands["DNA"].segs,
                       label="Representative original adapter-bearing strand in the PCR mixture")
 amplified = g.product("amplified", "CAP PCR mixture with a conditional amplified strand pair",
                       M.MOLECULAR, state=amplified_view, chemical_state=amplified_reference, inferred=True)
 g.react("library_pcr", "INFERRED product view — amplify the recovered adapter-ligated DNA", K.PCR,
         ((pcr_template, I.TEMPLATE), (primer_a, I.STRUCTURAL), (primer_b, I.STRUCTURAL),
          (polymerase, I.CATALYST), (nucleotides, I.STRUCTURAL),
          (conditions, I.CONDITION), (cycle_program, I.CONDITION)), (amplified,),
         geometry=PCRGeometry.unavailable(pcr_template.state,
                                          reason="The recovered CAP adapter DNA is the PCR template. "
                                                 "The legacy PE Primer 2 contact requires the sealed dA-adapter junction. "
                                                 "Primer 1 is shown on a complementary daughter. "
                                                 "The study stocks and native occupancy remain open."),
         source=source)
 g.annotate(DetailView("library_pcr", "INFERRED — legacy PE PCR Primer 1.0 on the first copy",
             second_copy.statement, state=second_copy.rows()))
 g.annotate(DetailView("library_pcr", "INFERRED — legacy PE PCR Primer 2.0 at the adapter junction",
             first_copy.statement, state=first_copy.rows()))
 qiaquick = "QIAGEN QIAquick Spin Handbook, July 2002, PCR purification pp. 18–20"
 column = g.input("pcr_cleanup_column", "QIAquick PCR Purification column from the cited Solexa preparation",
                  M.SELECTION, source=qiaquick)
 binding = g.input("pcr_binding_buffer", "QIAquick Buffer PB", M.CONDITION,
                   inferred=True, source=qiaquick)
 bound = g.product("column_bound_pcr", "Amplified library retained on the column", M.MOLECULAR,
                   state=library_view, inferred=True)
 flowthrough = g.product("pcr_flowthrough", "Separated binding flow-through", M.WASTE)
 g.react("bind_pcr", "INFERRED kit reference — bind the amplified DNA to the QIAquick column",
         K.AFFINITY_CAPTURE, ((amplified, I.TEMPLATE), (column, I.SELECTION),
                              (binding, I.CONDITION)), (bound, flowthrough), source=qiaquick)
 g.discard(flowthrough, "Separated from column-retained DNA.")
 wash_buffer = g.input("pcr_wash_buffer", "QIAquick Buffer PE", M.CONDITION,
                       inferred=True, source=qiaquick)
 washed = g.product("washed_pcr", "Washed column-retained library", M.MOLECULAR,
                    state=bound.state, inferred=True)
 wash = g.product("pcr_wash", "Separated column wash", M.WASTE)
 g.react("wash_pcr", "INFERRED kit reference — wash column-retained material", K.CLEANUP,
         ((bound, I.TEMPLATE), (wash_buffer, I.CONDITION)), (washed, wash), source=qiaquick)
 g.discard(wash, "Separated from the retained DNA before elution.")
 elution_buffer = g.input("pcr_elution_buffer", "QIAquick elution buffer or water",
                          M.CONDITION, inferred=True, source=qiaquick)
 purified = g.product("purified_pcr", "Eluted amplified library", M.MOLECULAR,
                      state=washed.state, inferred=True)
 used = g.product("spent_pcr_column", "Used column outside the gel input", M.WASTE)
 g.react("purify_pcr", "INFERRED kit reference — elute the amplified library before gel extraction",
         K.CLEANUP, ((washed, I.TEMPLATE), (elution_buffer, I.CONDITION)),
         (purified, used), source=qiaquick)
 g.discard(used, "Only the eluate is carried into gel extraction.")
 g.declare_reviewed_scope(("pcr_cleanup_column", "pcr_binding_buffer", "bind_pcr",
                           "pcr_wash_buffer", "wash_pcr", "pcr_elution_buffer", "purify_pcr"),
                          qiaquick)
 gel_source = sample_source
 gel = g.input("gel", "Gel selection of approximately 250 bp including adapters and primer sequences",
               M.SELECTION, source=gel_source)
 selected = g.product("gel_slice",  "Excised gel containing the selected library fraction",
                      M.MOLECULAR, state=purified.state, source=gel_source, inferred=True)
 excluded = g.product("gel_excluded", "Gel outside the excised slice", M.WASTE,
                      source=gel_source)
 g.react("gel_select",  "Excise the approximately 250 bp band reported for the blood library", K.SELECTION,
         ((purified, I.TEMPLATE), (gel, I.SELECTION)), (selected, excluded),
         changes_molecule=False, source=gel_source)
 g.annotate(SourceDiscrepancy(
     "gel_select", "Published method and deposited blood sample give different cleanup descriptions",
     (SourceClaim("Skene et al. supplement, Library Preparation and Illumina Solexa Sequencing",
                  "QIAquick after PCR and gel selection above 200 bp"),
      SourceClaim("GEO GSM535953, blood sample extraction protocol",
                  "MiniElute before PCR and a gel band around 250 bp")),
     "The graph uses the sample's pre-PCR MiniElute and gel band. It labels the post-PCR QIAquick steps as a cited-method reference.",
     "The sample record is specific to the blood library. The defining article specifies adapter addition before CAP enrichment.",
     "The relationship between the sample's pre-PCR column and the cited post-PCR cleanup remains open."))
 g.discard(excluded, "Only the selected slice enters extraction.")
 extraction = g.input("gel_extraction", "Gel extraction conditions from the cited workflow",
                      M.CONDITION, source=gel_source)
 lib = g.product("library", "Size-selected CAP Solexa library", M.LIBRARY,
                 state=selected.state, source=gel_source)
 spent = g.product("spent_library_gel", "Gel matrix and nonrecovered material", M.WASTE)
 g.react("recover_library", "Recover library DNA from the selected slice", K.CLEANUP,
         ((selected, I.TEMPLATE), (extraction, I.CONDITION)), (lib,spent),
         changes_molecule=False, source=gel_source)
 g.discard(spent, "Material outside the recovered gel eluate; exact residual DNA is open.")
 g.declare_reviewed_scope(("gel_extraction", "recover_library"), gel_source)
 cluster_loading = g.input("solexa_flowcell", "Illumina flow cell for the cited Solexa preparation",
                           M.SELECTION, source=gel_source)
 captured = g.product("flowcell_library", "CAP library transferred to the flow cell for cluster generation",
                      M.LIBRARY, state=lib.state)
 g.react("transfer_for_cluster_generation", "Capture the recovered library on the Solexa flow cell",
         K.BINDING, ((lib, I.TEMPLATE), (cluster_loading, I.SELECTION)), (captured,),
         changes_molecule=False, source=gel_source)
 g.declare_reviewed_scope(("solexa_flowcell", "transfer_for_cluster_generation", captured.id), gel_source)
 run_source = "Illingworth et al. Methods, PMC2944787 line 226, and human blood run SRX019589"
 analyzer = g.input("genome_analyzer", "Illumina Genome Analyzer for the deposited blood library",
                    M.CONDITION, source=run_source)
 submitted = g.product("acquired_library", "CAP library entering single-end acquisition",
                       M.LIBRARY, state=captured.state)
 g.react("start_genome_analyzer", "Carry the flow-cell preparation into the deposited single-end run",
         K.GENERIC, ((captured, I.TEMPLATE), (analyzer, I.CONDITION)), (submitted,),
         changes_molecule=False, source=run_source)
 g.declare_reviewed_scope((analyzer.id, "start_genome_analyzer", submitted.id), run_source)
 g.annotate(SourceDiscrepancy(
     "start_genome_analyzer", "Reference genome for the human blood deposit",
     (SourceClaim("Illingworth et al. Methods, PMC2944787 line 226",
                  "Human reads mapped to hg18 (NCBI36); mouse reads to mm9 (NCBIm37)."),
      SourceClaim("GEO GSM535953 Organism and Data processing",
                  "Homo sapiens blood; the alignment field names mouse NCBIm37.")),
     "The selected library follows the human identity of GSM535953. Its readout records "
     "the MAQ score filter without assigning an assembly to the deposited records.",
     "The sample organism is listed independently of the alignment text.",
     "The assembly actually used for the GEO processing record remains open."))
 observed_read_interval = Scene()
 observed_read_interval.strand('observed read', (
     Segment('A plus legacy PE donor motif observed in SRR040506', 'AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAG'),
     Segment('Recurrent downstream read bases with unassigned origin', 'AC'),
 ), label='Bounded archive observation, SRR040506')
 g.annotate(DetailView(
     'start_genome_analyzer', 'Sequenced interval observed in the 54-base blood run',
     'In the bounded SRR040506 sample, 1,145 of the 1,254 exact motif matches with '
     'two or more downstream bases continue with AC. The leading A and downstream AC '
     'have unassigned origins. The native ordered adapter, '
     'physical ligation junction and occupied sequencing primer remain open.',
     state=observed_read_interval,
 ))
 g.sequence(submitted, SequencingPlan(
     acquired_roles=("Read 1",),
     deposited_reads=tuple(
         DepositedReadLayout(run, (("Read 1", length),), f"https://www.ncbi.nlm.nih.gov/sra/{run}")
         for run, length in DEPOSITED_RUNS
     ),
     read_uses={"Read 1": 'The paper describes human alignment to hg18 with MAQ and a minimum '
                             'mapping score of 30. The human blood GEO record names the mouse '
                             'assembly in its processing field, so the assembly actually used '
                             'for this deposit remains unresolved.'},
     limitation=SEQUENCING_ENDING + " The cited Skene procedure reports 37-base reads for "
                "its own reference preparation. The CAP run and read-filter evidence are "
                "kept separately from those predecessor settings."))
 g.declare_reviewed_scope((
     "genomic_dna", "sonication", "fragment", "repair", "repair_ends", "repair_workup", "recover_blunt", "klenow",
     "tail_datp", "tail_buffer", "a_tail", "tail_workup", "recover_tailed",
     "adapters", "ligase", "map_ligation_buffer", "ligate", "cxxc_protein", "dnase", "clean_cxxc", "nickel",
     "immobilize", "binding_buffer", "bind", "wash_buffer", "wash", "elution", "elute",
     "concentration_filter", "concentrate", "concentration_precipitation", "precipitate", "primer_a", "primer_b", "pcr_premix", "pcr_premix_components",
     "polymerase", "pcr_nucleotides", "pcr_conditions",
     "library_pcr", "gel", "gel_select", "library"), source)
 g.add_source_item(SourceItem(
     "native_library_geometry", "Study-specific CAP library geometry and run configuration",
     "The cited Skene procedure and vendor oligo table support a conditional product. "
      "The selected blood sample describes an approximate gel band. Exact adapter stock, "
      "occupied PCR sites and physical run settings remain unverified."))
 return g
