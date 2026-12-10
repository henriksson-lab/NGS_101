"""Protocol-owned source-qualified partial population graph, no finished marker."""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow,
                      workflow_from_protocol_graph, workflow_panel)
from adapter_ligation import reported_adapter_end
from endprep import EndPreparedDuplex, dA_tailed_scene, ligation_product_scene
from protocol_graph import (DepositedReadLayout, Disposition, InputRole as R, MaterialKind as K,
                            ProtocolGraph, SequencingPlan, SourceItem, StepKind as S, Terminal)
from protocol_views import deposited_read_layouts, sequencing_limitation
from seqprimers import read_spec, read_spec_table

PAGE_FILE = 'halo-seq.html'
TITLE = 'Halo-seq — input and pulldown libraries'

def clean(g,key,x,procedure,retained='source-recovered preparation; exact molecular partition/carryover unquantified',*,molecular_reagent=False):
    condition=g.input(key+'_condition',procedure,K.MOLECULAR if molecular_reagent else K.CONDITION)
    out=g.product(key+'_kept',retained,K.MOLECULAR)
    waste=g.product(key+'_separated','Source physically separated fractions; no perfect molecular recovery/removal claimed',K.WASTE)
    g.react(key,procedure,S.CLEANUP,((x,R.TEMPLATE),(condition,R.STRUCTURAL if molecular_reagent else R.CONDITION)),(out,waste));g.discard(waste,'Actual source physical separation only.');return out

def op(g,key,x,label,kind,*,reagent=None,catalyst=False,product=None,reason='',changes_molecule=True,molecular_reagent=False,additional=()):
    inputs=[(x,R.TEMPLATE)]
    if reagent:
        stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else (K.MOLECULAR if molecular_reagent else K.CONDITION));inputs.append((stock,R.CATALYST if catalyst else (R.STRUCTURAL if molecular_reagent else R.CONDITION)))
    out=g.product(key+'_product',product or label+'; reaction products/remnants/carryover remain unassigned',K.MOLECULAR)
    g.react(key,label,kind,tuple(inputs)+tuple(additional),(out,),reason=reason,changes_molecule=changes_molecule);return out
from pcr import PCRGeometry
SOURCE='Engel et al.DOI10.1093/nar/gkab1185; published non-manuscript PMC8887463 Methods83–115,Results159–165; published SIlegends/figurelabels. Selected5minRNAseq photolabeling, not7mincomparison or later detailedprotocol.'
HYPERPREP_REFERENCE = ('Conditional common workflow from the KAPA RNA HyperPrep KK8541 and '
                       'HyperPrep with RiboErase KR1351 data sheets, p. 2; study edition unassigned')
@dataclass(frozen=True)
class SelectedRNA:
    sequence:str
    marks:tuple[str,...]=()
    def __post_init__(self):
        if not self.marks:object.__setattr__(self,'marks',('native',)*len(self.sequence))
        if not self.sequence or set(self.sequence)-set('ACGU') or len(self.sequence)!=len(self.marks) or any(v not in {'native','alkynylated','clicked_biotin'} for v in self.marks):raise ValueError('explicit supported RNA sequence and retained per-residue chemical classes required')
    def alkynylate_selected(self,positions):
        selected=frozenset(positions)
        if any(type(i)is not int or not 0<=i<len(self.sequence) or self.marks[i]!='native' for i in selected):raise ValueError('selected supplied native residues only; this is not a prediction of photoactivity/site selectivity')
        return replace(self,marks=tuple('alkynylated' if i in selected else m for i,m in enumerate(self.marks)))
    def click_selected(self,positions):
        selected=frozenset(positions)
        if any(type(i)is not int or not 0<=i<len(self.sequence) or self.marks[i]!='alkynylated' for i in selected):raise ValueError('selected azide–alkyneclick requires actual current alkynylated sites')
        return replace(self,marks=tuple('clicked_biotin' if i in selected else m for i,m in enumerate(self.marks)))

def protocol_graph():
    g=ProtocolGraph('Halo-seq — published5minphotolabeling route',authority=SOURCE,representation='published_instance')
    current=g.input('cells','Source HeLa cells with appropriate HaloTagfusion; doxycycline1µg/ml48h expression, fusionlocalization not predicted',K.MOLECULAR,primary=True)
    dbf_environment=g.input('dbf_environment','Source1uM DBF-Halo ligand incubation15min37°C',K.CONDITION)
    current=op(g,'dbf',current,'DBFHaloligand1µM15min37°C',S.CHEMICAL_CONVERSION,reagent='Actual source DBF Halo ligand in HBSS',molecular_reagent=True,additional=((dbf_environment,R.CONDITION),),product='Selected covalent HaloTag–DBF proteinligand population plus unboundDBF/RNA/background; no RNA-biotin assigned')
    current=clean(g,'media_washes',current,'Source twicecomplete-mediawash10min37°C')
    current=op(g,'pa',current,'Propargylamine1mM5min37°C',S.GENERIC,reagent='Actual source1mM propargylamine/HBSS molecular contribution',molecular_reagent=True,changes_molecule=False,product='Cells incubated with propargylamine before illumination; intracellular distribution unassigned')
    current=op(g,'photolabel',current,'Source greenlight5min with HaloDBF/propargylamine',S.CHEMICAL_CONVERSION,reagent='Source green-light exposure5min; DBF and PA already supplied upstream, no fresh addition',product='Selected oxidized/PA-alkynylatedRNA classes plus unlabeled/background molecules and photochemistry products; adductstructure/site selectivity unassembled')
    current=clean(g,'trizol1',current,'SourceTrizolRNAextraction/20gaugeneedlehomogenization10passes',molecular_reagent=True)
    current=op(g,'dnase',current,'SourceDNaseI37°C30min',S.DIGESTION,reagent='source DNaseI',catalyst=True,product='RNA preparation plus DNAdigestionfragments, no physical discard at enzyme step')
    current=clean(g,'trizol2',current,'SourceTrizolrecovery afterDNase',molecular_reagent=True)
    supplies=g.input('click_supplies','Actual source CuAAC reagent inventory; packaging and number of stocks unassembled',K.MOLECULAR)
    biotin=g.product('click_biotin','Actual2mM biotin azide molecular contribution',K.MOLECULAR)
    ascorbate=g.product('click_ascorbate','Actual10mM freshly prepared sodium ascorbate contribution',K.MOLECULAR)
    thpta=g.product('click_thpta','Actual2mM THPTA ligand contribution',K.MOLECULAR)
    copper=g.product('click_copper','Actual100uM copper sulfate catalyst supply; active oxidation-state/speciation unassembled',K.CATALYST)
    tris=g.product('click_tris','Actual10mM Tris pH7.5 reaction-buffer component',K.CONDITION)
    g.react('click_components','Expose actual reaction-supply classes; inventory grouping, not a documented premix',S.GENERIC,((supplies,R.STRUCTURAL),),(biotin,ascorbate,thpta,copper,tris),changes_molecule=False)
    reacted=g.product('click_product','Selected clicked-biotinRNAadducts, residual alkynylated/unmodifiedRNA and freeclickreagent/products; no automatic physical cleanup or nucleotide deletion',K.MOLECULAR)
    environment=g.input('click_environment','Actual source30min dark25°C CuAAC environment',K.CONDITION)
    g.react('click','Actual source extracted-RNA CuAAC labeling',S.CHEMICAL_CONVERSION,((current,R.TEMPLATE),(biotin,R.STRUCTURAL),(ascorbate,R.STRUCTURAL),(thpta,R.STRUCTURAL),(copper,R.CATALYST),(tris,R.CONDITION),(environment,R.CONDITION)),(reacted,))
    current=reacted
    current=clean(g,'ethanol',current,'Source sodiumacetate/ethanolrecovery forlargescaleRNA; QuickRNAMinitestalternative notmerged',molecular_reagent=True)
    g.declare_reviewed_scope(
        ('cells', 'dbf_environment', 'dbf_stock', 'dbf', 'media_washes_condition',
         'media_washes', 'pa_stock', 'pa', 'photolabel_stock', 'photolabel',
         'trizol1_condition', 'trizol1', 'dnase_stock', 'dnase',
         'trizol2_condition', 'trizol2'),
        'Published PMC8887463 Methods lines 69–89, selected green-light library route',
    )
    g.declare_reviewed_scope(
        ('click_supplies', 'click_components', 'click_environment', 'click',
         'ethanol_condition', 'ethanol'),
        'Published PMC8887463 Methods lines 91–93, preparative extracted-RNA route',
    )
    current, before_blot = dot_blot_aliquot(g, "pre_capture", current)
    split_source = ('Published Results, Quantification of subcellular transcriptomes; '
                    'post-click split location inferred with Engel et al. 2022, '
                    'DOI10.1002/cpz1.424 Basic Protocol 4 step 8 and Basic Protocol 6 step 16')
    input_rna = g.product('input_rna', 'Pre-enrichment input RNA for its own library',
                          K.MOLECULAR, source=split_source, inferred=True)
    capture_rna = g.product('capture_rna', 'RNA aliquot for streptavidin selection',
                            K.MOLECULAR, source=split_source, inferred=True)
    g.react('input_split', 'INFERRED — allocate pre-enrichment input before streptavidin capture',
            S.SPLIT, ((current, R.TEMPLATE),), (input_rna, capture_rna),
            source=split_source, changes_molecule=False)
    g.declare_reviewed_scope(('input_split',), split_source)
    current = capture_rna
    beads = g.input('beads', 'Pierce streptavidin magnetic beads PI88816', K.MOLECULAR)
    prep_buffers = g.input('bead_prep_buffers', 'B&W buffer, solution A, solution B and NaCl', K.CONDITION)
    prepared_beads = g.product('prepared_beads', 'Washed beads resuspended for capture', K.SELECTION)
    bead_prep_waste = g.product('bead_prep_waste', 'Separated bead-preparation washes', K.WASTE)
    g.react('prepare_beads', 'Wash and resuspend magnetic beads before adding RNA', S.CLEANUP,
            ((beads, R.TEMPLATE), (prep_buffers, R.CONDITION)), (prepared_beads, bead_prep_waste))
    g.discard(bead_prep_waste, 'The bead stock is recovered separately from preparation washes.')
    bound = g.product('bound', 'RNA-associated beads before the post-capture washes', K.MOLECULAR)
    flowthrough = g.product('capture_waste', 'Separated capture supernatant', K.WASTE)
    g.react('capture', 'Capture biotin-labeled RNA on streptavidin beads', S.AFFINITY_CAPTURE,
            ((current, R.TEMPLATE), (prepared_beads, R.SELECTION)), (bound, flowthrough))
    g.discard(flowthrough, 'The bead fraction continues to the washes.')
    wash_buffer = g.input('capture_wash_buffer', 'B&W buffer for three post-capture washes', K.CONDITION)
    washed_bound = g.product('washed_bound', 'Washed RNA-associated beads for release', K.MOLECULAR)
    wash_waste = g.product('capture_wash_waste', 'Separated post-capture wash fractions', K.WASTE)
    g.react('capture_wash', 'Wash the RNA-associated beads', S.CLEANUP,
            ((bound, R.TEMPLATE), (wash_buffer, R.CONDITION)), (washed_bound, wash_waste))
    g.discard(wash_waste, 'The washed bead fraction continues to the release.')
    release_buffer = g.input('release_stock', 'Source PBS and TRIzol mixture', K.CONDITION)
    released = g.product('bead_separation_kept', 'Eluted RNA fraction collected without beads', K.MOLECULAR)
    bead_fraction = g.product('bead_separation_separated', 'Separated magnetic bead fraction', K.WASTE)
    g.react('release', 'Recover RNA from the streptavidin beads with PBS and TRIzol',
            S.EXTRACTION, ((washed_bound, R.TEMPLATE), (release_buffer, R.CONDITION)),
            (released, bead_fraction))
    g.discard(bead_fraction, 'Physical bead fraction excluded from the eluate.')
    g.declare_reviewed_scope(
        ('beads', 'bead_prep_buffers', 'prepare_beads', 'capture', 'capture_wash_buffer',
         'capture_wash', 'release_stock', 'release'),
        'Published Methods, Streptavidin purification of biotinylated RNA, PDF p. 3')
    cleanup_reference = ('Zymo Direct-zol RNA MiniPrep v1.1.0, RNA Purification p. 5 and '
                         'Appendix A p. 6; conditional kit-family reference')
    ethanol = g.input('directzol_ethanol', 'Ethanol for column loading', K.CONDITION)
    loading = g.product('directzol_loading', 'RNA preparation in column-loading conditions',
                        K.MOLECULAR, inferred=True)
    g.react('directzol_mix', 'INFERRED — mix the RNA preparation with ethanol',
            S.GENERIC, ((released, R.TEMPLATE), (ethanol, R.CONDITION)), (loading,),
            changes_molecule=False)
    current = clean(g, 'directzol_bind', loading, 'INFERRED — load the Direct-zol column',
                    retained='Column-associated RNA; optional on-column DNase use unassigned')
    for key, label in (
        ('directzol_prewash_first', 'INFERRED — first Direct-zol prewash'),
        ('directzol_prewash_second', 'INFERRED — second Direct-zol prewash'),
        ('directzol_wash', 'INFERRED — wash the column and remove residual buffer'),
    ):
        current = clean(g, key, current, label, retained='RNA retained on the column')
    current = clean(g, 'directzol', current, 'Recover the reported 10 µL water eluate',
                    retained='Pulldown RNA eluate for library preparation')
    g.declare_reviewed_scope((
        'directzol_ethanol', 'directzol_mix', 'directzol_bind', 'directzol_bind_condition',
        'directzol_prewash_first', 'directzol_prewash_first_condition', 'directzol_prewash_second',
        'directzol_prewash_second_condition', 'directzol_wash', 'directzol_wash_condition',
    ), cleanup_reference)
    g.declare_reviewed_scope(('directzol_condition', 'directzol'),
                             'Published PMC8887463 Methods lines 95–99, reported column recovery')
    current, after_blot = dot_blot_aliquot(g, "post_capture", current)
    blot_source = 'Published Methods, RNA dot blot, PMC8887463 PDF p. 3'
    blot_assay = g.input('rna_blot_assay', 'Hybond-N+ membrane wetted with SSC and source UV exposure',
                         K.CONDITION)
    membrane = g.product('immobilized_blot', 'Crosslinked RNA in separate before- and after-pulldown spots',
                         K.QC)
    g.react('immobilize_blot', 'Spot the two aliquots separately, dry and UV-crosslink to the membrane',
            S.CROSS_LINKING, ((before_blot, R.TEMPLATE), (after_blot, R.TEMPLATE),
                              (blot_assay, R.CONDITION)), (membrane,))
    detection = g.input('rna_blot_detection', 'Methylene blue stain, streptavidin–HRP and chemiluminescent detection',
                        K.CONDITION)
    blot = g.product('rna_blot', 'Total RNA and biotin detection on the analytical blot', K.QC)
    final_membrane = g.product('detected_membrane', 'Assayed analytical membrane',
                               K.QC, state=membrane.state)
    g.react('compare_rna_biotinylation', 'Detect total RNA and biotin in the immobilized spots',
            S.GENERIC, ((membrane, R.TEMPLATE), (detection, R.CONDITION)),
            (blot, final_membrane), changes_molecule=False)
    g.mark_terminal(Terminal(blot.id, Disposition.QC, 'Readout of the analytical aliquots.'))
    g.mark_terminal(Terminal(final_membrane.id, Disposition.QC, 'Immobilized analytical material.'))
    g.declare_reviewed_scope(('pre_capture_blot_allocation', 'post_capture_blot_allocation',
                              'rna_blot_assay', 'immobilize_blot', 'rna_blot_detection',
                              'compare_rna_biotinylation'), blot_source)
    add_library(g, current, prefix='', stock_description='from the 10 µL pulldown eluate')
    add_library(g, input_rna, prefix='input_', stock_description='from the pre-enrichment RNA stock')
    g.add_source_item(SourceItem('pending_originals', 'Named photochemistry predecessors and study-era vendor originals',
                                 'The original RNA-seq Methods name KAPA RNA HyperPrep and '
                                 'report 14 PCR cycles. The separate Current Protocols article '
                                 'lists KK8541 as an example. Study-specific kit and index stock, '
                                 'Direct-zol revision, DNase use and adduct geometry remain open.'))
    return g


def dot_blot_aliquot(graph, prefix, source_rna):
    stock = graph.product(prefix + '_rna_stock', 'RNA stock continuing toward library preparation',
                          K.MOLECULAR, state=source_rna.state)
    assay = graph.product(prefix + '_blot_rna', 'RNA aliquot for the biotinylation dot blot',
                          K.MOLECULAR, state=source_rna.state)
    graph.react(prefix + '_blot_allocation', 'Separate the analytical RNA from the production stock',
                S.SPLIT, ((source_rna, R.TEMPLATE),), (stock, assay))
    return stock, assay


def add_library(g, current, *, prefix, stock_description):
    library_input=g.product(prefix + 'rna_100ng', f'100 ng RNA for library preparation {stock_description}', K.MOLECULAR, state=current.state)
    untransferred=g.product(prefix + 'rna_untransferred', f'Untransferred RNA {stock_description}', K.MOLECULAR, state=current.state)
    g.react(prefix + 'library_input_allocation','Actual100ng RNA library-input allocation',S.SPLIT,((current,R.TEMPLATE),),(library_input,untransferred))
    g.declare_reviewed_scope((prefix + 'library_input_allocation',),
                             'Published PMC8887463 Methods lines 107–109, RNAseq library input.')
    g.mark_terminal(Terminal(untransferred.id,Disposition.UNRESOLVED,'No total eluate RNA mass, volume allocation or subsequent stock fate inferred.'))
    depletion_source = ('Published PMC8887463 Methods lines 107–109 report rRNA depletion. KR1351 is '
                        'a comparison for possible placement before fragmentation.')
    depletion = g.input(prefix + 'rrna_depletion', 'Study rRNA depletion contribution; chemistry unassigned',
                        K.CONDITION, source=depletion_source)
    depleted = g.product(prefix + 'depleted_rna', 'rRNA-depleted RNA for the finishing reference',
                         K.MOLECULAR, inferred=True)
    residue = g.product(prefix + 'rrna_excluded', 'Material outside the retained RNA preparation',
                        K.WASTE, inferred=True)
    g.react(prefix + 'deplete_rrna', 'INFERRED — place depletion before fragmentation in the reference',
            S.CLEANUP, ((library_input, R.TEMPLATE), (depletion, R.CONDITION)),
            (depleted, residue), source=depletion_source)
    g.declare_reviewed_scope((depletion.id, prefix + 'deplete_rrna'), depletion_source)
    g.discard(residue, 'The chemical form and yield of excluded material are unassigned.')
    current = depleted
    fragmentation = g.input(prefix + 'kapa_fragmentation',
                            'KAPA fragmentation; later author protocol reports 3 minutes, '
                            'original study fragmentation setting unassigned',
                            K.CONDITION, inferred=True, source=HYPERPREP_REFERENCE)
    insert = Construct([Segment('RNA-derived paired cDNA; sequence unassigned', 'XXXX',
                                placeholder=True, inferred=True)])
    rna_region = Segment('Selected fragmented RNA', 'X' * len(insert), placeholder=True, inferred=True)
    fragmented_state = Scene()
    fragmented_state.strand('RNA template', (rna_region,))
    fragmented = g.product(prefix + 'fragmented_rna', 'RNA fragments in the kit reference route',
                           K.MOLECULAR, inferred=True, state=fragmented_state)
    g.react(prefix + 'kit_handoff', 'INFERRED — fragment RNA in the named kit family',
            S.FRAGMENTATION, ((current, R.TEMPLATE), (fragmentation, R.CONDITION)),
            (fragmented,), source=HYPERPREP_REFERENCE)
    primer = g.input(prefix + 'random_rt_primer', 'KAPA random priming contribution',
                     K.OLIGO, inferred=True, source=HYPERPREP_REFERENCE)
    rt = g.input(prefix + 'kapa_rt', 'KAPA reverse transcriptase role',
                 K.CATALYST, inferred=True, source=HYPERPREP_REFERENCE)
    first_strand = Scene()
    first_strand.strand('RNA template', (rna_region,))
    first_strand.anneal('First-strand cDNA', insert.segments, to='RNA template',
                        pair=(insert.segments[0].name, rna_region.name),
                        label='INFERRED — RNA–cDNA hybrid')
    first_strand.note('First-strand cDNA', 'The selected interval has unspecified width and sequence.')
    copied = g.product(prefix + 'first_cdna', 'RNA–first-strand cDNA hybrids and reaction companions',
                       K.MOLECULAR, inferred=True, state=first_strand)
    g.react(prefix + 'first_strand', 'INFERRED — synthesize first-strand cDNA by random priming',
            S.REVERSE_TRANSCRIPTION, ((fragmented, R.TEMPLATE), (primer, R.STRUCTURAL),
                                      (rt, R.CATALYST)), (copied,), source=HYPERPREP_REFERENCE)
    rt_stop_source = HYPERPREP_REFERENCE + ' KR1350 v1.16, First Strand Synthesis steps 3.3–3.4'
    heat = g.input(prefix + 'first_strand_heat', 'Reference 70 °C for 15 minutes, then cool on ice',
                   K.CONDITION, inferred=True, source=rt_stop_source)
    stopped = g.product(prefix + 'first_strand_stopped', 'Reference heat-stopped first-strand preparation',
                        K.MOLECULAR, inferred=True, state=copied.state)
    g.react(prefix + 'first_strand_stop', 'INFERRED — heat-inactivate first-strand enzyme before second-strand synthesis',
            S.THERMAL_TREATMENT, ((copied,R.TEMPLATE),(heat,R.CONDITION)), (stopped,),
            source=rt_stop_source)
    g.declare_reviewed_scope((heat.id,prefix + 'first_strand_stop'),rt_stop_source)
    end_prep = EndPreparedDuplex(insert, five_prime_phosphate=False, overhang_inferred=True)
    tailed = dA_tailed_scene(end_prep, 'INFERRED — conditional RNA-derived cDNA duplex')
    tailed.note('bottom', 'In both kit guides, this second strand contains dU at variable positions.')
    prepared = g.product(prefix + 'tailed_cdna', 'Representative dA-tailed cDNA',
                         K.MOLECULAR, state=tailed, inferred=True, source=HYPERPREP_REFERENCE)
    enzyme_mix = g.input(prefix + 'second_strand_tail_mix',
                         'Kit-family second-strand synthesis and A-tailing enzyme mix',
                         K.CATALYST, inferred=True, source=HYPERPREP_REFERENCE)
    marking = g.input(prefix + 'strand_marking_buffer', 'Second Strand Marking Buffer',
                      K.MOLECULAR, inferred=True, source=HYPERPREP_REFERENCE)
    g.react(prefix + 'second_strand_tail', 'INFERRED — synthesize the dU-marked strand and add dA ends',
            S.EXTENSION, ((stopped, R.TEMPLATE), (enzyme_mix, R.CATALYST), (marking, R.STRUCTURAL)),
            (prepared,), source=HYPERPREP_REFERENCE)
    geometry = reported_adapter_end(
        'Conditional DNA adapter', kind='cohesive', polarity='3-prime', terminal_sequence='T',
        substrate_scenes=(tailed,), inferred=True,
        statement='Both HyperPrep guides describe ligation of a separately supplied DNA adapter '
                  'with a 3′ dT end to this class of dA-tailed duplex. The study stock and '
                  'whole adapter sequence remain unresolved.')
    adapter = g.input(prefix + 'adapter', 'Separately supplied adapter in the vendor reference route',
                      K.ADAPTER, inferred=True, source=HYPERPREP_REFERENCE)
    ligase = g.input(prefix + 'ligase', 'DNA ligase role in the vendor reference route',
                     K.CATALYST, inferred=True, source=HYPERPREP_REFERENCE)
    left_adapter = Segment('Left adapter duplex window', 'X' * 8, placeholder=True,
                           inferred=True)
    right_adapter = Segment('Right adapter duplex window', 'X' * 8, placeholder=True,
                            inferred=True)
    adapter_dt = Segment('Adapter-derived dT', 'T', inferred=True)
    insert_da = Segment('Insert-derived dA', 'A', inferred=True)
    linked = Construct((left_adapter, adapter_dt, *insert, insert_da, right_adapter))
    precursor = ligation_product_scene(
        linked, insert.segments[0].name, insert_da.name,
        label='INFERRED — guide-compatible local dA/dT ligation junctions',
    )
    precursor.note('bottom', 'In the guide reference, the second strand contains dU at unassigned positions.')
    ligated = g.product(prefix + 'ligated_cdna', 'Representative adapter-ligated cDNA class',
                        K.MOLECULAR, state=precursor, inferred=True, source=HYPERPREP_REFERENCE)
    g.react(prefix + 'ligation', 'INFERRED — ligate compatible adapters to the prepared cDNA',
            S.LIGATION, ((prepared, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)),
            (ligated,), geometry=geometry)
    cleanup = g.input(prefix + 'ligation_cleanup', 'Post-ligation bead cleanup in both candidate guides',
                      K.SELECTION, inferred=True, source=HYPERPREP_REFERENCE)
    pre = g.product(prefix + 'pre_pcr', 'Recovered representative adapter-ligated cDNA class',
                    K.MOLECULAR, state=precursor, inferred=True, source=HYPERPREP_REFERENCE)
    rejected = g.product(prefix + 'ligation_cleanup_rejects', 'Separated cleanup fractions',
                         K.WASTE, inferred=True, source=HYPERPREP_REFERENCE)
    g.react(prefix + 'pre_pcr_cleanup', 'INFERRED — retain ligated cDNA after bead cleanup',
            S.CLEANUP, ((ligated, R.TEMPLATE), (cleanup, R.SELECTION)), (pre, rejected))
    g.discard(rejected, 'Physical cleanup rejects in the reference route; composition unassigned.')
    amplification_reference = 'KAPA RNA HyperPrep KR1350 v1.16, Table 5 and step 8.1; conditional reference.'
    primer_mix = g.input(prefix + 'pcr_primer_mix', 'KAPA Library Amplification Primer Mix',
                         K.MOLECULAR, inferred=True, source=amplification_reference)
    ready_mix = g.input(prefix + 'pcr_ready_mix', 'KAPA HiFi HotStart ReadyMix reference stock',
                        K.MOLECULAR, inferred=True, source=amplification_reference)
    amplification_mix = g.product(prefix + 'pcr_amplification_mix',
                                  'Prepared KAPA library amplification master mix',
                                  K.MOLECULAR, inferred=True, source=amplification_reference)
    g.react(prefix + 'prepare_amplification_mix',
            'INFERRED — combine the ReadyMix and Library Amplification Primer Mix',
            S.GENERIC, ((ready_mix, R.STRUCTURAL), (primer_mix, R.STRUCTURAL)),
            (amplification_mix,), changes_molecule=False, source=amplification_reference)
    f = g.product(prefix + 'pcr_forward', 'Forward-binding role of the supplied primer mix',
                  K.OLIGO, inferred=True, source=amplification_reference)
    r = g.product(prefix + 'pcr_reverse', 'Reverse-binding role of the same primer mix',
                  K.OLIGO, inferred=True, source=amplification_reference)
    enzyme = g.product(prefix + 'pcr_enzyme', 'Polymerase from that ReadyMix',
                       K.CATALYST, inferred=True)
    nucleotides = g.product(prefix + 'pcr_dntps', 'Nucleotide contribution from that ReadyMix',
                            K.MOLECULAR, inferred=True)
    buffer = g.product(prefix + 'pcr_buffer', 'Buffer contribution from that ReadyMix',
                       K.CONDITION, inferred=True)
    g.react(prefix + 'pcr_ready_mix_inventory',
            'INFERRED — identify the co-present contributions to the prepared master mix',
            S.GENERIC, ((amplification_mix, R.TEMPLATE),),
            (f, r, enzyme, nucleotides, buffer), changes_molecule=False,
            source=amplification_reference)
    retained_strand = Construct(list(pre.state.strands['top'].segs),
                                 name='Selected unmarked strand of recovered ligated cDNA')
    copied = ligation_product_scene(
        retained_strand, insert.segments[0].name, insert_da.name,
        label='INFERRED — selected indexed duplex with copied junctions',
    )
    copied.note('top', 'The selected PCR descendant copies the adapter junctions. '
                       'The guide excludes the dU-marked strand from amplification. '
                       'Its physical fate and the actual primer sites remain open.')
    companions = Scene()
    companions.strand('possible template carryover', [
        Segment('Possible unamplified dU-marked cDNA and other original template material',
                '[recovery unassigned]', placeholder=True, inferred=True),
    ])
    library = g.product(prefix + 'amplified_library', 'Amplified library with possible residual template and carryover',
                        K.LIBRARY, state=(*copied.rows(), *companions.rows()), inferred=True)
    program_source = 'Published Halo-seq Methods, RNAseq, PMC8887463'
    source_program = g.input(prefix + 'pcr_program', 'Source 14-cycle amplification',
                             K.CONDITION, source=program_source)
    g.declare_reviewed_scope((source_program.id,), program_source)
    g.react(prefix + 'pcr', 'INFERRED — amplify the retained library for the reported 14 cycles',
            S.PCR, ((pre, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL),
                    (enzyme, R.CATALYST), (nucleotides, R.STRUCTURAL), (buffer, R.CONDITION),
                    (source_program, R.CONDITION)), (library,), source=program_source,
            geometry=PCRGeometry.unavailable(
                pre.state, reason='The matching-family guides support a local adapter junction. '
                'Study-specific adapter stock, primer identities and binding sites remain open.'))
    g.declare_reviewed_scope(
        (prefix + suffix for suffix in (
            'kapa_fragmentation', 'kit_handoff', 'random_rt_primer', 'kapa_rt', 'first_strand',
            'second_strand_tail_mix', 'strand_marking_buffer', 'second_strand_tail',
            'adapter', 'ligase', 'ligation', 'ligated_cdna', 'ligation_cleanup',
            'pre_pcr_cleanup', 'pre_pcr',
        )), HYPERPREP_REFERENCE,
    )
    g.declare_reviewed_scope(
        (prefix + suffix for suffix in (
            'pcr_primer_mix', 'prepare_amplification_mix', 'pcr_ready_mix',
            'pcr_ready_mix_inventory', 'pcr',
        )), amplification_reference + ' The defining article specifies 14 PCR cycles.',
    )
    cleanup_source = 'KAPA RNA HyperPrep KR1350 step 9 and KR1351 step 13; study revision unassigned.'
    beads = g.input(prefix + 'post_pcr_beads', 'KAPA Pure Beads, 1× reference cleanup',
                    K.SELECTION, inferred=True, source=cleanup_source)
    eluate = g.product(prefix + 'library', 'Recovered amplified library eluate',
                       K.LIBRARY, state=copied, inferred=True, source=cleanup_source)
    excluded = g.product(prefix + 'post_pcr_excluded', 'Excluded physical cleanup fractions',
                         K.WASTE, inferred=True)
    g.react(prefix + 'post_pcr_cleanup', 'INFERRED — recover the amplified DNA from the cleanup',
            S.CLEANUP, ((library, R.TEMPLATE), (beads, R.SELECTION)), (eluate, excluded),
            source=cleanup_source)
    g.discard(excluded, 'Reference cleanup removes these fractions before acquisition.')
    g.declare_reviewed_scope((beads.id, prefix + 'post_pcr_cleanup'), cleanup_source)
    acquisition_source = 'Published Halo-seq Methods, Library preparation and high-throughput sequencing'
    device = g.input(prefix + 'novaseq', 'Illumina NovaSeq at the University of Colorado Genomics Core',
                     K.CONDITION, source=acquisition_source)
    submission = g.product(prefix + 'loaded_library', 'Library submitted for paired acquisition',
                           K.LIBRARY, state=eluate.state, inferred=True)
    g.react(prefix + 'submit_library', 'Submit the recovered library to NovaSeq',
            S.GENERIC, ((eluate, R.TEMPLATE), (device, R.CONDITION)), (submission,),
            changes_molecule=False, source=acquisition_source)
    g.declare_reviewed_scope((device.id, prefix + 'submit_library', submission.id),
                             acquisition_source)
    run = 'SRR14267817' if prefix else 'SRR14267821'
    deposited = DepositedReadLayout(run, (('Read 1', 151), ('Read 2', 151)),
                                    'https://www.ncbi.nlm.nih.gov/sra/' + run)
    g.sequence(submission, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        read_uses={'Read 1': 'Quantify transcripts in each input or pulldown library',
                   'Read 2': 'Quantify transcripts in each input or pulldown library'},
        deposited_reads=(deposited,),
        limitation='Published NovaSeq paired-end acquisition. Input and pulldown remain '
                   'distinct for the enrichment comparison. The Methods report 150 bases per mate. '
                   'The matched H2B run stores two 151-base reads. The as-run cycle mask, '
                   'file processing, exact loading and primer/index geometry '
                   'remain open. The follow-up '
                   'Current Protocols example gives KK8541 as one possible kit and '
                   'does not identify the original study kit or adapter and index stocks.'))

def render_page():
    from page import head, info

    graph = protocol_graph()
    start = graph.materials['fragmented_rna'].state
    workflow = Workflow(MolecularState('Fragment from the pulldown RNA', tuple(start.rows())),
                        track_graph=False)
    for product, label, note in (
        ('first_cdna', 'Copy a selected RNA fragment into cDNA',
         'A random primer initiates the first strand in the kit-family reference.'),
        ('tailed_cdna', 'Make and A-tail the complementary strand',
         'The guide marks that second strand with dU. The exact study-kit edition remains open.'),
        ('ligated_cdna', 'Add compatible DNA adapters',
         'The guide-compatible junctions pair the cDNA dA ends with adapter dT ends.'),
        ('loaded_library', 'Copy and recover the selected library duplex',
         'The reference PCR copies the unmarked original strand. The retained library carries both adapter junctions.'),
    ):
        state = graph.materials[product].state
        workflow.react(label, state.rows(), note=note)
    return '\n'.join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_halo_seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table(tuple(read_spec(role, 150,
                                       'Transcript-derived mate used to compare H2B pulldown and pre-enrichment input abundances.',
                                       'include') for role in graph.sequencing['loaded_library'].acquired_roles),
                        'The Methods report 150 bases per mate. The matching H2B input and '
                        'pulldown archives each store 151 bases per mate. Study-specific '
                        'sequencing primer and index geometry remain open.'),
        '<h2>Make a library from the pulldown RNA</h2>',
        workflow_panel(workflow),
        '<details><summary>Full pulldown preparation and library recovery</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'loaded_library')), '</details>',
        '<details><summary>Pre-enrichment input library</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'input_loaded_library')), '</details>',
        '<details><summary>RNA dot blot</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'rna_blot'), reference=True), '</details>',
        '<details><summary>Matched archives and kit limitations</summary>',
        deposited_read_layouts(graph.sequencing['loaded_library'], 'H2B pulldown'),
        deposited_read_layouts(graph.sequencing['input_loaded_library'], 'H2B input'),
        sequencing_limitation(graph.sequencing['loaded_library']),
        info('The study reports a Direct-zol eluate. The column stages follow the MiniPrep family '
             'guide and the exact study revision and DNase use remain open.'), '</details>',
        '</main>',
    ))


def selftest():
    from xml.etree import ElementTree

    from checks import Check, Source, have
    from storage import sources_root

    c=Check();x=SelectedRNA('ACGU').alkynylate_selected({1,2});y=x.click_selected({2})
    c('alkynylation and click preserve physicalRNAnucleotidepositions',y.sequence,'ACGU')
    c('click converts only selected currentalkyne into biotinadduct',y.marks,('native','alkynylated','clicked_biotin','native'))
    c('freealkyne no longer exists as currentmark at clickedsite',y.marks[2]=='alkynylated',False)
    try:SelectedRNA('ACGU').click_selected({2});bad=False
    except ValueError:bad=True
    c('click cannot manufactureRNA-biotin withoutalkynylatedsubstrate',bad,True)
    c('untreatedRNAstate is not overwritten by selectedlabeling',SelectedRNA('ACGU').marks,('native',)*4)
    g=protocol_graph()
    c('DBF and PA are actual molecular contributors',(g.materials['dbf_stock'].kind,g.materials['pa_stock'].kind),(K.MOLECULAR,K.MOLECULAR))
    c('CuAAC contributions originate from actual grouped supplies',all(g.producer_of(k).id=='click_components' for k in ('click_biotin','click_ascorbate','click_thpta','click_copper','click_tris')),True)
    c('Photolabel step does not add fresh DBF or PA',tuple(p.material for p in g.steps['photolabel'].inputs),('pa_product','photolabel_stock'))
    c('The reference depletion carries the actual 100 ng allocation into fragmentation',
      (g.steps['deplete_rrna'].inputs[0].material,
       g.steps['kit_handoff'].inputs[0].material),
      ('rna_100ng', 'depleted_rna'))
    c('Pre-enrichment library bypasses the capture workflow',
      (g.steps['input_library_input_allocation'].inputs[0].material,
       g.steps['capture'].inputs[0].material), ('input_rna', 'capture_rna'))
    c('Input and pulldown produce separate sequencing libraries',
      {key for key, terminal in g.terminals.items() if terminal.disposition == Disposition.SEQUENCING},
      {'input_loaded_library', 'loaded_library'})
    c('Each selected fragment becomes the conditional first-strand template',
      tuple(g.materials[prefix + 'first_cdna'].state.strands['RNA template'].segs
            for prefix in ('', 'input_')),
      tuple(g.materials[prefix + 'fragmented_rna'].state.strands['RNA template'].segs
            for prefix in ('', 'input_')))
    source_folder = sources_root() / Path(__file__).resolve().parents[1].name
    for endpoint in ('loaded_library', 'input_loaded_library'):
        layout, = g.sequencing[endpoint].deposited_reads
        archive = Source(source_folder / f'sra-{layout.accession}-full.xml', layout.source_url)
        if have(c, archive, label='Original SRA XML ' + layout.accession):
            run = ElementTree.parse(archive.path).find(f".//RUN[@accession='{layout.accession}']")
            c('Deposited mate lengths ' + layout.accession,
              [(int(read.attrib['average']), float(read.attrib['stdev']))
               for read in run.findall('Statistics/Read')],
              [(length, 0) for _, length in layout.reads])
    c('Untransferred RNA stock has explicit unresolved fate',g.terminals['rna_untransferred'].disposition,Disposition.UNRESOLVED)
    c('historicalkit/readboundariespreventpublication',bool(protocol_graph().publication_problems()),True);c.report()
if __name__=='__main__':selftest()
