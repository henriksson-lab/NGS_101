"""Protocol-owned source-qualified partial model; no completed-publication claim."""
from dataclasses import dataclass,replace
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from adapter_ligation import reported_adapter_end
from endprep import EndPreparedDuplex, dA_tailed_scene
from page import head, info
from protocol_graph import DepositedReadLayout,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition,DetailView,AnnotationSlot,SourceClaim,SourceDiscrepancy
from protocol_views import render_annotations
from protocol_model import role
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from illumina import P7, NEBNEXT_UNIVERSAL_PRIMER, NEBNEXT_ARM_READ1, NEBNEXT_ARM_READ2, TRUSEQ_READ2

def state(label):
    sc=Scene();sc.strand('population',[Segment(label,'['+label+']',placeholder=True)]);return sc

def clean(g,key,current,procedure):
    reagent=g.input(key+'_reagent',procedure,K.SELECTION)
    kept=g.product(key+'_kept','Recovered '+procedure+'; exact molecular recovery/carryover unquantified',
                   K.MOLECULAR,state=current.state)
    waste=g.product(key+'_waste','Physical separation fractions; no complete target specificity assumed',K.WASTE)
    g.react(key,procedure,S.CLEANUP,((current,R.TEMPLATE),(reagent,R.SELECTION)),(kept,waste));g.discard(waste,'Actual source physical separation only.');return kept
SOURCE='Dominissini et al.2016 DOI10.1038/nature16998; published SI Note2/3; associated accepted-manuscript PMC4842015 Methods144/160, final-VOR procedure applicability unverified.'
HELA_REPLICATE_B_DEPOSITS = tuple(
    DepositedReadLayout(run, (('Read 1', 50),),
        f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id={run}&rettype=full&retmode=xml')
    for run in ('SRR2086046', 'SRR2086047')
)
PAGE_FILE = 'm1a-seq.html'
@dataclass(frozen=True)
class SelectedRNA:
    residues:tuple[str,...]
    def __post_init__(self):
        if not self.residues or any(x not in {'A','C','G','U','m1A','m6A'} for x in self.residues):raise ValueError('explicit supported RNA residues required')
    def dimroth(self,positions):
        positions=frozenset(positions)
        if any(type(i)is not int or not 0<=i<len(self.residues) or self.residues[i]!='m1A' for i in positions):raise ValueError('selected Dimroth path requires actual m1A sites')
        return replace(self,residues=tuple('m6A' if i in positions else x for i,x in enumerate(self.residues)))
    def copy_selected(self,choices=None):
        choices={} if choices is None else choices;comp={'A':'T','m6A':'T','C':'G','G':'C','U':'A'};bases=[]
        for i,x in enumerate(self.residues):
            if x=='m1A':
                if choices.get(i) not in {'A','C','G','T'}:raise ValueError('native m1A readthrough/mismatch must be caller selected, not universally predicted')
                bases.append(choices[i])
            else:bases.append(comp[x])
        return ''.join(reversed(bases))

COMMON_SCOPE = ('rna', 'fragment_reagent', 'fragment', 'fragment_cleanup_reagent',
                'fragment_cleanup', 'antibody_beads', 'ip')
COMPETITIVE_SCOPE = ('competitor', 'competitive_elution', 'elute')
PROTEASE_SOURCE = 'Dominissini et al. 2016, associated accepted manuscript PMC4842015, Methods line 160'
PROTEASE_SCOPE = ('proteinase_k', 'protease_buffer', 'protease_elution',
                  'protease_digest', 'recover_supernatant', 'protease_supernatant',
                  'protease_residual', 'trizol', 'trizol_extract',
                  'trizol_rna', 'trizol_residual', 'ethanol_recovery_reagent', 'ethanol_recovery')
REARRANGEMENT_SCOPE=('alkali','dimroth','alkaline_cleanup_reagent','alkaline_cleanup')
LIBRARY_SCOPE=('rt_primer','rt_enzyme','first_strand','library')
FIRST_STRAND_SOURCE = (
    'Associated manuscript Methods, m1A-seq; published Supplementary Note 2; '
    'NEB E7530 kit-family reference, manual v10.1_5/20, §3.'
)

SECOND_STRAND_SOURCE = (
    'Dominissini et al. 2013, DOI 10.1038/nprot.2012.148, pp. 179, 185, steps 26–27; '
    '2016 associated manuscript cites this protocol and names NEBNext for first-strand synthesis.'
)

def protease_elution(g, bound):
    protease = g.input('proteinase_k', 'Proteinase K, 5 units', K.CATALYST)
    buffer = g.input('protease_buffer', '5 mM Tris pH 7.5, 1 mM EDTA and 0.25% SDS',
                     K.CONDITION)
    digest = g.product('protease_digest', 'Proteinase K digest with released RNA and bead material',
                       K.MOLECULAR)
    g.react('protease_elution', 'Digest antibody complexes with Proteinase K for 1.5 h at 37 °C',
            S.DEPROTEINIZATION, ((bound, R.TEMPLATE), (protease, R.CATALYST), (buffer, R.CONDITION)),
            (digest,), source=PROTEASE_SOURCE)
    supernatant = g.product('protease_supernatant', 'RNA-containing supernatant after digestion',
                            K.MOLECULAR)
    residual = g.product('protease_residual', 'Residual bead material after supernatant recovery',
                         K.MOLECULAR)
    g.react('recover_supernatant', 'Recover the RNA-containing supernatant',
            S.CLEANUP, ((digest, R.TEMPLATE),), (supernatant, residual),
            source=PROTEASE_SOURCE)
    g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                             'Bead fraction outside the collected supernatant.'))
    trizol = g.input('trizol', 'TRIzol extraction reagent', K.CONDITION)
    rna = g.product('trizol_rna', 'Recovered RNA-containing extract', K.MOLECULAR)
    reject = g.product('trizol_residual', 'Other separated extraction fractions', K.WASTE)
    g.react('trizol_extract', 'Extract RNA from the recovered supernatant with TRIzol',
            S.EXTRACTION, ((supernatant, R.TEMPLATE), (trizol, R.CONDITION)),
            (rna, reject), source=PROTEASE_SOURCE)
    g.discard(reject, 'Physical extraction rejects; composition and yield unassigned.')
    return clean(g, 'ethanol_recovery', rna, 'ethanol precipitation of the RNA extract')


def modification_view(label, site):
    scene = Scene()
    scene.strand('RNA', (role('unknown 5′ RNA region'), role(site), role('unknown 3′ RNA region')),
                 label=label)
    return scene


def graph_for_branch(rearranged=True, *, elution_method='competitive'):
    if elution_method not in {'competitive', 'proteinase_k'}:
        raise ValueError('Choose the competitive or Proteinase K elution route')
    g=ProtocolGraph('m1A-seq — published SI and associated AM-qualified route',authority=SOURCE,representation='published_instance')
    current=g.input('rna','Source total or polyA RNA alternative inputs, never an implicit physical pool',K.MOLECULAR,primary=True)
    reagent=g.input('fragment_reagent','Source RNA Fragmentation Reagents70°C15min to minimize unintended rearrangement',K.CONDITION)
    out=g.product('fragmented','RNA fragments and residual reagents retained before column',K.MOLECULAR)
    g.react('fragment','Associated AM fragmentation',S.FRAGMENTATION,((current,R.TEMPLATE),(reagent,R.CONDITION)),(out,));current=clean(g,'fragment_cleanup',out,'RNA Clean&Concentrator column')
    antibody=g.input('antibody_beads','Anti-m1A pre-coupled ProteinG Dynabeads,3h4°C',K.SELECTION)
    bound=g.product('bound','Selected bead-associated m1A RNA and possible background',K.MOLECULAR);flow=g.product('ip_flow','Separated immunoprecipitation supernatant',K.MOLECULAR)
    g.react('ip','Source m1A immunoprecipitation',S.AFFINITY_CAPTURE,((current,R.TEMPLATE),(antibody,R.SELECTION)),(bound,flow))
    g.mark_terminal(Terminal(flow.id, Disposition.UNRESOLVED,
                             'The cited m6A-seq procedure retains this fraction for QC; its local fate is unresolved.'))
    if elution_method == 'proteinase_k':
        current = protease_elution(g, bound)
        g.declare_reviewed_scope(PROTEASE_SCOPE, PROTEASE_SOURCE)
    else:
        competitor=g.input('competitor','Source free m1A mononucleoside molecular competitor; dose/packagingunassigned, notcovalentRNAconversion',K.MOLECULAR)
        out=g.product('eluted','Competitively eluted RNA plus possible m1A competitor/carryover',K.MOLECULAR,
                      state=modification_view('Selected recovered RNA', 'm¹A'))
        residual=g.product('residual_beads','Residual beads, possibly retained RNA and reagent background; partition unassembled',K.MOLECULAR)
        elution = g.input('competitive_elution', 'Competitive release with free m1A',
                          K.CONDITION)
        g.react('elute', 'Competitively elute RNA from the antibody-bound fraction',
                S.EXTRACTION, ((bound, R.TEMPLATE), (competitor, R.STRUCTURAL),
                               (elution, R.CONDITION)), (out, residual))
        current = out
        g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'Residual bead material disposal/recovery unassembled.'))
        g.declare_reviewed_scope(COMPETITIVE_SCOPE, SOURCE)
    if rearranged:
        alkali=g.input('alkali','Associated AM50mMNa2CO3/2mMEDTApH10.4,1h at source50°C or60°C alternatives; no single temperature chosen',K.CONDITION)
        out=g.product('rearranged','Selected partial m1A→m6A RNA rearrangement population; RNA residues retained, no assumption complete conversion',K.MOLECULAR,
                      state=modification_view('Selected rearranged RNA', 'm⁶A'))
        rearrangement_source = 'Published m1A-seq Figure 1c, original MOESM112 artwork, and Supplementary Note 2'
        g.react('dimroth', 'Rearrange the selected eluted RNA before reverse transcription',
                S.CHEMICAL_CONVERSION, ((current, R.TEMPLATE), (alkali, R.CONDITION)), (out,),
                source=rearrangement_source)
        current=clean(g,'alkaline_cleanup',out,'RNA Clean&Concentrator after rearrangement')
    primers = g.input('rt_primer', 'Random priming in the E7530 reference; study primer pool unassigned',
                      K.OLIGO, source=FIRST_STRAND_SOURCE, inferred=True)
    rt = g.input('rt_enzyme', 'NEBNext Ultra RNA first-strand synthesis enzyme contribution',
                 K.CATALYST, source=FIRST_STRAND_SOURCE)
    first_strand = Scene()
    first_strand.strand(
        'stopped', [Segment('Arrested first-strand cDNA', '[extent variable]', placeholder=True)],
        label='First-strand cDNA stopped before an uncopied residue')
    first_strand.strand(
        'extended', [Segment('Read-through first-strand cDNA', '[sequence variable]', placeholder=True)],
        label='First-strand cDNA copied through the interrogated region')
    first_strand.strand(
        'rna', [Segment('RNA templates', '[RNA still present at this step]', placeholder=True)],
        label='Original RNA templates in the first-strand reaction')
    cdna = g.product('first_strand_product', 'First-strand reaction mixture with variable copy outcomes',
                     K.MOLECULAR, state=first_strand, source=FIRST_STRAND_SOURCE)
    g.react('first_strand', 'Synthesize first-strand cDNA with the named NEBNext Ultra RNA kit',
            S.REVERSE_TRANSCRIPTION, ((current, R.TEMPLATE), (primers, R.STRUCTURAL), (rt, R.CATALYST)),
            (cdna,), source=FIRST_STRAND_SOURCE,
            reason='The study describes both arrest and read-through. Primer occupancy and bases incorporated at native m1A are unassigned.')
    second_strand_mix = g.input(
        'second_strand_mix', 'Second-strand synthesis reagents; study stock unassigned',
        K.CATALYST, source=SECOND_STRAND_SOURCE, inferred=True)
    insert = Segment('Selected copied cDNA interval', 'XXX...XXX', placeholder=True)
    duplex = Scene.duplex(
        [insert],
        label='Selected cDNA duplex; copy endpoints unresolved')
    synthesis_mixture = deepcopy(duplex)
    synthesis_mixture.strand(
        'RNA-derived material',
        [Segment('Remaining RNA and possible fragments', '[RNA-derived material]', placeholder=True)],
        label='RNA fate in the study second-strand reaction remains open',
    )
    second_strand = g.product(
        'second_strand_product', 'Selected duplex cDNA within the synthesis preparation',
        K.MOLECULAR, state=synthesis_mixture, source=SECOND_STRAND_SOURCE, inferred=True)
    g.react('second_strand', 'INFERRED — synthesize the complementary cDNA strand',
            S.EXTENSION, ((cdna, R.TEMPLATE), (second_strand_mix, R.CATALYST)),
            (second_strand,), source=SECOND_STRAND_SOURCE,
            reason='The cited predecessor establishes the operation in the workflow. '
                   'Study-specific enzymes, copy boundaries and remaining RNA are unassigned.')
    g.declare_reviewed_scope(('second_strand_mix', 'second_strand', 'second_strand_product'),
                             SECOND_STRAND_SOURCE)
    end_prep_source = (
        SECOND_STRAND_SOURCE + ' NEB E7530 kit-family comparator, manual v10.1 (May 2020), '
        '§§3.3–3.4, and manufacturer E7530 end-repair/dA-tailing protocol.'
    )
    beads = g.input('cdna_cleanup_beads', 'Comparator AMPure XP purification before end preparation',
                    K.SELECTION, source=end_prep_source)
    purified = g.product('purified_cdna', 'Representative recovered double-stranded cDNA',
                         K.MOLECULAR, state=duplex, source=end_prep_source, inferred=True)
    flowthrough = g.product('cdna_cleanup_waste', 'Excluded comparator cDNA purification fractions',
                            K.WASTE, source=end_prep_source)
    g.react('purify_cdna', 'INFERRED — purify second-strand reaction products',
            S.CLEANUP, ((second_strand,R.TEMPLATE),(beads,R.SELECTION)),
            (purified,flowthrough), changes_molecule=False, source=end_prep_source)
    g.discard(flowthrough, 'Excluded by the comparator workup; composition unassigned.')
    endprep = g.input('cdna_end_prep_mix', 'Comparator End Prep Enzyme Mix',
                      K.CATALYST, source=end_prep_source, inferred=True)
    prepared = g.product('prepared_cdna', 'Representative dA-tailed cDNA',
                         K.MOLECULAR, state=dA_tailed_scene(EndPreparedDuplex(
                             Construct([insert]), five_prime_phosphate=None, overhang_inferred=True),
                             label='INFERRED — opposing 3′ dA overhangs'),
                         source=end_prep_source, inferred=True)
    g.react('prepare_cdna_ends', 'INFERRED — end-repair and dA-tail the purified cDNA',
            S.END_REPAIR, ((purified,R.TEMPLATE),(endprep,R.CATALYST)),(prepared,),
            source=end_prep_source)
    g.declare_reviewed_scope(('cdna_cleanup_beads', 'purify_cdna', 'cdna_end_prep_mix',
                             'prepare_cdna_ends'), end_prep_source)
    adapter_source = 'NEBNext Ultra RNA E7530 manual v10.1 (May 2020), §3.5; kit-family reference'
    adapter_end = reported_adapter_end(
        'NEBNext Illumina adapter reference', kind='cohesive', polarity='3-prime',
        terminal_sequence='T', substrate_scenes=(prepared.state,), inferred=True,
        statement='The manual ligates its NEBNext adapter to dA-tailed cDNA and then applies USER. '
                  'The compatible 3′ dT end is inferred. The study names the kit for first-strand synthesis.')
    adapter = g.input('cdna_adapter', 'Separately supplied NEBNext Illumina adapter',
                      K.ADAPTER, state=adapter_end.scenes[-1], inferred=True, source=adapter_source)
    ligase = g.input('cdna_ligase', 'Comparator ligation enzyme mix', K.CATALYST,
                      inferred=True, source=adapter_source)
    template_body, terminal_a = prepared.state.strands['top'].segs
    unopened_arm = Segment('Unassigned unopened adaptor arm', 'N' * 8,
                           placeholder=True, inferred=True)
    ligation_view = Scene()
    ligation_view.strand('ligated', (template_body, terminal_a, unopened_arm),
                          label='INFERRED — one compatible junction before USER treatment')
    partner = prepared.state.strands['bottom'].segs
    ligation_view.anneal('retained cDNA partner', partner, to='ligated',
                         pair=(partner[0].name, template_body.name),
                         unpaired=(partner[-1].name,))
    ligation_view.overhang('retained cDNA partner', partner[-1].name,
                           polarity='3-prime', owner='substrate',
                           text='Opposite cDNA 3′ dA in this one-junction view')
    ligation_view.junction('ligated', terminal_a.name, unopened_arm.name,
                            'Conditional adaptor junction before USER')
    ligated = g.product('ligated_cdna', 'Representative adapter-ligated cDNA',
                        K.MOLECULAR, state=ligation_view, inferred=True)
    g.react('ligate_cdna_adapter', 'INFERRED — ligate compatible adapters onto prepared cDNA',
            S.LIGATION, ((prepared, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)),
            (ligated,), geometry=adapter_end, source=adapter_source)
    user = g.input('cdna_user', 'USER supplied with the comparator adapter kit', K.CATALYST,
                   inferred=True, source=adapter_source)
    opened_strand = Construct([
        Segment('Opened READ1-side arm', NEBNEXT_ARM_READ1, inferred=True),
        insert,
        Segment('Ligation-derived dA', 'A', inferred=True),
        Segment('Opened READ2-side arm', NEBNEXT_ARM_READ2, inferred=True),
    ], name='Conditional opened NEBNext adapter strand')
    opened_view = Scene()
    opened_view.strand('opened strand', list(opened_strand), label=opened_strand.name)
    opened = g.product('opened_cdna', 'Representative cDNA after treatment of ligated adapters',
                       K.MOLECULAR, state=opened_view, inferred=True)
    g.react('open_cdna_adapter', 'INFERRED — treat the ligated adapters with USER',
            S.DIGESTION, ((ligated, R.TEMPLATE), (user, R.CATALYST)), (opened,),
            source=adapter_source)
    g.declare_reviewed_scope(('cdna_adapter', 'cdna_ligase', 'ligate_cdna_adapter',
                              'cdna_user', 'open_cdna_adapter'), adapter_source)
    finish_source = 'E7530 manual v10.1 §§3.6–3.8 and E7335/E7500 oligo table; later kit-family comparator'
    water = g.input('enrichment_cleanup_water', 'Comparator nuclease-free dilution water',
                    K.CONDITION, inferred=True, source=finish_source)
    diluted = g.product('enrichment_cleanup_input', 'Diluted opened-adapter cDNA before bead capture',
                        K.MOLECULAR, state=opened.state, inferred=True)
    g.react('enrichment_cleanup_dilution', 'INFERRED — bring the ligation mixture to 100 µL',
            S.GENERIC, ((opened, R.TEMPLATE), (water, R.CONDITION)), (diluted,),
            changes_molecule=False, source=finish_source)
    pre_pcr_beads = g.input('enrichment_cleanup_beads', 'Comparator post-ligation AMPure cleanup',
                           K.SELECTION, inferred=True)
    precursor = g.product('enrichment_template', 'Representative recovered opened-adapter cDNA',
                          K.MOLECULAR, state=diluted.state, inferred=True)
    rejected = g.product('enrichment_cleanup_waste', 'Separated pre-PCR workup material', K.WASTE)
    g.react('enrichment_cleanup', 'INFERRED — purify opened-adapter cDNA before enrichment',
            S.CLEANUP, ((diluted, R.TEMPLATE), (pre_pcr_beads, R.SELECTION)), (precursor, rejected),
            source=finish_source)
    g.discard(rejected, 'Excluded by the comparator bead cleanup.')
    universal = Segment('NEBNext universal primer-derived arm', NEBNEXT_UNIVERSAL_PRIMER,
                        inferred=True, note='Vendor primer order has a terminal phosphorothioate bond.')
    forward = g.input('enrichment_forward', 'Comparator NEBNext universal PCR primer', K.OLIGO,
                      state=Construct([universal]), inferred=True)
    indexed_reference = Construct([
        Segment('Comparator P7', P7, inferred=True),
        Segment('Comparator Index 1', 'CGTGAT', inferred=True,
                feature=feature('m1a.neb_reference_index1', 'sample_index', 'fixed')),
        Segment('Comparator indexed-primer 3′ arm', TRUSEQ_READ2, inferred=True,
                note='Vendor primer order has a terminal phosphorothioate bond.'),
    ], name='NEB E7335 example Index Primer 1')
    reverse = g.input('enrichment_reverse', 'Comparator indexed PCR primer example',
                      K.OLIGO, state=indexed_reference, inferred=True, source=finish_source)
    enzyme = g.input('enrichment_mix', 'Comparator high-fidelity PCR mixture', K.CATALYST, inferred=True)
    founding_contact = StrandPCRGeometry(
        precursor.state,
        (PCRStrandContact('opened strand', reverse.id, indexed_reference,
                          len(NEBNEXT_ARM_READ2) + 1),),
        'On this comparator strand, the indexed primer pairs to the opened adapter region '
        'including the ligation-derived dA. The historical study kit and index remain open.',
    )
    first, = founding_contact.bindings()
    second = PrimerExtension(first.product('Conditional first copy'), Construct([universal]),
                             len(NEBNEXT_ARM_READ1),
                             'The universal primer contacts the opposite arm after copying.')
    expected_product = second.product('Conditional E7335 example duplex')
    amplicon = Scene.duplex(expected_product.segments,
                            label='INFERRED — duplex from sequential comparator copies',
                            unpaired=tuple(part.name + "'" for part in expected_product
                                           if part.is_role_token()))
    amplification_mix = MolecularState(
        'Conditional amplicon and original opened-adapter precursor before cleanup',
        tuple(amplicon.rows()) + tuple(precursor.state.rows()),
    )
    amplified = g.product('enriched_cdna', 'Conditional PCR products and residual original substrates',
                          K.MOLECULAR, state=amplification_mix, inferred=True)
    g.react('library_prep', 'INFERRED — enrich adapter-bearing cDNA with the comparator PCR primers',
            S.PCR, ((precursor, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                    (enzyme, R.CATALYST)), (amplified,),
            geometry=founding_contact, source=finish_source)
    g.annotate(DetailView('library_prep', 'INFERRED — universal primer contact after the first copy',
                          second.statement + ' The study adapter and index member remain open.',
                          state=second.rows()))
    post_pcr_beads = g.input('library_cleanup_beads', 'Comparator post-PCR AMPure cleanup',
                            K.SELECTION, inferred=True)
    library=g.product('library', 'Sequencing library with conditional comparator arm',
                      K.LIBRARY, state=amplicon, inferred=True)
    waste = g.product('library_cleanup_waste', 'Excluded final workup material', K.WASTE)
    g.react('library_cleanup', 'INFERRED — recover the amplified library',
            S.CLEANUP, ((amplified, R.TEMPLATE), (post_pcr_beads, R.SELECTION)), (library, waste),
            source=finish_source)
    g.discard(waste, 'Excluded by the comparator bead cleanup.')
    g.declare_reviewed_scope((water.id, 'enrichment_cleanup_dilution', 'enrichment_cleanup_beads',
                              'enrichment_cleanup', 'enrichment_forward',
                             'enrichment_reverse', 'enrichment_mix', 'library_prep',
                             'library_cleanup_beads', 'library_cleanup'), finish_source)
    loading_source = 'Associated accepted manuscript PMC4842015 m1A-seq Methods line 160'
    matched_hela_deposit = elution_method == 'competitive' and rearranged
    if matched_hela_deposit:
        cluster_label = 'Single-end cluster loading, exact reagents and concentration unassigned for the archive run'
        cluster_source = 'HeLa mRNA IP/input replicate B archive records SRR2086046 and SRR2086047'
    else:
        cluster_label = '10 pM per sample; Illumina TruSeq SR Cluster Kit v3'
        cluster_source = loading_source
    cluster_stock = g.input('cluster_loading', cluster_label, K.CONDITION, source=cluster_source)
    loaded = g.product('loaded_library', 'DNA library prepared for single-read cluster generation',
                       K.LIBRARY, state=library.state, inferred=True, source=cluster_source)
    g.react('allocate_for_clustering', 'Prepare the library stock for single-read cluster generation',
            S.GENERIC, ((library, R.TEMPLATE), (cluster_stock, R.CONDITION)),
            (loaded,), changes_molecule=False, source=cluster_source)
    run_limit = ('Associated accepted manuscript reports 10 pM template per sample, TruSeq SR '
                 'Cluster Kit v3, HiSeq 2500, TruSeq SBS v3-HS and the '
                 'TruSeq Multiplex Sequencing Primer Kit. The Methods trim adapter and low-quality '
                 'bases before comparing immunoprecipitation and input alignments. The original '
                 'cycle mask, primer/index geometry and final Methods applicability remain open.')
    if matched_hela_deposit:
        run_limit += (' The deposited HeLa mRNA IP and input replicate B records list HiSeq 2000, '
                      'and explicitly name kit 7530. The matched runs SRR2086046 and SRR2086047 '
                      'each store one fixed 50-base read per spot. Their correspondence to '
                      'the manuscript cluster recipe remains open. The historical kit '
                      'revision, occupied primer and instrument cycle allocation remain open.')
    run_input = g.product('run_input', 'Cluster-prepared library entering single-read acquisition',
                          K.LIBRARY, state=loaded.state, inferred=loaded.inferred)
    if matched_hela_deposit:
        run_source = 'HeLa mRNA IP/input replicate B archive records SRR2086046 and SRR2086047'
        device = g.input('acquisition_instrument', 'Illumina HiSeq 2000',
                         K.CONDITION, source=run_source)
        run_inputs = ((device, R.CONDITION),)
        run_scope = (device.id,)
        g.annotate(SourceDiscrepancy(
            device.id, 'The manuscript and selected archive name different instruments',
            (SourceClaim('Associated manuscript Methods, m1A-seq, line 160', 'Illumina HiSeq 2500'),
             SourceClaim('HeLa replicate B RunInfo, SRR2086046 and SRR2086047',
                         'Illumina HiSeq 2000')),
            'The selected HeLa acquisition uses the archive instrument.',
            'Both archive records identify the selected immunoprecipitated and input libraries.',
            'The link between these runs and the manuscript cluster recipe remains open.',
            slot=AnnotationSlot.AFTER_WORKFLOW,
        ))
    else:
        run_source = loading_source
        device = g.input('acquisition_instrument', 'Illumina HiSeq 2500',
                         K.CONDITION, source=run_source)
        sbs = g.input('truseq_sbs_stock', 'TruSeq SBS Kit v3-HS named in the manuscript',
                      K.CONDITION, source=run_source)
        sequencing_primers = g.input('truseq_sequencing_primer_kit',
                                    'TruSeq Multiplex Sequencing Primer Kit named in the manuscript',
                                    K.OLIGO, source=run_source)
        run_inputs = ((device, R.CONDITION), (sbs, R.CONDITION),
                      (sequencing_primers, R.STRUCTURAL))
        run_scope = (device.id, sbs.id, sequencing_primers.id)
    g.react('submit_for_sequencing', 'Transfer the cluster-prepared library into acquisition',
            S.GENERIC, ((loaded,R.TEMPLATE), *run_inputs), (run_input,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((*run_scope, 'submit_for_sequencing', run_input.id), run_source)
    g.sequence(run_input, SequencingPlan(
        acquired_roles=('Read 1',),
        deposited_reads=HELA_REPLICATE_B_DEPOSITS if matched_hela_deposit else (),
        read_uses={'Read 1': 'Trim adapter and low-quality bases, then align for peak calling'},
        limitation=run_limit + ' The reported cutadapt filtering and peak calling follow acquisition.'))
    g.declare_reviewed_scope(('cluster_loading', 'allocate_for_clustering', loaded.id), cluster_source)
    g.declare_reviewed_scope(COMMON_SCOPE+LIBRARY_SCOPE+(REARRANGEMENT_SCOPE if rearranged else ()),SOURCE)
    g.add_source_item(SourceItem(
        'pending_historical_kit', 'Historical NEBNext Ultra kit and complete adapter/read geometry',
        'Associated manuscript Methods line 160 and published Supplementary Note 2 identify '
        'the preparation. Nature workbook MOESM123 lists analyzed HepG2 and HeLa mutations. '
        'It does not assign physical adapter or index stock to the selected library.'))
    g.add_source_item(SourceItem(
        'pending_vor', 'Final published Methods applicability',
        'The publisher PDF route returned the subscription preview. Its accession section '
        'confirms GSE70485. The final library and sequencing Methods still require review.'))
    return g

def protocol_graph():return graph_for_branch()


def render_page():
    import seqprimers as sp

    graph = protocol_graph()
    plan = graph.sequencing['run_input']
    start = graph.materials['eluted']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, title, caption in (
        ('rearranged', 'Rearrange the selected m¹A residue before copying',
         'The methyl group moves to N6 on the same RNA. Unrearranged molecules may remain in the preparation.'),
        ('purified_cdna', 'Copy RNA into double-stranded cDNA',
         'Sequencing examines DNA from the recovered immunoprecipitate and input libraries.'),
        ('prepared_cdna', 'INFERRED — prepare the cDNA ends',
         'The comparator supports opposing 3′ dA overhangs. The exact study end state remains open.'),
        ('opened_cdna', 'INFERRED — attach and open the representative adapter',
         'The depicted NEBNext arms remain on a conditional retained cDNA interval.'),
        ('library', 'INFERRED — enrich and recover the library copy',
         'The comparator demonstrates compatible primer contacts. The actual study index remains unassigned.'),
    ):
        output = graph.materials[endpoint]
        retained.react(title, output.state.rows(), name=output.label, note=caption)
    return '\n'.join((
        head('m1A-seq'), '<main class="wrap"><h1>m1A-seq</h1>',
        '<p><a href="01_m1a_seq.html">Research notes</a></p>',
        info('Private preview of the HeLa immunoprecipitated RNA library, using the '
             'associated manuscript and a conditional NEBNext E7530 kit reference.'),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table(
            (sp.read_spec('Read 1', HELA_REPLICATE_B_DEPOSITS[0].reads[0][1],
                          'RNA-derived cDNA. Compare immunoprecipitation and input coverage '
                          'to identify enriched regions.',
                          'include'),),
            'The selected HeLa IP and input deposits each store one 50-base read on HiSeq 2000. '
            'The manuscript names HiSeq 2500. Exact acquisition settings and study index contacts remain open.'),
        panel(graph.materials['run_input'].state.rows(),
              caption='INFERRED — representative HeLa library after the conditional '
                      'NEBNext enrichment. Study-specific indexed ends and primer occupancy '
                      'remain unresolved.'),
        '<h2>From the recovered RNA to the sequencing library</h2>',
        workflow_panel(retained),
        '<details><summary>Acquisition details and conditional primer contact</summary>',
        info(plan.limitation),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '<details><summary>Full selected HeLa preparation and cluster handoff</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'run_input')), '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check
    c=Check();x=SelectedRNA(('C','m1A','G','U'));y=x.dimroth({1})
    c('selected rearrangement retains four RNA residues and N-methyl identity',y.residues,('C','m6A','G','U'))
    c('selected m6A copy is complementary firstDNA, not RNA-oriented report',y.copy_selected(),'ACTG')
    try:x.copy_selected();bad=False
    except ValueError:bad=True
    c('native m1A copying choice remains explicit',bad,True)
    c('partial rearrangement does not mutate untreated RNA',x.residues,('C','m1A','G','U'))
    c('HeLa archive metadata remains scoped to the rearranged comparison',
      (protocol_graph().sequencing['run_input'].deposited_reads,
       graph_for_branch(False).sequencing['run_input'].deposited_reads),
      (HELA_REPLICATE_B_DEPOSITS, ()))
    c('both source comparison graphs retain publication boundaries',all(graph_for_branch(v).publication_problems() for v in (False,True)),True);c('Competitiveelution usesmolecular freecompetitor',graph_for_branch().materials['competitor'].kind,K.MOLECULAR);c.report()
if __name__=='__main__':selftest()
