"""Protocol-owned source-limited model; no finished-publication marker."""
from copy import deepcopy
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Construct, Scene, Segment, revcomp, workflow_from_protocol_graph, workflow_panel
from illumina import TRUSEQ_P5_FULL, TRUSEQ_READ1
from protocol_model import role
from protocol_graph import AnnotationSlot, ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SourceItem, SequencingPlan
from page import head, info
from adapter_ligation import reported_adapter_end
from endprep import dA_tailed_scene, repair_and_dA_tail
from pcr import PCRStrandContact, StrandPCRGeometry
from protocol_views import render_annotations

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state, supplies=(), *, conditions=None):
    reagent = g.input(ident + '_condition', conditions or source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', K.MOLECULAR, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION))+tuple(supplies), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def render_page():
    g = protocol_graph()
    enriched = workflow_from_protocol_graph(
        g, 'output_hiseq_clusters', stop_steps=frozenset(('release_precip_step',)),
    )
    saved = workflow_from_protocol_graph(
        g, 'input_hiseq_clusters', stop_steps=frozenset(('input_split',)),
    )
    recovery = workflow_from_protocol_graph(g, 'release_precip')
    parts = [head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a></p>',
             '<h2>Sequencing readout</h2>', info(READOUT), info(CAVEAT), info(ARCHIVE_NOTE),
             '<h2>From the recovered EdU-enriched DNA to its library</h2>', workflow_panel(enriched),
             '<details><summary>Save the input and recover the biotin-bound DNA</summary>',
             workflow_panel(recovery), '</details>',
             '<details><summary>Independent sequencing library from the saved input</summary>',
             workflow_panel(saved), '</details>']
    parts.append(render_annotations(g, AnnotationSlot.AFTER_WORKFLOW))
    parts.extend(('<details><summary>Source and sequencing records</summary>', info(SOURCE)))
    for branch, (sample, runs) in PULSE_ARCHIVE.items():
        links = ', '.join(f'<a href="https://www.ebi.ac.uk/ena/browser/api/xml/{run}">{run}</a>'
                          for run in runs)
        parts.append(info(f'Pulse {branch} ({sample}). Archive runs {links}.'))
    parts.extend([f'<p>The local linker interval is supported by the <a href="{HENIKOFF}">cited Henikoff method</a> '
                  f'and the <a href="{ILLUMINA_LEGACY}">Illumina legacy oligo specification</a>.</p>',
                  f'<p><a href="{SUPPLEMENT}">Published Supplemental Experimental Procedures</a></p>',
                  '</details></main>'])
    return '\n'.join(parts)

def pop(label):
    return mixture(('source DNA',(role(label),)),('other physical material',(role('other original DNA/RNA/protein or reaction remnants; exact partition and recovery unquantified'),)))


def recovered_mnase_dna(label, note):
    scene = Scene.duplex(
        [Segment('MNase fragment interior', 'X' * 24, placeholder=True)], label=label,
    )
    scene.note('top', note + ' Fragment width is schematic. Exact cut ends and tag positions are open.')
    return scene


def op(g,key,label,kind,x,out_state,reagent_label,reagent_kind=K.CONDITION,reagent_role=R.CONDITION,extra_inputs=()):
    reagent=g.input(key+'_stock',reagent_label,reagent_kind)
    product=g.product(key+'_product',label,K.MOLECULAR,state=out_state)
    kw={'reason':'Source operation known; exact molecular substrate/product relation and mixture fractions unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    g.react(key,label,kind,((x,R.TEMPLATE),(reagent,reagent_role))+tuple(extra_inputs),(product,),**kw)
    return product


def inferred_adapter_interval():
    drawing = Scene()
    handle = Segment('Inferred legacy PE Read 1 handle', TRUSEQ_READ1, inferred=True)
    drawing.strand('local legacy PE interval', [
        handle, Segment('Unassigned MNase fragment and opposite end', '…', placeholder=True),
    ], label='INFERRED — local legacy PE adapter interval')
    complementary = Segment('Complementary legacy PE window', revcomp(handle.top), inferred=True)
    remaining = Segment('Unassigned opposite DNA interval', '…', placeholder=True)
    drawing.anneal('local complementary PE window', [remaining, complementary], to='local legacy PE interval',
                   pair=(complementary.name, handle.name), unpaired=(remaining.name,),
                   label='INFERRED — complement of the retained adapter window')
    return drawing


PAGE_FILE='mince-seq.html'
TITLE='MINCE-seq'
NOTES='01_mince-seq.html'
SOURCE = ('MINCE-seq associated manuscript NIHMS772603, Fig. 1B and Methods; '
          'published Supplemental Experimental Procedures, Sequencing; cited 2011 fragment-recovery '
          'library and October 2015 Illumina legacy oligo reference.')
SUPPLEMENT = 'https://ars.els-cdn.com/content/image/1-s2.0-S0092867416302124-mmc1.pdf'
HENIKOFF = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC3215028/'
PULSE_ARCHIVE = {
    'input': ('GSM1974516', ('SRR3030191', 'SRR3030193')),
    'output': ('GSM1974517', ('SRR3030194', 'SRR3030195')),
}
MINCE_LIBRARY_SCOPE = (
    'Published MINCE-seq Results, MINCE-seq delineates chromatin maturation, and SI, Sequencing. '
    'The Results attribute the 25–500 bp library method to Henikoff 2011. The SI also cites it '
    'for base calling and processing.'
)
HENIKOFF_PCR = 'Henikoff et al. 2011, Solexa Sequencing and Analysis, p. 18323'
HENIKOFF_SI = 'https://www.pnas.org/doi/suppl/10.1073/pnas.1110731108/suppl_file/pnas.201110731SI.pdf'
PE_GUIDE = 'Illumina Paired-End Sample Preparation Guide, PE-930-1001, 1005063 Rev. B, pp. 16–19'
ILLUMINA_LEGACY = ('https://dnatech.ucdavis.edu/sites/g/files/gdvnsk15531/files/inline-files/'
                   'illumina-adapter-sequences_1000000002694-00.pdf')
REVIEWED_SCOPE = (
    'cells', 'pulse', 'pulse_stock', 'fix_programme', 'fix', 'fix_stock',
    'quench_programme', 'quench', 'quench_stock', 'fixed_wash_step', 'fixed_wash_condition',
    'permeabilize', 'permeabilize_stock', 'bsa', 'bsa_wash_step', 'bsa_wash_condition',
    'click_tag', 'click_ascorbate', 'click_copper', 'click_programme', 'click',
    'click_wash_step', 'click_wash_condition', 'lysis', 'lysis_stock', 'dilute_lysate', 'dilution_buffer',
    'sonicate', 'sonicate_stock', 'mnase', 'mnase_stock',
    'quench_mnase', 'quench_mnase_stock', 'stop_sds', 'stop_pk', 'stop', 'stop_stock',
    'organic_one_step', 'organic_one_condition',
    'rnase', 'rnase_stock', 'organic_two_step', 'organic_two_condition',
    'precipitate_step', 'precipitate_condition', 'input_split', 'beads', 'capture',
    'bound_wash_step', 'bound_wash_condition', 'release', 'release_stock',
    'release_organic_step', 'release_organic_condition', 'release_precip_step',
    'release_precip_condition',
)
CAVEAT = ('Selected S2 EdU-pulse route. The inferred local adapter interval follows '
          'the linked fragment-recovery method. Complete study adapter and primer assignments remain open.')
READOUT = ('The input and streptavidin-enriched libraries were sequenced independently. '
           'The published supplement reports 25 cycles per end on an Illumina HiSeq 2500. '
           'Index assignments and exact primer landing remain open.')
ARCHIVE_NOTE = ('ENA records application-read starts at bases 1 and 25. '
                'Its 96-base spot descriptor and the RunInfo average of 48 bases per spot '
                'leave fixed deposited mate lengths unresolved.')


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    x=g.input('cells','SourceS2 cellpreparation; no pooledcelltypes',K.BIOLOGICAL,state=pop('chromatinDNA/RNA/proteins and othercellmaterial'),primary=True)
    pulse_source = 'Ramachandran and Henikoff, Experimental Procedures, MINCE-seq (PMC4855302)'
    pulse_condition = g.input('edu_pulse_condition', '10-minute labeling pulse in the cell culture',
                              K.CONDITION, source=pulse_source)
    x = op(g, 'pulse', 'Incorporate EdU into nascent genomic DNA during the labeling pulse',
           S.CHEMICAL_CONVERSION, x,
           pop('nascent EdU-bearing DNA, unlabelled DNA and other cellular material'),
           '10 µM EdU', K.MOLECULAR, R.STRUCTURAL,
           extra_inputs=((pulse_condition, R.CONDITION),))
    x = cleanup(g, 'harvest_pulse', 'Rapidly harvest the pulse-labeled cells and wash with ice-cold PBS',
                x, x.state)
    g.declare_reviewed_scope(('edu_pulse_condition', 'harvest_pulse_condition', 'harvest_pulse_step'), pulse_source)
    fixation=g.input('fix_programme','Source fixation15min',K.CONDITION)
    x=op(g,'fix','Source1%formaldehyde15min',S.CROSS_LINKING,x,pop('sourcecrosslinkedchromatin withEdU-bearingDNA and othermaterial'),'Actual source formaldehyde contribution1percent',K.MOLECULAR,R.STRUCTURAL,extra_inputs=((fixation,R.CONDITION),))
    quenching=g.input('quench_programme','Source quench5min',K.CONDITION)
    x=op(g,'quench','Source250mMglycine5min',S.QUENCHING,x,x.state,'Actual source glycine contribution250mM',K.MOLECULAR,R.STRUCTURAL,extra_inputs=((quenching,R.CONDITION),))
    x=cleanup(g,'fixed_wash','Source3PBSwashes',x,x.state)
    x=op(g,'permeabilize','Source0.25%Triton/PBS30minRT',S.PERMEABILIZATION,x,x.state,'0.25% Triton X-100 in PBS for 30 min at room temperature')
    bsa=g.input('bsa','Actual BSA protein contribution in source0.5percentBSA/PBS wash; residual carryover unassigned',K.MOLECULAR)
    x=cleanup(g,'bsa_wash','Source0.5%BSA/PBSwash/PBSresuspension',x,x.state,supplies=((bsa,R.STRUCTURAL),))
    tag=g.input('click_tag','Actual source biotinTEGazide first addition100uM; chemical tag, not sequencing identifier',K.MOLECULAR)
    reductant=g.input('click_ascorbate','Actual source sodiumascorbate second addition10mM',K.MOLECULAR)
    copper=g.input('click_copper','Actual source CuSO4 third addition2mM',K.MOLECULAR)
    clicktime=g.input('click_programme','Source1hroomtemperature incubation after ordered additions',K.CONDITION)
    clicked=g.product('click_product','Source clicked preparation and reaction remnants',K.MOLECULAR,state=pop('covalentlyclickedbiotin-EdUDNA and unclicked/unlabelledDNA/proteins/RNA/reagents'))
    g.react('click','Source ordered biotinTEGazide→ascorbate→CuSO4 additions,1hRT; no premix assumed',S.CHEMICAL_CONVERSION,((x,R.TEMPLATE),(tag,R.STRUCTURAL),(reductant,R.STRUCTURAL),(copper,R.STRUCTURAL),(clicktime,R.CONDITION)),(clicked,));x=clicked
    x=cleanup(g,'click_wash','Source3PBSwashes afterclick',x,x.state)
    x = op(g, 'lysis', 'Lyse cells in SDS buffer on ice', S.EXTRACTION, x,
           pop('released crosslinked chromatin containing clicked EdU–biotin DNA, RNA and other cell material'),
           '1% SDS, 10 mM EDTA and 50 mM Tris-HCl pH 8.1 on ice for 10 min')
    dilution = g.input('dilution_buffer', 'Ten lysis-buffer volumes of 1% Triton X-100, '
                       '2 mM EDTA, 150 mM NaCl, 20 mM Tris-HCl pH 8.1 and 3 mM CaCl₂', K.CONDITION)
    diluted = g.product('diluted_lysate', 'Diluted whole lysate', K.MOLECULAR, state=x.state)
    g.react('dilute_lysate', 'Add dilution buffer and mix', S.GENERIC,
            ((x, R.TEMPLATE), (dilution, R.CONDITION)), (diluted,), changes_molecule=False)
    x = op(g, 'sonicate', 'Sonicate the diluted lysate before MNase digestion', S.FRAGMENTATION,
           diluted, pop('sonicated crosslinked chromatin with unresolved fragment ends and lengths'),
           'Branson sonifier at 30% power, 2.5 s on and 5 s off, for 40 s total on time')
    x=op(g,'mnase','Source37C5minprewarm thenMNase; dose/time titratedto di-/trinucleosomes',S.DIGESTION,x,pop('MNasefragmented protein-associatedbiotinDNA plusunlabelledDNA,cleavageremnants/RNA/proteins'),'sourceMNase',K.CATALYST,R.CATALYST)
    sds = g.input('stop_sds', 'SDS added to 0.9% final concentration', K.CONDITION)
    pk = g.input('stop_pk', 'Proteinase K for crosslink reversal and proteolysis', K.CATALYST)
    stopped = op(g, 'quench_mnase', 'Stop MNase with EGTA, SDS and proteinase K',
                 S.QUENCHING, x, x.state, 'EGTA to 2 mM final concentration',
                 extra_inputs=((sds, R.CONDITION), (pk, R.CATALYST)))
    x = op(g, 'stop', 'Reverse crosslinks and degrade protein in the stopped digest',
           S.DEPROTEINIZATION, stopped,
           pop('DNA carrying clicked EdU–biotin with peptides, RNA and other remnants'),
           'Incubate the stopped digest at 65 °C for 12 hours', K.CONDITION, R.CONDITION)
    x=cleanup(g,'organic_one','FirstsourcePCIextraction/aqueousrecovery',x,x.state)
    x=op(g,'rnase','SourceaqueousphaseRNaseA37C30min;RNAfragmentspersist',S.DIGESTION,x,pop('biotinDNA/unlabelledDNA,RNAcleavagefragments/otherremnants'),'sourceRNaseA',K.CATALYST,R.CATALYST)
    x=cleanup(g,'organic_two','SecondsourcePCIextraction',x,x.state)
    input_dna = recovered_mnase_dna(
        'Representative duplex from the recovered total DNA',
        'This population contains EdU-labelled and unlabelled molecules.',
    )
    precipitation = ('Source isopropanol, sodium acetate and glycogen precipitation, '
                     'then centrifugation, ethanol wash and TE resuspension.')
    x=cleanup(g,'precipitate','Recover the total MNase-fragmented DNA',x,input_dna,
              conditions=precipitation)
    inp=g.product('input_aliquot','Source savedinputDNAaliquot beforestreptavidin',K.MOLECULAR,state=x.state);capture=g.product('capture_input','RemainingDNAforcapture',K.MOLECULAR,state=x.state)
    g.react('input_split','Source reservesinputaliquotbeforebiotinpull-down',S.SPLIT,((x,R.TEMPLATE),),(inp,capture))
    beads=g.input('beads','SourceM-280streptavidinDynabeads perhistoricalmanufacturerprotocol',K.SELECTION)
    bound=g.product('bound','SourcecapturedbiotinDNAcomplex pluspossiblebackground',K.MOLECULAR,state=capture.state);other=g.product('capture_other','Nonselectedcapturefraction',K.MOLECULAR,state=pop('unboundDNA/reagents; exactdispositionunreviewed'))
    g.react('capture','SourcebiotinDNApull-down',S.AFFINITY_CAPTURE,((capture,R.TEMPLATE),(beads,R.SELECTION)),(bound,other));g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Source exact flowthroughdispositionunreviewed.'))
    x=cleanup(g,'bound_wash','Sourcestreptavidinbeadwashes',bound,bound.state)
    x=op(g,'release','Sourcebeadsin0.1xTE/1%SDS/PK20µg/ml65C15min; no covalentbiotin-cleavingchemistryinferred',S.DEPROTEINIZATION,x,pop('sourceworkupDNA and bead/proteinpeptide/remnantmixture; exactaffinity dissociationunassembled'),'sourceproteinaseK',K.CATALYST,R.CATALYST)
    x=cleanup(g,'release_organic','SourcePCIextractionafterPK/SDSbeadincubation',x,x.state)
    enriched_dna = recovered_mnase_dna(
        'Representative duplex from the recovered streptavidin-enriched DNA',
        'The retained population is enriched for the clicked EdU–biotin adduct.',
    )
    x=cleanup(g,'release_precip','Recover the streptavidin-enriched DNA',x,enriched_dna,
              conditions=precipitation)
    reviewed = list(REVIEWED_SCOPE)
    for branch,current in (('input',inp),('output',x)):
        insert = Construct([Segment('MNase fragment duplex; sequence and length unassigned',
                                    'N' * 12, placeholder=True, note='Schematic width')])
        repaired = op(g, branch+'_end_repair', 'INFERRED reference — polish the MNase fragment ends',
                      S.END_REPAIR, current, Scene.duplex(list(insert), label='Selected blunt duplex', mod5='p'),
                      'Legacy PE end-repair enzymes', K.CATALYST, R.CATALYST)
        repair_extract = cleanup(
            g, branch + '_repair_extract', 'INFERRED reference — extract the end-repair mixture with phenol/chloroform',
            repaired, repaired.state)
        repair_clean = cleanup(
            g, branch + '_repair_s300', 'INFERRED reference — recover repaired DNA by S-300',
            repair_extract, repair_extract.state)
        repair_concentrated = cleanup(
            g, branch + '_repair_concentrate',
            'INFERRED reference — reduce the repaired DNA eluate volume by SpeedVac',
            repair_clean, repair_clean.state)
        tailed = op(g, branch+'_a_tail', 'INFERRED reference — add opposite 3′ dA overhangs',
                    S.TAILING, repair_concentrated,
                    dA_tailed_scene(repair_and_dA_tail(insert, inferred=True),
                                    label='Selected ligation-ready legacy PE duplex'),
                    'Legacy PE Klenow exo-minus A-tailing', K.CATALYST, R.CATALYST)
        tail_extract = cleanup(
            g, branch + '_tail_extract', 'INFERRED reference — extract the dA-tailing mixture with phenol/chloroform',
            tailed, tailed.state)
        tail_clean = cleanup(
            g, branch + '_tail_s300', 'INFERRED reference — recover dA-tailed DNA by S-300',
            tail_extract, tail_extract.state)
        tail_concentrated = cleanup(
            g, branch + '_tail_concentrate',
            'INFERRED reference — reduce the A-tailed DNA eluate volume by SpeedVac',
            tail_clean, tail_clean.state)
        g.declare_reviewed_scope(
            tuple(workup.id + suffix
                  for workup in (repair_extract, repair_clean, repair_concentrated,
                                 tail_extract, tail_clean, tail_concentrated)
                  for suffix in ('_condition', '_step')),
            HENIKOFF_PCR + '; related author procedure Teves et al. 2012 §§3.4–3.5 '
                          'corroborates placement in the modified Solexa reference.')
        geometry = reported_adapter_end(
            'Legacy Illumina PE adapter', kind='cohesive', polarity='3-prime', terminal_sequence='T',
            substrate_scenes=(tail_concentrated.state,), inferred=True,
            statement='The cited PE-930-1001 workflow uses complementary one-base 3′ dA/dT overhangs. '
                      'This is a guide-scoped reference. The full study-specific adapter remains open.')
        g.declare_reviewed_scope(
            (branch+'_end_repair', branch+'_end_repair_stock', branch+'_a_tail', branch+'_a_tail_stock'),
            PE_GUIDE)
        adapter = g.input('kit_'+branch, 'Legacy Illumina PE adapter stock with reference 3′ dT',
                          K.ADAPTER, state=geometry.scenes[0], inferred=True, source=PE_GUIDE)
        ligase = g.input(branch+'_library_ligase', 'Library adapter ligase; study stock unassigned', K.CATALYST)
        adapted = g.product(branch+'_adapted', 'Representative adapter-ligated DNA', K.MOLECULAR,
                            state=inferred_adapter_interval(), inferred=True,
                            source='Local legacy PE interval from the cited Henikoff 2011 route and Illumina oligo document v00.')
        ligation_id = 'library_'+branch+'_prep'
        g.react(ligation_id, 'INFERRED reference — ligate legacy PE adapters', S.LIGATION,
                ((tail_concentrated,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST)),(adapted,),
                geometry=geometry, source=PE_GUIDE)
        clean = cleanup(g, branch+'_post_ligation', 'INFERRED reference — AMPure recovery after ligation removes excess adapter',
                        adapted, adapted.state)
        primer = Construct([Segment('PE PCR Primer 1.0', TRUSEQ_P5_FULL, inferred=True)],
                           name='Legacy Illumina PE PCR Primer 1.0')
        fwd = g.input(branch+'_forward', 'Compatible legacy PE forward primer reference',
                      K.OLIGO, state=primer, inferred=True,
                      source='Illumina Adapter Sequences 1000000002694 v00, Paired End DNA')
        rev = g.input(branch+'_reverse', 'Legacy reverse primer; study order unassigned', K.OLIGO)
        pol = g.input(branch+'_polymerase', 'Library PCR polymerase; study stock unassigned', K.CATALYST)
        amplicon = Scene.duplex(
            [clean.state.strands['local legacy PE interval'].segs[0],
             Segment('Copied MNase fragment and opposite end', 'X' * 24, placeholder=True)],
            label='INFERRED — amplified reference duplex at the legacy adapter boundary',
        )
        amplicon.note('top', 'The study-specific opposite adapter, exact primers and cycles remain open. '
                     'The recovered view shows one amplified class. Original-template recovery is unassigned.')
        mixture_after_pcr = deepcopy(amplicon)
        original = clean.state.strands['local legacy PE interval']
        mixture_after_pcr.strand('original template', original.segs,
                                 label='Co-present original template interval; full duplex unassigned')
        amplified = g.product(branch+'_amplified', 'Reference PCR mixture with copied and original DNA',
                               K.MOLECULAR, state=mixture_after_pcr, inferred=True, source=HENIKOFF_PCR)
        pcr_id = branch+'_library_pcr'
        pcr_conditions = g.input(
            branch+'_library_pcr_conditions',
            'Reference Henikoff PCR: 60 °C extension and 10–25 µL reactions. '
            'The selected MINCE-seq programme and volume remain unassigned.',
            K.CONDITION, inferred=True, source=HENIKOFF_PCR)
        g.declare_reviewed_scope((pcr_conditions.id,), HENIKOFF_PCR)
        g.react(pcr_id, 'INFERRED reference — amplify the adapter-ligated preparation', S.PCR,
                ((clean,R.TEMPLATE),(fwd,R.STRUCTURAL),(rev,R.STRUCTURAL),(pol,R.CATALYST),
                 (pcr_conditions,R.CONDITION)),(amplified,), source=HENIKOFF_PCR,
                geometry=StrandPCRGeometry(
                    clean.state, (
                        PCRStrandContact('local complementary PE window', fwd.id, primer, len(TRUSEQ_READ1)),
                    ), "The vendor PE1 order pairs to the local complementary PE interval carried through "
                       "the reference ligation cleanup. Neither primer is assigned to the native retained "
                       "MINCE fragment by the defining paper or its Sequencing supplement.",
                ))
        cleaned = cleanup(g, branch+'_post_pcr', 'INFERRED reference — AMPure recovery after PCR removes excess primers',
                          amplified, amplicon)
        library = g.product('library_'+branch, 'Source '+branch+' sequencing library',
                            K.LIBRARY,state=cleaned.state,inferred=True,source=SOURCE)
        finish = branch+'_library_ready'
        g.react(finish, 'Retain the preparation for sequencing', S.GENERIC,
                ((cleaned,R.TEMPLATE),),(library,),changes_molecule=False)
        reviewed.extend((adapter.id, ligase.id, ligation_id, fwd.id, rev.id, pol.id, finish, library.id))
        g.declare_reviewed_scope((pcr_id,), MINCE_LIBRARY_SCOPE + ' Reference PE PCR only.')
        for workup in (clean,cleaned):
            reviewed.extend((workup.id+'_condition',workup.id+'_step'))
        sequencing_source = 'Published MINCE-seq Supplementary Information, Sequencing'
        clustered = g.product(branch+'_hiseq_clusters', 'Recovered '+branch+' library submitted for HiSeq 2500 cluster generation',
                              K.LIBRARY, state=library.state, inferred=True, source=sequencing_source)
        sequencer = g.input(branch + '_hiseq_2500', 'Illumina HiSeq 2500',
                            K.CONDITION, source=sequencing_source)
        g.react(branch+'_cluster', 'Submit the recovered '+branch+' library for cluster generation',
                S.GENERIC, ((library, R.TEMPLATE), (sequencer, R.CONDITION)), (clustered,),
                changes_molecule=False, source=sequencing_source,
                reason='The source reports cluster generation. Individual cluster chemistry remains unassigned.')
        g.declare_reviewed_scope((sequencer.id, branch+'_cluster', clustered.id), sequencing_source)
        g.sequence(clustered, SequencingPlan(
            acquired_roles=('Read 1','Read 2'), read_lengths={'Read 1':25,'Read 2':25},
            limitation=ARCHIVE_NOTE + ' Physical primer landing and index acquisition remain open.'))
    g.declare_reviewed_scope(reviewed, SOURCE)
    g.add_source_item(SourceItem('library_geometry','Exact source-specific library geometry',
                                 'The MINCE Supplementary Information assigns cluster generation and paired-end '
                                 'cycles explicitly. The Results cite Henikoff 2011 for the 25–500 bp library method. '
                                 'Henikoff’s main Experimental Procedures identifies Illumina PE-930-1001 '
                                 'and the deviations used for short fragments, including AMPure cleanup '
                                 'after ligation and PCR. The 2011 SI Experimental Procedures (' + HENIKOFF_SI
                                 + ') and the exact PMC3215028 associated file 1110731108_pnas.201110731SI.pdf '
                                 'remain unavailable. Exact study adapter and primer orders, occupied '
                                 'contacts and index assignments remain open.'))
    return g

def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('BSA wash consumes actual protein contribution',g.steps['bsa_wash_step'].inputs[2].material,'bsa')
    c('Click consumes three actual ordered additions, not a fictitious premix',tuple(i.material for i in g.steps['click'].inputs[1:4]),('click_tag','click_ascorbate','click_copper'))
    c('Proteinase K enters with the MNase stop reagents',
      tuple(i.material for i in g.steps['quench_mnase'].inputs[1:]),
      ('quench_mnase_stock', 'stop_sds', 'stop_pk'))
    c('Proteolysis incubates the stopped digest without a fresh PK addition',
      tuple(i.material for i in g.steps['stop'].inputs),
      ('quench_mnase_product', 'stop_stock'))
    c('Both independent libraries retain the published paired read lengths',
      [plan.read_lengths for plan in g.sequencing.values()],
      [{'Read 1':25,'Read 2':25}]*2)
    c('Sourceinputreservedbeforecapture',g.steps['capture'].inputs[0].material,'capture_input')
    c('Inputandpulldownareseparatesequencinglibraries',set(g.sequencing),{'input_hiseq_clusters','output_hiseq_clusters'})
    c('RNAcleavageprecedessecondphysicalextraction',g.steps['organic_two_step'].inputs[0].material,'rnase_product')
    c('PKdoesnotitselfdisposeofcapturemixture',g.steps['release'].outputs,('release_product',))
    c('Predecessor library detail and study adapter geometry remain required',
      g.publication_problems(), ["authoritative source item 'library_geometry' is not accounted for"])
    c('Privatepreviewhasnofinishedmarker','data-protocol-complete=' not in render_page())
    c.report()
