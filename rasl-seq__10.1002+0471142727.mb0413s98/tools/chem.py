"""RASL-seq associated-author-manuscript basic purified-RNA route, private partial graph."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,revcomp,Scene,Segment,feature
from illumina import P5,P7
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SourceDiscrepancy,SourceClaim,SequencingPlan,Terminal,Disposition,DetailView
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
TITLE='RASL-seq: purified-RNA route'
AUTHORITY='AssociatedauthorMS PMC3325489.1/NIHMS368182, sourceplanning45–47/materials63–85/basicprotocol95–197. Oneoriginal; source-qualified historicalprotocol, notfinalpublished-body equivalence orabsenceaudit.'
INDEX_ARM='TAGCTGATGCTACGACCACAGG'
INDEX_READ_PRIMER=revcomp(INDEX_ARM)
COLUMN_SOURCE = ('Associated RASL-seq Basic Protocol step 22 and MACHEREY-NAGEL '
                 'NucleoSpin Extract II January 2011 Rev. 11, §§2.3 and 5.')

def seq(name):return {'p5':P5[:23],'barcode':P7[:-2]+'N'*7+INDEX_ARM,'oligodt':'T'*25,'index_read':INDEX_ARM}[name]

def inventory(name):
    sc=Scene()
    parts=[Segment(name,seq(name))]if name!='barcode'else[Segment('source_P7_prefix',P7[:-2]),Segment('sample_index','N'*7,placeholder=True,feature=feature('rasl_sample','sample_index','unknown'),note='Source7ntfixedsamplecode;actualmemberunassigned,noUMI'),Segment('source_index_arm',INDEX_ARM)]
    sc.strand(name,parts,label='SourcebiotinylatedoligodT25;biotinpositionunassigned'if name=='oligodt'else'Sourcehistoricalprimer');return sc

def ligated_probe_reference(*, template_retained=False):
    """Regional ligation product inferred from the source probe design."""
    s = Scene()
    s.strand('ligated probes', [
        Segment('P5-derived end', seq('p5'), inferred=True),
        Segment('first target arm', 'N' * 20, placeholder=True, length_bp=20),
        Segment('second target arm', 'N' * 20, placeholder=True, length_bp=20),
        Segment('index primer template', revcomp(INDEX_ARM), inferred=True),
    ], label='INFERRED ligated probe pair')
    s.junction('ligated probes', 'first target arm', 'second target arm', 'Probe junction')
    if template_retained:
        s.anneal('splint RNA', (
            Segment('RNA opposite second target arm', 'N' * 20, placeholder=True, length_bp=20),
            Segment('RNA opposite first target arm', 'N' * 20, placeholder=True, length_bp=20),
        ), to='ligated probes', pair=('RNA opposite first target arm', 'first target arm'),
                 label='Bead-captured RNA splint with adjacent probe contacts')
    return s

def probe_end_inventory():
    """Co-retained probe pair before ligation, arms placed from the source probe design."""
    sc = Scene()
    sc.strand('acceptor', [
        Segment('P5-derived end', seq('p5'), inferred=True),
        Segment('first target arm', 'N' * 20, placeholder=True, length_bp=20,
                note='Source 20-nt target arm; gene-specific bases chosen by the user'),
    ], label='INFERRED — P5-arm probe with its free 3′ end', mod3='OH')
    sc.strand('donor', [
        Segment('second target arm', 'N' * 20, placeholder=True, length_bp=20,
                note='Source 20-nt target arm; gene-specific bases chosen by the user'),
        Segment('index primer template', revcomp(INDEX_ARM), inferred=True),
    ], label='INFERRED — 5′-phosphorylated index-arm probe', mod5='P')
    return sc


def ligation_ready():
    """Adjacent probe ends on the RNA splint with the two joining ends marked."""
    scene = adjacent_probe_contacts()
    scene.ligation_end('acceptor', 'first target arm', kind='splinted', polarity='3-prime',
                       owner='substrate', text='P5-arm probe 3′ OH')
    scene.ligation_end('donor', 'second target arm', kind='splinted', polarity='5-prime',
                       owner='adapter', text='index-arm probe 5′ phosphate')
    return scene


def adjacent_probe_contacts():
    scene = Scene()
    scene.strand('RNA', (
        Segment('RNA opposite second target arm', 'N' * 20, placeholder=True, length_bp=20),
        Segment('RNA opposite first target arm', 'N' * 20, placeholder=True, length_bp=20),
    ), label='Local target RNA interval')
    scene.anneal('acceptor', (
        Segment('P5-derived end', seq('p5'), inferred=True),
        Segment('first target arm', 'N' * 20, placeholder=True, length_bp=20),
    ), to='RNA', pair=('first target arm', 'RNA opposite first target arm'),
        label='Probe with the free DNA 3′ end', mod3='OH')
    scene.anneal('donor', (
        Segment('second target arm', 'N' * 20, placeholder=True, length_bp=20),
        Segment('index primer template', revcomp(INDEX_ARM), inferred=True),
    ), to='RNA', pair=('second target arm', 'RNA opposite second target arm'),
        label='5′-phosphorylated probe', mod5='P')
    return scene


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance');x=g.input('rna','Sourceapproximately1ugisolatedtotalRNAin20ulwater;chosenbasicroute,cellMELTalternativenotmerged',K.MOLECULAR,primary=True)
    def term(m,why,disp=Disposition.STORED):g.mark_terminal(Terminal(m.id,disp,why))
    def wash(key,label,*,retained='Bead-associated preparation',
             source='Associated PMC3325489 Basic Protocol, steps 8–11 and 14'):
        nonlocal x
        b=g.input(key+'_condition',label,K.CONDITION,source=source)
        y=g.product(key+'_kept',retained,K.MOLECULAR,state=x.state)
        w=g.product(key+'_waste','Separated liquid workup fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(b,R.CONDITION)),(y,w),source=source)
        g.discard(w,'Physical separation leaves exact molecular recovery open.')
        x=y
    cocktail=g.input('binding_cocktail','Source20ul2xbindingcocktailwithprobes5nMeach/biotin(dT)25 100nM/5ulwashedSTVbeads/TrisNaClEDTASDS;literalstocknotassumedfinalconcentrations',K.MOLECULAR)
    probes=g.product('binding_probes','DNAprobe-poolcomponentofonebindingcocktail;two20nttargetarmsperspecificpair,wholeorderingsunassigned;3sideprobe5Pperplanning45',K.OLIGO,chemical_state={'ligation_donor':'5primephosphateonsource3sidetargetprobe;noorientationinferredfromambiguousupstreamterminology'})
    dt=g.product('binding_dt','BiotinylatedoligodT25componentofsamebindingcocktail;biotinattachmentpositionunassigned',K.OLIGO,state=inventory('oligodt'),chemical_state={'biotin_position':'unassigned'})
    beads=g.product('binding_beads','WashedSTVbeadcomponentofsamecocktail;notnewsecondaddition',K.SELECTION);b=g.product('binding_buffer','Buffercomponentofsamecocktail',K.CONDITION)
    g.react('binding_components','Representonecocktailcomponentinventory;notphysicalfractionation',S.GENERIC,((cocktail,R.TEMPLATE),),(probes,dt,beads,b),changes_molecule=False)
    y=g.product('hybridized','SourceRNA/probepairs/oligodT/beadmixture;targetstoichiometryandalloff-targetclassesunassembled',K.MOLECULAR,state=adjacent_probe_contacts());g.react('hybridize','Source65C10minthen45C60minannealing',S.HYBRIDIZATION,((x,R.TEMPLATE),(probes,R.STRUCTURAL),(dt,R.STRUCTURAL),(beads,R.SELECTION),(b,R.CONDITION)),(y,));x=y
    wash('capture_washes','Sourcemagneticstandaspirationsleaveapproximately10ul;5x50ulwashingbufferthen1x50ulligationbuffer')
    template_view = Scene()
    template_view.strand('retained RNA', [Segment('Source target RNA', '[bead-retained RNA]',
                                                  placeholder=True)],
                         label='Poly(A) RNA template retained through the washes')
    template=g.product('retained_rna','Same-tubeRNA/oligodT/beadtemplatecomponent;notphysicalseparation',
                       K.MOLECULAR, state=template_view)
    ret=g.product('retained_probes','Same-tubeco-retainedDNAprobecomponent;notnewfreeprobeaddition',
                  K.OLIGO, state=probe_end_inventory())
    g.react('retained_components','Representretainedligationtemplatesandprobes',S.GENERIC,((x,R.TEMPLATE),),(template,ret),changes_molecule=False)
    ligation_source = 'Associated PMC3325489 Basic Protocol, steps 12–13'
    stock = g.input('ligation_mix', 'One 20 µL aliquot of 1× ligation buffer containing 5 Weiss U T4 DNA ligase',
                    K.MOLECULAR, source=ligation_source)
    lig = g.product('ligase', 'T4 DNA ligase contribution in the same aliquot', K.CATALYST)
    buffer = g.product('ligation_buffer', 'Ligation buffer contribution in the same aliquot',
                       K.CONDITION)
    g.react('ligation_mix_components', 'Identify the two contributions from the same ligation mix',
            S.GENERIC, ((stock,R.TEMPLATE),), (lig,buffer), changes_molecule=False,
            source=ligation_source)
    y = g.product('ligated', 'RNA-templated ligated DNA probes plus RNA, beads and companion molecules',
                  K.MOLECULAR,state=ligated_probe_reference(template_retained=True))
    incubation = g.input('ligation_incubation', 'Resuspend the beads; 37 °C for 60 minutes',
                         K.CONDITION, source=ligation_source)
    g.react('ligate', 'Join the adjacent probes on the RNA splint with T4 DNA ligase',
            S.LIGATION, ((template,R.TEMPLATE),(ret,R.STRUCTURAL),(lig,R.CATALYST),
                         (buffer,R.CONDITION),(incubation,R.CONDITION)), (y,), source=ligation_source,
            geometry=AdapterLigationGeometry.known(
                'splinted', ligation_ready(),
                statement='INFERRED from Strategic Planning (probe design) and Materials: the P5-arm probe '
                          'ends in its 20-nt target arm with a free 3′ OH; the 5′-phosphorylated index-arm '
                          'probe starts with the adjacent 20-nt target arm. The poly(A) RNA pairs both arms '
                          'and holds the two ends at a nick. Target bases are user-designed per gene.'))
    x = y
    wash('ligation_washes','Source3washingbufferwashes')
    water=g.input('resuspend_water','Source30ulwaterresuspension',K.CONDITION);hot=g.product('released','Source65C5minreleaseofDNAprobesfromRNA;completeeluatecompositionunassigned',K.MOLECULAR,state=ligated_probe_reference());g.react('release','Sourcewaterresuspension/65C5min',S.THERMAL_TREATMENT,((x,R.TEMPLATE),(water,R.CONDITION)),(hot,))
    selected=g.product('five_ul','Source5ulsupernatanttransferredaftermagneticstand',K.MOLECULAR,state=hot.state);backup=g.product('backup_plate','Originalplatewithremainingmaterialincludingbeads;approximately25uluntransferredliquidif30ulretained',K.MOLECULAR);g.react('aliquot','Source5ulreleased-probeallocation',S.SPLIT,((hot,R.TEMPLATE),),(selected,backup));term(backup,'Sourceoriginalplatestoredminus20Casbackup');x=selected
    pcrmix=g.input('pcr_mix','Source10ulPCRcocktailAmpliTaqGold.45U/buffer/MgCl2/dNTP/P5.6uM/barcodedprimer.6uM;actualstock/finalconcentrationsnotreinterpreted',K.MOLECULAR)
    p5=g.product('pcr_p5','P5 component of the same PCR cocktail',K.OLIGO,state=inventory('p5'))
    index_state = inventory('barcode')
    index_primer = Construct(index_state.strands['barcode'].segs, name='Source barcoding primer')
    idx=g.product('pcr_barcode','Barcode primer component of the same PCR cocktail',K.OLIGO,
                  state=index_state, chemical_state=index_primer)
    e=g.product('pcr_enzyme','AmpliTaq Gold component of the same PCR cocktail',K.CATALYST)
    b=g.product('pcr_buffer','Buffer/dNTP components of the same PCR cocktail',K.CONDITION)
    g.react('pcr_components','Represent one actual PCR cocktail addition',S.GENERIC,
            ((pcrmix,R.TEMPLATE),),(p5,idx,e,b),changes_molecule=False)
    released_probe = Construct(x.state.strands['ligated probes'].segs,
                               name='Released ligated probe pair')
    first_copy = PrimerExtension(released_probe, index_primer, anneal_nt=len(INDEX_ARM),
                                 statement='The invariant index primer arm contacts the released probe pair.').product()
    p5_primer = Construct(p5.state.strands['p5'].segs, name='Source P5 primer')
    p5_extension = PrimerExtension(
        first_copy, p5_primer, anneal_nt=len(p5_primer),
        statement='The whole P5 primer lands on the complementary copy of the known P5 tail.')
    amplicon = Scene.duplex(first_copy.segments,
                           label='INFERRED — reciprocal copy of the indexed probe DNA')
    y = g.product('pcr_product', 'Indexed DNA amplicons and other PCR classes',
                  K.MOLECULAR, state=amplicon)
    g.react('pcr', 'Amplify the retained probe eluate with the source PCR cocktail', S.PCR,
            ((x,R.TEMPLATE),(p5,R.STRUCTURAL),(idx,R.STRUCTURAL),(e,R.CATALYST),(b,R.CONDITION)),
            (y,), geometry=StrandPCRGeometry(
                x.state,
                (PCRStrandContact('ligated probes', idx.id, index_primer, len(INDEX_ARM)),),
                'The source invariant barcoding-primer 3′ arm can pair to the retained joined probe. '
                'The selected barcode and target arms remain open, and the P5 primer first pairs on the daughter.'))
    x = y
    g.annotate(DetailView(
        'pcr', 'INFERRED — source P5 primer on the first PCR copy',
        'The strand in this view is the same computed first copy carried into the amplified-state diagram.',
        state=p5_extension))
    gel=g.product('gel_sample','Sourceanalyticalgelallocationforselectedcheckedwell;volumeunassigned',K.QC,state=x.state);production=g.product('production','SourcePCRproductionmaterialafteranalyticalallocation',K.MOLECULAR,state=x.state);g.react('gel','Sourcegelcheckforselectedsubsetofwells,notallwells',S.SPLIT,((x,R.TEMPLATE),),(production,gel));term(gel,'Analyticalmaterialnotreturned',Disposition.QC);x=production
    other=g.input('other_wells','ActualotherPCRwellproductsfromsource1to4plates;samplecomposition/amountunassembled',K.MOLECULAR);pooled=g.product('pooled','ActualsourcepooledPCRproducts;selectedwellplusotherwells',K.MOLECULAR,state=x.state);g.react('pool','SourcePCRsamplepool',S.POOL,((x,R.TEMPLATE),(other,R.TEMPLATE)),(pooled,));x=pooled
    wash('column', 'Recover the selected DNA pool after NucleoSpin binding, wash and elution',
         retained='Recovered DNA eluate from the cleanup column', source=COLUMN_SOURCE)
    g.declare_reviewed_scope(('column_condition', 'column'), COLUMN_SOURCE)
    qc_source = 'Associated PMC3325489 protocol, pooling and quantification, line 189'
    q = g.product('qubit', 'Analytical material from the purified pool', K.QC, state=x.state)
    prod = g.product('postqc', 'Production pool retained for sequencing', K.LIBRARY,
                     state=x.state)
    g.react('qubit_split', 'Allocate a separate Qubit aliquot', S.SPLIT,
            ((x, R.TEMPLATE),), (prod, q), changes_molecule=False, source=qc_source)
    fluorometer = g.input('qubit_fluorometer', 'Qubit fluorometer', K.CONDITION,
                          source=qc_source)
    measured = g.product('qubit_assayed', 'Measured analytical aliquot', K.QC, state=q.state)
    estimate = g.product('lane_loading_estimate', 'Sequencer-specific lane loading estimate',
                         K.CONDITION)
    g.react('qubit_measure', 'Quantify the purified pool and estimate lane loading',
            S.GENERIC, ((q, R.TEMPLATE), (fluorometer, R.CONDITION)), (measured, estimate),
            changes_molecule=False, source=qc_source)
    term(measured, 'Measured analytical aliquot remains separate.', Disposition.QC)
    lib = g.product('library', 'Historical RASL-seq pool at lane submission', K.LIBRARY,
                    state=prod.state)
    g.react('identity', 'Submit the retained library using the lane loading estimate', S.GENERIC,
            ((prod, R.TEMPLATE), (estimate, R.CONDITION)), (lib,),
            changes_molecule=False, source=qc_source)
    g.declare_reviewed_scope(('qubit_split', fluorometer.id, 'qubit_measure', 'identity', lib.id), qc_source)
    g.declare_reviewed_scope(('rna', 'binding_cocktail', 'binding_components', 'hybridize',
                             'capture_washes', 'capture_washes_condition', 'retained_components'),
                            'Associated PMC3325489 Materials lines 63–85 and Basic Protocol steps 1 and 6–11.')
    g.declare_reviewed_scope(('ligation_mix', 'ligation_mix_components', 'ligation_incubation', 'ligate'), ligation_source)
    g.declare_reviewed_scope(('ligation_washes', 'ligation_washes_condition', 'resuspend_water',
                             'release', 'aliquot'),
                            'Associated PMC3325489 Basic Protocol, steps 14–18.')
    g.declare_reviewed_scope(('pcr_mix', 'pcr_components', 'pcr', 'gel', 'other_wells', 'pool'),
                            'Associated PMC3325489 Materials line 85 and Basic Protocol steps 19–22.')
    final = Construct(lib.state.strands['top'].segs, name='RASL-seq amplicon')
    g.sequence(lib, SequencingPlan(
        library=final,
        primers=(
            sp.custom('Read 1', 'P5 primer', seq('p5'),
                      'Associated Basic Protocol step 24: sequence 40 nt using the P5 primer'),
            sp.custom('Index 1 (i7)', 'Index primer (reverse complement, inferred)', INDEX_READ_PRIMER,
                      'Associated Basic Protocol step 25; orientation inferred from the amplicon',
                      note='Reverse complement of the printed index primer sequence'),
        ),
        acquired_roles=('Read 1', 'Index 1 (i7)'),
        read_lengths={'Read 1': 40},
        read_uses={'Read 1': 'include', 'Index 1 (i7)': 'extract'},
        limitation='The source reads 40 nt from the P5 primer, strips the product and re-primes for the '
                   'seven-base code. The index cycle count is not stated. Standard HiSeq 2000 '
                   'stripping and re-priming follow the Illumina manual of the period.',
    ))
    g.annotate(SourceDiscrepancy(
        'library', 'Index sequencing primer orientation',
        (SourceClaim('Associated PMC3325489 Materials, PCR primers',
                     'Prints the index primer sequence as 5′-TAGCTGATGCTACGACCACAGG-3′, the 3′ arm of the '
                     'bar-coding primer.'),
         SourceClaim('Associated PMC3325489 Basic Protocol step 25 and Figure 1 legend',
                     'Primes the flow cell with the index primer to sequence the bar-code region.')),
        'The drawn index read starts from the reverse complement, 5′-' + revcomp(INDEX_ARM) + '-3′, '
        'which anneals to the strand retained for Read 1 and extends into the seven-base code.',
        'In the 114-base amplicon the printed sequence lies between the code and the target arms. '
        'An oligo with the printed sequence would extend into the target arms rather than the code.',
        'The source does not print the index sequencing primer separately. The name may refer to '
        'the primer site rather than the oligo; the actual stock remains unassigned.'))
    g.add_source_item(SourceItem('selected',AUTHORITY,'Actualtarget-specificprobeDNAandRNA-splintedligationgeometryunassembled;noabsenceclaim.'))
    g.cover_source_item(SourceCoverage('selected', 'modelled', 'ligate',
        'Planning (probe design), Materials, Basic Protocol steps 6–25 and Figure 1 reread on 2026-12-20. '
        'The probe arms, 5′ phosphate, RNA-splinted nick, PCR primers and 114-base amplicon are modelled. '
        'Gene-specific 20-nt target arms are designed by the user and stay variable.'))
    return g

PAGE_FILE = 'rasl-seq.html'


def render_page():
    from chemdraw import MolecularState, Workflow, workflow_from_protocol_graph, workflow_panel
    from page import head
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, render_annotations

    graph = protocol_graph().require_publishable()
    retained = Workflow(MolecularState(
        'Polyadenylated RNA with adjacent DNA probes',
        tuple(graph.materials['capture_washes_kept'].state.rows())), track_graph=False)
    for key, action, caption in (
        ('ligated', 'Join the adjacent DNA probes on their RNA splint',
         'The phosphorylated probe contributes one side of the DNA junction. '
         'The two 20-base target arms are shown as variable regions.'),
        ('released', 'Release the joined probe DNA',
         'Heating separates the DNA from the RNA template. The selected supernatant '
         'carries the probe junction into PCR.'),
        ('library', 'Add the sample code and amplify the probe pair',
         'The indexed primer copies the released DNA. The opposite copy carries the same '
         'two target arms, and the seven-base sample code lies outside the 40-base probe interval.'),
    ):
        state = graph.materials[key].state
        retained.react(action, state.rows(), name=action, note=caption)
    readout = SequencingReadout(
        'library',
        caption='INFERRED — 114-base RASL-seq amplicon with the P5 and index read primers',
        note='Read 1 starts from the P5 primer and covers the 40 bases of the two joined target arms, '
             'which identify the probe pair and thus the transcript. The index read starts from the '
             'inferred reverse complement of the printed index primer and reads the seven-base sample '
             'code. Target-arm bases differ for every probe pair and are shown as variable.')
    return '\n'.join((
        head(TITLE), f'<main class="wrap" data-protocol-complete="true"><h1>{TITLE}</h1>',
        '<p>RASL-seq uses polyadenylated RNA to bring two DNA probes together. '
        'Sequencing counts the resulting DNA probe pairs to measure selected transcripts.</p>',
        '<p><a href="01_chem.html">Research notes</a> · <a href="#sequencing-readout">Sequencing readout</a></p>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From the RNA-splinted probes to the indexed DNA library</h2>',
        workflow_panel(retained),
        '<details><summary>Full probe capture, library pooling and quality check</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Primer sites on the released DNA and its first copy</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        readout.render(graph),
        '</main>',
    ))


def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('WholehistoricalP5',seq('p5'),'AATGATACGGCGACCACCGAGAT')
    c('Wholehistoricalbarcodeprimer',seq('barcode'),'CAAGCAGAAGACGGCATACGAGNNNNNNNTAGCTGATGCTACGACCACAGG')
    c('Wholeindexarm',seq('index_read'),'TAGCTGATGCTACGACCACAGG')
    c('Biotinpositionnotinvented',g.materials['binding_dt'].chemical_state['biotin_position'],'unassigned')
    c('Ligateusesretainednotnewprobe',[(i.material,i.role)for i in g.steps['ligate'].inputs if i.role==R.STRUCTURAL],[('retained_probes',R.STRUCTURAL)])
    c('KnownDNAprobe5Pdrawn',probe_end_inventory().strands['donor'].mod5,'P')
    c('Originalplatestockkept',g.terminals['backup_plate'].disposition,Disposition.STORED)
    selected = g.materials['library'].state.strands['top'].segs
    c('Sample code and both target probe arms survive amplification',
      (tuple(part.feature.id for part in selected if part.feature),
       sorted(len(part) for part in selected if 'target arm' in part.name)),
      (('rasl_sample',), [20, 20]))
    c('SamebulkprimersenterPCR',[(i.material,i.role)for i in g.steps['pcr'].inputs if i.role==R.STRUCTURAL],[('pcr_p5',R.STRUCTURAL),('pcr_barcode',R.STRUCTURAL)])
    c('NoRToperationinvented',any(s.kind==S.REVERSE_TRANSCRIPTION for s in g.steps.values()),False)
    c('PoolincludesotherphysicalDNA',len([i for i in g.steps['pool'].inputs if i.role==R.TEMPLATE]),2)
    c('Qubitmaterialnotreturned',g.terminals['qubit_assayed'].disposition,Disposition.QC)
    from checks import Source,have
    from storage import sources_root
    source=Source(sources_root()/'rasl-seq__10.1002+0471142727.mb0413s98'/'0471142727.mb0413s98_PMC3325489.xml.txt','https://pmc-oa-opendata.s3.amazonaws.com/PMC3325489.1/PMC3325489.1.xml via tools/get_sources.py; materials85')
    if have(c,source):
        import re
        normalized=re.sub('[^ACGTNX]','',source.path.read_text().upper()).replace('X','N')
        for name in ('p5','barcode','index_read'):c('Whole'+name+'againstselectedoriginal',seq(name)in normalized,True)
    c('Step 21 amplicon length follows from the source primers and probe arms',len(g.sequencing['library'].library),114)
    c.report()
if __name__=='__main__':selftest()
