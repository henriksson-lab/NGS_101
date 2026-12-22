from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (MolecularState, Scene, Segment, Workflow, feature, revcomp,
                      panel, workflow_from_protocol_graph, workflow_panel)
from protocol_model import role
from protocol_graph import (DepositedReadLayout,SourceCoverage,SourceDiscrepancy,SourceClaim,AnnotationSlot,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition)
import seqprimers as sp
from chemdraw import Construct, complement_segments

def unknown_scene(label):
    sc = Scene()
    sc.strand('unassembled', [role(label)])
    return sc

def add(g,key,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):
    return (g.input(key,label,kind,**kw),role)
def condition(g,key,label):return add(g,key,label,K.CONDITION,R.CONDITION)
def opaque(g,key,label,x,ins=(),kind=S.MAGIC,*,state=None):
    y=g.product(key+'_product',label+'; whole molecular identities unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source-positive operation; whole kit composition, substrate context or product geometry unassembled, not publication absence.'} if kind==S.MAGIC else {}
    g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(ins),(y,),**kw);return y
def cleanup(g,key,label,x,*,state=None):
    y=g.product(key+'_kept','Source retained preparation; recovery/carryover unassigned',K.MOLECULAR,state=state);w=g.product(key+'_removed','Source workup fraction',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),condition(g,key+'_condition',label)),(y,w));g.discard(w,'Physical workup, not perfect molecular selectivity.');return y
def aliquot(g,key,label,x,remainder_label='Untransferred source stock; later fate unassigned'):
    y=g.product(key+'_chosen',label,K.MOLECULAR,state=x.state);r=g.product(key+'_remainder',remainder_label,K.MOLECULAR,state=x.state)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder_label));return y
def qc(g,key,label,x):
    a=g.product(key+'_analytical',label,K.MOLECULAR);k=g.product(key+'_kept','Retained production stock',K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(a,k));g.mark_terminal(Terminal(a.id,Disposition.QC,'Analytical aliquot not returned; amount unassigned.'));return k
from illumina import P5,P7_RC,TRUSEQ_READ2
PAGE_FILE = 'rock-and-roi.html'
V2 = 'https://doi.org/10.17504/protocols.io.rm7vzjyb5lx1/v2'
ARCHIVE = DepositedReadLayout('SRR28839350', (('Read 1', 60), ('Read 2', 62)),
                              'https://www.ncbi.nlm.nih.gov/sra/SRR28839350')
TITLE='RoCK and ROI: colon Pdgfra library'
AUTHORITY='PublishedPMC12695968 main288–352 and SI1Table11p41 original modified oligos. Cited protocols.io v2, sections 3, 10–42, 46–49 and 67–68. Cited BD 210966 Rev. 1.0 (July 2018) and 23-21711-00 (July 2019) checked for their delegated operations.'
SPLINT_SUFFIX='CATACCTACTACGCATA'
EGFP_CAPTURE_TEMPLATE='CATGGTCCTGCTGGAGTTCGTGACC'
TSO_END=revcomp(SPLINT_SUFFIX)
T_PRIMER='ACAGGAAACTCATGGTGCGT'
INDEX_PRIMER=P5+'TCTTTCCCTACAC'+T_PRIMER
SEQ_PRIMER='ACACTCTTTCCCTACAC'+T_PRIMER
ROI=TRUSEQ_READ2[11:]+'GGCAACTACAAG'
SOURCE_ORDERINGS={'splint':'/5Phos/'+EGFP_CAPTURE_TEMPLATE+SPLINT_SUFFIX,'polyA':'/5Phos/'+'A'*18,'tso_protection':'/5Phos/'+SPLINT_SUFFIX,'Tprimer':T_PRIMER,'index':INDEX_PRIMER,'customRead1':SEQ_PRIMER,'eGFP_ROI':ROI}
def strand(seq,name='oligo',mod5=''):
    sc=Scene();sc.strand(name,[Segment(name,seq)],mod5=mod5);return sc
def splint_scene(*, extended=False, stripped=False):
    # The source supplies the annealing footprint and target sequence. The
    # remainder of the tethered bead oligo varies or remains outside this view.
    bead_end = Segment('native TSO suffix', TSO_END)
    capture = Segment('extended eGFP capture sequence',
                      revcomp(EGFP_CAPTURE_TEMPLATE), inferred=True)
    parts = [role('bead-linked upstream oligo'), bead_end]
    if extended:
        parts.append(capture)

    scene = Scene()
    scene.strand('bead', parts, label='Selected bead-linked TSO')
    if extended:
        scene.junction('bead', bead_end.name, capture.name, 'T4 extension boundary')
    if stripped:
        scene.strand('degraded', [role('soluble splint degradation products')],
                     label='Selected soluble product class')
    else:
        source_target = Segment('published eGFP splint template', EGFP_CAPTURE_TEMPLATE)
        source_footprint = Segment('published TSO-complementary suffix', SPLINT_SUFFIX)
        scene.anneal('splint', (source_target, source_footprint), to='bead',
                     pair=(source_footprint.name, bead_end.name),
                     unpaired=() if extended else (source_target.name,), mod5='P',
                     label='Published 5′-phosphorylated splint')
    return scene



ROI_SITE = 'GGCAACTACAAG'
ROI_TAIL = TRUSEQ_READ2[11:]
SHARED_INDEX = feature('rock_roi_common_sample_index', 'sample_index', 'unknown',
                       note='The selected WTA and RoCK library contributions use the same reported 8-base index.')
UPSTREAM = (Segment('T primer tract of the bead universal region', T_PRIMER, 'r1', inferred=True),
            Segment('Bead-linked cell label and UMI (bases not printed)', 'N' * 24, 'cbc', placeholder=True, inferred=True))
TSO_SEG = Segment('native TSO suffix', TSO_END)
MRNA = (Segment('eGFP mRNA ROI site (T shown for U)', ROI_SITE),
        Segment('eGFP mRNA between ROI and capture site', 'N' * 10, placeholder=True),
        Segment('eGFP mRNA capture site (T shown for U)', EGFP_CAPTURE_TEMPLATE))
CDNA = complement_segments(MRNA)          # 5'->3': capture complement, between, ROI complement
CAPTURE = CDNA[0]
TAIL_SEG = Segment('ROI primer Read 2 tail', ROI_TAIL, 'r2', inferred=True)
ROI_SEG = Segment('ROI primer eGFP site', ROI_SITE, inferred=True)


def mrna_strand():
    return [Segment(m.name, m.top, m.tag, m.placeholder) for m in MRNA]


def bead_capture_scene(*, rna=True, cdna=False, roi=False, extended=False):
    bead = [*UPSTREAM, TSO_SEG, *(CDNA if cdna else CDNA[:1])]
    sc = Scene()
    sc.strand('bead', bead, label='Bead-linked TSO oligo with the new eGFP capture sequence')
    if rna:
        m = mrna_strand()
        first = CDNA[-1] if cdna else CDNA[0]
        sc.anneal('mRNA', m, to='bead', pair=(m[0].name if cdna else m[-1].name, first.name), label='eGFP mRNA')
    if roi:
        sc.anneal('ROI primer', [TAIL_SEG, ROI_SEG], to='bead', pair=(ROI_SEG.name, CDNA[-1].name),
                  unpaired=(TAIL_SEG.name,), label='ROI primer')
    return sc


def copy_strand_segments():
    """5'->3' ROI-primer extension product: tail, ROI site, cDNA complement, bead-oligo copy."""
    return [TAIL_SEG, ROI_SEG, *complement_segments(CDNA[:-1]), *complement_segments((*UPSTREAM, TSO_SEG))]


def bead_extended_scene():
    sc = Scene()
    sc.strand('bead', [*UPSTREAM, TSO_SEG, *CDNA], label='Bead-linked first-strand cDNA')
    copy = copy_strand_segments()
    sc.anneal('RPE copy', copy, to='bead', pair=(copy[-1].name, UPSTREAM[0].name), label='ROI primer extension product',
              unpaired=(TAIL_SEG.name,))
    return sc


def copy_scene():
    sc = Scene()
    sc.strand('copy', copy_strand_segments(), label='Released ROI primer extension product')
    return sc


def top_segments():
    """Library-orientation top strand between the T primer tract and the ROI Read 2 tail."""
    return [*UPSTREAM, TSO_SEG, *CDNA[:-1], Segment('ROI site (library orientation)', revcomp(ROI_SITE), inferred=True)]


def primary_scene():
    return Scene.duplex([*top_segments(), Segment('ROI tail (library orientation)', revcomp(ROI_TAIL), 'r2', inferred=True)],
                        label='INFERRED primary RoCK amplicon')


def rock_library():
    return Construct((
        Segment('P5', P5, 'p5'), Segment('TruSeq Read 1 tract', 'TCTTTCCCTACAC', 'r1'),
        *top_segments(),
        Segment('Read 2 site', revcomp(TRUSEQ_READ2), 'r2'),
        Segment('Shared sample index', 'N' * 8, 'cbc', placeholder=True, feature=SHARED_INDEX, inferred=True),
        Segment('P7', P7_RC, 'p7')), name='INFERRED RoCK library')


ROCK_LIB = rock_library()


def wta_scene():
    sc = Scene()
    sc.strand('wta', [Segment('WTA library arms (BD primers not printed)', 'N' * 20, placeholder=True),
                      Segment('Shared sample index', 'N' * 8, 'cbc', placeholder=True, feature=SHARED_INDEX)],
              label='WTA fraction (index interval only)')
    return sc


def rock_scene():
    return Scene.duplex(list(ROCK_LIB.segments), label='INFERRED RoCK library')


S_RAW = Scene()
S_RAW.strand('bead', [*UPSTREAM, TSO_SEG], label='Bead-linked TSO oligo (native)')
S_ANN, S_EXT, S_STRIP = splint_scene(), splint_scene(extended=True), splint_scene(extended=True, stripped=True)
S_CAP, S_RT = bead_capture_scene(), bead_capture_scene(cdna=True)
S_CDNA, S_ROI = bead_capture_scene(rna=False, cdna=True), bead_capture_scene(rna=False, cdna=True, roi=True)
S_BEADEXT, S_COPY, S_ROCK, S_WTA = bead_extended_scene(), copy_scene(), rock_scene(), wta_scene()


def render_page():
    from chemdraw import _can_omit_handling, _display_path
    from page import head, info
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph().require_publishable()

    def route(terminal):
        _, path = _display_path(graph, terminal, frozenset())
        omit = {step.id for step, output, spine in path if _can_omit_handling(graph, step, output, spine)}
        return workflow_panel(workflow_from_protocol_graph(graph, terminal, omit_unchanged=omit))

    return assemble_page(graph, [
        head(TITLE), '<main class="wrap" data-protocol-complete="true"><h1>' + TITLE + '</h1>',
        '<p>RoCK and ROI converts the template-switching oligos of BD Rhapsody beads into capture sites for chosen '
        'transcripts. A gene-specific ROI primer then enriches the same cells’ barcoded cDNA during random priming '
        'and extension, and the primary library is indexed twice: as the standard whole-transcriptome library and as a '
        'RoCK library with a custom forward primer. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1038/s41467-025-66248-z">Moro et al., Nat Commun (2025)</a> · '
        f'<a href="{V2}">Detailed protocol v2</a> · <a href="01_rock-and-roi.html">Research notes and source evidence</a></p>',
        info('INFERRED — the bead oligo upstream of the published TSO suffix (cell label and UMI) and the BD library primers '
             'are not printed by BD or the study. They are drawn as placeholders. The P7 side is the standard TruSeq Read 2 '
             'arrangement and the shared sample index is placed in the i7 position.'),
        AnnotationSlot.INTRO,
        '<h2>Modifying the bead capture sequence</h2>', route('selected_modified_beads'),
        '<h2>From captured RNA to the RoCK library pool</h2>', route('submitted_pool'),
        SequencingReadout(
            'submitted_pool', caption='INFERRED — RoCK library (eGFP example)',
            note='Read 1 starts in the bead universal region and reads the bead cell label and UMI. Read 2 starts at the ROI '
                 'primer site and reads the target transcript. The WTA fraction of the pool is read with the same run settings; '
                 'its structure is not drawn.'),
        '</main>',
    ])


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    raw=g.input('raw_beads','Source full vial EnhancedCellCaptureBeadsV2; complete bead-linked upstream barcodes/UMIs/dT/TSO constructs unassembled',K.BIOLOGICAL,primary=True,state=S_RAW)
    tubes=[g.product('bead_tube_'+str(i),'Source500ul bead vial '+str(i+1),K.BIOLOGICAL,state=S_RAW)for i in range(4)]
    g.react('four_vials','Source full bead vial split into four500ul vials processed in parallel',S.SPLIT,((raw,R.TEMPLATE),),tuple(tubes))
    factory_source = 'Published PMC12695968 Polymerase-based bead modification, text line 300'
    g.declare_reviewed_scope(('raw_beads', 'four_vials'), factory_source)
    modified=[]
    for i,x in enumerate(tubes):
        p='v'+str(i)+'_'
        x=cleanup(g,p+'wash','Source WaterBuffer thenTE/TW wash',x,state=S_RAW)
        x = opaque(g, p+'anneal', 'Anneal the capture splints to the selected beads', x, (
            add(g, p+'splint', 'Published 5′ phosphorylated eGFP splint', K.OLIGO,
                state=strand(EGFP_CAPTURE_TEMPLATE+SPLINT_SUFFIX, 'splint', 'P')),
            add(g, p+'pdgfra_splints', 'Pdgfra exon 7 and exon 17 capture splints', K.OLIGO),
            add(g, p+'protect', '5′ phosphorylated A18 protective oligo', K.OLIGO,
                state=strand('A'*18, 'protect', 'P')),
            add(g, p+'nt', 'Source dNTPs present before polymerase addition'),
            condition(g, p+'buffer', 'Preincubation buffer and water with 6 µL of splint/protective-oligo mix'),
        ), S.HYBRIDIZATION, state=S_ANN)
        # Whole bead-bound input/annealed primer is retained; no second splint/primer stock addition.
        x=opaque(g,p+'extend','INFERRED — T4 DNA polymerase extends the selected TSO',x,(add(g,p+'t4','Source 6 µL T4 DNA polymerase, 5 U/µL',K.CATALYST,R.CATALYST),
            condition(g,p+'t4_extension_condition','10 min at room temperature; preincubation stocks retained')),
            S.EXTENSION,state=S_EXT)
        x=opaque(g,p+'inactivate','Source75C10min T4polymerase inactivation',x,(condition(g,p+'thermal_t4','Source75C10min'),),kind=S.QUENCHING,state=S_EXT)
        x=cleanup(g,p+'post_t4_wash','Source WaterBuffer thenTE/TW wash',x,state=S_EXT)
        x=opaque(g,p+'lambda','INFERRED — lambda exonuclease removes the phosphorylated splint',x,(add(g,p+'lambda_stock','Source 21 µL lambda exonuclease, 5000 U/mL',K.CATALYST,R.CATALYST),
            condition(g,p+'lambda_buffer','Source 95 µL buffer, 832 µL water; 37 °C for 30 min')),
            S.DIGESTION,state=S_STRIP)
        x=opaque(g,p+'lambda_stop','Source75C10min lambda inactivation',x,(condition(g,p+'thermal_lambda','Source75C10min'),),kind=S.QUENCHING,state=S_STRIP);x=cleanup(g,p+'storage_wash','Wash and resuspend each tube in 250 µL TE/TW before pooling',x,state=S_STRIP);modified.append(x)
        g.declare_reviewed_scope(tuple(p + key for key in (
            'wash_condition', 'wash', 'splint', 'protect', 'nt', 'buffer', 'anneal',
            't4', 't4_extension_condition', 'extend', 'thermal_t4', 'inactivate',
            'post_t4_wash_condition', 'post_t4_wash', 'lambda_stock', 'lambda_buffer',
            'lambda', 'thermal_lambda', 'lambda_stop',
        )), factory_source + '; corroborating operation order in protocols.io v2, steps 12–43. '
            'The article supplies the selected aliquot values.')
        g.declare_reviewed_scope((p + 'storage_wash_condition', p + 'storage_wash'),
                                 'Cited protocols.io v2, steps 44–49.')
        g.declare_reviewed_scope((p + 'pdgfra_splints',),
                                 'Published PMC12695968, murine colon experiment and Supplementary Fig. 15c.')
    factory_stock = g.product('factory_pooled_stock', 'Pooled modified beads in TE/TW',
                              K.MOLECULAR, state=S_STRIP)
    g.react('factory_pool', 'Pool the four resuspended bead preparations for storage at 4 °C',
            S.POOL, tuple((stock, R.TEMPLATE) for stock in modified), (factory_stock,),
            changes_molecule=False, source='Cited protocols.io v2, steps 46–49.')
    chosen = g.product('selected_modified_beads', 'Modified beads selected for the colon Pdgfra assay',
                       K.MOLECULAR, state=S_STRIP)
    remaining = g.product('factory_remaining_stock', 'Untransferred pooled bead stock', K.MOLECULAR)
    g.react('factory_allocation', 'Select modified beads from the pooled stock for the assay',
            S.SPLIT, ((factory_stock, R.TEMPLATE),), (chosen, remaining), changes_molecule=False)
    g.mark_terminal(Terminal(remaining.id, Disposition.UNRESOLVED, 'Untransferred bead stock'))
    g.declare_reviewed_scope(('factory_pool', 'factory_allocation'),
                             'Cited protocols.io v2, steps 48–49 and 67.1. The amount selected remains open.')
    cells=g.input('cells','Selected murine colon fibroblast and epithelial cell preparation',
                  K.BIOLOGICAL,primary=True)
    g.declare_reviewed_scope(('cells',), 'Published PMC12695968, murine colon preparation and sorting')
    capture_source = ('BD 210966 Rev. 1.0, July 2018, Cell lysis and Performing reverse '
                      'transcription; RoCK and ROI protocols.io v2 step 67.1.')
    x = opaque(g, 'rna_capture', 'Capture lysed cellular RNA on the modified beads',
               cells, ((chosen, R.STRUCTURAL),
                       condition(g, 'modified_bead_loading', 'RoCK-specific 680 µL Sample Buffer')),
               S.BINDING, state=S_CAP)
    captured_rna = g.product('capture_rna_component', 'RNA retained in the same capture preparation', K.MOLECULAR, state=S_CAP)
    bead_primers = g.product('capture_bead_primers', 'Bead-bound priming oligos already present in the capture',
                             K.OLIGO, state=S_CAP)
    g.react('capture_rt_inventory', 'Identify the co-present RNA and bead primer roles',
            S.GENERIC, ((x, R.TEMPLATE),), (captured_rna, bead_primers),
            changes_molecule=False, source=capture_source)
    x = opaque(g, 'capture_rt', 'Reverse-transcribe the captured RNA on its bead',
               captured_rna, ((bead_primers, R.STRUCTURAL),
                              add(g, 'capture_kit', 'Reverse transcriptase in the cited BD cDNA reaction',
                                  K.CATALYST, R.CATALYST)), S.REVERSE_TRANSCRIPTION, state=S_RT)
    x = opaque(g, 'capture_exoi', 'Treat the cDNA-bearing bead suspension with Exonuclease I',
               x, (add(g, 'capture_exoi_enzyme', 'BD Exonuclease I',
                       K.CATALYST, R.CATALYST),), S.DIGESTION, state=S_RT)
    x = cleanup(g, 'capture_exoi_recovery', 'Recover and resuspend the treated beads after the Exonuclease I workup', x, state=S_RT)
    g.declare_reviewed_scope(
        ('rna_capture', 'modified_bead_loading', 'capture_rt_inventory', 'capture_kit', 'capture_rt',
         'capture_exoi_enzyme', 'capture_exoi', 'capture_exoi_recovery_condition', 'capture_exoi_recovery'),
        capture_source + ' Treating the sample with Exonuclease I, p. 6.')
    roi_source = ('Published PMC12695968, Pdgfra experiment and Library Generation Methods; '
                  'RoCK and ROI protocols.io v2 step 67.2, multiple ROI primers.')
    roi_stock = g.input('roi_stock', 'eGFP ROI primer contribution', K.OLIGO,
                        state=strand(ROI, 'roi'), source=roi_source)
    other_roi = g.input('pdgfra_roi_stock', 'Seven Pdgfra ROI primer contributions', K.OLIGO,
                        source=roi_source)
    roi_water = g.input('roi_dilution_water', 'Double-distilled water', K.CONDITION,
                        source=roi_source)
    diluted_roi = g.product('diluted_roi_stock', 'Pooled eGFP and Pdgfra ROI primers',
                            K.OLIGO)
    g.react('dilute_roi_primer', 'Pool and dilute the eight ROI primer contributions',
            S.POOL, ((roi_stock, R.TEMPLATE), (other_roi, R.TEMPLATE), (roi_water, R.CONDITION)),
            (diluted_roi,), changes_molecule=False, source=roi_source)
    a = g.product('roi_four_ul', '4 µL of pooled ROI primers for random priming',
                  K.OLIGO, state=diluted_roi.state)
    r = g.product('roi_six_ul', '6 µL untransferred diluted ROI primer stock',
                  K.OLIGO, state=diluted_roi.state)
    g.react('roi_aliquot', 'Transfer an aliquot of the diluted ROI primer for random priming',
            S.SPLIT, ((diluted_roi, R.TEMPLATE),), (a, r), changes_molecule=False,
            source=roi_source)
    g.mark_terminal(Terminal(r.id, Disposition.UNRESOLVED,
                             'Later fate of the untransferred diluted primer is unassigned.'))
    g.declare_reviewed_scope((roi_stock.id, other_roi.id, roi_water.id,
                              'dilute_roi_primer', 'roi_aliquot'),
                             roi_source)
    rpe_source = ('BD 23-21711-00, July 2019, RPE pp. 10–12 and Purifying RPE product; '
                  'RoCK and ROI protocols.io v2 step 67.2.')
    x = opaque(g, 'rpe_bead_prepare', 'Heat the cDNA beads before replacing their buffer',
               x, (condition(g, 'rpe_preheat_conditions', 'BD pre-priming bead treatment'),),
               S.THERMAL_TREATMENT, state=S_CDNA)
    x = cleanup(g, 'rpe_bead_recover', 'Recover the beads before adding the Random Primer Mix', x, state=S_CDNA)
    resuspended = g.product('rpe_resuspended_beads', 'cDNA beads resuspended in Random Primer Mix', K.MOLECULAR, state=S_CDNA)
    g.react('rpe_randomers', 'Resuspend the cDNA beads in the BD Random Primer Mix', S.GENERIC,
            ((x, R.TEMPLATE), add(g, 'rpe_stock', '174 µL BD Random Primer Mix')),
            (resuspended,), changes_molecule=False, source=rpe_source)
    x = resuspended
    x = opaque(g, 'roi_prime', 'Add the diluted ROI primer to the resuspended beads',
               x, ((a, R.STRUCTURAL),), S.HYBRIDIZATION, state=S_ROI)
    x = opaque(g, 'roi_extend', 'Extend bead-associated random and ROI primers',
               x, (add(g, 'rpe_enzyme', 'BD WTA Extension Enzyme contribution',
                       K.CATALYST, R.CATALYST),
                   add(g, 'rpe_extension_supply', 'Remaining Primer Extension Enzyme Mix constituents')),
               S.EXTENSION, state=S_BEADEXT)
    x = cleanup(g, 'rpe_post_extension_recover', 'Retain the beads after the extension incubation', x, state=S_BEADEXT)
    x = opaque(g, 'rpe_release', 'Release the new primer-extension copies from the beads',
               x, (condition(g, 'rpe_elution_buffer', 'BD Elution Buffer and heat treatment'),),
               S.THERMAL_TREATMENT, state=S_COPY)
    released = g.product('rpe_supernatant', 'Released single-stranded RPE product in the supernatant',
                         K.MOLECULAR, state=S_COPY)
    bead_residue = g.product('rpe_residual_beads', 'Recovered residual BD capture beads', K.MOLECULAR)
    g.react('rpe_transfer', 'Transfer RPE supernatant away from the bead fraction',
            S.SPLIT, ((x, R.TEMPLATE),), (released, bead_residue),
            changes_molecule=False, source=rpe_source)
    g.mark_terminal(Terminal(bead_residue.id, Disposition.STORED, 'Guide retains the residual beads in resuspension buffer.'))
    x = cleanup(g, 'rpe_purify', 'Purify released single-stranded RPE products with the BD bead workup',
                released, state=S_COPY)
    g.declare_reviewed_scope(
        ('rpe_bead_prepare', 'rpe_preheat_conditions', 'rpe_bead_recover', 'rpe_bead_recover_condition',
         'rpe_randomers', 'rpe_stock', 'roi_prime', 'roi_extend', 'rpe_enzyme', 'rpe_extension_supply',
         'rpe_post_extension_recover', 'rpe_post_extension_recover_condition',
         'rpe_release', 'rpe_elution_buffer', 'rpe_transfer', 'rpe_purify', 'rpe_purify_condition'),
        rpe_source)
    primary = primary_scene()
    x=opaque(g,'rpe_pcr','Amplify the released RPE DNA with the added T primer',x,(add(g,'t_primer','Source T primer',K.OLIGO,R.STRUCTURAL,state=strand(T_PRIMER,'Tprimer')),add(g,'rpe_pcr_stock','BD RPE PCR mix with the standard WTA Amplification Primer')),state=primary)
    x = cleanup(g, 'primary_cleanup', 'Recover amplified primary DNA by single-sided bead cleanup',
                x, state=primary)
    # Two actual aliquots from common primarylibrary, not two complete copies of its mass.
    wta=g.product('wta_primary','Selected primarylibrary aliquot for WTAindexPCR; amount unassigned',K.MOLECULAR,state=primary);tso=g.product('tso_primary','Selected primarylibrary aliquot for TSOindexPCR; amount unassigned',K.MOLECULAR,state=primary);rem=g.product('primary_remaining','Untransferred primarylibrary stock',K.MOLECULAR,state=primary)
    g.react('primary_split','Source separateWTA andTSO indexingPCRs from same primarylibrary; allocation amounts unassembled',S.SPLIT,((x,R.TEMPLATE),),(wta,tso,rem));g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Actual allocation unassigned.'))
    sample_index = feature('rock_roi_common_sample_index', 'sample_index', 'unknown',
                           note='The selected WTA and RoCK library contributions use the same reported 8-base index.')
    selected=[]
    for label,part in [('wta',wta),('tso',tso)]:
        ins=[add(g,label+'_index_mix','Source standardBDLibraryReverseprimer/indexPCRstock; full formulation unassembled')]
        if label=='tso':ins.append(add(g,'custom_index_primer','Source5ul100uM customTindexprimer replaces5ulLibraryForwardPrimer',K.OLIGO,R.STRUCTURAL,state=strand(INDEX_PRIMER,'index_primer')))
        else:ins.append(add(g,'wta_forward','Source BDLibraryForwardPrimer, whole ordering unassembled',K.OLIGO))
        index_view = S_ROCK if label == 'tso' else S_WTA
        library_name = 'RoCK' if label == 'tso' else 'WTA'
        part = opaque(g, label+'_index', f'Index the {library_name} aliquot', part, ins,
                      state=index_view)
        part = cleanup(g, label+'_index_supernatant', 'Remove large fragments and retain the supernatant',
                       part, state=index_view)
        part = cleanup(g, label+'_index_recovery', 'Recover the selected indexed DNA from the second beads',
                       part, state=index_view)
        selected.append(aliquot(g,label+'_pool_aliquot','Source selected '+label+' library amount for1:1concentrationpool, volume unassigned',part))
    pool_view = Scene.duplex(list(ROCK_LIB.segments), label='INFERRED RoCK library in the pool')
    pool_view.strand('wta', S_WTA.strands['wta'].segs, label='WTA fraction (index interval only)')
    pool=g.product('paired_library_pool','Source1:1WTA:TSO selectedlibrarypool',K.MOLECULAR,
                   state=pool_view)
    g.react('pool','Pool the selected WTA and RoCK library contributions',S.POOL,
            tuple((x,R.TEMPLATE)for x in reversed(selected)),(pool,))
    lib=g.product('sequencing_library','Source pool plus actualPhiXDNAcontrol',K.LIBRARY,
                  state=pool.state)
    g.react('loading','Source3percentPhiX and customRead1primer addition',S.GENERIC,((pool,R.TEMPLATE),add(g,'phix','Source PhiXDNAsequencinglibrary',K.MOLECULAR,R.SPIKE_IN),add(g,'custom_read1','Source customRead1sequencingprimer',K.OLIGO,R.STRUCTURAL,state=strand(SEQ_PRIMER,'custom_read1'))),(lib,),changes_molecule=False)
    run_source = 'Published PMC12695968 Sequencing Methods line 352, Pdgfra and cell-line mixture'
    instrument = g.input('novaseq_sp200', 'Illumina NovaSeq 6000 SP 200 at FGCZ',
                         K.CONDITION, source=run_source)
    submitted = g.product('submitted_pool', 'RoCK/WTA pool submitted for paired acquisition',
                          K.LIBRARY, state=lib.state)
    g.react('submit_pool', 'Submit the loaded library pool to the NovaSeq 6000',
            S.GENERIC, ((lib, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope(('t_primer', 'rpe_pcr'), 'Cited protocols.io v2, step 67.3, '
                             'covers the added T primer and its arrival after purified RPE product.')
    g.declare_reviewed_scope(('rpe_pcr_stock', 'primary_cleanup', 'primary_cleanup_condition'),
                             'BD 23-21711-00, July 2019, RPE PCR and purification pp. 14–16.')
    for label in ('wta', 'tso'):
        g.declare_reviewed_scope((label+'_index_mix', label+'_index_supernatant',
                                  label+'_index_supernatant_condition', label+'_index_recovery',
                                  label+'_index_recovery_condition'),
                                 'BD 23-21711-00, July 2019, WTA Index PCR and purification pp. 17–20; '
                                 'published RoCK and ROI Methods apply the stated forward primer substitution.')
    g.declare_reviewed_scope(('primary_split', 'wta_forward', 'custom_index_primer',
                              'wta_index', 'tso_index'),
                             'Cited protocols.io v2, step 67.4, and PMC12695968 line 352. '
                             'This is preparative allocation and primer substitution scope.')
    g.declare_reviewed_scope(('wta_pool_aliquot', 'tso_pool_aliquot', 'pool', 'loading',
                              'phix', 'custom_read1', instrument.id, 'submit_pool', submitted.id),
                             run_source)
    custom_r1 = sp.custom('Read 1', 'Custom RoCK Read 1 primer', SEQ_PRIMER,
                          'Published PMC12695968 Supplementary Table 11 (custom Read 1 primer)')
    g.sequence(submitted, SequencingPlan(
        library=ROCK_LIB,
        primers=(custom_r1, sp.TRUSEQ['R2']),
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 60, 'Read 2': 62},
        read_uses={'Read 1': 'extract', 'Read 2': 'include'},
        deposited_reads=(ARCHIVE,),
        limitation='The library drawn is the RoCK fraction of the 1:1 pool, with the bead region, the P7 side and the '
                   'index position INFERRED: the BD bead oligo and the BD Library Reverse primer are not printed in '
                   'the cited BD documents, so the bead cell label and UMI are placeholders, the P7 side is drawn as the '
                   'standard TruSeq Read 2, i7 and P7 arrangement, and the shared 8-base index is placed in the i7 '
                   'position. The WTA fraction (BD Library Forward primer, not printed) is not drawn. '
                   'The published NovaSeq 6000 SP 200 run is 60 + 62 cycles with a custom Read 1 primer and 3% PhiX; '
                   'GSM8241647 / SRR28839350 report the same two fixed read lengths. No index read is reported.'))
    g.add_source_item(SourceItem(
        'unassembled', 'Native bead, indexed amplicon and acquisition geometry',
        'The cited BD 210966 Rev. 1.0 and 23-21711-00 July 2019 establish capture, '
        'reverse transcription, exonuclease treatment and the bead-to-RPE-supernatant '
        'handoff. RoCK protocols.io v2 supplies the bead loading and added primer '
        'exceptions. Native strand register, whole polymerase products and occupied read sites remain open.'))
    g.annotate(SourceDiscrepancy(
        'v0_extend', 'Volume of the splint mix and T4 polymerase: 6 µL in the article, 6.3 µL in the protocol',
        (SourceClaim('Published article, Polymerase-based bead modification (PMC12695968 text line 300)',
                     '6 µL per vial of the splint/protective-oligo mix and 6 µL per vial of T4 DNA polymerase'),
         SourceClaim('protocols.io v2 (10.17504/protocols.io.rm7vzjyb5lx1/v2), steps 28 and 31',
                     '6.3 µL at each corresponding addition')),
        'The graph uses the published article values (6 µL).',
        'The two sources are from the same group; the protocol may allow for pipetting overage, which is not stated.',
        'Whether the 0.3 µL difference changes enzyme or splint stoichiometry is not known.'))
    g.cover_source_item(SourceCoverage('unassembled', 'modelled', target='submitted_pool', reason=REVIEW))
    return g

REVIEW = ('Reviewed 2026-12-21: published PMC12695968 bead-modification, library-generation and sequencing '
          'Methods, SI1 Table 11 (whole oligos), protocols.io v2 steps 3, 10-49 and 67-68 and the cited BD 210966 '
          '(July 2018) and 23-21711-00 (July 2019) guides. The bead oligo upstream of the published TSO suffix and the BD '
          'Library Forward/Reverse primers are not printed and are placeholders or standard inferred adapters.')


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();c('Four source factory vials',len(g.steps['four_vials'].outputs),4)
    for i in range(4):
        c('No fresh splint at extension '+str(i),
          any(port.role is R.STRUCTURAL for port in g.steps['v'+str(i)+'_extend'].inputs),False)
        c('Lambda follows washed T4 branch '+str(i),list(g.steps).index('v'+str(i)+'_post_t4_wash')<list(g.steps).index('v'+str(i)+'_lambda'),True)
    c('ROI actual unused6ul retained','roi_six_ul'in g.terminals,True)
    c('Colon ROI mix retains eGFP and Pdgfra primer contributions',
      tuple(port.material for port in g.steps['dilute_roi_primer'].inputs),
      ('roi_stock', 'pdgfra_roi_stock', 'roi_dilution_water'))
    c('Both indexing aliquots come from the cleaned primary library',
      g.steps['primary_split'].inputs[0].material, 'primary_cleanup_kept')
    c('Each indexed fraction is size-selected before pooling',
      tuple(g.steps[label+'_pool_aliquot'].inputs[0].material for label in ('wta', 'tso')),
      ('wta_index_recovery_kept', 'tso_index_recovery_kept'))
    c('Both selected pool stocks retain remainders',all(k+'_pool_aliquot_remainder'in g.terminals for k in ('wta','tso')),True)
    c('PhiX contributes actual molecular stock',any(p.material=='phix'and p.role==R.SPIKE_IN for p in g.steps['loading'].inputs),True)
    c('Local nativeTSO:splint pairing computes',bool(splint_scene().strands),True)
    c('Both indexing aliquots retain the T-primer-derived tract',
      tuple(g.materials[key].state.strands['top'].segs[0].top
            for key in ('wta_primary', 'tso_primary')), (T_PRIMER, T_PRIMER))
    c('Custom Read 1 primer sits on the P5 side of the RoCK library',
      ''.join(x.top for x in ROCK_LIB.segments).count(revcomp(SEQ_PRIMER)) + ''.join(x.top for x in ROCK_LIB.segments).count(SEQ_PRIMER), 1)
    c('ROI site is retained from the primary amplicon into the RoCK library',
      revcomp(ROI_SITE) in ''.join(x.top for x in ROCK_LIB.segments), True)
    c('Both indexing products reach the pool', 'tso_pool_aliquot_chosen' in [p.material for p in g.steps['pool'].inputs], True)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'s41467-025-66248-z_supp_41467_2025_66248_MOESM1_ESM.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1038/s41467-025-66248-z')):
        t=''.join(p.read_text().split())
        for name,seq in SOURCE_ORDERINGS.items():
            raw=seq.replace('/5Phos/','');c('OriginalTable11whole '+name,raw in t,True)
    c('Publication gate accounts for every source item',g.publication_problems(),[]);c('Finished page carries the completion marker','data-protocol-complete="true"' in render_page(),True);c.report()
if __name__=='__main__':selftest()
