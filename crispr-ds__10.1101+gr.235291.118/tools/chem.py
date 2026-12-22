"""Protocol-owned, source-qualified incomplete preparation graph."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, panel,
                      revcomp, workflow_from_protocol_graph, workflow_panel)
from endprep import dA_tail_only, dA_tailed_scene
import seqprimers as sp
from page import head,info
from protocol_graph import AnnotationSlot
from protocol_views import render_annotations
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem,DepositedReadLayout,SourceCoverage,SourceDiscrepancy,SourceClaim
from pcr import PCRGeometry, PCRPrimer
from adapter_ligation import AdapterLigationGeometry

def unknown(label):
 s=Scene();s.strand('preparation',[Segment('unassembled','['+label+']',placeholder=True)]);return s

def op(g,key,x,label,kind=S.MAGIC,reagent='Source reagents; complete formulation/geometry not assembled', *, state=None, inferred=False):
 role=R.CATALYST if kind in {S.DIGESTION,S.EXTENSION,S.END_REPAIR,S.TAILING,S.NICK_SEALING} else R.STRUCTURAL if kind==S.HYBRIDIZATION else R.CONDITION
 st=g.input(key+'_stock',reagent,K.CATALYST if role==R.CATALYST else K.OLIGO if role==R.STRUCTURAL else K.CONDITION);y=g.product(key+'_product',label+'; all substrates/products/companion species and reaction remnants retained until stated workup',K.MOLECULAR,state=state,inferred=inferred)
 kw={'reason':'Known source operation; exact molecular states, ends and geometry not yet assembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
 g.react(key,label,kind,((x,R.TEMPLATE),(st,role)),(y,),**kw);return y

def cleanup(g,key,x,label,*,state=None,setting=''):
 st=g.input(key+'_condition',setting or label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; recovery/carryover not presumed perfect',K.MOLECULAR,state=state if state is not None else x.state);w=g.product(key+'_waste','Actual separated physical workup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(st,R.CONDITION)),(y,w));g.discard(w,'Source physical separation, not computational filtering.');return y

def split(g,key,x,labels):
 ys=[g.product(key+'_'+str(i),lab,K.MOLECULAR) for i,lab in enumerate(labels)];g.react(key,key,S.SPLIT,((x,R.TEMPLATE),),ys);return ys

def assay(g, key, x, label):
    kept = g.product(key + '_0', 'Retained preparation after source assay allocation; assay amount unassigned',
                     K.MOLECULAR, state=x.state)
    analytic = g.product(key + '_1', label, K.QC, state=x.state)
    g.react(key, key, S.SPLIT, ((x, R.TEMPLATE),), (kept, analytic), changes_molecule=False)
    g.mark_terminal(Terminal(analytic.id, Disposition.QC,
                             'Separate analytical material; no implicit return to preparation.'))
    return kept

def oligo_scene(name,seq,mod5='',mod3=''):
 s=Scene();s.strand(name,[Segment(name,seq)],mod5=mod5,mod3=mod3);return s

from illumina import P5,P7,TRUSEQ_READ1,TRUSEQ_READ2,TRUSEQ_P5_FULL
# Printed 21-nt MWS13 (Genome Research Methods, PCR; Kennedy 2014 Table 3).
MWS13='AATGATACGGCGACCACCGAG'
MWS20='GTGACTGGAGTTCAGACGTGTGC'
MWS60=P5+TRUSEQ_READ1[4:]+'I'*12+'TGACT'
MSW61='GTCA'+'I'*12+revcomp(TRUSEQ_READ2)
# Kennedy et al. 2014 Nat. Protoc. Table 3: indexed MWS21 with a six-base index window.
MWS21_PREFIX='CAAGCAGAAGACGGCATACGAGAT'
MWS21=MWS21_PREFIX+'NNNNNN'+MWS20
# The blockers are "specific to DS adapters": their non-inosine parts give the
# standard TruSeq-type arms (MWS51 = full P5/Read 1 arm; Read 2 arm) carried by the
# adapters. The prototype's own orders were not published; the arms are inferred.
P5_ARM=TRUSEQ_P5_FULL
READ2_ARM=revcomp(TRUSEQ_READ2)
STEM=13  # TruSeq-type paired stem next to the tag (inferred)
SOURCE=('Published Genome Research 2018 PMC6169890 Methods (DNA library preparation, PCR, capture, '
        'sequencing) and Fig. 1C; Supplemental Tables S1/S2; Kennedy et al. 2014 Nat. Protoc. '
        'Table 3 (MWS13/MWS20/MWS21); Krimmel et al. 2016 PNAS capture Methods.')


def _tag(side, *, complement=False):
    return Segment(f'{side} duplex tag', 'N' * 10, placeholder=True,
                   feature=feature(f'{side}_duplex_umi', 'umi', 'random'))


def _insert_core():
    return [
        _tag('left'),
        Segment('left junction', 'T', inferred=True),
        Segment('human TP53 insert', 'XXX...XXX', placeholder=True),
        Segment('right junction', 'A', inferred=True),
        _tag('right'),
    ]


def tagged_library(stage='ligated'):
    """INFERRED duplex at each stage; Fig. 1C supports the tags and T/A junctions."""
    if stage == 'ligated':
        segments = [Segment('P5/Read 1 adapter stem', P5_ARM[-STEM:], inferred=True),
                    *_insert_core(),
                    Segment('Read 2 adapter stem', READ2_ARM[:STEM], inferred=True)]
        label = 'INFERRED — paired adapter stems, tags and T/A junctions of the ligated duplex'
    else:
        segments = [Segment('P5 / Read 1 adapter arm', P5_ARM, inferred=True),
                    *_insert_core(),
                    Segment('Read 2 adapter arm', READ2_ARM, inferred=True)]
        label = 'INFERRED — adapter-to-adapter duplex copied with MWS13 and MWS20'
        if stage == 'final':
            segments += [Segment('MWS21 sample index', 'NNNNNN', placeholder=True,
                                 feature=feature('crispr_ds.mws21_index', 'sample_index', 'fixed',
                                                 note='Six-base MWS21 index; member per sample unassigned.')),
                         Segment('P7 (from MWS21)', revcomp(MWS21_PREFIX), inferred=True)]
            label = 'INFERRED — indexed CRISPR-DS library with two duplex tags'
    scene = Scene.duplex(segments, label=label)
    scene.mark('top', 'left duplex tag', '10-base duplex tag')
    scene.mark('top', 'right duplex tag', '10-base duplex tag')
    if stage == 'ligated':
        scene.note('top', 'View is zoomed to the paired adapter stems; the forked P5 and Read 2 arms '
                   'continue beyond both ends.')
    return scene


def pcr(g, key, x, label, primers, *, stage, exact=None):
    ps = [g.input(key + '_p' + str(i), lab, K.OLIGO, state=oligo_scene(name, seq))
          for i, (lab, name, seq) in enumerate(primers)]
    enzyme = g.input(key + '_enzyme', label.split(';')[0] + ' polymerase', K.CATALYST)
    product = g.product(key + '_product', 'New DNA copies plus original DNA/free primers/reagents',
                        K.MOLECULAR, state=tagged_library(stage), inferred=True)
    if exact:
        template = Construct(x.state.strands['top'].segs)
        geometry = PCRGeometry.exact(template, *(PCRPrimer(n, q, inferred=True) for _, n, q in primers),
                                     statement=exact)
    else:
        geometry = PCRGeometry.unavailable(
            x.state, reason='First-cycle contacts on the forked ligation product are not drawn; '
                            'MWS13 copies the P5 arm and MWS20 pairs with the Read 2 arm.')
    g.react(key, label, S.PCR, ((x,R.TEMPLATE), *((p,R.STRUCTURAL) for p in ps), (enzyme,R.CATALYST)),
            (product,), geometry=geometry)
    return product


def adapter_end_scene():
    stem = P5_ARM[-STEM:]
    sc = Scene()
    sc.strand('adapter top', [Segment('P5/Read 1 adapter stem', stem, inferred=True),
                              Segment('adapter duplex tag', 'N' * 10, placeholder=True),
                              Segment('adapter 3′ dT', 'T', inferred=True)],
              label='INFERRED — DS adapter end with its double-stranded tag')
    sc.anneal('adapter bottom', [Segment('tag complement', 'N' * 10, placeholder=True),
                                 Segment('stem complement', revcomp(stem), inferred=True)],
              to='adapter top', pair=('stem complement', 'P5/Read 1 adapter stem'))
    sc.ligation_end('adapter top', 'adapter 3′ dT', kind='cohesive', polarity='3-prime', owner='adapter')
    return sc


def condition(g, key, text):
    return g.input(key, text, K.CONDITION)


def protocol_graph():
    g = ProtocolGraph('CRISPR-DS — one-capture TP53 duplex sequencing preparation',
                      authority=SOURCE, representation='published_instance')
    dna = g.input('dna', 'Extracted human genomic DNA (10–250 ng)', K.MOLECULAR, primary=True)
    cr = g.input('crrna', 'Twelve TP53 crRNAs (Supplemental Table S1)', K.OLIGO)
    tr = g.input('tracrrna', 'IDT tracrRNA', K.OLIGO)
    guide = g.product('guides', 'crRNA:tracrRNA guide pool', K.MOLECULAR)
    g.react('guide_anneal', 'Complex the crRNAs with tracrRNA', S.HYBRIDIZATION,
            ((cr, R.TEMPLATE), (tr, R.STRUCTURAL),
             (condition(g, 'guide_heat', '95 °C for 5 min'), R.CONDITION)), (guide,))
    cas = g.input('cas9', 'S. pyogenes Cas9 nuclease (NEB), about 30 nM', K.CATALYST)
    cut = g.product('cut', 'Cas9-excised TP53 fragments with uncut genomic DNA, guides and Cas9',
                    K.MOLECULAR)
    g.react('cas9_digest', 'Excise TP53 fragments with Cas9', S.DIGESTION,
            ((dna, R.TEMPLATE), (guide, R.STRUCTURAL), (cas, R.CATALYST),
             (condition(g, 'cas9_condition', '25 °C 10 min complexing, then DNA at 37 °C overnight'),
              R.CONDITION)), (cut,))
    inactivated = g.product('cas9_heat_product', 'Digest with heat-inactivated Cas9', K.MOLECULAR)
    g.react('cas9_heat', 'Inactivate Cas9', S.THERMAL_TREATMENT,
            ((cut, R.TEMPLATE), (condition(g, 'cas9_heat_stock', '70 °C for 10 min'), R.CONDITION)),
            (inactivated,))
    x = cleanup(g, 'negative_selection', inactivated,
                'Bind high-molecular-weight DNA to beads and keep the supernatant', setting='0.5× AMPure XP, 3 min binding')
    blunt = Scene.duplex([Segment('unknown human TP53 insert', 'XXX...XXX', placeholder=True)],
                         label='Recovered blunt Cas9 fragment')
    x = cleanup(g, 'buffer_exchange', x, 'Purify the supernatant DNA on beads', setting='1.8× AMPure XP, 50 µL TE Low elution', state=blunt)
    tailed = dA_tailed_scene(dA_tail_only(
        Construct(blunt.strands['top'].segs),
        top_five_prime_phosphate=None, bottom_five_prime_phosphate=None, inferred=True),
        label='INFERRED — blunt fragment with a 3′ dA on each strand')
    erat_mix = g.input('erat_stock', 'NEBNext Ultra II End Prep (ERAT) reagents', K.CATALYST)
    x_tail = g.product('erat_product', 'dA-tailed TP53 fragments', K.MOLECULAR, state=tailed,
                       inferred=True)
    g.react('erat', 'Add 3′ dA to the blunt fragments', S.TAILING,
            ((x, R.TEMPLATE), (erat_mix, R.CATALYST),
             (condition(g, 'erat_condition', '20 °C 30 min, then 65 °C 30 min'), R.CONDITION)),
            (x_tail,))
    ad = g.input('ds_adapter', 'Commercial duplex-sequencing adapter prototype (TwinStrand) with '
                 '10-base double-stranded tag and 3′ dT overhang', K.ADAPTER)
    lig = g.input('ligase', 'NEBNext Ultra II Ligation Master Mix', K.CATALYST)
    y = g.product('ligated', 'Adapter-ligated duplexes with unligated DNA and free adapter',
                  K.MOLECULAR, state=tagged_library('ligated'), inferred=True)
    g.react('ligation', 'Ligate the tagged duplex adapters to both ends', S.LIGATION,
            ((x_tail, R.TEMPLATE), (ad, R.STRUCTURAL), (lig, R.CATALYST),
             (condition(g, 'ligation_condition', '2.5 µL of 15 µM adapter, 20 °C for 15 min'),
              R.CONDITION)), (y,),
            geometry=AdapterLigationGeometry.known(
                'cohesive', adapter_end_scene(), tailed,
                statement='Methods and Fig. 1C: the prototype adapter ends in a 3′ dT overhang for '
                          'dA-tailed DNA. The paired stem is the inferred TruSeq-type sequence.'))
    x = cleanup(g, 'lig_cleanup', y, 'Recover the ligated DNA on beads', setting='0.8× AMPure XP, 23 µL water elution')
    x = pcr(g, 'pcr1', x, 'Copy the tagged library with MWS13 and MWS20',
            (('MWS13 (P5-arm primer)', 'MWS13', MWS13), ('MWS20 (Read 2-arm primer)', 'MWS20', MWS20)),
            stage='copied')
    x = cleanup(g, 'pcr1_cleanup', x, 'Recover the PCR product on beads', setting='0.8× AMPure XP, 40 µL water elution')
    blockers = [g.input('blocker_' + str(i), name + ' DS-adapter blocker with 12 inosines', K.OLIGO,
                        chemical_state={'as_written': seq, 'inosines': 12, 'sugar': 'DNA',
                                        'rendering_limit': 'Inosine is not represented in Scene DNA'})
                for i, (name, seq) in enumerate((('MWS60', MWS60), ('MSW61', MSW61)))]
    probe = g.input('capture_probes', '21 IDT xGen Lockdown TP53 probes (0.75 pmol/µL pool)', K.OLIGO)
    conditions = g.input('capture_conditions', 'IDT hybridization capture with 75 µL M-270 '
                         'streptavidin beads', K.SELECTION)
    hyb = g.product('hybridized', 'Probe-hybridized library with unbound DNA, probes and blockers',
                    K.MOLECULAR, state=x.state)
    g.react('hybrid_capture', 'Hybridize biotinylated TP53 probes to the library', S.HYBRIDIZATION,
            ((x, R.TEMPLATE), (probe, R.STRUCTURAL), *((b, R.STRUCTURAL) for b in blockers),
             (conditions, R.SELECTION)), (hyb,))
    x = cleanup(g, 'capture_workup', hyb, 'Retain probe-bound library on streptavidin beads')
    x = pcr(g, 'pcr2', x, 'Add the MWS21 index and P7 by PCR',
            (('MWS13 (P5-arm primer)', 'MWS13', MWS13),
             ('Indexed MWS21 (six-base index, member per sample unassigned)', 'MWS21', MWS21)),
            stage='final',
            exact='MWS13 copies the P5 arm; the 3′ MWS20 part of MWS21 pairs with the Read 2 arm '
                  '(Kennedy 2014 Table 3). Inferred on the TruSeq-type arms.')
    x = cleanup(g, 'pcr2_cleanup', x, 'Recover the indexed library on beads', setting='0.8× AMPure XP')
    x = assay(g, 'sample_qubit', x, 'Qubit HS assay aliquot')
    other = g.input('other_libraries', 'Other CRISPR-DS libraries in the sequencing pool', K.LIBRARY,
                    primary=True)
    pooled = g.product('pool', 'Pooled libraries', K.MOLECULAR, state=x.state)
    g.react('pooling', 'Pool indexed libraries for sequencing', S.POOL,
            ((x, R.TEMPLATE), (other, R.TEMPLATE)), (pooled,))
    x = assay(g, 'pool_tapestation', pooled, 'Agilent 4200 TapeStation pool aliquot')
    x = assay(g, 'pool_kapa', x, 'KAPA library quantification aliquot')
    phix = g.input('phix', 'PhiX control DNA (about 1%)', K.MOLECULAR, primary=True)
    load = g.product('loading_pool', 'PhiX-spiked loading pool', K.MOLECULAR, state=x.state)
    g.react('phix_pool', 'Spike PhiX into the pool', S.POOL, ((x, R.TEMPLATE), (phix, R.TEMPLATE)),
            (load,))
    lib = g.product('library', 'Indexed CRISPR-DS library in the MiSeq pool', K.LIBRARY,
                    state=x.state)
    g.react('library_identity', 'Load the pool on a MiSeq v3 600-cycle run', S.GENERIC,
            ((load, R.TEMPLATE), (condition(g, 'miseq', 'Illumina MiSeq v3 600-cycle kit'), R.CONDITION)),
            (lib,), changes_molecule=False)
    g.sequence(lib, SequencingPlan(
        library=Construct(lib.state.strands['top'].segs), primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['R2']),
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 300, 'Read 2': 300},
        read_uses={'Read 1': 'extract_then_include', 'Read 2': 'extract_then_include'},
        deposited_reads=(DepositedReadLayout(
            'SRR6109252', (('Read 1', 300), ('Read 2', 300)),
            'https://www.ncbi.nlm.nih.gov/sra/SRR6109252'),),
        limitation=('MiSeq v3 600-cycle sequencing is reported; the PF4 deposit SRR6109252 stores two '
                    '300-base mates. The TruSeq-type read-primer sites are inferred from the DS adapter '
                    'blockers and the MWS13/MWS20/MWS21 primers. The prototype adapter orders, the '
                    'per-sample MWS21 index and the index-read program are not reported.')))
    g.declare_reviewed_scope((
        'dna', 'crrna', 'tracrrna', 'guide_heat', 'guide_anneal', 'cas9', 'cas9_condition',
        'cas9_digest', 'cas9_heat', 'cas9_heat_stock', 'negative_selection',
        'negative_selection_condition', 'buffer_exchange', 'buffer_exchange_condition',
    ), 'Genome Research Methods: CRISPR/Cas9 in vitro digestion and size selection; Table S1')
    g.declare_reviewed_scope((
        'erat', 'erat_stock', 'erat_condition', 'ds_adapter', 'ligase', 'ligation',
        'ligation_condition', 'lig_cleanup', 'lig_cleanup_condition',
        'pcr1', 'pcr1_p0', 'pcr1_p1', 'pcr1_enzyme', 'pcr1_cleanup', 'pcr1_cleanup_condition',
    ), 'Genome Research Methods: A-tailing and ligation, PCR; Fig. 1C; Kennedy 2014 Table 3')
    g.declare_reviewed_scope((
        'blocker_0', 'blocker_1', 'capture_probes', 'capture_conditions', 'hybrid_capture',
        'capture_workup', 'capture_workup_condition', 'pcr2', 'pcr2_p0', 'pcr2_p1', 'pcr2_enzyme',
        'pcr2_cleanup', 'pcr2_cleanup_condition',
    ), 'Genome Research Methods: capture and post-capture PCR; Table S2; Krimmel 2016 capture; '
       'Kennedy 2014 Table 3 (MWS21)')
    g.declare_reviewed_scope((
        'sample_qubit', 'other_libraries', 'pooling', 'pool_tapestation', 'pool_kapa', 'phix',
        'phix_pool', 'miseq', 'library_identity', 'library',
    ), 'Genome Research Methods: sequencing; SRA SRX3224131/SRR6109252')
    g.add_source_item(SourceItem(
        'pending', 'Capture method delegate Krimmel et al. 2016 (PNAS, doi:10.1073/pnas.1601311113)',
        'Reviewed 2026-12-21: Genome Research Methods, Fig. 1C, Tables S1/S2 and Kennedy 2014 Table 3 '
        'with its publisher correction. The capture step is delegated to Krimmel 2016 “with minor '
        'modifications”; PMC4889384 is not in the PMC Cloud bucket, the PMC page is under host '
        'cool-down, Europe PMC has no full text and pnas.org returned HTTP 403. The prototype '
        'adapter orders and per-sample MWS21 index remain unpublished study values.'))
    g.annotate(SourceDiscrepancy(
        'erat', 'dA-tail wording in the Methods',
        (SourceClaim('Genome Research Methods, A-tailing and ligation',
                     'The adapter carries “a simple 3′-dT overhang to ligate onto the 5′-dA-tailed DNA molecules”.'),
         SourceClaim('Genome Research Fig. 1C and NEBNext Ultra II End Prep',
                     'The adapter ends in a 3′ dT; the ERAT reaction adds a non-templated 3′ dA.')),
        'The model draws a 3′ dA on each strand of the fragment, pairing with the 3′ dT adapter.',
        'A 3′ dT overhang can only pair with a 3′ dA overhang; “5′-dA” reads as a wording slip.',
        'The prototype adapter orders are not published, so its exact terminal chemistry is inferred.'))
    g.annotate(SourceDiscrepancy(
        'pcr2', 'Corrected MWS21 sequence in Kennedy et al. 2014',
        (SourceClaim('Kennedy et al. 2014 Nat. Protoc., Table 3 as first published online',
                     'MWS21 printed as 5′-CCAGCAGAAGACGGCATACGAGATXXXXXXGTGACTGGAGTTCAGACGTGTGC-3′.'),
         SourceClaim('Kennedy et al. 2014 Nat. Protoc., publisher correction notice',
                     'The second nucleotide should be A: 5′-CAAGCAGAAGACGGCATACGAGATXXXXXXGTGACTGGAGTTCAGACGTGTGC-3′.')),
        'The model uses the corrected MWS21, whose 5′ part is the Illumina P7 sequence.',
        'The corrected sequence matches P7 and the PMC4271547 author manuscript Table 3.',
        'CRISPR-DS names indexed MWS21 without printing it or its per-sample index.'))
    return g


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c = Check(); g = protocol_graph()
    c('Negative selection keeps the supernatant', 'keep the supernatant' in g.steps['negative_selection'].label, True)
    c('One physical capture before the post-capture PCR', g.steps['pcr2'].inputs[0].material, 'capture_workup_kept')
    c('PhiX is an independent input', g.materials['phix'].primary, True)
    c('MWS21 carries P7 at its 5′ end', MWS21.startswith(P7), True)
    final = g.materials['library'].state.strands['top']
    c('Final library keeps both duplex tags',
      [seg.name for seg in final.segs if 'duplex tag' in seg.name], ['left duplex tag', 'right duplex tag'])
    root = sources_root() / 'crispr-ds__10.1101+gr.235291.118'
    src = Source(root / 'gr.235291.118_PMC6169890.xml.txt', 'Published Genome Research Methods')
    if have(c, src, label='Published main'):
        t = ''.join(src.path.read_text().split())
        c('Printed MWS13 and MWS20', all(f'5′-{q}-3′' in t for q in (MWS13, MWS20)), True)
        c('Inosine blockers transcribed', MWS60 in t and MSW61 in t, True)
    src = Source(root / 'nprot.2014.170.html.txt', 'Kennedy 2014 publisher correction notice')
    if have(c, src, label='Kennedy correction'):
        c('Corrected MWS21', MWS21.replace('NNNNNN', 'XXXXXX') in src.path.read_text(), True)
    c.report()


if __name__=='__main__':selftest()


PAGE_FILE = 'crispr-ds.html'


def render_page():
    from protocol_views import SequencingReadout, SourceRead
    graph = protocol_graph()
    route = workflow_from_protocol_graph(graph, 'library', stop_steps={'erat'})
    return '\n'.join((
        head('CRISPR-DS'), '<main class="wrap"><h1>CRISPR-DS</h1>',
        '<p>Cas9 excises TP53 fragments of predefined length. After A-tailing, adapters carrying '
        'complementary 10-base duplex tags are ligated to both ends, so copies of each original '
        'strand and its partner can be grouped for duplex consensus. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1101/gr.235291.118">Nachmanson et al., Genome Research (2018)</a>'
        ' · <a href="01_chem.html">Research notes and source evidence</a></p>',
        info('The adapter arms and read sites are TruSeq-type sequences inferred from the published '
             'DS-adapter blockers MWS60/MSW61 and the PCR primers MWS13, MWS20 and MWS21. The commercial '
             'prototype adapter orders and the per-sample MWS21 index are not published.'),
        render_annotations(graph, AnnotationSlot.INTRO),
        '<h2>From dA-tailed TP53 fragments to the indexed library</h2>',
        workflow_panel(route),
        '<details><summary>Cas9 excision and size selection of TP53 fragments</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'erat_product', stop_steps=set())),
        '</details>',
        SequencingReadout('library', caption='INFERRED — indexed CRISPR-DS library with two duplex tags',
                          reads=(SourceRead('Read 1', 300, 'Ten-base duplex tag, the T junction and one '
                                            'TP53 fragment end', 'extract_then_include'),
                                 SourceRead('Read 2', 300, 'The opposite ten-base tag and the other '
                                            'fragment end', 'extract_then_include'))).render(graph),
        '</main>',
    ))
