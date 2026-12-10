"""Published selected preparation; private partial molecular model, not a complete audit."""
from pathlib import Path
from dataclasses import replace
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import (DepositedReadLayout, DetailView, Disposition, InputRole as R,
                            MaterialKind as K, ProtocolGraph, SequencingPlan, SourceCoverage, SourceItem,
                            StepKind as S, Terminal)
from chemdraw import Construct, Scene, Segment, bases_pair, complement_segments, revcomp
from adapter_ligation import AdapterLigationGeometry
from circular import circularize_ssdna
from pcr import PCRGeometry
from protocol_model import role

TITLE='SMM-seq selected pulse-RCA route'
AUTHORITY='PublishedPMC8993124 main76/82/134–140;originalPDFp4verified; the local adapter end is inferred from the filled hairpin and the NEB HpyCH4III cut rule; publishedSI tablesS1–S3/FigS1–S4captions.2originals;historicalkits/predecessorsdeferred.'
INITIAL='Quick-gDNA-extracted genomic DNA from the published healthy-donor human hepatocyte route'
L11_DEPOSIT = DepositedReadLayout(
    'SRR15669412', (('Read 1', 150), ('Read 2', 150)),
    'https://www.ncbi.nlm.nih.gov/sra/SRR15669412',
)
READOUT = ('The analysis groups read pairs into UMI families and compares evidence '
           'from both original strands. The six-base hairpin UMI is distinct from '
           'the sample indexes added by PCR. Native primer placement, UMI cycles '
           'and instrument index acquisition remain open.')
DEFERRED='HistoricalNEB/Bioroncomponentoriginals;full hairpin cleavage population, dumbbell junctions and RCA/PCR geometry; sourcepulsegoto3vsnarrativedenaturationdifference preserved, notsilentlyfixed.'

from illumina import NEBNEXT_ARM_READ2,TRUSEQ_READ1
from chemdraw import feature
RCA_PRIMER='GTAGGGAAAGAGTGTAGACTGGAGTTC'
def hairpin_sequence():return 'TCTTCTACAGT'+'N'*6+'A'+NEBNEXT_ARM_READ2+'U'+TRUSEQ_READ1
def inventory_chemistry(label):
    if label=='P5_HP6N':return {'polymer':'DNA','sequence':hairpin_sequence(),'deoxy_u_positions':(hairpin_sequence().index('U'),),'uid_start':11,'uid_length':6,'ends':'source end modifications not assigned'}
    return None
def inventory_state(label):
    sc=Scene()
    if label=='P5_HP6N':sc.strand('P5_HP6N',[Segment('source prefix','TCTTCTACAGT'),Segment('source6UID','N'*6,placeholder=True,feature=feature('smm_uid','umi','random')),Segment('source adapter DNA','A'+NEBNEXT_ARM_READ2+'U'+TRUSEQ_READ1,note='Internal deoxyU retained for sourceRCA; ordering only, notfold/cleavagegeometry')]);return sc
    if label.startswith('P5-RCA'):sc.strand('P5_RCA',[Segment('source RCA primer',RCA_PRIMER)]);return sc
    return None

SOURCE_ORDERINGS={'hairpin_oligo':{'source':'sciadv.abm3259_PMC8993124.xml.txt:136; sciadv.abm3259_PMC8993124.pdf p4','raw':'TCTTC TACAGT NNNNNN AGATCG GAAGAG CACACG TCTGAA CTCCAG TC /ideoxyU/ ACACTC TTTCCC TACACG ACGCTC TTCCGA TCT','modifications':'Internal DNAdeoxyU only; terminal phosphorylation/PS not invented.'}}
SOURCE_OLIGO_EXCEPTIONS={'hairpin_oligo':'Published main136/originalPDFp4 verified whole hairpin; text matcher splits spaced TC /ideoxyU/ into separate hits. Local source-backed whole-ordering check retains DNAU.'}
def cut_hairpin_end(genomic_tail):
    """The ligating window of the filled hairpin cut at its fixed prefix site."""
    prefix = hairpin_sequence()[:11]
    if prefix[-5:-3] != "AC" or prefix[-2:] != "GT":
        raise ValueError("the P5_HP6N prefix must end in the fixed HpyCH4III site")
    # ACN|GT on the ordered strand leaves the loop-bearing GT fragment.
    # The copied arm retains the complement of N as its terminal 3′ base.
    recessed = Segment("recessed ordered arm", prefix[-2:], inferred=True)
    copied = Segment("paired copied arm", revcomp(recessed.top), inferred=True)
    tip = Segment("copied arm 3′ overhang", revcomp(prefix[-3]), inferred=True)
    if not bases_pair(tip.top, genomic_tail.top):
        raise ValueError("the cut hairpin and dA-tailed genomic end must pair")
    result = Scene()
    result.strand("ordered arm", [recessed], label="Selected HpyCH4III-cut hairpin end")
    result.anneal("copied arm", [copied, tip], to="ordered arm",
                  pair=(copied.name, recessed.name), unpaired=(tip.name,))
    result.ligation_end("copied arm", tip.name, kind="cohesive", polarity="3-prime", owner="adapter")
    return result



def rca_contact():
    """Local primer footprint on an eligible intact source hairpin."""
    ordered = hairpin_sequence()
    primer_site = revcomp(RCA_PRIMER)
    start = ordered.replace('U', 'T').index(primer_site)
    contact = ordered[start:start + len(primer_site)]
    scene = Scene()
    scene.strand('hairpin interval', [Segment('Source hairpin primer site', contact,
                                             note='The U is the source internal deoxyuridine.')])
    scene.anneal('RCA primer', [Segment('P5-RCA', RCA_PRIMER)], to='hairpin interval',
                 pair=('P5-RCA', 'Source hairpin primer site'))
    return scene

def hairpin_interval(end, cut_end):
    """Ordered-arm window next to the retained cut end of one hairpin."""
    cut = cut_end.strands['ordered arm'].segs[0]
    ordered = hairpin_sequence()
    return (
        replace(cut, name=f'{end} hairpin cut-end bases'),
        Segment(f'{end} hairpin UMI', ordered[11:17], placeholder=True,
                feature=feature(f'{end.lower()}_smm_uid', 'umi', 'random')),
        Segment(f'{end} stem interval after the UMI', ordered[17:30], inferred=True),
        role(f'{end} hairpin loop with dU and filled arm'),
    )


def concatemer_scene(circle):
    """Show one selected traversal bracketed by the repeated adapter region."""
    unit = tuple(replace(part, inferred=True) for part in complement_segments(circle.linear.segments))
    repeated = tuple(replace(part, name='Next ' + part.name) for part in unit)
    scene = Scene()
    scene.strand('concatemer', [*unit, *repeated],
                 label='INFERRED — regional single-stranded RCA concatemer')
    scene.note('concatemer', 'RCA alternates copies of the original strands. The repeated '
               'hairpin intervals carry copied UMIs. The exact PCR contacts remain open.')
    return scene

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('input',INITIAL,K.MOLECULAR,primary=True)
    def op(key,label,kind,reagent,product,oligos=(),*,state=None):
        nonlocal x
        enzyme=kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.PCR,S.DEPROTEINIZATION,S.TAGMENTATION,S.TRANSCRIPTION,S.REVERSE_TRANSCRIPTION,S.CHEMICAL_CONVERSION}
        c=g.input(key+'_stock',reagent,K.CATALYST if enzyme else K.CONDITION)
        inputs=[(x,R.TEMPLATE),(c,R.CATALYST if enzyme else R.CONDITION)]
        for i,a in enumerate(oligos):
            o=g.input(key+'_oligo_'+str(i),a,K.OLIGO,state=inventory_state(a),chemical_state=inventory_chemistry(a));inputs.append((o,R.STRUCTURAL))
        kw={'changes_molecule':False} if kind==S.GENERIC else {}
        if kind==S.MAGIC:kw['reason']='Actual published component; full source-specific molecular transition unassembled.'
        if kind==S.PCR:kw['geometry']=PCRGeometry.unavailable(x.state, reason='Fig. 1A assigns PCR priming to repeated adapter spacers in the recovered single-stranded RCA concatemer. The study does not map the two dual-index primer registers on an actual retained copy.')
        y=g.product(key+'_product',product,K.MOLECULAR,state=x.state if kind==S.GENERIC and state is None else state);g.react(key,label,kind,inputs,(y,),**kw);x=y
    def clean(key,label):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Physical source recovered preparation; carryover and recovery unquantified',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual source physically separated fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Physical workup, not a perfect molecular specificity assertion.');x=y
    def aliquot(key,label):
        nonlocal x
        y=g.product(key+'_used',label,K.MOLECULAR,state=x.state);r=g.product(key+'_rest','Physicalsource remainder; mass/fateunassigned',K.MOLECULAR,state=x.state);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,'Not implicitly discarded or counted as sequenced.'));x=y
    def qc(key,label):
        nonlocal x
        y=g.product(key+'_retained','Production preparation retained after independent analytical allocation',K.MOLECULAR,state=x.state);q=g.product(key+'_assay',label,K.QC,state=x.state);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,q));g.mark_terminal(Terminal(q.id,Disposition.QC,'Analytical aliquot; not returned to production.'));x=y
    insert = Segment("genomic insert", "N" * 24, placeholder=True)
    tail = Segment("3′ dA", "A", inferred=True)
    fragments = Scene.duplex([insert], label='Selected genomic restriction fragment')
    qc('input_quant','SourceQubit extractedDNAQC')
    op('digest','AluI/MluCIdouble digest37Covernight',S.DIGESTION,'SourceAluI/MluCI','Source restriction fragments and unprocessed DNA; genomic cleavage coordinates unassembled',state=fragments)
    clean('digest_clean','Source1.5xAMPure')
    tailed = Scene()
    tailed.strand("genomic strand", [insert, tail])
    tailed.anneal("reciprocal genomic strand", [insert, tail], to="genomic strand",
                  pair=(insert.name, insert.name), unpaired=(tail.name,))
    for strand in ("genomic strand", "reciprocal genomic strand"):
        tailed.overhang(strand, tail.name, polarity="3-prime", owner="substrate")
    op('endprep','SourceFig1A/main82 endrepair/dAtail; historicalkitinternalsunassembled',S.END_REPAIR,'SourceNEBNextUltraII;internalconditionsunreviewed','Sourceend-conditionedDNA plusunprocessedmolecules/reagents',state=tailed)
    cut_end = cut_hairpin_end(tail)
    hp = g.input('hairpin_oligo', 'P5_HP6N source ordering', K.OLIGO,
                 state=inventory_state('P5_HP6N'), chemical_state=inventory_chemistry('P5_HP6N'))
    cond = g.input('fold_conditions', '86 µL of 10 µM P5_HP6N in 0.1× TE; 95 °C for 5 min, then 37 °C for 5 min',
                   K.CONDITION)
    ordered = hairpin_sequence()
    prefix, uid = ordered[:11], ordered[11:17]
    stem, primer_tip = ordered[17:30], ordered[-13:]
    template_arm = [
        Segment('Fixed 5′ extension', prefix),
        Segment('UID extension', uid, placeholder=True, feature=feature('smm_uid', 'umi', 'random')),
        Segment('Template stem interval', stem, inferred=True),
    ]
    folded_view = Scene()
    folded_view.strand('Ordered 5′ arm', template_arm)
    folded_view.anneal('Same oligo 3′ arm', [Segment('3′ terminal stem interval', primer_tip, inferred=True)],
                       to='Ordered 5′ arm', pair=('3′ terminal stem interval', 'Template stem interval'))
    folded_view.note('Ordered 5′ arm', 'Local intramolecular pairing. The loop connects the displayed arms outside this view.')
    fold = g.product('folded_hp', 'Self-annealed P5_HP6N preparation', K.MOLECULAR,
                     state=folded_view, inferred=True)
    g.react('hairpin_fold', 'INFERRED — pair the hairpin stem before fill-in', S.FOLDING,
            ((hp, R.TEMPLATE), (cond, R.CONDITION)), (fold,))
    enzyme = g.input('hp_klenow', '10 U Klenow exo-minus', K.CATALYST)
    dntps = g.input('hp_dntp', '2 µL of 10 mM dNTP mix', K.MOLECULAR)
    fill_condition = g.input('hp_fill_conditions', '10 µL CutSmart buffer, 37 °C for 30 min', K.CONDITION)
    filled_end = Scene()
    filled_end.strand('Ordered 5′ arm', template_arm)
    copies = complement_segments(template_arm[:-1])
    filled_end.anneal(
        'Extended 3′ arm',
        [Segment('3′ terminal stem interval', primer_tip, inferred=True), *copies],
        to='Ordered 5′ arm', pair=('3′ terminal stem interval', 'Template stem interval'),
    )
    filled_end.note('Ordered 5′ arm', 'The daughter extension pairs across the UID and fixed prefix. '
                    'The same oligo connects the paired arms via the omitted loop.')
    filled = g.product('filled_hp', 'Selected filled hairpin end and other reaction products',
                       K.MOLECULAR, state=filled_end, inferred=True)
    g.react('hairpin_fill', 'Extend the hairpin 3′ arm along the protruding 5′ template', S.EXTENSION,
            ((fold, R.TEMPLATE), (enzyme, R.CATALYST), (dntps, R.STRUCTURAL),
             (fill_condition, R.CONDITION)), (filled,))
    c=g.input('hp_workup','SourceQIAquickNucleotideRemoval workup; finalelute100ulEB',K.CONDITION);pre=g.product('hp_preclean','Sourcephysicallyrecoveredfilledhairpin',K.MOLECULAR,state=filled.state,inferred=True);firstw=g.product('hp_first_waste','FirstNucleotideRemovalphysicalfractions',K.WASTE);g.react('hairpin_first_cleanup','SourcecleanupbeforeHpyCH4III',S.CLEANUP,((filled,R.TEMPLATE),(c,R.CONDITION)),(pre,firstw));g.discard(firstw,'Actualfirstadapterworkup.');e=g.input('hp_hpy','SourceHpyCH4III10U',K.CATALYST);cut=g.product('cut_hp_mix','Source cut adapter mixture, with selected fixed-site end shown',K.MOLECULAR,state=cut_end);g.react('hairpin_cut','INFERRED end — cut the filled hairpin with HpyCH4III',S.DIGESTION,((pre,R.TEMPLATE),(e,R.CATALYST)),(cut,));ready=g.product('ready_hp','Source recovered adapter preparation',K.ADAPTER,state=cut_end);w=g.product('hp_waste','SourceNucleotideRemovalphysicalfractions',K.WASTE);g.react('hairpin_workup','INFERRED end — recover the cut hairpin preparation',S.CLEANUP,((cut,R.TEMPLATE),(c,R.CONDITION)),(ready,w));g.discard(w,'Actualphysicalworkup; no perfectadapterpurityasserted.')
    backbone = Construct((
        *hairpin_interval('Left', cut_end),
        replace(insert, name='Selected original genomic strand'), replace(tail, name='Selected strand dA'),
        *hairpin_interval('Right', cut_end),
        replace(insert, name='Opposite original genomic strand'), replace(tail, name='Opposite strand dA'),
    ), name='INFERRED — selected sealed dumbbell from Fig. 1A')
    dumbbell = circularize_ssdna(backbone, five_prime_phosphate=True)
    enzyme=g.input('ligation_enzyme','HistoricalNEBNextUltraIIligase',K.CATALYST)
    y=g.product('ligated','Source dumbbell-like constructs with intact dU, plus partial and unligated products',
                K.MOLECULAR,state=dumbbell,inferred=True)
    g.react('ligation','INFERRED ends — ligate P5_HP6N hairpins to genomic DNA',S.LIGATION,
            ((x,R.TEMPLATE),(ready,R.STRUCTURAL),(enzyme,R.CATALYST)),(y,),
            geometry=AdapterLigationGeometry.known(
                'cohesive', x.state, ready.state,
                statement='Cleavage at the fixed 5′ ACAGT site on the filled hairpin '
                          'leaves a 3′ dT on the copied arm of the retained loop-bearing fragment. '
                          'The scene shows that local end and the genomic 3′ dA ends. '
                          'Individual cut and ligation products are unassigned.'))
    x=y
    clean('size','SourceAMPuredouble-sidedsize selection; ratiosunassigned')
    qc('qubit','SourceQubitdumbbellquantification')
    qc('bioanalyzer','SourceBioanalyzerHSQC')
    op('dilute','SourceD=M*N_A*2/10**25; intended~8amolDNAperul',S.GENERIC,'Diluentidentityandabsolutevolumenotassigned','Source dilutedligation preparation; no exactmoleculeyield guarantee')
    aliquot('rca_input','Source1ul dilutedtemplate into20ul pulseRCA; restretainedoutsidechosenreaction')
    g.annotate(DetailView(x.id, 'INFERRED — P5-RCA contact on one intact hairpin',
        'The printed P5-RCA sequence pairs to a fixed interval of the P5_HP6N hairpin. '
        'The contact retains the source deoxyuridine. Figure 1A places equivalent sites '
        'on both ends of a successful dumbbell; the view leaves actual occupancy and '
        'the complete sealed junctions open.', state=rca_contact()))
    rca_source = 'Published PMC8993124 Methods, line 138, pulse-RCA mix and cycle program'
    rca_primer = g.input('pulse_rca_oligo_0', 'P5-RCA primer', K.OLIGO,
                         state=inventory_state('P5-RCA'), source=rca_source)
    polymerase = g.input('pulse_rca_polymerase', 'BIORON strand-displacement polymerase HS',
                         K.CATALYST, source=rca_source)
    nucleotides = g.input('pulse_rca_nucleotides', 'Source dNTP mix',
                          K.MOLECULAR, source=rca_source)
    medium = g.input('pulse_rca_medium', 'Source buffer, magnesium chloride and water',
                     K.CONDITION, source=rca_source)
    program = g.input('pulse_rca_program', 'Source Methods cycle program including return to step 3',
                      K.CONDITION, source=rca_source)
    rca_product = g.product('pulse_rca_product', 'Pulse-RCA mixture with concatemer copies and retained material',
                            K.MOLECULAR, state=concatemer_scene(x.state), inferred=True, source=rca_source)
    g.react('pulse_rca', 'Copy the selected templates in the pulse-RCA reaction', S.EXTENSION,
            ((x, R.TEMPLATE), (rca_primer, R.STRUCTURAL), (polymerase, R.CATALYST),
             (nucleotides, R.NUCLEOTIDES), (medium, R.CONDITION), (program, R.CONDITION)),
            (rca_product,), source=rca_source)
    g.declare_reviewed_scope((rca_primer.id, polymerase.id, nucleotides.id, medium.id,
                              program.id, 'pulse_rca'), rca_source)
    x = rca_product
    clean('rca_clean','Source1.5xAMPure/elute23ulTE')
    copied_parts = x.state.strands['concatemer'].segs
    names = [part.name for part in copied_parts]
    start = names.index("Right stem interval after the UMI'")
    end = names.index("Selected original genomic strand'") + 1
    amplified = Scene.duplex([
        Segment('PCR-added end; sample index and exact boundary open', 'XXXX', placeholder=True),
        *copied_parts[start:end],
        Segment('Opposite PCR-added end and index; exact boundary open', 'XXXX', placeholder=True),
    ], label='INFERRED — selected amplified original-strand copy with its copied UMI')
    op('pcr', 'Amplify the recovered RCA preparation: 98 °C for 30 s, then cycles of '
       '98 °C for 10 s and 65 °C for 75 s (eight returns to the denaturation step), '
       'with a final 65 °C hold for 5 min',
       S.PCR, '25 µL NEBNext Ultra II Q5 Master Mix in the reported 50 µL total',
       'Individual amplified RCA copies with residual reaction components',
       ('P5 dual-index oligo; 1 µL inferred from the stated PCR total',
        'P7 dual-index oligo; 1 µL inferred from the stated PCR total'), state=amplified)

    g.add_source_item(SourceItem(
        'pcr_oligo_allocation', 'Published Methods, pulse-RCA product indexing PCR',
        'The paper gives a 50 µL total and lists 23 µL RCA product, 25 µL master mix and '
        '“1 µl of P5 and P7 dual index oligos.” Reading this as 1 µL for each oligo balances '
        'the total.'))
    g.cover_source_item(SourceCoverage('pcr_oligo_allocation', 'modelled', 'pcr'))
    clean('pcr_clean','Source0.7xAMPure/elute30ulTE')
    qc('final_quant','SourceQubitpostPCRquantification')
    run_source = 'Published PMC8993124 Methods, line 138, SMM-seq library preparation'
    # The scene follows the selected sample's molecules across pooling.
    # It does not assign that molecular state to independent peer stocks.
    others = g.input('other_libraries', 'Other independently prepared sample libraries',
                     K.LIBRARY, primary=True)
    pool = g.product('pool', 'Pool containing the retained selected sample and independent peer libraries', K.LIBRARY,
                     state=x.state, source=run_source)
    g.react('pool_samples', 'Pool the quantified sample libraries', S.POOL,
            ((x, R.TEMPLATE), (others, R.TEMPLATE)), (pool,), source=run_source)
    archive_source = 'Original SRA XML for SRR15669412, normal human hepatocyte L11'
    novaseq = g.input('novaseq', 'Illumina NovaSeq 6000 for the matched L11 sample',
                      K.CONDITION, source=archive_source)
    library = g.product('library', 'Library pool submitted to NovaSeq', K.LIBRARY,
                        state=pool.state, source=run_source)
    g.react('loading', 'Submit the pooled libraries for NovaSeq acquisition', S.GENERIC,
            ((pool, R.TEMPLATE), (novaseq, R.CONDITION)), (library,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((novaseq.id,), archive_source)
    g.declare_reviewed_scope(('pool_samples', pool.id, 'loading', library.id, others.id),
                             run_source)
    read_use = ('Trim adapters and low-quality bases, then align to the human reference. '
                'Retain read families for strand-aware variant analysis.')
    g.sequence(library, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
                                       read_lengths={'Read 1': 150, 'Read 2': 150},
                                       read_uses={'Read 1': read_use, 'Read 2': read_use},
                                       deposited_reads=(L11_DEPOSIT,),
                                       limitation=READOUT))
    g.declare_reviewed_scope((
        'digest', 'digest_stock', 'digest_clean', 'digest_clean_condition', 'endprep',
        'endprep_stock', 'fold_conditions', 'hairpin_cut', 'hairpin_fill',
        'hairpin_first_cleanup', 'hairpin_fold', hp.id, 'hairpin_workup', 'hp_dntp',
        'hp_fill_conditions', 'hp_hpy', 'hp_klenow', 'hp_workup', 'ligation',
        'ligation_enzyme', 'size', 'size_condition', 'qubit', 'bioanalyzer',
    ), 'Published PMC8993124 Fig. 1A and Methods line 136; named steps and materials.')
    g.declare_reviewed_scope((
        'dilute', 'dilute_stock', 'rca_input', 'rca_clean', 'rca_clean_condition',
        'pcr', 'pcr_oligo_0', 'pcr_oligo_1', 'pcr_stock', 'pcr_clean',
        'pcr_clean_condition', 'final_quant',
    ), run_source)
    g.declare_reviewed_scope(('input', 'input_quant'),
                             'Published PMC8993124 Methods, Human specimens and DNA isolation.')
    g.add_source_item(SourceItem(
        'pending', DEFERRED,
        'Exact P5/P7 oligo orders, their native PCR contacts, and remaining linked-source '
        'and molecular geometry are unresolved.'))
    return g


PAGE_FILE = 'smm-seq.html'


def retained_route(graph):
    from chemdraw import MolecularState, Workflow, workflow_panel

    start = graph.materials['digest_clean_kept']
    workflow = Workflow(MolecularState('Recovered hepatocyte DNA fragments', tuple(start.state.rows())),
                        track_graph=False)
    for key, title, caption in (
        ('endprep_product', 'Prepare both genomic ends for the hairpins',
         'End repair and dA tailing give the duplex a 3′ dA at each end.'),
        ('ligated', 'Join the hairpins to both ends',
         'Each hairpin contributes a six-base UMI. The successful seal gives one continuous '
         'backbone through both original genomic strands.'),
        ('pulse_rca_product', 'Copy successive passes around the dumbbell',
         'The copied strand alternates between the two genomic strands. Copied hairpin regions '
         'carry the UMI sequence into each repeat.'),
        ('pcr_product', 'Amplify individual original-strand copies',
         'The selected duplex retains a copied hairpin UMI and one genomic strand’s '
         'sequence. The indexing PCR adds sample indexes at unresolved junctions.'),
        ('library', 'Recover the selected library for sequencing',
         'The sequenced pool includes this library and independent sample libraries. '
         'The drawn duplex follows the selected hepatocyte sample.'),
    ):
        output = graph.materials[key]
        workflow.react(title, output.state.rows(), name=title, note=caption)
    return workflow_panel(workflow)


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head
    from protocol_graph import AnnotationSlot
    from protocol_views import deposited_read_layouts, render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    terminal = "library"
    plan = graph.sequencing[terminal]
    return "\n".join((
        head('SMM-seq'), '<main class="wrap"><h1>SMM-seq</h1>',
        '<p><a href="01_smm-seq.html">Research notes</a></p>',
        '<p>SMM-seq looks for rare variants by comparing copies of both original DNA strands.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table(tuple(
            read_spec(read, plan.read_lengths[read],
                      'One genomic mate used for alignment and strand-family comparison', 'include')
            for read in plan.acquired_roles
        ), 'The matched human hepatocyte L11 archive records two fixed 150-base reads on NovaSeq 6000.'),
        '<p>' + plan.limitation + '</p>',
        '<p>The Results describe repeated denaturation during pulse-RCA. The Methods loop '
        'returns to annealing, leaving the intended cycle history open.</p>',
        '<h2>From the recovered genomic fragments to the SMM library</h2>',
        retained_route(graph),
        '<details><summary>Matched L11 sequencing archive</summary>',
        deposited_read_layouts(plan), '</details>',
        '<details><summary>Full retained preparation</summary>',
        '<p>The indexing-PCR volume balances with separate P5 and P7 aliquots. '
        'The two volumes are inferred from the source total. Exact primer oligos and their registers remain open.</p>',
        workflow_panel(workflow_from_protocol_graph(graph, terminal)),
        '</details>',
        '<details><summary>Independent P5_HP6N hairpin preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'ready_hp')),
        '</details>',
        '<details><summary>Conditional pulse-RCA primer contact</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        "</main>",
    ))


def selftest():
    import xml.etree.ElementTree as ET

    from checks import Check
    c=Check();g=protocol_graph()
    c('PulseRCAreceivesselecteddilutionaliquot',g.steps['pulse_rca'].inputs[0].material,'rca_input_used')
    c('USERnotinsertedintoSMMroute',any('user'in k.lower() for k in g.steps),False)
    c('PCRusescleanedRCAproducts',g.steps['pcr'].inputs[0].material,'rca_clean_kept')
    c('Actualtemplate remainder retained',g.terminals['rca_input_rest'].disposition,Disposition.UNRESOLVED)
    c('Sourcehairpinwholeorderingtranscription',hairpin_sequence(),'TCTTCTACAGTNNNNNNAGATCGGAAGAGCACACGTCTGAACTCCAGTCUACACTCTTTCCCTACACGACGCTCTTCCGATCT')
    c('SourceRCAprimertranscription',RCA_PRIMER,'GTAGGGAAAGAGTGTAGACTGGAGTTC')
    from checks import Source,have
    from storage import sources_root
    import re
    src=Source(sources_root()/'smm-seq__10.1126+sciadv.abm3259'/'sciadv.abm3259_PMC8993124.xml.txt','Publishedmain136/fullhairpin')
    if have(c,src,label='Publishedwholehairpin'):
        t=src.path.read_text();raw=t.split('5′-TCTTC',1)[1].split('-3′',1)[0];raw='TCTTC'+raw;raw=re.sub(r'\s+','',raw).replace('/ideoxyU/','U');c('Wholemodifiedhairpin source transcription',hairpin_sequence(),raw)
    repeat = g.materials['pulse_rca_product'].state.strands['concatemer'].segs
    c('Each RCA traversal preserves both adapter UMI intervals',
      [part.feature.id for part in repeat if part.feature],
      ['right_smm_uid', 'left_smm_uid', 'right_smm_uid', 'left_smm_uid'])
    library = g.materials['library'].state.strands['top'].segs
    core = library[1:-1]
    start = repeat.index(core[0])
    c('Selected sequenced duplex retains the same contiguous insert and UMI interval',
      core, repeat[start:start + len(core)])
    archive = Source(src.path.parent / 'sra-SRR15669412-full.xml',
                     'Original SRA XML for the matched L11 sample')
    if have(c, archive, label='Matched L11 SRA record'):
        record = ET.parse(archive.path)
        c('L11 sample and instrument recorded in the matched archive',
          (record.find('.//SAMPLE').get('alias'), record.findtext('.//PLATFORM/*/INSTRUMENT_MODEL')),
          ('DS2_L11', 'Illumina NovaSeq 6000'))
        reads = record.findall(f".//RUN[@accession='{L11_DEPOSIT.accession}']/Statistics/Read")
        c('Matched archive stores fixed 150-base mates',
          [(read.get('average'), read.get('stdev')) for read in reads],
          [(str(length), '0') for _, length in L11_DEPOSIT.reads])
    c('Private partial model cannot be publicly promoted',bool(g.publication_problems()),True)
    c.report()
if __name__=='__main__':selftest()
