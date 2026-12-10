"""FOODIE bulk library preparation and separate source single-cell adapter component.

The local single-cell duplexes are not the identities of the bulk Vazyme stock.
Protein production and whole occupied chromatin geometry remain outside the graph.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, revcomp, feature, workflow_from_protocol_graph, workflow_panel
import nextera as nx
from nextera import ME
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,DetailView,SourceItem,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry, PCRPrimer
P5_TAIL='GGAGTGGTAGGTGTGGG'
P7_TAIL='GGGAGTGAGGTGAGGTG'
TN5_BC1='TATATTGTGAG'
PAGE_FILE = 'foodie.html'
TRUEPREP_REFERENCE = 'https://cellagentech.com/content/product_files/Vazyme/TD501_TD502_TD503_TruePrep_DNA_Library_Prep_Kit_V2.pdf'
AUTHORITY='PublishedPMC11670102main184–188/282–300; publishedSI TableS2 actualPDFp6(printed38). Two originals, preprint excluded.'

def single_cell_adapter(which):
    """Source TableS2 local duplex, not a full integration state or bulk recipe."""
    if which not in ('p5','p7_1'):raise ValueError('Only the two source-selected TableS2 rows are assembled here')
    tail=P5_TAIL if which=='p5'else P7_TAIL
    segs=[Segment('cytosine-depleted handle',tail)]
    if which=='p7_1':segs.append(Segment('source Tn5 barcode1',TN5_BC1,feature=feature('foodie.tn5.bc1','cell_barcode','fixed',group='foodie.cell',part='tn5_round')))
    segs.append(Segment('ME',ME))
    s=Scene();s.strand('transferred',segs,mod3='OH')
    s.anneal('nontransferred',[Segment('sourceMEcomplement',revcomp(ME))],to='transferred',pair=('sourceMEcomplement','ME'),mod5='P')
    return s

def single_cell_orderings():
    return {'p5':P5_TAIL+ME,'p7_1':P7_TAIL+TN5_BC1+ME,'nontransferred':'/5Phos/'+revcomp(ME)}

def single_cell_loading_graph():
    """Represent the selected barcode contribution to one source loading well."""
    source = "Published FOODIE for Single Cells Methods and SI Appendix Table S2"
    graph = ProtocolGraph("High-throughput single-cell FOODIE adapter loading",
                          authority=source, required_output=Disposition.STORED)
    adapter = graph.input("barcode_duplex", "Table S2 P7-Tn5-1 adapter duplex", K.ADAPTER,
                          state=single_cell_adapter("p7_1"), primary=True, source=source)
    enzyme = graph.input("loading_tn5", "Tn5 for the single-cell loading well", K.MOLECULAR,
                         source=source)
    assembly = graph.product("loaded_well", "Tn5 assembly carrying the barcode 1 adapter",
                              K.MOLECULAR, state=adapter.state, source=source)
    graph.react("load_barcode", "Assemble the barcode 1 adapter with Tn5",
                S.BINDING, ((adapter, R.TEMPLATE), (enzyme, R.STRUCTURAL)),
                (assembly,), source=source)
    graph.mark_terminal(Terminal(
        assembly.id, Disposition.UNRESOLVED,
        "This view ends at loading. The occupied integration geometry and downstream library are open.",
    ))
    return graph


def bulk_pcr_precursor(*,preamplified=False):
    """Regional library view. The historical bulk oligo bodies remain unresolved."""
    sc=Scene()
    native=(
        Segment('first native adapter region','[bulk adapter end]',placeholder=True),
        Segment('original genomic fragment','[original genomic DNA]',placeholder=True),
        Segment('second native adapter region','[opposite bulk adapter end]',placeholder=True),
    )
    sc.strand('native',native,label='Representative original adapter-bearing template')
    if preamplified:
        daughter=(
            Segment('forward primer-derived region','[forward primer-derived end]',placeholder=True),
            Segment('copied insert', 'XXXXXXXX', placeholder=True,
                    note='Representative paired PCR insert; display width is schematic.'),
            Segment('reverse primer-derived region','[opposite primer-derived end]',placeholder=True),
        )
        sc.strand('daughter', daughter, label='Representative amplified duplex')
        complement = complement_segments(daughter)
        sc.anneal('daughter complement', complement, to='daughter',
                  pair=(complement[1].name, daughter[1].name),
                  unpaired=(complement[0].name, complement[2].name))
    return sc

def trueprep_reference_contacts():
    """Check the named primer family on a separate end-completed TruePrep reference duplex."""
    template = Construct((
        Segment("TruePrep N5-facing adapter", nx.ADAPTOR_S5, "r1", inferred=True),
        Segment("Representative paired genomic insert", "N" * 24, placeholder=True),
        Segment("TruePrep N7-facing adapter complement", revcomp(nx.ADAPTOR_S7), "r2", inferred=True),
    ), name="Reference TruePrep duplex after end completion")
    n5 = PCRPrimer("N5 3′ contact", nx.S5, anneal_nt=len(nx.S5), inferred=True)
    n7 = PCRPrimer("N7 3′ contact", nx.S7, anneal_nt=len(nx.S7), inferred=True)
    return PCRGeometry.exact(
        template, n5, n7,
        statement="TruePrep V2 manual Library Structure and §2.2, on the selected reference "
                  "duplex. The bulk FOODIE S111 adapter sequences and contacts remain open.",
    )


def render_page():
    import seqprimers as sp
    from chemdraw import panel
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations

    graph = protocol_graph()
    plan = graph.sequencing['library']
    return "\n".join((
        head(graph.name), '<main class="wrap"><h1>FOODIE</h1>',
        '<p><a href="01_foodie.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The two genomic mates show where the original DNA was accessible to '
        'deamination. Lower conversion relative to flanking sequence supports a '
        'footprint. Protein identity requires additional evidence, especially when '
        'different proteins recognize similar motifs.</p>',
        sp.read_spec_table(
            (sp.read_spec(role, plan.read_lengths[role],
                          'Genomic sequence used to call cytosine conversion after alignment',
                          'include') for role in plan.acquired_roles),
            plan.limitation,
        ),
        panel(graph.materials['library'].state.rows(), cls='long',
              caption='Bulk regional library model. The adapter bodies, index '
                      'and occupied primer sites remain open.'),
        '<h2>From the recovered DNA to the bulk sequencing library</h2>',
        '<p>The separate qPCR aliquot informs when to stop amplifying the '
        'remaining production material. The retained library is the '
        'size-selected fraction above 200 bp.</p>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'size_select_kept', stop_steps={'remaining_components'})),
        '<details><summary>Fresh-cell archive and footprint interpretation</summary>',
        '<p>The study archive lists K562_fresh R1 and R2 as a bulk pair. '
        'It lists GM12878 fresh, fixed and cooperativity experiments separately. '
        'The filename pair identifies the archived K562 sample. The 150-base '
        'acquisition specification comes from the article.</p>',
        '<p>The analysis trims the raw mates, maps the reads and removes duplicates '
        'before calling conversion. It uses a separate naked-DNA control to normalize '
        'sequence-context effects.</p>',
        '<p><a href="https://foodie.sunneyxielab.org/downloads">Study archive</a> · '
        '<a href="https://doi.org/10.1073/pnas.2425203122">Footprint interpretation commentary</a></p>',
        '</details>',
        '<details><summary>Full bulk preparation and separate component references</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "bulk_transposome")),
        workflow_panel(workflow_from_protocol_graph(graph, "library")),
        '<h3>Separate single-cell adapter loading</h3>',
        workflow_panel(workflow_from_protocol_graph(single_cell_loading_graph(), "loaded_well"),
                       reference=True),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        f'<p><a href="{TRUEPREP_REFERENCE}">TruePrep reference</a></p></details></main>',
    ))


def protocol_graph():
    g=ProtocolGraph('FOODIE selected fresh-cell bulk library',authority=AUTHORITY,representation='published_instance')
    x=g.input('cells','Source30000freshK562orGM12878cells; actualchosenlineunassigned, noheatshock/fixationbranchmerged',K.BIOLOGICAL,primary=True)
    def inp(k,label,kind=K.CONDITION,role=R.CONDITION,**kw):return(g.input(k,label,kind,**kw),role)
    def op(k,label,kind,inputs=(),product='Source mixture with incomplete/unreacted/off-target and carryover classes; quantities/occupancy unassigned',state=None,**kw):
        nonlocal x
        y=g.product(k+'_product',product,K.MOLECULAR,state=state)
        if kind==S.GENERIC:kw['changes_molecule']=False
        g.react(k,label,kind,((x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);x=y
    def clean(k,label,*,state=None):
        nonlocal x
        y=g.product(k+'_kept','Actualsourcephysicallyretainedfraction; imperfectrecovery/carryover unassigned',K.MOLECULAR,state=state);w=g.product(k+'_removed','Actualsourceaspirated/removedworkupfractions',K.WASTE)
        g.react(k,label,S.CLEANUP,((x,R.TEMPLATE),inp(k+'_conditions',label)),(y,w));g.discard(w,'Physicalworkup, notperfectmolecularspecificity');x=y
    clean('cell_pellet', 'Collect the starting cells by centrifugation at 450 × g for 5 min')
    clean('cell_wash', 'Wash the cell pellet in an equal volume of cold 1× PBS and '
          'recover the washed cells at 500 × g for 5 min at 4 °C')
    op('permeabilize', 'Permeabilize washed cells in cold detergent-containing buffer',
       S.PERMEABILIZATION,
       (inp('perm_conditions', 'Source cold Tris/NaCl/MgCl₂ buffer with IGEPAL CA-630, '
            'Tween-20 and digitonin'),),
       product='Permeabilized cell suspension containing nuclei and soluble material')
    clean('nuclei', 'Immediately pellet the nuclei at 550 × g for 5 min at 4 °C and '
          'remove the supernatant')
    bulk = g.input('s111_stock', 'Vazyme S111 enzyme source named in the bulk Methods',
                   K.MOLECULAR)
    tn = g.product('tn5_enzyme', 'Tn5 protein for loading from S111', K.MOLECULAR)
    tb = g.product('tn5_stock_buffer', 'Copresent conditions of the S111 enzyme preparation',
                   K.CONDITION)
    g.react('transposome_components', 'Identify the enzyme and conditions of the S111 stock',
            S.GENERIC, ((bulk, R.TEMPLATE),), (tn, tb), changes_molecule=False)
    ad = g.input('tn5_adapters', 'Bulk adapter contribution, ordered strands and source unassigned',
                 K.ADAPTER)
    loaded = g.product('bulk_transposome', 'Bulk adapter-bearing transposase preparation',
                       K.CATALYST, inferred=True)
    loaded_adapter = g.product('bulk_loaded_adapters', 'Adapter contribution in the same loaded preparation',
                               K.ADAPTER, inferred=True)
    g.react('bulk_adapter_loading', 'INFERRED — adapter-bearing bulk transposase input',
            S.BINDING, ((ad, R.TEMPLATE), (tn, R.STRUCTURAL), (tb, R.CONDITION)), (loaded, loaded_adapter),
            source='Published FOODIE bulk Tagmentation reaction; Bai et al. 2024, '
                   'NanoStrand-seq Methods, Preparation of transposon complex (S111-01 comparison).',
            reason='A contemporary S111-01 workflow uses separate adapters. '
                   'The FOODIE loading provider, order and conditions remain open.')
    op('tagment', 'Tagment permeabilized nuclei with the S111 preparation', S.TAGMENTATION,
       ((loaded, R.CATALYST), (loaded_adapter, R.STRUCTURAL),
        inp('tag_conditions', 'Source TD, PBS and digitonin reaction conditions')),
       reason='Exact loaded oligos, occupied chromatin and fragment ends remain unresolved.',
       product='Tagged and unreacted chromatin with other reaction components')
    op('tag_dilute', 'Add ice-cold RSB after tagmentation', S.GENERIC,
       (inp('cold_rsb', 'Source 100 µL ice-cold RSB'),),
       product='Diluted tagged-nuclei suspension before centrifugation')
    clean('tag_stop', 'Pellet the nuclei at 550 × g for 5 minutes at 4 °C and remove the supernatant')
    op('deaminate','SourcepreparedDddB inDRB37C10min; selectedfreshbulkroute',S.CHEMICAL_CONVERSION,(inp('dddb','SourcepreparedDddB catalyst; proteinproductionoutsidegraph',K.CATALYST,R.CATALYST),inp('deamination_condition','Source5ul2xDRB+5ulpreparedDddBstock; wholechromatinoccupancy/productdistributionunassembled')),
       product='Sourcecytosine-to-uracil DNAclasses plusprotected/incompletelydeaminatedtemplates; chemicalU isNOT DNA-T')
    clean('dna_clean','SourceZymoDNACleanConcentrator5purification',state=bulk_pcr_precursor())
    # Actual source prepared PCR mix, including two catalysts and structural nucleotides/primers.
    mix=g.input('pcr_mix','SourcepreparedQ5U/Bst3/Nexteraprimerreactionstock',K.MOLECULAR)
    e=g.product('q5u','Source1xQ5Umastermixpolymerasecomponent',K.CATALYST);bs=g.product('bst3','SourceBst3.0component .08Uul',K.CATALYST);nts=g.product('pcr_nts','NucleotidecomponentofsamepreparedPCRstock; doseunassigned',K.MOLECULAR);f=g.product('pcr_forward','Source1.25uMNexteraforwardprimer, exactbulkwholebodyunassembled',K.OLIGO);rev=g.product('pcr_reverse','Source1.25uMNexterareverseprimer, exactbulkwholebodyunassembled',K.OLIGO);buf=g.product('pcr_buffer','ConditioncomponentofsamePCRstock',K.CONDITION)
    g.react('pcr_components','Componentrepresentationofsameactualpreparedstock, noextramolecularadditions',S.GENERIC,((mix,R.TEMPLATE),),(e,bs,nts,f,rev,buf),changes_molecule=False)
    op('preamp','Source65C5min/80C12min/98C2min then5cycles98C15s/60C30s/72C1min',S.PCR,((e,R.CATALYST),(bs,R.CATALYST),(nts,R.STRUCTURAL),(f,R.STRUCTURAL),(rev,R.STRUCTURAL),(buf,R.CONDITION)),geometry=PCRGeometry.unavailable(x.state,reason='The cleaned original adapter-bearing DNA enters bulk PCR. Exact historical adapter arms and primer binding sites remain unresolved.'),state=bulk_pcr_precursor(preamplified=True),product='SourcepreamplifiedDNA/copyclasses andcopresentprimers/nucleotides/catalysts; originalU-containingtemplates mayremain')
    g.annotate(DetailView(
        "preamp", "INFERRED — two contacts on an end-completed TruePrep reference",
        "The TruePrep V2 comparator guide lists the adapter-facing regions in Library Structure "
        "and the N5/N7 primer families in §2.2. The two terminal footprints face one another "
        "across the representative insert. This view does not assign the bulk S111 oligos, "
        "sample-index tails, or the end-completion state just before the study's first PCR cycle.",
        state=trueprep_reference_contacts(),
    ))
    production=g.product('remaining_pcr','Actualremainingpreamplifiedreactionafteraliquotsampling; volumeunassigned',K.MOLECULAR,state=x.state);qc=g.product('qpcr_aliquot','ActualcollectedqPCRaliquot; volumeunassigned',K.MOLECULAR,state=x.state)
    cycle_source = 'Published FOODIE Library amplification, PMC11670102 JATS line 294.'
    g.react('qpcr_split', 'Withdraw an analytical aliquot after five production cycles',
            S.SPLIT, ((x, R.TEMPLATE),), (production, qc),
            changes_molecule=False, source=cycle_source)
    qf = g.input('qpcr_forward', 'Analytical qPCR forward-primer contribution', K.OLIGO)
    qr = g.input('qpcr_reverse', 'Analytical qPCR reverse-primer contribution', K.OLIGO)
    qmix = g.input('qpcr_mix', 'Analytical qPCR polymerase contribution', K.CATALYST)
    qout = g.product('qpcr_products', 'Analytical amplification products', K.MOLECULAR)
    g.react('qpcr', 'Amplify the separate aliquot to monitor production cycling',
            S.PCR, ((qc, R.TEMPLATE), (qf, R.STRUCTURAL), (qr, R.STRUCTURAL),
                    (qmix, R.CATALYST)), (qout,),
            geometry=PCRGeometry.unavailable(
                qc.state, reason='The source specifies analytical qPCR after preamplification. '
                                 'Exact analytical primer orders and product geometry remain open.'))
    assay = g.product('qpcr_assessment', 'Measured analytical qPCR fraction', K.QC)
    cycles = g.product('additional_cycles', 'Additional cycle count selected by qPCR', K.CONDITION)
    g.react('assess_qpcr', 'Use the 20-cycle analytical qPCR to set remaining production cycles',
            S.GENERIC, ((qout, R.TEMPLATE),), (assay, cycles),
            changes_molecule=False, source=cycle_source)
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Analytical fraction from the separate qPCR.'))
    x = production
    template=g.product('remaining_template','Templatecomponentofsamereactionremainder',K.MOLECULAR,state=production.state);ce=g.product('remaining_enzymes','Co-retainedQ5U/Bst3catalysts fromsamereaction, activityunassigned',K.CATALYST);cn=g.product('remaining_nts','Co-retainednucleotidesfromsamereaction, amountsunassigned',K.MOLECULAR);cb=g.product('remaining_buffer','Co-retainedconditioncomponentofsamereaction',K.CONDITION)
    remaining_forward = g.product('remaining_forward', 'Forward primer in the same reaction remainder', K.OLIGO)
    remaining_reverse = g.product('remaining_reverse', 'Reverse primer in the same reaction remainder', K.OLIGO)
    g.react('remaining_components', 'Identify co-present contributions in the PCR remainder',
            S.GENERIC, ((production, R.TEMPLATE),),
            (template, ce, cn, remaining_forward, remaining_reverse, cb), changes_molecule=False)
    x = template
    op('complete_pcr', 'Continue amplification after removing the qPCR aliquot', S.PCR,
       ((ce, R.CATALYST), (cn, R.STRUCTURAL), (remaining_forward, R.STRUCTURAL),
        (remaining_reverse, R.STRUCTURAL), (cb, R.CONDITION), (cycles, R.CONDITION)),
       geometry=PCRGeometry.unavailable(
           x.state, reason='The actual retained mixture supplies original templates and '
                           'preamplified daughters. Historical primer sites and the '
                           'sample-specific cycle count remain unresolved.'),
       state=bulk_pcr_precursor(preamplified=True),
       product='Amplified duplexes and other retained PCR material')
    size_source = 'Published FOODIE Methods line 294; Zymo D4080 Single Size Selection, pp. 3–4'
    clean('size_bind', 'INFERRED kit reference — retain the selected >200 bp library on the column',
          state=x.state)
    clean('size_wash', 'INFERRED kit reference — wash the library retained on the column',
          state=x.state)
    clean('size_select', 'INFERRED kit reference — elute the size-selected library',
          state=x.state)
    g.declare_reviewed_scope(
        ('size_bind_conditions', 'size_bind', 'size_wash_conditions', 'size_wash',
         'size_select_conditions', 'size_select'), size_source,
    )
    run_source = 'Published FOODIE Methods line 294, Library amplification'
    g.declare_reviewed_scope(
        ('dna_clean', 'dna_clean_conditions', 'pcr_mix', 'pcr_components', 'preamp',
         'qpcr_split', 'qpcr', 'qpcr_forward', 'qpcr_reverse', 'qpcr_mix',
         'assess_qpcr', 'remaining_components', 'complete_pcr'),
        run_source + '. Stock classes, separate analytical qPCR and same-reaction '
                     'retentate only. Exact bulk primer orders and binding sites remain open.')
    platform = g.input('bulk_illumina_platform', 'Illumina paired-end platform, model unassigned',
                       K.CONDITION, source=run_source)
    lib = g.product('library', 'Size-selected ordinary bulk FOODIE library at submission',
                    K.LIBRARY, state=x.state)
    g.react('load', 'Submit the selected bulk library for paired-end sequencing', S.GENERIC,
            ((x, R.TEMPLATE), (platform, R.CONDITION)), (lib,), changes_molecule=False,
            source=run_source)
    g.declare_reviewed_scope((platform.id, 'load', lib.id), run_source)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        limitation='The ordinary bulk route reports paired 150-base reads. '
                   'Bulk primer sites, sample indexes and separate index acquisition remain unassigned.',
    ))
    g.add_source_item(SourceItem('branches','CustomTableS2singlecellTn5oligosareknownlocalcomponents butnotidentitiesofbulkS111stock.','High-throughputbranch96tagwells/pool/deaminate/10nucleipersecondwell/indexPCRwithcustomprimers remainsoutside selectedbulkgraph. Mainliteral10mMprimer/dosesnottransferredtobulk.'));return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    single_cell_adapter('p5');single_cell_adapter('p7_1')
    c('Onlycustomtail/indexdepletednotME','C'not in P5_TAIL+P7_TAIL+TN5_BC1 and'C'in ME,True)
    c('SourceTn5barcode1length',len(TN5_BC1),11)
    c('Deaminationfollowssourcepelletworkup',g.steps['deaminate'].inputs[0].material,'tag_stop_kept')
    c('ActualqPCRsampletakenafter5cyclepreamp',g.steps['qpcr_split'].inputs[0].material,'preamp_product')
    c('Productioncontinuesfromactualremainder',g.steps['remaining_components'].inputs[0].material,'remaining_pcr')
    c('NoadditionalpreparedstockincontinuedPCR',g.steps['complete_pcr'].inputs[1].material,'remaining_enzymes')
    c('qPCRaliquotisQC',g.terminals['qpcr_assessment'].disposition,Disposition.QC)
    c('Bulkadapterisnotborrowedcustomcomponent',g.materials['tn5_adapters'].state,None)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'pnas.2423270121_supp_pnas.2423270121.sapp.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1073/pnas.2423270121')):
        t=''.join(p.read_text().split())
        for k,v in single_cell_orderings().items():c('Publishedwholelocaladapter '+k,v.replace('/5Phos/','') in t,True)
    c('Privatepartial',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
