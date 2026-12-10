"""Bounded, source-local molecular workflow; not a complete protocol review."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Row, Scene, Segment, Workflow, complement_segments,
                     feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SequencingPlan, Terminal, Disposition, SourceItem
from pcr import PCRGeometry, PCRPrimer
from page import head, info
PAGE_FILE='chem.html'

def unknown_template(label):
    return Construct([Segment(label,'X'*30,placeholder=True)])

def clean(g,key,material,label,selection,kind=K.MOLECULAR):
    sel=g.input(key+'_selection',selection,K.SELECTION)
    kept=g.product(key+'_kept',label,kind,state=material.state,inferred=material.inferred)
    waste=g.product(key+'_waste','Separated material from '+key,K.WASTE)
    g.react(key,label,S.CLEANUP,((material,R.TEMPLATE),(sel,R.SELECTION)),(kept,waste))
    g.discard(waste,'Removed only at this source-described physical separation; recovery is not predicted')
    return kept

def pcr(g,key,template,forward,reverse,label,conditions,*,state=None,geometry=None,extra_primers=()):
    f=g.input(key+'_forward',forward,K.OLIGO)
    r=g.input(key+'_reverse',reverse,K.OLIGO)
    cat=g.input(key+'_enzyme',conditions,K.CATALYST)
    out=g.product(key+'_product',label,K.MOLECULAR,state=state)
    g.react(key,label,S.PCR,((template,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),
        *((primer,R.STRUCTURAL) for primer in extra_primers),(cat,R.CATALYST)),(out,),
        geometry=geometry or PCRGeometry.unavailable(
            template.state or unknown_template('unassigned target sequence'),
            reason='This capped model does not assign the study-specific target substrate and complete primer-pool landing geometry.'))
    return out

def aliquot(g,key,material,label):
    selected=g.product(key+'_selected',label,K.MOLECULAR,state=material.state)
    remainder=g.product(key+'_remainder','Untransferred '+key+' material',K.MOLECULAR,state=material.state)
    g.react(key,label,S.SPLIT,((material,R.TEMPLATE),),(selected,remainder),changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'The source specifies an aliquot; remaining reaction material is not claimed discarded.'))
    return selected
SOURCE='https://doi.org/10.1038/nbt.2938; Online Methods, PCR primer design, Supplementary Figure1'
TITLE='Single-cell TCR/phenotype sequencing (Han)'
LIMIT='Plate, row and column barcodes link separate TCR and phenotype molecules from the same well. The diagram tracks representative products. The complete multiplex target and primer coverage remains open.'
HANDLE5='CCAGGGTTTTCCCAGTCACGAC'
HANDLE3='AGCGGATAACAATTTCACACAGGA'
GATA3_FIRST = ('GACGCGGCGCAGTACCCGCT', 'GGAGAAGGGGCTGAGATTCCAG')
PE_ORDERS = (
    'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT',
    'AAGCAGAAGACGGCATACGAGATCGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATCT',
)
CORRIGENDUM = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC5800857/'
TCRA_COLUMN_CONTACT = 'GTCACTGGATTTAGAGTCTCTCAG'
def barcode_components():
    return [Segment(name,'N'*5,'cbc',placeholder=True,
        feature=feature('han.cell.'+part,'cell_barcode','combinatorial',group='han.cell',part=part))
        for name,part in (('plate barcode','plate'),('row barcode','row'),('column barcode','column'))]


def indexed_duplex(phenotype):
    """Selected Figure 1 barcoding product after copying the Table 3 PE primers."""
    plate, row, column = barcode_components()
    pe_forward, pe_reverse = (Segment(f'PEprimer{n}', order)
                              for n, order in enumerate(PE_ORDERS, start=1))
    right_contact = HANDLE3 if phenotype else TCRA_COLUMN_CONTACT
    reverse_arm = [
        pe_reverse,
        Segment('column primer variable prefix', 'NN', placeholder=True),
        column,
        Segment('reverse barcoding primer contact', right_contact),
    ]
    return Scene.duplex([
        pe_forward,
        Segment('plate-row primer variable prefix', 'NN', placeholder=True),
        plate,
        Segment('plate–row spacer', 'GA'),
        row,
        Segment('nested forward handle', HANDLE5),
        Segment('phenotype insert' if phenotype else 'TCRα insert', 'X' * 24, placeholder=True),
        *complement_segments(reverse_arm),
    ], label='INFERRED — phenotype branch duplex' if phenotype else
             'INFERRED — TCRα branch duplex')


def gata3_first_product(forward, reverse):
    scene = Scene.duplex([
        forward,
        Segment('GATA3 cDNA interior', 'X' * 24, placeholder=True),
        Segment('GATA3 first-PCR primer B copy', revcomp(reverse.top), inferred=True),
    ], label='Selected GATA3 first-PCR duplex')
    scene.strand('TCR and other phenotype products', [
        Segment('Other first-round amplicons', '[TCR and other phenotype amplicon classes]',
                placeholder=True),
    ], label='Other classes in the same first-PCR mixture')
    return scene


def barcoding_geometry(phenotype):
    # The sites are the nested reaction's retained handles, before cell tags are added.
    right = (Segment("copied phenotype reverse handle", revcomp(HANDLE3), inferred=True)
             if phenotype else Segment("nested C region", "[C region]", placeholder=True))
    template = Construct([
        Segment("common forward handle", HANDLE5, inferred=True),
        Segment("transcript interval", "X" * 24, placeholder=True),
        right,
    ], name="INFERRED nested PCR duplex")
    forward = PCRPrimer("plate/row primer contact", HANDLE5, len(HANDLE5))
    if phenotype:
        reverse = PCRPrimer("column primer contact", HANDLE3, len(HANDLE3))
        return PCRGeometry.exact(
            template, forward, reverse,
            statement="INFERRED — the two common handles on the nested phenotype "
                      "duplex match the terminal contacts of the barcoding primers. "
                      "Barcodes and Illumina tails are omitted from this contact view.")
    return PCRGeometry.regional(
        template, forward, reverse_pool="Cα/Cβ column primers",
        reverse_region="nested C region",
        statement="INFERRED — the nested V primer adds the common forward handle. "
                  "The column primer contacts a further nested C-region site, "
                  "whose register remains unassigned.")


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    cell=g.input('cell','Sorted single T cell in RT-PCR buffer',K.BIOLOGICAL,primary=True)
    v=g.input('rt_forward','TCR V-region primers, 0.06 µM each in the first reaction',K.OLIGO,
              source=CORRIGENDUM)
    r=g.input('rt_reverse','TCR C-region primers, 0.3 µM each in the first reaction',K.OLIGO)
    phenotype_views = []
    for direction, order in zip(('forward', 'reverse'), GATA3_FIRST):
        primer_view = Scene()
        primer_view.strand('GATA3 ordering', (Segment(f'GATA3 {direction} primer', order),),
                           label=f'Selected Table 2 GATA3 {direction} component')
        phenotype_views.append(primer_view)
    phenotype_f = g.input('rt_phenotype_forward', 'Phenotype forward primers, 0.1 µM each',
                           K.OLIGO, state=phenotype_views[0])
    phenotype_r = g.input('rt_phenotype_reverse', 'Phenotype reverse primers, 0.1 µM each',
                           K.OLIGO, state=phenotype_views[1])
    rt=g.input('rt_enzyme','Qiagen OneStep RT-PCR enzyme mix',K.CATALYST)
    cdna=g.product('cdna','First-strand TCR and phenotype cDNA in original well',K.MOLECULAR,
                   state=unknown_template('unassigned cell transcript-derived cDNA'))
    carried_primers = tuple(
        g.product(primer.id+'_carried', primer.label+' carried into PCR in the same well',
                  K.OLIGO, state=primer.state)
        for primer in (v,r,phenotype_f,phenotype_r)
    )
    carried_mix = g.product('rt_mix_carried','OneStep enzyme mix carried into PCR',K.CATALYST)
    g.react('rt','Reverse transcribe sorted-cell transcripts in the assembled multiplex well',
        S.REVERSE_TRANSCRIPTION, ((cell,R.TEMPLATE),(v,R.STRUCTURAL),(r,R.STRUCTURAL),
                                  (phenotype_f,R.STRUCTURAL),(phenotype_r,R.STRUCTURAL),
                                  (rt,R.CATALYST)),(cdna,*carried_primers,carried_mix))
    thermal_source = 'Published PMC4337815 Methods, Single-cell sorting and sequencing, line 124'
    activation = g.input('one_step_activation', 'OneStep RT-PCR transition at 95 °C for 15 minutes',
                         K.CONDITION, source=thermal_source)
    activated_cdna = g.product('activated_well_cdna', 'First-strand cDNA retained in the heated well',
                               K.MOLECULAR, state=cdna.state)
    activated_mix = g.product('activated_well_mix', 'Heated OneStep mix in the same well', K.CATALYST)
    g.react('activate_one_step_mix', 'Heat the same RT well before the first PCR cycles',
            S.THERMAL_TREATMENT, ((cdna, R.TEMPLATE), (carried_mix, R.CATALYST),
                                  (activation, R.CONDITION)),
            (activated_cdna, activated_mix), changes_molecule=False, source=thermal_source)
    g.declare_reviewed_scope((activation.id, 'activate_one_step_mix'), thermal_source)
    first=g.product('first','Multiplex first-PCR products in original well',K.MOLECULAR,
                    state=gata3_first_product(*(primer.state.strands['GATA3 ordering'].segs[0]
                                                 for primer in carried_primers[2:])), inferred=True)
    g.react('first_pcr','INFERRED — selected phenotyping product from the first multiplex PCR (25 cycles)',S.PCR,
        ((activated_cdna,R.TEMPLATE),*((primer,R.STRUCTURAL) for primer in carried_primers),
         (activated_mix,R.CATALYST)),(first,),
        geometry=PCRGeometry.unavailable(activated_cdna.state,reason='Multiplex target/primer-pool geometry is unassigned.'))
    tcr=g.product('tcr_aliquot','1 µL first-PCR aliquot for nested TCR PCR',
                  K.MOLECULAR,state=first.state,inferred=first.inferred)
    pheno=g.product('phenotype_aliquot','Separate1µl first-PCR aliquot for phenotype nestedPCR',
                    K.MOLECULAR,state=first.state,inferred=True)
    remainder=g.product('first_remainder','Untransferred first-PCR material',
                        K.MOLECULAR,state=first.state,inferred=first.inferred)
    g.react('branch','Transfer separate aliquots of the same first-PCR mixture for selective nested PCR',
            S.SPLIT,((first,R.TEMPLATE),),(tcr,pheno,remainder),changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'First reaction is20µl; source transfers1µl per branch, without specifying remainder fate.'))
    t_geometry = barcoding_geometry(False)
    p_geometry = barcoding_geometry(True)
    t2=pcr(g,'tcr_nested',tcr,'Nested V primers with common5prime handle','Nested Cα/Cβ primers','Nested TCR products','HotStarTaq;25cycles',state=t_geometry.template)
    p2=pcr(g,'phenotype_nested',pheno,'Phenotype5prime primers with common handle','Phenotype3prime primers with common handle','Nested phenotype products','HotStarTaq;35cycles',state=p_geometry.template)
    pe_primers = tuple(
        g.input(f'pe_primer_{n}', f'Table 3 PEprimer{n}, 0.5 µM in the barcoding reaction',
                K.OLIGO, state=Construct([Segment(f'PEprimer{n}', order)]))
        for n, order in enumerate(PE_ORDERS, start=1)
    )
    t3=pcr(g,'tcr_barcoding',aliquot(g,'tcr_transfer',t2,'1µl nestedTCR transfer'),
        'Plate5+row5 barcode primer pool','Column5+C-region primer pool','Cell-identified TCR products','HotStarTaq;36cycles; combinedα/β tumor/colon branch',state=indexed_duplex(False),geometry=t_geometry, extra_primers=pe_primers)
    p3=pcr(g,'phenotype_barcoding',aliquot(g,'phenotype_transfer',p2,'1µl nestedphenotype transfer'),
        'Same plate5+row5 barcode primer pool','Column5+phenotype common-handle primer pool','Cell-identified phenotype products','HotStarTaq;36cycles',state=indexed_duplex(True),geometry=p_geometry, extra_primers=pe_primers)
    pooled_view = MolecularState('Separate barcoded TCRα and phenotype duplexes',
                                 (*t3.state.rows(), Row(), *p3.state.rows()))
    pool=g.product('pooled','Equal-volume combined TCR and phenotype PCR products',K.MOLECULAR,
                   state=pooled_view,inferred=True)
    tcr_share = aliquot(g, 'tcr_pool_transfer', t3, 'TCR aliquot for equal-volume pooling')
    phenotype_share = aliquot(g, 'phenotype_pool_transfer', p3, 'Phenotype aliquot for equal-volume pooling')
    g.react('pool', 'Combine equal-volume aliquots of separate branch products', S.POOL,
            ((tcr_share, R.TEMPLATE), (phenotype_share, R.TEMPLATE)), (pool,),
            changes_molecule=False)

    lib=clean(g,'gel',pool,'Pooled TCR/phenotype MiSeq library','1.2% agarose gel; excise350–380bp; QIAquick gel extraction',K.LIBRARY)
    run_source = 'Published PMC4337815 Methods, Single-cell sorting and sequencing and Sequence analysis.'
    instrument = g.input('miseq', 'Illumina MiSeq', K.CONDITION, source=run_source)
    submitted = g.product('library_at_acquisition', 'Gel-purified TCR and phenotype pool at acquisition',
                          K.LIBRARY, state=lib.state, inferred=lib.inferred)
    g.react('load_library', 'Submit the recovered pool for paired-end sequencing',
            S.GENERIC, ((lib, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id, 'load_library', submitted.id), run_source)
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_uses={'Read 1': 'One end of a TCR or phenotyping cDNA amplicon.',
                   'Read 2': 'The opposite end of the same amplicon.'},
        limitation='The published analysis assembles mates using a consensus overlap of at least '
                   '100 bases. The overlap criterion does not specify instrument cycles. '
                   'Exact run settings and final primer contacts remain open.'))
    g.declare_reviewed_scope(REVIEWED,SOURCE)
    g.add_source_item(SourceItem('unassembled_source','Full source primer-pool, intermediate and final-strand assembly',LIMIT+' Source material is available for follow-up; not an absence finding.'))
    return g

REVIEWED=('cell', 'rt_forward', 'rt_reverse', 'rt_phenotype_forward', 'rt_phenotype_reverse', 'pe_primer_1', 'pe_primer_2', 'rt_enzyme', 'cdna', 'first', 'tcr_aliquot', 'phenotype_aliquot', 'first_remainder', 'tcr_nested_forward', 'tcr_nested_reverse', 'tcr_nested_enzyme', 'tcr_nested_product', 'phenotype_nested_forward', 'phenotype_nested_reverse', 'phenotype_nested_enzyme', 'phenotype_nested_product', 'tcr_transfer_selected', 'tcr_transfer_remainder', 'tcr_barcoding_forward', 'tcr_barcoding_reverse', 'tcr_barcoding_enzyme', 'tcr_barcoding_product', 'phenotype_transfer_selected', 'phenotype_transfer_remainder', 'phenotype_barcoding_forward', 'phenotype_barcoding_reverse', 'phenotype_barcoding_enzyme', 'phenotype_barcoding_product', 'pooled', 'gel_selection', 'gel_kept', 'gel_waste', 'rt', 'first_pcr', 'branch', 'tcr_nested', 'phenotype_nested', 'tcr_transfer', 'tcr_barcoding', 'phenotype_transfer', 'phenotype_barcoding', 'tcr_pool_transfer', 'phenotype_pool_transfer', 'pool', 'gel')
def extra_checks(c,g):
    from storage import sources_root
    source=sources_root()/Path(__file__).resolve().parents[1].name
    original=source/SOURCE_FILE
    if original.exists():
        text=''.join(original.read_text().split())
        for oligo in TRANSCRIBED:
            c('Verified original transcription '+oligo,oligo in text)
    else:c.skip('Original transcription checks','External original unavailable')
    source_checks(c,g)


SOURCE_FILE='nbt.2938_41587_2014_BFnbt2938_MOESM24_ESM.pdf.txt'
TRANSCRIBED=(HANDLE5,HANDLE3,TCRA_COLUMN_CONTACT,*PE_ORDERS)
def source_checks(c,g):
    c('Three barcode components form one cell identity',tuple(x.feature.part for x in barcode_components()),('plate','row','column'))
    c('Phenotype and TCR aliquots remain separate',tuple(g.steps['branch'].outputs),('tcr_aliquot','phenotype_aliquot','first_remainder'))
    for branch in ('tcr', 'phenotype'):
        selected = g.materials[f'{branch}_barcoding_product'].state
        top = selected.strands['top'].segs
        c(f'Assembly places the three cell identifiers on the {branch} duplex',
          tuple(seg.feature.part for seg in top if seg.feature),
          ('plate', 'row', 'column'))
        c(f'Both paired-end primers furnish complete {branch} termini',
          (top[0].top, revcomp(top[-1].top)), PE_ORDERS)
    c('Recovery preserves the separate duplexes in the pooled library',
      g.materials['library_at_acquisition'].state is g.materials['pooled'].state, True)

def render_page():
    from seqprimers import ReadContent, read_spec_table

    graph = protocol_graph()
    endpoint = 'library_at_acquisition'
    plan = graph.sequencing[endpoint]
    first = graph.materials['phenotype_aliquot'].state
    phenotype = Workflow(MolecularState('First-PCR aliquot selected for phenotyping',
                                       tuple(first.rows())), track_graph=False)
    nested = graph.materials['phenotype_nested_product'].state
    phenotype.react('Add both common handles during nested phenotyping PCR',
                    Scene.duplex(nested.segments, label=nested.name).rows())
    phenotype.react('Add plate, row and column barcodes and paired-end primer arms',
                    graph.materials['phenotype_barcoding_product'].state.rows())
    phenotype.react('Pool the separate TCR and phenotyping duplexes and recover the library',
                    graph.materials[endpoint].state.rows)
    return '\n'.join((head(TITLE), '<div class="wrap"><h1>'+TITLE+'</h1>',
        '<p class="research-notes"><a href="01_han_tcr.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table(
            (ReadContent(role, 'Run length unassigned', plan.read_uses[role],
                         'Assemble overlapping mates and assign the amplicon to its well.')
             for role in plan.acquired_roles),
            plan.limitation,
        ),
        info('The same plate, row and column tags link the separate TCR and phenotyping '
             'amplicons by well. The forward amplicon arm carries the plate and row tags. '
             'The opposite arm carries the column tag. The analysis builds a TCR consensus '
             'and scores phenotyping transcript matches separately.'),
        panel(graph.materials[endpoint].state.rows,
              caption='INFERRED — separate TCRα and phenotyping duplexes in the sequenced pool'),
        info(f'The Methods describe a 23-base common 5′ handle. Its printed sequence and Supplementary '
             f'Figure 1 give {len(HANDLE5)} bases. The schematic uses {HANDLE5}. '
             'Conflicting prose and numeric values leave the combined TCR primer concentration ratio unassigned.'),
        '<h2>Cell identification and library pooling</h2>',
        workflow_panel(phenotype, caption='Phenotype amplicon and pooled library'),
        '<details><summary>Separate TCR amplicon route</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'tcr_barcoding_product', stop_steps={'branch'}),
                       caption='TCR amplicons'),
        '</details>',
        '<details><summary>Full TCR preparation and pooling</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, endpoint)), '</details>',
        '<details><summary>Full phenotype preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'phenotype_barcoding_product')),
        '</details>',
        '<details><summary>Archive scope and remaining source limits</summary>',
        info('The article cites GenBank accessions KM004027–KM004996. The checked accession '
             'KM004027 describes a partial human TCR beta mRNA from one clone. MiSeq read '
             'layout remains open.'),
        info(LIMIT), '</details>',
        '<details><summary>Published first-reaction primer concentration correction</summary>',
        info(f'The <a href="{CORRIGENDUM}">published correction</a> gives 0.06 µM '
             'per V-region primer in the first reaction. The nested TCR reaction reports 0.6 µM.'),
        '</details></div>'))

def selftest():
    from checks import Check
    c=Check(); g=protocol_graph()
    issues=g.publication_problems()
    c('Only explicit unassembled-source coverage blocks publication',issues,["authoritative source item 'unassembled_source' is not accounted for"])
    c('Private preview does not claim protocol completion','data-protocol-complete="true"' in render_page(),False)
    extra_checks(c,g)
    c.report(exit_on_fail=True)
