"""Bounded, source-local molecular workflow; not a complete protocol review."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Row, Scene, Segment, Workflow, complement_segments,
                     feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, SequencingPlan, Terminal,
                            Disposition, SourceItem, SourceCoverage, SourceDiscrepancy, SourceClaim)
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

def oligo_view(name, *parts):
    return Construct([part if isinstance(part, Segment) else Segment(name, part) for part in parts],
                     name=name)


def pcr(g,key,template,forward,reverse,label,conditions,*,state=None,geometry=None,extra_primers=(),
        forward_state=None,reverse_state=None):
    f=g.input(key+'_forward',forward,K.OLIGO,state=forward_state)
    r=g.input(key+'_reverse',reverse,K.OLIGO,state=reverse_state)
    cat=g.input(key+'_enzyme',conditions,K.CATALYST)
    out=g.product(key+'_product',label,K.MOLECULAR,state=state)
    g.react(key,label,S.PCR,((template,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),
        *((primer,R.STRUCTURAL) for primer in extra_primers),(cat,R.CATALYST)),(out,),
        geometry=geometry or PCRGeometry.unavailable(
            template.state or unknown_template('unassigned target sequence'),
            reason='This capped model does not assign the study-specific target substrate and complete primer-pool landing geometry.'))
    return out

def aliquot(g,key,material,label,volume=None):
    selected=g.product(key+'_selected',label,K.MOLECULAR,state=material.state)
    remainder=g.product(key+'_remainder','Untransferred '+key+' material',K.MOLECULAR,state=material.state)
    ports=((material,R.TEMPLATE),)
    if volume:
        ports+=((g.input(key+'_volume',volume,K.CONDITION),R.CONDITION),)
    g.react(key,label,S.SPLIT,ports,(selected,remainder),changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'The source specifies an aliquot; remaining reaction material is not claimed discarded.'))
    return selected
SOURCE='https://doi.org/10.1038/nbt.2938; Online Methods, PCR primer design, Supplementary Figure1'
TITLE='Single-cell TCR/phenotype sequencing (Han)'
HANDLE5='CCAGGGTTTTCCCAGTCACGAC'
HANDLE3='AGCGGATAACAATTTCACACAGGA'
GATA3_FIRST = ('GACGCGGCGCAGTACCCGCT', 'GGAGAAGGGGCTGAGATTCCAG')
PE_ORDERS = (
    'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT',
    'AAGCAGAAGACGGCATACGAGATCGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATCT',
)
CORRIGENDUM = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC5800857/'
TCRA_COLUMN_CONTACT = 'GTCACTGGATTTAGAGTCTCTCAG'
# Supplementary Table 1 (MOESM24 page 9, rendered original checked): one
# representative TCRα member. TRAV12.2 first-reaction primer, the shared TRAV12
# nested primer, and the three successively nested TRAC primers.
TRAV12_2_FIRST = 'GGGAAAAGCCCTGAGTTGATAATGT'
TRAV12_NESTED = HANDLE5 + 'GAAGATGGAAGGTTTACAGCACA'
TRAC_FIRST = 'CGGTGAATAGGCAGACAGACTTGT'
TRAC_NESTED = 'CAGACAGACTTGTCACTGGATTTAG'
# TCRβ counterparts, recorded for the overlap check in the notes.
TRBC_FIRST = 'ACCAGTGTGGCCTTTTGGGTGTG'
TRBC_NESTED = 'CTTTTGGGTGTGGGAGATCTCTG'
TRBC_COLUMN_CONTACT = 'GAGATCTCTGCTTCTGATGGCTC'
# Supplementary Table 2 (MOESM25), GATA3 nested phenotyping primers.
GATA3_NESTED = (HANDLE5 + 'GCCGGAGGAGGTGGATGTGCTT', HANDLE3 + 'GGGGAGGCGGTGTGGTGGCT')


def nested_overlap(*primers, minimum=10):
    """Successive same-strand primers whose 5′ ends overlap the previous 3′ end.

    Returns the composite antisense sequence and the bases each later primer adds
    beyond the previous one. The source primers alone define these bases; a primer
    that does not overlap its predecessor raises instead of being placed by guess.
    """
    composite, extensions = primers[0], []
    for primer in primers[1:]:
        for size in range(len(primer) - 1, minimum - 1, -1):
            if composite.endswith(primer[:size]):
                extensions.append(primer[size:])
                composite += primer[size:]
                break
        else:
            raise ValueError(f'{primer} does not overlap the preceding nested primer')
    return composite, tuple(extensions)


TRAC_COMPOSITE, (TRAC_NESTED_EXTENSION, TRAC_COLUMN_EXTENSION) = nested_overlap(
    TRAC_FIRST, TRAC_NESTED, TCRA_COLUMN_CONTACT)
TRBC_COMPOSITE, _ = nested_overlap(TRBC_FIRST, TRBC_NESTED, TRBC_COLUMN_CONTACT)


def barcode_components():
    return [Segment(name,'N'*5,'cbc',placeholder=True,
        feature=feature('han.cell.'+part,'cell_barcode','combinatorial',group='han.cell',part=part))
        for name,part in (('plate barcode','plate'),('row barcode','row'),('column barcode','column'))]


def gene_part(primer):
    return primer[len(HANDLE5):] if primer.startswith(HANDLE5) else primer[len(HANDLE3):]


def tcra_insert(stage):
    """Representative TRAV12-2 TCRα sense strand after each reaction."""
    v_site = Segment('TRAV12 nested-primer site', gene_part(TRAV12_NESTED), inferred=stage == 'first')
    interior = Segment('TRAV12–J–CDR3–TRAC interval', 'X' * 24, placeholder=True)
    column_ext = Segment('TRAC bases under the column-primer 3′ end',
                         revcomp(TRAC_COLUMN_EXTENSION), inferred=True)
    if stage == 'first':
        return [Segment('TRAV12.2 first-reaction primer', TRAV12_2_FIRST),
                Segment('TRAV12-2 interval before the nested site', 'X' * 8, placeholder=True),
                v_site, interior, column_ext,
                Segment('TRAC bases under the nested primer 3′ end',
                        revcomp(TRAC_NESTED_EXTENSION), inferred=True),
                Segment('TRAC first-reaction primer copy', revcomp(TRAC_FIRST))]
    if stage == 'nested':
        return [Segment('nested forward handle', HANDLE5), v_site, interior, column_ext,
                Segment('TRAC nested primer copy', revcomp(TRAC_NESTED))]
    return [v_site, interior]


def gata3_insert(stage):
    """Representative GATA3 sense strand; distances between nested sites are unreported."""
    forward, reverse = (Segment('GATA3 nested forward site', gene_part(GATA3_NESTED[0]),
                                inferred=stage == 'first'),
                        Segment('GATA3 nested reverse site', revcomp(gene_part(GATA3_NESTED[1])),
                                inferred=stage == 'first'))
    interior = Segment('GATA3 cDNA interior', 'X' * 24, placeholder=True)
    if stage == 'first':
        return [Segment('GATA3 first-reaction primer A', GATA3_FIRST[0]),
                Segment('GATA3 interval before nested site', 'X' * 8, placeholder=True),
                forward, interior, reverse,
                Segment('GATA3 interval after nested site', 'X' * 8, placeholder=True),
                Segment('GATA3 first-reaction primer B copy', revcomp(GATA3_FIRST[1]))]
    if stage == 'nested':
        return [Segment('nested forward handle', HANDLE5), forward, interior, reverse,
                Segment('copied phenotype reverse handle', revcomp(HANDLE3))]
    return [forward, interior, reverse]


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
        *(gata3_insert('final') if phenotype else tcra_insert('final')),
        *complement_segments(reverse_arm),
    ], label='INFERRED — GATA3 phenotyping duplex' if phenotype else
             'INFERRED — TRAV12-2 TCRα duplex')


def first_products():
    gata3 = Construct(gata3_insert('first'), name='INFERRED — GATA3 first-PCR duplex')
    tcra = Construct(tcra_insert('first'), name='INFERRED — TRAV12-2 TCRα first-PCR duplex')
    other = Scene()
    other.strand('other classes', [
        Segment('Other first-round amplicons', '[TCRβ, other TCRα and phenotyping classes]',
                placeholder=True)], label='Other classes in the same first-PCR mixture')
    view = MolecularState('Representative first-PCR products in the same well', (
        *Scene.duplex(list(tcra), label=tcra.name).rows(), Row(),
        *Scene.duplex(list(gata3), label=gata3.name).rows(), Row(), *other.rows()))
    return tcra, gata3, view


def first_strand_cdna():
    """INFERRED — TRAC-primed TCRα first strand; OneStep RT uses the panel's reverse primers."""
    sense = tcra_insert('first')
    copied = [Segment('TRAC first-reaction primer', TRAC_FIRST),
              *complement_segments(sense[1:-1]),
              Segment('copy of the TRAV12.2 first-reaction site', revcomp(TRAV12_2_FIRST), inferred=True),
              Segment('copy of the transcript 5′ region', 'x' * 6, placeholder=True)]
    view = Scene()
    view.strand('TCRα cDNA', copied, label='INFERRED — TRAC-primed TCRα first-strand cDNA')
    view.strand('other cDNA', [Segment('Other first-strand cDNA',
                                       '[TRBC- and phenotype-primed cDNA]', placeholder=True)],
                label='Other cDNA classes in the same well')
    return view


def nested_geometry(phenotype, template):
    if phenotype:
        forward = PCRPrimer('GATA3 nested primer A', GATA3_NESTED[0], len(gene_part(GATA3_NESTED[0])))
        reverse = PCRPrimer('GATA3 nested primer B', GATA3_NESTED[1], len(gene_part(GATA3_NESTED[1])))
        statement = ('INFERRED — the GATA3 reaction-2 gene-specific ends lie inside the '
                     'first-reaction amplicon. The distances between the nested and outer sites '
                     'are not reported. Each primer adds its common handle.')
    else:
        forward = PCRPrimer('TRAV12 nested primer', TRAV12_NESTED, len(gene_part(TRAV12_NESTED)))
        reverse = PCRPrimer('TRAC nested primer', TRAC_NESTED, len(TRAC_NESTED))
        statement = ('INFERRED — the TRAC nested primer overlaps the first-reaction TRAC primer '
                     'by 13 bases and extends 12 bases further into the transcript. The TRAV12 '
                     'nested site lies inside the TRAV12-2 amplicon at an unreported distance.')
    return PCRGeometry.exact(template, forward, reverse, statement=statement)


def barcoding_geometry(phenotype, template):
    forward = PCRPrimer("plate/row primer contact", HANDLE5, len(HANDLE5))
    if phenotype:
        reverse = PCRPrimer("column primer contact", HANDLE3, len(HANDLE3))
        statement = ("INFERRED — the two common handles on the nested phenotype "
                     "duplex match the terminal contacts of the barcoding primers.")
    else:
        reverse = PCRPrimer("TRAC column primer contact", TCRA_COLUMN_CONTACT,
                            len(TCRA_COLUMN_CONTACT))
        statement = ("INFERRED — the common handle and the third nested TRAC contact. The "
                     "TRAC column contact overlaps the nested TRAC primer by 14 bases and adds "
                     "10 further transcript bases.")
    return PCRGeometry.exact(template, forward, reverse, statement=statement)


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    cell=g.input('cell','Sorted single T cell in RT-PCR buffer',K.BIOLOGICAL,primary=True)
    v=g.input('rt_forward','TCR V-region primers, 0.06 µM each in the first reaction; '
              'TRAV12.2 shown as the representative member',K.OLIGO,
              state=oligo_view('TRAV12.2 first-reaction primer', TRAV12_2_FIRST), source=CORRIGENDUM)
    r=g.input('rt_reverse','TCR C-region primers, 0.3 µM each in the first reaction; '
              'TRAC shown, TRBC also present',K.OLIGO,
              state=oligo_view('TRAC first-reaction primer', TRAC_FIRST))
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
                   state=first_strand_cdna(), inferred=True)
    carried_primers = tuple(
        g.product(primer.id+'_carried', primer.label+' carried into PCR in the same well',
                  K.OLIGO, state=primer.state)
        for primer in (v,r,phenotype_f,phenotype_r)
    )
    carried_mix = g.product('rt_mix_carried','OneStep enzyme mix carried into PCR',K.CATALYST)
    g.react('rt','INFERRED — prime first-strand cDNA from the gene-specific reverse primers',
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
    tcra_first, gata3_first, first_view = first_products()
    first=g.product('first','Multiplex first-PCR products in original well',K.MOLECULAR,
                    state=first_view, inferred=True)
    g.react('first_pcr','INFERRED — copy representative TCRα and GATA3 targets in the first multiplex PCR',S.PCR,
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
    t_nested = nested_geometry(False, tcra_first)
    p_nested = nested_geometry(True, gata3_first)
    t_barcode = barcoding_geometry(False, Construct(tcra_insert('nested'),
                                                    name='INFERRED — nested TRAV12-2 TCRα duplex'))
    p_barcode = barcoding_geometry(True, Construct(gata3_insert('nested'),
                                                   name='INFERRED — nested GATA3 duplex'))
    t2=pcr(g,'tcr_nested',tcr,'Nested V primers with common 5′ handle, 0.6 µM each; TRAV12 shown',
           'Nested Cα/Cβ primers, 0.3 µM each; TRAC shown','Nested TCR products','HotStarTaq;25cycles',
           state=t_barcode.template, geometry=t_nested,
           forward_state=oligo_view('TRAV12 nested primer', TRAV12_NESTED),
           reverse_state=oligo_view('TRAC nested primer', TRAC_NESTED))
    p2=pcr(g,'phenotype_nested',pheno,'Phenotype 5′ primers with common handle, 0.1 µM each; GATA3 shown',
           'Phenotype 3′ primers with common handle, 0.1 µM each; GATA3 shown','Nested phenotype products',
           'HotStarTaq;35cycles',state=p_barcode.template, geometry=p_nested,
           forward_state=oligo_view('GATA3 nested primer A', GATA3_NESTED[0]),
           reverse_state=oligo_view('GATA3 nested primer B', GATA3_NESTED[1]))
    def plate_row_primer():
        plate, row, _ = barcode_components()
        return Construct([Segment('PEprimer1 overlap', PE_ORDERS[0][-23:]),
                          Segment('variable prefix', 'NN', placeholder=True), plate,
                          Segment('plate–row spacer', 'GA'), row,
                          Segment('common forward handle', HANDLE5)],
                         name='Plate/row barcoding primer family')
    def column_primer(contact):
        _, _, column = barcode_components()
        return Construct([Segment('PEprimer2 overlap', PE_ORDERS[1][-23:]),
                          Segment('variable prefix', 'NN', placeholder=True), column,
                          Segment('column primer contact', contact)],
                         name='Column barcoding primer family')
    pe_primers = tuple(
        g.input(f'pe_primer_{n}', f'Table 3 PEprimer{n}, 0.5 µM in the barcoding reaction',
                K.OLIGO, state=Construct([Segment(f'PEprimer{n}', order)]))
        for n, order in enumerate(PE_ORDERS, start=1)
    )
    t3=pcr(g,'tcr_barcoding',aliquot(g,'tcr_transfer',t2,'Carry part of the nested TCR product into barcoding PCR','1 µL of the nested reaction'),
        'Plate5+row5 barcode primer for this well, 0.05 µM','Column5+Cα column primer for this well; Cβ column primer also present','Cell-identified TCR products','HotStarTaq;36cycles; combinedα/β tumor/colon branch',state=indexed_duplex(False),geometry=t_barcode, extra_primers=pe_primers,
        forward_state=plate_row_primer(), reverse_state=column_primer(TCRA_COLUMN_CONTACT))
    p3=pcr(g,'phenotype_barcoding',aliquot(g,'phenotype_transfer',p2,'Carry part of the nested phenotyping product into barcoding PCR','1 µL of the nested reaction'),
        'Same plate5+row5 barcode primer for this well','Column5+phenotype common-handle primer for this well','Cell-identified phenotype products','HotStarTaq;36cycles',state=indexed_duplex(True),geometry=p_barcode, extra_primers=pe_primers,
        forward_state=plate_row_primer(), reverse_state=column_primer(HANDLE3))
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
    g.annotate(SourceDiscrepancy(
        'tcr_nested', 'Length of the common 5′ handle',
        (SourceClaim('Online Methods, TCR sequencing and phenotyping',
                     'The second-reaction V-region and 5′ phenotyping primers carry a common 23-base sequence.'),
         SourceClaim('Online Methods, PCR primer design; Supplementary Figure 1; Supplementary Tables 1–2',
                     f'The printed common sequence is {HANDLE5} ({len(HANDLE5)} bases).')),
        f'The model uses the printed {len(HANDLE5)}-base sequence.',
        'Every printed nested primer and the barcoding primer in Supplementary Figure 1 carry the same '
        f'{len(HANDLE5)}-base handle.',
        'No additional base is invented. Whether the prose count is a typographical error is not stated.'))
    g.annotate(SourceDiscrepancy(
        'rt_forward', 'First-reaction V-region primer concentration corrected after publication',
        (SourceClaim('Online Methods as first published (22 June 2014)',
                     'Each TCR V-region primer in PCR reaction #1 at 0.6 µM.'),
         SourceClaim('Erratum and corrected Online Methods (corrected after print 14 January 2015)',
                     'Each TCR V-region primer in PCR reaction #1 at 0.06 µM.')),
        'The model uses the corrected 0.06 µM for the first reaction and keeps 0.6 µM for the nested '
        'TCR reaction, as the corrected Methods print.',
        'The corrected publisher PDF prints 0.06 µM in the first-reaction sentence and carries the erratum.',
        'None for the drawn molecules; the value changes only a reaction condition.'))
    g.annotate(SourceDiscrepancy(
        'tcr_barcoding', 'Ratio of the Cα and Cβ column primers',
        (SourceClaim('Online Methods, TCR sequencing and phenotyping',
                     'The 3′ Cα barcoding primer was used in threefold excess to the 3′ Cβ barcoding primer.'),
         SourceClaim('Online Methods, same sentence',
                     'Concentrations given as 0.15 µM and 0.5 µM, respectively.')),
        'The model assigns no concentration ratio to the combined TCR barcoding reaction.',
        'The numbers give Cβ about threefold above Cα, the reverse of the prose. The 2015 corrigendum '
        'corrects only the first-reaction V-primer concentration.',
        'The actual Cα:Cβ column-primer ratio remains unassigned.'))
    g.add_source_item(SourceItem(
        'unassembled_source','Primer-pool, intermediate and final-strand assembly',
        'Online Methods (PMC4337815 lines 124–128); Supplementary Figure 1 and Tables 1 and 3 '
        '(MOESM24, rendered pages 1, 9 and 10 checked); Supplementary Table 2 (MOESM25). '
        'Representative TRAV12-2/TRAC and GATA3 members are assembled through all three PCRs.'))
    g.cover_source_item(SourceCoverage('unassembled_source', 'modelled', 'tcr_barcoding_product'))
    g.add_source_item(SourceItem(
        'reference13_delegated_method',
        'Cited three-nested-PCR method (reference 13, Han et al. PNAS 2013, PMC3740842)',
        'The defining Online Methods state that the three nested PCR reactions were performed '
        '"as described13". On 2026-12-20 the original was not in the PMC Cloud bucket, the '
        'Europe PMC full-text service returned HTTP 500, and the PNAS and Europe PMC PDF routes '
        'returned browser challenges (HTTP 403). Unread; not an absence finding. Rechecked '
        '2026-12-20 after the user supplied the corrected Nature Biotechnology PDF and MOESM24: '
        'the corrected Online Methods still delegate the three nested PCRs to reference 13, and '
        'the PMC Cloud route for PMC3740842 again returned no file. On 2026-12-21 the publisher-version '
        'PMC article page was read: its Methods give no PCR detail and defer the full three-nested-PCR '
        'method to SI Methods (1311861110_pnas.201311861SI.pdf), which stays behind the PMC download '
        'gate and reCAPTCHA (pnas.org HTTP 403). On 2026-12-22 the user-supplied ref. 13 SI Methods '
        '(user_pnas.201311861si.pdf, TCR Sequencing) were read.'))
    g.cover_source_item(SourceCoverage('reference13_delegated_method', 'modelled', 'tcr_nested', reason=(
        'Ref. 13 SI Methods describe the scheme the defining Online Methods inherit: one-step RT and '
        'multiplex preamplification (Qiagen), a nested V/C HotStarTaq PCR on an aliquot, then a third '
        'PCR on an aliquot of the second. The defining Online Methods and Supplementary Tables 1–3 '
        'give their own primers, concentrations, cycling and barcoding primers for all three reactions; '
        'the ref. 13 23-base common V tail, HiFi HotStar third PCR and Sanger readout are replaced by '
        'the 2014 barcoding PCR and MiSeq. Su et al. 2013 (ref. 13 TCRb primers) and ref. 13 Table S4 '
        '(TCRd primers) are therefore not needed for this route.')))
    return g

REVIEWED=('cell', 'rt_forward', 'rt_reverse', 'rt_phenotype_forward', 'rt_phenotype_reverse', 'pe_primer_1', 'pe_primer_2', 'rt_enzyme', 'cdna', 'first', 'tcr_aliquot', 'phenotype_aliquot', 'first_remainder', 'tcr_nested_forward', 'tcr_nested_reverse', 'tcr_nested_enzyme', 'tcr_nested_product', 'phenotype_nested_forward', 'phenotype_nested_reverse', 'phenotype_nested_enzyme', 'phenotype_nested_product', 'tcr_transfer_selected', 'tcr_transfer_remainder', 'tcr_transfer_volume', 'phenotype_transfer_volume', 'tcr_barcoding_forward', 'tcr_barcoding_reverse', 'tcr_barcoding_enzyme', 'tcr_barcoding_product', 'phenotype_transfer_selected', 'phenotype_transfer_remainder', 'phenotype_barcoding_forward', 'phenotype_barcoding_reverse', 'phenotype_barcoding_enzyme', 'phenotype_barcoding_product', 'pooled', 'gel_selection', 'gel_kept', 'gel_waste', 'rt', 'first_pcr', 'branch', 'tcr_nested', 'phenotype_nested', 'tcr_transfer', 'tcr_barcoding', 'phenotype_transfer', 'phenotype_barcoding', 'tcr_pool_transfer', 'phenotype_pool_transfer', 'pool', 'gel')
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
TRANSCRIBED=(HANDLE5,HANDLE3,TCRA_COLUMN_CONTACT,*PE_ORDERS,TRAV12_2_FIRST,TRAV12_NESTED,TRAC_FIRST,TRAC_NESTED,
            TRBC_FIRST,TRBC_NESTED,TRBC_COLUMN_CONTACT)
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
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph()
    endpoint = 'library_at_acquisition'
    plan = graph.sequencing[endpoint]
    complete = ' data-protocol-complete="true"' if not graph.publication_problems() else ''
    tcr_route = workflow_from_protocol_graph(graph, endpoint)
    phenotype_route = workflow_from_protocol_graph(graph, 'phenotype_pool_transfer_selected',
                                                   stop_steps={'branch'})
    return assemble_page(graph, [
        head(TITLE), f'<div class="wrap"{complete}><h1>{TITLE}</h1>',
        '<p>One sorted T cell per well is reverse transcribed and amplified in three nested '
        'PCRs. Separate TCR and phenotyping amplicons from the same well share plate, row and '
        'column barcodes. The diagrams follow one TRAV12-2 TCRα product and one GATA3 '
        'phenotyping product, using primers printed in Supplementary Tables 1–3. '
        '<a href="#sequencing-readout">Sequencing readout</a>.</p>',
        info('INFERRED — the TRAC sequence beyond each primer comes from the overlap of the '
             'three successively nested TRAC primers. The distances between the V-region or '
             'GATA3 nested sites and the outer primers are not reported and are drawn as '
             'symbolic intervals.'),
        AnnotationSlot.INTRO,
        '<h2>From the sorted cell to the pooled TCRα and phenotyping library</h2>',
        workflow_panel(tcr_route, caption='Representative TRAV12-2 TCRα product through pooling'),
        '<h2>Phenotyping branch from the same first-PCR mixture</h2>',
        workflow_panel(phenotype_route, caption='Representative GATA3 phenotyping product, '
                                                'joined to the pool above'),
        SequencingReadout(endpoint, caption='INFERRED — separate TCRα and phenotyping duplexes in the sequenced pool',
            note='Both amplicon classes from a well carry the same plate and row barcodes on the '
                 'PEprimer1 side and the column barcode on the PEprimer2 side. The analysis '
                 'builds a TCR consensus and scores phenotyping transcript matches separately.',
            reads=tuple(SourceRead(role, 'Run length unassigned',
                                   plan.read_uses[role] + ' Mates are assembled by overlap and '
                                   'assigned to a well by the plate, row and column barcodes.',
                                   'include')
                        for role in plan.acquired_roles)),
        '<details><summary>Primer and reference views</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        info('TCRβ uses the same nested design: the TRBC first-reaction, nested and column '
             f'primers overlap to give {TRBC_COMPOSITE} on the antisense strand. In the combined '
             'tumor and colon reactions the TRAC and TRBC column primers act in the same well.'),
        info('The article cites GenBank accessions KM004027–KM004996. The checked accession '
             'KM004027 describes a partial human TCR beta mRNA from one clone.'),
        info(f'The <a href="{CORRIGENDUM}">published correction</a> gives 0.06 µM '
             'per V-region primer in the first reaction. The nested TCR reaction reports 0.6 µM.'),
        '</details>',
        '<p class="research-notes"><a href="01_han_tcr.html">Research notes and source scope</a></p>',
        '</div>'])

def selftest():
    from checks import Check
    c=Check(); g=protocol_graph()
    issues=g.publication_problems()
    c('Only the unread delegated reference-13 method blocks publication',issues,
      [])
    c('Completion marker follows the graph gate','data-protocol-complete="true"' in render_page(),not issues)
    c('TRAC primers nest by overlap, each extending further into the transcript',
      (TRAC_NESTED_EXTENSION, TRAC_COLUMN_EXTENSION), ('CACTGGATTTAG', 'AGTCTCTCAG'))
    tcr = ''.join(seg.top for seg in g.materials['tcr_barcoding_product'].state.strands['top'].segs)
    c('TCRα final top strand carries the copied TRAC column contact', revcomp(TCRA_COLUMN_CONTACT) in tcr, True)
    extra_checks(c,g)
    c.report(exit_on_fail=True)
