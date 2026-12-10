"""Protocol-owned source-limited model; no finished-publication marker."""
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Scene, Segment, Construct, MolecularState, Workflow, complement_segments, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_model import role, molecule
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SourceItem, SequencingPlan
from endprep import blunt_duplex_scene, dA_tail_only, dA_tailed_scene
from pcr import PCRStrandContact, StrandPCRGeometry
from page import head, info

def mixture(*species):
    sc = Scene()
    for n, (label, parts) in enumerate(species):
        sc.strand('s' + str(n), list(parts), label=label)
    return sc

def cleanup(g, ident, source, template, state):
    reagent = g.input(ident + '_condition', source, K.CONDITION)
    out = g.product(ident, 'recovered source preparation', K.MOLECULAR, state=state)
    waste = g.product(ident + '_waste', 'physically separated workup fractions; exact molecular partition unquantified', K.WASTE)
    g.react(ident + '_step', source, S.CLEANUP, ((template, R.TEMPLATE), (reagent, R.CONDITION)), (out, waste))
    g.discard(waste, 'Actual source physical separation; no perfect recovery/depletion asserted.')
    return out

def render_page():
    import seqprimers as sp
    from protocol_views import render_annotations

    g = protocol_graph()
    start = g.materials['protected_input'].state
    route = Workflow(MolecularState('Selected sonicated mESC DNA with a representative 5fC',
                                     tuple(start.rows())), track_graph=False)
    for key, title, caption in (
        ('protect_product', 'O-ethylhydroxylamine protects the selected 5fC',
         'An oxime forms on the original cytosine. Its protection changes the response to bisulfite.'),
        ('bisulfite_protected_product', 'Bisulfite leaves the protected derivative on the genomic strand',
         'The inferred mm9 reference places the two locus-primer footprints. The illustrated 5fC is a candidate site within the amplicon.'),
        ('protected_first_copy', 'INFERRED — locus primer 16 copies the converted strand',
         'The first copy carries G opposite the protected cytosine derivative.'),
        ('amplify_protected_product', 'INFERRED — locus primer 15 copies the daughter into an amplicon',
         'The amplified duplex contains ordinary DNA bases. C reports protection at the illustrated position.'),
        ('protected_repair_product', 'INFERRED — the pooled amplicons receive blunt ends',
         'End repair precedes terminal adenylation in the inventor disclosure.'),
        ('protected_tail_product', 'INFERRED — each end gains a 3′ dA',
         'The opposing overhangs prepare these copies for the indexed library.'),
        ('library_protected', 'INFERRED — the protected amplicons enter the paired-end library',
         'The disclosure describes adapter attachment and a second PCR. Exact terminal adapters and sequencing registers remain open.'),
    ):
        route.react(title, g.materials[key].state.rows(), name=title, note=caption)
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>'+TITLE+'</h1>',
        '<p><a href="'+NOTES+'">Research notes</a></p>', info(SOURCE),
        '<h2>Sequencing readout</h2>',
        sp.read_spec_table((
            sp.read_spec('Read 1', 101, 'One end of the endogenous bisulfite amplicon.', 'include'),
            sp.read_spec('Read 2', 101, 'Opposite amplicon end. Overlapping positions are counted once.', 'include'),
        ), READOUT),
        info('The matching endogenous amplicon deposit remains open. The annotated fCAB and '
             'bisulfite pairs in GSE41545 are H3K4me1 ChIP preparations.'),
        info('C in the protected amplicon and T in the ordinary bisulfite comparison support a '
             '5fC assignment at an appropriately covered position. Other cytosine modifications can '
             'also yield C in both arms.'),
        info(CAVEAT),
        '<h2>From the protected genomic base to the paired amplicon library</h2>',
        workflow_panel(route),
        '<details><summary>Full protected fCAB preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'library_protected')), '</details>',
        '<details><summary>Independent ordinary bisulfite comparison</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'library_ordinary')), '</details>',
        '<details><summary>Inferred chr17 primer footprints on the converted templates</summary>',
        render_annotations(g, AnnotationSlot.AFTER_WORKFLOW), '</details></main>',
    ))

def pop(label):
    return mixture(('source DNA',(role(label),)),('other physical material',(role('other original DNA/RNA/protein or reaction remnants; exact partition and recovery unquantified'),)))
def op(g,key,label,kind,x,out_state,reagent_label,reagent_kind=K.CONDITION,reagent_role=R.CONDITION,extra_inputs=()):
    reagent=g.input(key+'_stock',reagent_label,reagent_kind)
    product=g.product(key+'_product',label,K.MOLECULAR,state=out_state)
    kw={'reason':'Source operation known; exact molecular substrate/product relation and mixture fractions unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    g.react(key,label,kind,((x,R.TEMPLATE),(reagent,reagent_role))+tuple(extra_inputs),(product,),**kw)
    return product


def native(g,x,limitation):
    g.sequence(x, SequencingPlan(limitation=limitation,
                                 acquired_roles=('Read 1', 'Read 2'),
                                 read_lengths={'Read 1': 101, 'Read 2': 101},
                                 read_uses={'Read 1': 'include', 'Read 2': 'include'}))

def pending(g,label):
    g.add_source_item(SourceItem('unreviewed_assembly',label,'Named source operations are represented; historical end/kit/primer assembly and complete original-version applicability unreviewed.'))



PAGE_FILE='fcab-seq.html'
TITLE='fCAB-seq'
NOTES='01_fcab-seq.html'
SOURCE = ('Song et al., Cell (2013), doi:10.1016/j.cell.2013.04.001. '
          'Associated manuscript Experimental Procedures and Figure 6B–C.')
DISCLOSURE = 'WO2014165770A1, Table 1 and §§212, 215'
CAVEAT = ('The original Extended Experimental Procedures remain inaccessible. The matching inventor '
          'disclosure supports the inferred library route below. The published paper leaves the '
          'applicability of its general two-pass bisulfite program to this amplicon branch open.')
READOUT = ('Figure 6B–C calls 5fC by comparing the C-like signal in protected and ordinary '
           'bisulfite amplicons. The inventor disclosure reports two 101-base MiSeq reads and '
           'an index read for the matching endogenous-locus assay. The index sequence and cycle '
           'count, occupied sequencing sites, and equivalence to the publisher attachment remain open.')
# As-filed PDF p. 49, Table 1, the matched chr17 pair in 5′→3′ oligo order.
DISCLOSURE_FORWARD = 'TTTATAGTAAGTTTGGGAGGAGGATAA'
DISCLOSURE_REVERSE = 'AAAAACTCACTCACTAAATCCTCAC'
# UCSC mm9 plus-strand candidate bounds, within the broader Table 1 interval.
# Coordinates here are zero-based, end-exclusive.
NATIVE_FORWARD = 'CTCACAGCAAGTCTGGGAGGAGGATAA'
NATIVE_REVERSE_SITE = 'GTGAGGACCTAGTGAGTGAGCTTTC'
REFERENCE_START = 88039663
REFERENCE_END = 88039882
SELECTED_CPG_OFFSET = 31
REFERENCE_SOURCE = (
    'https://api.genome.ucsc.edu/getData/sequence?genome=mm9;chrom=chr17;'
    'start=88039350;end=88040150'
)
@dataclass(frozen=True)
class FormylDNA:
    reference:str
    sites:frozenset[int]
    protected:bool=False
    def __post_init__(self):
        if not self.reference or set(self.reference)-set('ACGT') or any(type(i)is not int or not 0<=i<len(self.reference) or self.reference[i]!='C' for i in self.sites):raise ValueError('selected5fC requiresactualC-originreferencepositions')
    def protect_selected(self):return FormylDNA(self.reference,self.sites,True)
    @property
    def modifications(self):return {i:'EtONH2-protected5fCoxime' if self.protected else '5fC' for i in self.sites}
    def source_reported_class(self):return {i:'C-like' if self.protected else 'T-like' for i in self.sites}

def conversion_window(label, base, note, *, duplex=False):
    flank_5 = Segment('Unknown upstream DNA', 'X' * 8, placeholder=True)
    site = Segment('Site originally carrying 5fC', base, note=note)
    flank_3 = Segment('Unknown downstream DNA', 'X' * 8, placeholder=True)
    parts = (flank_5, site, flank_3)
    if duplex:
        return Scene.duplex(parts, label=label)
    window = Scene()
    window.strand('selected genomic strand', parts, label=label)
    return window


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    input_duplex = conversion_window(
        'Representative genomic duplex with a 5fC site', 'C',
        'The C symbol marks the physical 5-formylcytosine position. Neighboring bases remain unassigned.',
        duplex=True,
    )
    dna = g.input('dna', 'Genomic DNA for endogenous-locus fCAB sequencing',
                  K.MOLECULAR, state=input_duplex, primary=True)
    x=op(g,'sonicate','Source sonicatedgenomicDNA average400bp; synthetic76mer/ChIPDNA areseparatesubstrates',S.FRAGMENTATION,dna,dna.state,'sourcesonication')
    prot=g.product('protected_input','SourcealiquotselectedforEtONH2',K.MOLECULAR,state=x.state);bs=g.product('bs_input','SourceordinaryBScomparisonaliquot',K.MOLECULAR,state=x.state)
    g.react('compare_split','Sourceprotectedversusordinarybisulfitecomparisonpreparations',S.SPLIT,((x,R.TEMPLATE),),(prot,bs))
    protection=g.input('protection_programme','Source100mMMESpH5 and37C2h condition; physical EtONH2 supplied separately',K.CONDITION)
    protected_duplex = conversion_window(
        'Representative protected genomic duplex', 'C',
        'Physical O-ethylhydroxylamine-protected 5fC oxime at the original 5fC position.',
        duplex=True,
    )
    prot = op(g, 'protect', 'Protect 5fC with O-ethylhydroxylamine',
              S.CHEMICAL_CONVERSION, prot, protected_duplex,
              'O-ethylhydroxylamine, the molecular contributor to the oxime',
              K.MOLECULAR, R.STRUCTURAL, extra_inputs=((protection, R.CONDITION),))
    cleanup_source = 'QIAGEN QIAquick Spin Handbook, July 2002, Nucleotide Removal protocol pp. 21–22'
    bound = cleanup(g, 'protect_column_bind',
                    'INFERRED kit reference — bind the protected DNA with Buffer PN',
                    prot, prot.state)
    washed = cleanup(g, 'protect_column_wash',
                     'INFERRED kit reference — wash the retained DNA with Buffer PE',
                     bound, bound.state)
    prot = cleanup(g, 'protect_cleanup',
                   'INFERRED kit reference — recover protected DNA in the eluate',
                   washed, washed.state)
    g.declare_reviewed_scope(('protect_column_bind_condition', 'protect_column_bind_step',
                              'protect_column_wash_condition', 'protect_column_wash_step',
                              'protect_cleanup_condition', 'protect_cleanup_step'), cleanup_source)
    for branch,current in (('protected',prot),('ordinary',bs)):
        branch_protected = branch == 'protected'
        forward = g.input(branch + '_forward', 'INFERRED — chr17 primer, SEQ ID 15', K.OLIGO,
                          state=Construct([Segment('SEQ ID 15', DISCLOSURE_FORWARD, inferred=True)]),
                          source=DISCLOSURE, inferred=True)
        reverse = g.input(branch + '_reverse', 'INFERRED — chr17 primer, SEQ ID 16', K.OLIGO,
                          state=Construct([Segment('SEQ ID 16', DISCLOSURE_REVERSE, inferred=True)]),
                          source=DISCLOSURE, inferred=True)
        polymerase = g.input(branch + '_polymerase', 'INFERRED — PfuTurbo Cx Hotstart DNA polymerase',
                             K.CATALYST, source=DISCLOSURE, inferred=True)
        nucleotides = g.input(branch + '_dntps', 'Nucleotide mix retained in the disclosed locus PCR',
                              K.MOLECULAR, source=DISCLOSURE, inferred=True)
        left = Segment('Unassigned calls before the selected position', 'XXXX', placeholder=True,
                       length_bp=SELECTED_CPG_OFFSET - len(NATIVE_FORWARD))
        right = Segment('Unassigned calls after the selected position', 'XXXX', placeholder=True,
                        length_bp=REFERENCE_END - REFERENCE_START - len(NATIVE_REVERSE_SITE)
                                  - SELECTED_CPG_OFFSET - 1)
        c_site = Segment('Selected 5fC-derived position', 'C' if branch_protected else 'U',
                         inferred=True)
        native_forward = Segment('Converted plus-strand forward footprint',
                                 NATIVE_FORWARD.replace('C', 'U'), inferred=True)
        reverse_site = Segment('Converted plus-strand reverse footprint',
                               NATIVE_REVERSE_SITE.replace('C', 'U'), inferred=True)
        converted = Scene()
        converted.strand('converted genomic strand', (native_forward, left, c_site, right, reverse_site),
                         label='INFERRED — ssDNA from the mm9 plus strand')
        converted.mark('converted genomic strand', c_site.name,
                       'Protected oxime' if branch_protected else 'Uracil after deamination')
        current = op(
            g, 'bisulfite_' + branch, 'Convert the ' + branch + ' preparation with bisulfite',
            S.CHEMICAL_CONVERSION, current, converted,
            'Bisulfite treatment. The selected amplicon thermal program and kit details remain unreviewed.',
        )
        if (native_forward.top.replace('U', 'T') != DISCLOSURE_FORWARD
                or reverse_site.top.replace('U', 'T') != revcomp(DISCLOSURE_REVERSE)):
            raise ValueError('The fCAB primer orders must match the candidate mm9 conversion')
        contact = deepcopy(converted)
        contact.anneal('reverse primer', reverse.state.segments, to='converted genomic strand',
                       pair=('SEQ ID 16', reverse_site.name), label='Conditional SEQ ID 16 contact')
        copied_site = Segment('Unmodified copy at the assayed position',
                              'C' if branch_protected else 'T', inferred=True)
        body = Construct([
            Segment('Primer-derived left arm', DISCLOSURE_FORWARD, inferred=True),
            left, copied_site, right,
            Segment('Primer-derived right arm', revcomp(DISCLOSURE_REVERSE), inferred=True),
        ])
        first_view = Scene()
        first_view.strand('first copy', complement_segments(list(body)),
                          label='INFERRED — first copy initiated by SEQ ID 16')
        first = g.product(branch + '_first_copy', branch + ' conditional first locus copy',
                          K.MOLECULAR, state=first_view, source=REFERENCE_SOURCE, inferred=True)
        parental = g.product(branch + '_retained_template', 'Original converted template in the first-copy mixture',
                             K.MOLECULAR, state=current.state)
        g.react(branch + '_copy_reverse', 'INFERRED — copy the converted strand with SEQ ID 16',
                S.EXTENSION, ((current, R.TEMPLATE), (reverse, R.STRUCTURAL),
                              (polymerase, R.CATALYST), (nucleotides, R.NUCLEOTIDES)),
                (first, parental), source=DISCLOSURE)
        g.annotate(DetailView(first.id, 'INFERRED — ' + branch + ' reverse-primer contact',
                              'Table 1 and the mm9 reference support this paired contact on the '
                              'converted strand, including A–U base pairing.', contact))
        duplex = Scene.duplex(list(body), label='INFERRED — representative chr17 duplex from Table 1')
        pcr_mixture = deepcopy(duplex)
        retained_template = parental.state.strands['converted genomic strand']
        pcr_mixture.strand('original converted strand', retained_template.segs,
                           label='Independent original converted template in the PCR reaction')
        pcr_mixture.blank('original converted strand')
        amplicons = g.product('amplify_'+branch+'_product',
                             branch+' endogenous-locus amplicons and original template',
                             K.MOLECULAR, state=pcr_mixture)
        geometry = StrandPCRGeometry(first.state, (
            PCRStrandContact('first copy', forward.id, forward.state, len(DISCLOSURE_FORWARD)),
        ), 'The first locus copy made from the inferred mm9 candidate carries the complete '
           'site for SEQ ID 15. Endogenous cytosine states and actual occupancy vary.', template_id=first.id)
        g.react('amplify_'+branch, 'Amplify the '+branch+' bisulfite preparation at selected endogenous loci',
                S.PCR, ((first, R.TEMPLATE), (parental, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                        (polymerase, R.CATALYST), (nucleotides, R.NUCLEOTIDES)),
                (amplicons,), geometry=geometry)
        other_amplicons = g.input(branch + '_other_loci', 'Other disclosed amplicons for this genotype and treatment',
                                  K.MOLECULAR, source=DISCLOSURE, inferred=True)
        pooled = g.product(branch + '_amplicon_pool', 'INFERRED — pool of locus amplicons',
                           K.MOLECULAR, state=pcr_mixture, source=DISCLOSURE, inferred=True)
        g.react(branch + '_pool', 'INFERRED — pool amplicons for the same genotype and treatment',
                S.POOL, ((amplicons, R.TEMPLATE), (other_amplicons, R.TEMPLATE)), (pooled,),
                source=DISCLOSURE)
        repaired = op(g, branch + '_repair', 'INFERRED — blunt the amplicon ends', S.END_REPAIR,
                      pooled, blunt_duplex_scene(body, label='Representative blunt amplicon'),
                      'NEBNext end-repair enzyme mix', K.CATALYST, R.CATALYST)
        tailed = op(g, branch + '_tail', 'INFERRED — add a 3′ dA to each strand', S.TAILING,
                    repaired, dA_tailed_scene(dA_tail_only(body, top_five_prime_phosphate=None,
                                                            bottom_five_prime_phosphate=None, inferred=True),
                                               label='Representative amplicon with opposite 3′ dA ends'),
                    'NEBNext adenylation enzyme mix', K.CATALYST, R.CATALYST)
        adapter = g.input('library_' + branch + '_adapter', 'NEBNext Multiplex adapter; order unassigned',
                          K.OLIGO, source=DISCLOSURE, inferred=True)
        kit = g.input('library_' + branch + '_supplies', 'NEBNext ChIP-Seq Library Prep reagents',
                      K.CONDITION, source=DISCLOSURE, inferred=True)
        library_view = Scene.duplex([
            Segment('Unassigned left library interval', 'N' * 8, placeholder=True),
            *body, Segment('Unassigned right library interval', 'N' * 8, placeholder=True),
        ], label='INFERRED — amplified library duplex with chr17 amplicon')
        lib = g.product('library_' + branch, branch + ' deep-amplicon sequencing library',
                        K.LIBRARY, state=library_view, source=DISCLOSURE, inferred=True)
        g.react('library_' + branch + '_prep', 'INFERRED — ligate adapters and amplify the prepared amplicons',
                S.MAGIC, ((tailed, R.TEMPLATE), (adapter, R.STRUCTURAL), (kit, R.CONDITION)), (lib,),
                reason='The matching disclosure reports adapter ligation, second PCR and MinElute cleanup. '
                       'The complete adapter junction, amplification primer contacts and cleanup carryover remain open.',
                source=DISCLOSURE)
        g.declare_reviewed_scope(
            (branch + '_forward', branch + '_reverse', polymerase.id, nucleotides.id, 'amplify_' + branch,
             branch + '_copy_reverse', first.id, parental.id, other_amplicons.id, pooled.id, branch + '_pool',
             branch + '_repair', branch + '_repair_stock', repaired.id,
             branch + '_tail', branch + '_tail_stock', tailed.id, adapter.id, kit.id,
             'library_' + branch + '_prep', lib.id), DISCLOSURE)
        native(g, lib, 'The inventor disclosure WO2014165770A1 §§212, 215 describes the '
               'endogenous bisulfite amplicon comparison and reports paired 101-base MiSeq '
               'acquisition plus an index read. Exact occupied sequencing primers, the '
               'index cycles and equivalence to the publisher attachment remain open.')
    g.declare_reviewed_scope((
        'dna', 'sonicate', 'sonicate_stock', 'compare_split', 'protection_programme',
        'protect_stock', 'protect',
        'bisulfite_protected_stock', 'bisulfite_protected',
        'bisulfite_ordinary_stock', 'bisulfite_ordinary',
    ), "Song et al., associated manuscript Results, 5fC base-resolution detection, and "
       "Experimental Procedures, Hydroxylamine protection of 5fC for bisulfite sequencing")
    g.add_source_item(SourceItem('gated_si','ActualExtendedExperimentalProceduresSupplement01/02','https://pmc.ncbi.nlm.nih.gov/articles/instance/3657391/bin/NIHMS463944-supplement-01.pdf and supplement-02.pdf; originalgatesrecorded.'))
    return g

def selftest():
    from checks import Check
    c=Check();x=FormylDNA('ACCG',frozenset({1}));p=x.protect_selected();g=protocol_graph()
    c('Protection consumes actual chemical contributor rather than only a programme',g.materials['protect_stock'].kind,K.MOLECULAR)
    c('Original ExtendedProcedures obligation remains uncovered','gated_si' in g.source_coverage,False)
    c('ProtectionretainsC-originDNAsequence',p.reference,x.reference)
    c('PhysicaloximederivativediffersfromreportedC-likebase',p.modifications[1],'EtONH2-protected5fCoxime')
    c('Comparativecallsdonotreplacephysicaltemplate',p.source_reported_class()[1],'C-like')
    c('Protectedandordinarypreparationsremainseparate',set(g.sequencing),{'library_protected','library_ordinary'})
    c('SourceEtONH2cleanupoccursbeforebisulfite',g.steps['bisulfite_protected'].inputs[0].material,'protect_cleanup')
    for branch in ('protected', 'ordinary'):
        c(branch+' library continuation consumes the matching bisulfite amplicons',
          g.steps[branch+'_pool'].inputs[0].material, 'amplify_'+branch+'_product')
        c(branch+' library receives the corresponding dA-tailed material',
          g.steps['library_'+branch+'_prep'].inputs[0].material, branch+'_tail_product')
    c('Gatedlibrarypreventsfinishedpublication',bool(g.publication_problems()))
    c('Privatepreviewhasnofinishedmarker','data-protocol-complete=' not in render_page())
    c.report()
