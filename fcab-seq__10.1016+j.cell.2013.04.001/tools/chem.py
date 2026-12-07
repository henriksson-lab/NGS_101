"""Protocol-owned source-limited model; no finished-publication marker."""
from copy import deepcopy
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Scene, Segment, Construct, feature, revcomp, oligo, panel, workflow_from_protocol_graph, workflow_panel
from protocol_model import role, molecule
from protocol_graph import ProtocolGraph, InputRole as R, MaterialKind as K, StepKind as S, Terminal, Disposition, SourceItem, SequencingPlan
from pcr import PCRGeometry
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
    import html
    g = protocol_graph()
    parts = [head(TITLE), '<main class="wrap"><h1>' + html.escape(TITLE) + '</h1>',
             '<p><a href="' + NOTES + '">Research notes</a></p>', info(SOURCE),
             info('Private incomplete model. ' + CAVEAT)]
    if callable(globals().get('oligos')):
        parts.extend(['<h2>Source ordering oligos</h2>', *oligos()])
    for label, terminal in PREVIEWS:
        parts.extend(['<h2>' + html.escape(label) + '</h2>', workflow_panel(workflow_from_protocol_graph(g, terminal))])
    parts.extend([info(READOUT), '</main>'])
    return '\n'.join(parts)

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
    # Source acquisition may be stated without fabricated sequencing primers/cycle counts.
    g.sequence(x,SequencingPlan(limitation=limitation))

def pending(g,label):
    g.add_source_item(SourceItem('unreviewed_assembly',label,'Named source operations are represented; historical end/kit/primer assembly and complete original-version applicability unreviewed.'))



PAGE_FILE='fcab-seq.html'
TITLE='fCAB-seq'
NOTES='01_fcab-seq.html'
SOURCE='AssociatedmanuscriptNIHMS463944 mainResultsbase-resolutionsection/Methods146–148/Fig6; DOI10.1016/j.cell.2013.04.001. ChemistrySI01/02gated.'
CAVEAT='Main148 says bisulfite thermal programme run twice or high-throughput bisulfite amplicon sequencing (see Extended Procedures); exact applicability of twice-program to this selectedamplicon route is unreviewed, not silently assumed or declared a publication error. SelectedsourceampliconfCABroute; ChIP-fCAB and separatefC-Sealaffinityassay aredistinctsourcebranches. O-ethylhydroxylamine protection isnot sodiumborohydridereduction. No wholelibrary/sourceprimerbody or idealconversiondistribution inferred.'
READOUT='SourceFig6deepampliconNGS ofprotectedandordinarybisulfitepreparations; exactplatform/cycles/primergeometry unreviewed.5fCis computationallyinferred bycomparison ofprotectedC-likecalls withordinarybisulfite; protectiondoesnotchemicallyreplace5fCwithC.'
PREVIEWS = (('Protected fCAB amplicon preparation', 'library_protected'),
            ('Ordinary bisulfite comparison', 'library_ordinary'))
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
        state = conversion_window(
            'Representative protected 5fC site after bisulfite' if branch_protected
            else 'Representative unprotected 5fC site after bisulfite',
            'C' if branch_protected else 'U',
            'Physical O-ethylhydroxylamine-protected 5fC derivative' if branch_protected
            else 'Physical uracil after deamination of an unprotected 5fC site',
        )
        current = op(
            g, 'bisulfite_' + branch, 'Convert the ' + branch + ' preparation with bisulfite',
            S.CHEMICAL_CONVERSION, current, state,
            'Bisulfite treatment. The selected amplicon thermal program and kit details remain unreviewed.',
        )
        forward = g.input(branch+'_forward', 'Locus-specific forward primer; study sequence unassigned', K.OLIGO)
        reverse = g.input(branch+'_reverse', 'Locus-specific reverse primer; study sequence unassigned', K.OLIGO)
        polymerase = g.input(branch+'_polymerase', 'Amplification polymerase; study enzyme unassigned', K.CATALYST)
        duplex = Scene.duplex([
            Segment('Forward primer-derived region', 'N' * 8, placeholder=True),
            Segment('Copied endogenous locus, such as Epcam or Ace', 'N' * 12, placeholder=True),
            Segment('Reverse primer-derived region', 'N' * 8, placeholder=True),
        ], label='Selected '+branch+' bisulfite amplicon; widths schematic')
        pcr_mixture = deepcopy(duplex)
        retained_template = current.state.strands['selected genomic strand']
        pcr_mixture.strand('original converted strand', retained_template.segs,
                           label='Original converted template in the PCR reaction')
        amplicons = g.product('amplify_'+branch+'_product',
                             branch+' endogenous-locus amplicons and original template',
                             K.MOLECULAR, state=pcr_mixture)
        g.react('amplify_'+branch, 'Amplify the '+branch+' bisulfite preparation at selected endogenous loci',
                S.PCR, ((current, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                        (polymerase, R.CATALYST)), (amplicons,),
                geometry=PCRGeometry.unavailable(
                    current.state, reason='This PCR takes the branch-specific bisulfite preparation. Fig. 6B–C '
                                          'identifies the resulting endogenous amplicons but leaves the primer '
                                          'registers and first-copy intervals unresolved. The extended procedures '
                                          'in Supplement 01 remain open.'))
        kit=g.input('library_'+branch+'_supplies','Extended Experimental Procedures library continuation remains unreviewed',K.CONDITION)
        lib=g.product('library_'+branch,branch+' deep-amplicon sequencing library',K.LIBRARY,state=duplex)
        g.react('library_'+branch+'_prep','Carry '+branch+' amplicons into high-throughput sequencing',S.MAGIC,
                ((amplicons,R.TEMPLATE),(kit,R.CONDITION)),(lib,),
                reason='Figure 6B/C establishes the input amplicons and sequencing endpoint. The matching inventor disclosure describes separate end preparation and adapter addition to pooled amplicons. Exact ordered adapters and passage-to-publisher-method equivalence remain open.')
        g.declare_reviewed_scope(
            ('amplify_' + branch, amplicons.id, lib.id),
            'Associated manuscript PMC3657391, Results, 5fC base-resolution detection, '
            'and Figure 6B–C. Targeted bisulfite amplicons were sequenced. '
            'Primer orders and library preparation remain open.')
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
          g.steps['library_'+branch+'_prep'].inputs[0].material, 'amplify_'+branch+'_product')
    c('Gatedlibrarypreventsfinishedpublication',bool(g.publication_problems()))
    c('Privatepreviewhasnofinishedmarker','data-protocol-complete=' not in render_page())
    c.report()
