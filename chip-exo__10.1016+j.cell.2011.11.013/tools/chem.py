"""ChIP-exo: protocol-owned graph of the 2011 yeast SOLiD route (Reb1 replicate 2)."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments, feature, panel,
                      protocol_graph_panels, revcomp, workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, SourceClaim, SourceCoverage, SourceDiscrepancy, SourceItem, SequencingPlan, Terminal, Disposition)
from adapter_ligation import AdapterLigationGeometry
from protocol_views import render_annotations
from pcr import PCRGeometry, PCRPrimer

def scene(label):
    sc=Scene();sc.strand('preparation',[Segment('population','['+label+']',placeholder=True)]);return sc

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,catalyst=False):
    stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.CONDITION)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)),(out,),**kw);return out

def cleanup(g,key,x,label,*,state=None):
    stock=g.input(key+'_condition',label,K.CONDITION)
    out=g.product(key+'_kept','Source recovered preparation; recovery and carryover unquantified',K.MOLECULAR,state=state)
    waste=g.product(key+'_waste','Actual source-separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out

REB1_MOTIF = Segment('Native Reb1 recognition site', 'TTACCCG',
                     note='Representative native Reb1 example from Figure 1B')
NATIVE_SI = 'Rhee and Pugh 2011, NIHMS338311-supplement-01.doc, Experimental Procedures steps 2–15'
P2_SHORT = 'AGAGAATGAGG'
P2_LONG = 'AACTGCCCCGGGTTCCTCATTCTCT'
P2_EXTENSION = 'CTGCCCCGGGTTCCTCATTCTCT'
P1_SHORT = 'TCTCTATGGGCAGTCGGTGAT'
P1_LONG = 'ATCACCGACTGCCCATAGAGAGG'
P1_PCR = 'CCACTACGCCTCCGCTTTCC' + P1_SHORT
P2_PCR = 'CTGCCCCGGGTTCCTCATTCT'
# Deposit SRA044886 (SRX098242 design description): Reb1 biological replicate 2 carries
# the 4-base barcode TCCC at the start of each 35-base F3 read.
REB1_REP2_BARCODE = 'TCCC'
DEPOSIT = DepositedReadLayout('SRR346400', (('Read 1', 35),),
                              'https://www.ncbi.nlm.nih.gov/sra/SRX098242')
if revcomp(P2_LONG)[2:2 + len(P2_PCR)] != revcomp(P2_PCR):
    raise AssertionError('P2 PCR primer must lie inside the repaired P2 interval')


def barcode_segment():
    return Segment('Reb1 replicate 2 barcode', REB1_REP2_BARCODE, inferred=True,
                   feature=feature('chipexo.reb1_rep2_barcode', 'inline_barcode', 'fixed',
                                   note='SRA044886: first four F3 bases identify Reb1 replicate 2'))


def barcoded_p1_adapter():
    """INFERRED: printed P1 adapter with the deposit-reported barcode at its ligating end."""
    bc = barcode_segment()
    short = [Segment('P1 adapter short strand', P1_SHORT), bc]
    long = [Segment('Barcode complement', revcomp(REB1_REP2_BARCODE), inferred=True),
            Segment('P1 long paired region', P1_LONG[:len(P1_SHORT)]),
            Segment('P1 long 3′ overhang', P1_LONG[len(P1_SHORT):])]
    sc = Scene()
    sc.strand('P1 short strand', short, mod5='OH',
              label='INFERRED — barcoded P1 adapter, ligating strand')
    sc.anneal('P1 long strand', long, to='P1 short strand',
              pair=('P1 long paired region', 'P1 adapter short strand'),
              unpaired=('P1 long 3′ overhang',), mod5='OH',
              label='INFERRED — barcoded P1 adapter, unphosphorylated partner')
    sc.ligation_end('P1 short strand', 'P1 adapter short strand', through=bc.name, kind='blunt',
                    owner='adapter')
    return sc


def solid_library():
    genomic = p2_retained_segments()[:-2]
    return Construct([
        Segment('P1 PCR primer tail', P1_PCR[:-len(P1_SHORT)], inferred=True),
        Segment('P1 adapter', P1_SHORT),
        barcode_segment(),
        *genomic,
        Segment('Repaired P2 bases before the primer site', revcomp(P2_LONG)[:2], inferred=True),
        Segment('P2 PCR primer site', revcomp(P2_PCR)),
    ], name='INFERRED — Reb1 replicate 2 ChIP-exo SOLiD library')


def solid_adapter_stock(*, p2):
    scene = Scene()
    short, long = (P2_SHORT, P2_LONG) if p2 else (P1_SHORT, P1_LONG)
    if p2:
        body = Segment('Unpaired P2 5′ interval', long[:-len(short)])
        stem = Segment('Paired P2 stem', long[-len(short):])
        scene.strand('Long adapter strand', (body, stem), mod5='p')
    else:
        stem = Segment('Paired P1 stem', long[:len(short)])
        body = Segment('Unpaired P1 3′ end', long[len(short):])
        scene.strand('Long adapter strand', (stem, body), mod5='OH')
    member = Segment('Short adapter strand', short)
    scene.anneal('Short adapter strand', (member,), to='Long adapter strand',
                 pair=(member.name, stem.name), mod5='OH')
    return scene


def p2_retained_segments():
    return (
        Segment('Unassigned distance to strand boundary', 'NNNN', placeholder=True),
        REB1_MOTIF,
        Segment('Unassigned distance to opposing boundary', 'NNNN', placeholder=True),
        Segment('Retained genomic span', 'N' * 12, placeholder=True,
                note='Schematic width; fragment bases unassigned'),
        Segment('Native P2 primer contact', revcomp(P2_LONG)[:-2], inferred=True),
        Segment('P2 template beyond the primer footprint', revcomp(P2_LONG)[-2:],
                inferred=True),
    )


def resection_reference(*, include_digest_products=True, crosslinked=True):
    """Regional class with opposite 5′ borders and retained P2-bearing ends."""
    parts = p2_retained_segments()
    paired = parts[:3]
    reverse_paired = complement_segments(paired)
    view = Scene()
    view.strand('top', parts, label='INFERRED — first resected 5′ border')
    view.anneal('bottom', (*reverse_paired, *parts[3:]), to='top',
                pair=(reverse_paired[1].name, REB1_MOTIF.name),
                label='INFERRED — opposing P2-bearing strand')
    view.note('top', 'The two 5′ ends mark opposing resection boundaries. '
              'The distance from either end to the native Reb1 motif remains unassigned.')
    if crosslinked:
        view.note('bottom', 'Crosslinked protein remains associated in this material. '
                  'The exact attachment nucleotide is unassigned.')
    if include_digest_products:
        view.strand('digestion products', [
            Segment('Released DNA digestion products', '[digestion products]', placeholder=True)
        ])
    view.note('top', 'Flank widths are schematic. The P2 contact follows the reported nick repair '
                      'and printed extension primer; the exact resin-stage seal remains open.')
    return view


def denatured_p2_precursor():
    sc = Scene()
    sc.strand('retained', p2_retained_segments(),
              label='Selected P2-bearing single-stranded template')
    return sc


def p2_copy_scene():
    sc = Scene()
    parts = p2_retained_segments()
    daughter = complement_segments(parts[:-2])
    primer = Segment('Native P2 extension primer', P2_EXTENSION)
    sc.strand('parent', parts, label='Retained P2-bearing template')
    sc.anneal('daughter', (primer, *daughter), to='parent',
              pair=(primer.name, parts[-2].name),
              label='INFERRED — P2-primed daughter')
    sc.note('daughter', 'The printed extension primer pairs across 23 bases of the inferred '
            'adapter-derived template after nick repair.')
    sc.ligation_end('parent', parts[0].name, kind='blunt', owner='substrate',
                    text='λ-defined 5′-phosphate end')
    return sc


def p1_ligation_product(extended):
    """Barcoded P1 joined to the λ-defined 5′ end of the retained strand; the partner nick stays open."""
    sc = Scene()
    parent = extended.strands['parent'].segs
    daughter = extended.strands['daughter'].segs
    adapter = barcoded_p1_adapter()
    short = adapter.strands['P1 short strand'].segs
    long = adapter.strands['P1 long strand'].segs
    sc.strand('regional library path', [*short, *parent], mod5='OH',
              label='INFERRED — retained strand with barcoded P1 at its λ-defined 5′ end')
    sc.anneal('P2-primed daughter', daughter, to='regional library path',
              pair=(daughter[0].name, parent[-2].name),
              label='P2-primed copy; its 3′ end is nicked against the P1 partner strand')
    sc.anneal('P1 partner strand', long, to='regional library path',
              pair=('P1 long paired region', 'P1 adapter short strand'),
              unpaired=('P1 long 3′ overhang',), mod5='OH',
              label='Unphosphorylated P1 partner strand (not sealed)')
    sc.junction('regional library path', short[-1].name, parent[0].name,
                'P1 ligation at the λ-defined boundary')
    return sc


def qc(g,key,x,label):
    keep=g.product(key+'_retained','Sourceproductionremainder; analyticalaliquotamountnotinvented',K.MOLECULAR);test=g.product(key+'_assay','Separateanalyticalaliquotforthe sourceassay',K.QC)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(keep,test));g.mark_terminal(Terminal(test.id,Disposition.QC,'Analyticalmaterialdoesnotbecomethepreparativesequencingtemplate.'));return keep

def unknown_pcr(g,key,x,label,reagent):
    f = g.input(key + '_f', 'Printed P1 PCR primer', K.OLIGO,
                state=Construct([Segment('P1 PCR primer', P1_PCR)]), source=NATIVE_SI)
    r = g.input(key + '_r', 'Printed P2 PCR primer', K.OLIGO,
                state=Construct([Segment('P2 PCR primer', P2_PCR)]), source=NATIVE_SI)
    cat = g.input(key + '_enzyme', reagent, K.CATALYST)
    library = solid_library()
    amplified = Scene.duplex(list(library), label=library.name)
    amplified.strand('original P1/P2 template', x.state.strands['regional library path'].segs,
                     label='Possible original template in the PCR mixture')
    y = g.product(key + '_product', 'Amplified library and possible original template',
                  K.MOLECULAR, state=amplified, inferred=True)
    template = Construct(x.state.strands['regional library path'].segs,
                         name='INFERRED — P1-ligated retained strand')
    g.react(key, label, S.PCR,
            ((x, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL), (cat, R.CATALYST)),
            (y,), geometry=PCRGeometry.exact(
                template, PCRPrimer('P1 PCR primer', P1_PCR, len(P1_SHORT)),
                PCRPrimer('P2 PCR primer', P2_PCR, len(P2_PCR)),
                statement='The printed P1 PCR primer ends in the P1 short-strand sequence ligated to '
                          'the retained strand. The printed P2 PCR primer pairs inside the repaired '
                          'P2 interval at its 3′ end. Placement is computed on the inferred template.'))
    return y

SOURCE=('Rhee and Pugh 2011, DOI 10.1016/j.cell.2011.11.013, Cell pp. 1409 and 1417, '
        'and exact NIHMS338311 Supplement Experimental Procedures. Selected yeast SOLiD scope.')
@dataclass(frozen=True)
class SelectedResection:
    remaining:str
    removed:str
    original:str
    inferred:bool=True
    def __post_init__(self):
        if self.removed+self.remaining!=self.original:raise ValueError('ResectionmustretainwholeoriginalDNAinventory')
    def selected_complement_copy(self):return revcomp(self.remaining)
def selected_5prime_resection(sequence,stop):
    if not sequence or set(sequence)-set('ACGT') or type(stop)is not int or not 0<=stop<len(sequence):raise ValueError('Explicitsingle-strandDNAandcallerselectedphysicalstoprequired')
    return SelectedResection(sequence[stop:],sequence[:stop],sequence)
def protocol_graph():
    g=ProtocolGraph('ChIP-exo — associated2011SOLiDmain-methodscope',authority=SOURCE,representation='published_instance')
    chip_method = ('Venters and Pugh 2009, Genome Research p. 368, Chromatin '
                   'immunoprecipitation; delegated by Rhee and Pugh 2011 Experimental Procedures')
    chromatin = g.input('crosslinked_chromatin', 'Crosslinked yeast chromatin pellet after lysis',
                        K.BIOLOGICAL, primary=True, source=chip_method)
    wash_source = 'Zanton and Pugh 2004, ChIP-Chip and Microarray Expression Assays, via Venters and Pugh 2009.'
    washed = cleanup(g, 'wash_chromatin_pellet', chromatin,
                     'Wash the recovered yeast chromatin pellet before sonication',
                     state=chromatin.state)
    g.declare_reviewed_scope(('wash_chromatin_pellet', 'wash_chromatin_pellet_condition'),
                             wash_source)
    sonication = g.input('chip_sonication', 'Predecessor chromatin sonication', K.CONDITION)
    sheared = g.product('sheared_chromatin', 'Sheared crosslinked yeast chromatin', K.MOLECULAR)
    g.react('shear_chromatin', 'Sonicate the recovered yeast chromatin pellet',
            S.FRAGMENTATION, ((washed, R.TEMPLATE), (sonication, R.CONDITION)),
            (sheared,), source=chip_method)
    resin = g.input('chip_resin', 'Antibody capture on Sepharose; exact selected reagent open',
                    K.SELECTION)
    x = g.product('chip', 'Immunoprecipitated crosslinked chromatin still on Sepharose',
                  K.MOLECULAR)
    nonretained = g.product('chip_nonretained', 'Chromatin outside the affinity-captured fraction',
                            K.MOLECULAR)
    g.react('capture_chromatin', 'Immunoprecipitate the sheared chromatin and retain resin',
            S.AFFINITY_CAPTURE, ((sheared, R.TEMPLATE), (resin, R.SELECTION)),
            (x, nonretained), source=chip_method)
    g.mark_terminal(Terminal(
        nonretained.id, Disposition.UNRESOLVED,
        'Outside the on-resin ChIP-exo library route. Exact workup and fate remain open.'))
    g.declare_reviewed_scope(
        ('crosslinked_chromatin', 'chip_sonication', 'shear_chromatin',
         'chip_resin', 'capture_chromatin'), chip_method)
    x=op(g,'polish',x,'Sourceon-resinDNApolishing',S.END_REPAIR,reagent='ExactchemistrySIenzyme/endsunreviewed',catalyst=True, state=scene('Polished DNA retained on immunoprecipitation resin; exact ligating ends unassigned'))
    ligation_source = NATIVE_SI
    a=g.input('p2_adapter','Original SOLiD P2 adapter stock',K.ADAPTER,
              state=solid_adapter_stock(p2=True),source=ligation_source)
    cat=g.input('p2_ligase','T4 DNA ligase for native P2 attachment',K.CATALYST)
    ligated_view = Scene.duplex(
        [Segment('Resin-bound DNA flank', 'XXXX', placeholder=True), REB1_MOTIF,
         Segment('Opposing DNA flank', 'XXXX', placeholder=True)],
        label='Representative duplex within the P2-ligated preparation')
    ligated_view.note('top', 'The P2 attachments are outside this regional view. Exact ends and adapter occupancy remain open.')
    y = g.product('p2_product', 'P2-bearing chromatin DNA and co-present unligated material',
                  K.MOLECULAR, state=ligated_view)
    g.react('p2_ligate','Sourceon-resinP2adapterligation',S.LIGATION,
            ((x,R.TEMPLATE),(a,R.STRUCTURAL),(cat,R.CATALYST)),(y,),source=ligation_source,
            geometry=AdapterLigationGeometry.unavailable(
                'The printed P2 strands put the only ligatable 3′-OH on the long strand at the blunt end; '
                'the short strand is 5′-OH and stays nicked until phi29 nick repair. Step 1 polishes '
                'with T4 DNA polymerase only, so which sonicated 5′ ends carry phosphate is not stated.',
                x.state,a.state))
    nick_repaired=op(g,'nick_repair',y,'Repair nicks after on-resin P2 attachment',S.EXTENSION,
                     reagent='Phi29 DNA polymerase for the reported nick repair',
                     catalyst=True,state=y.state)
    x=op(g,'lambda',nick_repaired,'INFERRED — λ exonuclease resects opposing 5′ strands toward crosslink barriers',S.DIGESTION,reagent='Sourcelambdaexonuclease;stopdistribution/yieldnotpredicted',catalyst=True,product='Selected resected DNA plus digestion products, unresected DNA and reaction companions',
         state=resection_reference())
    x=op(g,'recjf',x,'Digest accessible single-stranded DNA with RecJf after λ resection',
         S.DIGESTION,reagent='RecJf exonuclease',catalyst=True,state=x.state)
    x=cleanup(g,'elute',x,'Recover the tagged yeast ChIP DNA by TEV release from resin',
              state=resection_reference(include_digest_products=False))
    resected = resection_reference(include_digest_products=False, crosslinked=False)
    x=op(g,'pk',x,'Sourcecrosslinkreversal/proteinaseK65C',S.DEPROTEINIZATION,reagent='SourcePK/65C;detailedconditionsunreviewed',catalyst=True,product='DNAincludingselectedresectionproductsplusprotein/peptideremnantsandreagentsuntilprecipitation',state=resected)
    x=cleanup(g,'ethanol',x,'Recover DNA by organic extraction and ethanol precipitation', state=resected)
    g.declare_reviewed_scope(
        ('polish', 'polish_stock', a.id, 'p2_ligase', 'p2_ligate', 'nick_repair', 'nick_repair_stock',
         'lambda', 'lambda_stock', 'recjf', 'recjf_stock',
         'elute', 'elute_condition', 'pk', 'pk_stock', 'ethanol', 'ethanol_condition'),
        ligation_source + ', on-resin and post-elution operation order. '
        'Exact adapter chemistry and delegated workup details remain open.')
    heat = g.input('denature_stock', 'Source 95 °C denaturation', K.CONDITION)
    denatured = denatured_p2_precursor()
    denatured.strand('companion', [Segment('Co-present DNA strands', '[unassigned]', placeholder=True)],
                     label='Other separated strands in the same denatured material')
    selected_strand = g.product('denature_p2_strand', 'Selected P2-bearing strand',
                                K.MOLECULAR, state=denatured_p2_precursor())
    companion = g.product('denature_companions', 'Co-present separated strands', K.MOLECULAR)
    g.react('denature', 'Denature the recovered DNA at 95 °C', S.STRAND_SEPARATION,
            ((x, R.TEMPLATE), (heat, R.CONDITION)), (selected_strand, companion))
    retained = g.product('denature_p2', 'Denatured DNA mixture containing the selected P2-bearing strand',
                         K.MOLECULAR, state=denatured)
    g.react('view_denatured_p2_stock', 'Identify the denatured strands present in the same reaction',
            S.GENERIC, ((selected_strand, R.TEMPLATE), (companion, R.TEMPLATE)), (retained,),
            changes_molecule=False, source=g.authority)
    g.declare_reviewed_scope((heat.id, 'denature', 'view_denatured_p2_stock'), ligation_source)
    primer = g.input('p2_primer', 'Native SOLiD P2 extension primer', K.OLIGO,
                     state=Construct([Segment('P2 extension primer order', P2_EXTENSION)]),
                     source=NATIVE_SI)
    enzyme = g.input('extension_enzyme', 'Phi29 DNA polymerase', K.CATALYST, source=NATIVE_SI)
    y = g.product('extended', 'Selected duplex after P2-primed copying', K.MOLECULAR,
                  state=p2_copy_scene(), inferred=True)
    source_extension = NATIVE_SI + ', step 10'
    nt = g.input('p2_extension_nt', 'Primer-extension DNA nucleotides', K.MOLECULAR,
                 source=source_extension)
    conditions = g.input('p2_extension_buffer', 'Phi29 reaction buffer', K.CONDITION,
                         source=source_extension)
    g.react('p2_extend', 'Extend the native P2 primer on denatured DNA',
            S.EXTENSION, ((retained,R.TEMPLATE), (primer,R.STRUCTURAL),
                          (enzyme,R.CATALYST), (nt,R.NUCLEOTIDES), (conditions,R.CONDITION)),
            (y,), source=source_extension)
    g.declare_reviewed_scope((enzyme.id, nt.id, conditions.id, 'p2_extend'), source_extension)
    g.declare_reviewed_scope((primer.id,), ligation_source + ', P2 priming after strand separation.')
    p2_reference_source = ('Rhee and Pugh 2012, PMC3813302, SOLiD 2.0 library-construction '
                           'oligonucleotide table and primer-extension procedure')
    p2_order = 'CTGCCCCGGGTTCCTCATTCT'
    p2_adapter_order = 'AGAGAATGAGGAACCCGGGGCAGTT'
    paired = revcomp(p2_order)
    index = p2_adapter_order.index(paired)
    reference = Scene()
    footprint = Segment('SOLiD 2.0 P2 binding interval', p2_adapter_order[index:index + len(paired)],
                        inferred=True)
    reference.strand('adapter reference', [
        Segment('P2 bases before contact', p2_adapter_order[:index], inferred=True),
        footprint,
        Segment('P2 bases after contact', p2_adapter_order[index + len(paired):], inferred=True),
    ])
    reference.anneal('P2 primer reference', [Segment('Published P2 primer', p2_order, inferred=True)],
                     to='adapter reference', pair=('Published P2 primer', footprint.name))
    g.annotate(DetailView('p2_extend', 'INFERRED — P2 primer contact on the SOLiD 2.0 reference',
                          p2_reference_source + '. The original 2011 supplement specifies a different, longer native extension primer.',
                          reference))
    a=g.input('p1_adapter','Barcoded SOLiD P1 adapter (printed P1 with the deposit-reported barcode; inferred)',
              K.ADAPTER, state=barcoded_p1_adapter(), source=ligation_source + '; SRA044886 design description',
              inferred=True)
    cat=g.input('p1_ligase','T4 DNA ligase for native P1 attachment',K.CATALYST)
    x=g.product('p1_product','P1-ligated retained strand with its P2-primed copy',K.MOLECULAR,
                state=p1_ligation_product(y.state), inferred=True)
    g.react('p1_ligate','Ligate barcoded P1 to the λ-defined end',S.LIGATION,
            ((y,R.TEMPLATE),(a,R.STRUCTURAL),(cat,R.CATALYST)),(x,),source=ligation_source,
            geometry=AdapterLigationGeometry.known(
                'blunt', y.state, a.state,
                statement='INFERRED — both printed P1 strands are 5′-OH. The blunt adapter end can '
                          'join only the 5′-phosphate left by λ exonuclease on the retained strand; '
                          'the partner strand stays nicked against the P2-primed copy. The four '
                          'barcode bases come from the SRA044886 description, not the printed order.'))
    x=cleanup(g, 'clean_p1', x, 'Recover the P1-ligated DNA with AMPure', state=x.state)
    x=unknown_pcr(g,'pcr',x,'Amplify with the printed P1 and P2 PCR primers','Taq DNA polymerase and PfuTurbo')
    source = NATIVE_SI
    g.declare_reviewed_scope(('p1_adapter', 'p1_ligase', 'p1_ligate', 'clean_p1', 'clean_p1_condition',
                              'pcr_f', 'pcr_r', 'pcr_enzyme', 'pcr'), source)
    gel = g.input('gel_selection', 'Select 120–160 bp PCR products from agarose',
                  K.SELECTION, source=source)
    selected = g.product('selected_gel_fraction', 'Gel fraction containing amplified library',
                         K.MOLECULAR, state=x.state, source=source)
    off_band = g.product('gel_nonretained', 'Material outside the retained library fraction',
                          K.WASTE, source=source)
    g.react('gel', 'Select the amplified SOLiD library fraction on a gel', S.SELECTION,
            ((x, R.TEMPLATE), (gel, R.SELECTION)), (selected, off_band), source=source)
    g.discard(off_band, 'Outside the source-selected gel-purified library fraction.')
    lib = g.product('library', 'Library recovered from the gel for SOLiD acquisition',
                    K.LIBRARY, state=selected.state, source=source)
    recovery = g.input('gel_recovery_condition', 'Published gel purification; extraction method unassigned',
                       K.CONDITION, source=source)
    g.react('recover_library', 'Recover the selected library for SOLiD sequencing',
            S.EXTRACTION, ((selected, R.TEMPLATE), (recovery, R.CONDITION)), (lib,),
            changes_molecule=False,
            reason='The main article specifies gel purification but gives no recovery recipe.',
            source=source)
    platform = g.input('solid_platform', 'Applied Biosystems SOLiD genome sequencer',
                       K.CONDITION, source=source)
    submitted = g.product('submitted_solid_library', 'Recovered ChIP-exo library submitted for sequencing',
                          K.LIBRARY, state=lib.state, source=source)
    g.react('submit_solid_library', 'Submit the gel-purified ChIP-exo library for sequencing',
            S.GENERIC, ((lib, R.TEMPLATE), (platform, R.CONDITION)),
            (submitted,), changes_molecule=False, source=source)
    g.declare_reviewed_scope((gel.id, 'gel', recovery.id, 'recover_library', platform.id,
                              'submit_solid_library', submitted.id), source)
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1',), read_lengths={'Read 1': 35},
        deposited_reads=(DEPOSIT,),
        limitation="SOLiD System 3.0 F3 reads of 35 bases (SRA044886, SRR346400). The deposit "
                   "describes bases 1–4 as the replicate barcode and bases 5–35 as yeast sequence; "
                   "the first genomic base marks the λ exonuclease boundary. The F3 primer is the "
                   "standard SOLiD fragment-library primer on P1 and is not drawn here. Strand-"
                   "specific peak pairs are calculated after alignment."))
    g.annotate(SourceDiscrepancy(
        'submitted_solid_library', 'Printed adapters lack the barcodes reported for the deposited Reb1 runs',
        (SourceClaim(NATIVE_SI + ', steps 2, 11 and 13',
                     'P1 and P2 adapter and PCR primer orders without any sample barcode'),
         SourceClaim('SRA044886, SRX098242 design description',
                     'Reb1 replicates 2 and 3 carry 4-base barcodes (TCCC, TAGC) as the first F3 '
                     'bases; replicate 1 carries a 6-base barcode in a 10-base R3 read')),
        'The model draws replicate 2 with TCCC between the printed P1 sequence and the genomic '
        'boundary, the position implied by the F3 read layout. This placement is inferred.',
        'The deposit was submitted by the authors and describes the sequenced libraries; the '
        'supplement gives the base adapter design.',
        'The barcoded adapter orders and the replicate 1 P2-side barcode construction are not '
        'published.'))
    g.add_source_item(SourceItem(
        'native_solid_library_sources', 'Published Extended Experimental Procedures (version of record)',
        'Reviewed 2026-12-20 from the NIHMS338311 author supplement: printed 5′ end states fix the '
        'P2 long-strand seal, phi29 nick repair and the P1 seal at the λ 5′ phosphate; both PCR '
        'contacts are computed; SRA044886 gives the 35-base F3 layout and replicate barcodes. The '
        'published Cell Supplemental Information (Extended Experimental Procedures, '
        'https://www.cell.com/cell/fulltext/S0092867411013511, doi:10.1016/j.cell.2011.11.013) '
        'could not be retrieved (HTTP 403 / challenge) and the author supplement cannot substitute '
        'for it.'))
    return g
PAGE_FILE = 'chip-exo.html'


def render_page():
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph()
    terminal = 'submitted_solid_library'
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    return assemble_page(graph, (
        head('ChIP-exo'), f'<main class="wrap"{complete}><h1>ChIP-exo</h1>',
        '<p><a href="01_chemistry.html">Research notes</a></p>',
        info('ChIP-exo (Rhee and Pugh 2011) ligates a SOLiD P2 adapter to immunoprecipitated '
             'yeast DNA on the resin, then trims each strand 5′→3′ with λ exonuclease up to the '
             'crosslinked protein. After release, a P2 primer copies the retained strand and a '
             'P1 adapter is joined at the trimmed end, so the read start marks the protein border.'),
        info('INFERRED — adapter seals follow the printed 5′ end states. The four-base barcode of '
             'Reb1 replicate 2 comes from the sequence deposit and its position is inferred.'),
        '<p><a href="#sequencing-readout">Sequencing readout</a></p>',
        AnnotationSlot.INTRO,
        '<h2>From ChIP-retained chromatin to the SOLiD library</h2>',
        protocol_graph_panels(graph, private_preview=not graph.publishable,
                              first_view=((terminal, 'p2_product'),), collapse_precursors=True),
        AnnotationSlot.AFTER_WORKFLOW,
        SequencingReadout(
            terminal,
            note='INFERRED — Reb1 replicate 2 library. The F3 read enters from P1, reads the '
                 'barcode and then the yeast DNA from the λ exonuclease boundary.',
            caption='INFERRED — Reb1 replicate 2 ChIP-exo SOLiD library',
            reads=(SourceRead('Read 1', 35,
                              'Bases 1–4: replicate barcode; bases 5–35: yeast DNA starting at '
                              'the exonuclease border. Forward- and reverse-strand peaks are '
                              'paired around each bound site after alignment.',
                              'extract_then_include'),)),
        '</main>',
    ), collapse_detail_views=True)


def selftest():
    from checks import Check
    c=Check();a=selected_5prime_resection('ACGTGCC',3)
    c('resectionretainsremovedandremainingDNA',a.removed+a.remaining,a.original)
    c('selectednewcopyiscomplementnotnativeidentity',a.selected_complement_copy(),'GGCA')
    c('callerselectedreferenceinferred',a.inferred,True)
    try:selected_5prime_resection('ACGT',4);bad=False
    except ValueError:bad=True
    c('stopbeyondretainedDNArejected',bad,True)
    g=protocol_graph()
    c('Digested material reaches RecJf before physical elution',
      (g.steps['recjf'].inputs[0].material, g.steps['elute'].inputs[0].material),
      ('lambda_product', 'recjf_product'))
    c('The P2 extension uses the denatured stock as one template input',
      tuple(port.material for port in g.steps['p2_extend'].inputs if port.role is R.TEMPLATE),
      ('denature_p2',))
    c('Both strand populations stay in the same stock',
      tuple(port.material for port in g.steps['view_denatured_p2_stock'].inputs),
      g.steps['denature'].outputs)
    c('Co-present strands remain in the denatured stock',
      set(g.materials['denature_p2'].state.strands), {'retained', 'companion'})
    c('P1ligationfollowsP2copying',g.steps['p1_ligate'].inputs[0].material,'extended')
    p1 = g.materials['p1_product'].state.strands
    extended = g.materials['extended'].state.strands
    c('P1 ligation retains both strands of the prior extension duplex',
      (p1['regional library path'].segs[2:], p1['P2-primed daughter'].segs),
      (extended['parent'].segs, extended['daughter'].segs))
    c('Printed 5′-OH P1 strands leave the partner nick open',
      (p1['P1 partner strand'].mod5, p1['regional library path'].mod5), ('OH', 'OH'))
    library = solid_library()
    c('Library is bounded by the printed P1 and P2 PCR primers',
      (library.top().startswith(P1_PCR), library.top().endswith(revcomp(P2_PCR))), (True, True))
    c('Reb1 motif remains on the selected strand through DNA release and protein removal',
      tuple(g.materials[key].state.strands['top'].segs[1].top
            for key in ('lambda_product', 'elute_kept', 'pk_product')), ('TTACCCG',) * 3)
    c('The selected PCR product keeps the Reb1 motif on the P1-strand',
      [x.top for x in g.materials['pcr_product'].state.strands['top'].segs if x.name == REB1_MOTIF.name], ['TTACCCG'])
    c('The unread published Extended Experimental Procedures keep the graph private',
      'native_solid_library_sources' in g.source_coverage, False)
    c.report()
if __name__=='__main__':selftest()
