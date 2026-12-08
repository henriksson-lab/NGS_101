"""Protocol-owned source-limited model; no finished-publication marker."""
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
             '<h2>Sequencing readout</h2>',
             '<p>Both mates sequence copied nascent-strand DNA in the original K562 sample. '
             'Aligned nascent-strand coverage is compared with independently sequenced sheared genomic DNA.</p>',
             info(READOUT),
             info('Private incomplete model. ' + CAVEAT),
             '<h2>From the recovered nascent DNA aliquot to the sequencing library</h2>',
             workflow_panel(workflow_from_protocol_graph(
                 g, 'library', stop_steps=frozenset({'qc_split'})))]
    for label, terminal in PREVIEWS:
        parts.extend(['<details><summary>' + html.escape(label) + '</summary>',
                      workflow_panel(workflow_from_protocol_graph(g, terminal)), '</details>'])
    parts.append('</main>')
    return '\n'.join(parts)

def pop(label):
    return mixture(('source DNA',(role(label),)),('other physical material',(role('other original DNA/RNA/protein or reaction remnants; exact partition and recovery unquantified'),)))
def op(g,key,label,kind,x,out_state,reagent_label,reagent_kind=K.CONDITION,reagent_role=R.CONDITION):
    reagent=g.input(key+'_stock',reagent_label,reagent_kind)
    product=g.product(key+'_product',label,K.MOLECULAR,state=out_state)
    kw={'reason':'Source operation known; exact molecular substrate/product relation and mixture fractions unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    if kind is S.GENERIC:kw['changes_molecule']=False
    g.react(key,label,kind,((x,R.TEMPLATE),(reagent,reagent_role)),(product,),**kw)
    return product


def pending(g,label):
    g.add_source_item(SourceItem('unreviewed_assembly',label,'Named source operations are represented; historical end/kit/primer assembly and complete original-version applicability unreviewed.'))


PAGE_FILE='sns-seq.html'
TITLE='SNS-seq'
NOTES='01_sns-seq.html'
SOURCE='Published original PMC3205567 Resultsinitialoverview/Methods Nascentstrandabundanceassay source1368–1380; DOI10.1101/gr.124644.111.'
CAVEAT = (
    'Selected 2011 host nascent-strand workflow. The cited Wang preparation supports '
    'an inferred denaturation before the original 400–600 bp size selection. Exact '
    'initial extraction and historical GAII library assembly remain open.'
)
READOUT = (
    'The <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM716435">'
    'K562 nascent-DNA deposit</a> names the Illumina Paired-End DNA Sample Prep Kit and '
    'a Genome Analyzer IIx. Its four runs average 70 archived bases per paired spot. The '
    '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM716436">'
    'matched K562 genomic control</a> has a single-end archive layout. Individual nascent '
    'mate lengths, physical cycles, kit edition and occupied primer sites remain open.'
)
PREVIEWS=(('Complete original nascent-DNA preparation','library'),)
from dataclasses import dataclass
@dataclass(frozen=True)
class NascentChain:
    rna:str
    dna:str
    def __post_init__(self):
        if not self.rna or set(self.rna)-set('ACGU') or not self.dna or set(self.dna)-set('ACGT'):raise ValueError('explicit RNAprimer and DNApayload required')
    def rows(self):
        return molecule('selected originalRNA-DNA chain',(Segment('nativeRNAprimer',self.rna),Segment('nativeDNApayload',self.dna))).rows()
    def complementary_dna(self):
        # Conditional complete-copy class only; reaction efficiency/priming sites unassigned.
        return revcomp(self.dna)

def copied_nascent_scene():
    """Representative copied span, with original RNA and reaction companions retained."""
    payload = "N" * 24
    original = [role("native RNA leader", inferred=True),
                Segment("DNA payload", payload, placeholder=True, inferred=True)]
    copy = [Segment("complementary DNA", revcomp(payload), placeholder=True, inferred=True)]
    scene = Scene()
    scene.strand("nascent", original, label="INFERRED — original RNA-primed DNA")
    scene.anneal("copy", copy, to="nascent", pair=("complementary DNA", "DNA payload"),
                 label="representative copied DNA span")
    scene.strand("companions", [role("Other source chains and reaction remnants", inferred=True)])
    return scene


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    cells=g.input('cells','source K562 orMCF7 individualcellpreparation, not pooledcelltypes',K.BIOLOGICAL,state=pop('genomicDNA and RNA-primednascentDNA pluscellularmaterial'),primary=True)
    wang = 'Wang et al. (2004), PMC381644, Methods: Replication initiation analyses'
    extraction = g.input(
        'isolation_stock', 'Referenced genomic and nascent DNA isolation conditions',
        K.CONDITION, source=wang,
    )
    isolated = g.product('isolation_product', 'Recovered genomic and RNA-primed nascent DNA',
                         K.MOLECULAR, state=pop('Genomic and selected nascent DNA classes'))
    g.react('isolation', 'Recover cellular genomic and nascent DNA', S.EXTRACTION,
            ((cells, R.TEMPLATE), (extraction, R.CONDITION)), (isolated,),
            reason='The defining method delegates isolation to Wang et al. with modifications. '
                   'Exact extraction chemistry and modifications remain unresolved.')
    heating = g.input('denature_conditions', 'Reference boiling and rapid cooling',
                      K.CONDITION, source=wang)
    denatured = g.product(
        'denature_product', 'Preparation containing released single nascent strands',
        K.MOLECULAR, state=pop('Selected single nascent strands with RNA primers'),
        inferred=True, source=wang,
    )
    g.react('denature', 'INFERRED — heat-denature DNA before neutral size fractionation',
            S.THERMAL_TREATMENT, ((isolated, R.TEMPLATE), (heating, R.CONDITION)),
            (denatured,), source=wang)
    x = cleanup(g, 'gradient', 'Collect and pool the original 400–600 bp gradient fractions',
                denatured, denatured.state)
    x = cleanup(g, 'dialysis', 'Dialyze the pooled fractions against TE', x, x.state)
    x = cleanup(g, 'gradient_precipitation', 'Precipitate the dialyzed DNA', x, x.state)
    a=g.product('carrier_aliquot','source companion aliquot BEFORE plasmid addition',K.MOLECULAR,state=x.state)
    x2=g.product('selected_aliquot','source separated aliquot without addedplasmidcontrol',K.MOLECULAR,state=x.state)
    carrier=g.input('plasmid','source plasmidDNAcarrier/positivecontrol, exactidentity unreviewed',K.MOLECULAR,state=pop('sourceplasmidcontrol'))
    g.react('aliquot','Source sample divided into twoaliquots before adding plasmid toone',S.SPLIT,((x,R.TEMPLATE),),(x2,a))
    control=g.product('carrier_branch','source aliquot with addedplasmidcarrier/positivecontrol',K.MOLECULAR,state=pop('source nascentDNA plusaddedplasmidcontrol; exact latercontrol useunreviewed'))
    g.react('carrier_addition', 'Add source plasmid only to the companion control aliquot',
            S.GENERIC, ((a, R.TEMPLATE), (carrier, R.STRUCTURAL)), (control,),
            changes_molecule=False)
    g.mark_terminal(Terminal(control.id,Disposition.UNRESOLVED,'Source control aliquot retained; exact later control fate outside selected branch.'))
    x=cleanup(g,'organic','Source phenol-chloroform extraction thenethanolprecipitation/resuspend22µlDEPCwater',x2,x2.state)
    x=op(g,'lambda_digest','Source overnight37C lambdaexonuclease digestion in32µlbuffer plus2µlenzyme; fragmentsremainuntilworkup',S.DIGESTION,x,pop('lambda-treatedRNA-primedDNA, possible survivingbrokenDNA and digestionproducts; no perfect enrichment'),'source lambdaexonuclease',K.CATALYST,R.CATALYST)
    x=op(g,'heat','Source95C10min afterlambda digestion',S.THERMAL_TREATMENT,x,x.state,'source heat condition; no perfectRNA/primer preservation or ideal inactivation assumed')
    x=cleanup(g,'post_digest','Source ethanolprecipitation/resuspend50µlsterilewater afterheat',x,x.state)
    qc=g.product('qc','source aliquot for knownoriginprimer validation',K.QC,state=x.state);rest=g.product('copy_input','remaining source nascentDNA forrandompriming',K.MOLECULAR,state=x.state)
    g.react('qc_split','Source validationPCR aliquot separated frompreparativeDNA',S.SPLIT,((x,R.TEMPLATE),),(qc,rest));g.mark_terminal(Terminal(qc.id,Disposition.QC,'KnownoriginPCR validation only; not nativeNGSlibrary primeraddition.'))
    supplies=g.input('copy_stock','Aggregate source Klenow/DNAPrime random-priming supplies; physical packaging, number of stocks and doses unassigned',K.MOLECULAR)
    enzyme=g.product('copy_enzyme','Actual named DNApolymeraseI Klenow contribution',K.CATALYST)
    primers=g.product('copy_primers','Source random-priming oligo contribution; whole bodies and distribution unassembled',K.OLIGO)
    nts=g.product('copy_nucleotides','DNA synthesis nucleotide supplies, inferred-required functional class; formulation/doses unassigned',K.MOLECULAR)
    g.react('copy_inventory','Expose functional inventory of aggregate source supplies; not a physical separation or asserted premix',S.GENERIC,((supplies,R.STRUCTURAL),),(enzyme,primers,nts),changes_molecule=False)
    x=g.product('copy_product','Copied nascent DNA and reaction remnants',K.MOLECULAR,
                state=copied_nascent_scene())
    g.react('copy','INFERRED — Klenow extends random primers on the nascent DNA',
            S.EXTENSION,((rest,R.TEMPLATE),(enzyme,R.CATALYST),(primers,R.STRUCTURAL),
                         (nts,R.STRUCTURAL)),(x,))
    x=cleanup(g,'copy_cleanup','Source ethanolprecipitation/resuspend30µlsterilewater',x,x.state)
    used=g.product('ga_input','1 µg of double-stranded nascent DNA for sequencing preparation',
                   K.MOLECULAR,state=x.state)
    balance=g.product('unallocated_copy','Any remaining copied DNA',K.MOLECULAR,state=x.state)
    g.react('allocate_ga_input','Allocate the reported 1 µg of double-stranded nascent DNA',
            S.SPLIT,((x,R.TEMPLATE),),(used,balance),changes_molecule=False)
    g.mark_terminal(Terminal(balance.id,Disposition.UNRESOLVED,'Amount and fate of any balance unresolved.'))
    sample_source = 'GEO GSM716435, Extraction protocol for original K562 nascent DNA'
    kit=g.input('ga_library','Illumina Paired-End DNA Sample Prep Kit for K562 nascent DNA',
                K.CONDITION, source=sample_source)
    prepared = g.product('ga_prepared_library', 'Sequencing preparation from the allocated duplex DNA',
                         K.MOLECULAR)
    g.react('library_prep', 'Prepare the selected duplex DNA for GA II sequencing',
            S.MAGIC, ((used,R.TEMPLATE),(kit,R.CONDITION)), (prepared,),
            reason='The deposited sample names the kit family. Historical edition, assembly '
                   'and final adapter architecture remain unresolved.')
    g.declare_reviewed_scope((kit.id,), sample_source)
    lib = g.product('library', 'Nascent-strand library submitted to the Solexa Genome Analyzer II',
                    K.LIBRARY)
    instrument_source = 'Published Genome Research Methods, Nascent strand abundance assay'
    ga = g.input('genome_analyzer', 'Illumina Solexa Genome Analyzer II', K.CONDITION,
                 source=instrument_source)
    g.react('submit_library', 'Submit the prepared nascent-strand library for acquisition',
            S.GENERIC, ((prepared, R.TEMPLATE), (ga, R.CONDITION)), (lib,),
            changes_molecule=False, source=instrument_source)
    g.declare_reviewed_scope(('copy_stock', 'copy_inventory', 'copy', 'copy_cleanup_condition',
                              'copy_cleanup_step', 'allocate_ga_input', ga.id, 'submit_library'),
                             instrument_source)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_uses={'Read 1': 'Map K562 nascent DNA with its mate to hg19',
                   'Read 2': 'Map the opposite end of the K562 nascent DNA fragment to hg19'},
        limitation='The published method sequences the random-primed nascent DNA and sheared '
                   'genomic control separately on the Genome Analyzer II. Both are aligned '
                   'to hg19 with Bowtie. GEO GSM716435 and ENA SRX059276 identify the original '
                   'K562 nascent library as paired on Genome Analyzer IIx. Table 2 primers '
                   'belong to a separate diagnostic aliquot. Exact library oligos and cycles remain open.'))
    g.add_source_item(SourceItem('supplement','Publisher Supplemental Methods, Table 1 and Data Analysis attachment','MainMethods/footnote1411links publisherarticleDOI; actualfile not recovered bystandardfetcher inthispass.'))
    g.add_source_item(SourceItem(
        'linked_isolation', 'Exact isolation adaptations and original DNA Prime/GAII documents',
        'Nascent strand abundance assay, lines 1368–1380, puts known-origin Table 2 primers in '
        'the analytical aliquot and Klenow/DNA Prime copying in the remaining library input. '
        'The GA II platform declaration leaves the historical native adapter order unresolved. '
        'Wang describes denaturation and delegates further extraction chemistry.'))
    return g

def selftest():
    from checks import Check
    c=Check();g=protocol_graph();chain=NascentChain('ACGU','GATTACA')
    c('Analytical validation fraction is typed QC',g.materials['qc'].kind,K.QC)
    c('Copy catalyst derives from actual aggregate supplies',g.steps['copy_inventory'].inputs[0].material,'copy_stock')
    c('Copy consumes the produced catalyst rather than a fresh duplicated stock',g.steps['copy'].inputs[1].material,'copy_enzyme')
    c('Original supplement and precursor obligations remain uncovered',any(k in g.source_coverage for k in ('supplement','linked_isolation')),False)
    c('Neutral gradient consumes the inferred thermally released strands',
      g.steps['gradient_step'].inputs[0].material, 'denature_product')
    c('Original sample split follows precipitation of the dialyzed fractions',
      g.steps['aliquot'].inputs[0].material, 'gradient_precipitation')
    c('No plasmid appears in the split before carrier addition',g.materials['carrier_aliquot'].state is g.materials['selected_aliquot'].state,True)
    c('NativeRNAprimer remains explicit ratherthan a sequencingidentifier',chain.rna,'ACGU')
    c('Selected fullDNAcopy derives from actualDNApayload',chain.complementary_dna(),'TGTAATC')
    c('Nucleasedebris not discarded atdigestion',g.steps['lambda_digest'].outputs,('lambda_digest_product',))
    c('Physicalpostdigestworkup follows sourceheat',g.steps['post_digest_step'].inputs[0].material,'heat_product')
    c('Preparativecopy consumes remainingDNA, notvalidationPCR product',g.steps['copy'].inputs[0].material,'copy_input')
    c('Libraryremains sourcegeometrylimited',bool(g.publication_problems()))
    c('Privatepreview has nofinishedmarker','data-protocol-complete=' not in render_page())
    c.report()
