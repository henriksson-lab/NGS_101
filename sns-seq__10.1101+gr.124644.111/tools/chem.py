"""Protocol-owned source-limited model; no finished-publication marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import Scene, Segment, Construct, revcomp, workflow_from_protocol_graph, workflow_panel
from adapter_ligation import AdapterLigationGeometry
from endprep import blunt_duplex_scene, dA_tail_only, dA_tailed_scene
from illumina import PE_PCR_PRIMER_2, PE_READ2_PRIMER, STEM, TRUSEQ_P5_FULL, TRUSEQ_READ1
from protocol_model import role, molecule
from protocol_graph import (DepositedReadLayout, ProtocolGraph, InputRole as R, MaterialKind as K,
                            StepKind as S, Terminal, Disposition, SourceItem, SequencingPlan)
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from page import head, info
import seqprimers as sp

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
             '<p><a href="' + NOTES + '">Research notes</a></p>',
             '<p>Copy the recovered K562 nascent DNA as duplexes for sequencing and compare '
             'their mapped coverage with an independent genomic DNA library.</p>',
             '<h2>Sequencing readout</h2>',
             info(READOUT),
             sp.read_spec_table((
                 sp.read_spec('Read 1', '35 deposited', 'One end of the randomly primed copy of nascent DNA', 'include'),
                 sp.read_spec('Read 2', '35 deposited', 'Opposite end of the same copied fragment', 'include'),
             ), 'The early supplemental analysis aligns these non-directional mates to hg19. '
                'Genomic coverage is compared with the separate sheared-DNA control.'),
             sp.diagram(g.materials['library'].chemical_state, PE_SEQUENCING_PRIMERS,
                        'INFERRED — legacy paired-end kit reference on copied nascent DNA'),
             '<h2>From the recovered nascent DNA aliquot to the sequencing library</h2>',
             '<p>' + CAVEAT + '</p>',
             workflow_panel(workflow_from_protocol_graph(
                 g, 'pe_amplified', stop_steps=frozenset({'qc_split'}),
                 omit_unchanged=frozenset({'copy_cleanup_step', 'allocate_ga_input', 'pe_size_step'})))]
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


PAGE_FILE='sns-seq.html'
TITLE='SNS-seq'
NOTES='01_sns-seq.html'
SOURCE = ('Published PMC3205567, Methods “Nascent strand abundance assay”, lines 1368–1380, '
          'DOI 10.1101/gr.124644.111.')
PE_GUIDE = 'Illumina 2009 DNA Sequencing Product Guide, Paired-End Sequencing, pp. 62–65'
PE_ORDERS = 'Illumina Adapter Sequences #1000000002694 v22, obsolete Paired End DNA oligos, p. 100'
PE_DONOR = 'GATCGGAAGAGCGGTTCAGCAGGAATGCCGAG'
K562_EXPERIMENT_XML = ('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
                       '?db=sra&id=SRX059276&rettype=full&retmode=xml')
K562_NASCENT_RUNS = ('SRR190808', 'SRR190809', 'SRR190810', 'SRR190811')
PE_SEQUENCING_PRIMERS = (
    sp.SeqPrimer('Read 1', 'PE Read 1', TRUSEQ_READ1, source=PE_ORDERS),
    sp.SeqPrimer('Read 2', 'PE Read 2', PE_READ2_PRIMER, source=PE_ORDERS),
)
CAVEAT = (
    'Klenow copies the recovered nascent DNA. From end repair onward, the route is inferred '
    'from the period Illumina kit family named by the sample deposit. The study kit edition, '
    'native joined ends and occupied primer sites remain open.'
)
READOUT = (
    'The <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM716435">'
    'K562 nascent-DNA deposit</a> names the Illumina Paired-End DNA Sample Prep Kit and '
    'a Genome Analyzer IIx. Each of its four runs stores fixed 35-base forward and reverse reads. The '
    '<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM716436">'
    'matched K562 genomic control</a> has a single-end archive layout. Original instrument '
    'cycles remain open. Read 1 and Read 2 enter '
    'opposite ends of a copied nascent DNA fragment.'
)
PREVIEWS=(('Complete original nascent-DNA preparation','library'),)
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


def paired_end_adapter():
    recipient = (
        Segment('Read 1 arm', TRUSEQ_READ1[:-len(STEM)-1], inferred=True),
        Segment('Recipient stem', TRUSEQ_READ1[-len(STEM)-1:-1], inferred=True),
        Segment('Adapter dT', TRUSEQ_READ1[-1], inferred=True),
    )
    donor = (
        Segment('Donor stem', PE_DONOR[:len(STEM)], inferred=True),
        Segment('Donor arm', PE_DONOR[len(STEM):], inferred=True),
    )
    scene = Scene()
    scene.strand('recipient', recipient)
    scene.anneal('donor', donor, to='recipient', pair=('Donor stem', 'Recipient stem'),
                 unpaired=('Donor arm',), mod5='p')
    scene.ligation_end('recipient', 'Adapter dT', kind='cohesive', polarity='3-prime')
    return scene


def adapted_duplex(tailed, adapter):
    recipient = adapter.strands['recipient'].segs
    donor = adapter.strands['donor'].segs
    scene = Scene()
    top = [*recipient, *tailed.strands['top'].segs, *donor]
    bottom = [*recipient, *tailed.strands['bottom'].segs, *donor]
    scene.strand('top', top, label='INFERRED — one two-ended adapter ligation product')
    scene.anneal('bottom', bottom, to='top', pair=(bottom[3].name, top[3].name),
                 unpaired=('Read 1 arm', 'Donor arm'), label='Opposite ligated strand')
    for strand, parts in (('top', top), ('bottom', bottom)):
        scene.junction(strand, 'Adapter dT', parts[3].name, 'Adapter to insert')
        scene.junction(strand, parts[-3].name, 'Donor stem', 'Insert to adapter')
    return scene


def inferred_kit_workflow(g, used):
    """Conditional library route for the named kit family."""
    payload = Construct([used.state.strands['nascent'].segs[1]], name='Retained nascent DNA')
    phosphates = (True, True)
    material_source = 'GEO GSM716435 names the Illumina Paired-End DNA Sample Prep Kit'
    source = f'{material_source}. {PE_GUIDE}. Historical sequence reference: {PE_ORDERS}.'

    repair = g.input('pe_repair', 'Legacy kit end-polishing polymerase class', K.CATALYST, source=source)
    kinase = g.input('pe_kinase', 'Legacy kit T4 polynucleotide kinase', K.CATALYST, source=source)
    polished = g.product('pe_blunt', 'Reference blunt-ended nascent DNA', K.MOLECULAR,
                         state=blunt_duplex_scene(payload, five_prime_phosphates=phosphates),
                         inferred=True)
    g.react('pe_end_repair', 'INFERRED — polish the copied DNA ends', S.END_REPAIR,
            ((used, R.TEMPLATE), (repair, R.CATALYST), (kinase, R.CATALYST)), (polished,), source=source)
    tail = g.input('pe_tail', 'Legacy kit tailing polymerase', K.CATALYST, source=source)
    datp = g.input('pe_datp', 'Legacy kit dATP', K.MOLECULAR, source=source)
    tailed = g.product('pe_da', 'Reference nascent DNA duplex with opposed 3′ dA ends',
                       K.MOLECULAR, state=dA_tailed_scene(dA_tail_only(
                           payload, top_five_prime_phosphate=True,
                           bottom_five_prime_phosphate=True, inferred=True)), inferred=True)
    g.react('pe_da_tail', 'INFERRED — leave one 3′ dA at each end', S.TAILING,
            ((polished, R.TEMPLATE), (tail, R.CATALYST), (datp, R.NUCLEOTIDES)),
            (tailed,), source=source)

    adapter = g.input('pe_adapter', 'Legacy phosphorylated PE Y adapter', K.ADAPTER,
                      state=paired_end_adapter(), source=source)
    ligase = g.input('pe_ligase', 'Legacy kit DNA ligase', K.CATALYST, source=source)
    ligated = g.product('pe_ligated', 'Reference adapter-bearing nascent strand duplex',
                       K.MOLECULAR, state=adapted_duplex(tailed.state, adapter.state), inferred=True)
    g.react('pe_ligation', 'INFERRED — join the historical PE adapter to both ends', S.LIGATION,
            ((tailed, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)),
            (ligated,), source=source, geometry=AdapterLigationGeometry.known(
                'cohesive', tailed.state, adapter.state,
                statement='The reference adapter has an exposed 3′ dT that pairs to the '
                          'insert’s 3′ dA. The actual study stock and native seals are open.'))
    retained = cleanup(g, 'pe_size', 'Select adapter-bearing DNA in the kit reference',
                       ligated, ligated.state)

    first = g.input('pe_r1_pcr', 'Legacy PE PCR primer 1.0', K.OLIGO,
                    state=Construct([Segment('PE PCR 1.0', TRUSEQ_P5_FULL, inferred=True)]),
                    source=source)
    second = g.input('pe_r2_pcr', 'Legacy PE PCR primer 2.0', K.OLIGO,
                     state=Construct([Segment('PE PCR 2.0', PE_PCR_PRIMER_2, inferred=True)]),
                     source=source)
    pcr = g.input('pe_polymerase', 'Legacy kit PCR polymerase', K.CATALYST, source=source)
    statement = ('In this reference PE2.0 pairs through its terminal 33 bases to the donor '
                 'arm and dA. Its four upstream sequencing-primer bases are carried in as '
                 'a tail. The PE1.0 site is on a first copy.')
    template = Construct(retained.state.strands['top'].segs)
    founder_footprint = len(PE_DONOR) + 1
    daughter = PrimerExtension(template, second.state, founder_footprint, statement).product()
    library = PrimerExtension(daughter, first.state, len(TRUSEQ_READ1),
                              'PE1.0 pairs to the copied distal adapter in the kit reference.'
                              ).product('Reference paired-end nascent DNA library')
    amplified = g.product('pe_amplified', 'Reference library after adapter PCR', K.MOLECULAR,
                          state=Scene.duplex(list(library), label='INFERRED — reference library duplex'),
                          chemical_state=library, inferred=True)
    contact = PCRStrandContact('top', second.id, second.state, founder_footprint)
    g.react('pe_pcr', 'INFERRED — copy both sequencing sites into the library', S.PCR,
            ((retained, R.TEMPLATE), (first, R.STRUCTURAL), (second, R.STRUCTURAL), (pcr, R.CATALYST)),
            (amplified,), source=source, geometry=StrandPCRGeometry(retained.state, (contact,), statement))
    g.declare_reviewed_scope((
        repair.id, kinase.id, 'pe_end_repair', tail.id, datp.id, 'pe_da_tail',
        adapter.id, ligase.id, 'pe_ligation',
        'pe_size_condition', 'pe_size_step', first.id, second.id, pcr.id, 'pe_pcr',
    ), source)
    return amplified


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
    g.declare_reviewed_scope(
        (extraction.id, 'isolation'),
        'Martin et al. final Methods, Nascent strand abundance assay; Wang et al. 2004 '
        'Replication initiation analyses bounds the directly delegated scope. Its upstream '
        'extraction method and exact SNS-specific modifications remain open.',
    )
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
                         (nts,R.NUCLEOTIDES)),(x,))
    x=cleanup(g,'copy_cleanup','Source ethanolprecipitation/resuspend30µlsterilewater',x,x.state)
    used=g.product('ga_input','1 µg of double-stranded nascent DNA for sequencing preparation',
                   K.MOLECULAR,state=x.state)
    balance=g.product('unallocated_copy','Any remaining copied DNA',K.MOLECULAR,state=x.state)
    g.react('allocate_ga_input','Allocate the reported 1 µg of double-stranded nascent DNA',
            S.SPLIT,((x,R.TEMPLATE),),(used,balance),changes_molecule=False)
    g.mark_terminal(Terminal(balance.id,Disposition.UNRESOLVED,'Amount and fate of any balance unresolved.'))
    prepared = inferred_kit_workflow(g, used)
    lib = g.product('library', 'Nascent-strand library submitted to the Solexa Genome Analyzer II',
                    K.LIBRARY, state=prepared.state, chemical_state=prepared.chemical_state,
                    inferred=True)
    instrument_source = 'Published Genome Research Methods, Nascent strand abundance assay'
    ga = g.input('genome_analyzer', 'Illumina Solexa Genome Analyzer II', K.CONDITION,
                 source=instrument_source)
    g.react('submit_library', 'Submit the prepared nascent-strand library for acquisition',
            S.GENERIC, ((prepared, R.TEMPLATE), (ga, R.CONDITION)), (lib,),
            changes_molecule=False, source=instrument_source)
    g.declare_reviewed_scope((
        'cells', 'gradient_condition', 'gradient_step', 'dialysis_condition', 'dialysis_step',
        'gradient_precipitation_condition', 'gradient_precipitation_step', 'plasmid', 'aliquot',
        'carrier_addition', 'organic_condition', 'organic_step', 'lambda_digest_stock',
        'lambda_digest', 'heat_stock', 'heat', 'post_digest_condition', 'post_digest_step',
        'qc_split', 'copy_stock', 'copy_inventory', 'copy', 'copy_cleanup_condition',
        'copy_cleanup_step', 'allocate_ga_input', ga.id, 'submit_library', lib.id,
    ), instrument_source)
    g.declare_reviewed_scope(('denature_conditions', 'denature'), wang)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        deposited_reads=tuple(DepositedReadLayout(run, (('Read 1', 35), ('Read 2', 35)),
                                                 K562_EXPERIMENT_XML) for run in K562_NASCENT_RUNS),
        read_uses={'Read 1': 'Map K562 nascent DNA with its mate to hg19',
                   'Read 2': 'Map the opposite end of the K562 nascent DNA fragment to hg19'},
        limitation='The published method sequences the random-primed nascent DNA and sheared '
                   'genomic control separately on the Genome Analyzer II. Both are aligned '
                   'to hg19 with Bowtie. GEO GSM716435 and ENA SRX059276 identify the original '
                   'K562 nascent library as paired on Genome Analyzer IIx. Its four archived runs '
                   'each store two fixed 35-base reads. Table 2 primers '
                   'belong to a separate diagnostic aliquot. Exact library oligos and cycles remain open.'))
    g.add_source_item(SourceItem(
        'supplement', 'Final publisher Supplemental Methods and Table 1',
        'The explicitly identified 2011-08-03 accepted PDF includes the early Supplemental '
        'Methods and Table 1, supplying non-directional hg19 analysis context. Exact final '
        'supplement revision and native method comparison remain open.'))
    g.add_source_item(SourceItem(
        'linked_isolation', 'Exact isolation adaptations and original DNA Prime/GAII documents',
        'Nascent strand abundance assay, lines 1368–1380, puts known-origin Table 2 primers in '
        'the analytical aliquot and Klenow/DNA Prime copying in the remaining library input. '
        'The inferred paired-end family leaves historical study stock and junction occupancy open. '
        'Wang describes denaturation and delegates further extraction chemistry.'))
    return g

def selftest():
    from checks import Check
    from storage import sources_root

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
    c('Library PCR has a checked local founder contact', g.steps['pe_pcr'].geometry.availability,
      'strand_contacts')
    c('Both final sequencing primers enter the unknown copied nascent DNA',
      tuple(sp.locate(g.materials['library'].chemical_state, primer).strand
            for primer in PE_SEQUENCING_PRIMERS), ('bottom', 'top'))
    c('Submission preserves the inferred library chemistry',
      g.materials['library'].state is g.materials['pe_amplified'].state, True)
    original = (sources_root() / HERE.parent.name /
                'illumina_1000000002694_22_ilmn-adapter-sequences.pdf.txt')
    if original.is_file():
        section = original.read_text().split('Oligonucleotide Sequences for Paired End (PE) DNA')[-1]
        section = section.split('Oligonucleotide Sequences for the Multiplexing Sample')[0]
        adapter = g.materials['pe_adapter'].state
        donor = adapter.strands['donor']
        recipient = adapter.strands['recipient']
        donor_order = 'P-' + Construct(donor.segs).top()
        c('Reference donor phosphorylation and all legacy orders match vendor text',
          donor.mod5 == 'p' and all(order in section for order in (
              donor_order, Construct(recipient.segs).top(), g.materials['pe_r1_pcr'].state.top(),
              g.materials['pe_r2_pcr'].state.top(), *(primer.seq for primer in PE_SEQUENCING_PRIMERS),
          )), True)
    else:
        c.skip('Reference PE oligo transcription', 'cached vendor original unavailable')
    c('Libraryremains sourcegeometrylimited',bool(g.publication_problems()))
    c('Privatepreview has nofinishedmarker','data-protocol-complete=' not in render_page())
    c.report()
