"""TRAC-seq selected m7G cleavage with retained site/upstream material lineage."""
from copy import deepcopy
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from adapter_ligation import AdapterLigationGeometry
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                     feature, revcomp, workflow_from_protocol_graph, workflow_panel)
from illumina import P5, TRIM_SEEN_IN_READ1, TRUSEQ_SMALL_RNA_RA5
from page import head, info
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import molecule, role
from protocol_graph import (
    AnnotationSlot, DetailView, ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
    Disposition, SequencingPlan, SourceItem, Terminal,
)
from protocol_views import render_annotations

SOURCE='Lin et al.2018 DOI10.1016/j.molcel.2018.06.001; accepted manuscript PMC6086580 Results101–103, Discussion137, Methods351–353; VOR/SI applicability unverified'

@dataclass(frozen=True)
class SelectedSite:
    rna: str
    position: int
    selected_m7g: bool
    reduced: bool=False
    cleaved: bool=False
    def __post_init__(self):
        if not self.rna or set(self.rna)-set('ACGU') or type(self.position) is not int or not 0<=self.position<len(self.rna)-1 or self.rna[self.position]!='G':raise ValueError('explicit selected internal G and downstream RNA required')
        if not self.selected_m7g and (self.reduced or self.cleaved):raise ValueError('this selected m7G-reaction relation cannot infer modification from sequence')
        if self.cleaved and not self.reduced:raise ValueError('source reduction precedes selected cleavage')
    def reduce(self):
        if not self.selected_m7g:raise ValueError('caller must explicitly designate selected m7G substrate')
        return replace(self,reduced=True)
    def cleave(self):
        if not self.reduced:raise ValueError('source reduction before aniline')
        return replace(self,cleaved=True)
    @property
    def downstream(self):
        if not self.cleaved:raise ValueError('no released downstream fragment before cleavage')
        return self.rna[self.position+1:]
    @property
    def non_downstream_lineage(self):
        if not self.cleaved:raise ValueError('no assigned product partition before cleavage')
        return self.rna[:self.position+1]
    @property
    def downstream5(self):return 'phosphate' if self.cleaved else 'not assigned'

PAGE_FILE = 'trac-seq.html'
TITLE = 'TRAC-seq — m7G-directed RNA cleavage'
KIT_REFERENCE = 'NEB E7300S/L manual v5.0 (May 2018), pp. 5, 7–8 and 18'
ADAPTER_3 = Segment('3′ SR adapter', TRIM_SEEN_IN_READ1[:21], inferred=True)
ADAPTER_5 = Segment('5′ SR RNA adapter', TRUSEQ_SMALL_RNA_RA5.replace('T', 'U'), inferred=True)
RT_PRIMER = Segment('SR RT primer', revcomp(ADAPTER_3.top), inferred=True)
PHE_REFERENCE = 'https://genesilico.pl/modomics/sequences/420/'
RNA_FRAGMENT = Segment('Remaining cleavage fragment', 'XXXX...XXXX', placeholder=True)
RNA_CUT_BASE = Segment('First retained tRNA-Phe-GAA bases', 'UCC', inferred=True,
                       note='Underlying bases of the mature mouse reference immediately after G46. '
                            'The third C is annotated as 5mC in MODOMICS.')
PROCESSING_ADAPTER = 'AGATCGGAAGAGCACA'

LIBRARY_SOURCE = (
    'Lin et al. 2019, 10.1038/s41596-019-0226-7, Steps 52–62; '
    'Step 62 explicitly links the documented example to the original GSE112670 samples.'
)


def render_page():
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['trac_submission']
    retained = Workflow(MolecularState(
        'Cleavage-derived small-RNA preparation',
        tuple(graph.materials['cleaved'].state.rows())), track_graph=False)
    for key, action, caption in (
        ('ligate_3_rna', 'Add the 3′ adapter to the recovered RNA fragment',
         'The selected downstream fragment keeps its cleavage-derived 5′ end. The other end '
         'gains the primer-binding sequence.'),
        ('ligate_5_rna', 'Seal the 5′ adapter at the cleavage-derived end',
         'The 5′ adapter joins at the phosphate. The first retained RNA base stays immediately '
         'after that boundary in the selected Phe-GAA reference.'),
        ('cdna', 'Copy the tagged fragment into DNA',
         'The selected cDNA copy spans the same first retained base and its adjacent adapter.'),
        ('trac_submission', 'Amplify the selected cDNA for sequencing',
         'The reference product carries the cleavage-side boundary into the library. '
         'The displayed index comes from the vendor reference. The study index remains open.'),
    ):
        state = graph.materials[key].state
        retained.react(action, state.rows(), name=action, note=caption)

    return '\n'.join((
        head(TITLE), f'<main class="wrap"><h1>{TITLE}</h1>',
        '<p><a href="01_trac_seq.html">Research notes</a></p>',
        '<p>TRAC-seq detects candidate tRNA m7G sites from the 5′ ends generated after cleavage. '
        'The new RNA fragment begins one nucleotide after the modified site. The example uses '
        'the mouse Phe-GAA reference flank under the G46 cleavage assignment in Figure 2D.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec('Read 1', plan.read_lengths['Read 1'],
                                   'Align to mature mouse tRNA and count cleavage-associated 5′ starts',
                                   'include'),),
                        'Published single-end setting on NextSeq 500 in the dataset-linked follow-up.'),
        '<p>The matched wild-type treated and AlkB-only runs store variable reads averaging '
        '31.16 and 34.23 bases, respectively. Their archived lengths and the reported 75-base '
        'setting describe different parts of the record.</p>',
        '<p>The analysis compares the fraction of reads that start at the candidate cleavage '
        'boundary among reads covering that site, in treated and AlkB-only samples.</p>',
        '<h2>From the recovered cleavage fragment to the selected library</h2>',
        workflow_panel(retained),
        '<details><summary>Full selected chemical cleavage and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'trac_submission')), '</details>',
        '<details><summary>Vendor primer and index comparisons</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), '</details>',
        '<details><summary>Matched archives and adapter read-through</summary>',
        f'<p>The inferred Phe-GAA start uses the underlying bases in the '
        f'<a href="{PHE_REFERENCE}">mouse mature tRNA reference</a>.</p>',
        info(f'The authors’ dataset-linked processing example trims {PROCESSING_ADAPTER} '
             'when any adapter sequence is present. The published sample records are '
             '<a href="https://www.ncbi.nlm.nih.gov/sra/SRR6936912">treated SRR6936912</a> and '
             '<a href="https://www.ncbi.nlm.nih.gov/sra/SRR6936910">AlkB-only SRR6936910</a>.'),
        '</details>',
        '</main>',
    ))


def ligated_rna_scene(recipient, donor, *, rt_primer=None):
    """Carry the selected RNA strand and supplied SR adapter into its local product."""
    attached_at_five = rt_primer is not None
    parts = [*donor, *recipient] if attached_at_five else [*recipient, *donor]
    scene = Scene()
    scene.strand('selected RNA', parts, mod5='' if attached_at_five else 'p', mod3='NH2')
    scene.junction('selected RNA', RNA_FRAGMENT.name, ADAPTER_3.name, '3′ adapter ligation')
    if attached_at_five:
        scene.junction('selected RNA', donor[-1].name, recipient[0].name, '5′ adapter ligation')
        scene.anneal('retained RT primer', rt_primer, to='selected RNA',
                     pair=(rt_primer[0].name, ADAPTER_3.name))
    return scene


def inferred_library(g, rna):
    """Use the authors’ dataset-linked follow-up for the library operation order."""
    def ligand(key, template, end):
        five_prime = end == '5′'
        stock = Scene()
        stock.strand(f'{end} SR adapter', [ADAPTER_5 if five_prime else ADAPTER_3],
                     mod5='' if five_prime else 'rApp', mod3='OH' if five_prime else 'NH2')
        adapter = g.input(key + '_adapter', f'{end} SR adaptor in the dataset-linked E7300S reference',
                          K.ADAPTER, state=stock)
        enzyme = g.input(key + '_enzyme', f'NEBNext {end} ligation enzyme mix', K.CATALYST)
        adapter_strand = stock.strands[f'{end} SR adapter'].segs
        if five_prime:
            adapted = ligated_rna_scene(template.state.strands['selected RNA'].segs, adapter_strand,
                                        rt_primer=template.state.strands['retained RT primer'].segs)
        else:
            adapted = ligated_rna_scene(template.state.strands['downstream RNA'].segs, adapter_strand)
        product = g.product(key + '_rna', f'RNA preparation after {end} adaptor attachment',
                            K.MOLECULAR, state=adapted)
        stock.ligation_end(f'{end} SR adapter',
                           ADAPTER_5.name if five_prime else ADAPTER_3.name,
                           kind='single-strand', polarity='3-prime' if five_prime else '5-prime',
                           text='SR adapter 3′ hydroxyl' if five_prime else 'SR adapter 5′ rApp')
        if five_prime:
            receiving = deepcopy(template.state)
            receiving.ligation_end('selected RNA', RNA_CUT_BASE.name, kind='single-strand',
                                   polarity='5-prime', owner='substrate',
                                   text='Cleavage-derived RNA 5′ phosphate')
            statement = 'The inferred E7300 ligation joins the 5′ SR adapter 3′ hydroxyl to the cleavage-derived RNA 5′ phosphate.'
        else:
            receiving = deepcopy(template.state)
            receiving.ligation_end('downstream RNA', RNA_FRAGMENT.name,
                                   kind='single-strand', polarity='3-prime', owner='substrate',
                                   text='Available 3′ hydroxyl in the selected RNA class')
            statement = 'The inferred E7300 ligation joins an available RNA 3′ hydroxyl to the 3′ SR adapter 5′ rApp.'
        geometry = AdapterLigationGeometry.known(
            'single-strand', template.state, receiving, stock,
            statement=statement + ' Study lot and population-wide end availability remain unassigned.')
        g.react(key, f'INFERRED — {end} SR adaptor ligation', S.LIGATION,
                ((template, R.TEMPLATE), (adapter, R.STRUCTURAL), (enzyme, R.CATALYST)),
                (product,), geometry=geometry)
        return product

    ligated = ligand('ligate_3', rna, '3′')
    primer = g.input('sr_rt_primer', 'SR RT primer in the dataset-linked E7300S reference', K.OLIGO,
                     state=molecule('Inferred SR RT primer', (RT_PRIMER,)))
    hybrid_scene = deepcopy(ligated.state)
    hybrid_scene.anneal('retained RT primer', [RT_PRIMER], to='selected RNA',
                        pair=(RT_PRIMER.name, ADAPTER_3.name))
    hybrid = g.product('rt_primed_rna', 'SR RT primer annealed to 3′ adaptor-bearing molecules',
                       K.MOLECULAR, state=hybrid_scene)
    g.react('anneal_rt_primer', 'INFERRED — anneal SR RT primer before 5′ adaptor ligation',
            S.HYBRIDIZATION, ((ligated, R.TEMPLATE), (primer, R.STRUCTURAL)), (hybrid,))
    ligated = ligand('ligate_5', hybrid, '5′')
    rt = g.input('rt_enzyme', 'ProtoScript II reverse transcriptase', K.CATALYST)
    rna_parts = ligated.state.strands['selected RNA'].segs
    cDNA_view = Construct([
        *ligated.state.strands['retained RT primer'].segs,
        *complement_segments(rna_parts[:-1]),
    ], name='Selected first-strand cDNA')
    rt_view = Scene()
    rt_view.strand('selected first-strand cDNA', cDNA_view.segments, label=cDNA_view.name)
    rt_view.strand('carried RNA', ligated.state.strands['selected RNA'].segs,
                   label='Adapter-bearing RNA retained; occupancy after RT unassigned')
    cdna = g.product('cdna', 'First-strand cDNA reaction preparation',
                     K.MOLECULAR, state=rt_view, chemical_state=cDNA_view, inferred=True)
    # The primer port refers to the same annealed reagent, with no second addition.
    g.react('reverse_transcribe', 'INFERRED — reverse transcribe adaptor-bearing RNA at 60 °C',
            S.REVERSE_TRANSCRIPTION, ((ligated, R.TEMPLATE), (ligated, R.SELF_PRIMER), (rt, R.CATALYST)),
            (cdna,))
    sr_contact = ADAPTER_5.top.replace('U', 'T')[:-5]
    sr_primer = Construct([
        Segment('P5', P5, inferred=True),
        Segment('SR primer contact arm', sr_contact, inferred=True),
    ], name='NEBNext SR primer reference')
    forward = g.input('sr_pcr_primer', sr_primer.name, K.OLIGO, state=sr_primer,
                      source=KIT_REFERENCE, inferred=True)
    first_geometry = StrandPCRGeometry(
        cdna.state,
        (PCRStrandContact('selected first-strand cDNA', forward.id, sr_primer, len(sr_contact)),),
        'The E7300 v5.0 SR primer can found a copy on the selected first strand shown here. '
        'Its terminal internucleotide bond is phosphorothioate. The actual 2018 stock '
        'and opposite contact remain open.',
    )
    first_contact, = first_geometry.bindings()
    index = g.input('index_primer', 'One NEBNext index primer; study member unassigned', K.OLIGO,
                    chemical_state={'index_primer_species_in_reaction': 1},
                    source=LIBRARY_SOURCE)
    polymerase = g.input('pcr_enzyme', 'LongAmp Taq in amplification mix', K.CATALYST)
    index_reference = Construct([
        Segment('NEB Set 1 upstream primer arm', 'CAAGCAGAAGACGGCATACGAGAT', inferred=True),
        Segment('NEB Set 1 index example', 'CGTGAT', inferred=True,
                feature=feature('trac_reference_index', 'sample_index', 'fixed')),
        Segment('NEB Set 1 primer 3′ arm', 'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT', inferred=True),
    ], name='NEB Index 1 primer reference')
    second_contact = PrimerExtension(
        first_contact.product(), index_reference, len(RT_PRIMER.top),
        'In the vendor comparator, Index Primer 1 pairs to the copied RT-primer region.',
    )
    reference_strand = second_contact.product()
    reference = Scene.duplex(
        reference_strand.segments,
        label='INFERRED — reference amplified library using the vendor example index',
        unpaired=tuple(part.name + "'" for part in reference_strand if part.is_role_token()),
    )
    amplification_mix = deepcopy(reference)
    amplification_mix.strand('possible original first-strand cDNA', cDNA_view.segments,
                             label='Possible original template in the vendor-reference PCR')
    amplification_mix.strand('possible RNA-derived material', rt_view.strands['carried RNA'].segs,
                             label='Possible RNA or RNA-derived fragments before cleanup')
    amplified = g.product('amplified_library', 'Indexed double-stranded DNA library preparation',
                          K.LIBRARY, state=amplification_mix, inferred=True)
    g.react('pcr', 'INFERRED — PCR with SR and index primers', S.PCR,
            ((cdna, R.TEMPLATE), (forward, R.STRUCTURAL), (index, R.STRUCTURAL),
             (polymerase, R.CATALYST)), (amplified,),
            geometry=first_geometry)
    g.annotate(DetailView(
        'pcr', 'INFERRED — conditional SR primer contact on first-strand cDNA',
        first_contact.statement + ' The E7300 kit geometry comes from the dataset-linked follow-up and its vendor reference. The 2018 TRAC kit lot remains open.',
        state=first_contact.rows(),
    ))
    g.annotate(DetailView(
        'pcr', 'INFERRED — conditional indexed primer contact after the first copy',
        second_contact.statement + ' The terminal bond is phosphorothioate. This index is a vendor example.',
        state=second_contact.rows(),
    ))
    purification = g.input('library_cleanup_reagent', 'QIAquick PCR purification workup', K.SELECTION)
    cleaned = g.product('cleaned_library', 'Purified DNA library preparation',
                        K.LIBRARY, state=reference, inferred=True)
    waste = g.product('library_cleanup_waste', 'Separated library workup fractions', K.WASTE)
    g.react('library_cleanup', 'INFERRED — clean up the amplified DNA library', S.CLEANUP,
            ((amplified, R.TEMPLATE), (purification, R.SELECTION)), (cleaned, waste))
    g.discard(waste, 'QIAquick physical separation; partition unquantified.')
    final = g.product('library', 'Library retained for sequencing', K.LIBRARY,
                      state=cleaned.state, inferred=True)
    size_qc = g.product('size_qc_aliquot', 'Aliquot of the purified DNA library for sizing', K.QC,
                        state=cleaned.state, source=LIBRARY_SOURCE, inferred=True)
    g.react('library_qc', 'Allocate purified library for size QC and sequencing', S.SPLIT,
            ((cleaned, R.TEMPLATE),), (size_qc, final), source=LIBRARY_SOURCE)
    size_method = g.input('library_sizing_method', 'Bioanalyzer or ScreenTape sizing',
                          K.CONDITION, source=LIBRARY_SOURCE)
    size_profile = g.product('library_size_profile', 'Analytical size distribution of indexed DNA',
                             K.QC, source=LIBRARY_SOURCE)
    g.react('measure_library_size', 'Measure DNA size on the separate analytical aliquot',
            S.GENERIC, ((size_qc, R.TEMPLATE), (size_method, R.CONDITION)), (size_profile,),
            changes_molecule=False, source=LIBRARY_SOURCE)
    g.mark_terminal(Terminal(size_profile.id, Disposition.QC, 'Separate analytical sizing result.'))
    instrument = g.input('trac_nextseq', 'Illumina NextSeq 500', K.CONDITION,
                         source=LIBRARY_SOURCE)
    submitted = g.product('trac_submission', 'Size-checked library at NextSeq acquisition',
                          K.LIBRARY, state=final.state, inferred=True)
    g.react('submit_trac_library', 'Submit the retained library for single-end acquisition',
            S.GENERIC, ((final, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=LIBRARY_SOURCE)
    g.declare_reviewed_scope((instrument.id, 'submit_trac_library', submitted.id), LIBRARY_SOURCE)
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1',),
        read_lengths={'Read 1': 75},
        read_uses={'Read 1': 'Trim adapter read-through when present. Align to mature mouse tRNAs and locate cleavage-associated '
                               'read starts downstream of candidate m7G sites.'},
        limitation='The dataset-linked protocol steps 61–62 specify single-end 75 bp on NextSeq 500 '
                   'and identify GSM3076144 / SRR6936912 as the treated wild-type R1/E mouse ES cell '
                   'example. SRR6936912 and the matched AlkB-only SRR6936910 store a single variable-length read '
                   'with respective means of 31.16 and 34.23 bases. That run identification does not resolve study-era index identity or '
                   'the occupied sequencing-primer contact.'))
    g.declare_reviewed_scope((
        'ligate_3_adapter', 'ligate_3_enzyme', 'ligate_3', 'sr_rt_primer', 'anneal_rt_primer',
        'ligate_5_adapter', 'ligate_5_enzyme', 'ligate_5', 'rt_enzyme', 'reverse_transcribe',
        'sr_pcr_primer', 'index_primer', 'pcr_enzyme', 'pcr',
        'library_cleanup_reagent', 'library_cleanup', 'library_qc', 'library_sizing_method',
        'measure_library_size', 'library',
    ), LIBRARY_SOURCE + ' Component reference: ' + KIT_REFERENCE + '.')


def protocol_graph():
    g=ProtocolGraph('TRAC-seq — reduction/aniline route with inferred library construction',authority=SOURCE,representation='published_instance')
    isolated = g.input('small_rna', 'Selected small RNA from the wild-type R1/E mouse ES cell TRAC preparation',
                       K.MOLECULAR, primary=True)
    wt = g.input('alkb_wt', 'Wild-type AlkB', K.CATALYST)
    variant = g.input('alkb_d135s', 'D135S AlkB', K.CATALYST)
    prior = g.product('alkb_rna', 'AlkB-treated small RNA preparation', K.MOLECULAR)
    g.react('alkb_treatment', 'Treat isolated small RNA with both reported AlkB proteins',
            S.CHEMICAL_CONVERSION, ((isolated, R.TEMPLATE), (wt, R.CATALYST),
                                    (variant, R.CATALYST)), (prior,), source=SOURCE,
            reason='The defining TRAC Methods assign both enzymes. Study-specific '
                   'pretreatment formulation and site-level conversion remain unassigned.')
    reduction_source = 'Published TRAC-seq Methods, PMC6086580 line 353'
    hydride = g.input('hydride', '0.1 M sodium borohydride reductant', K.MOLECULAR,
                      source=reduction_source)
    reduction_hold = g.input('reduction_hold', '30 min on ice in darkness',
                             K.CONDITION, source=reduction_source)
    g.declare_reviewed_scope((reduction_hold.id,), reduction_source)
    carrier=g.input('free_m7gtp','1mM free m7GTP methylation carrier; separate from covalent RNA residues',K.MOLECULAR)
    reduced=g.product('reduced','Reduced RNA-site paths plus free carrier/reduction products and unreacted material; no residue deletion',K.MOLECULAR,chemical_state={'RNA_site':'reduction-treated selected m7G; detailed reduced/intermediate structure unassigned','free_carrier':'separate molecular population; not RNA incorporation'})
    g.react('reduce','Source RNA reduction in free m7GTP-containing solution',S.CHEMICAL_CONVERSION,((prior,R.TEMPLATE),(hydride,R.STRUCTURAL),(carrier,R.STRUCTURAL),
             (reduction_hold,R.CONDITION)),(reduced,),source=reduction_source)
    def precipitate(key, x, reagent_label):
        reagent = g.input(key + '_reagents', reagent_label, K.SELECTION)
        keep=g.product(key+'_rna','Physically recovered RNA-containing population; soluble-product carryover unassigned',K.MOLECULAR,state=x.state)
        waste=g.product(key+'_waste','Physical precipitation supernatant/wash fractions',K.WASTE)
        g.react(key,'Source ethanol precipitation',S.CLEANUP,((x,R.TEMPLATE),(reagent,R.SELECTION)),(keep,waste));g.discard(waste,'Physical source precipitation fractions');return keep
    ready = precipitate('first_precipitation', reduced,
                        'Sodium acetate and cold ethanol for recovery after reduction')
    aniline=g.input('aniline','Water/glacialaceticacid/aniline7:3:1,roomtemperature/dark2h',K.CONDITION)
    cleavage_products = Scene()
    cleavage_products.strand('downstream RNA', [RNA_CUT_BASE, RNA_FRAGMENT],
                             label='Selected fragment downstream of m7G', mod5='p')
    cleavage_products.strand('upstream RNA', [role('Upstream RNA interval')],
                             label='INFERRED — upstream fragment, end chemistry unassigned')
    cleavage_products.strand('uncut RNA', [role('RNA with no assigned cleavage')],
                             label='Residual RNA population, extent unassigned')
    cleaved = g.product(
        'cleaved', 'Aniline cleavage reaction preparation', K.MOLECULAR,
        state=cleavage_products,
        chemical_state={
            'downstreamRNA': 'Starts after selected m7G with 5′ phosphate',
            'other_material': 'Includes upstream RNA and site-derived products with unassigned structure',
        },
    )
    g.react('cleave', 'INFERRED — aniline cleavage separates the flanking RNA intervals',
            S.CHEMICAL_CONVERSION, ((ready, R.TEMPLATE), (aniline, R.CONDITION)),
            (cleaved,))
    final = precipitate('second_precipitation', cleaved,
                        'Ethanol precipitation after aniline cleavage; other additives unspecified')
    inferred_library(g, final)
    g.declare_reviewed_scope(['small_rna','alkb_wt','alkb_d135s','alkb_treatment','hydride','free_m7gtp','reduce','first_precipitation_reagents','first_precipitation','aniline','cleave','second_precipitation_reagents','second_precipitation'],SOURCE)
    g.add_source_item(SourceItem(
        'unreviewed_full_chemistry', 'Unresolved inherited methods and study library geometry',
        'The 2018 TRAC-seq paragraph reports a cDNA library without naming its kit. '
        'The adjacent meRIP-seq procedure names a NEBNext set. The 2019 authors’ '
        'dataset-linked TRAC protocol documents one index primer per reaction, and the E7300 guide supplies a conditional comparison. The '
        '2018 kit edition and actual sequencing contacts remain open. The publisher '
        'Supplemental Information PDF mmc1 supplies figures and variant annotations, '
        'rather than the detailed native library chemistry needed here. Outstanding '
        'upstream procedural sources also remain open.'))
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();p=SelectedSite('ACGUA',2,True).reduce().cleave()
    c('released3′fragment starts after selectedG with source5′p',(p.downstream,p.downstream5),('UA','phosphate'))
    c('selected site is retained in non-downstream residue lineage',p.non_downstream_lineage+p.downstream,p.rna)
    c('non-RAGGU context is not falsely excluded when caller supplies selectedm7G',p.selected_m7g,True)
    try:SelectedSite('ACGUA',2,False).reduce();bad=False
    except ValueError:bad=True
    c('sequenceG alone does not imply reactive methylation',bad,True)
    graph = protocol_graph()
    geometry = graph.steps['pcr'].geometry
    c('The reference SR contact is on the PCR input strand with the copied 5′ adapter',
      (geometry.template is graph.materials['cdna'].state,
       tuple((contact.strand, contact.primer_id, contact.anneal_nt) for contact in geometry.contacts)),
      (True, (('selected first-strand cDNA', 'sr_pcr_primer', 21),)))
    simulated_library = graph.materials['trac_submission'].state
    c('Both library strands retain the copied Phe-GAA cleavage-side bases',
      tuple(tuple(part.top.upper() for part in simulated_library.strands[strand].segs
                  if RNA_CUT_BASE.name in part.name) for strand in ('top', 'bottom')),
      (('GGA',), ('TCC',)))
    original=Source(sources_root()/'trac-seq__10.1016+j.molcel.2018.06.001'/'j.molcel.2018.06.001_PMC6086580.xml.txt','accepted manuscript Methods353')
    if have(c,original,label='source freecarrier/cleavage check'):
        text=' '.join(original.path.read_text().split());c('source explicitly identifies free m7GTP carrier','1 mM free m7GTP' in text,True)
    c.report()
if __name__=='__main__':selftest()
