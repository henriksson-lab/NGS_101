"""ac4C-seq selected RNA chemistry and complementary DNA report remain distinct."""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from copy import deepcopy
from protocol_graph import DepositedReadLayout, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,DetailView,AnnotationSlot
from adapter_ligation import AdapterLigationGeometry
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, panel, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from pcr import PCRGeometry, PrimerExtension
from illumina import NEBNEXT_UNIVERSAL_PRIMER, TRUSEQ_READ2
from protocol_views import render_annotations

PAGE_FILE = 'ac4c-seq.html'
RNATAG = ('Shishkin et al. 2015, DOI 10.1038/nmeth.3313, Online Methods '
          '“Generation and sequencing of cDNA libraries”, PMC4712044 lines 234–239')
ENGREITZ = ('Engreitz et al. 2013, DOI 10.1126/science.1237973, '
            'published Supplementary Materials p. 7, RAP RNA sequencing')
SOURCE='Sas-Chen et al.2020 DOI10.1038/s41586-020-2418-2; accepted manuscript PMC8130014 Results100, library Methods228–230; VOR/SI applicability unverified'

FASTAP_SOURCE = ('Associated manuscript PMC8130014, library Methods line 228; Thermo Scientific '
                 'FastAP product information MAN0012876, pp. 1–2 (terminal specificity)')
HELIX_45 = ('GUUUC', 'GUAG')
HELIX_45_SOURCE = ('Sas-Chen et al. Figure 1c/d, measured human helix 45; Ito et al. '
                   'PMC4276842, Figure 1A, C1842; RefSeq NR_003286.4 positions 1837–1846')


@dataclass(frozen=True)
class Site:
    origin: str='ac4C'
    residue: str='ac4C'
    first_dna: str|None=None
    acetyl_products: bool=False
    def __post_init__(self):
        if self.origin not in {'ac4C','C'} or self.residue not in {'ac4C','C','N4-acetyltetrahydrocytidine'}:raise ValueError('selected cytidine-path classes only')
        if self.origin=='C' and self.residue!='C':raise ValueError('unmodified origin cannot acquire acetylation in this path')
        if self.first_dna is not None:
            allowed={'A','G'} if self.residue=='N4-acetyltetrahydrocytidine' else {'G'}
            if self.first_dna not in allowed:raise ValueError('outside selected C>T/nonmutation copying paths; background outcomes unmodelled')
    def deacetylate(self):
        if self.first_dna is not None:raise ValueError('RNA pretreatment precedes copying')
        return replace(self,residue='C',acetyl_products=self.origin=='ac4C')
    def reduce_selected(self):
        if self.first_dna is not None:raise ValueError('reduction precedes copying')
        return replace(self,residue='N4-acetyltetrahydrocytidine' if self.residue=='ac4C' else self.residue)
    def copy_selected(self,base='A'):return replace(self,first_dna=base)
    @property
    def reported(self):
        if self.first_dna is None:raise ValueError('reference report requires actual copying path')
        return {'A':'T','G':'C'}[self.first_dna]

def spike1_window(residue):
    """Local window around the sole cytidine in Supplementary Table 1a ac4C_spike1."""
    sc = Scene()
    sc.strand('ac4C_spike1', [
        Segment('Printed upstream RNA', 'UGUUAGUA'),
        Segment(residue, '[' + residue + ']', placeholder=True, length_bp=1),
        Segment('Printed downstream RNA', 'AAAUGAUU'),
    ], label='Local ac4C_spike1 RNA window')
    return sc


def helix_45_parts(residue):
    upstream, downstream = HELIX_45
    return (
        Segment('18S 5′ reference flank', upstream),
        Segment('C1842 chemical form', 'C', note=residue),
        Segment('18S 3′ reference flank', downstream),
    )


def helix_45_window(residue):
    view = Scene()
    view.strand('RNA', helix_45_parts(residue), label='Selected human 18S helix 45 interval')
    return view


def helix_45_copy(base):
    upstream, downstream = HELIX_45
    return (
        Segment('Copy of 18S 3′ reference flank', revcomp(downstream.replace('U', 'T'))),
        Segment('First-copy base opposite C1842', base),
        Segment('Copy of 18S 5′ reference flank', revcomp(upstream.replace('U', 'T'))),
    )


def graph_for_control(control='reduced', *, spike_reference=False):
    if control not in {'reduced','alkali_then_reduced','mock'}:raise ValueError('source chemical-control branches only')
    g=ProtocolGraph('ac4C-seq — '+control+' RNA/copying boundary',authority=SOURCE,representation='published_instance')
    site=Site()
    label = ('Published synthetic ac4C_spike1 RNA (Supplementary Table 1a)'
             if spike_reference else 'Representative human 18S rRNA containing ac4C at C1842')
    rna_window = spike1_window if spike_reference else helix_45_window
    prior=g.input('rna',label,K.MOLECULAR,primary=True,chemical_state=site,
                  state=rna_window(site.residue))
    scope=['rna']
    if control=='alkali_then_reduced':
        alk=g.input('alkali','Source mild-alkali pretreatment; sequencing conditions in unreviewed SI',K.CONDITION,inferred=True)
        site=site.deacetylate();out=g.product('deacetylated','Selected RNA ac4C→C path plus acetyl-derived reaction products; no physical removal yet',K.MOLECULAR,chemical_state=site,
                                            state=rna_window(site.residue))
        g.react('deacetylate','Source deacetylation control; complete conversion not predicted',S.CHEMICAL_CONVERSION,((prior,R.TEMPLATE),(alk,R.CONDITION)),(out,));prior=out;scope+=['deacetylate']
    condition=g.input('reduction_condition','AcidicNaCNBH3' if control!='mock' else 'Source mock chemical treatment; sequencing branch buffer/workup unreviewed',K.CONDITION)
    if control!='mock':site=site.reduce_selected()
    reduction_reagent=None
    if control!='mock':reduction_reagent=g.input('reduction_reagent','Source NaCNBH3 molecular reductant; actual NGS dose/acidity/workup remain unreviewed, no validation dose imported',K.MOLECULAR);scope+=['reduction_reagent']
    changed=g.product('treated','Selected RNA residue '+site.residue+'; free reagents/other products retained, rates unassigned',K.MOLECULAR,chemical_state=site,
                      state=rna_window(site.residue))
    g.react('treat','Source reduction/mock chemistry; validation timing not substituted for NGS branch',S.CHEMICAL_CONVERSION,((prior,R.TEMPLATE),(condition,R.CONDITION))+(((reduction_reagent,R.STRUCTURAL),) if reduction_reagent is not None else ()),(changed,));scope+=['reduction_condition','treat']
    ready = g.product('ready', 'Treated RNA entering the native library preparation',
                      K.MOLECULAR, state=changed.state, chemical_state=site, inferred=True)
    g.react('treatment_to_library', 'Unresolved — recover the treated RNA for library preparation',
            S.MAGIC, ((changed, R.TEMPLATE),), (ready,), source=SOURCE,
            reason='The original HeLa workup remains unresolved. The Tris neutralization and '
                       'ethanol recovery in later protocol PMC9103714 steps 13–16 and 20–21 '
                       'describe that separate workflow.')
    g.declare_reviewed_scope(('treatment_to_library',),
                             'Associated manuscript PMC8130014, ac4C-seq library Methods line 228, '
                             'treated RNA entering FastAP; intermediate workup only identified as a gap')
    ap = g.input('fastap', 'FastAP thermosensitive alkaline phosphatase', K.CATALYST,
                 source=FASTAP_SOURCE)
    acceptor = Scene()
    fragment = Segment('Selected RNA fragment', 'X' * 24, placeholder=True)
    rna_parts = ((fragment,) if spike_reference
                 else (*helix_45_parts(site.residue), fragment))
    acceptor.strand('RNA', rna_parts, label='INFERRED — RNA after terminal dephosphorylation',
                     mod5='OH', mod3='OH')
    acceptor.ligation_end('RNA', fragment.name, kind='single-strand',
                          owner='substrate', polarity='3-prime')
    acceptor.note('RNA', 'Selected RNA with free hydroxyl termini. Released phosphate and '
                  'other molecules can remain in the preparation.')
    repaired = g.product('repaired', 'Selected FastAP-treated RNA and reaction companions',
                         K.MOLECULAR, chemical_state=site, state=acceptor, inferred=True,
                         source=FASTAP_SOURCE)
    g.react('fastap_treat', 'INFERRED — prepare a 3′ hydroxyl for RNA adapter ligation',
            S.DEPHOSPHORYLATION, ((ready, R.TEMPLATE), (ap, R.CATALYST)), (repaired,),
            source=FASTAP_SOURCE)
    g.declare_reviewed_scope(('fastap', 'fastap_treat'), FASTAP_SOURCE)
    tagged_view = Scene()
    tagged_view.strand('RNA', (*rna_parts, Segment('Unassigned RNA adapter', 'XXXX',
                                                   placeholder=True)),
                       label='Selected RNA with the source-reported 3′ adapter')
    adapter=g.input('rna_adapter','Source3′RNA adapter; exact original polymer/modifications unreviewed',K.ADAPTER)
    ligase=g.input('t4_ligase','Source T4 ligase; exact kit/type/end conditions unreviewed',K.CATALYST)
    tagged=g.product('tagged','Source adapter-ligated RNA class; other RNA populations unassigned',
                     K.MOLECULAR, chemical_state=site, state=tagged_view)
    g.react('rna_ligation','Source3′RNA adapter ligation',S.LIGATION,((repaired,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST)),(tagged,),geometry=AdapterLigationGeometry.unavailable(
        'The selected RNA acceptor has a 3′ hydroxyl. The original adapter order, activation '
        'and occupied junction remain unresolved.', acceptor));scope+=['rna_adapter','t4_ligase','rna_ligation']
    primer = g.input('rt_primer', 'Inferred RT primer contribution; original order and version unresolved',
                     K.OLIGO, inferred=True, source=RNATAG)
    g.declare_reviewed_scope((primer.id,), RNATAG)
    rt=g.input('tgirt','TGIRT-III',K.CATALYST)
    supplies=g.input('rt_supplies','Actual TGIRT copying aggregate supplies; nucleotide/buffer amounts and stock packaging unreviewed',K.MOLECULAR)
    nts=g.product('rt_nts','Copresent DNA nucleotide functional class for actual copying; no additional dose',K.MOLECULAR)
    buffer=g.product('rt_buffer','Copresent RT buffer functional class; exact source formulation unreviewed',K.CONDITION)
    g.react('rt_inventory','Copresent actual copying-supply classes; not physical separation or a claimed premix',S.GENERIC,((supplies,R.TEMPLATE),),(nts,buffer),changes_molecule=False)
    scope+=['rt_supplies','rt_inventory','rt_nts','rt_buffer']
    copied=site.copy_selected('A' if site.residue=='N4-acetyltetrahydrocytidine' else 'G')
    copying_products = Scene()
    if spike_reference:
        copying_products.strand('RNA template',
                                [Segment('Adapted RNA template', '[adapted RNA]', placeholder=True)])
        cDNA_parts = (Segment('First-strand cDNA', 'X' * 24, placeholder=True),)
        copying_products.strand('First strand', cDNA_parts)
        copying_products.blank(before='First strand')
    else:
        copying_products.strand('RNA template', helix_45_parts(site.residue),
                                label='Local helix 45 RNA template')
        cDNA_parts = helix_45_copy(copied.first_dna)
        copying_products.anneal('First strand', cDNA_parts, to='RNA template',
                                pair=('Copy of 18S 3′ reference flank', '18S 3′ reference flank'),
                                unpaired=('First-copy base opposite C1842',) if copied.first_dna == 'A' else (),
                                label='Representative first DNA strand')
        copying_products.note('First strand', 'The selected copy carries A opposite the reduced site.'
                              if copied.first_dna == 'A' else
                              'The selected copy carries G opposite C1842.')
    hybrid = g.product('hybrid', 'First-strand cDNA and original RNA in the TGIRT reaction',
                       K.MOLECULAR, state=copying_products, inferred=True,
                       chemical_state={'site': copied, 'RNA_retained': True})
    g.react('rt','Source TGIRT copying; selected mismatch/nonmutation class only',S.REVERSE_TRANSCRIPTION,((tagged,R.TEMPLATE),(primer,R.STRUCTURAL),(rt,R.CATALYST),(nts,R.NUCLEOTIDES),(buffer,R.CONDITION)),(hybrid,));scope+=['tgirt','rt']
    separated = Scene()
    copied_ends = ((cDNA_parts[0],) if spike_reference else
                   (Segment('Unassigned RT-side cDNA interval', 'XXXX', placeholder=True),
                    *cDNA_parts, Segment('Unassigned 3′ cDNA interval', 'XXXX', placeholder=True)))
    separated.strand('cDNA', copied_ends, mod3='OH',
                     label='Selected single-stranded cDNA ligation acceptor')
    separated.ligation_end('cDNA', copied_ends[-1].name, kind='single-strand',
                            polarity='3-prime', owner='substrate')
    separated.strand('RNA products', [
        Segment('RNA-derived products', '[RNA-derived material]', placeholder=True),
    ], label='Possible RNA fragments remain in the reaction')
    cdna = g.product('ss_cdna', 'Single-stranded cDNA-containing preparation after RNA degradation',
                     K.MOLECULAR, state=separated, chemical_state=copied, inferred=True)
    degradation = g.input('rna_degradation_mix', 'Inferred RNA degradation condition; native chemistry unresolved',
                          K.CONDITION, inferred=True, source=RNATAG)
    g.react('release_cdna', 'INFERRED — degrade the RNA in the first-strand preparation',
            S.CHEMICAL_CONVERSION, ((hybrid, R.TEMPLATE), (degradation, R.CONDITION)), (cdna,),
            source=RNATAG)
    g.declare_reviewed_scope((degradation.id, 'release_cdna'), RNATAG)
    g.annotate(DetailView('release_cdna', 'INFERRED — cited RAP RNA workup',
                          ENGREITZ + ' specifies alkali hydrolysis, neutralization and bead '
                          'cleanup after synthesis. This defines the reference ordering. The '
                          'RAP precursor uses AffinityScript and includes probe removal. '
                          'The ac4C-seq route names TGIRT-III and its release recipe is unresolved.',
                          state=separated.rows()))
    adapter_region = Segment('second adapter', '[3′ adapter]', placeholder=True)
    adapter_view = Scene()
    adapter_view.strand('second adapter stock', [adapter_region],
                        label='Second donor; ordering and activation unresolved')
    adapter = g.input('cdna_adapter', 'Second adapter for the cDNA 3′ end', K.ADAPTER,
                      state=adapter_view)
    ligase = g.input('cdna_ligase', 'Source T4 ligase for cDNA adapter attachment', K.CATALYST)
    acceptor = cdna.state.strands['cDNA']
    precursor = Scene()
    precursor.strand('single-stranded cDNA product', [*acceptor.segs, adapter_region])
    precursor.junction('single-stranded cDNA product', acceptor.segs[-1].name,
                       adapter_region.name, 'Second adapter attached at the cDNA 3′ end')
    ligation_mix = deepcopy(precursor)
    ligation_mix.strand('possible original cDNA', acceptor.segs, mod3=acceptor.mod3,
                        label='Possible unligated cDNA retaining its 3′ hydroxyl')
    ligated = g.product('ligated_cdna', 'Single-stranded ligated cDNA PCR precursor',
                        K.MOLECULAR, state=ligation_mix, chemical_state=copied)
    g.react('cdna_ligation', 'Ligate the second adapter at the cDNA 3′ end', S.LIGATION,
            ((cdna, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)),
            (ligated,), geometry=AdapterLigationGeometry.unavailable(
                'The manuscript identifies the cDNA 3′ acceptor. The exact adapter order, '
                'activation and extent of RNA removal remain unresolved.', cdna.state, adapter.state))
    _, reference = later_adapter_reference()
    g.annotate(DetailView('cdna_ligation', 'INFERRED — later protocol second-adapter reference',
                          'The later protocol steps 45–47 specify the 5′-phosphorylated, '
                          '3′ ddC-blocked DNA adapter. Its applicability to the original '
                          'study preparation remains open.', state=reference))
    cleanup_source = RNATAG + "; post-ligation SPRI workup"
    beads = g.input('cdna_cleanup_beads', 'SPRI beads from the cited library comparator',
                    K.SELECTION, inferred=True, source=cleanup_source)
    cleanup_view = deepcopy(precursor)
    cleanup_view.strand('possible co-recovered cDNA', acceptor.segs, mod3=acceptor.mod3,
                        label='Possible unligated cDNA; partition in native workup is unresolved')
    recovered = g.product('cleaned_cdna', 'Recovered ligated single-stranded cDNA for PCR',
                          K.MOLECULAR, state=cleanup_view, chemical_state=copied, inferred=True)
    removed = g.product('cdna_cleanup_fractions', 'Physically separated post-ligation fractions',
                        K.WASTE, inferred=True)
    g.react('cleanup_cdna_ligation', 'INFERRED — recover the ligated cDNA after SPRI cleanup',
            S.CLEANUP, ((ligated, R.TEMPLATE), (beads, R.SELECTION)), (recovered, removed),
            source=cleanup_source)
    g.discard(removed, 'Separated in the cited workup. Native recovery and carryover are unassigned.')
    g.declare_reviewed_scope(('cdna_cleanup_beads', 'cleanup_cdna_ligation'), cleanup_source)
    pcr_source = 'Associated PMC8130014, ac4C-seq library preparation, line 228'
    cycles = g.input('pcr_cycle_range', 'Reported 9–12-cycle amplification range',
                     K.CONDITION, source=pcr_source)
    forward = g.input('pcr_forward', 'Source PCR forward primer, identity open', K.OLIGO)
    reverse = g.input('pcr_reverse', 'Source PCR reverse primer, identity open', K.OLIGO)
    polymerase = g.input('pcr_enzyme', 'Source PCR polymerase, identity open', K.CATALYST)
    copied_adapter = Segment('Unassigned sequence at the second adapter end',
                             'XXXX', placeholder=True, inferred=True)
    product_view = Scene.duplex(
        (*copied_ends, copied_adapter),
        label='INFERRED — amplified interval with the second adapter end unresolved',
    )
    product_view.junction('top', copied_ends[-1].name, copied_adapter.name,
                          'Second-adapter boundary, exact bases open')
    amplification_mix = MolecularState(
        'Amplified duplex interval and possible original ligated cDNA',
        tuple(product_view.rows()) + tuple(recovered.state.rows()),
    )
    library = g.product('library', 'Amplified library with remaining PCR material', K.LIBRARY,
                        state=amplification_mix)
    g.react('library_pcr', 'Amplify the ligated cDNA for 9–12 cycles', S.PCR,
            ((recovered, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (polymerase, R.CATALYST), (cycles, R.CONDITION)), (library,),
            geometry=PCRGeometry.unavailable(
                recovered.state, reason='The recovered adapter-ligated ss-cDNA supplies PCR. The '
                'analytical RT control and companion protocol do not establish which ordered '
                'primers occupy the selected library strand or its first copy.'),
            source=SOURCE)
    rap_rt = PrimerExtension(
        Construct([Segment('RiL-19 body, DNA-letter rendering', 'AGATCGGAAGAGCGTCGTG')],
                  name='Engreitz Table S5 RiL-19'),
        Construct([Segment('AR17', 'ACACGACGCTCTTCCGA')], name='Engreitz Table S5 AR17'),
        16, 'AR17 pairs to 16 bases of the RiL-19 body. Its leading 5′ A remains unpaired.',
        template_mod3='ddC',
    )
    g.annotate(DetailView('rt', 'INFERRED — cited Engreitz RAP RNA contact',
                          rap_rt.statement + ' Table S5 and p. 7 establish this RAP reference. '
                          'The original ac4C-seq adapter and primer assignments remain open.',
                          state=rna_reference_contact(rap_rt)))
    rna_adapter = 'AGATCGGAAGAGCACACGTC'
    rt_primer = 'AGACGTGTGCTCTTCCG'
    rt_contact = revcomp(rt_primer[1:])
    upstream = rna_adapter[:rna_adapter.index(rt_contact)]
    later_rt = PrimerExtension(
        Construct([Segment('Later protocol RNA adapter, DNA-letter rendering', rna_adapter)]),
        Construct([Segment('Printed later protocol RT primer', rt_primer)]),
        len(rt_contact),
        'The terminal primer tract pairs with the later RNA adapter; the leading 5′ A is outside '
        'the paired interval.',
    )
    g.annotate(DetailView('rt', 'INFERRED — later protocol RT primer contact',
                          later_rt.statement + ' This reference is calculated from PMC9103714 '
                          'steps 35 and 39; the original study RT primer remains unassigned.',
                          state=rna_reference_contact(later_rt)))
    adapter = reference.strands['cDNA'].segs[-1]
    tagged = Construct([
        Segment('Completed later-protocol RT and first adapter interval',
                rt_primer + revcomp(upstream), inferred=True),
        Segment('cDNA insert', 'X' * 24, placeholder=True),
        adapter,
    ], name='Later ac4C-seq cDNA reference interval')
    universal = Construct([Segment('Later protocol 2P universal primer', NEBNEXT_UNIVERSAL_PRIMER)])
    indexed_arm = Construct([Segment('Fixed 3′ arm of 2P indexed primer family', TRUSEQ_READ2)])
    first = PrimerExtension(tagged, universal, len(adapter.top),
                            'The 2P universal primer pairs with the printed second-adapter body. '
                            'The physical ddC block lies beyond the drawn footprint.')
    second = PrimerExtension(first.product('Conditional 2P first copy'), indexed_arm,
                             len(rt_primer) + len(upstream),
                             'The indexed primer arm pairs with the reciprocal copy of the RT and '
                             'first-adapter interval.')
    for contact in (first, second):
        g.annotate(DetailView('library_pcr', 'INFERRED — later protocol 2P primer contact',
                              contact.statement + ' The 2020 library orders and occupancy remain open.',
                              state=contact.rows()))
    reference_product = second.product('Conditional 2P amplicon')
    reference_duplex = Scene.duplex(
        reference_product.segments, label='INFERRED — duplex after the two later 2P copies',
        unpaired=tuple(part.name + "'" for part in reference_product if part.is_role_token()),
    )
    g.annotate(DetailView('library_pcr', 'INFERRED — downstream amplicon in the later protocol',
                          'The later protocol primer footprints support this local copied interval. '
                          'The indexed 5′ region and native 2020 preparation remain unresolved.',
                          state=reference_duplex))
    matched_run = control == 'reduced' and not spike_reference
    deposit = DepositedReadLayout(
        'SRR9966659', (('Read 1', 37), ('Read 2', 37)),
        'https://www.ebi.ac.uk/ena/browser/api/xml/SRR9966659',
    ) if matched_run else None
    archive = (
        'GSE135826 and GSM4034818/SRX6714147 identify a wild-type HeLa total-RNA reduction replicate '
        'on NextSeq 500. The sample title and characteristics identify HeLa, while the treatment '
        'field also carries a different cell-line protocol. The matching ENA run descriptor '
        'reports two 37-base application reads. Instrument cycles and study primer sites '
        'remain open. '
        if matched_run else ''
    )
    comparisons = (
        "Published Supplementary Table 2, comparisons sheet, human experiment 1, associates "
        "HeLa total-RNA reduction with a separate mock library comparison and independently listed "
        "deacetylation and NAT10 knockout comparisons. Its ‘pooled’ label applies to parsed "
        "misincorporation output after JACUSA. Physical library pooling and adapter and primer "
        "identities remain unassigned. "
        if control in {"reduced", "mock"} and not spike_reference else ""
    )
    sequencing_source = 'Associated manuscript PMC8130014, ac4C-seq library Methods line 228'
    if matched_run:
        instrument = 'Illumina NextSeq 500 for the matched HeLa reduction replicate'
        sequencing_source += '; GEO GSM4034818, SRX6714147 and ENA SRR9966659 read descriptor'
    else:
        instrument = 'Illumina NextSeq 500 or NovaSeq 6000, replicate assignment open'
    platform = g.input('sequencing_platform', instrument, K.CONDITION, source=sequencing_source)
    submission = g.product('submission', 'Amplified cDNA submitted for paired Illumina acquisition',
                           K.LIBRARY, state=product_view, inferred=library.inferred)
    g.react('submit_library', 'Submit the analytical library for paired Illumina sequencing',
            S.GENERIC, ((library, R.TEMPLATE), (platform, R.CONDITION)), (submission,),
            changes_molecule=False, source=sequencing_source)
    g.declare_reviewed_scope((platform.id, 'submit_library', submission.id), sequencing_source)
    g.sequence(submission, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        deposited_reads=(deposit,) if deposit else (),
        read_uses={'Read 1': 'Map the pair in strand-specific mode for transcript assignment',
                   'Read 2': 'Map the pair in strand-specific mode for transcript assignment'},
        limitation=archive + comparisons + 'Manuscript Methods report paired reads of 25–55 bases per end on NextSeq 500 '
                   'or NovaSeq 6000. The associated manuscript quantifies expression using '
                   'paired, strand-specific alignments. The published archaeal site workbook is a separate comparison. Exact human library and read geometry remain open.'))
    g.declare_reviewed_scope((cycles.id,), pcr_source)
    scope += ['cdna_adapter', 'cdna_ligase', 'cdna_ligation',
              'pcr_forward', 'pcr_reverse', 'pcr_enzyme', 'library_pcr']
    g.declare_reviewed_scope(scope,SOURCE)
    g.add_source_item(SourceItem(
        'unreviewed_chemistry_library', 'Native HeLa library reagent orders and acquisition',
        'The associated manuscript Methods identifies the two ligations, TGIRT copy, 9–12-cycle '
        'PCR and paired 25–55-base acquisition across NextSeq 500 and NovaSeq 6000. The sample '
        'description separates the chosen HeLa total-RNA experiment from the later poly(A)-enriched '
        'HeLa set and HEK-293T experiments. Engreitz Table S5 and the later ac4C-seq protocol '
        'identify their own oligos. Exact selected workup, native adapter and primer assignments, '
        'occupied contacts and sample-specific instrument cycle masks remain open.'))
    return g

def protocol_graph():return graph_for_control()


def sanger_primer_contact():
    """Compute the 3′ contact on the printed in vitro transcript for Sanger validation."""
    tail = Segment('Printed 3′ template interval', 'GAGGAAGAGAATGTATTAATGGTGGGAG')
    primer = Segment('synthetis-singleC_rev', 'CTCCCACCATTAATACATTCTCTTCCTC')
    if revcomp(primer.top) != tail.top:
        raise ValueError('The source Sanger RT primer must match the printed spike-in interval')
    local_rna = Segment(tail.name, tail.top.replace('T', 'U'))
    view = Scene()
    view.strand('RNA validation transcript', (local_rna,),
                label='3′ RNA interval of the synthetic single-ac4C transcript')
    view.anneal('Sanger RT primer', (primer,), to='RNA validation transcript',
                pair=(primer.name, local_rna.name), label='Published Sanger validation RT primer')
    return view


def rna_reference_contact(extension):
    """Render a checked RT footprint on its original phosphorylated RNA adapter."""
    start, end = extension.site()
    adapter = extension.template.top().replace('T', 'U')
    head = Segment('Unpaired 5′ RNA adapter region', adapter[:start])
    target = Segment('RNA primer-binding interval', adapter[start:end])
    tail = Segment('RNA beyond primer contact', adapter[end:])
    primer = extension.primer.top()
    leader = Segment('Unpaired 5′ primer base', primer[:-extension.anneal_nt])
    anchor = Segment('Paired DNA primer region', primer[-extension.anneal_nt:])
    scene = Scene()
    scene.strand('RNA adapter', tuple(part for part in (head, target, tail) if part.top),
                 label=extension.template.name, mod5='Phos', mod3='ddC')
    scene.anneal('DNA primer', (leader, anchor), to='RNA adapter',
                 pair=(anchor.name, target.name), unpaired=(leader.name,),
                 label=extension.primer.name)
    scene.arrow('DNA primer', 'Copy toward the RNA template 5′ end')
    return scene


def later_adapter_reference():
    """Selected single-strand ligation in the later ac4C-seq protocol."""
    cdna = Segment('First-strand cDNA', '[cDNA]', placeholder=True)
    adapter = Segment('Printed later-protocol adapter body', 'AGATCGGAAGAGCGTCGTGTAG')
    ready = Scene()
    ready.strand('cDNA', (cdna,), label='Single-stranded cDNA after RNA hydrolysis and cleanup',
                 mod3='OH')
    ready.strand('adapter', (adapter,), label='Later ac4C-seq adapter', mod5='Phos', mod3='ddC')
    joined = Scene()
    joined.strand('cDNA', (cdna, adapter), label='Selected ligated cDNA', mod3='ddC')
    joined.junction('cDNA', cdna.name, adapter.name, 'cDNA 3′ to adapter 5′')
    return ready, joined

def render_page():
    from page import head, info
    from seqprimers import unresolved_read_content_table

    graph = protocol_graph()
    acquisition = graph.sequencing['submission']
    ready, _ = later_adapter_reference()
    start = graph.materials['rna']
    route = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('treated', 'Reduce ac4C at the selected RNA site',
         'The modified RNA base is still a cytidine-derived residue.'),
        ('tagged', 'Attach the RNA end adapter before copying',
         'The source reports 3′ attachment. Exact reagent and adapter bases remain open.'),
        ('hybrid', 'Copy the reduced site into first-strand DNA',
         'The selected mismatch places A opposite the reduced C1842 site.'),
        ('ss_cdna', 'Recover a selected single-stranded cDNA',
         'The inferred RNA-degradation route supplies the 3′ cDNA acceptor.'),
        ('cleaned_cdna', 'Carry the second adapter on the cDNA end',
         'The manuscript reports attachment at the 3′ end of the first-strand cDNA.'),
        ('submission', 'Recover the sequenced cDNA duplex interval',
         'The precursor boundary remains visible symbolically. Sequencing reports '
         'the selected A:T pair as T in RNA-reference orientation.'),
    ):
        output = graph.materials[key]
        rows = output.state.rows if isinstance(output.state, MolecularState) else output.state.rows()
        route.react(title, rows, name=output.label, note=caption)
    return '\n'.join((
        head('ac4C-seq — selection and library preparation'),
        '<main class="wrap"><h1>ac4C-seq — selection and library preparation</h1>',
        '<p><a href="01_ac4c_seq.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Paired reads map the RNA fragment. After chemical reduction, a selected '
        'ac4C copying outcome gives a C-to-T call in RNA-reference orientation. '
        f'The diagrams follow one internal window around 18S C1842 ({HELIX_45_SOURCE}).</p>',
        '<p>The matched HeLa archive records two 37-base reads. '
        '<a href="https://www.ebi.ac.uk/ena/browser/view/SRR9966659">SRR9966659</a></p>',
        unresolved_read_content_table(
            acquisition.library, acquisition.limitation, acquisition.read_lengths,
            acquisition.acquired_roles, declared_only=True, read_uses=acquisition.read_uses),
        info('Private preview of the reduced-RNA route. The RNA degradation step is inferred '
             'from the cited RNAtag-Seq library method and the downstream single-stranded cDNA '
             'substrate. Exact oligo orders, study cleanup and sequencing primer sites are open.'),
        '<h2>From the reduced RNA site to the paired library</h2>',
        workflow_panel(route),
        '<details><summary>Full endogenous library preparation and source comparisons</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'submission')),
        *(render_annotations(graph, slot, collapse_detail_views=True) for slot in AnnotationSlot),
        '</details>',
        '<details><summary>Published ac4C-seq spike-in control</summary>',
        info('Supplementary Table 1a prints the template for ac4C_spike1. Figure 1e reports '
             'sequencing of these controls. The sequence-bearing reaction below depicts that control. The original endogenous library adapters and priming sites remain unresolved. The view tracks the selected chemical conversion '
             'within the corresponding RNA sequence window.'),
        workflow_panel(workflow_from_protocol_graph(graph_for_control(spike_reference=True), 'treated'),
                       reference=True),
        '</details>',
        '<details><summary>Primer validation and later protocol</summary>',
        '<h2>Sanger validation primer contact</h2>',
        panel(sanger_primer_contact().rows(),
              caption='The Table 1a primer pairs with the printed 3′ end '
                      'of the synthetic validation transcript. The strand-specific '
                      'sequencing-library primer remains unassigned.'),
        '<h2>Later ac4C-seq protocol reference</h2>',
        panel(ready.rows(), caption='Later reference workflow after RNA hydrolysis and cleanup'),
        '</details>',
        '</main>',
    ))

def selftest():
    import xml.etree.ElementTree as ET
    from checks import Check, Source, have
    from storage import sources_root
    c=Check();p=Site().reduce_selected().copy_selected('A')
    c('reduced RNA, complementary DNA and reported base remain distinct',(p.residue,p.first_dna,p.reported),('N4-acetyltetrahydrocytidine','A','T'))
    q=Site().deacetylate().reduce_selected().copy_selected('G')
    c('deacetylated origin survives control and preserves released-material bookkeeping',(q.origin,q.residue,q.reported,q.acetyl_products),('ac4C','C','C',True))
    c('reduced template permits selected nonmutation copy',Site().reduce_selected().copy_selected('G').reported,'C')
    c('RNA retained after selected RT',protocol_graph().materials['hybrid'].chemical_state['RNA_retained'],True)
    g=protocol_graph()
    c('Reduction uses molecular reagent without invented NGS dose',g.materials['reduction_reagent'].kind,K.MOLECULAR)
    c('RT nucleotide class derives from actual supplies',g.producer_of('rt_nts').id,'rt_inventory')
    local_copy = g.materials['hybrid'].state.strands['First strand'].segs
    library = g.materials['submission'].state.strands['top'].segs
    c('Reduced C1842 and the second adapter end persist in the retained library',
      (local_copy, library[1:1 + len(local_copy)], library[-1].name, library[-1].placeholder),
      (list(helix_45_copy('A')), list(helix_45_copy('A')),
       'Unassigned sequence at the second adapter end', True))
    archive = Source(sources_root() / Path(__file__).resolve().parents[1].name / 'SRR9966659.xml',
                     'https://www.ebi.ac.uk/ena/browser/view/SRR9966659')
    if have(c, archive):
        root = ET.parse(archive.path)
        run = root.find(".//RUN[@accession='SRR9966659']")
        library_descriptor = run.find('.//SPOT_DECODE_SPEC')
        coordinates = [int(read.findtext('BASE_COORD'))
                       for read in library_descriptor.findall('READ_SPEC')]
        bounds = [*coordinates, int(library_descriptor.findtext('SPOT_LENGTH')) + 1]
        c('The selected HeLa archive descriptor has two 37-base application reads',
          [end - start for start, end in zip(bounds, bounds[1:])], [37, 37])
    c('Original broad source obligation stays uncovered','unreviewed_chemistry_library' in g.source_coverage,False)
    c.report(exit_on_fail=True)
if __name__=='__main__':selftest()
