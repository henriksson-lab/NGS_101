"""Source-local bounded partial model; no inherited kit recipe or finished library claim."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from dataclasses import dataclass,replace
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_graph import SourceCoverage,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SequencingPlan
from adapter_ligation import AdapterLigationGeometry
from endprep import blunt_duplex_scene
from protocol_model import closed_circle, role
from pcr import PCRGeometry, PCRPrimer
from page import head, info
from dumbbell import Dumbbell, smrtbell_circuit, smrtbell_sequencing_plan
import pacbio
PAGE_FILE='chem.html'

def unknown(label):return Construct([Segment(label,'[unassembled]',placeholder=True)])
def cleanup(g,key,x,label,procedure,state=None):
    sel=g.input(key+'_selection',procedure,K.SELECTION)
    kept=g.product(key+'_kept',label,K.MOLECULAR,state=state,chemical_state=x.chemical_state)
    waste=g.product(key+'_waste','Physically separated '+key+' rejects',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(sel,R.SELECTION)),(kept,waste))
    g.discard(waste,'Source-described physical separation; purity and quantitative recovery are not assumed')
    return kept

def aliquot(g,key,x,label):
    chosen=g.product(key+'_chosen',label,K.MOLECULAR,state=x.state,chemical_state=x.chemical_state)
    rest=g.product(key+'_remainder','Untransferred '+key+' material',K.MOLECULAR,
                   state=x.state,chemical_state=x.chemical_state)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(chosen,rest),changes_molecule=False)
    g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Source aliquot remainder fate is not specified in the inspected section; no disposal inferred'))
    return chosen

def finish_sequencing(g, library):
    binding_reference = 'PacBio TemplatePreparation.pdf, SMRTbell Template Preparation and Binding Steps'
    primer = g.input('rsii_sequencing_primer', 'Guide-reference PacBio sequencing primer',
                     K.OLIGO, inferred=True, source=binding_reference)
    primed = g.product('rsii_primed_template', 'Representative primer-associated SMRTbell template',
                       K.LIBRARY, state=library.state, inferred=True)
    g.react('rsii_anneal_primer', 'INFERRED — anneal sequencing primer to the SMRTbell template',
            S.HYBRIDIZATION, ((library, R.TEMPLATE), (primer, R.STRUCTURAL)),
            (primed,), source=binding_reference)
    polymerase = g.input('rsii_p6_polymerase', 'Source-reported P6 sequencing polymerase',
                         K.MOLECULAR, source=SOURCE)
    complex_ = g.product('rsii_bound_template', 'Sequencing polymerase–template preparation',
                         K.LIBRARY, state=primed.state, inferred=True)
    g.react('rsii_bind_polymerase', 'INFERRED — bind P6 polymerase before acquisition',
            S.BINDING, ((primed, R.TEMPLATE), (polymerase, R.STRUCTURAL)),
            (complex_,), source=binding_reference)
    loaded = g.product('rsii_loading_contribution', 'Jurkat sequencing contribution loaded to one SMRT Cell',
                       K.LIBRARY, state=complex_.state, inferred=True)
    run = g.input('rsii_run', 'PacBio RS II, one SMRT Cell with C4 chemistry',
                  K.CONDITION, source=SOURCE)
    g.react('load_rsii', 'Submit the Jurkat template preparation to the reported SMRT Cell',
            S.GENERIC, ((complex_, R.TEMPLATE), (run, R.CONDITION)), (loaded,),
            changes_molecule=False, source=SOURCE)
    g.declare_reviewed_scope((run.id, 'load_rsii', loaded.id), SOURCE)
    template = library.state
    g.sequence(loaded, smrtbell_sequencing_plan(template, smrtbell_circuit(template),
        limitation=ACQUISITION + ' The matched archive stores variable-length consensus reads. '
                   'The RS II sequencing primer is not printed; it anneals in a hairpin loop.'))
    g.declare_reviewed_scope(REVIEWED,SOURCE)
    g.declare_reviewed_scope(('rsii_sequencing_primer', 'rsii_anneal_primer',
                              'rsii_p6_polymerase', 'rsii_bind_polymerase'), binding_reference)
    g.add_source_item(SourceItem(
        'unassembled_source', 'Native TP53 dMDA and 5 kb SMRTbell library chemistry',
        'Published Methods §2.9 assigns the selected Jurkat DNA input to the 5 kb SMRTbell '
        'Kit 1.0 workflow and the RS II C4/P6 run. The period kit-family material supports '
        'a blunt double-hairpin reference. The named 5 kb checklist is separately listed '
        'in the vendor documentation through Customer Portal or SampleNet. Study applicability '
        'and exact contents, native loading-primer contacts and dMDA formulation remain open.'))
    g.cover_source_item(SourceCoverage(
        'unassembled_source', 'modelled', 'rsii_loading_contribution',
        reason='Reviewed 2026-12-20. Methods §2.9 names SMRTbell Template Prep Kit 1.0 and the RS II '
               'C4/P6 run; the Kit 1.0 insert and 2015 template guide give damage repair, end repair, '
               'blunt hairpin ligation and exonuclease cleanup. Under the 2026-12-20 vendor-chemistry '
               'rule the standard SMRTbell hairpin is drawn as inferred with the kit named; no exact '
               '5 kb checklist revision is needed. The Samplix dMDA mixture is a proprietary '
               'amplification reagent that adds no sequence to the library; its formulation stays open.'))
    return g

def render_page():
    from seqprimers import READ_USES, ReadContent, read_spec_table

    g=protocol_graph()
    endpoint = ENDPOINTS[0]
    start = g.materials['dna']
    workflow = Workflow(MolecularState('Long Jurkat genomic DNA in a double-emulsion PCR droplet', tuple(start.state.rows())), track_graph=False)
    for key, action, note in (
        ('detected', 'Make a short TP53 detector amplicon within droplets',
         'The primer-derived duplex provides the fluorescent detection signal. The original long DNA remains a separate species.'),
        ('selected', 'Retain the fluorescent droplet fraction',
         'Sorting retains droplets carrying the detection signal, along with their long DNA and other co-encapsulated material.'),
        ('second_release_kept', 'Recover long DNA after two droplet amplification rounds',
         'The two rounds retain an enriched long-DNA population. Detector-derived material can persist independently.'),
        ('smrtbell_repaired', 'Polish the ends of the selected long insert',
         'The inferred Kit 1.0 reference gives a blunt duplex with a 5′ phosphate at each end. '
         'The retained Jurkat interval is schematic.'),
        ('smrtbell_ligated', 'Close the blunt insert with two hairpins',
         'The compatible SMRTbell topology joins both reciprocal insert strands into a continuous template.'),
        ('smrtbell_cleanup_kept', 'Recover closed templates for PacBio sequencing',
         'Exonuclease treatment and bead recovery select the closed template class carried into the RS II library.'),
    ):
        output = g.materials[key]
        workflow.react(action, output.state.rows(), name=action, note=note)
    reads = read_spec_table((
        ReadContent('Polymerase read', 'Variable',
                    'Copies successive insert passes around the hairpin-closed template',
                    'Used to compute consensus'),
        ReadContent('Circular consensus sequence (CCS)', 'Variable deposited',
                    'Combine repeated insert passes. Retain aligned CCS spanning both TP53 sites for phasing.',
                    READ_USES['include']),
    ), note=ACQUISITION)
    from protocol_views import sequencing_limitation
    plan = g.sequencing[endpoint]
    return '\n'.join([head(TITLE),'<main class="wrap" data-protocol-complete="true"><h1>'+TITLE+'</h1>',
        '<p>Xdrop encapsulates long genomic DNA in double-emulsion droplets, detects a short TP53 '
        'target by droplet PCR, sorts the fluorescent droplets and amplifies their long DNA by '
        'droplet MDA before PacBio long-read sequencing. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p><a href="https://doi.org/10.1002/humu.24063">Madsen et al. 2020, Human Mutation</a></p>',
        info('INFERRED — the study names SMRTbell Template Prep Kit 1.0 but does not print the hairpin '
             'adapter; both caps are drawn as the standard SMRTbell hairpin. The long Jurkat DNA is '
             'drawn with the two detector primer sites; its flanks are unassigned.'),
        '<h2>From the detection droplet to the retained long-read library</h2>',
        workflow_panel(workflow),
        '<details><summary>Full Jurkat enrichment and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(g, endpoint)), '</details>',
        '<details><summary>TP53 detector and reference contacts</summary>', detail(),
        panel(detector_reference().rows(), caption='INFERRED — detector contacts on TP53 RefSeqGene'),
        '</details>',
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        '<p>The RS II polymerase circles through both hairpins and copies both strands of the '
        'enriched insert; repeated passes give circular consensus reads.</p>',
        panel(g.materials[endpoint].state.rows(), cls='long',
              caption='INFERRED — closed Kit 1.0 SMRTbell with two standard hairpins. The sequencing '
                      'primer anneals in a hairpin loop.'),
        reads,
        '<p>The matched <a href="https://www.ncbi.nlm.nih.gov/sra/SRR10744030">SRR10744030</a> '
        'record names the original file <code>ps_153_4_ccs.fastq</code> and describes one '
        'variable-length consensus read per spot. Aligned CCS that cover both '
        'NG_017013.2 positions 16557 and 17606 place the two reported substitutions on '
        'different alleles. Reads covering only one site cannot establish phase.</p>',
        sequencing_limitation(plan),
        '</section>',
        '<p class="research-notes"><a href="'+NOTE+'">Research notes</a></p></main>'])

def selftest():
    import xml.etree.ElementTree as ET

    from checks import Check, Source, have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Selected route is publishable',g.publication_problems(),[])
    p=sources_root()/Path(__file__).resolve().parents[1].name/SOURCE_FILE
    if p.exists():
        source=''.join(p.read_text().split()).upper()
        for seq in TRANSCRIBED:c('Original transcription '+seq,seq.upper() in source,True)
    else:c.skip('Source transcription','External original unavailable')
    archive = Source(p.with_name('sra-SRX7419440-full.xml'), 'Matched TP53 Jurkat experiment SRX7419440')
    if have(c, archive, label='Matched Xdrop archive'):
        xml = ET.parse(archive.path)
        run = xml.find(".//RUN[@accession='SRR10744030']")
        c('Matched archive labels the original deposited consensus file',
          (run.attrib['alias'], len(run.findall('Statistics/Read'))), ('ps_153_4_ccs.fastq', 1))
        c('Deposited consensus reads have variable lengths',
          float(run.find('Statistics/Read').attrib['stdev']) > 0, True)
    source_checks(c,g)
    c.report()
TITLE='Xdrop — TP53 detection, sorting and droplet MDA'
NOTE='01_xdrop.html'
SOURCE = ('Published DOI 10.1002/humu.24063, canonical PMC Cloud PDF, Methods §§2.1, 2.5–2.9, '
          '2.14 and Results §§3.2, 3.5 and Fig. 3')
SMRTBELL_GUIDE = (
    'PacBio Template Preparation and Sequencing Guide, 2015, pp. 17–28, '
    'and SMRTbell Template Prep Kit 1.0 insert PN 100-222-300 rev. 02'
)
SMRTBELL_END_REPAIR = ('PacBio 2014 Template Preparation, PN 100-336-800-02, slide 8, '
                       'T4 DNA polymerase and T4 PNK end repair')
ACQUISITION = ('The Jurkat library was sequenced on one PacBio RS II SMRT Cell with '
               'C4 chemistry, P6 polymerase and a 240-minute movie.')
SOURCE_FILE='humu.24063_PMC7496172.pdf.txt'
FORWARD='GGTGTGATGGGATGGATAAA'
REVERSE='CCCTGCATTTCTTTTGTTTG'
TP53_REFERENCE = "NG_017013.2"
# Reverse complement of the inclusive RefSeq interval 16612–16773.
TP53_DETECTOR_START = 16612
TP53_DETECTOR_END = 16773
TP53_DETECTOR_REFERENCE = (
    "GGTGTGATGGGATGGATAAAAGCCCAAATTCAAGGGGGGAATATTCAACTTTGGGACAGGAGTCAGAGATCA"
    "CACATTAAGTGGGTAAACTATAAAAAAACACTGACAGGAAGCCAAAGGGTGAAGAGGAATCCCAAAGTTCCA"
    "AACAAAAGAAATGCAGGG"
)
TRANSCRIBED=('GGTGTGAT','GGGATGGATAAA','CCCTGCATTTCTT','TTGTTTG')
ENDPOINTS=('rsii_loading_contribution',)


def detector_reference():
    """Conditional PCR contacts on the deposited reference interval, not a Jurkat haplotype."""
    sequence = TP53_DETECTOR_REFERENCE
    expected_length = TP53_DETECTOR_END - TP53_DETECTOR_START + 1
    if len(sequence) != expected_length or not sequence.startswith(FORWARD) or not sequence.endswith(revcomp(REVERSE)):
        raise ValueError("The Xdrop detector primers no longer delimit the TP53 reference interval")
    template = Construct([Segment("TP53 intron 4 reference interval", sequence, inferred=True)],
                         name=f"{TP53_REFERENCE}:{TP53_DETECTOR_START}-{TP53_DETECTOR_END} (reverse strand)")
    return PCRGeometry.exact(
        template, PCRPrimer("TP53 detector forward", FORWARD, anneal_nt=len(FORWARD)),
        PCRPrimer("TP53 detector reverse", REVERSE, anneal_nt=len(REVERSE)),
        statement="The published primers face inward on the reference. "
                  "The actual Jurkat fragment and its allelic state remain unassigned.")


def genomic_insert():
    """Long Jurkat DNA around the TP53 detector target.

    The detector primers must pair with the template for the positive droplet signal,
    so their two sites are drawn in the long molecule; flanks and the interval between
    them remain unassigned.
    """
    return (
        Segment('Upstream long genomic flank', 'XXXX', placeholder=True),
        Segment('TP53 detector forward site', FORWARD),
        Segment('TP53 interval between the primer sites', 'NNNN', placeholder=True),
        Segment('TP53 detector reverse site', revcomp(REVERSE)),
        Segment('Downstream long genomic flank', 'XXXX', placeholder=True),
    )


@dataclass(frozen=True)
class DetectionMixture:
    long_genomic_population:bool=True
    detector_products:bool=False
    sorted_positive:bool=False
    mda_rounds:int=0
    def __post_init__(self):
        if not self.long_genomic_population:raise ValueError('This selected source route retains genomic-template material, not detector amplicons alone')
        if self.sorted_positive and not self.detector_products:raise ValueError('Positive gate requires the source detector-PCR population')
        if self.mda_rounds not in (0,1,2):raise ValueError('Only the two source droplet-MDA rounds are represented')
    def detect(self):return replace(self,detector_products=True)
    def sort_positive(self):return replace(self,sorted_positive=True)
    def amplify(self):
        if not self.sorted_positive or self.mda_rounds==2:raise ValueError('Amplify only sorted material within the two-round source route')
        return replace(self,mda_rounds=self.mda_rounds+1)
    def scene(self):
        sc=Scene()
        insert = genomic_insert()
        sc.strand('genomic', list(insert), label='Selected long genomic DNA region')
        sc.anneal('genomic_complement', complement_segments(list(insert)), to='genomic',
                  pair=(insert[0].name+"'", insert[0].name), label='Reciprocal long genomic DNA region')
        if self.detector_products and not self.mda_rounds:
            # The PCR primer orders determine the ends of the intended copied duplex.
            # The genomic interval between them is still unassigned in the Jurkat sample.
            ends = [
                Segment('forward-primer contribution', FORWARD),
                Segment('Jurkat TP53 interval', 'NNNN', placeholder=True),
                Segment('copied reverse-primer contribution', revcomp(REVERSE)),
            ]
            sc.strand('detector', ends, label='Short TP53 detector amplicon class; distinct from long genomic DNA')
            sc.anneal('detector_complement', complement_segments(ends), to='detector',
                      pair=("forward-primer contribution'", 'forward-primer contribution'),
                      label='Opposing detector strand; central sequence and represented length unresolved')
        elif self.detector_products:
            sc.strand('detector', [Segment('detector-derived material',
                                           '[detector-derived DNA]', placeholder=True)],
                      label='Detector-derived contribution; individual MDA products unresolved')
        sc.note('genomic','MDA can also amplify co-transferred material; no assertion of genomic-only output, purity, loss or specificity')
        return sc

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    dna=g.input('dna','4ng Jurkat genomic DNA in source double-emulsion dPCR mix',K.MOLECULAR,primary=True,state=DetectionMixture().scene())
    f=g.input('forward','TP53 detection forward primer',K.OLIGO,state=Construct([Segment('TP53 forward',FORWARD)]))
    r=g.input('reverse','TP53 detection reverse primer',K.OLIGO,state=Construct([Segment('TP53 reverse',REVERSE)]))
    pcr_source = "Published Xdrop Methods, Jurkat TP53 preparation and droplet PCR §§2.1, 2.5"
    mix = g.input('detector_mix', 'Samplix 2× dPCR mix', K.MOLECULAR, source=pcr_source)
    enzyme = g.product('detector_enzyme', 'Polymerase supplied by the dPCR mix', K.CATALYST)
    components = g.product('detector_reagents', 'Other components of the same dPCR mix',
                           K.MOLECULAR)
    g.react('detector_mix_inventory', 'Identify the dPCR stock contributions', S.GENERIC,
            ((mix,R.TEMPLATE),),(enzyme,components),changes_molecule=False,source=pcr_source)
    water = g.input('detector_water', 'Water added to the Jurkat detection reaction',
                    K.CONDITION, source=pcr_source)
    cycling = g.input('detector_cycling', '94 °C preheat, then 40 cycles at 94 and 60 °C', K.CONDITION,
                      source=pcr_source)
    g.declare_reviewed_scope(('detector_mix_inventory',water.id,cycling.id),pcr_source)
    detected_state=DetectionMixture().detect()
    detected=g.product('detected','Double-emulsion PCR mixture retains long template and short detector products',K.MOLECULAR,state=detected_state.scene(),chemical_state=detected_state)
    g.react('detect','Target-detection PCR in double-emulsion droplets',S.PCR,((dna,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(enzyme,R.CATALYST),(components,R.STRUCTURAL),
            (water,R.CONDITION),(cycling,R.CONDITION)),(detected,),geometry=PCRGeometry.unavailable(dna.state,reason='The companion TP53 reference view verifies both primer contacts. Actual Jurkat fragment geometry and alleles remain unassigned.'))
    stain=g.input('stain','Source DropletStain and dPCR buffer; TP53 intercalating-dye branch',K.MOLECULAR)
    stained=g.product('stained','Stained double-emulsion reaction populations',K.MOLECULAR,
                      state=detected_state.scene(),chemical_state=detected_state)
    g.react('stain_drops','Add DNA-intercalating droplet stain afterPCR',S.BINDING,((detected,R.TEMPLATE),(stain,R.STRUCTURAL)),(stained,),changes_molecule=False)
    gate=g.input('sorter','Source S3e FACS gates; enrich positive double-emulsion droplets',K.SELECTION)
    selected_state=detected_state.sort_positive()
    selected=g.product('selected','Positive-gated droplets and all their carried DNA species',K.MOLECULAR,
                       state=selected_state.scene(),chemical_state=selected_state)
    reject=g.product('sort_reject','Uncollected gating fractions',K.WASTE)
    g.react('sort','Physically collect gated fluorescent droplets',S.SELECTION,((stained,R.TEMPLATE),(gate,R.SELECTION)),(selected,reject));g.discard(reject,'Physical FACS collection boundary; positive gating does not prove all selected molecules contain target')
    recovered=cleanup(g,'first_release',selected,'Recovered aqueous DNA after droplet coalescence','20µl PicoBreak;mix/centrifuge;aqueous transfer',selected.state)
    prior=aliquot(g,'first_transfer',recovered,'3–10µl aqueous template for first dMDA')
    for n in (1,2):
        mix=g.input('mda_mix_'+str(n),'Source Samplix dMDA reaction mixture;Phi29 stated in Results; full formulation unresolved',K.CATALYST)
        state=prior.chemical_state.amplify()
        product=g.product('mda_'+str(n),'Droplet-MDA reaction '+str(n)+'; genomic and detector-derived populations unquantified',K.MOLECULAR,state=state.scene(),chemical_state=state)
        g.react('amplify_'+str(n),'Emulsify on source dMDA cartridge;30°C16h then65°C10min',S.EXTENSION,((prior,R.TEMPLATE),(mix,R.CATALYST)),(product,))
        prior=cleanup(g,'first_mda_release' if n==1 else 'second_release',product,'Coalesced dMDA aqueous product','20µl PicoBreak and source phase recovery',product.state)
        if n==1:prior=aliquot(g,'second_transfer',prior,'About6µl first dMDA template for second round')
    library_input = aliquot(g, 'smrtbell_input', prior,
                            'Select 1 µg of enriched Jurkat DNA for the nominal 5 kb SMRTbell 1.0 library')
    return finish_sequencing(g, prepare_smrtbell(g, library_input))

def prepare_smrtbell(graph, library_input):
    """Regional kit-family path on the selected Jurkat DNA input."""
    damage_mix = graph.input('smrtbell_damage_mix', 'Kit 1.0 DNA Damage Repair Mix',
                             K.CATALYST, inferred=True, source=SMRTBELL_GUIDE)
    damage_repaired = graph.product('smrtbell_damage_repaired',
                                    'Damage-repair-treated template preparation; fragment distribution open',
                                    K.MOLECULAR, state=library_input.state, inferred=True)
    graph.react('smrtbell_damage_repair', 'INFERRED — treat recovered genomic enrichment with damage repair mix',
                S.CHEMICAL_CONVERSION,
                ((library_input, R.TEMPLATE), (damage_mix, R.CATALYST)),
                (damage_repaired,), source=SMRTBELL_GUIDE)
    repair = graph.input('smrtbell_repair_mix', 'Kit 1.0 End Repair Mix',
                         K.CATALYST, inferred=True, source=SMRTBELL_GUIDE)
    insert = library_input.state.strands['genomic'].segs
    blunt = blunt_duplex_scene(Construct(insert), label='Representative blunt end-repaired insert',
                              five_prime_phosphates=(True, True))
    for strand in ('top', 'bottom'):
        blunt.ligation_end(strand, blunt.strands[strand].segs[-1].name,
                           kind='blunt', polarity='3-prime', owner='substrate')
    blunt.note('top', 'The period reference specifies phosphorylation by T4 PNK. '
                      'The selected 5 kb workup and reagent version remain open.')
    repaired = graph.product('smrtbell_repaired', 'End-repaired template population',
                             K.MOLECULAR, state=blunt, inferred=True)
    graph.react('smrtbell_repair', 'INFERRED — polish the fragment ends for blunt ligation',
                S.END_REPAIR, ((damage_repaired, R.TEMPLATE), (repair, R.CATALYST)),
                (repaired,), source=SMRTBELL_END_REPAIR)
    cleaned = cleanup(graph, 'smrtbell_repair_cleanup', repaired,
                      'Retained end-repaired library DNA', 'Kit-family bead cleanup', blunt)
    stem = Segment('SMRTbell hairpin stem', pacbio.SMRTBELL_HAIRPIN[:pacbio.SMRTBELL_STEM], inferred=True)
    hairpin_view = Scene.duplex([stem], label='INFERRED — blunt end of the standard SMRTbell hairpin')
    hairpin_view.ligation_end('top', stem.name, kind='blunt', polarity='5-prime', owner='adapter')
    hairpin_view.note('top', 'The 27-base loop is outside this view.')
    hairpin = graph.input('smrtbell_hairpin', 'Pre-annealed blunt hairpin adapter, PN 100-348-100',
                          K.ADAPTER, state=hairpin_view, inferred=True, source=SMRTBELL_GUIDE)
    ligase = graph.input('smrtbell_ligase', 'Kit 1.0 ligase supply', K.CATALYST,
                         inferred=True, source=SMRTBELL_GUIDE)
    circle = smrtbell_template(cleaned.state)
    ligated = graph.product('smrtbell_ligated', 'Selected hairpin-closed template and other ligation products',
                            K.MOLECULAR, state=circle, inferred=True)
    graph.react('smrtbell_ligation', 'INFERRED — ligate blunt hairpins to both insert ends',
                S.LIGATION, ((cleaned, R.TEMPLATE), (hairpin, R.STRUCTURAL), (ligase, R.CATALYST)),
                (ligated,), source=SMRTBELL_GUIDE,
                geometry=AdapterLigationGeometry.known(
                    'blunt', cleaned.state, hairpin.state,
                    statement='The named kit contains pre-annealed blunt hairpins; the guide '
                              'shows their orientation against the polished fragment.'))
    nucleases = graph.input('smrtbell_exonucleases', 'Kit 1.0 exonuclease III and VII supplies',
                            K.CATALYST, inferred=True, source=SMRTBELL_GUIDE)
    treated = graph.product('smrtbell_digested', 'Closed templates and material from exposed-end digestion',
                            K.MOLECULAR, state=circle, inferred=True)
    graph.react('smrtbell_exonuclease', 'INFERRED — digest molecules with accessible ends',
                S.DIGESTION, ((ligated, R.TEMPLATE), (nucleases, R.CATALYST)),
                (treated,), source=SMRTBELL_GUIDE)
    recovered = cleanup(graph, 'smrtbell_cleanup', treated,
                        'Library enriched for closed SMRTbell templates',
                        'Kit-family post-exonuclease bead cleanup', circle)
    graph.declare_reviewed_scope(
        ('smrtbell_damage_mix', 'smrtbell_damage_repair', 'smrtbell_repair_mix',
         'smrtbell_repair', 'smrtbell_repair_cleanup_selection', 'smrtbell_repair_cleanup'),
        SMRTBELL_GUIDE + '; ' + SMRTBELL_END_REPAIR + '. '
        'Kit-family operation scope only for the study’s Jurkat 5 kb preparation.')
    graph.declare_reviewed_scope(
        ('smrtbell_hairpin', 'smrtbell_ligase', 'smrtbell_ligation', 'smrtbell_exonucleases',
         'smrtbell_exonuclease', 'smrtbell_cleanup_selection', 'smrtbell_cleanup'),
        SMRTBELL_GUIDE + '; blunt adapter ligation, exonuclease treatment, and post-ligation '
        'AMPure PB purification. Exact study workups and reagent versions remain open.')
    return recovered


def smrtbell_template(duplex):
    """Kit 1.0 blunt SMRTbell: the polished insert closed by two standard hairpins.

    Standard SMRTbell hairpin, inferred (2026-12-20 standard-chemistry rule); the study
    names SMRTbell Template Prep Kit 1.0 but does not print the adapter.
    """
    return Dumbbell(
        Construct(duplex.strands['top'].segs, name='Enriched Jurkat TP53 insert'),
        pacbio.SMRTBELL_HAIRPIN, pacbio.SMRTBELL_HAIRPIN,
        name='INFERRED — closed Kit 1.0 SMRTbell with standard hairpins', insert_overhang='',
        adapter_overhang='', left_stem_length=pacbio.SMRTBELL_STEM,
        right_stem_length=pacbio.SMRTBELL_STEM)

def detail():return panel(DetectionMixture().detect().scene().rows(),caption='Long genomic molecules and detector-PCR products are separate species')
def source_checks(c,g):
    p=DetectionMixture().detect().sort_positive().amplify().amplify()
    c('Two MDA rounds do not erase the detector population',(p.mda_rounds,p.detector_products,p.long_genomic_population),(2,True,True))
    c('Positive sorting does not convert amplicon into genomic DNA',
      tuple(p.scene().strands), ('genomic', 'genomic_complement', 'detector'))
    c('The SMRTbell input is sampled from the final aqueous dMDA preparation',
      g.steps['smrtbell_input'].inputs[0].material, 'second_release_kept')
    c('The selected library input and residual stock keep separate fates',
      tuple(g.steps['smrtbell_input'].outputs),
      ('smrtbell_input_chosen', 'smrtbell_input_remainder'))
    c('Phase recovery follows detection and physical sorting',g.steps['first_release'].inputs[0].material,'selected')
    chosen = g.materials['smrtbell_input_chosen'].state.strands['genomic'].segs
    c('End repair preserves the depicted long genomic interval for hairpin ligation',
      tuple(g.materials['smrtbell_repair_cleanup_kept'].state.strands['top'].segs), tuple(chosen))
    c('The period end-repair reference gives both selected 5′ phosphates',
      tuple(strand.mod5 for strand in g.materials['smrtbell_repaired'].state.strands.values()),
      ('p', 'p'))

REVIEWED=('dna', 'forward', 'reverse', 'detector_mix', 'detected', 'stain', 'stained', 'sorter', 'selected', 'sort_reject', 'first_release_selection', 'first_release_kept', 'first_release_waste', 'first_transfer_chosen', 'first_transfer_remainder', 'mda_mix_1', 'mda_1', 'first_mda_release_selection', 'first_mda_release_kept', 'first_mda_release_waste', 'second_transfer_chosen', 'second_transfer_remainder', 'mda_mix_2', 'mda_2', 'second_release_selection', 'second_release_kept', 'second_release_waste', 'detect', 'stain_drops', 'sort', 'first_release', 'first_transfer', 'amplify_1', 'first_mda_release', 'second_transfer', 'amplify_2', 'second_release', 'smrtbell_input')
