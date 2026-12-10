"""Protocol-owned, source-qualified incomplete preparation graph."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, revcomp, feature
from dumbbell import Dumbbell, smrtbell_circuit, smrtbell_sequencing_plan
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, Terminal, Disposition, SequencingPlan,
                            SourceItem, SourceClaim, SourceDiscrepancy)
from protocol_model import molecule, role
from adapter_ligation import reported_adapter_end
from endprep import EndPreparedDuplex, dA_tailed_scene

KIDNEY_POOL = 'SRR28702456'
KIDNEY_ARCHIVE = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR28702456&rettype=full&retmode=xml'

PRIMER_V4_RECORD = 'https://www.pacb.com/wp-content/uploads/SDS-Sequencing-Primer-v4.pdf'


def op(g,key,x,label,kind,reagent='Source reagents; complete formulation/geometry not assembled',*,state=None):
 role=R.CATALYST if kind in {S.DIGESTION,S.EXTENSION,S.END_REPAIR,S.TAILING,S.NICK_SEALING} else R.STRUCTURAL if kind==S.HYBRIDIZATION else R.CONDITION
 st=g.input(key+'_stock',reagent,K.CATALYST if role==R.CATALYST else K.OLIGO if role==R.STRUCTURAL else K.CONDITION);y=g.product(key+'_product',label+'; all substrates/products/companion species and reaction remnants retained until stated workup',K.MOLECULAR,state=x.state if kind==S.GENERIC else state)
 kw={'reason':'Known source operation; exact molecular states, ends and geometry not yet assembled.'} if kind == S.GENERIC else {}
 if kind==S.GENERIC:kw['changes_molecule']=False
 g.react(key,label,kind,((x,R.TEMPLATE),(st,role)),(y,),**kw);return y

def cleanup(g,key,x,label,*,conditions=()):
 st=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; recovery/carryover not presumed perfect',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual separated physical workup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(st,R.CONDITION))+conditions,(y,w));g.discard(w,'Source physical separation, not computational filtering.');return y

def split(g,key,x,labels):
 ys=[g.product(key+'_'+str(i),lab,K.MOLECULAR,state=x.state) for i,lab in enumerate(labels)];g.react(key,key,S.SPLIT,((x,R.TEMPLATE),),ys,changes_molecule=False);return ys

def assay(g,key,x,label):
 retained = g.product(key+'_0', 'Retained DNA stock after assay allocation',
                      K.MOLECULAR, state=x.state)
 aliquot = g.product(key+'_1', label, K.QC, state=x.state)
 g.react(key, 'Allocate separate analytical DNA and retained production stock',
         S.SPLIT, ((x, R.TEMPLATE),), (retained, aliquot), changes_molecule=False)
 g.mark_terminal(Terminal(aliquot.id, Disposition.QC, 'Analytical material stays outside production.'))
 return retained

def finish(g, pool, limitation):
 source = 'HiDEF-seq associated manuscript PMC11216816, Sequencing, Methods line 406'
 binding_kit = 'PacBio Sequel II Binding Kit 2.0 PN 101-789-500, insert 101-811-600 Rev 03'
 primer = g.input('sequencing_primer_v4', 'PacBio sequencing primer v4; manufacturer PN 101-359-000',
                  K.OLIGO, source=source + '. PacBio product identity: ' + PRIMER_V4_RECORD)
 annealed = g.product('primed_pool', 'Multiplexed SMRTbell pool after primer annealing', K.MOLECULAR, state=pool.state)
 g.react('anneal_sequencing_primer', 'Anneal sequencing primer v4 before polymerase binding',
         S.HYBRIDIZATION, ((pool, R.TEMPLATE), (primer, R.STRUCTURAL)),
         (annealed,), source=source)
 polymerase = g.input('sequencing_polymerase', 'Sequel II DNA polymerase 2.0, PN 101-803-900',
                       K.MOLECULAR, source=binding_kit)
 conditions = g.input('sequencing_binding_conditions', 'Sequel II Binding Kit 2.0; 1 hour binding',
                       K.CONDITION, source=source)
 library = g.product('library', 'Primer- and polymerase-associated library for diffusion loading', K.LIBRARY,
                     state=annealed.state)
 g.react('bind_sequencing_polymerase', 'Bind sequencing polymerase to the primed SMRTbell pool',
         S.BINDING, ((annealed, R.TEMPLATE), (polymerase, R.STRUCTURAL), (conditions, R.CONDITION)),
         (library,), source=binding_kit)
 g.declare_reviewed_scope(('sequencing_primer_v4', 'anneal_sequencing_primer',
                           'sequencing_binding_conditions'), source)
 g.declare_reviewed_scope(('sequencing_polymerase', 'bind_sequencing_polymerase'), binding_kit)
 submitted_is_blunt = isinstance(library.state, Dumbbell)
 instrument_source = ('Published Supplementary Table 1, blunt kidney library 3; SRA pooled run SRR28702456'
                      if submitted_is_blunt else source)
 instrument_name = ('PacBio Sequel II series, selected blunt kidney library 3' if submitted_is_blunt else
                    'PacBio Sequel II or IIe with an 8M SMRT Cell')
 instrument = g.input('sequel_acquisition', instrument_name,
                      K.CONDITION, source=instrument_source)
 submitted = g.product('submitted_library', 'SMRTbell pool at diffusion loading',
                       K.LIBRARY, state=library.state)
 g.react('submit_library', 'Load the bound pool for single-molecule acquisition',
         S.GENERIC, ((library, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
         changes_molecule=False, source=source)
 g.declare_reviewed_scope((instrument.id, 'submit_library', submitted.id), instrument_source)
 if submitted_is_blunt:
  g.annotate(SourceDiscrepancy(
      'submit_library', 'Sequencer model for the pooled kidney library',
      (SourceClaim('Published Supplementary Table 1, libraries 3, 8, 12 and 16',
                   'The library rows give PacBio Sequel II.'),
       SourceClaim('Original SRA SRR28702456 experiment platform',
                   'The shared non-tumor kidney pool is recorded as Sequel IIe.')),
      'Show both fields under the Sequel II series.', 'The experiment pool matches the four table rows.',
      'The source records leave this library’s barcode and individual subreads within the pool unassigned.',
  ))
  circuit = representative_blunt_circuit(submitted.state)
  g.sequence(submitted, smrtbell_sequencing_plan(submitted.state, circuit, limitation=limitation))
 else:
  g.sequence(submitted, SequencingPlan(
      acquired_roles=('Polymerase read',),
      read_uses={'Polymerase read': 'Demultiplex by hairpin adapter barcode and build separate '
                                  'forward- and reverse-strand consensus sequences from the passes.'},
      limitation=limitation))
 g.add_source_item(SourceItem(
     'pending', 'Full source-specific substrate/adapter/end/read geometry and historical kit originals',
     'The primer-loaded pool and named polymerase are established regionally. The v4 order, '
     'occupied contact and historical preparation kit revision remain unresolved. '
     'PacBio identifies v4 as part 101-359-000.'))
 return g

from hairpin import Hairpin

@dataclass(frozen=True)
class SelectedHairpin(Hairpin):
 inferred:bool=True

SOURCE='PMC11216816 author manuscript Methods 312–350 and 402–406; published Supplementary Note 1.'
ADAPTERS={
'1001':('ACGCACTCTGATATGTGATCTCTCTCTTTTCCTCCTCCTCCGTTGTTGTTGTTGAGAGAGATCACATATCAGAGTGCGT','CACATATCAGAGTGCG'),
'1002':('ACTCACAGTCTGTGTGTATCTCTCTCTTTTCCTCCTCCTCCGTTGTTGTTGTTGAGAGAGATACACACAGACTGTGAGT','ACACACAGACTGTGAG'),
'1003':('ACTCTCACGAGATGTGTATCTCTCTCTTTTCCTCCTCCTCCGTTGTTGTTGTTGAGAGAGATACACATCTCGTGAGAGT','ACACATCTCGTGAGAG'),
'1008':('ACGCAGCGCTCGACTGTATCTCTCTCTTTTCCTCCTCCTCCGTTGTTGTTGTTGAGAGAGATACAGTCGAGCGCTGCGT','ACAGTCGAGCGCTGCG')}
def source_hairpin(name='1001'):
 seq,_=ADAPTERS[name];n=max(i for i in range(1,len(seq)//2) if seq[:i]==revcomp(seq[-i:]));return SelectedHairpin('SourcebcAd'+name,seq,n)
def hairpin_scene(name='1001'):
 seq,bc=ADAPTERS[name];feat=feature('hidef_bc'+name,'sample_index','fixed');spans=sorted([(seq.index(bc),bc),(seq.index(revcomp(bc)),revcomp(bc))]);segments=[];i=0
 for start,bases in spans:
  if start>i:segments.append(Segment('adapterbody'+str(i),seq[i:start]))
  segments.append(Segment('samplebarcode'+str(start),bases,feature=feat));i=start+len(bases)
 if i<len(seq):segments.append(Segment('adapterbody'+str(i),seq[i:]))
 s=Scene();s.strand('SourcebcAd'+name,segments,mod5='P');return s

PAGE_FILE = "hidef-seq.html"

HPY166II_CUT_SITE = "GTN/NAC"
HPY166II_UPSTREAM, HPY166II_DOWNSTREAM = HPY166II_CUT_SITE.split("/")
RESTRICTION_INSERT = Construct([
    Segment("Retained half of left Hpy166II site", HPY166II_DOWNSTREAM),
    Segment("Unknown nuclear genomic insert", "X" * 36, placeholder=True),
    Segment("Retained half of right Hpy166II site", HPY166II_UPSTREAM),
], name="Representative nuclear DNA cut at two Hpy166II sites")


def blunt_library_candidate(insert, hairpin):
    """Representative closed product, with the printed blunt hairpin at each end."""
    return Dumbbell(
        insert, hairpin.sequence, hairpin.sequence,
        name="INFERRED — bcAd1001 blunt library",
        insert_overhang="", adapter_overhang="",
        left_stem_length=hairpin.stem_len, right_stem_length=hairpin.stem_len,
    )


def representative_blunt_circuit(library):
    """Keep the supplied hairpin's sample barcode feature on each circuit occurrence."""
    circuit = smrtbell_circuit(library)
    insert, right, complement, left = circuit.segments
    prepared = hairpin_scene().strands['SourcebcAd1001'].segs
    if ''.join(part.top for part in prepared) != right.top or right.top != left.top:
        raise ValueError('The representative circuit must use the shown adapter at both ends')
    return Construct([
        insert,
        *(replace(part, name='Right ' + part.name, inferred=True) for part in prepared),
        complement,
        *(replace(part, name='Left ' + part.name, inferred=True) for part in prepared),
    ], name=circuit.name)


def older_smrtbell_primer_contact():
    # Earlier PacBio Template Preparation and Sequencing guide, p. 31; this is not v4.
    primer = 'AAAAAAAAAAAAAAAAAATTACGGAGGAGGAGGA'
    loop = source_hairpin().loop
    paired_length = max(n for n in range(1, len(primer) + 1) if revcomp(primer[-n:]) in loop)
    match = revcomp(primer[-paired_length:])
    start = loop.index(match)
    site = Segment('Candidate paired interval of the bcAd1001 loop', match, inferred=True)
    paired = Segment('Older primer 3′ paired tract', primer[-paired_length:], inferred=True)
    tail = Segment('Older primer unmatched 5′ portion', primer[:-paired_length], inferred=True)
    view = Scene()
    view.strand('bcAd1001 loop', (
        Segment('Loop sequence before the contact', loop[:start]), site,
        Segment('Loop sequence after the contact', loop[start + paired_length:]),
    ))
    view.anneal('Earlier PacBio primer', (tail, paired), to='bcAd1001 loop',
                pair=(paired.name, site.name), unpaired=(tail.name,))
    return view


PACBIO_OVERHANG_REFERENCE = (
    "PacBio document 101-791-700 v07 (November 2021), adapter ligation sections, "
    "and the period Multiplexed Microbial Library Prep customer-training document p. 32 "
    "for the Barcoded Overhang Adapter 8A/8B end. Only the matching cohesive-end "
    "class is used here. The exact study adapter member and body remain unresolved."
)


def render_page():
    from chemdraw import panel, workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import PlanLimitationSection, render_annotations
    from protocol_graph import AnnotationSlot
    from seqprimers import ReadContent, read_spec_table

    title = "HiDEF-seq — private library preview"
    a_tailed = graph_for_mode("a_tailed").steps["adapter_ligation"].geometry
    blunt = protocol_graph()
    with_dimers = graph_for_mode("blunt", residual_dimers=True)
    retained = blunt.materials["postfrag_qubit_0"]
    workflow = Workflow(MolecularState("Recovered blunt genomic DNA fragment",
                                       tuple(retained.state.rows())), track_graph=False)
    for material, action in (
        ("nick_ligation_product", "Seal repairable nicks while retaining the blunt fragment ends"),
        ("klenow_product", "Treat the blunt DNA with Klenow and ddBTP"),
        ("ligated", "INFERRED — attach a blunt hairpin at each end to close the template"),
        ("submitted_library", "Recover closed molecules and prepare them for sequencing"),
    ):
        workflow.react(action, blunt.materials[material].state.rows())
    return "\n".join((
        head(title), '<main class="wrap">', f"<h1>{title}</h1>",
        '<p class="research-notes"><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((ReadContent('Polymerase read', 'Variable',
                                     'Successive passes across the insert strands and both hairpins',
                                     'Demultiplex by hairpin barcode and build strand consensuses'),),
                        'The reported 30-hour movie is the acquisition duration. Individual '
                        'polymerase reads and their subread intervals vary.'),
        '<p>The analysis compares the strand consensuses to distinguish strand-specific '
        'changes from paired-strand variants. Hairpin barcodes identify the sample within '
        'the pool.</p>',
        panel(blunt.materials['ligated'].state.rows(),
              caption="INFERRED — two Hpy166II insert strands connected by the bcAd1001 hairpins"),
        '<p>The example uses the blunt kidney preparation listed as library 3 '
        'in Supplementary Table 1. The table lists Sequel II. SRA labels the '
        f'shared kidney pool <a href="{KIDNEY_ARCHIVE}">{KIDNEY_POOL}</a> as '
        'Sequel IIe. The specific hairpin member and occupied sequencing-primer '
        'site remain unassigned.</p>',
        '<h2>From the selected blunt fragment to the sequenced library</h2>',
        workflow_panel(workflow),
        '<details><summary>Polymerase read, sample assignment and archive scope</summary>',
        f'<p>The manufacturer lists v4 as part 101-359-000. Its bases and occupied '
        f'site remain open. <a href="{PRIMER_V4_RECORD}">PacBio product identity</a></p>',
        PlanLimitationSection('submitted_library').render(blunt),
        render_annotations(blunt, AnnotationSlot.AFTER_WORKFLOW),
        panel(molecule('Representative polymerase circuit',
                       blunt.sequencing['submitted_library'].library.segments).rows(),
              caption='INFERRED — loop traversal unwrapped at an arbitrary position to show '
                      'the sample barcode on both hairpins. The actual primer start remains open.'),
        info('Supplementary Table 1 links libraries 3, 8, 12 and 16 to this kidney pool. '
             '<a href="https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs003604.v1.p1">Controlled-access study</a>.'),
        '</details>',
        '<details><summary>Full blunt-fragment preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(blunt, "submitted_library")),
        '</details>',
        '<details><summary>Conditional cleanup of pooled blunt libraries</summary>',
        info("For some blunt libraries, residual dimers detected on ScreenTape triggered "
             "a final cleanup after pooling."),
        workflow_panel(workflow_from_protocol_graph(
            with_dimers, "detected_adapter_dimers", stop_steps={"final_qc"})),
        workflow_panel(workflow_from_protocol_graph(
            with_dimers, "conditional_pool_cleanup_kept", stop_steps={"pooling"})),
        '</details>',
        '<details><summary>Separate A-tailed route and earlier primer comparison</summary>',
        info(PACBIO_OVERHANG_REFERENCE),
        panel(a_tailed.rows(), caption="INFERRED — matching end classes in the separate A-tailed route"),
        info("The earlier PacBio guide prints a primer that has a partial exact contact on "
             "the bcAd1001 loop. The study's sequencing primer v4 order and its actual "
             "occupied site remain unassigned."),
        panel(older_smrtbell_primer_contact().rows(),
              caption="INFERRED — earlier PacBio primer comparator on the custom loop"),
        '</details>',
        "</main>",
    ))


def graph_for_mode(mode, *, residual_dimers=False):
 if mode not in {'blunt','a_tailed'}:raise ValueError('Sourceblunt/nonAtailed orsourceA-tailed mode required')
 if residual_dimers and mode != "blunt":
  raise ValueError("The reported post-pooling dimer cleanup applies only to the non-A-tailed route")
 g=ProtocolGraph('HiDEF-seq — '+mode+'sourcecase',authority=SOURCE,representation='published_instance');x=g.input('genomic','SourcenativeextractedDNA500–3000ng;noPCRorcompleteDNAdamagerepairassumed',K.MOLECULAR,primary=True);x=assay(g,'input_qc',x,'SourceNanoDrop/Qubitinputdiagnosticallocations')
 blunt_fragment = Scene.duplex(list(RESTRICTION_INSERT), label="Representative blunt Hpy166II fragment")
 x=op(g,'hpy166ii',x,'Hpy166II fragmentation; blunt GTN | NAC cleavage',S.DIGESTION,
      'Source Hpy166II; actual genomic loci unassigned', state=blunt_fragment)
 x=op(g,'dilute1',x,'SourceDNA concentrationcappedat10ng/ulusingpriorQubit;dilutionconditional',S.GENERIC)
 x=cleanup(g,'selection1',x,'Source75percentdilutedAMPurePB,0.8xratio,two80percentEtOHwashes,22ulTrispH8');x=assay(g,'postfrag_qubit',x,'SourcepostfragmentationQubitassay')
 x=op(g,'nick_ligation',x,'SourceEcoliDNAligase15U,NAD+,30ulrCutSmart16C30min,lidoff',S.NICK_SEALING,'SourceNADdependentEcoliDNAligase;exactnicks/ligationextentunknown',state=blunt_fragment)
 x=op(g,'dilute2',x,'Sourceconcentrationcappedat10ng/ulusingpreviousQubit;dilutionconditional',S.GENERIC);x=cleanup(g,'selection2',x,'Source0.75xdilutedAMPurePB,two80percentEtOHwashes,22ulTrispH8');x=assay(g,'postnick_qubit',x,'SourcepostnickcleanupQubitassay')
 used,rest=split(g,'klenow_input',x,('Source21ulDNAaliquotto30ulKlenowreaction','ResidualpostnickDNAeluate;exactremainingamountafterQCunassigned'));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Source22ulelutiondoesnotallenter21ulKlenowinput.'))
 selected_ends = blunt_fragment if mode == 'blunt' else dA_tailed_scene(
     EndPreparedDuplex(RESTRICTION_INSERT, overhang_inferred=True),
     label="Representative dA-tailed Hpy166II fragment")
 nucleotides = g.input(
     'klenow_nucleotides',
     'Source ddCTP/ddGTP/ddTTP' if mode == 'blunt' else 'Source dATP/ddCTP/ddGTP/ddTTP',
     K.MOLECULAR)
 klenow = g.input('klenow_stock', 'Source Klenow exo-minus in NEBuffer 4', K.CATALYST)
 extended = g.product('klenow_product', 'Selected ligatable end class among the reaction products',
                      K.MOLECULAR, state=selected_ends, inferred=mode == 'a_tailed')
 caption = ('Klenow with non-A dideoxynucleotides' if mode == 'blunt'
            else 'INFERRED — single-dA geometry from the source nucleotide mix')
 g.react('klenow', caption, S.EXTENSION,
         ((used, R.TEMPLATE), (klenow, R.CATALYST), (nucleotides, R.STRUCTURAL)), (extended,))
 x=op(g,'dilute3',extended,'Sourceconcentrationcappedat10ng/ulusingpriorQubit;dilutionconditional',S.GENERIC)
 x=cleanup(g,'selection3',x,'Source0.75xdilutedAMPurePB,22ulTrispH8;adjustto30ulNEBuffer4/NFW')
 if mode == 'blunt':
  adapter = g.input('hairpin_adapter', 'Source bcAd1001 blunt hairpin, annealed before contact with DNA',
                    K.ADAPTER, state=hairpin_scene(), chemical_state=source_hairpin())
  geometry = reported_adapter_end(
      'HiDEF blunt hairpin', kind='blunt', substrate_scenes=(x.state,),
      statement='Source blunt hairpin and 5′ phosphate. The reference shows a selected blunt insert.')
  insert = Construct(x.state.strands['top'].segs, name=x.state.strands['top'].label)
  closed = blunt_library_candidate(insert, adapter.chemical_state)
 else:
  geometry = reported_adapter_end(
      'Barcoded Overhang Adapter reference', kind='cohesive', polarity='3-prime',
      terminal_sequence='T', substrate_scenes=(x.state,), inferred=True,
      statement=PACBIO_OVERHANG_REFERENCE)
  adapter = g.input('hairpin_adapter', 'Source PacBio Barcoded Overhang Adapter',
                    K.ADAPTER, state=geometry.scenes[0],
                    source=PACBIO_OVERHANG_REFERENCE, inferred=True)
  closed = Scene.duplex(list(RESTRICTION_INSERT),
                        label='Retained Hpy166II duplex inside the selected closed library')
  closed.note('top', 'The source selects hairpin-closed molecules. This interior window '
                     'omits both hairpins and their unassigned sealed junctions.')
 ligase = g.input('ligation_stock',
                  'Source SMRTbell Express Template Prep 2.0 ligation mix, additive and enhancer',
                  K.CATALYST)
 y = g.product('ligated', 'Hairpin-ligated products plus partially ligated DNA and reaction remnants',
               K.MOLECULAR, state=closed, inferred=mode == 'blunt')
 g.react('adapter_ligation', 'Source hairpin adapter ligation', S.LIGATION,
         ((x, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)), (y,), geometry=geometry)
 nuclease_source = 'Published HiDEF-seq library preparation Methods, post-ligation nuclease treatment.'
 kit = g.input('nuclease_cleanup_stock', 'SMRTbell Enzyme Clean Up Kit 1.0 enzyme supplies',
               K.CATALYST, source=nuclease_source)
 nucleases = g.product('nuclease_cleanup_mix', 'Freshly combined Enzymes A, B, C and D',
                       K.CATALYST, source=nuclease_source)
 g.react('prepare_nuclease_mix', 'Combine SMRTbell Enzymes A, B, C and D separately',
         S.GENERIC, ((kit, R.CATALYST),), (nucleases,),
         changes_molecule=False, source=nuclease_source)
 selected = g.product('nuclease_cleanup_product', 'Preserved circular library class', K.MOLECULAR, state=closed)
 remnants = g.product('ligation_digestion_remnants', 'DNA targeted by post-ligation nuclease treatment',
                      K.MOLECULAR, state=molecule('Separate DNA population',
                          [role('Digestion fragments and possible residual non-circular DNA')]))
 g.react('nuclease_cleanup', 'Digest non-circularized or nicked DNA after adapter ligation', S.DIGESTION,
         ((y, R.TEMPLATE), (nucleases, R.CATALYST)), (selected, remnants), source=nuclease_source)
 x=cleanup(g,'selection4',selected,'Source1.2xdilutedAMPurePB,24ulTrispH8elution',
           conditions=((remnants, R.TEMPLATE),))
 if mode=='blunt':x=cleanup(g,'blunt_dimer_cleanup',x,'Additionalsource1.1xdilutedAMPurePBremovesresidualadapterdimers')
 qc_source = 'Published HiDEF-seq library preparation and library sequencing Methods.'
 retained = g.product('final_qc_retained', 'Library retained for sequencing', K.MOLECULAR, state=x.state)
 qubit = g.product('final_qubit_aliquot', 'Library aliquot for Qubit', K.QC)
 tape = g.product('final_screentape_aliquot', 'Library aliquot for ScreenTape', K.QC)
 g.react('final_qc', 'Take separate Qubit and ScreenTape samples', S.SPLIT,
         ((x, R.TEMPLATE),), (retained, qubit, tape), source=qc_source)
 fluorometer = g.input('final_fluorometer', 'Qubit DNA quantification', K.CONDITION, source=qc_source)
 qubit_measured = g.product('final_qubit_measured', 'Assayed Qubit aliquot', K.QC)
 estimate = g.product('final_library_concentration', 'Final library concentration', K.CONDITION)
 g.react('measure_final_qubit', 'Measure library concentration for multiplexing', S.GENERIC,
         ((qubit, R.TEMPLATE), (fluorometer, R.CONDITION)), (qubit_measured, estimate),
         changes_molecule=False, source=qc_source)
 g.mark_terminal(Terminal(qubit_measured.id, Disposition.QC, 'Separate analytical aliquot.'))
 screentape = g.input('final_screentape', 'High Sensitivity D5000 ScreenTape', K.CONDITION, source=qc_source)
 tape_measured = g.product('final_screentape_measured', 'Assayed size distribution aliquot', K.QC)
 tape_outputs = (tape_measured,)
 if residual_dimers:
  dimer_signal = g.product('detected_adapter_dimers', 'ScreenTape detects residual adapter dimers',
                           K.CONDITION)
  tape_outputs += (dimer_signal,)
 g.react('measure_final_screentape', 'Measure size distribution for library quality assessment',
         S.GENERIC, ((tape, R.TEMPLATE), (screentape, R.CONDITION)), tape_outputs,
         changes_molecule=False, source=qc_source)
 g.mark_terminal(Terminal(tape_measured.id, Disposition.QC,
                         'The reported size criterion is an observation, not a physical cutoff.'))
 other = g.input('other_run_libraries', 'Independent source-barcoded libraries for the run', K.LIBRARY, primary=True)
 pool = g.product('pooled', 'Qubit-normalized pool of at least 50 ng in at most 15 µL', K.MOLECULAR,
                  state=retained.state)
 g.react('pooling', 'Multiplex the retained libraries using final concentration measurements',
         S.POOL, ((retained, R.TEMPLATE), (other, R.TEMPLATE), (estimate, R.CONDITION)), (pool,),
         source=qc_source)
 g.declare_reviewed_scope(('final_qc', 'measure_final_qubit', 'measure_final_screentape', 'pooling'), qc_source)
 g.declare_reviewed_scope((
     'genomic','input_qc','hpy166ii','hpy166ii_stock','dilute1','dilute1_stock','selection1',
     'selection1_condition','postfrag_qubit','nick_ligation','nick_ligation_stock','dilute2',
     'dilute2_stock','selection2','selection2_condition','postnick_qubit','klenow_input',
     'klenow_nucleotides','klenow_stock','klenow','dilute3','dilute3_stock',
     'selection3','selection3_condition','hairpin_adapter','ligation_stock','adapter_ligation',
 ), 'PMC11216816 associated Methods library preparation, lines 316–334, and published Supplementary Note 1')
 g.declare_reviewed_scope((
     'nuclease_cleanup_stock','prepare_nuclease_mix','nuclease_cleanup','selection4',
     'selection4_condition','final_fluorometer','final_screentape','other_run_libraries',
 ), nuclease_source + '; library quality and sequencing, lines 334–406.')
 if mode == 'blunt':
  g.declare_reviewed_scope(('blunt_dimer_cleanup','blunt_dimer_cleanup_condition'),
                           'PMC11216816 associated Methods, extra cleanup of non-A-tailed libraries.')
 if residual_dimers:
  pool = cleanup(g, "conditional_pool_cleanup", pool,
                 "Remove residual dimers from the pooled blunt libraries with 1.3× diluted AMPure beads",
                 conditions=((dimer_signal,R.CONDITION),))
 return finish(g, pool, 'The Methods describe PacBio Sequel II or IIe with an 8M SMRT Cell '
               'and sequencing primer v4. Read lengths vary by molecule. The exact v4 order, '
               'occupied primer contact and historical preparation kit revision remain open.')
def protocol_graph():return graph_for_mode('blunt')
def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();c('Derived fold candidate is inferred by default',source_hairpin().inferred,True)
 for name,(seq,bc) in ADAPTERS.items():
  h=source_hairpin(name);c('Callerindependentexactselfpair '+name,h.left_stem,revcomp(h.right_stem));c('Wholehairpinsequenceconserved '+name,h.left_stem+h.loop+h.right_stem,seq)
 conditional = graph_for_mode('blunt', residual_dimers=True)
 downstream = conditional.steps['conditional_pool_cleanup']
 c('Pooled DNA is cleaned only on the ScreenTape-triggered route',
   (downstream.inputs[0].material, downstream.inputs[-1].material, downstream.inputs[-1].role,
    conditional.producer_of('detected_adapter_dimers').id),
   ('pooled', 'detected_adapter_dimers', R.CONDITION, 'measure_final_screentape'))
 g=protocol_graph();a=graph_for_mode('a_tailed');c('NonAtailedspecificextraAMPurebranch',('blunt_dimer_cleanup' in g.steps,'blunt_dimer_cleanup' in a.steps),(True,False));c('SourceleftoverDNAexplicit','klenow_input_1' in g.terminals,True);c('Noamplificationinvented',all(st.kind!=S.PCR for st in g.steps.values()),True);c('CompleteSMRTbellgeometrynotclaimed',bool(g.publication_problems()),True)
 c('Modeled sequencing follows the actual closed DNA circuit',
   g.sequencing['submitted_library'].library.top(),g.materials['submitted_library'].state.pass_sequence)
 src=Source(sources_root()/'hidef-seq__10.1038+s41586-024-07532-8'/'s41586-024-07532-8_PMC11216816.xml.txt','Associatedmainhairpinsequences/phosphates')
 if have(c,src,label='SourceAM'):
  t=src.path.read_text();c('Allfourwholephosphorylatedsourcehairpinsverified',all('/5’Phos/'+seq in t for seq,_ in ADAPTERS.values()),True)
  c('Blunt-fragment half-sites come from the printed Hpy166II recognition motif', HPY166II_CUT_SITE in t, True)
 c.report()
if __name__=='__main__':selftest()
