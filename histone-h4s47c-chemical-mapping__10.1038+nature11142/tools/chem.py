"""Associated-source H4S47C mapping; incomplete, no public page marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_graph import (DepositedReadLayout, ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, SourceClaim, SourceCoverage, SourceDiscrepancy, SourceItem, SequencingPlan, Terminal, Disposition)
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      panel, workflow_from_protocol_graph, workflow_panel)
from endprep import blunt_duplex_scene
from page import head,info
from adapter_ligation import AdapterLigationGeometry
from protocol_views import deposited_read_layouts
import seqprimers as sp
@dataclass(frozen=True)
class SelectedCleavage:
    dna:str
    cuts:tuple
    inferred:bool=True
    def __post_init__(self):
        if not self.dna or set(self.dna)-set('ACGT') or tuple(sorted(set(self.cuts)))!=self.cuts or any(type(i)is not int or not 0<i<len(self.dna) for i in self.cuts):raise ValueError('Explicit distinct sorted internal cuts required; not histone-position predictor')
    def fragments(self):
        ends=(0,)+self.cuts+(len(self.dna),);return tuple(self.dna[a:b] for a,b in zip(ends,ends[1:]))
def _adapter_stock(label):
    scene = Scene()
    scene.strand(label, [Segment("unresolved stock", "[oligo strands unresolved]", placeholder=True)])
    return scene



SOLID_REFERENCE = "Applied Biosystems SOLiD 4 System Library Preparation Guide PN 4445673B, Chapter 2 (period kit reference)"
SOLID_GUIDE = 'https://documents.thermofisher.com/TFS-Assets/LSG/Package-Inserts/SOLiD4_Library_Preparation_man.pdf'
P1_ARM = 'CCACTACGCCTCCGCTTTCCTCTCTATGGGCAGTCGGTGAT'
P2_COMPLEMENTARY_ARM = 'AGAGAATGAGGAACCCGGGGCAG'
FRAGMENT_PCR_PRIMERS = (
    'CCACTACGCCTCCGCTTTCCTCTCTATG',
    'CTGCCCCGGGTTCCTCATTCT',
)
MAPPED_INSERT = Segment("Mapped genomic insert", "X" * 18, placeholder=True)
SHORTENED_INSERT = Segment("Mapped-end genomic interval after MmeI", "X" * 18, placeholder=True)
SHORTEST_BAND_DEPOSIT = DepositedReadLayout(
    "SRR438677", (("Forward", 35), ("Reverse", 25)),
    "https://www.ncbi.nlm.nih.gov/sra/SRR438677",
)


def fragment_pcr_contacts(precursor):
    """Test the standard fragment PCR contacts on the guide-derived duplex."""
    return tuple(
        PrimerExtension(Construct(precursor.strands[strand].segs),
                        Construct([Segment(f'Library PCR Primer {number}', sequence)]),
                        len(sequence),
                        f'Guide PCR primer {number} points into the representative fragment.')
        for number, (strand, sequence) in enumerate(
            zip(('bottom', 'top'), FRAGMENT_PCR_PRIMERS, strict=True), start=1)
    )


def _blunt_adapter_end(label):
    body = Segment("Paired adapter end", "X" * 8, placeholder=True, inferred=True)
    view = Scene.duplex((body,), label=label)
    view.ligation_end("top", body.name, kind="blunt", owner="adapter",
                      text="Blunt ligating interface")
    return view


def _ligated_blunt_boundary(adapter_label="Attached SOLiD adapter region"):
    adapter = Segment(adapter_label, "X" * 8, placeholder=True, inferred=True)
    view = Scene()
    view.strand("joined", (adapter, MAPPED_INSERT), label="Representative joined strand at one genomic end")
    opposite = complement_segments((MAPPED_INSERT,))
    view.anneal("opposite genomic strand", opposite, to="joined",
                pair=(opposite[0].name, MAPPED_INSERT.name))
    view.junction("joined", adapter.name, MAPPED_INSERT.name, "Inferred adapter-to-genomic bond")
    view.footer("The opposing strand seal and historical adapter orders remain unresolved.", "joined")
    return view

P1_BOTTOM = 'ATCACCGACTGCCCATAGAGAGGAAAGCGGAGGCGTAGTGGTT'
P2_TOP = 'AGAGAATGAGGAACCCGGGGCAGTT'
P2_BOTTOM = 'CTGCCCCGGGTTCCTCATTCTCT'


def solid_adapter(name):
    """Appendix D P1 or P2 duplex; blunt ligating end, 3′ TT at the distal end."""
    view = Scene()
    if name == 'P1':
        top = Segment('P1 adaptor top strand', P1_ARM, inferred=True)
        core = Segment('P1 adaptor paired bottom strand', P1_BOTTOM[:-2], inferred=True)
        tail = Segment('P1 distal 3′ TT', P1_BOTTOM[-2:], inferred=True)
        view.strand('P1 top', (top,), label='INFERRED — SOLiD P1 adaptor')
        view.anneal('P1 bottom', (core, tail), to='P1 top', pair=(core.name, top.name),
                    unpaired=(tail.name,))
        view.ligation_end('P1 top', top.name, kind='blunt', owner='adapter',
                          text='Blunt ligating end')
    else:
        bottom = Segment('P2 adaptor bottom strand', P2_BOTTOM, inferred=True)
        core = Segment('P2 adaptor paired top strand', P2_TOP[:-2], inferred=True)
        tail = Segment('P2 distal 3′ TT', P2_TOP[-2:], inferred=True)
        view.strand('P2 top', (core, tail), label='INFERRED — SOLiD P2 adaptor')
        view.anneal('P2 bottom', (bottom,), to='P2 top', pair=(bottom.name, core.name))
        view.ligation_end('P2 top', core.name, kind='blunt', owner='adapter',
                          text='Blunt ligating end')
    return view


def solid_ligated(insert=MAPPED_INSERT):
    """P1–insert–P2 after blunt ligation: insert 5′ phosphates seal; adaptor 5′ ends leave nicks."""
    p1_top = Segment('P1 adaptor top strand', P1_ARM, inferred=True)
    p1_core = Segment('P1 adaptor bottom strand', P1_BOTTOM[:-2], inferred=True)
    p1_tail = Segment('P1 distal 3′ TT', P1_BOTTOM[-2:], inferred=True)
    p2_core = Segment('P2 adaptor top strand', P2_TOP[:-2], inferred=True)
    p2_tail = Segment('P2 distal 3′ TT', P2_TOP[-2:], inferred=True)
    p2_bottom = Segment('P2 adaptor bottom strand', P2_BOTTOM, inferred=True)
    opposite, = complement_segments((insert,))
    view = Scene()
    view.strand('top', (p1_top, insert), label='INFERRED — P1 sealed to the insert 5′ phosphate')
    view.anneal('bottom', (p2_bottom, opposite), to='top', pair=(opposite.name, insert.name),
                label='INFERRED — P2 sealed to the opposite insert 5′ phosphate')
    view.anneal('P2 top', (p2_core, p2_tail), to='bottom', pair=(p2_core.name, p2_bottom.name),
                unpaired=(p2_tail.name,), above=True)
    view.same_line('top', 'P2 top', inner_ends=False)
    view.anneal('P1 bottom', (p1_core, p1_tail), to='top', pair=(p1_core.name, p1_top.name),
                unpaired=(p1_tail.name,))
    view.same_line('bottom', 'P1 bottom', inner_ends=False)
    view.junction('top', p1_top.name, insert.name, 'P1 3′ hydroxyl to insert 5′ phosphate')
    view.junction('bottom', p2_bottom.name, opposite.name, 'P2 3′ hydroxyl to insert 5′ phosphate')
    view.note('top', 'The unphosphorylated adaptor 5′ ends leave one nick on each strand.')
    return view


def _shortened_end(attached_adapter):
    overhang = Segment("MmeI overhang", "XX", placeholder=True)
    scene = Scene()
    scene.strand("top", (attached_adapter, SHORTENED_INSERT, overhang),
                 label="Biotin-adapted mapped end with distal MmeI cleavage")
    opposite = complement_segments((SHORTENED_INSERT,))
    scene.anneal("bottom", opposite, to="top",
                 pair=(opposite[0].name, SHORTENED_INSERT.name))
    scene.junction("top", attached_adapter.name, SHORTENED_INSERT.name,
                   "Previously attached biotinylated adapter")
    scene.overhang("top", overhang.name, polarity="3-prime", owner="substrate",
                   text="Two-base 3′ overhang; bases unresolved")
    return scene


from protocol_graph import AnnotationSlot


def protocol_graph_for(high_mw=False):
    if type(high_mw)is not bool:raise ValueError('Explicit observed gel-band route required')
    g=ProtocolGraph('H4S47C chemical mapping '+('higherMW followup' if high_mw else 'shortest band'),authority='AssociatedmainPMC3786739 Results30–40/Methods75–77; publishedSI MOESM262 sections1–4 lines24–112 controls preparation. Final main and linked protocol scope remain open.',representation='published_instance')
    x=g.input('yeast','Source BY4741 H4S47C strain;HHF1S47C andHHF2deletion established input, no cloning recipe inferred',K.BIOLOGICAL,primary=True)
    def op(key,label,kind,reagent,product,*,state=None):
        nonlocal x
        incorporated=key=='label';binding=kind==S.BINDING;enzyme=key in {'rnase','klenow','terminator'}
        c=g.input(key+'_stock',reagent,K.MOLECULAR if incorporated else K.CATALYST if enzyme else K.SELECTION if binding else K.CONDITION);y=g.product(key+'_product',product,K.MOLECULAR,state=state)
        kw={'reason':'Actual source component; internal geometry unassembled.'} if kind==S.MAGIC else {}
        inputs=[(x,R.TEMPLATE),(c,R.STRUCTURAL if incorporated else R.CATALYST if enzyme else R.SELECTION if binding else R.CONDITION)]
        if incorporated:inputs.append((g.input(key+'_buffer','Source labelingbuffer/DMSO and light-sensitive incubation',K.CONDITION),R.CONDITION))
        g.react(key,label,kind,inputs,(y,),**kw);x=y
    def clean(key,label):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; full carryover/recovery unquantified',K.MOLECULAR);w=g.product(key+'_removed','Source physically separated fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Physical source separation; no perfect partition assumed.');x=y
    clean('harvest','Source harvest and1Msorbitol wash')
    op('permeabilize','Source immediate permeabilizationRT5min',S.PERMEABILIZATION,'5ml1Msorbitol/5mMBME/0.5mglyticase','Permeabilized source cells, debris and reagents; no formaldehyde crosslinking')
    clean('permeabilized_wash','Source2x5ml1Msorbitol/0.1percentNP40 wash;resuspend2ml labelingbuffer')
    op('label','Source light-sensitive cysteine labelingRT2h then4Covernight',S.CHEMICAL_CONVERSION,'N(1,10phenanthroline-5yl)iodoacetamide1.4mM/20percentDMSO','Covalently labeled histoneCys/protein-containing chromatin plus free label/remnants; no nucleotide label or fixed DNA cut assigned')
    clean('label_wash','Source2x10ml sorbitol/NP40wash;resuspend1.5mlmappingbuffer')
    op('cu','Source copper loading5min',S.BINDING,'CuCl2 final150uM','Copper-loaded labeled chromatin plus free copper/reagents')
    clean('cu_wash','Source2x10mlmappingbuffer wash;resuspend1.5ml')
    chromatin_dna = Scene.duplex((Segment('Continuous chromatin DNA around the selected histone',
                                          'X' * 24, placeholder=True),),
                                 label='DNA adjacent to a histone-tethered copper site')
    op('reduce','Source MPA treatment5min',S.CHEMICAL_CONVERSION,'Beta-mercaptopropionic acid final6mM',
       'Reduced copper source preparation; no DNA loss assumed', state=chromatin_dna)
    cut_dna = Scene.duplex((MAPPED_INSERT,), label='Representative product with hydroxyl-radical cleavage ends')
    cut_dna.note('top', 'The selected fragment has chemical cleavage ends at variable genomic positions.')
    op('cleave','Source peroxide-initiated chemical mapping20min',S.FRAGMENTATION,
       'Hydrogenperoxide final6mM',
       'Hydroxyl-radical DNA fragments plus uncut DNA/proteins/reagents; all daughters retained; neither restriction motif nor fixed dyad cut predicted',
       state=cut_dna)
    op('quench','Source Neocuprine quench',S.QUENCHING,'Neocuprine final2.8mM','Quenched DNA/chromatin mixture')
    clean('pellet','Source spin/resuspend1ml1mMTrisHClpH7.5/0.1mMEDTA')
    op('disrupt','Source histone-DNA contact disruption1h',S.DEPROTEINIZATION,'SDS2percent/NaCl2M','Source disrupted chromatin mixture; protein and DNA remain until extraction')
    g.declare_reviewed_scope(
        ('yeast', 'harvest_condition', 'harvest', 'permeabilize_stock', 'permeabilize',
         'permeabilized_wash_condition', 'permeabilized_wash', 'label_stock', 'label_buffer',
         'label', 'label_wash_condition', 'label_wash', 'cu_stock', 'cu',
         'cu_wash_condition', 'cu_wash', 'reduce_stock', 'reduce', 'cleave_stock', 'cleave',
         'quench_stock', 'quench', 'pellet_condition', 'pellet', 'disrupt_stock', 'disrupt'),
        'Published Supplementary Information §§1–2, yeast genotype and chromatin cleavage')
    clean('extract','Source phenol-chloroform extraction and ethanol precipitation')
    op('rnase','Source RNase1mgml42Covernight',S.DIGESTION,'Source RNase identity beyond RNase unassigned','DNA plus RNA digest products/reagents; no invented intervening cleanup')
    c=g.input('gel_condition','Source2percentagarose gel and extraction',K.SELECTION)
    keep=g.product('gel_kept','Source200–500bp higherMW fraction' if high_mw else 'Source shortest DNA band; source nominal~150–200bp mainMethods versus~125–200bp Results',K.MOLECULAR,
                   state=Scene.duplex((MAPPED_INSERT,), label="Selected yeast DNA with chemical cleavage ends"))
    w=g.product('gel_rest','Other physical gel fractions',K.WASTE)
    g.react('gel','Source gel-band selection',S.SELECTION,((x,R.TEMPLATE),(c,R.SELECTION)),(keep,w))
    g.discard(w,'Source physical band choice, not computational nucleosome call.')
    x=keep
    mapped_end = Construct([MAPPED_INSERT])
    klenow_duplex = blunt_duplex_scene(
        mapped_end, label="Blunted class after Klenow; some residual overhangs may remain",
    )
    op('klenow', 'Remove 3′ protrusions and fill 5′ overhangs with Klenow large fragment',
       S.END_REPAIR, 'NEB Klenow large fragment M0210L',
       'Blunted DNA plus possible residual overhanging DNA and reaction reagents', state=klenow_duplex)
    phosphorylated = blunt_duplex_scene(
        mapped_end, five_prime_phosphates=(True, True),
        label="Blunt mapped DNA with 5′ phosphate after DNATerminator",
    )
    op('terminator', 'Blunt residual overhangs and phosphorylate the 5′ ends',
       S.END_REPAIR, 'Lucigen DNATerminator 40035-2',
       'Blunted and phosphorylated DNA with reaction companions', state=phosphorylated)
    g.declare_reviewed_scope(
        ('extract_condition', 'extract', 'rnase_stock', 'rnase', 'gel_condition', 'gel',
         'klenow_stock', 'klenow', 'terminator_stock', 'terminator'),
        'Published Supplementary Information §§3–4, DNA recovery, band selection and end repair')
    if high_mw:
        first_adapter = g.input('shortening_adapter', 'Biotinylated adapter with an MmeI site', K.ADAPTER,
                                state=_blunt_adapter_end('biotinylated MmeI adapter ligating end'))
        first_ligase = g.input('shortening_ligase', 'Source blunt-end ligation catalyst', K.CATALYST)
        tagged = g.product('tagged_mapped_end', 'Mapped-end DNA joined to the biotinylated adapter',
                           K.MOLECULAR, state=_ligated_blunt_boundary('Attached biotinylated adapter region'),
                           inferred=True)
        g.react('tag_shortening', 'Ligate the biotinylated adapter at the blunted mapped end',
                S.LIGATION, ((x, R.TEMPLATE), (first_adapter, R.STRUCTURAL), (first_ligase, R.CATALYST)),
                (tagged,), geometry=AdapterLigationGeometry.known(
                    'blunt', x.state, first_adapter.state,
                    statement='The defining supplement specifies a blunt adapter junction on phosphorylated mapped DNA. '
                              'Ordered biotinylated adapter strands and opposing seal remain open.'))
        affinity = g.input('biotin_selection', 'Source biotin-dependent pull-down', K.SELECTION)
        bound = g.product('captured_mapped_end', 'Biotin-enriched mapped-end DNA',
                          K.MOLECULAR, state=tagged.state)
        rejected = g.product('capture_remainder', 'Source nonretained pull-down fraction', K.WASTE)
        g.react('capture_mapped_end', 'Recover mapped-end DNA through the biotinylated adapter',
                S.AFFINITY_CAPTURE, ((tagged, R.TEMPLATE), (affinity, R.SELECTION)), (bound, rejected))
        g.discard(rejected, 'The protocol carries forward the enriched mapped-end fraction.')
        mmei = g.input('mmei', 'Source MmeI restriction enzyme', K.CATALYST)
        shortened = g.product('shortened_mapped_end',
                              'Mapped-end fragment with 18–20 genomic bases and a two-base overhang',
                              K.MOLECULAR, state=_shortened_end(tagged.state.strands['joined'].segs[0]))
        distal = g.product('distal_mmei_products', 'DNA distal to the MmeI cut', K.MOLECULAR)
        g.react('capture_shortening', 'Cut downstream of the mapped end with MmeI',
                S.DIGESTION, ((bound, R.TEMPLATE), (mmei, R.CATALYST)), (shortened, distal))
        g.mark_terminal(Terminal(distal.id, Disposition.UNRESOLVED,
                                 'The supplement does not specify the distal products’ workup.'))
        second_adapter = g.input('shortened_adapter', 'Second source sequencing adapter', K.ADAPTER,
                                 state=_adapter_stock('second sequencing adapter stock'))
        second_ligase = g.input('shortened_ligase', 'Source second adapter ligation catalyst', K.CATALYST)
        finished_short = Scene()
        first_arm = shortened.state.strands['top'].segs[0]
        second_arm = Segment("Second sequencing adapter region", "X" * 8,
                             placeholder=True, inferred=True)
        finished_short.strand('selected shortened strand',
                              (first_arm, SHORTENED_INSERT, second_arm),
                              label="Inferred adapter-bearing shortened fragment")
        center = complement_segments((SHORTENED_INSERT,))
        finished_short.anneal("mapped genomic partner", center, to="selected shortened strand",
                              pair=(center[0].name, SHORTENED_INSERT.name))
        finished_short.junction('selected shortened strand', first_arm.name,
                                SHORTENED_INSERT.name, "Previously attached biotinylated adapter")
        finished_short.note('selected shortened strand',
                            'The second adapter strand orders and its exact seal remain open.')
        x = g.product('shortened_library_precursor', 'Shortened DNA carrying both sequencing adapters',
                      K.MOLECULAR, state=finished_short, inferred=True)
        g.react('finish_shortened', 'Ligate the second adapter at the MmeI-generated end',
                S.LIGATION, ((shortened, R.TEMPLATE), (second_adapter, R.STRUCTURAL),
                             (second_ligase, R.CATALYST)),
                (x,), geometry=AdapterLigationGeometry.unavailable(
                    'The MmeI-generated DNA end has a two-base 3′ overhang. Its bases and the second adapter remain open.',
                    shortened.state, second_adapter.state))
        g.declare_reviewed_scope(
            ('shortening_adapter', 'shortening_ligase', 'tag_shortening', 'biotin_selection',
             'capture_mapped_end', 'mmei', 'capture_shortening', 'shortened_adapter',
             'shortened_ligase', 'finish_shortened'),
            'Published Supplementary Information §4, enrichment and two adapter reactions; exact orders open')
    else:
        p1 = g.input('solid_adapter', 'SOLiD P1 Adaptor (Appendix D)', K.ADAPTER,
                     state=solid_adapter('P1'), source=SOLID_REFERENCE, inferred=True)
        p2 = g.input('solid_p2_adapter', 'SOLiD P2 Adaptor (Appendix D)', K.ADAPTER,
                     state=solid_adapter('P2'), source=SOLID_REFERENCE, inferred=True)
        ligase = g.input('ligase', 'T4 DNA ligase of the SOLiD fragment kit', K.CATALYST,
                         source=SOLID_REFERENCE, inferred=True)
        tagged = g.product('adapter_product', 'P1–insert–P2 DNA with one nick per strand',
                           K.MOLECULAR, state=solid_ligated(),
                           source=SOLID_REFERENCE, inferred=True)
        g.react('adapter', 'INFERRED — ligate the SOLiD P1 and P2 adaptors to the blunt ends', S.LIGATION,
                ((x, R.TEMPLATE), (p1, R.STRUCTURAL), (p2, R.STRUCTURAL), (ligase, R.CATALYST)),
                (tagged,), source=SOLID_REFERENCE, geometry=AdapterLigationGeometry.known(
                    'blunt', x.state, p1.state, p2.state,
                    statement='The study ligates ABI SOLiD adapters to blunt, phosphorylated DNA and '
                              'follows the SOLiD Fragment Preparation protocol. The SOLiD 4 guide, '
                              'Appendix D, gives the blunt P1 and P2 adaptor duplexes (standard vendor '
                              'chemistry, drawn as inferred). Only P1–P2 molecules amplify.'))
        g.declare_reviewed_scope(
            ('solid_adapter', 'solid_p2_adapter', 'ligase', 'adapter'),
            'Published Supplementary Information §3, ABI SOLiD adapter ligation; ' + SOLID_REFERENCE)
        x = tagged
    finish_reference = ('Applied Biosystems SOLiD 4 guide PN 4445673B, Chapter 2, '
                        'Fig. 4 (p. 15), standard nick translation (p. 27) and Appendix D (p. 206)')
    primer_states = tuple(Construct([Segment(f'Library PCR Primer {n}', seq, inferred=True)])
                          for n, seq in enumerate(FRAGMENT_PCR_PRIMERS, start=1))
    primer1 = g.input('solid_pcr_primer1', 'Library PCR Primer 1', K.OLIGO,
                      state=primer_states[0], source=finish_reference, inferred=True)
    primer2 = g.input('solid_pcr_primer2', 'Library PCR Primer 2', K.OLIGO,
                      state=primer_states[1], source=finish_reference, inferred=True)
    mix = g.input('solid_pcr_mix', 'Platinum PCR Amplification Mix', K.CATALYST,
                  source=finish_reference, inferred=True)
    library_insert = SHORTENED_INSERT if high_mw else MAPPED_INSERT
    if high_mw:
        arms = (Segment('P1 region', 'XXXX', placeholder=True),
                Segment('P2 region', 'XXXX', placeholder=True))
    else:
        arms = (Segment('Guide P1 paired region', P1_ARM, inferred=True),
                Segment('Guide P2 paired region', P2_COMPLEMENTARY_ARM, inferred=True))
    precursor = Scene.duplex((arms[0], library_insert, arms[1]),
                             label='INFERRED — nick-translated SOLiD fragment')
    precursor.note('top', 'Chapter 2 and Appendix D support these paired arms in the '
                          'standard fragment reference. The study stock and native '
                          'sequence contacts remain unassigned.' if not high_mw else
                   'The shortening adapters remain unresolved in this branch.')
    translated = g.product('nick_translation_product', 'Nick-translated library mixture',
                           K.MOLECULAR, state=precursor, inferred=True)
    carried_primer1 = g.product('translated_primer1', 'Co-present Library PCR Primer 1 from the same reaction',
                                K.OLIGO, state=primer_states[0], inferred=True)
    carried_primer2 = g.product('translated_primer2', 'Co-present Library PCR Primer 2 from the same reaction',
                                K.OLIGO, state=primer_states[1], inferred=True)
    carried_mix = g.product('translated_pcr_mix', 'Co-present reaction catalyst from the original mix',
                            K.CATALYST, inferred=True)
    g.react('nick_translation', 'INFERRED — nick-translate the ligated library', S.EXTENSION,
            ((x, R.TEMPLATE), (mix, R.CATALYST), (primer1, R.STRUCTURAL),
             (primer2, R.STRUCTURAL)),
            (translated, carried_primer1, carried_primer2, carried_mix), source=finish_reference)
    copied = Scene.duplex(
        list(translated.state.strands['top'].segs),
        label='INFERRED — copied P1/genomic DNA/P2 interval in the SOLiD reference',
    )
    copied.note('top', 'The paired arm intervals follow the standard fragment guide. '
                'Actual study oligo orders and occupancy remain unassigned.' if not high_mw else
                'The copied region represents the shortening-library topology.')
    copied.strand('other species', [Segment('PCR companions',
                  '[original template, unused primers and reaction companions]', placeholder=True)])
    amplified = g.product('pcr_product', 'Amplified library and reaction companions',
                          K.MOLECULAR, state=copied, inferred=True)
    g.react('pcr', 'INFERRED — amplify the translated library in the same reaction mix', S.PCR,
            ((translated, R.TEMPLATE), (carried_primer1, R.STRUCTURAL),
             (carried_primer2, R.STRUCTURAL), (carried_mix, R.CATALYST)), (amplified,),
            geometry=PCRGeometry.unavailable(
                precursor, reason='The shortening adapters of this branch are not printed, so '
                                  'the primer contacts cannot be placed.') if high_mw else
            PCRGeometry.exact(
                Construct(precursor.strands['top'].segs),
                PCRPrimer('Library PCR Primer 1', FRAGMENT_PCR_PRIMERS[0],
                          anneal_nt=len(FRAGMENT_PCR_PRIMERS[0]), inferred=True),
                PCRPrimer('Library PCR Primer 2', FRAGMENT_PCR_PRIMERS[1],
                          anneal_nt=len(FRAGMENT_PCR_PRIMERS[1]), inferred=True),
                statement='SOLiD 4 guide Appendix D primers: Primer 1 matches the P1 strand and '
                          'Primer 2 pairs with the copied P2 interval of the nick-translated duplex.'),
            source=finish_reference)
    g.declare_reviewed_scope(
        ('solid_pcr_primer1', 'solid_pcr_primer2', 'solid_pcr_mix', 'nick_translation', 'pcr'),
        'Published Supplementary Information §§3–4 delegate nick translation and amplification. '
        + finish_reference + ' supplies the conditional comparison, with the native orders and sites held open.')
    cleanup_reference = 'Applied Biosystems SOLiD 4 guide PN 4445673B, Chapter 2, post-PCR column purification'
    column = g.input('post_pcr_column', 'SOLiD Library Column Purification Kit comparator',
                     K.SELECTION, inferred=True, source=cleanup_reference)
    x = g.product('post_pcr_eluate', 'Recovered amplified interval in the conditional SOLiD reference',
                  K.MOLECULAR, state=copied, inferred=True)
    column_remainder = g.product('post_pcr_column_remainder', 'Separated column workup fractions',
                                 K.WASTE, inferred=True)
    g.react('post_pcr_cleanup', 'INFERRED — recover the amplified library by column purification',
            S.CLEANUP, ((amplified, R.TEMPLATE), (column, R.SELECTION)),
            (x, column_remainder), changes_molecule=False, source=cleanup_reference)
    g.discard(column_remainder, 'Conditional reference workup; native recovery and carryover are unassigned.')
    g.declare_reviewed_scope((column.id, 'post_pcr_cleanup'), cleanup_reference)
    run_source = 'Published Supplementary Information §4' if high_mw else 'Published Supplementary Information §3'
    sequencer = g.input('abi_solid', 'ABI SOLiD', K.CONDITION, source=run_source)
    lib = g.product('library', 'Library at SOLiD submission; exact molecular geometry unassigned',
                    K.LIBRARY, state=x.state, inferred=x.inferred)
    g.react('identity', 'Submit the recovered library to ABI SOLiD', S.GENERIC,
            ((x, R.TEMPLATE), (sequencer, R.CONDITION)), (lib,), changes_molecule=False,
            source=run_source)
    g.declare_reviewed_scope((sequencer.id, 'identity', lib.id), run_source)
    acquired_roles = ('Read 1',) if high_mw else ('F3', 'F5')
    read_scope = (
        'The higher-molecular-weight follow-up uses SOLiD single-end sequencing to map '
        'the retained chemical cleavage end.' if high_mw else
        'For the paired-end shortest-band example GSM880650, SOLiD 4 acquires F3 and F5 '
        'to map chemical cleavage sites on opposite genomic strands. Four other '
        'shortest-band samples use single-end acquisition.'
    )
    g.sequence(lib, SequencingPlan(acquired_roles=acquired_roles,
                                  read_uses=dict.fromkeys(acquired_roles, 'include'),
                                  limitation=read_scope + ' Actual sequencing contacts and cycle counts remain open.',
                                  deposited_reads=() if high_mw else (SHORTEST_BAND_DEPOSIT,)))
    g.add_source_item(SourceItem(
        'pending', 'Historical ABI revision, native SOLiD primer contacts and complete shortening oligos',
        'Published supplement and matched shortest-band paired-end archive reviewed. The ABI kit revision, '
        'actual adapter seals and primer occupancy, and the higher-molecular-weight run mapping remain open. '
        'The contemporaneous standard fragment guide supports the conditional paired P1 and P2 sequence intervals.'))
    g.annotate(SourceDiscrepancy(
        'cu', 'Copper concentration differs between the supplement and GEO',
        (SourceClaim('Published Supplementary Information MOESM262 §2, line 50–51',
                     'CuCl2 added to a final concentration of 150 µM.'),
         SourceClaim('GEO GSM880650 treatment protocol',
                     'CuCl2 added to a final concentration of 150mM.')),
        model_choice='The model uses the published supplement value, 150 µM.',
        evidence='The published supplement is the version of record; both records otherwise describe '
                 'the same 5-minute copper loading before MPA reduction.',
        uncertainty='Which concentration was actually used; the GEO value may be a unit typo.',
        slot=AnnotationSlot.AFTER_WORKFLOW))
    if not high_mw:
        g.cover_source_item(SourceCoverage(
            'pending', 'modelled', 'library',
            reason='Reviewed 2026-12-21: published SI MOESM262 §3 (shortest band) states ABI SOLiD '
                   'adapter ligation to blunt phosphorylated DNA with nick translation and PCR '
                   '"following ABI’s SOLiD Fragment Preparation protocol". Under the 2026-12-20 '
                   'vendor-chemistry rule the SOLiD 4 guide PN 4445673B Appendix D P1/P2 adaptors and '
                   'Library PCR Primers 1/2 are drawn as inferred standard chemistry, with no exact '
                   'historical kit revision required. SOLiD F3/F5 sequencing-primer orders are not in '
                   'the library guide and remain unassigned. The separate higher-molecular-weight '
                   'follow-up (SI §4) uses study-made biotinylated MmeI and second adapters whose '
                   'orders the SI does not print; it is a separate graph in a closed view.'))
    return g

def protocol_graph():return protocol_graph_for()
def selftest():
    import xml.etree.ElementTree as ET
    from checks import Check, Source, have
    from storage import sources_root

    c=Check();a=SelectedCleavage('ACGTACGT',(2,5));c('All cleavage daughters conserve template',''.join(a.fragments()),a.dna);c('Coordinate choices inferred by default',a.inferred,True)
    for cuts in ((0,),(8,),(3,2),(2,2)):
        try:SelectedCleavage('ACGTACGT',cuts);bad=False
        except ValueError:bad=True
        c('Invalid cut coordinates rejected '+str(cuts),bad,True)
    g = protocol_graph()
    higher = protocol_graph_for(True)
    c('Source extra copper washed before reduction', g.steps['reduce'].inputs[0].material, 'cu_wash_kept')
    c('No cleanup invented after RNase', g.steps['gel'].inputs[0].material, 'rnase_product')
    c('Repair order retained', g.steps['terminator'].inputs[0].material, 'klenow_product')
    c('HigherMW shortening distinct from ordinary adapter route',
      ('capture_shortening' in higher.steps, 'adapter' in higher.steps), (True, False))
    c('Shortest-band graph is publishable; higher-MW follow-up stays held',
      (g.publication_problems(), bool(higher.publication_problems())), ([], True))
    archive = Source(sources_root() / Path(__file__).resolve().parents[1].name / 'sra-SRX127430-full.xml',
                     'Original SRA XML for SRX127430')
    if have(c, archive, label='Matched GSM880650 archive'):
        record = ET.parse(archive.path)
        run = record.find(f".//RUN[@accession='{SHORTEST_BAND_DEPOSIT.accession}']")
        specs = record.findall('.//READ_SPEC')
        stats = run.findall('Statistics/Read') if run is not None else []
        c('Paired archive has fixed Forward and Reverse reads',
          [(spec.findtext('READ_TYPE'), stat.get('average'), stat.get('stdev'))
           for spec, stat in zip(specs, stats)],
          [(role, str(length), '0') for role, length in SHORTEST_BAND_DEPOSIT.reads])
    c.report()
if __name__=='__main__':selftest()


PAGE_FILE = 'histone-h4s47c-chemical-mapping.html'


def render_page():
    from protocol_graph import AnnotationSlot
    from protocol_views import assemble_page
    graph = protocol_graph().require_publishable()
    states = graph.materials
    plan = graph.sequencing['library']
    cleavage = Workflow(MolecularState('Yeast DNA next to the histone-tethered copper site',
                                       tuple(states['reduce_product'].state.rows())), track_graph=False)
    for caption, material in (
        ('Hydroxyl radicals cleave DNA near the labelled histone', 'cleave_product'),
        ('The shortest gel band retains nucleosome-scale DNA fragments', 'gel_kept'),
        ('Klenow blunts the cleavage ends', 'klenow_product'),
        ('Blunt residual overhangs and phosphorylate the mapped ends', 'terminator_product'),
    ):
        state = states[material]
        cleavage.react(caption, state.state.rows(), name=state.label)
    start = states['terminator_product']
    route = Workflow(MolecularState('Blunt, 5′-phosphorylated cleavage fragments from the shortest band',
                                    tuple(start.state.rows())), track_graph=False)
    for caption, material, note in (
        ('INFERRED — ligate the SOLiD P1 and P2 adaptors to the mapped ends', 'adapter_product',
         'Each insert 5′ phosphate seals to an adaptor 3′ end. Only P1–P2 molecules amplify.'),
        ('INFERRED — nick translation copies through both adaptor nicks', 'nick_translation_product',
         'The polymerase extends each insert 3′ end across the adaptor, giving a continuous duplex.'),
        ('INFERRED — amplify the P1–insert–P2 duplex with Library PCR Primers 1 and 2', 'pcr_product',
         'Both cleavage ends of the genomic fragment are retained between the P1 and P2 arms.'),
    ):
        state = states[material]
        route.react(caption, state.state.rows(), name=state.label, note=note)
    higher = protocol_graph_for(high_mw=True)
    higher_plan = higher.sequencing['library']
    read_table = sp.read_spec_table(
        (sp.ReadContent(role, 'unassigned', f'{role} genomic end of the selected fragment. '
                        'In the paired-end run it maps a cleavage site on one of the opposite genomic strands.',
                        sp.READ_USES[plan.read_uses[role]]) for role in plan.acquired_roles),
        plan.limitation)
    return assemble_page(graph, (
        head('Histone H4S47C chemical mapping'),
        '<main class="wrap" data-protocol-complete="true"><h1>Histone H4S47C chemical mapping</h1>',
        '<p>A copper-chelating label on histone H4 S47C generates hydroxyl radicals that cut DNA next to '
        'the nucleosome dyad. Sequencing both ends of the shortest cleavage fragments maps nucleosome '
        'centres genome-wide in yeast. <a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p><a href="https://doi.org/10.1038/nature11142">Brogaard et al. 2012, Nature</a></p>',
        info('INFERRED — the study follows the ABI SOLiD Fragment Preparation protocol. The P1 and P2 '
             'adaptors and Library PCR Primers are drawn from the SOLiD 4 guide, Appendix D.'),
        '<details><summary>Chemical cleavage, band selection and end repair</summary>',
        workflow_panel(cleavage), '</details>',
        '<h2>From mapped cleavage fragments to the SOLiD library</h2>',
        workflow_panel(route),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        panel(states['library'].state.rows(),
              caption='INFERRED — P1–insert–P2 SOLiD fragment library from the shortest band.'),
        info('SOLiD F3 and F5 sequencing-primer orders are not in the library guide; their contacts '
             'are not drawn.'),
        read_table,
        deposited_read_layouts(plan),
        '<p><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM880650">Paired-end example '
        'GSM880650</a> · <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE36063">Shortest-band study samples</a></p></section>',
        '<details><summary>Published discrepancy: copper-loading concentration</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details>',
        '<details><summary>Full shortest-band preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Standard SOLiD fragment PCR contacts</summary>',
        *(panel(contact.rows(), caption=contact.statement)
          for contact in fragment_pcr_contacts(states['nick_translation_product'].state)),
        f'<p><a href="{SOLID_GUIDE}#page=206">SOLiD 4 guide, Appendix D</a></p>',
        '</details>',
        '<details><summary>Shortened high-molecular-weight DNA and its single-end read</summary>',
        '<p>The follow-up adapters are study-made; the supplement does not print their sequences.</p>',
        sp.read_spec_table((sp.read_spec(higher_plan.acquired_roles[0], None,
                                        'Genomic sequence next to the retained mapped end', 'include'),),
                           higher_plan.limitation),
        workflow_panel(workflow_from_protocol_graph(higher, 'library', stop_steps=frozenset({'gel'}))),
        '</details>', '<p class="research-notes"><a href="01_chem.html">Research notes</a></p></main>',
    ))
