"""hiCLIP: local source-qualified adapter-block gating, not a finished library."""
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Segment, Scene, Workflow, feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel
from adapter_ligation import AdapterLigationGeometry,reported_adapter_end
from protocol_graph import AnnotationSlot, DepositedReadLayout, DetailView, Highlight, SourceClaim, SourceDiscrepancy, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SourceCoverage,SequencingPlan
from circular import CircularizationGeometry, circularize_ssdna
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
from restriction import RestrictionEnzyme
import illumina as il
import seqprimers as sp
PAGE_FILE = 'hiclip.html'
TITLE = 'hiCLIP — STAU1 RNA duplex library'
CUT_OLIGO = 'GTTCAGGATCCACGACGCTCTTCAAAA'
P5_SOLEXA = il.NEBNEXT_UNIVERSAL_PRIMER
P3_SOLEXA = il.PE_PCR_PRIMER_2
SOURCE=('Sugimoto et al. 2015, Nature 519:491–494, DOI 10.1038/nature14280: published Methods '
        '(hiCLIP sections, High-throughput DNA sequencing); the accepted manuscript PMC4376666 '
        'Methods 104–140 and 160–174 carry the same oligos and steps')
A_RNA=revcomp(il.PE_READ2_ARM)[:20].replace('T','U')
# Source-specific bridging linker; no inherited recipe.
B_RNA='CUGUAGGCACCAUACAAUG'
RT_BODY=il.INDEX2_PRIMER_RC[:14]+'TCGTGGATCCTGAACCGC'
BAMHI = RestrictionEnzyme('FastDigest BamHI FD0055', 'GGATCC', 1, 5)

@dataclass(frozen=True)
class BlockedNucleotide:
    base: str='C'
    sugar: str='2,3-dideoxyribose'
    oh3: bool=False
    def __post_init__(self):
        if (self.base,self.sugar,self.oh3)!=('C','2,3-dideoxyribose',False):raise ValueError('A terminates in blocked cytidine nucleotide ddC')

@dataclass(frozen=True)
class Adapter:
    name: str
    activation5: str='phosphate'
    block3: str='source_default'
    terminal_nucleotide: BlockedNucleotide|None=None
    def __post_init__(self):
        if self.name not in {'A','B'} or self.activation5 not in {'phosphate','rApp','ligated'}:raise ValueError('invalid source adapter/5′state')
        if self.block3=='source_default':object.__setattr__(self,'block3','ddC' if self.name=='A' else 'phosphate')
        if self.name=='A':
            if self.block3!='ddC':raise ValueError('PNK cannot restore3′OH to ddC')
            if self.terminal_nucleotide is None:object.__setattr__(self,'terminal_nucleotide',BlockedNucleotide())
        elif self.block3 not in {'phosphate','OH','ligated'} or self.terminal_nucleotide is not None:raise ValueError('B block is a removable phosphate, not an extra nucleotide')
    @property
    def bases(self):return A_RNA+'C' if self.name=='A' else B_RNA
    def adenylate(self):
        if self.activation5!='phosphate':raise ValueError('adenylation requires source5′phosphate')
        return replace(self,activation5='rApp')
    def attach_to_rna3(self):
        if self.activation5!='rApp':raise ValueError('first ligation requires preadenylated adapter')
        return replace(self,activation5='ligated')
    def pnk(self):return self if self.name=='A' else replace(self,block3='OH')
    def bridge(self):
        if (self.name,self.activation5,self.block3)!=('B','ligated','OH'):raise ValueError('B bridge must be attached at5′ and deblocked at3′')
        return replace(self,block3='ligated')
    def construct(self):
        parts=[Segment('adapter '+self.name+' RNA body',(A_RNA if self.name=='A' else B_RNA).replace('U','T'))]
        if self.terminal_nucleotide:parts.append(Segment('terminal ddC nucleotide','C'))
        return Construct(parts)

@dataclass(frozen=True)
class SelectedBridge:
    upstream_rna: str
    downstream_rna: str
    a: Adapter
    b: Adapter
    downstream5: str='unassigned'
    joined: bool=False
    def __post_init__(self):
        if not self.upstream_rna or not self.downstream_rna or set(self.upstream_rna+self.downstream_rna)-set('ACGU'):raise ValueError('two explicit RNA arms required')
        if self.a.name!='A' or self.b.name!='B' or self.a.activation5!='ligated' or self.b.activation5!='ligated':raise ValueError('selected arms must carry source adapters')
        if self.joined and (self.downstream5!='consumed' or self.b.block3!='ligated'):raise ValueError('joined junction must consume both selected ends')
    def pnk(self):
        if self.joined:raise ValueError('PNK represented before bridge formation')
        return replace(self,a=self.a.pnk(),b=self.b.pnk(),downstream5='phosphate')
    def ligate(self):
        if self.joined or self.downstream5!='phosphate':raise ValueError('downstreamRNA5′phosphate required')
        return replace(self,b=self.b.bridge(),downstream5='consumed',joined=True)
    @property
    def ordered_bases(self):
        if not self.joined:raise ValueError('two arms not covalently joined yet')
        return self.upstream_rna+self.b.bases+self.downstream_rna+self.a.bases

def rt_primer(barcode='TATT'):
    if barcode not in {'TATT','AACC','CGCC','GTGG'}:raise ValueError('this local inventory covers source hiCLIP samples only')
    return Construct([Segment('UMI part1','NN',placeholder=True,feature=feature('hiclip_umi_2','umi','random',group='hiclip_composite_umi',part='first')),
      Segment('sample barcode',barcode,feature=feature('hiclip_sample','inline_barcode','fixed')),
      Segment('UMI part2','NNN',placeholder=True,feature=feature('hiclip_umi_3','umi','random',group='hiclip_composite_umi',part='second')),
      Segment('RT body',RT_BODY)])

def primer_contact():
    binding = revcomp(RT_BODY[-9:])
    body = A_RNA.replace('U', 'T')
    start = body.index(binding)
    return body[:start], binding


def primer_scene():
    prefix, binding = primer_contact()
    sc = Scene()
    sc.strand('A', [Segment('adapter A 5′ RNA interval', prefix.replace('T', 'U')),
                    Segment('adapter A RNA contact', binding.replace('T', 'U')), Segment('terminal ddC', 'C')],
              mod3='ddC: no 3′ OH')
    sc.anneal('RT', [*list(rt_primer())[:-1], Segment('RT body upstream', RT_BODY[:-9]),
                     Segment('RT 3′ binding', RT_BODY[-9:])],
              to='A', pair=('RT 3′ binding', 'adapter A RNA contact'), unpaired=('RT body upstream',))
    return sc


def bridge_scene(adapter_a, adapter_b, *, sealed=False):
    """Show chain order and end groups for the selected A/B class."""
    arm1 = Segment("upstream RNA arm", "XXXXX", placeholder=True)
    arm2 = Segment("downstream RNA arm", "XXXXX", placeholder=True)
    b_parts = list(adapter_b.construct())
    a_parts = list(adapter_a.construct())
    sc = Scene()
    if sealed:
        sc.strand("hybrid", [arm1, *b_parts, arm2, *a_parts], mod5="p", mod3="ddC")
        sc.junction("hybrid", b_parts[-1].name, arm2.name, "Sealed B–RNA junction")
    else:
        ready = adapter_b.block3 == "OH"
        phosphorylation = "p" if ready else ""
        sc.strand("B arm", [arm1, *b_parts], mod5=phosphorylation, mod3=adapter_b.block3)
        sc.strand("A arm", [arm2, *a_parts], mod5=phosphorylation, mod3="ddC")
        if ready:
            sc.ligation_end("B arm", b_parts[-1].name, kind="single-strand", polarity="3-prime",
                            text="Adapter B 3′ hydroxyl")
            sc.ligation_end("A arm", arm2.name, kind="single-strand", polarity="5-prime",
                            owner="substrate", text="Downstream RNA 5′ phosphate")
    return sc


def cut_oligo_contact():
    """Local pairing window in the Rt15clip-derived part of the circle."""
    core = CUT_OLIGO[:-4]
    site_sequence = revcomp(core)
    if RT_BODY.count(site_sequence) != 1 or site_sequence.count(BAMHI.site) != 1:
        raise ValueError('Cut_oligo must expose the single designed RT-body BamHI site')
    site = Segment('Rt15clip-derived pairing window', site_sequence, inferred=True)
    opener = Segment('Cut_oligo paired core', core)
    tail = Segment('Cut_oligo 3′ tail', CUT_OLIGO[-4:])
    view = Scene()
    view.strand('circular cDNA region', [site], label='INFERRED — local region of the cDNA circle')
    view.anneal('Cut_oligo', [opener, tail], to='circular cDNA region',
                pair=(opener.name, site.name), unpaired=(tail.name,))
    view.mark('circular cDNA region', site.name, 'Contains the paired BamHI recognition site')
    return view


def bamhi_reopened_cdna(cdna):
    """Linear strand obtained by cutting the selected circle at the known RT-body site."""
    parts = list(cdna)
    rt_body = next(index for index, part in enumerate(parts) if part.name == 'RT body')
    sequence = parts[rt_body].top
    if sequence.count(BAMHI.site) != 1:
        raise ValueError('The retained RT body must contain one known BamHI site')
    cut = sequence.index(BAMHI.site) + BAMHI.top_cut
    after_cut = Segment('Rt15clip after the cut', sequence[cut:], inferred=True)
    before_cut = Segment('Rt15clip before the cut', sequence[:cut], inferred=True)
    through_circle = parts[rt_body + 1:] + parts[:rt_body]
    reopened = [after_cut, *(replace(part, inferred=True) for part in through_circle), before_cut]
    view = Scene()
    view.strand('reopened cDNA', reopened, mod5='P', mod3='OH',
                label='INFERRED — selected cDNA reopened at the designed BamHI site')
    view.junction('reopened cDNA', parts[-1].name, parts[0].name,
                  'Former CircLigase junction')
    oligo_cut = CUT_OLIGO.index(BAMHI.site) + BAMHI.top_cut
    view.strand('Cut_oligo 5′ fragment',
                [Segment('Cleaved Cut_oligo 5′ segment', CUT_OLIGO[:oligo_cut], inferred=True)],
                label='INFERRED — companion 5′ Cut_oligo fragment', mod3='OH')
    view.strand('Cut_oligo 3′ fragment',
                [Segment('Cleaved Cut_oligo 3′ segment', CUT_OLIGO[oligo_cut:], inferred=True)],
                label='INFERRED — companion 3′ Cut_oligo fragment', mod5='P')
    view.note('Cut_oligo 3′ fragment', 'Shown as separate strands to identify the products. '
              'Residual pairing and carryover through ethanol recovery remain open.')
    return view


def pcr_initial_copies(reopened, forward, reverse):
    """Check successive contacts on the selected reopened strand and its first copy."""
    template = Construct(reopened.strands['reopened cDNA'].segs,
                         name='Selected BamHI-reopened cDNA')
    first = PrimerExtension(template, forward, 19,
                            'P5Solexa pairs to the reordered Rt15clip region on the selected cDNA.',
                            template_mod3='OH')
    second = PrimerExtension(first.product('Representative P5Solexa copy'), reverse, 20,
                             'P3Solexa pairs across the copied Rt15clip–adapter A boundary.')
    return first, second


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    captured = g.input('captured_duplex', 'Bead-bound STAU1-associated RNA after immunoprecipitation',
                       K.MOLECULAR, primary=True)
    first_pnk = g.input('first_pnk', 'T4 PNK in the source pH 6.5 dephosphorylation mixture', K.CATALYST)
    acceptor = Scene()
    acceptor.strand('selected arm', [Segment('RNA arm', '[RNA arm]', placeholder=True)],
                    label='One ligation-ready arm of bead-bound RNA', mod3='OH')
    acceptor.ligation_end('selected arm', 'RNA arm', kind='single-strand',
                          polarity='3-prime', owner='substrate')
    repaired = g.product('first_repaired_duplex', 'Bead-bound RNA after 3′ end dephosphorylation',
                         K.MOLECULAR, state=acceptor)
    g.react('first_dephosphorylation', 'Dephosphorylate the RNA 3′ ends before adapter A/B ligation',
            S.DEPHOSPHORYLATION, ((captured, R.TEMPLATE), (first_pnk, R.CATALYST)),
            (repaired,), source=SOURCE)
    wash = g.input('first_repair_wash', 'Source PNK and PGB wash buffers', K.CONDITION)
    rna = g.product('bound_duplex', 'Washed bead-bound RNA with a selected 3′ hydroxyl acceptor',
                    K.MOLECULAR, state=repaired.state)
    wash_waste = g.product('first_repair_waste', 'Separated preligation washes', K.WASTE)
    g.react('first_repair_cleanup', 'Wash the beads after RNA end repair', S.CLEANUP,
            ((repaired, R.TEMPLATE), (wash, R.CONDITION)), (rna, wash_waste), source=SOURCE)
    g.discard(wash_waste, 'The preligation washes are removed; RNA recovery is unquantified.')
    a=g.input('adapter_a','Source PAGE-purified preadenylated A, terminal ddC retained',K.ADAPTER,state=Adapter('A').adenylate().construct(),chemical_state=Adapter('A').adenylate())
    b=g.input('adapter_b','Source PAGE-purified preadenylated B,3′phosphate blocked',K.ADAPTER,state=Adapter('B').adenylate().construct(),chemical_state=Adapter('B').adenylate())
    ligase=g.input('truncated_ligase','T4RNA ligase2 truncatedK227Q,16°C overnight',K.CATALYST)
    attached_a = a.chemical_state.attach_to_rna3()
    attached_b = b.chemical_state.attach_to_rna3()
    attached = g.product('attached', 'Selected one-A/one-B RNA class after the first ligation',
                         K.MOLECULAR, state=bridge_scene(attached_a, attached_b),
                         chemical_state={'A': attached_a, 'B': attached_b, 'arm5': 'unassigned'})
    ends=[reported_adapter_end('source'+name+'5′rApp',kind='single-strand',polarity='5-prime',terminal_sequence=seq[0],body_sequence=seq[1:].replace('U','T'),statement='Source preadenylated adapter donor; exact transcript arm sequence variable') for name,seq in [('A',A_RNA+'C'),('B',B_RNA)]]
    geo=AdapterLigationGeometry.known('single-strand',rna.state,*(e.scenes[0] for e in ends),statement='Source A/B5′rApp donor nucleotides attach to prepared RNA3′OH; typed adapter state preserves terminal blocks')
    g.react('first_ligation','Ligate source A and B stocks to compatible RNA 3′ ends',S.LIGATION,((rna,R.TEMPLATE),(a,R.STRUCTURAL),(b,R.STRUCTURAL),(ligase,R.CATALYST)),(attached,),geometry=geo)
    def clean(identifier,prior,label):
        keep=g.product(identifier,label,K.MOLECULAR,state=prior.state,chemical_state=prior.chemical_state)
        waste=g.product(identifier+'_waste','Physical bead wash rejects; free adapter/reagent fractions unquantified',K.WASTE)
        g.react(identifier+'_wash','Source bead washing',S.CLEANUP,((prior,R.TEMPLATE),),(keep,waste));g.discard(waste,'Physical wash separation');return keep
    washed=clean('washed_first',attached,'Adapter-bearing duplexes after first-ligation washes')
    pnk=g.input('pnk','T4PNK plusATP37°C30min',K.CATALYST)
    a_pnk = washed.chemical_state['A'].pnk()
    b_pnk = washed.chemical_state['B'].pnk()
    activated=g.product('deblocked','Selected A/B class: RNA5′phosphorylated; B3′OH restored; A remains ddC-blocked',
                        K.MOLECULAR,state=bridge_scene(a_pnk,b_pnk),
                        chemical_state={'A':a_pnk,'B':b_pnk,'arm5':'phosphate'})
    g.react('pnk_deblock','Source simultaneous RNA5′phosphorylation and adapterB3′dephosphorylation',S.END_REPAIR,((washed,R.TEMPLATE),(pnk,R.CATALYST)),(activated,))
    washed2=clean('washed_pnk',activated,'Activated duplexes after source PNK washes')
    ligase1=g.input('ligase1','T4 RNA ligase 1 for the overnight bridge ligation',K.CATALYST)
    second_atp = g.input('second_ligation_atp', 'ATP supplied separately to the bridging mix',
                         K.MOLECULAR, source=SOURCE)
    second_buffer = g.input('second_ligation_buffer', 'T4 RNA ligase 1 buffer without ATP',
                            K.CONDITION, source=SOURCE)
    g.declare_reviewed_scope((second_atp.id, second_buffer.id), SOURCE)
    b_joined = b_pnk.bridge()
    joined=g.product('hybrid_rna','Conditional RNAarm1–B–RNAarm2–A product; terminal A ddC remains; alternative/unjoined products unassigned',
                     K.MOLECULAR,state=bridge_scene(a_pnk,b_joined,sealed=True),
                     chemical_state={'order':('RNAarm1','B','RNAarm2','A'),'A':a_pnk,'B':b_joined})
    g.react('second_ligation','Join B’s 3′ hydroxyl to the other RNA arm’s 5′ phosphate',
            S.PROXIMITY_LIGATION,((washed2,R.TEMPLATE),(ligase1,R.CATALYST),
                                  (second_atp,R.STRUCTURAL),(second_buffer,R.CONDITION)),(joined,),
            geometry=AdapterLigationGeometry.known(
                'single-strand', washed2.state,
                statement='The selected ligation joins the two marked termini. '
                          'The RNA duplex pairing register remains unassigned.'))
    figure_source = 'Published hiCLIP Figure 2b, original MOESM44 artwork'
    g.annotate(Highlight(
        'second_ligation', 'The no-second-ligation condition is a separate control',
        figure_source + ' shows separate high-RNase and low-RNase libraries with second ligation '
        'and a no-second-ligation control. The control does not contribute to the selected high-RNase library.',
        slot=AnnotationSlot.INTRO))
    washed3=clean('washed_hybrid',joined,'Source washed hybrid/unjoined RNA population before stringent purification')
    def stage(key, label, kind, template, extras=(), *, state=None, reason='', geometry=None):
        output = g.product(key + '_product', label, K.MOLECULAR, state=state)
        g.react(key, label, kind, ((template, R.TEMPLATE),) + tuple(extras), (output,),
                reason=reason, geometry=geometry)
        return output

    def recover(key, label, template, condition, retained, rejected, *, affinity=False, state=None):
        material_kind = K.SELECTION if affinity else K.CONDITION
        input_role = R.SELECTION if affinity else R.CONDITION
        reagent = g.input(key + '_reagent', condition, material_kind)
        kept = g.product(key + '_kept', retained, K.MOLECULAR, state=state)
        waste = g.product(key + '_reject', rejected, K.WASTE)
        kind = S.AFFINITY_CAPTURE if affinity else S.EXTRACTION
        g.react(key, label, kind, ((template, R.TEMPLATE), (reagent, input_role)), (kept, waste))
        g.discard(waste, 'Excluded by this physical recovery.')
        return kept

    urea = g.input('urea_denaturant', 'Urea cracking buffer with SDS', K.CONDITION,
                   source=SOURCE)
    denatured = stage('denature_rnp', 'Denature the protein complexes in hot urea cracking buffer',
                       S.THERMAL_TREATMENT, washed3, ((urea, R.CONDITION),))
    released = recover('urea_release', 'Collect the supernatant from the first bead suspension',
                       denatured, 'Source supernatant transfer',
                       'Denatured RNP-containing supernatant', 'Original beads and residual bound material')
    dilution = g.input('urea_diluent', 'Ice-cold Tween 20 IP buffer with inhibitors',
                       K.CONDITION, source=SOURCE)
    diluted = g.product('diluted_urea_supernatant', 'RNP supernatant after dilution',
                        K.MOLECULAR)
    g.react('dilute_urea', 'Dilute the cracking buffer with cold IP buffer',
            S.GENERIC, ((released, R.TEMPLATE), (dilution, R.CONDITION)), (diluted,),
            changes_molecule=False)
    cleared = recover('clear_original_beads', 'Magnetically clear residual original beads',
                      diluted, 'Magnetic clearing after dilution',
                      'Cleared denatured RNP supernatant', 'Any residual original beads')
    rebound = recover('stringent_ip', 'Recapture FLAG–STAU1 RNPs and wash under stringent conditions',
                      cleared, 'Fresh anti-FLAG Protein G beads',
                      'Washed bead-bound RNPs', 'Unbound material and washes', affinity=True)
    label_portion = g.product('label_portion', '20% of the bead suspension for labelling', K.MOLECULAR)
    other_portion = g.product('unlabelled_portion', 'Remaining 80% of the bead suspension', K.MOLECULAR)
    g.react('allocate_label', 'Separate the radiolabelling aliquot', S.SPLIT,
            ((rebound, R.TEMPLATE),), (label_portion, other_portion))
    hot_pnk = g.input('hot_pnk', 'T4 PNK', K.CATALYST)
    tracer = g.input('label_atp', 'γ-labelled ATP for visualizing RNPs on the membrane', K.MOLECULAR)
    labelled = stage('label_rnp', 'Label RNA 5′ ends in the selected bead aliquot',
                     S.PHOSPHORYLATION, label_portion,
                     ((hot_pnk, R.CATALYST), (tracer, R.STRUCTURAL)))
    labelled_beads = recover('label_buffer_exchange', 'Remove the labelling supernatant',
                              labelled, 'Bead retention and replacement with LDS sample buffer',
                              'Labelled bead aliquot in sample buffer', 'Removed labelling supernatant')
    recombined = g.product('recombined_rnp', 'Recombined labelled and unlabelled bead aliquots', K.MOLECULAR)
    g.react('recombine_rnp', 'Recombine the bead aliquots for electrophoresis', S.POOL,
            ((labelled_beads, R.TEMPLATE), (other_portion, R.TEMPLATE)), (recombined,))
    gel_input = recover('gel_input_recovery', 'Recover dissociated RNPs for SDS-PAGE',
                        recombined, 'LDS reducing sample buffer, heating and magnetic clearing',
                        'RNP-bearing gel input', 'Removed beads')
    membrane = recover('select_membrane', 'Separate RNPs by SDS-PAGE and excise the selected membrane region',
                       gel_input, 'Nitrocellulose transfer and autoradiographic mask',
                       'Excised region containing selected cross-linked RNPs',
                       'Dye front and unselected gel or membrane material')
    pk = g.input('rna_release_pk', 'Proteinase K for the excised membrane region', K.CATALYST)
    digest = stage('release_membrane_rna', 'Digest protein from the selected RNPs',
                   S.DEPROTEINIZATION, membrane, ((pk, R.CATALYST),))
    urea_pk = g.input('rna_release_urea', 'Proteinase K buffer with 7 M urea', K.CONDITION)
    stepped = stage('urea_membrane_rna', 'Incubate the membrane digest with urea buffer',
                    S.THERMAL_TREATMENT, digest, ((urea_pk, R.CONDITION),))
    release_supernatant = recover(
        'collect_membrane_rna', 'Collect the RNA-bearing supernatant from the membrane',
        stepped, 'Physical transfer from the nitrocellulose piece',
        'Recovered membrane digest supernatant', 'Residual nitrocellulose and associated material')
    aqueous = recover(
        'extract_hybrid_rna', 'Transfer the aqueous RNA phase after acid phenol–chloroform extraction',
        release_supernatant, 'Acid phenol–chloroform and phase-lock tube',
        'Collected aqueous phase', 'Other extraction phases and tube residues')
    isolated = recover(
        'isolate_hybrid_rna', 'Precipitate, wash and resuspend the extracted RNA',
        aqueous, 'Linear acrylamide carrier, sodium acetate and ethanol; resuspend pellet in water',
        'Recovered RNA for primer annealing', 'Discarded precipitation and wash liquids')
    rt = g.input('high_rnase_rt_primer', 'Rt15clip order from the high-RNase library',
                 K.OLIGO, state=rt_primer(), chemical_state={'five_prime': 'P'})
    ssiii = g.input('superscript_iii', 'SuperScript III', K.CATALYST)
    dntps = g.input('rt_nucleotides', 'Source RT dNTP mix', K.MOLECULAR)
    primed = stage('anneal_rt_primer', 'INFERRED — place Rt15clip on adapter A',
                   S.HYBRIDIZATION, isolated, ((rt, R.STRUCTURAL),), state=primer_scene())
    prefix, _ = primer_contact()
    cDNA_body = Construct([*rt_primer(), Segment("Copied adapter A 5′ segment", revcomp(prefix),
                                                 inferred=True),
                           Segment('Unassigned RNA-derived cDNA', 'N',
                                   placeholder=True, inferred=True)])
    copied = Scene()
    copied.strand('cDNA', list(cDNA_body), mod5='P', mod3='OH',
                  label='INFERRED — selected cDNA if RT copies through the adapter A prefix')
    cdna = stage('reverse_transcribe', 'Reverse transcribe with annealed Rt15clip', S.REVERSE_TRANSCRIPTION,
                 primed, ((primed, R.SELF_PRIMER), (ssiii, R.CATALYST), (dntps, R.STRUCTURAL)),
                 state=copied, reason='The copied RNA sequence and cross-link-associated stop '
                                      'site remain unassigned.')
    alkali = g.input('alkali', 'NaOH for RNA hydrolysis', K.CONDITION)
    hydrolyzed = stage('hydrolyze_rna', 'Hydrolyze RNA after reverse transcription',
                       S.CHEMICAL_CONVERSION, cdna, ((alkali, R.CONDITION),), state=copied)
    neutralizer = g.input('rt_neutralizer', '1 M HEPES–NaOH', K.CONDITION)
    te = g.input('rt_neutralization_te', 'TE buffer added during neutralization', K.CONDITION)
    neutralized = stage('neutralize_cdna', 'Neutralize the hydrolysis mixture',
                        S.QUENCHING, hydrolyzed, ((neutralizer, R.CONDITION), (te, R.CONDITION)),
                        state=copied)
    pellet = recover('precipitate_cdna', 'Precipitate cDNA from the neutralized mixture', neutralized,
                     'Source ethanol precipitation', 'Recovered cDNA pellet',
                     'Nonretained precipitation fractions', state=copied)
    gel_source = 'PMC4376666 accepted manuscript, p. 12, hiCLIP cDNA recovery'
    water = g.input('cdna_gel_water', 'Water to resuspend the cDNA pellet',
                    K.CONDITION, source=gel_source)
    suspension = g.product('resuspend_cdna_for_gel_product', 'Suspended size-selection input cDNA',
                           K.MOLECULAR, state=copied)
    g.react('resuspend_cdna_for_gel', 'Resuspend the cDNA pellet in water', S.GENERIC,
            ((pellet, R.TEMPLATE), (water, R.CONDITION)), (suspension,), changes_molecule=False,
            source=gel_source)
    gel_buffer = g.input('cdna_gel_buffer', '2× Novex TBE–urea sample buffer (LC6876)',
                         K.CONDITION, source=gel_source)
    prepared_for_gel = stage(
        'denature_cdna_for_gel', 'Denature the recovered cDNA in TBE–urea sample buffer',
        S.THERMAL_TREATMENT, suspension, ((gel_buffer, R.CONDITION),), state=copied)
    gel = g.input('gel_size_selection', '6% TBE–urea gel for selection of 100–300 nt cDNA',
                  K.SELECTION, source=gel_source)
    gel_slice = g.product('selected_cdna_band', 'Excised 100–300 nt cDNA gel band',
                          K.MOLECULAR, state=copied)
    rejected = g.product('gel_reject', 'Material outside the selected gel band', K.WASTE)
    g.react('select_cdna', 'Excise the 100–300 nt cDNA band from the denaturing gel', S.SELECTION,
            ((prepared_for_gel, R.TEMPLATE), (gel, R.SELECTION)), (gel_slice, rejected))
    g.discard(rejected, 'Excluded by gel excision.')
    extracted = recover('recover_cdna_from_gel', 'Extract cDNA from the crushed gel in TE',
                        gel_slice, 'TE extraction from the gel', 'Recovered aqueous cDNA',
                        'Gel material outside the recovered cDNA extract', state=copied)
    selected = recover('precipitate_gel_cdna', 'Precipitate the cDNA recovered from the gel',
                       extracted, 'Source ethanol precipitation',
                       'Recovered size-selected single-stranded cDNA',
                       'Nonretained precipitation fractions', state=copied)
    circ = g.input('circligase', 'CircLigase II', K.CATALYST)
    circ_source = 'PMC4376666 accepted manuscript, p. 13, hiCLIP circularization and linearization'
    manganese = g.input('circularization_manganese', 'MnCl₂ cofactor added to the ligation mixture',
                        K.CONDITION, source=circ_source)
    circ_buffer = g.input('circularization_buffer', 'CircLigase buffer II and water',
                          K.CONDITION, source=circ_source)
    g.declare_reviewed_scope((manganese.id, circ_buffer.id), circ_source)
    circular = stage('circularize_cdna', 'Circularize the selected cDNA', S.CIRCULARIZATION,
                     selected, ((circ, R.CATALYST), (manganese, R.CONDITION), (circ_buffer, R.CONDITION)),
                     state=circularize_ssdna(cDNA_body, five_prime_phosphate=True),
                     geometry=CircularizationGeometry.known(
                         'single-strand intramolecular ligation',
                         statement='Methods describe CircLigase II treatment of size-selected cDNA. '
                                   'The copied terminal base and junction sequence remain open.'))
    cut_oligo = g.input('cut_oligo', 'Published Cut_oligo',
                        K.OLIGO, state=Construct([Segment('Cut_oligo', CUT_OLIGO)]))
    anneal_source = circ_source
    annealing = g.input('cut_oligo_annealing_conditions',
                        'FastDigest buffer, water and gradual cooling after heating', K.CONDITION,
                        source=anneal_source)
    annealed = stage('anneal_cut_oligo', 'Anneal the restriction-site oligo to circular cDNA',
                     S.HYBRIDIZATION, circular, ((cut_oligo, R.STRUCTURAL), (annealing, R.CONDITION)),
                     state=cut_oligo_contact())
    g.declare_reviewed_scope((annealing.id,), anneal_source)
    bamhi = g.input('bamhi', 'FastDigest BamHI FD0055', K.CATALYST,
                    source='Accepted manuscript Methods 170 and Thermo MAN0012419, FD0055 cleavage site.')
    linear = stage('linearize_cdna', 'INFERRED — reopen the selected cDNA at the designed BamHI site',
                   S.DIGESTION, annealed, ((bamhi, R.CATALYST),),
                   state=bamhi_reopened_cdna(cDNA_body),
                   reason='The derived strand assumes cleavage at the Cut_oligo-paired site. '
                          'It also displays the two companion fragments from the occupied '
                          'Cut_oligo. Other circles and physical carryover remain unresolved.')
    heat = g.input('bamhi_heat_condition', '80 °C for 10 min', K.CONDITION)
    stopped = stage('stop_bamhi', 'Heat-inactivate BamHI before ethanol precipitation',
                    S.QUENCHING, linear, ((heat,R.CONDITION),), state=linear.state)
    ethanol = g.input('linear_precipitation', 'Ethanol precipitation workup', K.SELECTION)
    prec = g.product('linear_recovered', 'Precipitated linearized cDNA pellet', K.MOLECULAR, state=linear.state)
    supernatant = g.product('linear_waste', 'Physically removed precipitation fractions', K.WASTE)
    g.react('recover_linear', 'Recover cDNA by ethanol precipitation', S.CLEANUP,
            ((stopped, R.TEMPLATE), (ethanol, R.SELECTION)), (prec, supernatant))
    g.discard(supernatant, 'Removed during source precipitation and wash.')

    pcr_source = ('Published Methods, hiCLIP (PCR amplification of cDNA library); '
                  'accepted manuscript PMC4376666 identical.')
    water = g.input('pellet_resuspension_water', '11 µL water', K.CONDITION, source=pcr_source)
    stock_cdna = g.product('resuspended_cdna', 'Linearized cDNA resuspended for PCR',
                           K.MOLECULAR, state=prec.state)
    g.react('resuspend_cdna', 'Resuspend the precipitated cDNA pellet',
            S.GENERIC, ((prec, R.TEMPLATE), (water, R.CONDITION)), (stock_cdna,),
            changes_molecule=False, source=pcr_source)
    allocation = g.product('pcr_allocation', '5 µL recovered cDNA for PCR',
                           K.MOLECULAR, state=stock_cdna.state)
    remainder = g.product('pcr_remainder', 'Remaining 6 µL cDNA stock',
                          K.MOLECULAR, state=stock_cdna.state)
    g.react('allocate_pcr', 'Allocate 5 µL from the 11 µL cDNA stock', S.SPLIT,
            ((stock_cdna, R.TEMPLATE),), (allocation, remainder),
            changes_molecule=False, source=pcr_source)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, 'The untransferred stock fate remains open.'))
    stock = g.input('solexa_mix', 'One 2.5 µL primer mix with P5Solexa and P3Solexa at 10 µM each',
                    K.MOLECULAR)
    forward = g.product('p5_solexa', 'P5Solexa contribution from the primer mix',
                        K.OLIGO, state=Construct([Segment('P5Solexa', P5_SOLEXA)]))
    reverse = g.product('p3_solexa', 'P3Solexa contribution from the same primer mix',
                        K.OLIGO, state=Construct([Segment('P3Solexa', P3_SOLEXA)]))
    g.react('solexa_components', 'Identify the two co-present primer species', S.GENERIC,
            ((stock, R.STRUCTURAL),), (forward, reverse), changes_molecule=False)
    supermix = g.input('pcr_supermix', 'AccuPrime SuperMix 1', K.MOLECULAR, source=pcr_source)
    polymerase = g.product('pcr_polymerase', 'Polymerase from the supplied SuperMix', K.CATALYST)
    nucleotides = g.product('pcr_nucleotides', 'Nucleotides from the supplied SuperMix', K.MOLECULAR)
    buffer = g.product('pcr_buffer', 'Buffer from the supplied SuperMix', K.CONDITION)
    g.react('pcr_supermix_inventory', 'Identify the co-present AccuPrime SuperMix contributions',
            S.GENERIC, ((supermix, R.TEMPLATE),), (polymerase, nucleotides, buffer),
            changes_molecule=False, source=pcr_source)
    water = g.input('pcr_water', 'Water added separately to the PCR mixture', K.CONDITION,
                    source=pcr_source)
    first, second = pcr_initial_copies(allocation.state, forward.state, reverse.state)
    indexed_reference = Scene.duplex(
        [replace(part, inferred=True) for part in second.product()],
        label='INFERRED — representative daughter duplex after successive copies')
    original = allocation.state.strands['reopened cDNA']
    indexed_reference.strand('possible original opened cDNA', original.segs,
                             label='Possible independent input cDNA remaining after PCR')
    indexed_reference.note('possible original opened cDNA',
                           'The original is distinct from the copied duplex; recovery remains unresolved.')
    library = g.product('library', 'Amplified hiCLIP library population', K.MOLECULAR,
                        state=indexed_reference, inferred=True)
    g.react('library_pcr', 'INFERRED — amplify the hiCLIP library for 24 cycles', S.PCR,
            ((allocation, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (polymerase, R.CATALYST), (nucleotides, R.NUCLEOTIDES), (buffer, R.CONDITION),
             (water, R.CONDITION)), (library,),
            geometry=StrandPCRGeometry(
                allocation.state, (PCRStrandContact(
                    'reopened cDNA', forward.id, forward.state, first.anneal_nt,
                ),),
                'P5Solexa pairs to the reordered Rt15clip region on the selected BamHI-reopened '
                'strand from the retained PCR aliquot. The P3Solexa contact is on a conditional '
                'daughter strand. The complete native populations remain unresolved.',
            ))
    deposit = 'E-MTAB-2937 study metadata, HEK293 STAU1 hiCLIP'
    later = 'Sugimoto et al. 2017, nprot.2016.188 accepted version, steps 119 and 122–124'
    g.annotate(SourceDiscrepancy(
        'high_rnase_rt_primer', 'High- and low-RNase barcode assignments',
        (SourceClaim('2015 published Methods, hiCLIP (Reverse transcription); accepted manuscript line 164',
                     'High: ordered TATT (read AATA). Low: ordered AACC (read GGTT).'),
         SourceClaim(later, 'High: read GGTT. Low: read AATA.')),
        'The graph keeps the explicit 2015 high-RNase Rt15clip order.',
        'Both sources specify the two barcode sequences, but disagree on their condition labels.',
        'Native assignment of the condition to the deposited read bins remains unresolved.',
    ))
    run_source = ('2015 published Methods, PCR amplification and High-throughput DNA sequencing; '
                  'accepted manuscript lines 174 and 206')
    recovered = g.product('hiclip_ready_for_submission', 'Native hiCLIP library prepared for submission',
                          K.LIBRARY, state=library.state, inferred=True)
    g.react('hiclip_post_pcr_handoff', 'Unresolved — post-PCR handling before hiCLIP sequencing',
            S.MAGIC, ((library, R.TEMPLATE),), (recovered,), source=run_source,
            reason='The manuscript gives amplification and sequencing settings. The analytical gel '
                   'allocation and AMPure recovery in the expanded 2017 protocol steps 111–113 '
                   'describe that separate version. Native handling and population recovery remain open.')
    g.declare_reviewed_scope(('hiclip_post_pcr_handoff',), run_source + '; bounded handoff only')
    g.annotate(SourceDiscrepancy(
        recovered.id, 'Instrument metadata for the hiCLIP readout differs',
        (SourceClaim('2015 published Methods, High-throughput DNA sequencing',
                     'MiSeq with reagent kit v2 MS-102-2002, run for 196 cycles.'),
         SourceClaim('ENA ERX562029, linked to the LUs27 library',
                     'Illumina HiSeq 2500; SINGLE layout.')),
        'Keep the reported single-read layout and the manuscript’s 196-cycle setting.',
        'The manuscript gives a hiCLIP-specific setting. The conflicting archive assignment is also sample-specific.',
        'The exact instrument assignment for the selected accession remains open.',
    ))
    run = g.input('hiclip_single_read', 'Reported hiCLIP single-read sequencing program',
                  K.CONDITION, source=run_source)
    submitted = g.product('hiclip_submitted_library', 'Selected hiCLIP sequencing submission',
                          K.LIBRARY, state=recovered.state, inferred=True)
    g.react('submit_hiclip_library', 'Submit the hiCLIP library for single-read acquisition',
            S.GENERIC, ((recovered, R.TEMPLATE), (run, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((run.id, 'submit_hiclip_library', submitted.id), run_source)
    reference = Construct(submitted.state.strands['top'].segs,
                          name='Selected daughter duplex retained at submission')
    # Standard vendor chemistry (user decision 2026-12-20): P5Solexa carries the full
    # TruSeq Read 1 primer site, so the MiSeq v2 kit's standard Read 1 primer is
    # drawn as inferred; no study-specific sequencing primer is reported.
    read1 = sp.TRUSEQ['R1']
    if sp.locate(reference, read1, n=9, min_anneal=len(read1.seq)) is None:
        raise ValueError('Illumina Read 1 no longer pairs with the selected daughter duplex')
    g.sequence(submitted, SequencingPlan(
        library=reference, primers=(read1,),
        acquired_roles=('Read 1',), read_lengths={'Read 1': 196},
        read_uses={'Read 1': 'extract_then_include'},
        deposited_reads=(DepositedReadLayout(
            'ERR605257', (('Read 1', 196),), 'https://www.ncbi.nlm.nih.gov/sra/ERR605257'),),
        limitation='The ArrayExpress sample table links the deposited HEK293 hiCLIP library '
                   'hiCLIP_STAU1_LUs27 to ERX562029/ERR605257 and records a single-read layout. '
                   'In High-throughput DNA sequencing, the published Methods report 196 cycles on '
                   'MiSeq with reagent kit v2 MS-102-2002. Illumina guide 15034097 Rev. A identifies '
                   'this as the 300-cycle cartridge. The 196 cycles are the published setting. '
                   'Its separate 50-cycle HiSeq statement '
                   'covers ribosome profiling and mRNA-seq. The archive identifies the '
                   'LUs27 run as HiSeq 2500 and reports one 196-base read per spot. '
                   'The standard Read 1 primer is inferred from the P5Solexa sequence and the '
                   'named MiSeq kit. No index read is reported; samples are separated by the '
                   'inline barcode. The instrument assignment for that accession remains open.'))
    g.declare_reviewed_scope(('p5_solexa', 'p3_solexa'), deposit + ' corroborates both complete PCR primer orders')
    g.declare_reviewed_scope((
        'captured_duplex', 'first_pnk', 'first_dephosphorylation', 'first_repair_wash',
        'first_repair_cleanup', 'adapter_a', 'adapter_b', 'truncated_ligase', 'first_ligation',
        'washed_first_wash', 'pnk', 'pnk_deblock', 'washed_pnk_wash', 'ligase1',
        'second_ligation', 'washed_hybrid_wash', 'urea_denaturant', 'denature_rnp',
        'urea_release_reagent', 'urea_release', 'urea_diluent', 'dilute_urea',
        'clear_original_beads_reagent', 'clear_original_beads',
        'stringent_ip_reagent', 'stringent_ip', 'allocate_label', 'hot_pnk', 'label_atp',
        'label_rnp', 'label_buffer_exchange_reagent', 'label_buffer_exchange', 'recombine_rnp',
        'gel_input_recovery_reagent', 'gel_input_recovery', 'select_membrane_reagent', 'select_membrane',
        'rna_release_pk', 'release_membrane_rna', 'rna_release_urea', 'urea_membrane_rna',
        'collect_membrane_rna_reagent', 'collect_membrane_rna',
        'extract_hybrid_rna_reagent', 'extract_hybrid_rna',
        'isolate_hybrid_rna_reagent', 'isolate_hybrid_rna',
        'high_rnase_rt_primer',
        'superscript_iii', 'rt_nucleotides', 'anneal_rt_primer', 'reverse_transcribe', 'alkali', 'hydrolyze_rna',
        'rt_neutralizer', 'rt_neutralization_te', 'neutralize_cdna', 'precipitate_cdna_reagent', 'precipitate_cdna',
        'cdna_gel_water', 'resuspend_cdna_for_gel', 'cdna_gel_buffer',
        'denature_cdna_for_gel', 'gel_size_selection', 'select_cdna',
        'recover_cdna_from_gel_reagent', 'recover_cdna_from_gel',
        'precipitate_gel_cdna_reagent', 'precipitate_gel_cdna', 'circligase', 'circularize_cdna', 'cut_oligo',
        'anneal_cut_oligo', 'bamhi', 'linearize_cdna', 'bamhi_heat_condition', 'stop_bamhi', 'linear_precipitation', 'recover_linear', 'pellet_resuspension_water', 'resuspend_cdna', 'allocate_pcr',
        'solexa_mix', 'solexa_components', 'pcr_supermix', 'pcr_supermix_inventory',
        'pcr_water', 'library_pcr', 'library',
    ), SOURCE)
    g.add_source_item(SourceItem(
        'unreviewed_final_vor', 'Final published hiCLIP Methods and local library geometry',
        'Reviewed 2026-12-20 from the user-supplied Nature version of record '
        '(user_hiclip_nature14280.pdf; Methods hiCLIP sections, High-throughput DNA sequencing, '
        'read pre-processing; Extended Data Fig. 1a). Adaptors A and B, Rt15clip, Cut_oligo, '
        'P5Solexa and P3Solexa, the 100–300 nt gel window, CircLigase II, BamHI reopening, '
        'the 5 µL of 11 µL PCR allocation, 24 cycles and MiSeq v2 196 cycles match the '
        'accepted manuscript. Extended Data Fig. 1a step 6 refers to the iCLIP design of '
        'König et al. 2010 (reviewed); the hiCLIP Methods specify their own oligos. P5Solexa '
        'pairs to the reopened strand and P3Solexa to its copy; P5Solexa carries the standard '
        'Read 1 site, so Read 1 is the inferred standard MiSeq primer. The published '
        'read-processing section places the experimental barcode at positions 3–6 and '
        'random barcodes at 1–2 and 7–9, consistent with that start.'))
    g.cover_source_item(SourceCoverage('unreviewed_final_vor', 'modelled', 'hiclip_submitted_library'))
    return g

def render_page():
    from page import head, info
    from protocol_views import SequencingReadout, render_annotations

    graph = protocol_graph()
    complete = not graph.publication_problems()
    _, second = pcr_initial_copies(graph.materials['pcr_allocation'].state,
                                      graph.materials['p5_solexa'].state,
                                      graph.materials['p3_solexa'].state)
    start = graph.materials['bound_duplex']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, note in (
        ('attached', 'Attach adapters A and B to the RNA arms',
         'Follow the selected duplex with one copy of each adapter.'),
        ('hybrid_rna', 'Join the arms across Adapter B',
         'Adapter B becomes the internal boundary separating the two RNA arms.'),
        ('hydrolyze_rna_product', 'Copy the bridged RNA and remove its template',
         'The cDNA contains both arms and the RT primer’s inline identifiers.'),
        ('circularize_cdna_product', 'Circularize the selected cDNA',
         'The cDNA ends join before the library is reopened at the restriction site.'),
        ('linearize_cdna_product', 'Reopen the cDNA at the BamHI site',
         'The linear copy retains the former circle junction.'),
        ('hiclip_submitted_library', 'Amplify the reopened cDNA for sequencing',
         'P5Solexa and P3Solexa add the flow-cell ends. The library retains both arms '
         'and their internal Adapter B boundary.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=note)
    marker = ' data-protocol-complete="true"' if complete else ''
    return '\n'.join((
        head(TITLE), f'<main class="wrap"{marker}><h1>{TITLE}</h1>',
        '<p><a href="01_hiclip.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info('The selected library links RNA arms recovered with STAU1 in HEK293 cells. '
             'The sequences come from the published Methods; the Read 1 primer is the '
             'standard Illumina primer, inferred from P5Solexa and the named MiSeq kit.'),
        '<h2>From the RNA duplex to the sequencing library</h2>',
        workflow_panel(retained),
        '<details><summary>Full RNA processing, circularization and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'hiclip_submitted_library')),
        '</details>',
        SequencingReadout(
            'hiclip_submitted_library',
            caption='INFERRED — final hiCLIP library with the standard Read 1 primer',
            after_html=(
                '<p>Read 1 begins with two random bases, the four-base experimental barcode '
                'and three more random bases. It then reads the left RNA arm, Adapter B and '
                'the right arm. A hybrid read has one Adapter B and at least 17 nucleotides '
                'on each arm after trimming; the arms are mapped independently.</p>'
                '<p>The 2015 article and the 2017 protocol assign the high- and low-RNase '
                'barcodes differently. The molecular view follows the 2015 primer order. '
                'The condition identity of the deposited read bins remains unresolved.</p>'),
        ).render(graph),
        '<details><summary>PCR primer contact on the first copy</summary>',
        panel(second.rows(), caption='INFERRED — P3Solexa contact on the first copy'),
        '</details>',
        render_annotations(graph, AnnotationSlot.INTRO),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a=Adapter('A').adenylate().attach_to_rna3();b=Adapter('B').adenylate().attach_to_rna3()
    p=SelectedBridge('ACGU','UGCA',a,b)
    try:p.ligate();bad=False
    except ValueError:bad=True
    c('blockedB cannot bridge beforePNK',bad,True)
    q=p.pnk().ligate();c('bridge preserves both arms and full adapter nucleotide inventory',q.ordered_bases,'ACGU'+B_RNA+'UGCA'+A_RNA+'C')
    c('PNK removesB phosphate without converting terminalddC toOH',(q.a.terminal_nucleotide.oh3,q.b.block3),(False,'ligated'))
    primer_scene();c('RT3′binding occurs insideA body, before terminalddC',revcomp(RT_BODY[-9:]) in A_RNA.replace('U','T'),True)
    parts=[s.feature for s in rt_primer() if s.feature and s.feature.role=='umi'];c('compositeUMI uses unique partIDs and shared group',(len({x.id for x in parts}),len({x.group for x in parts})),(2,1))
    original=Source(sources_root()/'hiclip__10.1038+nature14280'/'nature14280_PMC4376666.xml.txt','accepted-manuscript Methods104/164')
    if have(c,original,label='source oligos'):
        text=''.join(original.path.read_text().split())
        written='/5Phos/'+''.join('r'+x for x in A_RNA)+'/3ddC/'
        c('sourceA body and terminalddC transcribed',written in text,True)
        c('sourceB terminalphosphate transcribed','/5Phos/'+''.join('r'+x for x in B_RNA)+'/3Phos/' in text,True)
        c('sourceRT sample/UMI/body transcribed','/5Phos/NNTATTNNN'+RT_BODY in text,True)
        for sequence in (CUT_OLIGO, P5_SOLEXA, P3_SOLEXA):
            c('Downstream oligo matches the source ordering', sequence in text, True)
    graph = protocol_graph()
    reopened = graph.materials['pcr_allocation'].state.strands['reopened cDNA'].segs
    c('BamHI-reopened PCR allocation retains the former circular junction',
      tuple(part.name for part in reopened[1:6]),
      ("Copied adapter A 5′ segment", 'Unassigned RNA-derived cDNA', 'UMI part1',
       'sample barcode', 'UMI part2'))
    c('Published Methods review leaves no publication hold', graph.publication_problems(), [])
    vor = Source(sources_root()/'hiclip__10.1038+nature14280'/'user_hiclip_nature14280.pdf.txt',
                 'published Nature Methods, hiCLIP sections')
    if have(c, vor, label='published oligos'):
        text = ''.join(vor.path.read_text().split())
        for name, sequence in (('adapter A', '/5Phos/'+''.join('r'+x for x in A_RNA)+'/3ddC/'),
                               ('adapter B', '/5Phos/'+''.join('r'+x for x in B_RNA)+'/3Phos/'),
                               ('Rt15clip', '/5Phos/NNTATTNNN'+RT_BODY), ('Cut_oligo', CUT_OLIGO),
                               ('P5Solexa', P5_SOLEXA), ('P3Solexa', P3_SOLEXA)):
            c('Published Methods print ' + name, sequence in text, True)
    c.report()
if __name__=='__main__':selftest()
