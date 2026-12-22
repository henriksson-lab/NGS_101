"""Source-qualified irCLIP adapter preparation and single-strand ligation."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import Construct, Segment, Scene, complement_segments, feature, revcomp, panel, protocol_graph_panels
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import ProtocolGraph, MaterialKind, InputRole, StepKind, Terminal, Disposition, SourceDiscrepancy, SourceClaim, DetailView, Highlight
from illumina import PE_PCR_PRIMER_2
from circular import CircularizationGeometry
from pcr import PCRGeometry, PCRPrimer, PrimerExtension
from protocol_model import Drawing
from protocol_views import SequencingReadout, SourceRead, assemble_page
from page import head,info
from protocol_graph import DepositedReadLayout, SequencingPlan, AnnotationSlot
import seqprimers as sp
from spacer_backbone import DNA, VariableDNA, C18, Backbone, StopHypothesis, bind_suffix, extend_to_linker
SOURCE=('Zarnegar et al. 2016, doi:10.1038/nmeth.3840, published Online Methods '
        'adapter construction and RNA-to-library preparation; PMC5477425 manuscript comparison')
ARM='AGATCGGAAGAGCGGTTCAG'
ADAPTER_WRITTEN='5′-OH-AGATCGGAAGAGCGGTTCAGAAAAAAAAAAAA/iAzideN/AAAAAAAAAAAA/3Bio/-3′'
RT_WRITTEN='/5phos/WWWNNNATCACGNNNNNTACCCTTCGCTTCACACACAAG/iSp18/GGATCC/iSp18/TACTGAACCGC'
P3SHORT='CTGAACCGCTCTTCCGATCT'
P3TALL='GCATTCCTGCTGAACCGCTCTTCCGATCT'
P6TALL='TTTCCCCTTGTGTGTGAAGCGAAGGGTA'
P3SOLEXA=PE_PCR_PRIMER_2
P6SOLEXA='AATGATACGGCGACCACCGAGATCTACACTCTTTCCCCTTGTGTGTGAAGCGAAGGGTA'
P6SEQUENCING='CACTCTTTCCCCTTGTGTGTGAAGCGAAGGGTA'
BOUNDARY = ("The candidate linear PCR1 product follows one inferred C18 stop. "
            "The complete PCR2 construct derives from its exact primer contacts. "
            "Other spacer behavior and PCR product classes remain open.")
VOR = "https://static1.squarespace.com/static/545670d1e4b00fca3d64d933/t/573503fd40261dc8813e85e4/1463092226169/irCLIP.pdf"
READ1 = sp.custom("Read 1", "Printed custom P6 sequencing primer", P6SEQUENCING,
                  "Zarnegar et al. 2016, Online Methods, irCLIP library oligonucleotide sequences")
FINAL_CAPTION = "Inferred P6/P3-ended barcode1 library from the C18-stop model"
DEPOSITED_READS = tuple(
    DepositedReadLayout(run, (("Read 1", 76),),
        f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id={run}&rettype=full&retmode=xml")
    for run in ("SRR3199719", "SRR3199720")
)


def rt_primer_backbone():
    """Manuscript barcode1 oligo, with actual non-nucleotide linker nodes."""
    def umi(part):
        return feature('irclip_degenerate_identifier_'+part.lower(),'umi','degenerate',
                       group='irclip_degenerate_identifier',part=part,
                       note='Composite WWWNNN…NNNNN; molecular identifier role inferred from degenerate synthesis and duplicate handling, not printed as UMI.')
    return Backbone((
        DNA('degenerate W3','WWW',umi('W3')),
        DNA('random N3','NNN',umi('N3')),
        DNA('inline barcode1','ATCACG',feature('irclip_sample','sample_index','fixed')),
        DNA('random N5','NNNNN',umi('N5')),
        DNA('P6 handle','TACCCTTCGCTTCACACACAAG'),
        C18('first C18'), DNA('inter-linker BamHI motif','GGATCC'), C18('second C18'),
        DNA('RT tail','TACTGAACCGC'),
    ))


def linear_cdna_backbone():
    """Conditional exact adapter-arm copying, with unassigned captured RNA sequence.

    The longest exact terminal suffix of the printed RT tail pairs the specified
    adapter arm. No binding-affinity/yield claim follows from that sequence match.
    """
    primer=rt_primer_backbone()
    adapter_arm=Backbone((DNA('adapter arm',ARM),),five_prime='OH')
    landing=bind_suffix(adapter_arm,primer.nodes[-1].sequence,block_name='adapter arm')
    upstream_copy=revcomp(ARM[:landing.start])
    return Backbone((*primer.nodes,DNA('copied adapter arm',upstream_copy),
                     VariableDNA('captured RNA cDNA','captured RNA',True)),inferred=True)


def conditional_first_extension(circle=None):
    circle=linear_cdna_backbone().close() if circle is None else circle
    landing=bind_suffix(circle,P6TALL,block_name='P6 handle')
    return extend_to_linker(circle,landing,hypothesis=StopHypothesis(
        frozenset({'/iSp18/'}),
        'INFERRED mechanism: Phusion extension stops before a C18 linker. The inspected '
        'accepted manuscript says the two spacers enable linear PCR products from a '
        'circular cDNA; it does not specify these exact traversal/stop coordinates.'))


def conditional_pcr1_landings(circle, extension):
    """Show local matches without flattening the circle's C18 nodes."""
    adapter_copy, rt_tail_copy = extension.product.nodes[-2:]
    copied_tract = Backbone((DNA('copied adapter-side tract',
                                 adapter_copy.sequence + rt_tail_copy.sequence),))
    landings = (
        ('P6tall', circle, 'P6 handle', P6TALL),
        ('P3tall', copied_tract, 'copied adapter-side tract', P3TALL),
    )
    for name, template, block, primer in landings:
        scene = Scene()
        hit = bind_suffix(template, primer, block_name=block)
        paired = template.nodes[hit.node_index].sequence[hit.start:hit.end]
        footprint = len(paired)
        site = name + ' site'
        tail = name + ' 5′ tail'
        scene.strand(site, [Segment('matching interval', paired, inferred=True)],
                     label='INFERRED ' + block + ' window')
        scene.anneal(name, [Segment(tail, primer[:-footprint]),
                            Segment('paired 3′ suffix', primer[-footprint:])],
                     to=site, pair=('paired 3′ suffix', 'matching interval'),
                     unpaired=(tail,), label=name)
        yield scene


def _extend_copy(strand, primer, footprint):
    return PrimerExtension(strand, primer, footprint, BOUNDARY).product()


def conditional_pcr1_product(extension, p3, p6):
    # Only the linker-free extension can enter an ordinary DNA copy calculation.
    if any(isinstance(node, C18) for node in extension.product.nodes):
        raise ValueError("A spacer-bearing backbone cannot be treated as ordinary DNA")
    template = Construct(tuple(
        Segment("Captured RNA sequence", "XXXX", placeholder=True, inferred=True,
                note="Representative interval; source insert length and bases are unassigned.")
        if isinstance(node, VariableDNA) else
        Segment(node.name, node.sequence, feature=node.feature,
                placeholder=bool(set(node.sequence) - set("ACGT")), inferred=True)
        for node in extension.product.nodes
    ), name="Inferred founding P6tall copy")
    terminal = Backbone((DNA("copied adapter-side tract",
                             "".join(node.sequence for node in extension.product.nodes[-2:])),))
    landing = bind_suffix(terminal, p3.top(), block_name="copied adapter-side tract")
    opposite = _extend_copy(template, p3, landing.end - landing.start)
    top = _extend_copy(opposite, p6, len(p6))
    if Construct(complement_segments(list(top))).top().upper() != opposite.top().upper():
        raise ValueError("Conditional PCR1 strands must complement each other")
    return Construct(list(top), name="Inferred linear PCR1 product under the C18-stop model")


def conditional_pcr2_product(template, p3, p6):
    opposite = _extend_copy(template, p3, len(P3TALL))
    sense = _extend_copy(opposite, p6, len(P6TALL))
    full_opposite = _extend_copy(sense, p3, len(p3))
    if Construct(complement_segments(list(sense))).top().upper() != full_opposite.top().upper():
        raise ValueError("Conditional PCR2 strands must complement each other")
    labels = ("P6solexa", "N5 copy", "Barcode1 complement", "N3 copy",
              "W3 copy", "Captured RNA sequence", "P3solexa complement")
    return Construct(tuple(replace(part, name=label)
                           for part, label in zip(sense, labels, strict=True)),
                     name="Inferred barcode1 irCLIP final duplex")


@dataclass(frozen=True)
class SpacerMixture:
    backbone: Backbone
    other_material: tuple[str,...]


@dataclass(frozen=True)
class Adapter:
    five_prime: str='OH'
    internal: str='azide'
    three_prime: str='biotin'
    def __post_init__(self):
        if self.five_prime not in {'OH','phosphate','App'} or self.internal not in {'azide','IR800CW conjugate'}:
            raise ValueError('unsupported source adapter state')
        if self.three_prime != 'biotin':
            raise ValueError('source 3-prime biotin must be retained')
    def phosphorylate(self):
        if self.five_prime!='OH': raise ValueError('OptiKinase substrate must have 5-prime OH')
        return replace(self,five_prime='phosphate')
    def adenylate(self):
        if self.five_prime!='phosphate': raise ValueError('adenylation requires phosphate')
        return replace(self,five_prime='App')
    def click(self):
        if self.internal!='azide': raise ValueError('azide conjugation requires unreacted azide')
        return replace(self,internal='IR800CW conjugate')
    def scene(self, *, ligated=False, rna_fragment=None):
        if ligated and (self.five_prime != 'App' or self.internal != 'IR800CW conjugate'):
            raise ValueError('the irCLIP RNA ligation uses the activated dye-conjugated adapter')
        sc = Scene()
        arm = Segment('L3 DNA arm', ARM)
        first_tract = [arm, Segment('A12 upstream', 'A' * 12)]
        if ligated:
            insert = rna_fragment if rna_fragment is not None else Segment(
                'crosslinked RNA fragment', '[variable RNA]', placeholder=True)
            sc.strand('adapter', [insert, *first_tract],
                      label='RNA 3′ end joined to irCLIP adapter 5′ end')
            sc.junction('adapter', insert.name, arm.name, 'sealed RNA–DNA junction')
        else:
            sc.strand('adapter', first_tract,
                      label='irCLIP adapter; first nucleotide tract', mod5=self.five_prime)
            sc.ligation_end('adapter', arm.name, kind='single-strand', polarity='5-prime',
                            owner='adapter')
        sc.strand('adapter_after_site', [Segment('A12 downstream', 'A' * 12)],
                  label='same covalent adapter; tract after internal ' + self.internal,
                  mod3=self.three_prime)
        sc.note('adapter', 'The two DNA tracts belong to one covalent adapter linked through '
                '/iAzideN/ chemistry (' + self.internal + '). The source calls this site position 32.')
        return sc

def protocol_graph():
    g=ProtocolGraph('irCLIP — adapter activation and RNA ligation',authority=SOURCE,
                    representation='published_instance')
    K,R,S=MaterialKind,InputRole,StepKind
    def select(i,x,label,kind=None,disposition=Disposition.UNRESOLVED):
        y=g.product(i+'_selected',label,kind or x.kind,state=x.state,chemical_state=x.chemical_state)
        rest=g.product(i+'_remaining','Other source stock fraction; quantity/future use unassembled',x.kind,state=x.state,chemical_state=x.chemical_state)
        g.react(i,label,S.SPLIT,((x,R.TEMPLATE),),(y,rest));g.mark_terminal(Terminal(rest.id,disposition,'Untransferred actual stock; not automatically discarded.'))
        return y
    def clean(i,x,label,carrier=None):
        c=g.input(i+'_conditions',label,K.CONDITION)
        y=g.product(i+'_retained','Retained '+label,x.kind,state=x.state,chemical_state=x.chemical_state)
        w=g.product(i+'_removed','Physical separation reject; composition unassigned',K.WASTE)
        ports=[(x,R.TEMPLATE),(c,R.CONDITION)]
        if carrier:ports.append((carrier,R.STRUCTURAL))
        g.react(i,label,S.CLEANUP,ports,(y,w))
        g.discard(w,'Source physical fractionation only; no quantitative recovery guarantee.')
        return y
    def qc(i,x,label):
        q=g.product(i+'_qc',label,K.QC,state=x.state)
        rest=g.product(i+'_remaining','Remaining source stock after measured aliquot',x.kind,state=x.state,chemical_state=x.chemical_state)
        g.react(i,label,S.SPLIT,((x,R.TEMPLATE),),(q,rest));g.mark_terminal(Terminal(q.id,Disposition.QC,'Actual source measurement aliquot; not a sequencing contribution.'))
        return rest
    state=Adapter()
    stock=g.input('adapter_oh','Source20nmol substrate '+ADAPTER_WRITTEN,MaterialKind.ADAPTER,state=tuple(state.scene().rows()),chemical_state=state)
    prior=stock
    for ident,label,enzyme,op,kind in (
        ('phosphorylate','OptiKinase + ATP (37 °C, 1 h)','OptiKinase',Adapter.phosphorylate,StepKind.PHOSPHORYLATION),
        ('adenylate','Mth RNA ligase + ATP (65 °C, 2 h)','Mth RNA ligase',Adapter.adenylate,StepKind.CHEMICAL_CONVERSION),
        ('click','IR800CW–DBCO conjugation (Methods:37 °C, 2 h; FigS1a:1 h)','Source20µl10mMIR800CW–DBCO',Adapter.click,StepKind.CHEMICAL_CONVERSION)):
        reagent_kind=MaterialKind.MOLECULAR if ident=='click' else MaterialKind.CATALYST
        reagent=g.input(ident+'_reagent',enzyme,reagent_kind)
        role=InputRole.STRUCTURAL if ident=='click' else InputRole.CATALYST
        state=op(state)
        product=g.product(ident+'_adapter',label,MaterialKind.ADAPTER,state=tuple(state.scene().rows()),chemical_state=state)
        ports=[(prior,R.TEMPLATE),(reagent,role)]
        if ident=='click':
            click_condition=g.input('click_conditions','Published Online Methods: PBS, 37 °C, 2 h; Figure S1a: 1 h',K.CONDITION)
            ports.append((click_condition,R.CONDITION))
        if ident!='click':
            atp=g.input(ident+'_atp',('Source1mMATP in0.2ml phosphorylation' if ident=='phosphorylate' else 'Source75µl1mMATP added for adenylation'),K.MOLECULAR)
            ports.append((atp,R.STRUCTURAL))
        g.react(ident,label,kind,ports,(product,))
        prior=product
        if ident=='phosphorylate':prior=clean('phospho_precipitation',prior,'Entire source phosphorylated stock acetate/ethanol recovery;0.5mlwater')
        elif ident=='adenylate':
            prior=select('preadapter_half',prior,'Source half of the preadenylated reaction (published 0.37 mL); other half retained')
            prior=clean('preadapter_precipitation',prior,'Source half-reaction acetate/ethanol recovery;0.18mlPBS')
        else:
            pni = g.input('adapter_pni', '4.8 mL PNI binding buffer', K.CONDITION)
            diluted = g.product('adapter_diluted', 'Click mixture diluted with PNI', K.ADAPTER,
                                state=prior.state, chemical_state=prior.chemical_state)
            g.react('adapter_dilution', 'Mix the 200 µL click reaction with PNI', S.GENERIC,
                    ((prior, R.TEMPLATE), (pni, R.CONDITION)), (diluted,), changes_molecule=False)
            portions = tuple(
                g.product(key, label, K.ADAPTER, state=prior.state, chemical_state=prior.chemical_state)
                for key, label in (
                    ('adapter_column_one', 'One 250 µL column allocation'),
                    ('adapter_column_peers', 'Nineteen separate 250 µL column allocations'),
                )
            )
            g.react('adapter_column_split', 'Distribute across 20 columns', S.SPLIT,
                    ((diluted, R.TEMPLATE),), portions, changes_molecule=False)
            eluates = tuple(
                clean(key, portion, 'Bind separately, wash with 80% ethanol and elute each '
                      'column in 50 µL water')
                for key, portion in zip(('adapter_columns', 'peer_adapter_columns'), portions)
            )
            pooled = g.product('adapter_pooled', 'Combined adapter column eluates', K.ADAPTER,
                               state=prior.state, chemical_state=prior.chemical_state)
            g.react('adapter_elution_pool', 'Pool all 20 adapter column eluates', S.POOL,
                    tuple((eluate, R.TEMPLATE) for eluate in eluates), (pooled,),
                    changes_molecule=False)
            prior = pooled
    prior=select('adapter_ligation_aliquot',prior,'Source1pmol prepared adapter selected for ligation; parent working stock retained')
    native_rna = Scene()
    fragment = Segment('crosslinked RNA fragment', '[variable RNA]', placeholder=True)
    native_rna.strand('RNA acceptor', [fragment], mod3='OH', label='Recovered native RNA fragment')
    native_rna.ligation_end('RNA acceptor', fragment.name, kind='single-strand',
                            polarity='3-prime', owner='substrate')
    rna=g.input('rna_3oh','RNase-A/1-treated and PNK-dephosphorylated crosslinked RNA on beads',
                MaterialKind.MOLECULAR,primary=True,state=native_rna)
    ligase=g.input('t4_rnl1','T4 RNA ligase 1',MaterialKind.CATALYST)
    actual_adapter = prior.chemical_state
    joined=g.product('ligated_rna','RNA–adapter junction with internal IR800CW and 3-prime biotin retained',
                     MaterialKind.MOLECULAR,state=actual_adapter.scene(ligated=True, rna_fragment=fragment))
    g.react('ligate','Link the activated adapter to the RNA 3′ end',
            StepKind.LIGATION,((rna,InputRole.TEMPLATE),(prior,InputRole.STRUCTURAL),
                               (ligase,InputRole.CATALYST)),(joined,),
            geometry=AdapterLigationGeometry.known('single-strand',rna.state,actual_adapter.scene(),
                         statement='Online Methods55 and63: activated adapter 5-prime end ligates RNA 3-prime OH.'))
    removal_source = "Zarnegar et al. 2016, Online Methods, PMC5477425 line 63"
    removal = g.input("post_ligation_magnet","Magnetic separation after the ligation",
                      K.SELECTION,source=removal_source)
    bead_rna = g.product("ligated_bead_rna","Bead-retained RNA–adapter complexes for gel workup",
                         K.MOLECULAR,state=joined.state)
    separated_ligation = g.product("removed_ligation_solution","Removed ligation solution",K.WASTE)
    g.react("remove_ligation_solution","Remove the soluble ligation reaction and retain the beads",
            S.CLEANUP,((joined,R.TEMPLATE),(removal,R.SELECTION)),
            (bead_rna,separated_ligation),changes_molecule=False,source=removal_source)
    g.discard(separated_ligation,"The bead-associated material continues to gel workup.")
    g.declare_reviewed_scope((removal.id,"remove_ligation_solution"),removal_source)
    pk=g.input('proteinase_k','proteinase K / SDS recovery',MaterialKind.CATALYST)
    recovered=g.product('recovered_rna','gel/membrane-recovered peptide-bearing RNA–adapter',MaterialKind.MOLECULAR,state=bead_rna.state)
    g.react('recover_rna','SDS-PAGE/nitrocellulose and proteinase K recovery/extraction',
            StepKind.DEPROTEINIZATION,((bead_rna,InputRole.TEMPLATE),(pk,InputRole.CATALYST)),(recovered,))
    recovered=qc('proteinase_qc',recovered,'Source1µlproteinase reaction dot-blot check')
    recovered=clean('rna_extraction',recovered,'Phenol/phase-lock plus two actual chloroform extractions; aqueous phase retained')
    lpa=g.input('linear_polyacrylamide','Source3µllinearpolyacrylamide carrier',K.MOLECULAR)
    recovered=clean('rna_precipitation',recovered,'NaCl/ethanol precipitation and75percent wash;15µlresuspension',lpa)
    recovered=qc('rna_recovery_qc',recovered,'Source1µlof15µlRNA dot blot')
    recovered=select('rna_rt_aliquot',recovered,'Allocate the recovered adapter-bearing RNA for reverse transcription')
    primer=rt_primer_backbone()
    primer_input=g.input('rt_primer','manuscript barcode1 RT primer: phosphorylated DNA with two C18 links',
                         MaterialKind.OLIGO,state=tuple(primer.rows()),chemical_state=primer)
    annealed=g.product('annealed_rna','Same-tube RNA template component after70C10min/4C',K.MOLECULAR)
    retained=g.product('retained_rt_primer','Retained same-tube RTprimer component, not new dose',K.OLIGO,state=primer_input.state,chemical_state=primer)
    g.react('anneal_rt','Source RNA and primer annealed before RT enzyme',S.HYBRIDIZATION,((recovered,R.TEMPLATE),(primer_input,R.STRUCTURAL)),(annealed,retained))
    tgirt=g.input('tgirt','Source0.2µlTGIRT-III plus sourcebuffer;roomtemperature30min before dNTP addition',MaterialKind.CATALYST)
    nts=g.input('rt_nucleotides','Source1µl25mMdNTP added after enzyme preincubation;60C2h',K.MOLECULAR)
    preincubated=g.product('preincubated_rna','Same-tube template component after sourceRTenzyme/buffer incubation',K.MOLECULAR)
    primer_carried=g.product('preincubated_primer','Retained primer component after enzyme incubation',K.OLIGO,state=retained.state,chemical_state=retained.chemical_state)
    enzyme_carried=g.product('retained_tgirt','Retained same-tube TGIRT component, not fresh added enzyme',K.CATALYST)
    g.react('rt_preincubation','Source adds TGIRT/buffer; roomtemperature30min before dNTP addition',S.HYBRIDIZATION,((annealed,R.TEMPLATE),(retained,R.STRUCTURAL),(tgirt,R.CATALYST)),(preincubated,primer_carried,enzyme_carried))
    linear=linear_cdna_backbone()
    hybrid=g.product('rt_hybrid','INFERRED adapter-arm landing; RNA–cDNA hybrid with spacer-bearing cDNA',
                     MaterialKind.MOLECULAR,state=tuple(linear.rows()),
                     chemical_state=SpacerMixture(linear,('RNA template with biotin adapter retained',)),inferred=True)
    g.react('reverse_transcribe','Copy the tagged RNA with TGIRT-III',
            StepKind.REVERSE_TRANSCRIPTION,((preincubated,InputRole.TEMPLATE),(primer_carried,InputRole.STRUCTURAL),(nts,InputRole.STRUCTURAL),
                                           (enzyme_carried,InputRole.CATALYST)),(hybrid,))
    beads=g.input('streptavidin','MyOne Streptavidin C1 Dynabeads',MaterialKind.SELECTION)
    captured=g.product('captured_hybrid','biotin-mediated captured RNA–cDNA hybrid',MaterialKind.MOLECULAR,
                       chemical_state=hybrid.chemical_state,state=hybrid.state,inferred=True)
    flowthrough=g.product('capture_flowthrough','unretained material and bead washes',MaterialKind.WASTE)
    g.react('capture_hybrid','Streptavidin capture and washes',StepKind.AFFINITY_CAPTURE,
            ((hybrid,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(captured,flowthrough))
    g.discard(flowthrough,'Physical capture flow-through and washes; no exact composition assigned')
    p3=g.input('p3short','P3short cDNA elution oligo',MaterialKind.OLIGO,
               state=Construct([Segment('P3short',P3SHORT)]))
    heat=g.input('heat_manganese','P3short/MnCl2 heating and cooling',MaterialKind.CONDITION)
    elution_companions = Scene()
    elution_companions.strand("P3short", list(p3.state), label="Elution oligo; occupancy unassigned")
    elution_companions.strand("RNA-derived material", [
        Segment("RNA degradation products and possible residual template", "[RNA products]",
                placeholder=True),
    ])
    elution_companions.note("RNA-derived material",
                            "The source heats the resuspended streptavidin beads with the RNA–cDNA material.")
    eluate=g.product('cdna_eluate','INFERRED cDNA backbone in RNA-degradation/elution mixture',MaterialKind.MOLECULAR,
                     chemical_state=SpacerMixture(linear,('RNA degradation products', 'P3short; occupancy unassigned',
                                                               'resuspended streptavidin beads')),
                     state=Drawing((*linear.rows(), *elution_companions.rows())),inferred=True)
    g.react('release_cdna', 'Heat the resuspended streptavidin beads for RNA degradation and cDNA elution',
            StepKind.CHEMICAL_CONVERSION,((captured,InputRole.TEMPLATE),(p3,InputRole.STRUCTURAL),
                                        (heat,InputRole.CONDITION)),(eluate,))
    circligase=g.input('circligase','CircLigase II',MaterialKind.CATALYST)
    circle=linear.close()
    closed=g.product('cdna_circle','INFERRED closed cDNA backbone; both C18 links and GGATCC retained',
                     MaterialKind.MOLECULAR, state=Drawing((*circle.rows(), *elution_companions.rows())),
                     chemical_state=SpacerMixture(circle,eluate.chemical_state.other_material),inferred=True)
    g.react('circularize', 'Close the cDNA while retaining both C18 linkers',
            StepKind.CIRCULARIZATION,((eluate,InputRole.TEMPLATE),(circligase,InputRole.CATALYST)),(closed,),
            geometry=CircularizationGeometry.known('single-strand intramolecular ligation',
                statement='The manuscript prints a phosphorylated RT primer and cDNA circularization. C18 links remain in the substrate.'))
    clean_circle=g.product('recovered_circle','INFERRED circle after AMPure/isopropanol recovery; residual mixture unquantified',
                           MaterialKind.MOLECULAR,state=closed.state,
                           chemical_state=SpacerMixture(circle,('residual material partition unquantified',)),inferred=True)
    cleanup_waste=g.product('circle_cleanup_waste','AMPure/isopropanol recovery supernatant/washes',MaterialKind.WASTE)
    recovery_source = 'Zarnegar et al. published PMC5477425, RNA-to-library preparation, line 77'
    recovery_beads = g.input('circle_beads', 'AMPure XP and isopropanol for circle recovery',
                            MaterialKind.SELECTION, source=recovery_source)
    elution = g.input('circle_elution', 'Heated water elution, magnetic clarification and transfer',
                      MaterialKind.CONDITION, source=recovery_source)
    g.react('recover_circle', 'Recover cDNA in the heat-eluted fraction before PCR1',
            StepKind.CLEANUP,
            ((closed, InputRole.TEMPLATE), (recovery_beads, InputRole.SELECTION),
             (elution, InputRole.CONDITION)), (clean_circle, cleanup_waste),
            changes_molecule=False, source=recovery_source)
    g.declare_reviewed_scope((recovery_beads.id, elution.id), recovery_source)
    g.discard(cleanup_waste,'Physical cleanup reject; RNA degradation products were molecular material until separation')
    # Keep the mechanistic hypothesis as a nonphysical analytical reference.
    # It neither allocates another circle aliquot nor performs a second PCR.
    extension=conditional_first_extension(circle)
    first=g.product('conditional_first_strand','INFERRED analytical first-copy reference; not an observed separated material',K.MOLECULAR,state=tuple(extension.product.rows()),chemical_state=extension,inferred=True,source=SOURCE+'; conditional C18-stop hypothesis only')
    g.react('conditional_extend','INFERRED analytical reference only: P6 copying under explicit C18-stop hypothesis',S.GENERIC,((clean_circle,R.TEMPLATE),),(first,),changes_molecule=False,reason='Nonphysical reference calculation, not an additional PCR/aliquot or evidence of a unique observed product.')
    g.mark_terminal(Terminal(first.id,Disposition.UNRESOLVED,BOUNDARY))
    stock1=g.input('pcr1_primer_stock','Source0.5µl30µMP3/P6 PCR1 oligonucleotide mix',K.MOLECULAR)
    p3tall=g.product('p3tall','Copresent source P3tall primer',K.OLIGO,state=Construct([Segment('P3tall',P3TALL)]))
    p6=g.product('p6tall','Copresent source P6tall primer',K.OLIGO,state=Construct([Segment('P6tall',P6TALL)]))
    g.react('pcr1_primer_components', 'View co-present primers from the same source PCR1 mix', S.GENERIC,
            ((stock1,R.TEMPLATE),), (p3tall,p6), changes_molecule=False)
    def mastermix(i,label):
        stock=g.input(i+'_stock',label,K.MOLECULAR)
        enz=g.product(i+'_enzyme','Copresent PhusionHF polymerase component',K.CATALYST)
        nt=g.product(i+'_nucleotides','Copresent nucleotide component',K.MOLECULAR)
        buf=g.product(i+'_buffer','Copresent prepared-mix buffer',K.CONDITION)
        g.react(i+'_components', 'View co-present components of the same prepared master mix', S.GENERIC,
                ((stock,R.TEMPLATE),), (enz,nt,buf), changes_molecule=False)
        return enz,nt,buf
    enzyme1,nt1,buf1=mastermix('pcr1_mix','Source15µl2xPhusionHF-PCRMasterMix')
    dye=g.input('sybr_green','Source0.5µl15xSYBRGreenI actual molecular qPCR dye',K.MOLECULAR)
    pcr_source = 'Zarnegar et al. 2016, published Online Methods, irCLIP library construction pp. 6–7'
    pcr1_program = g.input(
        'pcr1_program', '98 °C for 2 min, then up to 15 cycles of 98 °C for 15 s, '
        '65 °C for 30 s and 72 °C for 30 s. Acquire at extension and stop at the fluorescence knee.',
        K.CONDITION, source=pcr_source,
    )
    pcr1_reference = conditional_pcr1_product(extension, p3tall.state, p6.state)
    product1 = g.product('pcr1_product', 'Linear PCR1 product, illustrated under the C18-stop model',
                         K.MOLECULAR, state=pcr1_reference, inferred=True, source=pcr_source)
    g.react('pcr1', 'Amplify the recovered cDNA circle with P6tall and P3tall', S.PCR,
            ((clean_circle,R.TEMPLATE),(p3tall,R.STRUCTURAL),(p6,R.STRUCTURAL),(nt1,R.STRUCTURAL),
             (enzyme1,R.CATALYST),(buf1,R.CONDITION),(dye,R.STRUCTURAL),(pcr1_program,R.CONDITION)),
            (product1,), geometry=PCRGeometry.unavailable(clean_circle.state,
                reason="The printed P6tall contact and inferred C18 stop yield one candidate founding "
                       "strand. P3tall then pairs to the copied adapter-side tract."))
    selected1=clean('pcr1_size1', product1, 'Apply the first PCR1 bead size selection')
    selected2=clean('pcr1_size2', selected1, 'Apply the second PCR1 bead size selection')
    pcr2stock=g.input('pcr2_elution_primers','P3solexa/P6solexa PCR2 primer mix used as the bead eluent',K.MOLECULAR)
    eluate2=g.product('pcr2_template','Selected PCR1 product in the primer-containing eluate',K.MOLECULAR,state=selected2.state,chemical_state=selected2.chemical_state)
    p3s=g.product('p3solexa','P3solexa carried in the eluate',K.OLIGO,state=Construct([Segment('P3solexa',P3SOLEXA)]))
    p6s=g.product('p6solexa','P6solexa carried in the eluate',K.OLIGO,state=Construct([Segment('P6solexa',P6SOLEXA)]))
    elution_conditions=g.input('pcr2_elution_conditions','Bead elution in 10 µL of 500 nM primer mix; the Methods give no elution time or temperature',K.CONDITION)
    g.react('pcr2_elute','Elute selected product directly into source PCR2 primer mix; no later fresh primer addition',S.EXTRACTION,((selected2,R.TEMPLATE),(pcr2stock,R.STRUCTURAL),(elution_conditions,R.CONDITION)),(eluate2,p3s,p6s))
    enzyme2,nt2,buf2=mastermix('pcr2_mix','Source fresh10µl2xPhusionHFmastermix')
    pcr2_program = g.input(
        'pcr2_program', '98 °C for 2 min, then three cycles of 98 °C for 15 s, '
        '65 °C for 30 s and 72 °C for 30 s',
        K.CONDITION, source=pcr_source,
    )
    g.declare_reviewed_scope((pcr1_program.id, pcr2_program.id), pcr_source)
    pcr2_reference = conditional_pcr2_product(eluate2.state, p3s.state, p6s.state)
    product2 = g.product('pcr2_product', 'Inferred library from P6solexa and P3solexa',
                         K.MOLECULAR, state=pcr2_reference, inferred=True)
    g.react('pcr2', 'Add P6 and P3 sequencing arms to the selected PCR1 duplex', S.PCR,
            ((eluate2,R.TEMPLATE),(p3s,R.STRUCTURAL),(p6s,R.STRUCTURAL),(nt2,R.STRUCTURAL),
             (enzyme2,R.CATALYST),(buf2,R.CONDITION),(pcr2_program,R.CONDITION)), (product2,),
            geometry=PCRGeometry.exact(
                eluate2.state,
                PCRPrimer("P6solexa", P6SOLEXA, len(P6TALL), inferred=True),
                PCRPrimer("P3solexa", P3SOLEXA, len(P3TALL), inferred=True),
                statement=BOUNDARY))
    library=clean('final_cleanup', product2, 'Recover the final library on AMPure beads')
    qc_source = 'Zarnegar et al. 2016, Online Methods, PMC5477425 JATS line 77'
    qc_aliquot=g.product('library_qc_qc','Source 1–2 µl final library aliquot',K.QC,state=library.state)
    retained=g.product('library_qc_remaining','Remaining final sequencing library',
                       library.kind,state=library.state,chemical_state=library.chemical_state)
    g.react('library_qc','Take a separate final library aliquot',S.SPLIT,
            ((library,R.TEMPLATE),),(qc_aliquot,retained),changes_molecule=False,source=qc_source)
    bioanalyzer=g.input('library_bioanalyzer','High Sensitivity DNA bioanalysis',
                        K.CONDITION,source=qc_source)
    measured=g.product('measured_library_qc','Measured final DNA library quantity',K.QC,
                       state=qc_aliquot.state)
    g.react('measure_library_qc','Quantify the analytical aliquot by DNA bioanalysis',S.GENERIC,
            ((qc_aliquot,R.TEMPLATE),(bioanalyzer,R.CONDITION)),(measured,),
            changes_molecule=False,source=qc_source)
    g.mark_terminal(Terminal(measured.id,Disposition.QC,'The measured aliquot remains separate from the sequencing contribution.'))
    g.declare_reviewed_scope(('library_bioanalyzer','measure_library_qc'),qc_source)
    loaded=select('loading',retained,'Selected source sequencing library contribution; volume/run cycles/pooled sample allocation unassigned',kind=K.LIBRARY)
    g.sequence(loaded, SequencingPlan(
        library=loaded.state, primers=(READ1,), acquired_roles=("Read 1",), deposited_reads=DEPOSITED_READS,
        limitation="The inferred barcode1 DNA shows the source's custom P6 entry. "
                   "The two archived hnRNP-C runs establish their deposited spans. "
                   "Barcode-to-run assignments, exact instrument cycles and sample pooling remain open."))
    circle_contact, _ = conditional_pcr1_landings(clean_circle.chemical_state.backbone, extension)
    g.annotate(DetailView('pcr1', 'INFERRED — P6tall contact on the retained circle',
                          'The printed P6tall suffix pairs within the P6 handle on the retained '
                          'spacer-bearing cDNA. This contact does not predict whether polymerase '
                          'will stop at or read through either C18 spacer.', state=circle_contact.rows()))
    g.annotate(Highlight('conditional_extend','Printed function versus inferred mechanism',
        extension.hypothesis.statement+' This is one conditional first-extension path, not full PCR validation.'))
    g.annotate(DetailView('cdna_circle','Spacer-bearing cDNA topology',
        'INFERRED cDNA copying with the source-written C18 linkers retained. The circle is opened only for display; no linker is encoded as a base.'))
    g.declare_reviewed_scope(('proteinase_k','recover_rna','rt_primer','tgirt','reverse_transcribe',
                             'streptavidin','capture_hybrid','p3short','heat_manganese','release_cdna',
                             'circligase','circularize','recover_circle','p6tall','p3tall'),
                            SOURCE+'; printed reagents/operations; derived backbone/landing mechanisms explicitly inferred')
    g.declare_reviewed_scope(('adapter_oh','phosphorylate_reagent','phosphorylate','adenylate_reagent',
                             'adenylate','click_reagent','click','rna_3oh','t4_rnl1','ligate'),SOURCE)
    g.annotate(SourceDiscrepancy('click', 'Published click-conjugation timing',
        (SourceClaim('Published Online Methods, irCLIP adaptor construction', '2 h at 37 °C'),
         SourceClaim('Published Supplementary Figure S1a, PDF p. 1', 'click 1 hr')),
        'The model uses 2 h at 37 °C.',
        'The published Methods specify the reaction conditions and identify the reagent and cleanup.',
        'The reason for the shorter time in the figure is unresolved.'))
    g.declare_reviewed_scope(ADDITIONAL_SOURCE_INVENTORY,SOURCE+'; actual named supplies/fractions/downstreamMethods77; C18analytical reference explicitly inferred')
    return g.require_publishable()

def selftest():
    from checks import Check
    c=Check()
    try: Adapter().adenylate()
    except ValueError: rejected=True
    else: rejected=False
    c('unphosphorylated donor cannot be adenylated',rejected,True)
    prepared=Adapter().phosphorylate().adenylate().click()
    c('source adapter end/modification identity survives preparation',
      (prepared.five_prime,prepared.internal,prepared.three_prime),('App','IR800CW conjugate','biotin'))
    c('source-positive actual finish passes normal gate',protocol_graph().publication_problems(),[])
    g=protocol_graph();ports=lambda i:tuple(p.material for p in g.steps[i].inputs)
    c('click dye covalently contributes as molecular stock',g.materials['click_reagent'].kind,MaterialKind.MOLECULAR)
    c('click dye uses structural port',next(p.role for p in g.steps['click'].inputs if p.material=='click_reagent'),InputRole.STRUCTURAL)
    c('phosphorylation ATP source contributes','phosphorylate_atp' in ports('phosphorylate'),True)
    c('adenylation ATP source contributes','adenylate_atp' in ports('adenylate'),True)
    c('preadapter half stock retained',g.terminals['preadapter_half_remaining'].disposition,Disposition.UNRESOLVED)
    c('adapter selected from actual factory stock','adapter_ligation_aliquot_selected' in ports('ligate'),True)
    c('RT does not freshly add external primer','rt_primer' in ports('reverse_transcribe'),False)
    c('RT actual nucleotide contribution','rt_nucleotides' in ports('reverse_transcribe'),True)
    c('nucleotides not added in source enzyme preincubation','rt_nucleotides' in ports('rt_preincubation'),False)
    c('RT carries enzyme from actual prior addition','retained_tgirt' in ports('reverse_transcribe'),True)
    c('RT does not add enzyme twice','tgirt' in ports('reverse_transcribe'),False)
    c('conditional reference is nonphysical',g.steps['conditional_extend'].changes_molecule,False)
    c('actual PCR1 does not consume hypothetical extension','conditional_first_strand' in ports('pcr1'),False)
    c('actual PCR2 consumes retained eluent primer','p3solexa' in ports('pcr2'),True)
    c('PCR2 oligos originate in source elution step',g.steps['pcr2_elute'].outputs,('pcr2_template','p3solexa','p6solexa'))
    c('source library QC typed',g.materials['library_qc_qc'].kind,MaterialKind.QC)
    plan = g.sequencing['loading_selected']
    c('candidate library ends reproduce both complete PCR2 primers',
      (plan.library.top()[:len(P6SOLEXA)], plan.library.top()[-len(P3SOLEXA):]),
      (P6SOLEXA, revcomp(P3SOLEXA)))
    c('printed P6 primer opens at the reversed N5 window',
      sp.locate(plan.library, READ1).reads_from, 'N5 copy')
    c('barcode1 and all random blocks remain in sequencing orientation',
      tuple(part.top for part in plan.library if part.feature),
      ('NNNNN', 'CGTGAT', 'NNN', 'WWW'))
    c('two matched original archive examples each deposit a 76-base read',
      tuple(layout.reads for layout in plan.deposited_reads), ((('Read 1', 76),), (('Read 1', 76),)))
    from checks import Source,have
    from storage import sources_root
    import re
    source=Source(sources_root()/Path(__file__).resolve().parents[1].name/'nmeth.3840_PMC5477425.xml.txt','AssociatedAMMethods55/71/73')
    if have(c,source,label='irCLIP whole modified source orderings'):
        text=re.sub(r'\s+','',source.path.read_text()).lower()
        for name,seq in (('adapter',ADAPTER_WRITTEN),('RTbarcode1',RT_WRITTEN),('P3short',P3SHORT),('P3tall',P3TALL),('P6tall',P6TALL),('P3solexa',P3SOLEXA),('P6solexa',P6SOLEXA),('P6sequencing',P6SEQUENCING)):
            c('whole source '+name,seq.lower() in text,True)
    uncovered=protocol_graph();uncovered.input('unreviewed_extra','unreviewed source input',MaterialKind.CONDITION)
    c('new input not silently covered by curator inventory',any('source-inventory' in x and 'unreviewed_extra' in x for x in uncovered.publication_problems()),True)
    from selftest_spacers import run
    run(c)
    c.report()



ADDITIONAL_SOURCE_INVENTORY=('phosphorylate_atp','adenylate_atp','click_conditions','phospho_precipitation_conditions','phospho_precipitation','preadapter_half','preadapter_precipitation_conditions','preadapter_precipitation','adapter_pni','adapter_dilution','adapter_column_split','adapter_columns_conditions','adapter_columns','peer_adapter_columns_conditions','peer_adapter_columns','adapter_elution_pool','adapter_ligation_aliquot','proteinase_qc','rna_extraction_conditions','rna_extraction','linear_polyacrylamide','rna_precipitation_conditions','rna_precipitation','rna_recovery_qc','rna_rt_aliquot','anneal_rt','rt_nucleotides','rt_preincubation','conditional_extend','pcr1_primer_stock','pcr1_primer_components','pcr1_mix_stock','pcr1_mix_components','sybr_green','pcr1','pcr1_size1_conditions','pcr1_size1','pcr1_size2_conditions','pcr1_size2','pcr2_elution_primers','pcr2_elution_conditions','pcr2_elute','pcr2_mix_stock','pcr2_mix_components','pcr2','final_cleanup_conditions','final_cleanup','library_qc','loading','loading_selected')

def render_page():
    g = protocol_graph().require_publishable()
    primer = rt_primer_backbone()
    circle = linear_cdna_backbone().close()
    first = conditional_first_extension(circle)
    _, p3_site = conditional_pcr1_landings(circle, first)
    return assemble_page(g, (
        head('irCLIP'), '<div class="wrap" data-protocol-complete="true"><h1>irCLIP</h1>',
        info(f'<a href="{VOR}">Zarnegar et al. 2016, published Online Methods</a>.'),
        '<p><a href="01_irclip.html">Research notes</a> · <a href="#sequencing-readout">Readout</a></p>',
        '<h2>From recovered RNA to the selected PCR2 library</h2>',
        '<p>The infrared/biotin adapter ligates to the trimmed post-IP RNA. '
        'Reverse transcription copies the RNA and carries the RT primer’s inline barcode into the cDNA. '
        'Streptavidin retains the RNA–cDNA hybrid through the adapter biotin. '
        'The released cDNA closes into a circle with both C18 spacers in its backbone.</p>',
        '<p>The inferred P6tall founding copy crosses the circle closure and stops at a C18 linker. '
        'P3tall binds the resulting adapter-side sequence. The selected linear PCR1 product supplies '
        'the two sites where P6solexa and P3solexa add the full sequencing arms.</p>',
        AnnotationSlot.INTRO,
        protocol_graph_panels(g, collapse_precursors=True,
                              first_view=(('final_cleanup_retained', 'rna_3oh'),)),
        SequencingReadout('loading_selected',
            note='The barcode1 example follows one C18-stop model. The printed P6 primer reads '
                 'the reverse complement of the RT-primer prefix, followed by sequence corresponding '
                 'to the captured RNA.',
            caption=FINAL_CAPTION,
            reads=(SourceRead('Read 1', 'Run-specific',
                'N5, barcode1 CGTGAT, N3, W3, then the RNA-derived insert used to map the RT stop.',
                'extract_then_include'),),
            after_html='<p>The published analysis collapses duplicate reads before trimming the 17-base '
                       '5′ prefix and the 3′ adapter.</p>'),
        '<details><summary>Modified RT primer and complete oligo orders</summary>',
        panel(primer.rows(), caption='Source barcode1 RT primer with both non-nucleotide C18 links.'),
        '<p>P3short (elution): <seq>'+P3SHORT+'</seq><br>PCR1 P3tall: <seq>'+P3TALL+'</seq><br>PCR1 P6tall: <seq>'+P6TALL+'</seq><br>PCR2 P3solexa: <seq>'+P3SOLEXA+'</seq><br>PCR2 P6solexa: <seq>'+P6SOLEXA+'</seq></p>',
        '</details>',
        '<details><summary>C18 copying model and PCR1 contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        panel(p3_site.rows(), caption='P3tall pairs across the copied adapter-arm and RT-tail boundary. '
                                       'This contact assumes the illustrated C18 stop.'),
        panel(circle.rows(), caption='The displayed circle retains both source-written C18 nodes.'),
        panel(first.product.rows(), caption='Inferred first P6 copy under the C18-stop hypothesis.'),
        '</details>', '</div>'))
