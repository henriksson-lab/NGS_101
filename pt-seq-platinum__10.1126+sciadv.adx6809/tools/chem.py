"""Published platinum Pt-seq; not phosphorothioate PT-seq."""
from dataclasses import dataclass
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, complement_segments, feature, revcomp, workflow_from_protocol_graph, workflow_panel
from illumina import P5,P7,TRUSEQ_READ1,TRUSEQ_READ2,STEM,STEM_COMPLEMENT,TRIM_SEEN_IN_READ1,INDEX2_PRIMER_RC
from protocol_graph import DepositedReadLayout, DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from endprep import dA_tailed_scene, repair_and_dA_tail
import seqprimers as sp

PAGE_FILE = "pt-seq-platinum.html"
CHO_DEPOSIT = DepositedReadLayout(
    "SRR32330866", (("Read 1", 150), ("Read 2", 150)),
    "https://www.ncbi.nlm.nih.gov/sra/SRR32330866",
)
MODULE_SOURCE = ('NEBNext Ultra II End Repair/dA-Tailing Module E7546 and Ligation Module E7595 '
                 'manuals, v4.0 9/22 (current vendor revisions; standard vendor chemistry)')
MEDIP_REFERENCE = ('Karpova & Umemori 2016, Protocol for methylated DNA immunoprecipitation (MeDIP) '
                   'analysis, Neuromethods 105:97–114, doi:10.1007/978-1-4939-2754-8_6')


@dataclass(frozen=True)
class OrderedDNA:
    sequence:str
    ps_after:tuple=()
    five_prime:str='unassigned'
    three_prime:str='unassigned'
    index_start:int|None=None
    def __post_init__(self):
        if not self.sequence or set(self.sequence)-set('ACGTN') or any(type(i)is not int or not 0<=i<len(self.sequence)-1 for i in self.ps_after) or len(set(self.ps_after))!=len(self.ps_after):raise ValueError('Actual DNA and internal distinct PS bond coordinates required')
        if self.five_prime not in {'P','unassigned'} or self.three_prime not in {'NH2 C7','unassigned'}:raise ValueError('Source-qualified terminal chemistry required')
        if self.index_start is not None and (type(self.index_start)is not int or self.sequence[self.index_start:self.index_start+6]!='NNNNNN'):raise ValueError('Declared source6nt index window required')
    def starred(self):return ''.join(b+('*' if i in self.ps_after else '') for i,b in enumerate(self.sequence))
    def scene(self,name):
        sc=Scene();parts=[Segment(name,self.sequence,note='Source PS bonds after 0-based positions '+str(self.ps_after))]
        if self.index_start is not None:
            i=self.index_start;parts=[Segment('P7 arm',self.sequence[:i]),Segment('sample index',self.sequence[i:i+6],placeholder=True,feature=feature('pt_sample','sample_index','unknown')),Segment('source primer arm',self.sequence[i+6:])]
        sc.strand(name,parts,mod5='P' if self.five_prime=='P' else '',mod3='NH2 C7' if self.three_prime=='NH2 C7' else '');return sc

def ordering_oligo(name):
    u='T'*9+'CCTGCAGG'+STEM_COMPLEMENT+'T';b=TRIM_SEEN_IN_READ1[1:]
    return {'first_u':OrderedDNA(u,tuple(range(6))+(len(u)-2,)), 'first_b':OrderedDNA(b,tuple(range(len(b)-7,len(b)-1)),'P','NH2 C7'), 'extension':OrderedDNA(TRUSEQ_READ2[2:]), 'second_u':OrderedDNA(TRUSEQ_READ1+'N'*6,three_prime='NH2 C7'), 'second_b':OrderedDNA(INDEX2_PRIMER_RC,five_prime='P',three_prime='NH2 C7'), 'universal':OrderedDNA(P5+TRUSEQ_READ1[4:20]), 'index':OrderedDNA(P7+'N'*6+TRUSEQ_READ2,index_start=len(P7))}[name]

def first_adapter_scene():
    """Pair the printed first-adapter stem and retain both terminal arms."""
    u = ordering_oligo("first_u")
    b = ordering_oligo("first_b")
    start = u.sequence.index(STEM_COMPLEMENT)
    end = start + len(STEM_COMPLEMENT)
    sc = Scene()
    sc.strand("u", [
        Segment("restriction-bearing arm", u.sequence[:start]),
        Segment("u_stem", STEM_COMPLEMENT),
        Segment("terminal dT", u.sequence[end:]),
    ], label="first adapter, unblocked strand")
    sc.anneal("b", [
        Segment("b_stem", b.sequence[:len(STEM)]),
        Segment("blocked distal arm", b.sequence[len(STEM):]),
    ], to="u", pair=("b_stem", "u_stem"), unpaired=("blocked distal arm",),
       label="first adapter, blocked strand", mod5=b.five_prime, mod3=b.three_prime)
    sc.overhang("u", "terminal dT", polarity="3-prime", owner="adapter", text="3′ dT")
    return sc


def end_prepared_scene():
    """E7546 product class: 5′-phosphorylated duplex with one 3′ dA at each end."""
    insert = Construct([Segment('genomic fragment', 'N' * 24, placeholder=True)])
    return dA_tailed_scene(repair_and_dA_tail(insert, inferred=True),
                           label='INFERRED — E7546 end-prepared fragment; genomic bases unassigned')


def first_adapter_arms(prefix):
    u = ordering_oligo("first_u").sequence
    b = ordering_oligo("first_b").sequence
    start = u.index(STEM_COMPLEMENT)
    end = start + len(STEM_COMPLEMENT)
    return ([Segment(prefix + "restriction-bearing arm", u[:start]),
             Segment(prefix + "u_stem", STEM_COMPLEMENT),
             Segment(prefix + "terminal dT", u[end:])],
            [Segment(prefix + "b_stem", b[:len(STEM)]),
             Segment(prefix + "blocked distal arm", b[len(STEM):])])


def first_ligated_scene():
    """Both fragment ends sealed to forked first adapters: dA to b-strand 5′P, dT to fragment 5′P."""
    tu, tb = first_adapter_arms('top ')
    bu, bb = first_adapter_arms('bottom ')
    body = Segment('genomic fragment', 'N' * 24, placeholder=True)
    other = complement_segments([body])[0]
    top = [*tu, body, Segment('top fragment 3′ dA', 'A'), *tb]
    bottom = [*bu, other, Segment('bottom fragment 3′ dA', 'A'), *bb]
    paired = {bu[1].name, bu[2].name, other.name, bottom[len(bu) + 1].name, bb[0].name}
    sc = Scene()
    sc.strand('top', top, label='INFERRED — fragment strand sealed to both first adapters',
              mod3=ordering_oligo('first_b').three_prime)
    sc.anneal('bottom', bottom, to='top', pair=(other.name, body.name),
              unpaired=tuple(seg.name for seg in bottom if seg.name not in paired),
              label='Opposite sealed strand', mod3=ordering_oligo('first_b').three_prime)
    sc.junction('top', 'top terminal dT', 'genomic fragment', 'adapter dT to fragment 5′P')
    sc.junction('top', 'top fragment 3′ dA', 'top b_stem', 'fragment dA to b-strand 5′P')
    return sc


def unknown_scene():
    sc=Scene();sc.strand('unknown',[Segment('geometry','[source full substrate/adapter/end geometry unassembled]',placeholder=True)]);return sc

def second_adapter_scene():
    """Compute the adapter stem and display the candidate splint separately."""
    donor = ordering_oligo("second_b")
    splint = ordering_oligo("second_u")
    width = len(donor.sequence)
    sc = Scene()
    sc.strand("donor", [Segment("Second adapter donor", donor.sequence)], mod5=donor.five_prime,
              mod3=donor.three_prime)
    sc.ligation_end("donor", "Second adapter donor", kind="splinted", polarity="5-prime",
                    owner="adapter", text="5′P donor beside N6")
    sc.anneal("splint", [
        Segment("Second adapter paired region", splint.sequence[:width]),
        Segment("Unassigned N6 splint region", splint.sequence[width:], placeholder=True),
    ], to="donor", pair=("Second adapter paired region", "Second adapter donor"),
       mod3=splint.three_prime)
    return sc


def lesion_pcr_reference():
    """Trace both founding copies for the selected, successfully ligated Fig. S1A signal class."""
    extension = ordering_oligo("extension").sequence
    donor = ordering_oligo("second_b")
    template = Construct((
        Segment("Printed extension primer", extension),
        Segment("Copied genomic interval", "N" * 24, placeholder=True, inferred=True),
        Segment("Joined second-adapter donor", donor.sequence, inferred=True),
    ), name="Reference stalled copy joined to second adapter")
    universal = Construct([
        Segment("Printed universal PCR primer", ordering_oligo("universal").sequence),
    ], name="Table S1 universal primer")
    universal_width = next(width for width in range(len(universal), 0, -1)
                           if donor.sequence.endswith(revcomp(universal.top()[-width:])))
    first = PrimerExtension(
        template, universal, universal_width, template_mod3=donor.three_prime,
        statement="The reported second-adapter order provides the universal primer's paired 3′ end.",
    )
    index_order = ordering_oligo("index").scene("index").strands["index"].segs
    index = Construct(index_order, name="Table S1 index primer")
    second = PrimerExtension(
        first.product("First PCR extension with copied primer region"), index, len(extension),
        statement="The printed extension-primer sequence creates the indexed primer site after copying.",
    )
    return first, second


def retained_route(graph):
    start = graph.materials['denature_second_product']
    retained = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for key, title, note in (
        ('second_ligation_product', 'Attach the second adapter at the stopped copy end',
         'Figure S1A supports the selected junction. Exact native occupancy remains open.'),
        ('pcr1_product', 'Copy both primer regions',
         'The first copy creates the indexed primer site. The second copy carries the sample index.'),
        ('sbf1_product', 'Cut background DNA with the copied SbfI site',
         'Successful cleavage splits the background duplex. The selected signal example persists if its genomic interval is also free of an occupied site.'),
        ('pcr2_product', 'Amplify the retained duplex',
         'Both printed PCR primers have checked local contacts on the selected input model.'),
        ('sbf2_product', 'Digest the amplified mixture again',
         'Cleaved and uncleaved products remain before the final bead recovery.'),
        ('library', 'Recover the selected sequencing library',
         'The selected copy retains its insert, sample index and both TruSeq read-primer sites.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=note)
    return workflow_panel(retained)


def render_page():
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import SequencingReadout, SourceRead, assemble_page, deposited_read_layouts

    graph = protocol_graph()
    plan = graph.sequencing["library"]
    complete = ' data-protocol-complete="true"' if graph.publishable else ''
    return assemble_page(graph, (
        head(graph.name), f'<main class="wrap"{complete}><h1>Pt-seq</h1>',
        '<p>Pt-seq maps platinum–DNA adducts at single-base resolution. Adapted genomic '
        'fragments are enriched with an anti-Pt antibody; a primer extension stops at the '
        'adduct, and a second adapter joined to that stopped end places the stop site at the '
        'start of Read 1. A copied SbfI site lets background full-length copies be cut away. '
        '<a href="#sequencing-readout">Jump to the readout</a>.</p>',
        info('<a href="https://doi.org/10.1126/sciadv.adx6809">Shao et al., Sci. Adv. 2025</a>. '
             'Distinct from phosphorothioate PT-seq. The diagrams follow one selected '
             'lesion-derived copy; ligation contacts, the stop position and the TruSeq '
             'readout contacts are INFERRED from Table S1, Figure S1A and Illumina reference '
             'sequences.'),
        '<h2>From the stalled copy to the Pt-seq library</h2>',
        retained_route(graph),
        '<details><summary>Full genomic preparation, adapter ligations, enrichment and library recovery</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "library")),
        '</details>',
        '<details><summary>First PCR copies</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        SequencingReadout(
            'library', caption='INFERRED — TruSeq-format Pt-seq library with reference primer contacts',
            note='Selected preparation: wild-type CHO cisplatin replicate 1 (NovaSeq 6000, 2 × 150). '
                 'Read 1 begins at the copied stop-site end; Read 2 begins at the sheared fragment end. '
                 'The six-base sample index is carried by the PCR primer; its read is not reported.',
            reads=(
                SourceRead('Read 1', 150, 'Genomic sequence starting beside the adduct stop site', 'include'),
                SourceRead('Read 2', 150, 'Genomic sequence from the sheared fragment end', 'include'),
            ),
        ),
        '<details><summary>Matched archive and readout limits</summary>',
        deposited_read_layouts(plan), info(plan.limitation), '</details>',
        '<p class="research-notes"><a href="01_chem.html">Research notes</a></p></main>',
    ))


SBFI_SITE = 'CCTGCAGG'


def sbfi_background_site():
    first = ordering_oligo('first_u').sequence
    if SBFI_SITE not in first:
        raise ValueError('the published first adapter does not contain the SbfI site')
    return Scene.duplex(
        [Segment('first-adapter SbfI site', SBFI_SITE, inferred=True)],
        label='Selected background duplex after uninterrupted copying')


def sbfi_background_ends():
    """Local products after successful cleavage of the selected background duplex."""
    left, overhang, right = SBFI_SITE[:2], SBFI_SITE[2:6], SBFI_SITE[6:]
    sc = Scene()
    sc.strand('left top', [
        Segment('left paired interval', left, inferred=True),
        Segment('left 3′ overhang', overhang, inferred=True),
    ], label='Left local cut product', mod3='OH')
    sc.anneal('left bottom', [Segment('left complementary interval', revcomp(left), inferred=True)],
              to='left top', pair=('left complementary interval','left paired interval'),
              label='Left local cut product', mod5='P')
    sc.strand('right top', [Segment('right paired interval', right, inferred=True)],
              label='Right local cut product', mod5='P')
    sc.anneal('right bottom', [
        Segment('right complementary interval', revcomp(right), inferred=True),
        Segment('right 3′ overhang', revcomp(overhang), inferred=True),
    ], to='right top', pair=('right complementary interval','right paired interval'),
        label='Right local cut product', mod3='OH')
    sc.overhang('left top', 'left 3′ overhang', polarity='3-prime')
    sc.overhang('right bottom', 'right 3′ overhang', polarity='3-prime')
    surviving = Segment('separate uncut DNA class', 'XXXX...XXXX', placeholder=True)
    sc.strand('uncut top', [surviving], label='Other uncut DNA can remain in the preparation')
    sc.anneal('uncut bottom', [surviving], to='uncut top',
              pair=(surviving.name,surviving.name),label='Uncut class; ends and recovery unresolved')
    return sc


def add_lesion_duplex(scene, selected, opposite):
    scene.strand('lesion copy', selected.segments,
                 label='INFERRED — selected lesion-derived amplicon')
    scene.anneal('lesion complement', opposite.segments, to='lesion copy',
                 pair=(opposite.segments[0].name, selected.segments[-1].name),
                 label='Opposite selected strand')
    scene.note('lesion copy', 'The selected adapter arms lack the copied first-adapter SbfI site. '
                             'Survival also depends on the genomic interval, whose bases remain open.')
    return scene


def protocol_graph():
    g=ProtocolGraph('Pt-seq — platinum-DNA adduct mapping',authority='Published2025 PMC12571083 Results111–113/Methods193–205;publishedSI FigS1 originalp2;TableS1 originalxlsx rows5–11. DistinctfromphosphorothioatePT-seq.',representation='published_instance')
    x=g.input('genomic','Selected wild-type CHO genomic DNA from the cisplatin Pt-seq preparation',
              K.MOLECULAR,primary=True)
    def op(key,label,kind,reagent,product,structural=(),*,state=None,geometry=None):
        nonlocal x
        enzyme=kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.THERMAL_TREATMENT,S.PCR,S.LIGATION,S.DEPROTEINIZATION} and kind!=S.THERMAL_TREATMENT
        c=g.input(key+'_stock',reagent,K.CATALYST if enzyme else K.CONDITION);inputs=[(x,R.TEMPLATE),(c,R.CATALYST if enzyme else R.CONDITION)]+[(a,R.STRUCTURAL) for a in structural]
        kw={}
        if kind==S.MAGIC:kw['reason']='Actual source operation/component; complete molecular products and geometry unassembled.'
        if kind == S.LIGATION and geometry is not None:
            kw['geometry'] = geometry
        elif kind == S.LIGATION:
            views = [x.state] if isinstance(x.state, Scene) else []
            views.extend(port.state for port in structural)
            statement = (
                'The available substrate and adapter views are shown. Full native contact '
                'and sealed junction occupancy remain unresolved.'
            )
            if key == 'second_ligation':
                statement = (
                    'Figure S1A assigns the selected stalled copy 3′ end to the second '
                    'adapter 5′-phosphorylated donor. The native pairing register and '
                    'occupancy across the mixed reaction remain unresolved.'
                )
            kw['geometry'] = AdapterLigationGeometry.unavailable(
                statement, *(views or [unknown_scene()]))
        if kind == S.PCR:
            kw["geometry"] = geometry
        y=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,inputs,(y,),**kw);x=y
    def clean(key,label,*,state=None):
        nonlocal x
        retained = x.state if state is None else state
        c=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Source retained physical preparation; recovery/carryover unquantified',K.MOLECULAR,state=retained);w=g.product(key+'_removed','Actual physical source separated fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Source physical cleanup; no perfect product classification.');x=y
    def reagent(name):
        a=ordering_oligo(name);return g.input('oligo_'+name,'PublishedTableS1 '+name+' DNA ordering inventory',K.OLIGO,state=a.scene(name),chemical_state=a)
    def assemble(name,a,b):
        c = g.input(name + '_conditions', 'Source gradual-cooling annealing; temperature programme unassigned',
                    K.CONDITION)
        view = first_adapter_scene()
        if name == "second":
            view = second_adapter_scene()
        p = g.product(name + '_adapter', 'Source two-oligo adapter inventory', K.ADAPTER, state=view)
        g.react(name + '_anneal', 'Source adapter preparation', S.HYBRIDIZATION,
                ((a, R.TEMPLATE), (b, R.STRUCTURAL), (c, R.CONDITION)), (p,))
        return p
    def qc(key,label):
        nonlocal x
        y = g.product(key+'_retained', 'Source production material', K.MOLECULAR, state=x.state)
        q = g.product(key+'_aliquot', label, K.QC, state=x.state)
        g.react(key, label, S.SPLIT, ((x,R.TEMPLATE),), (y,q))
        g.mark_terminal(Terminal(q.id,Disposition.QC,'Independent analytical aliquot; no return to library.'))
        x = y
    op('fragment','Source CovarisS220fragmentation median300bp',S.FRAGMENTATION,'Sourceultrasonication','Genomic fragments plusunfragmentedDNA; adductlocation/state unassigned')
    model=g.input('model','Source1ng modelsequencepreparation;exactspecies/platinatedfractionunassigned;independent preparation boundary',K.MOLECULAR,primary=True);pool=g.product('model_pool','Physical genomicDNA/modelsequencepool',K.MOLECULAR);g.react('model_spike','Source1ngmodeladdition beforelibrarypreparation',S.POOL,((x,R.TEMPLATE),(model,R.TEMPLATE)),(pool,));x=pool
    prepared_view = end_prepared_scene()
    op('end_prep','Repair the fragment ends and add one 3′ dA (E7546)',S.END_REPAIR,'NEBNext Ultra II End Repair/dA-Tailing Module E7546',
       'INFERRED — 5′-phosphorylated, 3′ dA-tailed fragments plus unprocessed DNA and reagents',
       state=prepared_view)
    first=assemble('first',reagent('first_u'),reagent('first_b'))
    first_ligated = first_ligated_scene()
    first_geometry = AdapterLigationGeometry.known(
        'cohesive', prepared_view, first.state,
        statement='E7546 supplies 5′-phosphorylated fragments with one 3′ dA. The Table S1 '
                  'first adapter carries a phosphorothioate-protected 3′ dT on the u strand and '
                  'a 5′-phosphorylated, 3′-amine-blocked b strand. Per-molecule occupancy remains open.')
    op('first_ligation','Seal the forked first adapter to both dA-tailed ends (E7595)',S.LIGATION,'NEBNext Ultra II Ligation Module E7595',
       'INFERRED — doubly adapted fragments plus singly ligated or unligated DNA, free adapter and reagents',
       (first,), state=first_ligated, geometry=first_geometry)
    denatured = Scene()
    denatured.strand('Selected adapter-bearing DNA strand', list(first_ligated.strands['top'].segs),
                     mod3=ordering_oligo('first_b').three_prime,
                     label='INFERRED — one separated strand with both first-adapter arms')
    op('denature_first','Denature the first-ligation mixture and place it on ice before IP',
       S.THERMAL_TREATMENT,'Source temperatures and duration unassigned',
       'Single-strand classes with possible residual duplexes, free adapter and other companions',
       state=denatured)
    used=g.product('ip_used','Denatured DNA allocated to the anti-Pt IP; amount unassigned',K.MOLECULAR,state=x.state)
    ctrl=g.product('input_control','Saved non-immunoprecipitated input',K.MOLECULAR,state=x.state)
    g.react('input_split','Save input before immunoprecipitation',S.SPLIT,((x,R.TEMPLATE),),(used,ctrl))
    g.mark_terminal(Terminal(ctrl.id,Disposition.STORED,'Saved input at −20 °C; not pooled back into the IP.'));x=used
    ab=g.input('anti_pt','1 µg anti-Pt–modified DNA antibody (Abcam ab103261)',K.SELECTION)
    c=g.input('ip_conditions','IP buffer (cited MeDIP protocol: 10 mM sodium phosphate pH 7.0, 140 mM NaCl, '
              '0.05% Triton X-100), overnight at 4 °C with gentle rotation',K.CONDITION,source=MEDIP_REFERENCE)
    y=g.product('ip_complex','Antibody–DNA mixture; non-Pt background and unbound DNA remain',K.MOLECULAR)
    g.react('antibody','Bind anti-Pt antibody to platinated DNA',S.BINDING,((x,R.TEMPLATE),(ab,R.SELECTION),(c,R.CONDITION)),(y,));x=y
    beads=g.input('protein_g','Dynabeads Protein G (10004D), prewashed twice and blocked in 0.1% BSA/PBS, '
                  'resuspended in IP buffer',K.SELECTION,source=MEDIP_REFERENCE)
    capture=g.input('bead_capture_conditions','2 h at 4 °C with gentle rotation',K.CONDITION)
    b=g.product('bead_bound','Bead-associated antibody–DNA complexes',K.MOLECULAR)
    w=g.product('ip_unbound','Physically separated unbound fraction',K.WASTE)
    g.react('beads','Capture antibody–DNA complexes on Protein G beads',S.AFFINITY_CAPTURE,
            ((x,R.TEMPLATE),(beads,R.SELECTION),(capture,R.CONDITION)),(b,w),source=MEDIP_REFERENCE)
    g.discard(w,'Physical IP separation; specificity and recovery not idealized.');x=b
    clean('ip_wash','Wash the bead complexes with IP buffer (three washes)')
    op('pk_elute','Release the DNA with proteinase K',S.DEPROTEINIZATION,
       'Proteinase K (P8107S) in freshly made elution buffer, 56 °C for 2 h',
       'Eluted DNA with digested antibody, bead matrix and reagents')
    clean('elution_purification','Purify the eluted DNA')
    op('exonucleases','SourceRecJf/exonucleaseI treatment',S.DIGESTION,'SourceRecJfM0264/exonucleaseIM0293','Sourceprotected/unprocessedDNAclasses plusdegradedDNAfragmentsandnucleotides/reagents; no physicalinstantremovalorperfectPSprotection')
    primer=reagent('extension');op('primer_extension','SourceQ5primerextension',S.EXTENSION,'SourceQ5M0544/dNTPconditionsunassigned','SelectedPt-stallednewDNAandnonstalledcopies plusoriginalDNA/unextendedprimer/reagents; no predictedstopposition',(primer,))
    op('primer_exo','Source exonucleaseI excessprimerdigestion',S.DIGESTION,'SourceexonucleaseIM0293','ExtendedandoriginalDNAplusprimer-digestproducts/reagents; no interveningcleanup invented')
    first_reference, second_reference = lesion_pcr_reference()
    stalled = Scene()
    stalled.strand('selected stalled copy', first_reference.template.segments[:-1],
                   mod3='OH', label='INFERRED — stalled single-stranded copy before second ligation')
    stalled.note('selected stalled copy', 'The copied genomic span and exact stop position remain open.')
    stalled_end = stalled.ligation_end('selected stalled copy', 'Copied genomic interval',
                                       kind='single-strand', polarity='3-prime', owner='substrate',
                                       text='3′-OH stop end')
    op('denature_second', 'Denature the extension products and place them on ice',
       S.THERMAL_TREATMENT, 'Source temperatures and duration unresolved',
       'Separated DNA classes and carried reaction remnants', state=stalled)
    adapted_strand = Scene()
    adapted_strand.strand("adapted copy", first_reference.template.segments,
                          mod3=first_reference.template_mod3,
                          label="INFERRED — selected stalled copy with the second adapter")
    adapted_strand.junction("adapted copy", "Copied genomic interval", "Joined second-adapter donor",
                            "Selected second-adapter bond")
    second = assemble("second", reagent("second_u"), reagent("second_b"))
    second_geometry = AdapterLigationGeometry.known(
        'splinted', stalled, second.state,
        statement='Figure S1A and Table S1: the random N6 3′ region of the amine-blocked splint can '
                  'pair with the stalled copy 3′ end beside the 5′-phosphorylated donor. The pairing '
                  'register and occupancy across the mixed reaction remain open.')
    op("second_ligation", "INFERRED — join the second adapter to a selected stalled copy",
       S.LIGATION, "Source T4 DNA ligase and PEG8000",
       "Second-adapter-ligated DNA plus other substrates and residual reaction material",
       (second,), state=adapted_strand, geometry=second_geometry)
    initial_opposite = first_reference.product("Selected first PCR copy")
    copied = second_reference.product("Selected lesion-derived strand after two PCR extensions")
    preamplified = add_lesion_duplex(sbfi_background_site(), copied, initial_opposite)
    universal_order = ordering_oligo('universal')
    f = g.input('oligo_universal', 'Published Table S1 universal primer', K.OLIGO,
                state=universal_order.scene('universal'), chemical_state=first_reference.primer)
    r = g.input('oligo_index', 'Published Table S1 index primer', K.OLIGO,
                state=ordering_oligo('index').scene('index'), chemical_state=second_reference.primer)
    founder_contact = StrandPCRGeometry(
        x.state,
        (PCRStrandContact('adapted copy', f.id, first_reference.primer,
                          first_reference.anneal_nt),),
        'Figure S1A and Table S1 place the universal primer on the represented donor-bearing '
        'stall product. The reciprocal index-primer contact requires the first full copy.',
    )
    op('pcr1', 'Amplify the ligated products in two initial Q5 PCR cycles', S.PCR,
       'SourceQ5M0544', 'New DNA, carried original molecules and reaction companions',
       (f,r), state=preamplified, geometry=founder_contact)
    g.annotate(DetailView(
        "pcr1", "INFERRED — universal primer extends from the ligated donor arm",
        "In the selected Figure S1A signal class, the 5′-phosphorylated donor joins the "
        "stalled extension's 3′ end. Its printed sequence supplies the universal contact.",
        state=first_reference,
    ))
    g.annotate(DetailView(
        "pcr1", "INFERRED — indexed primer extends on the computed first copy",
        "Copying through the original extension primer creates the indexed-primer footprint. "
        "The original six-base sample index is carried on the indexed primer.",
        state=second_reference,
    ))
    copied_scene = Scene()
    copied_scene.strand("copied", copied.segments, label=copied.name)
    g.annotate(DetailView(
        "pcr1", "INFERRED — lesion-derived reference strand after two extensions",
        "This computed strand retains the indexed-primer tail and the copied universal region. "
        "It illustrates the lesion-stalled route without assigning a genomic stop position.",
        state=copied_scene,
    ))
    clean('pcr1_cleanup','Source1.2xAMPureXPcleanup')
    first_digest = add_lesion_duplex(sbfi_background_ends(), copied, initial_opposite)
    op('sbf1','SourceFIRSTSbfIdigest37C1h',S.DIGESTION,'SourceSbfIR3642','Sourcecut/uncutDNAandallfragments/reagents; background recognitionrequiresduplexsite, no perfectPtclassificationorautomaticphysicalfragmentloss',state=first_digest)
    clean('sbf1_cleanup','Source1.2xAMPureXPcleanup')
    repeated_contacts = StrandPCRGeometry(
        x.state,
        (PCRStrandContact('lesion copy', f.id, first_reference.primer, len(first_reference.primer)),
         PCRStrandContact('lesion complement', r.id, second_reference.primer, second_reference.anneal_nt)),
        'INFERRED — both source primers bind the selected lesion-derived material after first digestion and cleanup.',
    )
    mature_opposite = Construct(complement_segments(copied.segments), name='Selected mature copied strand')
    amplified = add_lesion_duplex(sbfi_background_site(), copied, mature_opposite)
    op('pcr2','SourceQ5 second6–8PCRcycles',S.PCR,'SourceQ5M0544','SourceamplifiedDNAplusoriginalsubstrates/unamplifiedDNA/primers/remnants',(f,r),state=amplified,geometry=repeated_contacts)
    second_digest = add_lesion_duplex(sbfi_background_ends(), copied, mature_opposite)
    op('sbf2','Source SECONDSbfIdigest',S.DIGESTION,'SourceSbfI;secondincubationconditionsnotrepeatedinMethods','Sourcecut/uncutDNAanddigestfragments; no postdigestPCRinvented',state=second_digest)
    clean('final_cleanup','Sourcefinal1.2xAMPureXPcleanup',
          state=add_lesion_duplex(Scene(), copied, mature_opposite))
    qc('qubit','SourceQubit4/EqualbitdsDNAHSquantitation;allocationunassigned');qc('tapestation','SourceAgilent4150TapeStationQC;allocationunassigned')
    run_source = 'Published PMC12571083, Pt-seq library preparation, line 205'
    archive_source = 'Original GEO GSM8792843 and SRA SRX27665820, selected wild-type CHO cisplatin replicate 1'
    instrument = g.input('paired_end_platform', 'Illumina NovaSeq 6000 in the matched CHO archive',
                         K.CONDITION, source=archive_source)
    library_construct = final_library(copied)
    lib = g.product('library', 'Pt-seq genomic library at sequencing submission',
                    K.LIBRARY, state=x.state, chemical_state=library_construct, inferred=True)
    g.react('identity', 'Submit the recovered genomic library for paired-end acquisition',
            S.GENERIC, ((x, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope(('identity', lib.id), run_source)
    g.declare_reviewed_scope(('genomic', instrument.id), archive_source)
    g.sequence(lib, SequencingPlan(
        library=library_construct,
        primers=sp.standard_primers(library_construct, ('Read 1', 'Read 2', 'Index 1 (i7)')),
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 150, 'Read 2': 150},
        read_uses={'Read 1': 'include', 'Read 2': 'include'},
        unassigned_roles=('Index 1 (i7)',),
        deposited_reads=(CHO_DEPOSIT,),
        limitation='INFERRED — the Table S1 PCR primers build a TruSeq-format single-index '
                   'library; standard TruSeq Read 1, Read 2 and Index 1 primer contacts are drawn '
                   'from Illumina reference sequences. The selected wild-type CHO cisplatin replicate '
                   'lists NovaSeq 6000 and stores two fixed 150-base reads; index-read acquisition is '
                   'not reported. Human-cell Pt-seq deposits list MGISEQ-2000RS, whose library '
                   'conversion is not described and is not drawn. Trim Galore trims reads and the '
                   'analysis excludes reads with a 5′ SbfI site before alignment. The second-adapter '
                   'N6 splint is not ligated into the product and has no identifier role.'))
    g.declare_reviewed_scope((
        'fragment', 'fragment_stock', 'model', 'model_spike', 'end_prep', 'end_prep_stock',
        'first_anneal', 'first_conditions', 'first_ligation', 'first_ligation_stock',
        'denature_first', 'denature_first_stock', 'input_split', 'anti_pt', 'ip_conditions',
        'antibody', 'protein_g', 'bead_capture_conditions', 'beads', 'ip_wash_condition', 'ip_wash',
        'pk_elute', 'pk_elute_stock', 'elution_purification_condition', 'elution_purification',
        'exonucleases', 'exonucleases_stock', 'primer_extension', 'primer_extension_stock',
        'primer_exo', 'primer_exo_stock', 'denature_second', 'denature_second_stock',
        'second_anneal', 'second_conditions', 'second_ligation', 'second_ligation_stock',
        'pcr1', 'pcr1_stock', 'pcr1_cleanup_condition', 'pcr1_cleanup', 'sbf1', 'sbf1_stock',
        'sbf1_cleanup_condition', 'sbf1_cleanup', 'pcr2', 'pcr2_stock', 'sbf2', 'sbf2_stock',
        'final_cleanup_condition', 'final_cleanup', 'qubit', 'tapestation',
    ), run_source + ', named operations and stock roles')
    g.declare_reviewed_scope((
        'oligo_first_u', 'oligo_first_b', 'oligo_extension', 'oligo_second_u', 'oligo_second_b',
        'oligo_universal', 'oligo_index',
    ), 'Published Pt-seq Supplementary Table S1, genomic library oligo inventory')
    g.add_source_item(SourceItem(
        'ultra_ii_modules', 'E7546 end repair/dA-tailing and E7595 adapter ligation', MODULE_SOURCE))
    g.cover_source_item(SourceCoverage(
        'ultra_ii_modules', 'modelled', 'first_ligation',
        'E7546 v4.0 states 5′-phosphorylated, 3′ dA-tailed products; E7595 v4.0 ligates them to '
        'customer-supplied adaptors. The Table S1 adapter supplies the complementary 3′ dT.'))
    g.add_source_item(SourceItem(
        'readout_geometry', 'Library primer landing and paired-end readout',
        'Published Table S1 PCR primers; Methods line 205; GEO GSM8792843 / SRA SRX27665820; '
        'Illumina TruSeq reference primer sequences (lib/illumina.py, standard vendor chemistry)'))
    g.cover_source_item(SourceCoverage(
        'readout_geometry', 'modelled', 'library',
        'Both Table S1 PCR primers are traced through computed extensions to a TruSeq-format '
        'single-index library; standard TruSeq read and index primers land on it.'))
    g.add_source_item(SourceItem(
        'medip_ip', 'Cited bead-capture procedure for the anti-Pt immunoprecipitation (Methods ref. 52)',
        MEDIP_REFERENCE + '. Cited for the Dynabeads Protein G prewash/blocking and capture step; '
        'read 2026-12-20 in the user-supplied Neuromethods 105 volume (chapter 6, §§2.1, 3.3 '
        'steps 16–36, Notes 9–12).'))
    g.cover_source_item(SourceCoverage(
        'medip_ip', 'modelled', 'beads',
        'Chapter 6 step 24: beads prewashed twice with 0.1% BSA/PBS and resuspended in 1× IP buffer '
        '(10 mM sodium phosphate pH 7.0, 140 mM NaCl, 0.05% Triton X-100); step 27: 2 h at 4 °C; '
        'step 28: three 1× IP buffer washes; steps 29–30: proteinase K 56 °C 2 h. Pt-seq keeps its own '
        'anti-Pt antibody, overnight binding and elution buffer; the chapter uses anti-5mC.'))
    return g


def final_library(copied):
    """Clean sequencing-orientation construct, checked against the computed PCR strand."""
    universal = ordering_oligo('universal').sequence
    donor = ordering_oligo('second_b').sequence
    extension = ordering_oligo('extension').sequence
    index = ordering_oligo('index')
    adapter_rc = revcomp(donor)
    overlap = next(w for w in range(len(universal), 0, -1) if adapter_rc.startswith(universal[-w:]))
    p7_arm = index.sequence[:index.index_start]
    p7_tail = index.sequence[index.index_start + 6:]
    if not p7_tail.endswith(extension):
        raise ValueError('the index primer must carry the extension-primer sequence')
    library = Construct([
        Segment('P5 universal primer copy', universal),
        Segment('second-adapter donor copy', adapter_rc[overlap:]),
        Segment('copied genomic interval, stop-site end first', 'N' * 24, placeholder=True,
                inferred=True),
        Segment('extension-primer site copy', revcomp(p7_tail)),
        Segment('sample index', 'N' * 6, placeholder=True,
                feature=feature('pt_sample', 'sample_index', 'unknown')),
        Segment('P7 arm copy', revcomp(p7_arm)),
    ], name='INFERRED — Pt-seq TruSeq-format library')
    if revcomp(library.top().upper()) != copied.top().upper():
        raise ValueError('final library must equal the computed lesion-derived PCR strand')
    return library

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a=ordering_oligo('first_u');b=ordering_oligo('first_b');c('TerminalPSbondkeepslastnucleotide',(a.sequence[-1],a.ps_after[-1]),('T',len(a.sequence)-2));c('Bterminalamineandphosphatepersist',(b.five_prime,b.three_prime),('P','NH2 C7'));c('SecondNNwindowhasunassignedmeaning',ordering_oligo('second_u').index_start,None);c('FirstadapterstemannealsbyScene',bool(first_adapter_scene().rows()),True)
    for bonds in ((-1,),(99,),(0,0)):
        try:OrderedDNA('AC',bonds);bad=False
        except ValueError:bad=True
        c('InvalidPSbondrejected '+str(bonds),bad,True)
    g=protocol_graph();c('Inputcontrolseparatestored',g.terminals['input_control'].disposition,Disposition.STORED);c('Primerdigestremainsuntilsecondligation',g.steps['denature_second'].inputs[0].material,'primer_exo_product');c('SecondPCRfollowedbysecondSbfIbeforecleanup',g.steps['sbf2'].inputs[0].material,'pcr2_product');c('NoPCRafterfinaldigest',g.steps['final_cleanup'].inputs[0].material,'sbf2_product');c('Graph is publishable after the cited MeDIP chapter review',g.publication_problems(),[])
    first_reference, second_reference = (
        view.state for view in g.annotations if isinstance(getattr(view, "state", None), PrimerExtension)
    )
    c("Computed founding copies have the 20- and 32-base local contacts",
      (first_reference.anneal_nt, second_reference.anneal_nt), (20, 32))
    c("Indexed primer uses the full computed first extension",
      second_reference.template.top(), first_reference.product().top())
    selected = g.materials['pcr1_product'].state.strands['lesion copy'].segs
    c("Retained lesion copy persists through both digests and library selection",
      all(g.materials[key].state.strands['lesion copy'].segs == selected
          for key in ('sbf1_product', 'pcr2_product', 'sbf2_product', 'library')), True)
    repeat_pcr = g.steps['pcr2'].geometry
    c("Second PCR checks both contacts on the retained precursor",
      (repeat_pcr.template is g.materials['sbf1_cleanup_kept'].state,
       tuple(contact.strand for contact in repeat_pcr.contacts)),
      (True, ('lesion copy', 'lesion complement')))
    source=Source(sources_root()/'pt-seq-platinum__10.1126+sciadv.adx6809'/'sciadv.adx6809_supp_sciadv.adx6809_tables_s1_to_s5_adx6809_tables_s1_to_s5.xlsx.txt','get_sources --slugs pt-seq-platinum__10.1126+sciadv.adx6809;TableS1rows5–11')
    if have(c,source,label='PublishedTableS1'):
        text=source.path.read_text();c('WholemodifiedfirstUsourceinventory',a.starred() in text,True);c('WholemodifiedfirstBsourceinventory',b.starred() in text,True);c('Allsevenorderedoligosreadfromsource',all(ordering_oligo(n).starred() in text for n in ('first_u','first_b','extension','second_u','second_b','universal','index')),True)
    archive = Source(source.path.parent / 'sra-SRX27665820-full.xml',
                     'Original SRA XML for SRX27665820')
    if have(c, archive, label='Matched CHO SRA record'):
        record = ET.parse(archive.path)
        c("Archived CHO sample and instrument",
          (record.findtext(".//SAMPLE/IDENTIFIERS/EXTERNAL_ID[@namespace='GEO']"),
           record.findtext('.//PLATFORM/*/INSTRUMENT_MODEL')),
          ('GSM8792843', 'Illumina NovaSeq 6000'))
        read_stats = record.findall(f".//RUN[@accession='{CHO_DEPOSIT.accession}']/Statistics/Read")
        c("Matched archive stores fixed-length paired reads",
          [(read.get('average'), read.get('stdev')) for read in read_stats],
          [(str(length), '0') for _, length in CHO_DEPOSIT.reads])
    plan = g.sequencing['library']
    c('Read 1 enters the copied stop-site end and Read 2 the sheared end',
      [sp.locate(plan.library, p).reads_from for p in plan.primers],
      ['copied genomic interval, stop-site end first', 'copied genomic interval, stop-site end first', 'sample index'])
    c('First ligation pairs adapter dT with fragment dA', g.steps['first_ligation'].geometry.cohesive_end_compatibility(), True)
    manual = Source(source.path.parent / 'manuale7546.pdf.txt', 'NEB E7546 manual v4.0')
    if have(c, manual):
        c('E7546 product ends', '3´ dA-tailed ends' in manual.path.read_text(), True)
    c.report()
if __name__=='__main__':selftest()
