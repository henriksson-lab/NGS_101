"""Published platinum Pt-seq; not phosphorothioate PT-seq."""
from dataclasses import dataclass
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, complement_segments, feature, revcomp, workflow_from_protocol_graph, workflow_panel
from illumina import P5,P7,TRUSEQ_READ1,TRUSEQ_READ2,STEM,STEM_COMPLEMENT,TRIM_SEEN_IN_READ1,INDEX2_PRIMER_RC
from protocol_graph import DepositedReadLayout, DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry

PAGE_FILE = "pt-seq-platinum.html"
A549_DEPOSIT = DepositedReadLayout(
    "SRR32330872", (("Read 1", 150), ("Read 2", 150)),
    "https://www.ncbi.nlm.nih.gov/sra/SRR32330872",
)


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
         'The selected copy retains its insert and sample index. Exact sequencing-primer placement remains open.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=output.label, note=note)
    return workflow_panel(retained)


def render_page():
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import deposited_read_layouts, render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing["library"]
    return "\n".join((
        head(graph.name), '<main class="wrap"><h1>Pt-seq</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The mapped genomic ends locate lesion-stalled copies. The matched wild-type A549 '
        'cisplatin replicate lists MGISEQ-2000RS and stores two 150-base reads. The PCR primer '
        'carries a six-base sample index. Its acquisition and the exact native read-primer sites '
        'remain open.</p>',
        read_spec_table(tuple(read_spec(role, plan.read_lengths[role],
                                       'Genomic sequence used for alignment and stop-site analysis', 'include')
                              for role in plan.acquired_roles),
                        'The analysis filters reads with a terminal SbfI site before alignment.'),
        '<h2>From the stalled copy to the Pt-seq library</h2>',
        retained_route(graph),
        '<details><summary>Full genomic preparation, enrichment and library recovery</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "library")),
        '</details>',
        '<details><summary>First PCR copies and matched A549 archive</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        deposited_read_layouts(plan), info(plan.limitation), '</details></main>',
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
    x=g.input('genomic','Selected wild-type A549 genomic DNA from the cisplatin Pt-seq preparation',
              K.MOLECULAR,primary=True)
    def op(key,label,kind,reagent,product,structural=(),*,state=None,geometry=None):
        nonlocal x
        enzyme=kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.THERMAL_TREATMENT,S.PCR,S.LIGATION,S.DEPROTEINIZATION} and kind!=S.THERMAL_TREATMENT
        c=g.input(key+'_stock',reagent,K.CATALYST if enzyme else K.CONDITION);inputs=[(x,R.TEMPLATE),(c,R.CATALYST if enzyme else R.CONDITION)]+[(a,R.STRUCTURAL) for a in structural]
        kw={}
        if kind==S.MAGIC:kw['reason']='Actual source operation/component; complete molecular products and geometry unassembled.'
        if kind == S.LIGATION:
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
    op('end_prep','Source NEBE7546 endrepair/dAtailingcomponent',S.END_REPAIR,'HistoricalE7546 module;conditions/reactioninternalsunreviewed','Source end-conditioned DNA plusunprocessedsubstrates/reagents; fulladduct/endsgeometryunassembled')
    first=assemble('first',reagent('first_u'),reagent('first_b'))
    first_ligated = Scene.duplex([
        Segment('First-adapter-bearing DNA interval', 'N' * 24, placeholder=True),
    ], label='Selected duplex class after first ligation; occupancy unassigned')
    op('first_ligation','Source NEBE7595 restriction-siteadapterligation',S.LIGATION,'SourceE7595ligationmodule',
       'First-adapterligatedclasses plusunligatedDNA/freeadapters/reagents; PSbondand3amineinventoryretained,ligationsuccessunpredicted',
       (first,), state=first_ligated)
    denatured = Scene()
    denatured.strand('Selected adapter-bearing DNA strand', [
        Segment('Denatured precursor interval', '[first-adapted DNA; exact end unassigned]', placeholder=True),
    ])
    op('denature_first','Denature the first-ligation mixture and place it on ice before IP',
       S.THERMAL_TREATMENT,'Source temperatures and duration unassigned',
       'Single-strand classes with possible residual duplexes, free adapter and other companions',
       state=denatured)
    used=g.product('ip_used','Source DNAallocationtoantiPtIP;amountunassigned',K.MOLECULAR,state=x.state);ctrl=g.product('input_control','Source nonimmunoprecipitatedinputcontrol',K.MOLECULAR,state=x.state);g.react('input_split','Source saveinput beforeimmunoprecipitation',S.SPLIT,((x,R.TEMPLATE),),(used,ctrl));g.mark_terminal(Terminal(ctrl.id,Disposition.STORED,'Source savedinput at minus20C; not pooledbackintoIP.'));x=used
    ab=g.input('anti_pt','Source1ugantiPtDNAantibodyAbcamab103261',K.SELECTION);c=g.input('ip_conditions','SourceIPbuffer/overnight4Cgentlerotation',K.CONDITION);y=g.product('ip_complex','Sourceantibody/DNAmixture; nonPtbackgroundandunboundDNAremain',K.MOLECULAR);g.react('antibody','Source antibody binding',S.BINDING,((x,R.TEMPLATE),(ab,R.SELECTION),(c,R.CONDITION)),(y,));x=y
    beads=g.input('protein_g','Sourceprewashed0.1percentBSA/PBSblockedDynabeadsProteinG',K.SELECTION);b=g.product('bead_bound','SourcebeadassociatedDNAmaterial',K.MOLECULAR);w=g.product('ip_unbound','Sourcephysicallyseparatedunboundfraction',K.WASTE);g.react('beads','Source2h4Cbeadcapture',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(b,w));g.discard(w,'Source physical IP separation; specificity/recovery not idealized.');x=b
    clean('ip_wash','Source3xIPbufferwashes')
    op('pk_elute','SourceproteinaseKelution56C2h',S.DEPROTEINIZATION,'ProteinaseK/freshelutionbuffer','ElutedsourceDNAplusmatrix/proteolysisproducts/reagents')
    clean('elution_purification','Sourcepostproteinaseelutionpurification;fullinternalsunreviewed')
    op('exonucleases','SourceRecJf/exonucleaseI treatment',S.DIGESTION,'SourceRecJfM0264/exonucleaseIM0293','Sourceprotected/unprocessedDNAclasses plusdegradedDNAfragmentsandnucleotides/reagents; no physicalinstantremovalorperfectPSprotection')
    primer=reagent('extension');op('primer_extension','SourceQ5primerextension',S.EXTENSION,'SourceQ5M0544/dNTPconditionsunassigned','SelectedPt-stallednewDNAandnonstalledcopies plusoriginalDNA/unextendedprimer/reagents; no predictedstopposition',(primer,))
    op('primer_exo','Source exonucleaseI excessprimerdigestion',S.DIGESTION,'SourceexonucleaseIM0293','ExtendedandoriginalDNAplusprimer-digestproducts/reagents; no interveningcleanup invented')
    first_reference, second_reference = lesion_pcr_reference()
    stalled = Scene()
    stalled.strand('selected stalled copy', first_reference.template.segments[:-1],
                   mod3='OH', label='INFERRED — stalled single-stranded copy before second ligation')
    stalled.note('selected stalled copy', 'The copied genomic span and exact stop position remain open.')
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
    op("second_ligation", "INFERRED — join the second adapter to a selected stalled copy",
       S.LIGATION, "Source T4 DNA ligase and PEG8000",
       "Second-adapter-ligated DNA plus other substrates and residual reaction material",
       (second,), state=adapted_strand)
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
    archive_source = 'Original GEO GSM8792837 and SRA SRX27665814, selected wild-type A549 replicate 1'
    instrument = g.input('paired_end_platform', 'MGISEQ-2000RS in the matched A549 archive',
                         K.CONDITION, source=archive_source)
    lib = g.product('library', 'Pt-seq genomic library at sequencing submission',
                    K.LIBRARY, state=x.state)
    g.react('identity', 'Submit the recovered genomic library for paired-end acquisition',
            S.GENERIC, ((x, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope(('identity', lib.id), run_source)
    g.declare_reviewed_scope(('genomic', instrument.id), archive_source)
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'), read_lengths={'Read 1': 150, 'Read 2': 150},
        deposited_reads=(A549_DEPOSIT,),
        limitation='The selected wild-type A549 cisplatin replicate lists MGISEQ-2000RS '
                   'and stores two fixed 150-base reads. Exact '
                   'sequencing-primer and index contacts remain open. During paired-read '
                   'processing, Trim Galore trims reads and the analysis excludes reads with '
                   'a 5′ SbfI site before alignment. The second adapter NN6 window has no '
                   'assigned identifier role in this genomic library.'))
    g.declare_reviewed_scope((
        'fragment', 'fragment_stock', 'model', 'model_spike', 'end_prep', 'end_prep_stock',
        'first_anneal', 'first_conditions', 'first_ligation', 'first_ligation_stock',
        'denature_first', 'denature_first_stock', 'input_split', 'anti_pt', 'ip_conditions',
        'antibody', 'protein_g', 'beads', 'ip_wash_condition', 'ip_wash',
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
    g.add_source_item(SourceItem('pending','HistoricalE7546/E7595modules/completeadapterligationandprimerlanding/readgeometry;sourcecitedIP/dedicationpredecessors','Main/SI/TableS1selectedscope read;no fullsource/absenceaudit/publicpromotion.'))
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a=ordering_oligo('first_u');b=ordering_oligo('first_b');c('TerminalPSbondkeepslastnucleotide',(a.sequence[-1],a.ps_after[-1]),('T',len(a.sequence)-2));c('Bterminalamineandphosphatepersist',(b.five_prime,b.three_prime),('P','NH2 C7'));c('SecondNNwindowhasunassignedmeaning',ordering_oligo('second_u').index_start,None);c('FirstadapterstemannealsbyScene',bool(first_adapter_scene().rows()),True)
    for bonds in ((-1,),(99,),(0,0)):
        try:OrderedDNA('AC',bonds);bad=False
        except ValueError:bad=True
        c('InvalidPSbondrejected '+str(bonds),bad,True)
    g=protocol_graph();c('Inputcontrolseparatestored',g.terminals['input_control'].disposition,Disposition.STORED);c('Primerdigestremainsuntilsecondligation',g.steps['denature_second'].inputs[0].material,'primer_exo_product');c('SecondPCRfollowedbysecondSbfIbeforecleanup',g.steps['sbf2'].inputs[0].material,'pcr2_product');c('NoPCRafterfinaldigest',g.steps['final_cleanup'].inputs[0].material,'sbf2_product');c('Unknownwholegeometrypreventspromotion',bool(g.publication_problems()),True)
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
    archive = Source(source.path.parent / 'sra-SRX27665814-full.xml',
                     'Original SRA XML for SRX27665814')
    if have(c, archive, label='Matched A549 SRA record'):
        record = ET.parse(archive.path)
        c("Archived A549 sample and instrument",
          (record.findtext(".//SAMPLE/IDENTIFIERS/EXTERNAL_ID[@namespace='GEO']"),
           record.findtext('.//PLATFORM/*/INSTRUMENT_MODEL')),
          ('GSM8792837', 'MGISEQ-2000RS'))
        read_stats = record.findall(f".//RUN[@accession='{A549_DEPOSIT.accession}']/Statistics/Read")
        c("Matched archive stores fixed-length paired reads",
          [(read.get('average'), read.get('stdev')) for read in read_stats],
          [(str(length), '0') for _, length in A549_DEPOSIT.reads])
    c.report()
if __name__=='__main__':selftest()
