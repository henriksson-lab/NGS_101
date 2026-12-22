"""PANDORA source-owned native pretreatment and historical-kit boundaries."""
from copy import deepcopy
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from protocol_model import role
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_graph import DetailView,Highlight,ProtocolGraph,MaterialKind,InputRole,StepKind,SequencingPlan,Terminal,Disposition
from illumina import P5, P7, TRUSEQ_READ2
import seqprimers as sp
TITLE='PANDORA-seq — pan-small-RNA sequencing'
NOTES='01_pandora_seq.html'
SOURCE='Shi et al., Nature Cell Biology(2021), <a href="https://doi.org/10.1038/s41556-021-00652-7">doi:10.1038/s41556-021-00652-7</a>; published PMC8236090 Methods RNA isolation/treatments/library preparation.'
SUMMARY='Pre-size-selected small RNA undergoes terminal repair and internal demethylation, then the source NEBNext E7330S adapter/RT/PCR route.'
CAVEAT = (
    "This model follows the PNK-first somatic route. The source also compares the "
    "reversed treatment order and uses SE75 for sperm-head libraries. E7330S is "
    "named for adapter ligation. The study's PCR Primer Cocktail and PCR Master Mix "
    "are identified by role. The historical vendor family names the SR and Index "
    "primers separately and uses the same PCR temperatures and step durations. "
    "The inferred library leaves the physical index width, member, kit lot and "
    "index acquisition open."
)
KIT_SOURCE = (
    "Shi et al. 2021 Methods, Small RNA library construction; NEB protocols.io "
    "t7qermw V.1 and its attached E7300 v5.0 (May 2018), pp. 8–9, 18; "
    "NEB E7330 v9.0 (July 2025), p. 20."
)
SR3_BASES = "AGATCGGAAGAGCACACGTCT"
SR5_BASES = "GUUCAGAGUUCUACAGUCCGACGAUC"
SR5_DNA = SR5_BASES.replace("U", "T")
SR_PCR_CONTACT = "GTTCAGAGTTCTACAGTCCGA"
RT_PRIMER = Construct((
    Segment("SR RT primer", revcomp(SR3_BASES), inferred=True),
), name="Inferred SR RT primer")
FORWARD = Construct((
    Segment("P5", P5, "p5", inferred=True),
    Segment("SR PCR annealing arm", SR_PCR_CONTACT, "r1", inferred=True),
), name="Inferred P5 SR PCR primer")
SAMPLE = feature("pandora.sample", "sample_index", "unknown")
REVERSE = Construct((
    Segment("P7", P7, "p7", inferred=True),
    role("Sample index span", molecular_feature=SAMPLE),
    Segment("Indexed PCR annealing arm", TRUSEQ_READ2, "r2", inferred=True),
), name="Inferred P7 indexed primer family")
SEQ_PRIMERS = (
    sp.custom("Read 1", "Inferred SR Read 1 contact", SR5_DNA, KIT_SOURCE,
              "NEB's SR library layout places the start immediately before the insert."),
    sp.TRUSEQ["I1"],
)


def library_copies(first_strand):
    forward = PrimerExtension(
        first_strand, FORWARD, len(SR_PCR_CONTACT),
        "The SR primer pairs to the copied 5′ SR adapter and supplies P5.",
    )
    reverse = PrimerExtension(
        forward.product("P5-bearing first PCR daughter"), REVERSE, len(SR3_BASES),
        "The indexed primer pairs to the copied 3′ adapter and supplies P7.",
    )
    library = Construct((
        FORWARD.segments[0],
        Segment("Read 1 arm", SR5_DNA, "r1", inferred=True),
        role("Small-RNA insert"),
        Segment("Read 1 trim-through arm", revcomp(TRUSEQ_READ2), "r2", inferred=True),
        *complement_segments(REVERSE.segments[:-1]),
    ), name="Inferred PANDORA-seq somatic library")
    if not PrimerExtension.matches_reference(
            reverse.product(), Construct(complement_segments(library.segments))):
        raise ValueError("Both inferred PANDORA library termini must come from the PCR copies")
    return library, forward, reverse


def oligos():
    return (
        "3′ SR adapter 5′-rApp" + SR3_BASES + "-NH2-3′",
        "5′ SR adapter 5′-" + "".join("r" + base for base in SR5_BASES) + "-3′",
        "SR RT primer 5′-" + RT_PRIMER.top() + "-3′",
        "SR PCR primer 5′-" + FORWARD.top()[:-1] + "*A-3′",
        "Indexed PCR primer family 5′-" + P7 + "[index span]" + TRUSEQ_READ2[:-1] + "*T-3′",
    )


def sr3_segment():
 return Segment('E7330S 3′ SR adapter', SR3_BASES, inferred=True)

def sr3_donor():
 sc = Scene()
 sc.strand('donor', [sr3_segment()], mod5='App', mod3='NH₂')
 sc.ligation_end('donor', 'E7330S 3′ SR adapter', kind='single-strand',
                 polarity='5-prime', owner='adapter',
                 text='Preadenylated adapter donor')
 return sc

def sr5_segment():
 return Segment('E7330S 5′ SR adapter', SR5_BASES, inferred=True, note='RNA oligonucleotide')


def sr5_donor():
 sc = Scene()
 sc.strand('donor', [sr5_segment()], mod3='OH')
 sc.ligation_end('donor', 'E7330S 5′ SR adapter', kind='single-strand',
                 polarity='3-prime', owner='adapter', text='Adapter 3′ OH')
 return sc


def rna_scene(label, *, repaired=False, demethylated=False):
 sc = Scene()
 context = ('small RNA; AlkB-treated, residual modification distribution unassigned'
            if demethylated else 'small RNA; internal modifications heterogeneous')
 sc.strand('RNA', [role(context)], label=label,
           mod5='P' if repaired else '', mod3='OH' if repaired else '')
 return sc


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 total=g.input('total_rna','isolated total RNA',MaterialKind.BIOLOGICAL,state=rna_scene('native total RNA'),primary=True)
 size=g.input('initial_page','15%ureaPAGE;15–50nt excision,diffusion4°C overnight,ethanol precipitation',MaterialKind.SELECTION)
 rna=g.product('small_rna','15–50nt RNA fraction before treatment',MaterialKind.MOLECULAR,state=rna_scene('preselected15–50nt RNA'))
 excluded=g.product('initial_offsize','RNA outside initial selected gel window',MaterialKind.WASTE)
 g.react('initial_size_select','Select15–50nt RNA before enzymatic treatment',StepKind.SELECTION,((total,InputRole.TEMPLATE),(size,InputRole.SELECTION)),(rna,excluded));g.discard(excluded,'Not included in excised source gel fraction; reduces intact tRNA/rRNA substrates for degradation artifacts.')
 pnk=g.input('pnk','T4PNK10U,1mMATP,50µL;37°C20min',MaterialKind.CATALYST)
 repaired=g.product('repaired_rna','PNK-treated RNA targets',MaterialKind.MOLECULAR,state=rna_scene('PNK-treated RNA',repaired=True))
 g.react('end_repair','Repair3′P/cyclic-P and add5′P',StepKind.END_REPAIR,((rna,InputRole.TEMPLATE),(pnk,InputRole.CATALYST)),(repaired,))
 recovery=g.input('pnk_recovery','Add500µLTRIzol;source RNA-isolation procedure',MaterialKind.SELECTION)
 clean=g.product('pnk_clean','RNA recovered afterPNK',MaterialKind.MOLECULAR,state=repaired.state)
 loss=g.product('pnk_waste','TRIzol phases/precipitation washes',MaterialKind.WASTE)
 g.react('recover_pnk','Isolate RNA between the selected treatments',StepKind.EXTRACTION,((repaired,InputRole.TEMPLATE),(recovery,InputRole.SELECTION)),(clean,loss));g.discard(loss,'Source RNA extraction phase/supernatant transfers; molecular partition unspecified.')
 alkb=g.input('alkb','AlkB4µg/ml,Fe/αKG/ascorbate,200ngRNA/50µL;37°C30min',MaterialKind.CATALYST)
 demeth=g.product('demethylated_rna','PNK/AlkB-treated RNA',MaterialKind.MOLECULAR,state=rna_scene('PNK/AlkB-treated RNA',repaired=True,demethylated=True))
 g.react('demethylate','Reduce internal methylation barriers withAlkB',StepKind.CHEMICAL_CONVERSION,((clean,InputRole.TEMPLATE),(alkb,InputRole.CATALYST)),(demeth,))
 ar=g.input('alkb_recovery','Add500µLTRIzol;RNA-isolation procedure',MaterialKind.SELECTION)
 recovered=g.product('treated_clean','recovered doubly treated RNA',MaterialKind.MOLECULAR,state=demeth.state)
 aw=g.product('alkb_waste','postAlkB extraction/precipitation fractions',MaterialKind.WASTE)
 g.react('recover_alkb','Isolate RNA afterAlkB treatment',StepKind.EXTRACTION,((demeth,InputRole.TEMPLATE),(ar,InputRole.SELECTION)),(recovered,aw));g.discard(aw,'Physically excluded source extraction/precipitation fractions.')
 second_size=g.input('library_page','Library Methods:PAGE15–45nt stripe,recoverRNA',MaterialKind.SELECTION)
 selected=g.product('library_rna','15–45nt treated RNA for library preparation',MaterialKind.MOLECULAR,state=recovered.state)
 off=g.product('library_offsize','RNA outside15–45nt excision',MaterialKind.WASTE)
 g.react('library_size_select','Reselect15–45nt RNA for source library preparation',StepKind.SELECTION,((recovered,InputRole.TEMPLATE),(second_size,InputRole.SELECTION)),(selected,off));g.discard(off,'Not present in excised library-preparation gel stripe.')
 a3=g.input('three_adapter','Inferred E7330S 3′ SR adapter',MaterialKind.ADAPTER,
            state=sr3_donor(), inferred=True, source=KIT_SOURCE)
 l3=g.input('three_ligation_system','Somatic 3′ adapter system; 70 °C 2 min, 25 °C 1 h',MaterialKind.CATALYST)
 native = selected.state.strands['RNA']
 donor = a3.state.strands['donor']
 ligated_three = Scene()
 ligated_three.strand('RNA', [*native.segs, *donor.segs],
                      label='3′-adapted RNA', mod5=native.mod5, mod3=donor.mod3)
 ligated_three.junction('RNA', native.segs[-1].name, donor.segs[0].name, 'RNA 3′ ligation')
 lig3 = g.product('three_ligated', '3′ adapter-ligated RNA',
                  MaterialKind.MOLECULAR, state=ligated_three)
 g.react('three_ligation','INFERRED — ligate the E7330S 3′ adapter before RT-primer annealing',StepKind.LIGATION,((selected,InputRole.TEMPLATE),(a3,InputRole.STRUCTURAL),(l3,InputRole.CATALYST)),(lig3,),geometry=AdapterLigationGeometry.known('single-strand', selected.state, a3.state, statement='Regional single-strand donor geometry inferred from the same catalogue number; 2021 lot unverified.'))
 primer=g.input('rt_primer', RT_PRIMER.name, MaterialKind.OLIGO,
                state=RT_PRIMER,inferred=True,source=KIT_SOURCE)
 anneal=g.input('anneal_conditions','75 °C 5 min, 37 °C 15 min and 15 °C 15 min',MaterialKind.CONDITION)
 ligated_strand = lig3.state.strands['RNA']
 annealed = Scene()
 annealed.strand('RNA', ligated_strand.segs, label=ligated_strand.label,
                 mod5=ligated_strand.mod5, mod3=ligated_strand.mod3)
 annealed.junction('RNA', native.segs[-1].name, donor.segs[0].name, 'RNA 3′ ligation')
 annealed.anneal('RT primer', RT_PRIMER.segments, to='RNA',
                 pair=('SR RT primer', 'E7330S 3′ SR adapter'),
                 label='Inferred SR RT-primer contact')
 primed=g.product('primer_annealed','3′-adapted RNA carrying the annealed RT primer',
                  MaterialKind.MOLECULAR,state=annealed,inferred=True)
 source_primer = 'Published PANDORA-seq Methods, Small RNA library construction and deep sequencing, line 331.'
 carried_primer=g.product('rt_primer_in_5_ligation','RT primer carried into the 5′ adapter reaction',
                          MaterialKind.OLIGO,state=primer.state,inferred=True)
 g.react('anneal_rt_primer','Add and anneal RT primer before 5′ adapter mix',StepKind.HYBRIDIZATION,
         ((lig3,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),(anneal,InputRole.CONDITION)),
         (primed,carried_primer),source=source_primer)
 a5=g.input('five_adapter','E7330S 5′ SR adapter inferred from vendor catalogue number',
            MaterialKind.ADAPTER,state=sr5_donor(),inferred=True)
 l5=g.input('five_ligation_system','Source5′adapter mix;70°C2min,25°C1h',MaterialKind.CATALYST)
 retained = primed.state.strands['RNA']
 donor = a5.state.strands['donor']
 two_adapter_rna = Scene()
 two_adapter_rna.strand('RNA', [*donor.segs, *retained.segs], mod3=retained.mod3,
                       label='RNA carrying both selected adapter arms')
 two_adapter_rna.junction('RNA', donor.segs[-1].name, retained.segs[0].name, 'RNA 5′ ligation')
 two_adapter_rna.junction('RNA', retained.segs[-2].name, retained.segs[-1].name, 'RNA 3′ ligation')
 adapted = deepcopy(two_adapter_rna)
 adapted.anneal('RT primer', RT_PRIMER.segments, to='RNA',
                pair=('SR RT primer', 'E7330S 3′ SR adapter'),
                label='Same inferred primer carried through 5′ ligation')
 dual=g.product('adapted_rna','two-adapter RNA/RT-primer population',MaterialKind.MOLECULAR,state=adapted)
 rtp_for_rt=g.product('rt_primer_in_rt','RT primer remaining in the same reaction after 5′ ligation',
                      MaterialKind.OLIGO,state=carried_primer.state,inferred=True)
 g.react('five_ligation','INFERRED adapter strands — ligate the 5′ adapter after RT-primer addition',
         StepKind.LIGATION,((primed,InputRole.TEMPLATE),(a5,InputRole.STRUCTURAL),
                            (carried_primer,InputRole.STRUCTURAL),(l5,InputRole.CATALYST)),
         (dual,rtp_for_rt),source=source_primer,geometry=AdapterLigationGeometry.known(
     'single-strand', primed.state, a5.state,
     statement='The matching 2025 E7330 manual supplies the RNA donor. Its 3′ OH joins '
               'the repaired small-RNA 5′ phosphate. The historical lot remains unassigned.'))
 rt=g.input('reverse_transcriptase','Source first-strand system;70°C2min,50°C1h',MaterialKind.CATALYST)
 source_five = two_adapter_rna.strands['RNA'].segs[0]
 copied_five = Segment('copy through the inferred 5′ SR adapter',
                       revcomp(source_five.top.replace('U','T')), inferred=True)
 first_strand = Construct((
     *RT_PRIMER.segments,
     role("Small-RNA insert"),
     copied_five,
 ), name='Inferred first cDNA reaching the 5′ adapter')
 ss = Scene()
 ss.strand('first cDNA', first_strand.segments, label=first_strand.name)
 cdna=g.product('first_strand','First-strand cDNA target including an inferred full-copy class',
                MaterialKind.MOLECULAR,state=ss,chemical_state=first_strand,inferred=True)
 residual = g.product('rt_rna', 'RNA templates after RT', MaterialKind.MOLECULAR,
                      state=two_adapter_rna)
 g.react('reverse_transcribe','INFERRED full-copy class — reverse-transcribe adapted small RNA',StepKind.REVERSE_TRANSCRIPTION,((dual,InputRole.TEMPLATE),(rtp_for_rt,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(cdna,residual));g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'RT does not consume RNA; the defining Methods does not assign a template-removal reaction here. Graph follows cDNA targets into PCR; RNA recovery is unresolved.'))
 pcr_source = 'Published PANDORA-seq Methods, Small RNA library construction and deep sequencing.'
 cocktail=g.input('pcr_primer_cocktail','Study PCR Primer Cocktail',MaterialKind.MOLECULAR,source=pcr_source)
 f=g.product('pcr_forward', FORWARD.name, MaterialKind.OLIGO, state=FORWARD, inferred=True, source=KIT_SOURCE)
 r=g.product('pcr_reverse', REVERSE.name, MaterialKind.OLIGO, state=REVERSE, inferred=True, source=KIT_SOURCE)
 g.react('inventory_pcr_cocktail','Identify both primer roles in the same PCR Primer Cocktail',
         StepKind.GENERIC,((cocktail,InputRole.TEMPLATE),),(f,r),changes_molecule=False,source=pcr_source)
 g.declare_reviewed_scope((cocktail.id,'inventory_pcr_cocktail'),pcr_source)
 g.annotate(Highlight(
     'inventory_pcr_cocktail', 'Study PCR cocktail and historical kit reagents',
     'The 2018 NEB E7330 protocol lists the SR primer and a separate index primer, with LongAmp Taq master mix. '
     'The study identifies E7330S as the adapter source and describes its PCR Primer Cocktail and PCR Master Mix '
     'without naming their formulations. The study reaction carries the two roles in its one cocktail.',
 ))
 mix=g.input('pcr_master_stock','Study PCR Master Mix',MaterialKind.MOLECULAR,source=pcr_source)
 pol=g.product('pcr_mix','Polymerase contribution of the study PCR Master Mix',MaterialKind.CATALYST)
 remaining_mix=g.product('pcr_master_stock_remainder','Other contributions of the same PCR Master Mix',MaterialKind.MOLECULAR)
 g.react('inventory_pcr_master','Identify contributions of the PCR Master Mix',StepKind.GENERIC,
         ((mix,InputRole.TEMPLATE),),(pol,remaining_mix),changes_molecule=False,source=pcr_source)
 g.declare_reviewed_scope((mix.id,'inventory_pcr_master'),pcr_source)
 library, forward_copy, reverse_copy = library_copies(first_strand)
 duplex = Scene.duplex(library.segments, label=library.name,
                       unpaired=tuple(part.name + "'" for part in library if part.is_role_token()))
 amp=g.product('amplified','Amplified PANDORA small-RNA library',
               MaterialKind.MOLECULAR,state=duplex,chemical_state=library,inferred=True,source=KIT_SOURCE)
 g.react('library_pcr','Amplify the first-strand cDNA and add the inferred P5 and P7 ends',
         StepKind.PCR,((cdna,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),
                       (pol,InputRole.CATALYST),(remaining_mix,InputRole.STRUCTURAL)),(amp,),
         source=KIT_SOURCE,geometry=StrandPCRGeometry(
             cdna.state, (PCRStrandContact('first cDNA', f.id, FORWARD, len(SR_PCR_CONTACT)),),
             'The first-strand target receives the forward primer. The reverse primer uses '
             'the first PCR daughter. The study index span and historical stocks remain open.'))
 g.annotate(DetailView('library_pcr', 'Inferred forward PCR contact',
                      forward_copy.statement, state=forward_copy.rows()))
 g.annotate(DetailView('library_pcr', 'Inferred reverse PCR contact on the first daughter',
                      reverse_copy.statement, state=reverse_copy.rows()))
 page=g.input('final_page','Source post-PCR PAGE purification; exact excision window unassigned',
              MaterialKind.SELECTION)
 lib=g.product('library','PAGE-purified PANDORA library',
               MaterialKind.LIBRARY,state=amp.state,chemical_state=library,inferred=True)
 waste=g.product('final_offsize','postPCR fractions outside selected gel band',MaterialKind.WASTE)
 g.react('purify_library','PAGE-purify source amplified library',StepKind.SELECTION,((amp,InputRole.TEMPLATE),(page,InputRole.SELECTION)),(lib,waste));g.discard(waste,'Outside physically excised postPCR gel band.')
 g.sequence(lib, SequencingPlan(
     library=library, primers=SEQ_PRIMERS, acquired_roles=('Read 1',),
     read_lengths={'Read 1': 50}, read_uses={'Read 1': 'include'},
     unassigned_roles=('Index 1 (i7)',),
     limitation=('The fixed ends and compatible entry are inferred from the matched NEBNext design. '
                 'The study index span, sample-index member and index acquisition remain open. '
                 'The sampled HeLa archive carries 15–44 nt insert reads and does not resolve the ends.'),
 ))
 g.declare_reviewed_scope(('total_rna','initial_page','initial_size_select','pnk','end_repair','pnk_recovery','recover_pnk','alkb','demethylate','alkb_recovery','recover_alkb','library_page','library_size_select','three_adapter','three_ligation_system','three_ligation','rt_primer','anneal_conditions','anneal_rt_primer','five_adapter','five_ligation_system','five_ligation','reverse_transcriptase','reverse_transcribe','pcr_forward','pcr_reverse','pcr_mix','library_pcr','final_page','purify_library','library'),SOURCE)
 return g.require_publishable()

PCR_PRIMER_EXCEPTIONS = {
    "library_pcr": "The original Methods names a PCR Primer Cocktail. The matching E7330S and "
    "historical kit-family oligos support fixed parts of the forward and indexed reverse orders. "
    "The study's reverse-primer index span has unknown width and member.",
}
