"""Kara2021 TrAEL-seq: native modified hairpins, USER precursor and source-qualified kit ends."""
from chemdraw import Construct,Scene,Segment,feature,revcomp
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind,InputRole,StepKind,SequencingPlan,Terminal,Disposition,DetailView
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer
from assembly_geometry import pcr_product
from illumina import NEBNEXT_UNIVERSAL_PRIMER, P7, TRUSEQ_READ1, TRUSEQ_READ2
from topology import HairpinTopology
import seqprimers as sp
TITLE='TrAEL-seq — native DNA3′-end sequencing'
NOTES='01_trael-seq.html'
SOURCE='Kara et al., PLOS Biology2021, <a href="https://doi.org/10.1371/journal.pbio.3000886">doi:10.1371/journal.pbio.3000886</a>; published Methods199–225/S2File; NEB E7645 manual v6.1_5/20.'
SUMMARY='TdT adds a variable1–4rA tail; activated biotin hairpin1 captures the native3′OH. Hairpin extension, fragmentation, streptavidin capture, on-bead end preparation/hairpin2 ligation and USER elution precede sample-index PCR.'
CAVEAT='The paper calls UltraII EndPrep blunting/polishing; the same named kit manual v6.1_5/20 explicitly describes end repair,5′phosphorylation and dA-tailing. The historical guide revision/lot used in each experiment is not identified, so the TA-compatible junction is a revision-qualified interpretation, not a publication-error claim. The dA drawing remains inferred. The USER panel shows the inferred arms for a fully cleaved target. The E7335S example supports a candidate full-ended library and productive primer contacts. The exact study index set, member and USER cleavage mixture remain open. Chemical rA range1–4 and computational removal of up to3T are different statements.'
UMI_FEATURE=feature('umi','umi','random')
INDEX_FEATURE=feature('trael_sample','sample_index','unknown',note='Kara et al. do not report the NEBNext index set or member; drawn with the E7335S Set 1 six-base window.')
ADAPTER2 = "GATCGGAAGAGCACACGTCTGAACTCCAGTCUUUUGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"
ADAPTER1 = ("NNNNNNNNAGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTU"
            "GCGCAGGCCATTGGCCTGCGCUACACTCTTTCCCTACACGACGCT")
ADAPTER1_TOPOLOGY = HairpinTopology(
    "TrAEL adapter 1", ADAPTER1, first_stem_start=18,
    second_stem_start=64, stem_length=23, colour="var(--c-r1)")
ADAPTER2_TOPOLOGY = HairpinTopology(
    "TrAEL adapter 2", ADAPTER2, first_stem_start=0,
    second_stem_start=35, stem_length=31, colour="var(--c-r2)")
def oligos():
    return ["<b>TrAEL adapter 1</b> — 5′-[rApp]NNNNNNNNAGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTUGCGCAGGCCATTGGCC[BtndT]GCGCUACACTCTTTCCCTACACGACGCT-3′",f"<b>Adapter 2</b> — 5′-[Phos]{ADAPTER2[:-1]}*{ADAPTER2[-1]}-3′"]

INDEX_REFERENCE = "NEB E7335S Set 1 primer table, Version 8.0_6/24 p. 5"
FORWARD = Construct((
    Segment("Universal primer P5 arm", NEBNEXT_UNIVERSAL_PRIMER[:-len(TRUSEQ_READ1)],
            "p5", inferred=True),
    Segment("Read 1 priming arm", TRUSEQ_READ1, "r1", inferred=True),
), name="NEBNext Universal PCR primer E7336A")
REVERSE = Construct((
    Segment("Index primer P7 arm", P7, "p7", inferred=True),
    Segment("E7335S Set 1 i7 window", "N" * 6, "cbc", placeholder=True, inferred=True,
            feature=INDEX_FEATURE),
    Segment("Reverse primer annealing region", TRUSEQ_READ2, "r2", inferred=True),
), name="NEBNext E7335S representative index primer")
RA_TAIL = Segment("Representative TdT 3′ tail", "AAA", inferred=True,
                  note="Three riboadenosines in the source-supported 1–4 distribution")
T_COPY = Segment("Copy of the representative TdT tail", "TTT", inferred=True)
ENDPREP_TAIL = Segment("Kit-compatible 3′ dA tail", "A", inferred=True)
FINAL_CAPTION = "Candidate E7335S amplicon of an unbarcoded capture adapter, with Read 1 entry"
READ_USES = {"Read 1": "extract_then_include"}
READ_SPECS_NOTE = (
    "The pipeline moves the first eight bases into the read identifier and removes up to three "
    "subsequent leading T bases before trimming and mapping. The first informative genomic "
    "base complements the last base 5′ of the break on the captured strand. The analysis retains "
    "this acquired polarity; the GLOE-seq convention used in the paper’s comparison inverts it."
)


def adapter1_parts():
 biotin=ADAPTER1.index('UGCGCAGGCCATTGGCC')+len('UGCGCAGGCCATTGGCC')
 if ADAPTER1[biotin]!='T':raise ValueError('Source biotin-dT position must retain its T base')
 return [Segment('UMI','N'*8,'umi',placeholder=True,feature=UMI_FEATURE),Segment('adapter1 before biotin-dT',ADAPTER1[8:biotin],note='U is deoxyuridine'),Segment('internal biotin-dT',ADAPTER1[biotin],note='source [BtndT]'),Segment('adapter1 after biotin-dT',ADAPTER1[biotin+1:],note='U is deoxyuridine')]

def adapter1_scene():
 sc=Scene();sc.strand('adapter1',adapter1_parts(),label='source hairpin1; two dU flank biotin-bearing loop',mod5='rApp');sc.ligation_end('adapter1','UMI',kind='single-strand',polarity='5-prime',owner='adapter',text='activated5′App');return sc

def adapter2_parts():
 return [Segment('Adapter 2 first stem arm',ADAPTER2[:31]),
         Segment('Adapter 2 dU4 loop',ADAPTER2[31:35],note='Four deoxyuridines'),
         Segment('Adapter 2 second stem arm',ADAPTER2[35:66]),
         Segment('Adapter 2 terminal 3′ dT',ADAPTER2[66:],
                 note='Preceded by the printed phosphorothioate bond')]


def adapter2_scene():
 parts=adapter2_parts()
 sc=Scene()
 sc.strand('adapter2',parts,label='Hairpin 2 with 31-base-pair stem and terminal dT',mod5='p')
 sc.ligation_end('adapter2',parts[-1].name,kind='cohesive',polarity='3-prime',
                 owner='adapter',text='Single 3′ dT')
 return sc

def end_state(*,tailed=False,tagged=False):
 sc=Scene();parts=[role('genomic DNA upstream of native 3′ OH')]
 if tailed:parts.append(RA_TAIL)
 if tagged:parts.extend(adapter1_parts())
 sc.strand('captured strand',parts,label='native capture strand',mod3='OH' if not tagged else '')
 if tagged:sc.junction('captured strand',RA_TAIL.name,'UMI','RNA-ligase capture')
 elif tailed:sc.ligation_end('captured strand',parts[-1].name,kind='single-strand',
                            polarity='3-prime',owner='substrate',text='Terminal 3′ OH on variable rA tail')
 return sc

def extended_state(*,fragmented=False):
 sc=Scene()
 span = 'Retained original genomic interval' if fragmented else 'Original genomic strand'
 complement = 'Retained genomic complementary copy' if fragmented else 'New genomic complementary copy'
 parts=[role(span),RA_TAIL,*adapter1_parts(),Segment('copied adapter1 prefix',revcomp(ADAPTER1[8:18])),Segment('copied UMI','N'*8,'umi',placeholder=True,feature=UMI_FEATURE),T_COPY,role(complement)]
 sc.strand('hairpin-connected DNA',parts,label='One covalent path through the original, hairpin 1 and Bst copy')
 return sc

def endprep_state(captured):
    prepared = Scene()
    capture = captured.strands["hairpin-connected DNA"].segs
    prepared.strand("hairpin-connected DNA", [*capture, ENDPREP_TAIL],
                    label="Retained capture molecule with inferred 3′ dA on the copied strand")
    prepared.ligation_end("hairpin-connected DNA", ENDPREP_TAIL.name, kind="cohesive",
                          polarity="3-prime", owner="substrate", text="Inferred 3′ dA")
    prepared.strand("carrier", [role("Independent salmon-sperm carrier DNA")],
                    label="Separate carrier population")
    return prepared


def dual_state(prepared):
    scene = Scene()
    capture = prepared.strands["hairpin-connected DNA"].segs
    adapter = adapter2_parts()
    scene.strand("capture construct", [*capture, *adapter],
                 label="Inferred covalent path through both hairpins")
    scene.junction("capture construct", ENDPREP_TAIL.name, adapter[0].name,
                   "Inferred copied-strand junction")
    scene.note("capture construct", "The printed stem-loop bodies are shown as a continuous path. "
               "Opposite-strand sealing and the full native fold remain unassigned.")
    scene.strand("carrier", [role("Independent carrier and ligation background")],
                 label="Separate carrier population")
    return scene


def opened_state():
    """Trace the two target strands after excision of both adapter loops."""
    adapter1_left, _biotin_loop, adapter1_right = ADAPTER1.split("U")
    adapter2_left, adapter2_right = ADAPTER2.split("UUUU")
    prefix_copy = revcomp(adapter1_left[8:ADAPTER1_TOPOLOGY.first_stem_start])
    sc = Scene()
    sc.strand("native target", [
        Segment("adapter 2 arm ending in dT", adapter2_right, "r2", inferred=True,
                note="The source oligo has a terminal C*T phosphorothioate bond."),
        role("original genomic strand toward native 3′ end"),
        RA_TAIL,
        Segment("retained UMI", "N" * 8, "umi", placeholder=True, feature=UMI_FEATURE),
        Segment("adapter 1 arm before first dU", adapter1_left[8:], "r1", inferred=True),
    ], label="inferred released strand carrying the native 3′ end")
    sc.junction("native target", "adapter 2 arm ending in dT",
                "original genomic strand toward native 3′ end", "inferred ligation boundary")
    sc.strand("copied target", [
        Segment("adapter 1 arm beyond second dU", adapter1_right, "r1", inferred=True),
        Segment("copy of unpaired adapter 1 prefix", prefix_copy, inferred=True),
        Segment("copied UMI", "N" * 8, "umi", placeholder=True, feature=UMI_FEATURE),
        T_COPY,
        role("genomic complementary copy"),
        ENDPREP_TAIL,
        Segment("adapter 2 arm before dU4", adapter2_left, "r2", inferred=True),
    ], label="inferred released copy and readout lineage")
    sc.junction("copied target", ENDPREP_TAIL.name,
                "adapter 2 arm before dU4", "inferred ligation boundary")
    sc.note("native target", "Separate strand paths of one candidate duplex after "
                             "USER removal of adapter 1's biotin-bearing loop and "
                             "adapter 2's dU4 loop. Native cleavage completeness is unassigned.")
    sc.strand("possible carrier", [
        role("possible co-eluted carrier and incompletely cleaved products")],
        label="independent possible background")
    return sc


def primer_geometry(opened):
    copied = opened.strands["copied target"].segs
    template = Construct(copied, name="Inferred USER-opened target duplex")
    return PCRGeometry.exact(
        template, PCRPrimer(FORWARD.name, FORWARD.top(), anneal_nt=len(TRUSEQ_READ1), inferred=True),
        PCRPrimer(REVERSE.name, REVERSE.top(), anneal_nt=32, inferred=True),
        statement="Positive contacts on the two USER-opened hairpin arms for the E7335S example. "
                  "The universal primer pairs through 33 bases on the original strand. The indexed "
                  "primer contacts the 31-base adapter 2 arm and the adjacent copied-strand dA, leaving its 5′ GT "
                  "and the index/P7 tail outside the annealed interval.",
    )


def post_pcr_state(opened, geometry):
    amplicon = pcr_product(geometry, FORWARD, REVERSE,
                           name="Inferred E7335S TrAEL amplicon", whole_placeholders=True)
    view = Scene.duplex(
        list(amplicon), label="Full-ended E7335S example from the retained target",
        unpaired=tuple(part.name + "'" for part in amplicon if part.is_role_token()))
    for strand in opened.strands.values():
        view.strand(strand.name, strand.segs, mod5=strand.mod5, mod3=strand.mod3,
                    label="Possible PCR carryover: " + strand.label)
    return view, amplicon


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 dna=g.input('native_dna','agarose-embedded DNA with native3′OH ends',MaterialKind.BIOLOGICAL,state=end_state(),primary=True)
 tdt=g.input('tdt','TdT plus ATP',MaterialKind.CATALYST)
 tailed=g.product('tailed','variable1–4rA-tailed3′ ends',MaterialKind.MOLECULAR,state=end_state(tailed=True))
 g.react('tail','TdT/ATP37°C2h in agarose plugs',StepKind.TAILING,((dna,InputRole.TEMPLATE),(tdt,InputRole.CATALYST)),(tailed,))
 exchange_source = 'Kara et al., published Methods, Tailing and ligation (PMC8021198 line 217)'
 exchange = g.input('rna_ligase_buffer_exchange', 'Tris rinse and ligase-buffer equilibration of the plug',
                    MaterialKind.CONDITION, source=exchange_source)
 ligation_ready = g.product('ligation_ready_plug', 'Buffer-equilibrated plug bearing native rA-tailed ends',
                            MaterialKind.MOLECULAR,state=tailed.state)
 rinse = g.product('tailing_plug_rinse', 'Liquids removed during the pre-ligation plug exchange',
                   MaterialKind.WASTE)
 g.react('exchange_tailing_buffer','Rinse the tailed plug and equilibrate it in the adapter-1 ligation buffer',
         StepKind.CLEANUP,((tailed,InputRole.TEMPLATE),(exchange,InputRole.CONDITION)),
         (ligation_ready,rinse),changes_molecule=False,source=exchange_source)
 g.discard(rinse,'Physically removed rinse and equilibration liquids. Molecular composition is unassigned.')
 g.declare_reviewed_scope((exchange.id,'exchange_tailing_buffer'),exchange_source)
 a1=g.input('adapter1','source5′adenylated internal-biotin hairpin1',MaterialKind.ADAPTER,state=adapter1_scene())
 rl=g.input('rna_ligase','T4 RNA ligase2 truncatedKQ/PEG',MaterialKind.CATALYST)
 tagged=g.product('tagged','adapter1-linked native capture strand',MaterialKind.MOLECULAR,state=end_state(tailed=True,tagged=True))
 ligate1_condition=g.input('ligate1_condition','25 °C overnight',MaterialKind.CONDITION)
 g.react('ligate1','Ligate the activated hairpin 1 to the rA-tailed 3′ end',StepKind.LIGATION,((ligation_ready,InputRole.TEMPLATE),(a1,InputRole.STRUCTURAL),(rl,InputRole.CATALYST),(ligate1_condition,InputRole.CONDITION)),(tagged,),geometry=AdapterLigationGeometry.known('single-strand',ligation_ready.state,a1.state,statement='Source rA-tailed3′OH joins activated5′App hairpin1.'))
 wash=g.input('plug_wash','three Tris washes plus overnight plug wash',MaterialKind.SELECTION)
 washed=g.product('washed','washed capture-tagged plug DNA',MaterialKind.MOLECULAR,state=tagged.state);waste=g.product('free_a1','unligated adapter1/plug-wash material',MaterialKind.WASTE)
 g.react('wash_plug','Wash plug extensively after capture ligation',StepKind.CLEANUP,((tagged,InputRole.TEMPLATE),(wash,InputRole.SELECTION)),(washed,waste));g.discard(waste,'Source plug-wash fraction; no complete depletion claim.')
 agarase=g.input('agarase','beta-agarase after65°C melting/42°C incubation',MaterialKind.CATALYST)
 agarose_conditions=g.input('agarose_conditions','source65°C melt/42°C agarase-buffer conditions',MaterialKind.CONDITION)
 released=g.product('released','agarose-free adapter1-linked DNA',MaterialKind.MOLECULAR,state=tagged.state)
 g.react('remove_agarose','Melt plug and beta-agarase digest42°C1h',StepKind.EXTRACTION,((washed,InputRole.TEMPLATE),(agarase,InputRole.CATALYST),(agarose_conditions,InputRole.CONDITION)),(released,))
 ethanol=g.input('ethanol','NH4OAc/ethanol precipitation conditions',MaterialKind.CONDITION)
 recovered=g.product('recovered','precipitated adapter1-linked DNA',MaterialKind.MOLECULAR,state=tagged.state);w=g.product('precip_waste','pre-Bst precipitation supernatant',MaterialKind.WASTE)
 g.react('precipitate1','Ethanol precipitate released DNA',StepKind.CLEANUP,((released,InputRole.TEMPLATE),(ethanol,InputRole.CONDITION)),(recovered,w));g.discard(w,'Physical precipitation fraction.')
 bst=g.input('bst','Bst2.0 WarmStart',MaterialKind.CATALYST)
 filled=g.product('filled','hairpin-extended capture DNA',MaterialKind.MOLECULAR,state=extended_state())
 g.react('extend_hairpin','Bst extension65°C30min across UMI/rA/genomic template',StepKind.EXTENSION,((recovered,InputRole.TEMPLATE),(bst,InputRole.CATALYST)),(filled,))
 rec2=g.product('recovered2','precipitated extended DNA in130µlTE',MaterialKind.MOLECULAR,state=filled.state);w2=g.product('precip2_waste','post-Bst precipitation supernatant',MaterialKind.WASTE)
 g.react('precipitate2','Ethanol precipitate after Bst extension',StepKind.CLEANUP,((filled,InputRole.TEMPLATE),(ethanol,InputRole.CONDITION)),(rec2,w2));g.discard(w2,'Physical precipitation fraction.')
 sonication=g.input('sonication','CovarisE220 source sonication settings',MaterialKind.CONDITION)
 fragmented=g.product('fragmented','sonicated biotin-tagged fragments and other DNA',MaterialKind.MOLECULAR,state=extended_state(fragmented=True))
 g.react('sonicate','Fragment extended capture DNA',StepKind.FRAGMENTATION,((rec2,InputRole.TEMPLATE),(sonication,InputRole.CONDITION)),(fragmented,))
 beads=g.input('beads','MyOne streptavidinC1',MaterialKind.SELECTION)
 captured=g.product('captured','washed bead-bound biotin capture fragments',MaterialKind.MOLECULAR,state=fragmented.state);uncaptured=g.product('uncaptured','unbound DNA and capture-wash material',MaterialKind.WASTE)
 g.react('capture','Bind biotin fragments and wash with salt/TE',StepKind.AFFINITY_CAPTURE,((fragmented,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(captured,uncaptured));g.discard(uncaptured,'Source binding supernatant/washes; exact species partition unassigned.')
 prep=g.input('endprep_mix','NEBNext UltraII EndPrep named in paper; v6.1_5/20 kit interpretation',MaterialKind.CATALYST)
 carrier=g.input('carrier','1ng sonicated salmon-sperm carrier DNA',MaterialKind.MOLECULAR)
 prepared=g.product('prepared','INFERRED—TA-compatible on-bead end-prepared DNA plus carrier',MaterialKind.MOLECULAR,state=endprep_state(captured.state))
 g.react('endprep','On-bead EndPrep20°C30min/65°C30min; historical kit revision unassigned',StepKind.END_REPAIR,((captured,InputRole.TEMPLATE),(prep,InputRole.CATALYST),(carrier,InputRole.SPIKE_IN)),(prepared,))
 a2=g.input('adapter2','source5′P hairpin2 with dU4 and terminal*T',MaterialKind.ADAPTER,state=adapter2_scene());ligase=g.input('ligase2','UltraII ligation mix/enhancer',MaterialKind.CATALYST)
 dual=g.product('dual','bead-bound two-hairpin capture DNA plus ligation mixture',MaterialKind.MOLECULAR,state=dual_state(prepared.state),inferred=True)
 g.react('ligate2','INFERRED—TA-compatible adapter2 ligation20°C30min',StepKind.LIGATION,((prepared,InputRole.TEMPLATE),(a2,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),(dual,),geometry=AdapterLigationGeometry.known('cohesive',prepared.state,a2.state,statement='Source adapter2 has one3′T outside its31bp stem. Source-named kit EndPrep dA activity described by May2020 manual; exact historical kit revision remains unassigned.'))
 salt=g.input('bead_wash','source salt and0.1×TE bead washes',MaterialKind.SELECTION)
 clean=g.product('clean','washed bead-bound two-adapter material',MaterialKind.MOLECULAR,state=dual.state);dimers=g.product('ligation_waste','ligation supernatant/adapter2 homodimer-containing wash fraction',MaterialKind.WASTE)
 g.react('wash_beads','Discard ligation mix and wash beads',StepKind.CLEANUP,((dual,InputRole.TEMPLATE),(salt,InputRole.SELECTION)),(clean,dimers));g.discard(dimers,'Source ligation supernatant and bead washes; no total carrier depletion assumed.')
 user=g.input('user','USER enzyme',MaterialKind.CATALYST)
 elution_source = 'Kara et al. published Methods, Library preparation, PMC8021198 line 221'
 elution_buffer = g.input('user_elution_buffer', 'TE buffer for USER incubation and eluate collection',
                          MaterialKind.CONDITION, source=elution_source)
 retained = clean
 fractions = []
 for run in (1, 2):
  treated = g.product(f'user_treated_{run}', 'USER-treated bead suspension',
                      MaterialKind.MOLECULAR, state=opened_state(), inferred=True)
  digest = f'user_digest_{run}'
  g.react(digest, 'INFERRED retained arms — cleave USER-sensitive adapter regions',
          StepKind.DIGESTION, ((retained, InputRole.TEMPLATE), (user, InputRole.CATALYST),
                               (elution_buffer, InputRole.CONDITION)), (treated,), source=elution_source)
  fraction = g.product(f'user_eluate_{run}', f'Collected USER eluate {run}',
                       MaterialKind.MOLECULAR, state=treated.state, inferred=True)
  retained = g.product(f'user_residual_beads_{run}', f'Residual bead fraction after collection {run}',
                       MaterialKind.MOLECULAR)
  extraction = f'user_collect_{run}'
  g.react(extraction, f'Collect USER eluate {run} separately from the beads',
          StepKind.EXTRACTION, ((treated, InputRole.TEMPLATE), (elution_buffer, InputRole.CONDITION)),
          (fraction, retained), changes_molecule=False, source=elution_source)
  fractions.append(fraction)
  g.declare_reviewed_scope((digest, extraction), elution_source)
 g.mark_terminal(Terminal(retained.id, Disposition.UNRESOLVED,
                          reason='Later handling and composition of the residual beads are unassigned.'))
 opened=g.product('opened','Combined two USER eluates',MaterialKind.MOLECULAR,state=fractions[0].state,inferred=True)
 g.react('user_elute', 'Combine the two separately recovered USER eluates', StepKind.POOL,
         tuple((fraction, InputRole.TEMPLATE) for fraction in fractions), (opened,),
         changes_molecule=False, source=elution_source)
 g.declare_reviewed_scope((elution_buffer.id,), elution_source)
 aliquot=g.input('aliquot_amounts','source1.25µl testPCR and21µl mainPCR aliquots',MaterialKind.CONDITION)
 test_input=g.product('test_input','testPCR aliquot',MaterialKind.MOLECULAR,state=opened.state);main_input=g.product('main_input','mainPCR aliquot',MaterialKind.MOLECULAR,state=opened.state)
 g.react('aliquot','Separate test and main USER-eluate inputs',StepKind.PARTITION,((opened,InputRole.TEMPLATE),(aliquot,InputRole.CONDITION)),(test_input,main_input))
 pcr_source = "Published TrAEL-seq Methods, Library amplification (PMC8021198 line 223)"
 program = g.input('pcr_program', '98 °C for 30 s, cycles of 98 °C for 10 s and 65 °C '
                   'for 75 s, then 65 °C for 5 min', MaterialKind.CONDITION, source=pcr_source)
 g.declare_reviewed_scope((program.id,),pcr_source)
 pcr_reagents = {}
 for branch, primer_volume, mix_volume in (('test', '0.4', '5'), ('main', '2', '25')):
  forward = g.input(branch+'_forward', 'NEBNext Universal PCR primer',
                    MaterialKind.OLIGO, state=FORWARD, inferred=True, source=f"{pcr_source}; {INDEX_REFERENCE}")
  reverse = g.input(branch+'_reverse', 'NEBNext Index primer (Set 1 family; the paper does not report which member)',
                    MaterialKind.OLIGO, state=REVERSE, inferred=True, source=f"{pcr_source}; {INDEX_REFERENCE}")
  mix = g.input(branch+'_q5', 'Ultra II Q5 PCR master mix',
                MaterialKind.MOLECULAR, source=pcr_source)
  volumes = g.input(branch+'_volumes', f'{primer_volume} µl of each primer and {mix_volume} µl master mix',
                    MaterialKind.CONDITION, source=pcr_source)
  enzyme = g.product(branch+'_q5_enzyme', 'Polymerase in this master mix aliquot',
                     MaterialKind.CATALYST)
  components = g.product(branch+'_q5_components', 'Other components of this master mix aliquot',
                         MaterialKind.MOLECULAR)
  inventory = branch+'_q5_inventory'
  g.react(inventory, 'Identify co-present Q5 master mix contributions', StepKind.GENERIC,
          ((mix,InputRole.TEMPLATE),),(enzyme,components),changes_molecule=False,
          source=pcr_source)
  g.declare_reviewed_scope((forward.id,reverse.id,mix.id,volumes.id,inventory),pcr_source)
  pcr_reagents[branch] = ((forward,InputRole.STRUCTURAL),(reverse,InputRole.STRUCTURAL),
                         (enzyme,InputRole.CATALYST),(components,InputRole.STRUCTURAL),
                         (volumes,InputRole.CONDITION))
 test_geometry = primer_geometry(test_input.state)
 test_cycles=g.input('test_pcr_cycles','18 cycles',MaterialKind.CONDITION,source=pcr_source)
 g.declare_reviewed_scope((test_cycles.id,),pcr_source)
 test_amp=g.product('test_amp','Test amplification for Bioanalyzer cycle choice',MaterialKind.MOLECULAR,state=post_pcr_state(test_input.state, test_geometry)[0])
 g.react('test_pcr','Amplify a test aliquot to choose the cycle count',StepKind.PCR,
         ((test_input,InputRole.TEMPLATE),*pcr_reagents['test'],
          (program,InputRole.CONDITION),(test_cycles,InputRole.CONDITION)),(test_amp,),
         geometry=test_geometry)
 test_beads=g.input('test_beads','AMPure XP test cleanup',MaterialKind.SELECTION)
 test_clean=g.product('test_clean','Purified test PCR eluate',MaterialKind.MOLECULAR,state=test_amp.state)
 test_waste=g.product('test_waste','Non-retained test PCR cleanup fraction',MaterialKind.WASTE)
 g.react('clean_test','Recover test PCR product by AMPure XP cleanup',StepKind.CLEANUP,
         ((test_amp,InputRole.TEMPLATE),(test_beads,InputRole.SELECTION)),(test_clean,test_waste))
 g.discard(test_waste,'Physical test cleanup fraction.')
 test_sample=g.product('test_sample','One microlitre of cleaned test PCR eluate',
                       MaterialKind.MOLECULAR,state=test_clean.state)
 test_remainder=g.product('test_remainder','Remaining test PCR eluate',
                          MaterialKind.MOLECULAR,state=test_clean.state)
 g.react('sample_test','Withdraw the Bioanalyzer test aliquot',StepKind.SPLIT,
         ((test_clean,InputRole.TEMPLATE),),(test_sample,test_remainder),changes_molecule=False)
 g.mark_terminal(Terminal(test_remainder.id,Disposition.UNRESOLVED,
                          reason='Subsequent use of the remaining test eluate is unassigned.'))
 trace=g.product('test_trace','High sensitivity Bioanalyzer test assessment',MaterialKind.QC)
 choice=g.product('cycle_choice','Main PCR cycle count selected from the test assessment',
                  MaterialKind.CONDITION)
 test_chip=g.input('test_bioanalyzer','Agilent High Sensitivity DNA chip 5067-4626',
                   MaterialKind.CONDITION)
 g.react('assess_test','Assess the test eluate and choose the production cycle count',
         StepKind.GENERIC,((test_sample,InputRole.TEMPLATE),(test_chip,InputRole.CONDITION)),
         (trace,choice),changes_molecule=False)
 g.mark_terminal(Terminal(trace.id,Disposition.QC,reason='Analytical branch used to inform production PCR.'))
 main_geometry = primer_geometry(main_input.state)
 amplified_view, amplified_reference = post_pcr_state(main_input.state, main_geometry)
 amp=g.product('amplified','main amplified capture-library mixture',MaterialKind.LIBRARY,state=amplified_view)
 g.react('indexed_pcr','Add the sample index and flow-cell ends by PCR',StepKind.PCR,
         ((main_input,InputRole.TEMPLATE),*pcr_reagents['main'],(program,InputRole.CONDITION),
          (choice,InputRole.CONDITION)),(amp,),
         geometry=main_geometry)
 ampure=g.input('ampure','AMPureXP',MaterialKind.SELECTION)
 clean1=g.product('clean1','first40µl-bead cleanup eluate26µl',MaterialKind.LIBRARY,state=amp.state);w1=g.product('waste1','firstAMPure non-retained fraction',MaterialKind.WASTE)
 g.react('cleanup1','First40µlAMPure cleanup; elute26µl',StepKind.CLEANUP,((amp,InputRole.TEMPLATE),(ampure,InputRole.SELECTION)),(clean1,w1));g.discard(w1,'Physical first cleanup fraction.')
 selected = g.product('cleanup2_input', '25 µL of first AMPure eluate', MaterialKind.MOLECULAR,
                      state=clean1.state)
 remainder = g.product('cleanup1_remainder', 'Untransferred first AMPure eluate',
                       MaterialKind.MOLECULAR, state=clean1.state)
 g.react('allocate_cleanup2', 'Transfer 25 µL of first eluate to the second cleanup', StepKind.SPLIT,
         ((clean1, InputRole.TEMPLATE),), (selected, remainder), changes_molecule=False)
 g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED, 'The published method gives no later fate.'))
 second_beads = g.input('cleanup2_beads', 'Fresh 20 µL AMPure XP for the second cleanup',
                        MaterialKind.SELECTION, source=pcr_source)
 second_elution = g.input('cleanup2_buffer', '11 µL 0.1× TE elution',
                          MaterialKind.CONDITION, source=pcr_source)
 eluate = g.product('cleanup2_eluate', 'Second AMPure eluate', MaterialKind.MOLECULAR, state=selected.state)
 w3 = g.product('waste2', 'Second AMPure non-retained fraction', MaterialKind.WASTE)
 g.react('cleanup2', 'Second AMPure cleanup and elution', StepKind.CLEANUP,
         ((selected, InputRole.TEMPLATE), (second_beads, InputRole.SELECTION),
          (second_elution, InputRole.CONDITION)), (eluate, w3), source=pcr_source)
 g.declare_reviewed_scope((second_beads.id, second_elution.id),pcr_source)
 g.discard(w3, 'Physical second cleanup fraction.')
 qc_source = "Kara et al. 2021, Library amplification, PMC8021198 JATS lines 223–225"
 kapa_source = "KAPA Library Quantification Kit KR0405 v8.17, Product Description and kit codes."
 premix = g.input('quantity_primer_mix', 'KAPA Library Quantification Primer Premix targeting P5 and P7',
                  MaterialKind.MOLECULAR, source=kapa_source)
 g.declare_reviewed_scope((premix.id,), kapa_source)
 sizing = g.product('sizing_aliquot', 'Analytical material for Bioanalyzer sizing',
                    MaterialKind.QC, state=eluate.state)
 quantity = g.product('quantity_aliquot', 'Analytical material for KAPA qPCR quantification',
                      MaterialKind.QC, state=eluate.state)
 library = g.product('library', amplified_reference.name, MaterialKind.LIBRARY, state=eluate.state)
 g.react('allocate_final_qc', 'Reserve analytical material for final library QC', StepKind.SPLIT,
         ((eluate, InputRole.TEMPLATE),), (sizing, quantity, library), changes_molecule=False)
 for key, aliquot, assay in (
     ('size', sizing, 'Agilent Bioanalyzer High Sensitivity DNA chip 5067-4626'),
     ('quantity', quantity, 'Roche KAPA KK4835 qPCR against separately measured standards'),
 ):
  instrument = g.input(key+'_assay', assay, MaterialKind.CONDITION, source=qc_source)
  measured = g.product(key+'_final_qc', 'Measured analytical library material', MaterialKind.QC)
  assay_inputs = ((aliquot, InputRole.TEMPLATE), (instrument, InputRole.CONDITION))
  if key == 'quantity':
   assay_inputs += ((premix, InputRole.STRUCTURAL),)
  g.react(key+'_measure', 'Measure the analytical library aliquot', StepKind.GENERIC,
          assay_inputs, (measured,),
          changes_molecule=False,source=qc_source)
  g.mark_terminal(Terminal(measured.id,Disposition.QC,'Separate analytical material.'))
  g.declare_reviewed_scope((instrument.id,key+'_measure'),qc_source)
 run_source = "Kara et al. 2021, published Methods, PMC8021198 JATS line 225"
 platform = g.input('run_platform', 'Illumina MiSeq single-read 50 or NextSeq 500 High Output single-end 75',
                    MaterialKind.CONDITION, source=run_source)
 submitted = g.product('submitted_library', 'Indexed TrAEL-seq library submitted for sequencing',
                       MaterialKind.LIBRARY, state=library.state)
 g.react('submit_library', 'Submit the retained library for a reported single-end run',
         StepKind.GENERIC, ((library, InputRole.TEMPLATE), (platform, InputRole.CONDITION)),
         (submitted,), changes_molecule=False, source=run_source)
 g.declare_reviewed_scope((platform.id, 'submit_library', submitted.id), run_source)
 g.sequence(submitted,SequencingPlan(library=amplified_reference,
                                 primers=(sp.SeqPrimer("Read 1", "Compatible TruSeq Read 1", TRUSEQ_READ1),),
                                 acquired_roles=("Read 1",),
                                 read_uses=READ_USES,
                                 limitation='The paper reports 50-base MiSeq or 75-base NextSeq 500 single-end sequencing. The compatible Read 1 contact and the E7335S build are inferred. Exact sequencing-primer stock, i7 member and index acquisition remain open.'))
 g.declare_reviewed_scope(('native_dna','tdt','tail','tailed','adapter1','rna_ligase','ligate1','ligate1_condition','tagged','plug_wash','wash_plug','washed','agarase','agarose_conditions','remove_agarose','released','ethanol','precipitate1','recovered','bst','extend_hairpin','filled','precipitate2','recovered2','sonication','sonicate','fragmented','beads','capture','captured','endprep_mix','endprep','carrier','prepared','adapter2','ligase2','ligate2','dual','bead_wash','wash_beads','clean','user','user_elute','opened','aliquot_amounts','aliquot','test_input','main_input','test_pcr','test_amp','test_beads','clean_test','sample_test','test_bioanalyzer','assess_test','cycle_choice','indexed_pcr','amplified','ampure','cleanup1','clean1','allocate_cleanup2','cleanup2','allocate_final_qc','library'),SOURCE)
 return g.require_publishable()
