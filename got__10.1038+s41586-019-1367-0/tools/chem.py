from protocol_handoff import declare_input_origin
"""Vendor-revision-owned native molecular declaration."""
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from protocol_model import molecule, role
from protocol_graph import ProtocolGraph, MaterialKind as M, InputRole as I, StepKind as K, SequencingPlan, Disposition, Terminal, SourceDiscrepancy, SourceClaim, AnnotationSlot
from pcr import PCRGeometry, PCRPrimer
from adapter_ligation import AdapterLigationGeometry
import seqprimers as sp
SEQ_PRIMERS=()
SEQUENCING_INTRO=''
SHOW_READ_CONTENT=False
def recover(g,key,template,label,state=None,kind=M.MOLECULAR):
 reagent=g.input(key+'_selection',label,M.SELECTION)
 kept=g.product(key+'_retained','recovered '+template.label,kind,state=template.state if state is None else state)
 waste=g.product(key+'_waste','physically removed supernatant/washes or excluded bead fraction',M.WASTE)
 g.react(key,label,K.CLEANUP,((template,I.TEMPLATE),(reagent,I.SELECTION)),(kept,waste),changes_molecule=False)
 g.discard(waste,'Physical non-retained fraction; complete species-specific depletion is not inferred.')
 return kept

def pcr(g,key,template,state,label,forward,reverse,polymerase,symmetric=False,geometry=None,*,program=None):
 product=g.product(key+'_product',label+' product',M.MOLECULAR,state=state)
 residual=g.product(key+'_residual','original-template and other co-carried molecular classes; recovery unassigned',M.MOLECULAR,state=template.state)
 inputs=[(template,I.TEMPLATE),(forward,I.STRUCTURAL),(polymerase,I.CATALYST)]
 if reverse is not None:inputs.insert(2,(reverse,I.STRUCTURAL))
 if program is not None:inputs.append((program,I.CONDITION))
 g.react(key,label,K.PCR,inputs,(product,residual),geometry=geometry or PCRGeometry.unavailable(template.state,reason='Actual incoming native precursor is shown; first-cycle/end geometry remains unvalidated. Completed library is a separate output.',symmetric_species=symmetric))
 g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'PCR does not chemically erase original templates or physically purify co-carried polymers; later recovery is unassigned.'))
 return product


from chemdraw import oligo
FINAL_LIBRARY=None
SEQUENCING_UNAVAILABLE=''
SOURCE_LIMITATION='Native selected kit/version/end geometry and complete sequencing-primer landing remain unassigned within this bounded pass.'
def population(*rows):
 sc=Scene()
 for key,parts,label in rows:sc.strand(key,tuple(parts),label=label)
 return sc
def mol(label,*parts):return population(('molecule',parts,label))
def finish(g,x,key,label,reads):
 lib=g.product(key,label,M.LIBRARY,state=x.state)
 g.react(key+'_retain','Retain '+label,K.GENERIC,((x,I.TEMPLATE),),(lib,),changes_molecule=False)
 g.sequence(lib,SequencingPlan(limitation=SOURCE_LIMITATION,**reads))
 return lib
def manual_scope(g):
 # This protocol-owned graph explicitly enumerates the inspected native stages.
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
import illumina
SOURCE_OLIGO_EXCEPTIONS={'locus_primer':'PublishedSupplementTable5 gives selectedzero-stagger handle andCALR target in separate rows; concatenation is the table-defined primer assembly, components independently source-tested.'}
TITLE='GoT — native linear targeted transcript genotyping'
NOTES='01_got.html'
SOURCE='Nam et al. Nature2019 doi:10.1038/s41586-019-1367-0; associated author manuscript PMC6782071 Methods GoT/CircularizationGoT; originalSupplementTable5.'
SUMMARY = ("The view starts after native 10x 3′ v2 cDNA amplification and physical allocation "
           "of separate genotype and expression aliquots. Earlier bead-primed reverse "
           "transcription supplies the cell barcode and UMI retained in the amplified cDNA. "
           "Target enrichment and index PCR preserve those identifiers in the genotype library.")
CAVEAT='Selected linear3′v2 route, not a combined3′v2/v3/5′ reagent design. Native 10x ordered ends and barcode members are unassigned; source recovered first-strand RNA/DNA populations remain distinct from amplified copies. Circularization and Gibson alternatives are source-known separate experiments summarized explicitly below, with disputed handle assignments retained and full native geometry deferred.'
CELL=feature('cell_barcode','cell_barcode','whitelist',whitelist='native10x3primev2 selected chemistry; members unassigned')
UMI=feature('umi','umi','random')
INDEX=feature('library_index','sample_index','unknown')
P5=illumina.P5
RPI='GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA'
STAGGER='CACCCGAGAATTCCA'
CALR='GCAGCAGAGAAACAAATGAAGGAC'
def native_state(stage):
 return population(
     ('cDNA', (
         role('native 10x end A; ' + stage),
         role('Chromium 3′ v2 cell barcode', length_bp=16, molecular_feature=CELL),
         role('Chromium 3′ v2 UMI', length_bp=10, molecular_feature=UMI),
         role('native target-bearing cDNA'),
         role('native 10x end B'),
     ), 'actual ' + stage + ' DNA class'),
     ('residual', (
         role('possible original RNA, original ssDNA, primers and non-target products; partition unresolved'),
     ), 'independent carried native populations'),
 )
def targeted_duplex():
    return Construct([
        Segment("incorporated zero-stagger handle", STAGGER, "r2", inferred=True),
        role("variant-containing cDNA"),
        role("UMI", molecular_feature=UMI),
        role("cell barcode", molecular_feature=CELL),
        role("native SI-PCR-derived end"),
    ], name="INFERRED selected targeted PCR duplex")


def indexed_target_reference(precursor):
    intervals = complement_segments(list(precursor))
    return mol("INFERRED — selected indexed daughter; full ends remain open",
               Segment("P5generic", P5), *intervals,
               Segment("sample index", "N" * 8, placeholder=True, feature=INDEX),
               Segment("P7 reverse complement", revcomp(illumina.P7)))


def indexing_geometry(template):
    rpi = PCRPrimer("RPI-X", illumina.P7 + "N" * 8 + RPI, len(STAGGER))
    return PCRGeometry.regional(
        template, rpi, reverse_pool="P5generic",
        reverse_region="native SI-PCR-derived end",
        statement="INFERRED — the source RPI-X 3′ end matches the selected zero-stagger handle. "
                  "P5generic acts at the opposite end after target PCR. "
                  "The native 10x/SI-PCR-derived footprint remains unassigned.")


SEQUENCING_ENDING='Selected linear3′v2 GoT: sourceRead1=26,Read2=98or130,index=8; expression allocation follows a conditional Chromium 3′ v2 guide reference.'
CAVEAT+=' CircularGoT is a separate native experiment: targetPCR#1 (optional SF3B1 pre-enrichment),1.3XSPRI,USERII37C1h/65C10min,T4ligation16Covernight/70C15min,lambdaexonuclease37C30min/65C20min,1.3XSPRI;PCR#2 repeats those recoveries/conversion/ligation/digestion;PCR#3 linearizes,SPRI thenP5/RPIindexPCR andPE150MiSeq. Gibson variant substitutes complementary handles/KAPAHiFiReadyMix and50C1hGibson assembly for the U-overhang closure. Lambda digestion makes molecular products; laterSPRI is physical recovery. Native circular junction/topology/ordered source-disputed primer assignment is outside selectedlinear graph. Methods assigns PCR2Fw AGGUCAGTCU/Rv AGACUGACCU; Table5 reverses those labels. MethodsPCR1Rv lacks Table5terminalPS (…CCGATC*T). No molecular choice is asserted for the undrawn circular variants.'
READ_SPECS = (
    sp.read_spec('Read 1', 26, '16-base cell barcode followed by 10-base UMI in the selected Chromium 3′ v2 reference', 'extract'),
    sp.read_spec('Index 1 (i7)', 8, 'Sample index from the RPI primer', 'demultiplex'),
    sp.read_spec('Read 2', '98 or 130', 'Targeted CALR interval and variant', 'include'),
)
def oligos():
 yield oligo('P5generic',[Segment('sourceP5generic',P5)])
 yield oligo('RPI-X',[Segment('P7',illumina.P7),Segment('sampleindex','N'*8,placeholder=True,feature=INDEX),Segment('RPI3prime',RPI)])
 yield oligo('selected zero-stagger CALR reverse',[Segment('handle',STAGGER),Segment('CALR',CALR)])
def native_expression_library(g, expression):
    source = ("Nam et al. Methods, PMC6782071 JATS line 196; 10x CG00052 Rev D §§3.1–3.6 "
              "and CG000108 Rev A Fig. 4, conditional Chromium 3′ v2 reference")
    mix = g.input("expression_frag_mix", "Reference v2 fragmentation and end preparation mix",
                  M.CATALYST, inferred=True, source=source)
    insert = Segment("unknown cDNA duplex interval", "N" * 24, placeholder=True)
    tail = Segment("3′ dA tail", "A", inferred=True)
    prepared = Scene()
    prepared.strand("fragment", [insert, tail])
    prepared.anneal("opposite fragment", [insert, tail], to="fragment", pair=(insert.name, insert.name))
    for strand in ("fragment", "opposite fragment"):
        prepared.overhang(strand, tail.name, polarity="3-prime", owner="substrate")
    ends = g.product("expression_prepared_ends", "Representative A-tailed cDNA fragments",
                     M.MOLECULAR, state=prepared, inferred=True)
    g.react("expression_fragment_and_prepare", "INFERRED — fragment, repair and A-tail expression cDNA",
            K.FRAGMENTATION, ((expression, I.TEMPLATE), (mix, I.CATALYST)), (ends,), source=source)
    selected = recover(g, "expression_fragment_selection", ends,
                       "Reference double-sided SPRIselect size selection")
    arm = illumina.INDEX1_PRIMER
    paired = Segment("Reference adapter paired arm", arm[:12], inferred=True)
    distal = Segment("Reference unpaired Read 2 arm", arm[12:], inferred=True)
    opposite = Segment("Reference opposite arm", revcomp(paired.top), inferred=True)
    d_t = Segment("Reference 3′ dT", "T", inferred=True)
    adapter_view = Scene()
    adapter_view.strand("adapter", [paired, distal])
    adapter_view.anneal("opposite adapter", [opposite, d_t], to="adapter",
                        pair=(opposite.name, paired.name), unpaired=(d_t.name,))
    adapter_view.overhang("opposite adapter", d_t.name, polarity="3-prime", owner="adapter")
    joined = Scene()
    joined.strand("joined fragment", [insert, tail, paired, distal])
    joined.anneal("joined opposite", [opposite, d_t, insert], to="joined fragment",
                  pair=(insert.name, insert.name))
    joined.junction("joined fragment", tail.name, paired.name)
    joined.junction("joined opposite", d_t.name, insert.name)
    adapter = g.input("expression_adapter", "Reference Chromium v2 adaptor PN-220026",
                      M.ADAPTER, state=adapter_view, inferred=True, source=source)
    ligase = g.input("expression_ligase", "Reference Chromium v2 DNA ligase",
                     M.CATALYST, inferred=True, source=source)
    ligated = g.product("expression_ligated", "Representative v2 cDNA–adapter junction",
                        M.MOLECULAR, state=joined, inferred=True)
    g.react("expression_ligate", "INFERRED — ligate the reference v2 adapter",
            K.LIGATION, ((selected, I.TEMPLATE), (adapter, I.STRUCTURAL), (ligase, I.CATALYST)),
            (ligated,), source=source, geometry=AdapterLigationGeometry.known(
                "cohesive", prepared, adapter_view,
                statement="Figure 4 shows a local cDNA 3′ dA and adapter 3′ dT junction. "
                          "The view shows one end; native fragment boundaries remain unassigned."))
    purified = recover(g, "expression_ligation_cleanup", ligated,
                       "Reference post-ligation SPRIselect recovery")
    forward = g.input("expression_index_forward", "Reference SI-PCR Primer PN-220111",
                      M.OLIGO, inferred=True, source=source)
    reverse = g.input("expression_index_reverse", "Reference i7 index primer, well unassigned",
                      M.OLIGO, inferred=True, source=source)
    pol = g.input("expression_index_mix", "Reference v2 sample-index PCR master mix",
                  M.CATALYST, inferred=True, source=source)
    indexed = pcr(g, "expression_index", purified, native_state("indexed expression-library population"),
                  "INFERRED — amplify and index the expression library", forward, reverse, pol)
    retained = recover(g, "expression_index_cleanup", indexed,
                       "Reference post-index double-sided SPRIselect size selection", kind=M.LIBRARY)
    g.declare_reviewed_scope((
        mix.id, "expression_fragment_and_prepare", "expression_fragment_selection_selection",
        "expression_fragment_selection", adapter.id, ligase.id, "expression_ligate",
        "expression_ligation_cleanup_selection", "expression_ligation_cleanup",
        forward.id, reverse.id, pol.id, "expression_index",
        "expression_index_cleanup_selection", "expression_index_cleanup", retained.id,
    ), source)
    g.sequence(retained, SequencingPlan(limitation=SOURCE_LIMITATION))


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 first=g.input('first_cdna','Recovered Chromium 3′ v2 first-strand cDNA entering the initial PCR',
               M.MOLECULAR,state=native_state('recovered first-strand'),primary=True,
               source='Nam et al. GoT Methods and Fig. 1a; CG00052 Rev D Steps 2.1–2.2 stage reference; CG000108 Rev A Fig. 4 architecture')
 vendor = "10x CG00052 Rev D §2.2 and CG000108 Rev A Fig. 4"
 kit = g.input("native_amp_kit", "Historical 10x 3′ v2 cDNA Primer Mix",
               M.MOLECULAR, source=vendor)
 forward = g.product("native_forward", "Reference v2 cDNA forward primer",
                     M.OLIGO, state="CTACACGACGCTCTTCCGATCT", source=vendor)
 reverse = g.product("native_reverse", "Reference v2 cDNA reverse primer",
                     M.OLIGO, state="AAGCAGTGGTATCAACGCAGAGTACAT", source=vendor)
 g.react("native_amp_components", "Track the two primer species in the v2 mix",
         K.GENERIC, ((kit, I.TEMPLATE),), (forward, reverse), changes_molecule=False)
 master_mix = g.input("native_amp_master_mix", "Reference v2 cDNA amplification master mix",
                      M.CATALYST, source=vendor)
 additive = g.input("native_amp_additive", "Reference v2 cDNA additive and water",
                    M.CONDITION, source=vendor)
 amp = g.product("native_amplified", "Native amplified 10x cDNA mixture",
                 M.MOLECULAR, state=native_state("amplified double-strand copies"))
 g.react("native_amp_boundary", "Amplify native 3′ v2 cDNA with one additional cycle",
         K.PCR, ((first, I.TEMPLATE), (forward, I.STRUCTURAL), (reverse, I.STRUCTURAL),
                 (master_mix, I.CATALYST), (additive, I.CONDITION)), (amp,),
         geometry=PCRGeometry.unavailable(first.state, reason="The recovered study mixture "
                                          "does not establish the template geometry for each primer."))
 g.declare_reviewed_scope(("native_amp_components", forward.id, reverse.id,
                           master_mix.id, additive.id), vendor)
 g.annotate(SourceDiscrepancy(
     "native_amp_boundary", "Reference v2 cDNA Primer Mix part number",
     (SourceClaim("CG000108 Rev A Fig. 4", "PN-22016"),
      SourceClaim("CG00052 Rev D §2.2", "PN-220106")),
     model_choice="The component view uses the two sequences printed in Fig. 4.",
     evidence="Both originals identify the cDNA amplification primer mix in step 2.2.",
     uncertainty="The part-number discrepancy and the study stock lot remain unresolved."))
 cleanup_source = SOURCE + " and 10x CG00052 Rev D §2.3, same-chemistry procedure reference"
 bound = recover(g, 'native_cleanup_binding', amp,
                 'INFERRED — retain amplified cDNA on SPRIselect beads')
 washed = recover(g, 'native_cleanup_wash', bound,
                  'INFERRED — wash the retained cDNA on beads with ethanol')
 amp = recover(g, 'native_cleanup', washed,
               'INFERRED — recover the cDNA eluate before taking the study’s 3 µL aliquot')
 g.declare_reviewed_scope(('native_cleanup_binding_selection', 'native_cleanup_binding',
                           'native_cleanup_wash_selection', 'native_cleanup_wash'), cleanup_source)
 genotype=g.product('genotype_aliquot','3µl native3′v2 cDNA genotyping aliquot',M.MOLECULAR,state=amp.state)
 expression=g.product('expression_remainder','independent remaining native10x cDNA expression allocation',M.MOLECULAR,state=amp.state)
 g.react('allocate','Physically allocate genotyping aliquot and transcriptome remainder',K.SPLIT,((amp,I.TEMPLATE),),(genotype,expression))
 native_expression_library(g, expression)
 reamp=g.product('reamplified','3′v2 extra3–4cycle copies plusoriginals',M.MOLECULAR,state=native_state('extra amplified copies'))
 reamp_source = SOURCE + " 3′ v2 GoT aliquot reamplification"
 kapa = g.input("kapa", "KAPA HiFi HotStart ReadyMix for the genotyping aliquot",
                M.MOLECULAR, source=reamp_source)
 reamp_pol = g.product("reamp_kapa_polymerase", "Polymerase activity in the ReadyMix", M.CATALYST)
 reamp_components = g.product("reamp_kapa_components", "Other components of the same ReadyMix", M.MOLECULAR)
 g.react("reamp_kapa_inventory", "Identify the components supplied by one ReadyMix",
         K.GENERIC, ((kapa, I.TEMPLATE),), (reamp_pol, reamp_components),
         changes_molecule=False, source=reamp_source)
 g.declare_reviewed_scope((kapa.id, "reamp_kapa_inventory"), reamp_source)
 reamp_cycles=g.input("reamp_cycles","3–4 cycles on the 3′ v2 genotyping aliquot",M.CONDITION,source=reamp_source)
 g.declare_reviewed_scope((reamp_cycles.id,),reamp_source)
 g.react("reamp", "Amplify the 3′ v2 genotyping aliquot for 3–4 additional cycles",
         K.PCR, ((genotype, I.TEMPLATE), (forward, I.STRUCTURAL),
                 (reverse, I.STRUCTURAL), (reamp_pol, I.CATALYST),
                 (reamp_components, I.STRUCTURAL),(reamp_cycles,I.CONDITION)), (reamp,),
         geometry=PCRGeometry.unavailable(genotype.state, reason="The study reuses the 10x "
                                          "primer mix. Native duplex species and first-cycle geometry remain unassigned."))
 x=recover(g,'reamp_cleanup',reamp,'Source cleanup after3′v2 aliquot reamplification; exact ratio unassigned')
 f=g.input('si_pcr','nativeSI-PCR forward; actual ordered strand unassigned',M.OLIGO)
 v=g.input('locus_primer','selected zero-stagger CALR reverse',M.OLIGO,state=STAGGER+CALR)
 pol=g.input('target_pol','Native target PCR catalyst',M.CATALYST)
 target_source=SOURCE+' Genotyping of Transcriptomes Methods, PMC6782071 JATS line 196'
 target_cycles=g.input('target_cycles','10 cycles for the selected CALR example; source calibrates by locus expression',M.CONDITION,source=target_source)
 g.declare_reviewed_scope((target_cycles.id,),target_source)
 x=pcr(g,'target_pcr',x,targeted_duplex(),'Enrich actual native CALR-bearing cDNA with SI-PCR and target reverse',f,v,pol,program=target_cycles)
 x=recover(g,'target_cleanup',x,'SourceSPRI recovery removes unincorporated-primer fraction; complete depletion notasserted')
 fp=g.input('p5','sourceP5generic',M.OLIGO,state=P5)
 rp=g.input('rpi','sourceRPI-X; selected8baseindex member unassigned',M.OLIGO,state=mol('RPI-X',Segment('P7',illumina.P7),Segment('index','N'*8,placeholder=True,feature=INDEX),Segment('RPI3prime',RPI)))
 x=pcr(g,'index_pcr',x,indexed_target_reference(x.state),'Second source PCR completes P7/index; cycle count unassigned',
       fp,rp,pol,geometry=indexing_geometry(x.state))
 finish(g,x,'genotype_library','native linearGoT genotyping library',{'acquired_roles':('Read 1','Read 2','Index 1 (i7)'),'read_lengths':{'Read 1':26,'Index 1 (i7)':8}})
 declare_input_origin(
     g, 'first_cdna', protocol='10x-chromium-single-cell-3-ge-v2', page='10x-3prime-v2.html',
     version='3′ v2 chemistry; study guide revision unassigned',
     stage='Recovered first-strand cDNA after emulsion breakage and post-GEM-RT recovery, before Step 2.2 bulk amplification',
     source='Nam et al. 2019, PMC6782071 GoT Methods and Fig. 1a step 1; CG00052 Rev D §§2.1–2.3 and CG000108 Rev A Fig. 4 as v2 references.',
     limitation=('The selected v2 native study adds one amplification cycle after this handoff. Its '
                 '3 µL genotyping aliquot is taken later, after amplification and cleanup. The '
                 'selected guide revision and complete incoming first-strand geometry remain unassigned.'))
 return manual_scope(g)
REVIEWED=('first_cdna','native_amp_kit','native_amp_boundary','native_cleanup_selection','native_cleanup','allocate','reamp','reamp_cleanup_selection','reamp_cleanup','si_pcr','locus_primer','target_pol','target_pcr','target_cleanup_selection','target_cleanup','p5','rpi','index_pcr','genotype_library_retain','genotype_library')
