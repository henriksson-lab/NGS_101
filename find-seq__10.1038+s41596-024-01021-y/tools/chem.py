"""Vendor-revision-owned native molecular declaration."""
from chemdraw import Construct, Scene, Segment, complement_segments, feature
from protocol_model import molecule, role
from protocol_graph import ProtocolGraph, MaterialKind as M, InputRole as I, StepKind as K, SequencingPlan, Disposition, Terminal, SourceDiscrepancy, SourceClaim, AnnotationSlot
from protocol_graph import DetailView
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
import seqprimers as sp
import nextera as nx
SEQ_PRIMERS = tuple(sp.NEXTERA[key] for key in ("R1", "I1", "I2", "R2"))
ACQUIRED_ROLES = tuple(primer.role for primer in SEQ_PRIMERS)
READ_LENGTHS = {"Read 1": 150, "Read 2": 150}
ASTROCYTE_MARKER_SOURCE = "Clark et al. 2023 accepted manuscript p. 12, Validation of TaqMan assays in drops"
ASTROCYTE_LIBRARY_SOURCE = "Clark et al. 2023 publisher Methods, PDF p. 11, scFIND-seq"
PCR_PRIMER_EXCEPTIONS = {
    "marker_pcr": (
        "Clark et al. specify the commercial Aqp4 assay Bio-Rad dMmuCPE5095061 and "
        "Edem1 assay Thermo Fisher Mm00551797_m1 for the selected astrocyte gate. "
        "The report identifies the supplied primer/probe mixes by assay ID. Their "
        "individual primer orders and binding footprints remain open."
    ),
}
def recover(g,key,template,label,state=None,kind=M.MOLECULAR,*,source=None):
 reagent=g.input(key+'_selection',label,M.SELECTION,source=source)
 kept=g.product(key+'_retained','recovered '+template.label,kind,state=template.state if state is None else state)
 waste=g.product(key+'_waste','physically removed supernatant/washes or excluded bead fraction',M.WASTE)
 g.react(key,label,K.CLEANUP,((template,I.TEMPLATE),(reagent,I.SELECTION)),(kept,waste),changes_molecule=False,source=source)
 g.discard(waste,'Physical non-retained fraction; complete species-specific depletion is not inferred.')
 return kept

def pcr(g,key,template,state,label,forward,reverse,polymerase,*,geometry,companions=()):
 product=g.product(key+'_product',label+' product',M.MOLECULAR,state=state)
 residual=g.product(key+'_residual','original-template and other co-carried molecular classes; recovery unassigned',M.MOLECULAR,state=template.state)
 inputs=[(template,I.TEMPLATE),(forward,I.STRUCTURAL),(polymerase,I.CATALYST)]
 if reverse is not None:inputs.insert(2,(reverse,I.STRUCTURAL))
 inputs.extend(companions)
 g.react(key,label,K.PCR,inputs,(product,residual),geometry=geometry)
 g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'PCR does not chemically erase original templates or physically purify co-carried polymers; later recovery is unassigned.'))
 return product


from chemdraw import oligo
SOURCE_LIMITATION = (
    "This compatible library represents Clark et al.'s 2023 mouse astrocyte study. "
    "The 2024 protocol specifies the same Nextera XT chemistry for this branch. "
    "Its own run mask, exact study index orders and guide revision remain unassigned."
)
def population(*rows):
 sc=Scene()
 for key,parts,label in rows:sc.strand(key,tuple(parts),label=label)
 return sc
def mol(label,*parts):return population(('molecule',parts,label))
def op(g,key,label,kind,x,state,catalyst=None,condition=None):
 inputs=[(x,I.TEMPLATE)]
 if catalyst:inputs.append((catalyst,I.CATALYST))
 if condition:inputs.append((condition,I.CONDITION))
 out=g.product(key+'_out',label,M.MOLECULAR,state=state)
 g.react(key,label,kind,inputs,(out,),**({'changes_molecule':False} if kind==K.GENERIC else {}))
 return out
def unresolved(g,x,reason):g.mark_terminal(Terminal(x.id,Disposition.UNRESOLVED,reason))
def manual_scope(g):
 # This protocol-owned graph explicitly enumerates the inspected native stages.
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
TITLE='FIND-seq — native hydrogel capture and selected-cell transcriptomes'
NOTES='01_find-seq.html'
SOURCE='Shin et al. NatureProtocols2024 doi:10.1038/s41596-024-01021-y; publishedPMC11537836 oligonucleotides and procedure12–102. Selected demonstratedSmart-seq3 route.'
SUMMARY = ("The selected single-cell Smart-seq3 branch reads transcriptomes from sorted "
           "cells. The assay that selects cells and the transcriptome sequencing library "
           "are separate readouts. The library uses the published host transcriptome "
           "primer and sequencing evidence.")
CAVEAT = (
    "The 2023 astrocyte study reports dual 10-base indexes with Nextera XT. "
    "Illumina's Nextera XT v07 manual documents 8-base XT/v2 index sets and "
    "10-base compatible tagmentation index sets ordered separately. The study does "
    "not identify the exact index product or the index cycle schedule. "
    "The 2023 post-pool 0.9× recovery is distinct from the 2024 kit workup."
)
UMI=feature('find_umi','umi','random')
DT=(Segment('matrix spacer','TTTTTT'),Segment('Smart3 DT handle','ACGAGCATCAGCAGCATACGA'),Segment('oligo dT','T'*30),Segment('V anchor','V',bottom='B',placeholder=True))
TSO=(Segment('Smart3 TSO handle','AGAGACAGATTGCGCAATG'),Segment('Smart3 UMI','N'*8,placeholder=True,feature=UMI),Segment('physical terminal riboguanosines','GGG',note='rGrGrG, RNA residues'))
FWD='TCGTCGGCAGCGTCAGATGTGTATAAGAGACAGATTGCGCAATG'
REV='ACGAGCATCAGCAGCATACG'
# Common Nextera transposase and indexed-primer orders in Illumina
# 1000000002694 v22 pp. 3–4. Clark et al. specify physical 10-base words.
I5 = Segment("i5", "N" * 10, "idx", placeholder=True,
             feature=feature("scfind.i5", "sample_index", "unknown"))
I7 = Segment("i7", "N" * 10, "idx", placeholder=True,
             feature=feature("scfind.i7", "sample_index", "unknown"))
INDEX_FWD = Construct((Segment("P5", nx.P5, "p5"), I5, Segment("S5", nx.S5, "r1")),
                      name="Compatible 10-base Nextera i5 primer family")
INDEX_REV = Construct((Segment("P7", nx.P7, "p7"), I7, Segment("S7", nx.S7, "r2")),
                      name="Compatible 10-base Nextera i7 primer family")


def selected_fragments(daughter):
    """Retain the WTA-installed S5/UMI for a compatible 5′ fragment."""
    primer, umi, boundary = daughter.segments[:3]
    if not primer.top.startswith(nx.READ1_PRIMER) or umi.feature != UMI:
        raise ValueError("Selected WTA copy must carry the native S5 arm and transcript UMI")
    transcript = Segment("Astrocyte transcript cDNA", "X" * 82, placeholder=True)
    s7_side = (Segment("Transferred mosaic end complement", nx.ME_RC, "me", inferred=True),
               Segment("Transferred S7 complement", nx.S7_RC, "r2", inferred=True))
    tso = Construct((
        Segment("WTA-installed S5", nx.S5, "r1"),
        Segment("WTA-installed mosaic end", nx.ME, "me"),
        Segment("Template-switch tag", primer.top[len(nx.READ1_PRIMER):]),
        umi, boundary, transcript, *s7_side,
    ), name="Template-switch fragment")
    internal = Construct((
        Segment("Transferred S5", nx.S5, "r1", inferred=True),
        Segment("Transferred mosaic end", nx.ME, "me", inferred=True),
        transcript, *s7_side,
    ), name="Internal fragment")
    return tso, internal


def indexed_fragment(fragment):
    return Construct((
        *INDEX_FWD.segments[:-1], *fragment,
        *complement_segments(INDEX_REV.segments[:-1], ""),
    ), name=fragment.name)


def bead_state():
 sc=population(('genome',(role('sterically retained genomicDNA'),),'independent genome'),('RNA',(role('polyA RNA hybridized to matrix oligo(dT); native association unplaced'),),'independent capturedRNA'),('matrixDT',DT,'actual matrix-linked oligo(dT), not free primer'))
 sc.strands['matrixDT'].mod5='acrydite covalently linked to agarose'
 return sc
def captured(switched=False):
 dna=(*DT,role('first-strand cDNA copied from capturedRNA'))
 if switched:dna=(*dna,*(Segment(p.name,p.top,p.tag,placeholder=p.placeholder,feature=p.feature,note='normalDNA copied from nativeTSO; original RNA/biotin modification not inherited') for p in complement_segments(TSO)))
 sc=population(('genome',(role('sterically retained genomicDNA'),),'independent genome'),('RNA',(role('captured polyA RNA and possible RNA-derived fragments'),),'independent RNA'),('cDNA',dna,'5′matrix-linked actual ss cDNA; not free WTA product'))
 sc.strands['cDNA'].mod5='acrydite covalently linked to agarose'
 return sc
def amplified(top, bottom):
 sc = population(
     ('daughter', top.segments, top.name),
     ('residual', (role('matrix-linked originals, RNA/genome, detection products and other cDNA; partition unresolved'),),
      'independent residual molecular populations'),
 )
 sc.anneal('daughter complement', bottom.segments, to='daughter',
           pair=(bottom.segments[0].name, top.segments[-1].name),
           unpaired=tuple(part.name for part in bottom if part.is_role_token()),
           label=bottom.name)
 return sc
def oligos():
 yield oligo('Smart3 matrix oligo(dT)',DT,mods='5′acrydite')
 yield oligo('Smart3 TSO',TSO,mods='5′biotin; terminal rGrGrG')
 yield oligo('Smart3 forward WTA',[Segment('forward',FWD)],mods='terminal A*T*G: two phosphorothioate bonds')
 yield oligo('Smart3 reverse WTA',[Segment('reverse',REV)],mods='source …AC*G*−3′; phosphorothioate markers preserved; terminal typography unresolved')
def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 cell=g.input('cell','one cell in independent experimental droplet',M.BIOLOGICAL,state=population(('DNA',(role('genomicDNA'),),'genome'),('RNA',(role('polyA RNA'),),'transcriptome')),primary=True)
 dt=g.input('matrix_dt','nativeSmart3 acrydite oligo(dT)',M.OLIGO,state=mol('5′acrydite oligo',*DT))
 agarose=g.input('agarose','allyl agarose/APS/TEMED; source conjugation12–34',M.MOLECULAR)
 matrix=g.product('matrix','covalently primer-functionalized agarose',M.MOLECULAR,state=mol('matrix primer',*DT))
 g.react('conjugate','Conjugate native acrydite oligo to allyl agarose',K.ADAPTER_ATTACHMENT,((dt,I.STRUCTURAL),(agarose,I.TEMPLATE)),(matrix,))
 captured_bead=g.product('captured','coencapsulated lysed genome/RNA bead',M.MOLECULAR,state=bead_state())
 lysis=g.input('lysis','molten agarose encapsulation;LiDS/ProteinaseK55C2h then4C hardening',M.CONDITION)
 g.react('encapsulate_lyse','Capture genome/RNA in functionalized bead',K.GENERIC,((cell,I.TEMPLATE),(matrix,I.STRUCTURAL),(lysis,I.CONDITION)),(captured_bead,),changes_molecule=False)
 x=captured_bead
 for key,label in [('break_emulsion','PFO break; remove oil; cold wash1'),('wash2a','First cold wash2 buffer'),('wash2b','Second cold wash2 buffer'),('rtwash1','First5XRTbuffer wash'),('rtwash2','Second5XRTbuffer wash;100µm filter')]:x=recover(g,key,x,label)
 rt=g.input('rt','MaximaHMinus;roomtemp30min then42C90min',M.CATALYST)
 tso=g.input('tso','nativeSmart3 biotin-TSO withphysicalrGrGrG/N8UMI',M.OLIGO,state=mol('5′biotinTSO',*TSO))
 first=g.product('first','actual matrix-extended cDNA plusRNA/genome',M.MOLECULAR,state=captured())
 g.react('rt_copy','Copy captured RNA from matrix-bound oligo(dT)',K.REVERSE_TRANSCRIPTION,((x,I.TEMPLATE),(matrix,I.STRUCTURAL),(rt,I.CATALYST)),(first,))
 switched=g.product('switched','native switched matrix-bound cDNA mixture',M.MOLECULAR,state=captured(True))
 g.react('switch','Template switch during native RT reaction',K.TEMPLATE_SWITCHING,((first,I.TEMPLATE),(tso,I.STRUCTURAL),(rt,I.CATALYST)),(switched,))
 stop=g.input('stop','EDTA stop;ice1h',M.CONDITION)
 x=op(g,'stop_rt','Stop/cool native RT',K.GENERIC,switched,switched.state,condition=stop)
 for n in range(1,4):x=recover(g,'tween'+str(n),x,'Tween wash'+str(n)+';source centrifugation; final100µm filter')
 markers=g.input('markers','Aqp4 dMmuCPE5095061 and Edem1 Mm00551797_m1 forward-primer roles',
                 M.OLIGO,source=ASTROCYTE_MARKER_SOURCE)
 reverse_markers=g.input('marker_reverse','Reverse-primer roles of the same two astrocyte assays',
                         M.OLIGO,source=ASTROCYTE_MARKER_SOURCE)
 probes=g.input('marker_probes','Aqp4 and Edem1 hydrolysis-probe roles of the same supplied assays',
                 M.OLIGO,source=ASTROCYTE_MARKER_SOURCE)
 taq=g.input('taq','TaqPath master mix for the selected astrocyte marker PCR',
              M.CATALYST,source=ASTROCYTE_MARKER_SOURCE)
 measured=g.product('measured','detection-amplified beads plusindependent marker products',M.MOLECULAR,state=captured(True))
 marker_products=g.product('marker_products','independent detectionPCR amplicons/hydrolysed probe products',M.MOLECULAR)
 g.react('marker_pcr','Generate Aqp4 and Edem1 marker fluorescence from captured material',K.PCR,
         ((x,I.TEMPLATE),(markers,I.STRUCTURAL),(reverse_markers,I.STRUCTURAL),
          (probes,I.STRUCTURAL),(taq,I.CATALYST)),(measured,marker_products),
         source=ASTROCYTE_MARKER_SOURCE,geometry=PCRGeometry.unavailable(
             x.state,reason='Exact primer and probe positions for the two named diagnostic assays remain open.',
             symmetric_species=False))
 unresolved(g,marker_products,'Detection products may remain in sorted droplets; their physical recovery through later WTA/beads remains unassigned.')
 gate=g.input('gate','Representative Aqp4-positive, Edem1-positive astrocyte sorting gate',
              M.SELECTION,source=ASTROCYTE_MARKER_SOURCE)
 selected=g.product('selected','one sorted single-cell droplet',M.MOLECULAR,state=measured.state);reject=g.product('rejected','droplets outside gate',M.WASTE)
 g.react('sort','Physically sort selected single droplets into separate wells',K.SELECTION,((measured,I.TEMPLATE),(gate,I.SELECTION)),(selected,reject));g.discard(reject,'Not deflected into selected collection.')
 cond=g.input('melt','freeze−80C≥2h;thaw;60C10min;aqueous transfer',M.CONDITION)
 x=op(g,'recover_sorted','Melt agarose and transfer aqueous material; matrix linkage retained',K.EXTRACTION,selected,selected.state,condition=cond)
 f = g.input('wta_f', 'Smart-seq3 forward primer', M.OLIGO,
             state=Construct([Segment('forward', FWD, note='Source terminal A*T*G')]),
             source=ASTROCYTE_LIBRARY_SOURCE)
 v = g.input('wta_r', 'Smart-seq3 reverse primer', M.OLIGO,
             state=mol('Protected reverse primer', Segment('reverse', REV, note='Source terminal C*G*A')),
             source=ASTROCYTE_LIBRARY_SOURCE)
 wta_source = ASTROCYTE_LIBRARY_SOURCE
 stock = g.input('wta_pol', 'KAPA HiFi ReadyMix for single-cell WTA', M.MOLECULAR, source=wta_source)
 pol = g.product('wta_enzyme', 'Polymerase in the ReadyMix', M.CATALYST)
 other = g.product('wta_mix_other', 'Other constituents of the same ReadyMix', M.MOLECULAR)
 g.react('wta_components', 'Identify co-present ReadyMix contributions', K.GENERIC,
         ((stock, I.TEMPLATE),), (pol, other), changes_molecule=False, source=wta_source)
 cycles = g.input('wta_cycle_setting', '26 WTA cycles in the selected single-cell study',
                  M.CONDITION, source=wta_source)
 founding_contact = StrandPCRGeometry(
     x.state, (PCRStrandContact('cDNA', f.id, f.state, len(TSO[0].top)),),
     'The forward WTA primer pairs through its 3′ suffix with the copied Smart-seq3 '
     'switch handle on matrix-linked first-strand cDNA. The reverse primer requires '
     'a reciprocal daughter copy. Matrix recovery and full amplification remain unresolved.',
 )
 first_extension, = founding_contact.bindings()
 reverse_contact = PrimerExtension(
     first_extension.product('Representative free first WTA copy'),
     Construct(v.state.strands['molecule'].segs),
     len(REV),
     'The copied matrix oligo(dT) handle supplies this reverse-primer contact '
     'after forward extension reaches the handle.',
 )
 reverse_copy = reverse_contact.product('Representative free reverse-initiated WTA strand')
 completing_contact = PrimerExtension(
     reverse_copy, f.state, len(FWD),
     'The completed reverse-initiated strand carries the complement of the full forward primer.',
 )
 daughter = completing_contact.product('Representative free forward-initiated WTA strand')
 x = pcr(g, 'wta', x, amplified(daughter, reverse_copy),
         'Amplify actual matrix-linked ss cDNA into free WTA daughters', f, v, pol,
         geometry=founding_contact, companions=((other,I.STRUCTURAL),(cycles,I.CONDITION)))
 g.annotate(DetailView('wta', 'INFERRED — reverse-primer contact on a first copy',
                       reverse_contact.statement, state=reverse_contact))
 first_recovery = recover(g, 'wta_cleanup_first', x, 'Recover WTA DNA with 2× AMPure XP',
                          source=wta_source)
 x = recover(g, 'wta_cleanup', first_recovery, 'Recover the first eluate with 0.7× AMPure XP',
             source=wta_source)
 g.declare_reviewed_scope(('wta_f', 'wta_r', 'wta_pol', 'wta_components',
                           'wta_cycle_setting', 'wta', 'wta_cleanup_first_selection',
                           'wta_cleanup_first', 'wta_cleanup_selection', 'wta_cleanup'), wta_source)
 source_qc = ASTROCYTE_LIBRARY_SOURCE
 using = g.product('xt_qualified_wta', 'WTA material retained for host transcriptome library preparation',
                   M.MOLECULAR, state=x.state)
 sample = g.product('xt_wta_qc', 'WTA aliquot from an illustrative sampled well', M.QC)
 g.react('allocate_xt_qc', 'Reserve a WTA aliquot from a sampled well',
         K.SPLIT, ((x,I.TEMPLATE),), (using,sample),source=source_qc,changes_molecule=False)
 instruments = g.input('xt_qc_instruments', 'Bioanalyzer size assessment of sampled wells',
                       M.CONDITION, source=source_qc)
 report = g.product('xt_wta_qc_result', 'WTA size trace for the sampled well', M.QC)
 assay = g.product('xt_wta_measured', 'Analytical WTA sample after QC', M.QC)
 g.react('measure_xt_wta', 'Assess the cDNA size distribution', K.GENERIC,
         ((sample,I.TEMPLATE),(instruments,I.CONDITION)),(report,assay),
         source=source_qc,changes_molecule=False)
 g.mark_terminal(Terminal(assay.id,Disposition.QC,'Separate analytical WTA sample.'))
 g.mark_terminal(Terminal(report.id,Disposition.QC,'Size trace from the analytical sample.'))
 g.declare_reviewed_scope(('allocate_xt_qc',instruments.id,'measure_xt_wta'),source_qc)
 xt_source = ("Shin et al. step 102 and Illumina Nextera XT 15031942 v07, "
              "Tagment Genomic DNA, Amplify Libraries and Clean Up Libraries")
 arm_source = ("Illumina Adapter Sequences 1000000002694 v22 pp. 3–4 and Clark et al. "
               "2023, scFIND-seq Methods, 10-base dual index width")
 kit = g.input('xt_kit', 'Nextera XT amplicon tagmentation mix', M.MOLECULAR, source=xt_source)
 tn5 = g.product('xt_tn5', 'Transposase contribution in the amplicon tagmentation mix',
                 M.CATALYST)
 ends = g.product('xt_loaded_oligos', 'Compatible Nextera transfer strands',
                  M.ADAPTER, inferred=True, source=arm_source)
 g.react('xt_tagment_stock', 'Identify the transposome components', K.GENERIC,
         ((kit, I.TEMPLATE),), (tn5, ends), source=xt_source, changes_molecule=False)
 tso, internal = selected_fragments(daughter)
 tagged_state = Scene()
 for fragment in (tso, internal):
  tagged_state.strand(fragment.name, fragment.segments[:-2],
                      label=fragment.name + " with a partial strand at the distal cut")
  mate = fragment.segments if fragment is tso else fragment.segments[2:]
  tagged_state.strand(fragment.name + " opposite", complement_segments(mate),
                      label=fragment.name + " opposite partial strand")
 tagged = g.product('xt_tagged', 'Selected tagged astrocyte cDNA fragment classes',
                    M.MOLECULAR, state=tagged_state, inferred=True)
 g.react('xt_tagment', 'Tagment the selected host WTA', K.TAGMENTATION,
         ((using, I.TEMPLATE), (tn5, I.CATALYST), (ends, I.STRUCTURAL)),
         (tagged,), source=xt_source,
         reason="The representative terminal fragment keeps its pre-existing S5 sequence. "
                "The internal example acquires S5 and S7 on its opposing strands. "
                "The two views omit short mosaic-end partners and the precise cut stagger.")
 nt = g.input('xt_nt', 'Neutralize Tagment Buffer from the reference workflow', M.CONDITION,
              source=xt_source)
 stopped = g.product('xt_neutralized', 'Neutralized WTA tagmentation product',
                     M.MOLECULAR, state=tagged.state)
 g.react('xt_neutralize', 'Neutralize the recovered tagmentation reaction', K.QUENCHING,
         ((tagged, I.TEMPLATE), (nt, I.CONDITION)), (stopped,), source=xt_source)
 index_a = g.input('xt_index_a', INDEX_FWD.name, M.OLIGO, state=INDEX_FWD, inferred=True,
                   source=arm_source)
 index_b = g.input('xt_index_b', INDEX_REV.name, M.OLIGO, state=INDEX_REV, inferred=True,
                   source=arm_source)
 mix = g.input('xt_pcr_mix', 'Nextera PCR Master Mix', M.CATALYST, source=xt_source)
 filled_state = Scene()
 for fragment in (tso, internal):
  filled_state.strand(fragment.name, fragment.segments, label=fragment.name)
  complement = complement_segments(fragment.segments)
  filled_state.anneal(fragment.name + " complement", complement, to=fragment.name,
                      pair=(complement[-1].name, fragment.segments[0].name),
                      label=fragment.name + " opposite strand")
 filled = g.product('xt_filled', 'Inferred 72 °C extension product within index PCR',
                   M.MOLECULAR, state=filled_state, inferred=True)
 index_inputs = ((index_a, I.STRUCTURAL), (index_b, I.STRUCTURAL), (mix, I.CATALYST))
 carried = tuple(
     (g.product("carried_" + material.id, "Same PCR mix after gap fill: " + material.label,
                material.kind, state=material.state), role_)
     for material, role_ in index_inputs
 )
 g.react('xt_fill', 'Fill the transferred ends during the first 72 °C extension', K.EXTENSION,
         ((stopped, I.TEMPLATE), *index_inputs), (filled, *(material for material, _ in carried)),
         source=xt_source)
 tso_library, internal_library = map(indexed_fragment, (tso, internal))
 library_state = population(
     ('template_switch', tso_library, tso_library.name),
     ('internal', internal_library, internal_library.name),
 )
 indexed = g.product('xt_indexed', 'Indexed astrocyte cDNA fragment classes before cleanup',
                     M.MOLECULAR, state=library_state, inferred=True)
 forward, reverse = (material for material, _ in carried[:2])
 contacts = tuple(
     contact
     for fragment in (tso, internal)
     for contact in (
         PCRStrandContact(fragment.name + " complement", forward.id, INDEX_FWD, len(nx.S5)),
         PCRStrandContact(fragment.name, reverse.id, INDEX_REV, len(nx.S7)),
     )
 )
 g.react('xt_index_pcr', 'Amplify the fragments and install the indexed P5 and P7 ends',
         K.PCR, ((filled, I.TEMPLATE), *carried), (indexed,), source=arm_source,
         geometry=StrandPCRGeometry(filled.state, contacts,
                                    'Compatible S5 and S7 sites anneal the index primer tails. '
                                    'The shown ends fit the reported library. The exact ordered index members remain open.'))
 historical_finish = ASTROCYTE_LIBRARY_SOURCE
 others = g.input('xt_other_indexed_wells', 'Indexed astrocyte libraries from other wells',
                  M.MOLECULAR, source=historical_finish)
 pooled = g.product('xt_pool', 'Indexed astrocyte well libraries pooled in the 2023 study',
                    M.MOLECULAR, state=indexed.state)
 g.react('xt_pool_indexed', 'Pool indexed libraries from the astrocyte wells', K.POOL,
         ((indexed, I.TEMPLATE), (others, I.TEMPLATE)), (pooled,),
         source=historical_finish, changes_molecule=False)
 beads = g.input('xt_index_cleanup_beads', '0.9× AMPure XP cleanup of the 2023 pool',
                 M.SELECTION, source=historical_finish)
 retained = g.product('library', 'Retained astrocyte sequencing library pool',
                      M.LIBRARY, state=pooled.state)
 waste = g.product('xt_index_waste', 'Excluded post-index cleanup fractions', M.WASTE)
 g.react('xt_index_cleanup', 'Recover the indexed library from the 0.9× AMPure XP workup',
         K.CLEANUP, ((pooled, I.TEMPLATE), (beads, I.SELECTION)), (retained, waste),
         source=historical_finish, changes_molecule=False)
 g.discard(waste, 'Excluded cleanup fractions; species-specific recovery remains open.')
 tso_reads = g.product('tso_library', 'Template-switch-retaining fragments in the same pool',
                       M.LIBRARY, state=tso_library)
 internal_reads = g.product('internal_library', 'Internal fragments in the same pool',
                            M.LIBRARY, state=internal_library)
 g.react('xt_show_classes', 'Represent both fragment classes in the same library',
         K.GENERIC, ((retained, I.TEMPLATE),), (tso_reads, internal_reads), changes_molecule=False,
         source=arm_source)
 for material in (tso_reads, internal_reads):
  g.sequence(material, SequencingPlan(
      library=material.state, primers=SEQ_PRIMERS, acquired_roles=ACQUIRED_ROLES,
      read_lengths=READ_LENGTHS, limitation=SOURCE_LIMITATION,
  ))
 g.declare_reviewed_scope((
     kit.id, 'xt_tagment_stock', 'xt_tagment', nt.id, 'xt_neutralize', mix.id, 'xt_fill',
 ), xt_source)
 g.declare_reviewed_scope((others.id, 'xt_pool_indexed', beads.id, 'xt_index_cleanup'), historical_finish)
 g.declare_reviewed_scope((
     ends.id, index_a.id, index_b.id, 'xt_index_pcr', 'xt_show_classes',
     tso_reads.id, internal_reads.id,
 ), arm_source)
 return manual_scope(g)
REVIEWED=('cell','matrix_dt','agarose','conjugate','lysis','encapsulate_lyse','break_emulsion_selection','break_emulsion','wash2a_selection','wash2a','wash2b_selection','wash2b','rtwash1_selection','rtwash1','rtwash2_selection','rtwash2','rt','tso','rt_copy','switch','stop','stop_rt','tween1_selection','tween1','tween2_selection','tween2','tween3_selection','tween3','markers','marker_reverse','marker_probes','taq','marker_pcr','gate','sort','melt','recover_sorted','library')
