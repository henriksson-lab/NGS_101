"""Original2010 PARS: source-owned V1/S1 molecular branches and SOLiD boundary."""
from chemdraw import Construct,Scene,Segment,complement_segments,feature,oligo,revcomp
from protocol_model import molecule,role
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from protocol_graph import ProtocolGraph,MaterialKind,InputRole,StepKind,SequencingPlan,Terminal,Disposition
import seqprimers as sp
TITLE='PARS — parallel analysis of RNA structure'
NOTES='01_pars.html'
SOURCE='Kertesz et al., Nature(2010), <a href="https://doi.org/10.1038/nature09322">doi:10.1038/nature09322</a>; published SupplementaryMethods90–143; SOLiD SmallRNAExpressionKit guide4399434 RevC(04/2009), AppendixA.'
SUMMARY = ("RNA read starts identify structure-sensitive cleavage in separate V1 and S1 "
           "libraries. SOLiD output sequences span 35–50 bases, and mapping uses their "
           "first 35 bases. Instrument ligation cycles and index acquisition remain unassigned.")
CAVEAT='This graph follows the defining2010 supplementary methods, not the later2013 protocol. Mix A bases are not printed; the drawn adapter ends and RT primer are inferred from the kit P1 primer and the 3′ adapter part of the kit reverse primers. The degenerate hybridizing partner strands remain undisclosed. Known2009 kit common P1 primer is retained; a selected indexed reverse-primer member is not invented. Generated35–50bp sequence lengths are distinct from35bp mapping truncation and do not define color-space cycle chemistry.'
P1='CCACTACGCCTCCGCTTTCCTCTCTATGGGCAGTCGGTGAT'
P2_OUTER='CTGCCCCGGGTTCCTCATTCTCT'
P2_INNER='CTGCTGTACGGCCAAGGCG'
# Kit guide p.4: the 5' PCR primer "corresponds to" P1 and the guide calls it "the P1 adapter";
# the reverse primers carry P2, the barcode and, on the 3' side, "the adapter sequence".
# Mix A bases themselves are not printed, so these adapter ends are inferred from the primers.
MIXA_5_END = Segment('Mix A 5′ adapter P1 end (inferred from kit P1 primer)', P1, inferred=True,
                     note='Kit guide calls the P1 5′ PCR primer the P1 adapter; Mix A strand order not printed.')
MIXA_3_END = Segment('Mix A 3′ internal adapter end (inferred from reverse-primer 3′ part)', revcomp(P2_INNER),
                     inferred=True, note='Complement of the "adapter sequence" at the 3′ side of every kit '
                     'reverse PCR primer; Mix A strand order and any further bases not printed.')
RT_PRIMER = Segment('RT primer (inferred: internal-adapter complement)', P2_INNER, inferred=True,
                    note='Kit RT primer is not printed; drawn as the complement of the inferred 3′ adapter end, '
                         'which the reverse PCR primer 3′ part also matches.')
SEQ_PRIMERS=()
READ_LENGTHS=None
SEQUENCING_INTRO='Both V1 and S1 libraries undergo source SOLiD emulsionPCR/bead deposition. SupplementaryMethods reports35–50bp sequences generated; analysis truncates to35bp. Index acquisition/color-space run-cycle allocation is unassigned.'
SEQUENCING_ENDING=SEQUENCING_INTRO
SEQUENCING_UNAVAILABLE='Native MixA sequencing entry/primer sites and instrument cycle chemistry are not reconstructed.'
READ_SPECS = (sp.read_spec("Read 1", None, "Nuclease-cleavage-defined RNA start; 35–50-base "
                           "sequences generated and truncated to 35 bases before unique mapping", "include"),)
READ_SPECS_NOTE = ("The V1 and S1 libraries share this readout. Instrument ligation-cycle allocation "
                   "and index acquisition remain unassigned. The historical reverse-primer barcode "
                   "has six bases; the study member remains unassigned.")

def endpoint(branch, insert=None):
 if insert is None:
    insert = role(branch+' cleavage-defined DNA; insert geometry unassigned')
 return Construct([
    Segment('source common SOLiD P1 PCR end', P1),
    insert,
    Segment('copied internal adapter (inferred)', revcomp(P2_INNER), inferred=True),
    Segment('kit barcode (one of ten; member not reported)', 'N' * 6, placeholder=True,
            feature=feature('pars_'+branch.lower()+'_index','sample_index','unknown')),
    Segment('kit-reference copied outer P2 arm', revcomp(P2_OUTER), inferred=True),
 ], name=branch+' PARS source-limited SOLiD endpoint')
FINAL_LIBRARY=endpoint('V1')
FINAL_CAPTION='Representative V1 endpoint; independent S1 branch has its own terminal plan. Adapter ends inferred from the kit PCR primers; barcode member not reported.'
def oligos():return (oligo('Common5′PCR primer —2009 kit AppendixA, all10sets',[Segment('common P1',P1)]),)
def rna_scene(label,*,five=False,three=False,mod5='',mod3=''):
 p=[]
 if five:p.append(MIXA_5_END)
 p.append(role(label))
 if three:p.append(MIXA_3_END)
 sc=Scene();sc.strand('RNA',p,label=label,mod5=mod5,mod3=mod3)
 if five:sc.junction('RNA',p[0].name,p[1].name,'RNA ligation')
 if three:sc.junction('RNA',p[-2].name,p[-1].name,'RNA ligation')
 return sc

def mix_a_adapter(*, rna_five_prime):
    """The inferred ligating strand of Mix A (bases inferred from the kit PCR primers)."""
    donor = MIXA_5_END if rna_five_prime else MIXA_3_END
    scene = Scene()
    scene.strand("donor", [donor], label="Inferred Mix A ligating strand",
                 mod3="OH" if rna_five_prime else "", mod5="" if rna_five_prime else "P")
    scene.ligation_end("donor", donor.name, kind="single-strand",
                       polarity="3-prime" if rna_five_prime else "5-prime", owner="adapter",
                       text="Inferred ligating terminus")
    return scene


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 initial=g.input('input','Total yeast RNA recovered by hot acid phenol extraction',
                 MaterialKind.BIOLOGICAL,state=rna_scene('Total yeast RNA'),primary=True)
 selected=initial
 selection_scope=[]
 for repeat in (1, 2):
  step=f'polya_selection_{repeat}'
  kit=g.input(f'polya_stock_{repeat}',f'Ambion Poly(A) Purist selection supplies for round {repeat}',
              MaterialKind.SELECTION)
  recovered=g.product(f'polya_retained_{repeat}',f'Poly(A)-enriched RNA after selection {repeat}',
                       MaterialKind.MOLECULAR,state=rna_scene('Poly(A)-enriched yeast RNA'))
  other=g.product(f'polya_excluded_{repeat}','Nonretained selection and wash fractions',
                  MaterialKind.WASTE)
  g.react(step,f'Recover poly(A)-enriched RNA by selection {repeat}',StepKind.AFFINITY_CAPTURE,
          ((selected,InputRole.TEMPLATE),(kit,InputRole.SELECTION)),(recovered,other))
  g.discard(other,'Physical selection fractions; individual RNA recovery is unassigned.')
  selection_scope.extend((kit.id,step))
  selected=recovered
 controls=g.input('folded_rna_controls','Five source in vitro-transcribed spike-in controls',
                  MaterialKind.MOLECULAR)
 supplemented=g.product('supplemented_rna','Double-selected yeast RNA with control transcripts',
                        MaterialKind.MOLECULAR,state=selected.state)
 g.react('add_control_rna','Add independent RNA controls to the double-selected pool',
         StepKind.POOL,((selected,InputRole.TEMPLATE),(controls,InputRole.TEMPLATE)),
         (supplemented,),changes_molecule=False)
 folding=g.input('folding','90°C,ice,slowRT in10mMTris/100mMKCl/10mMMgCl2',MaterialKind.CONDITION)
 folded=g.product('folded','in-vitro refolded RNA pool',MaterialKind.MOLECULAR,state=supplemented.state)
 g.react('refold','Refold RNA before structure-selective probing',StepKind.FOLDING,
         ((supplemented,InputRole.TEMPLATE),(folding,InputRole.CONDITION)),(folded,))
 v1=g.product('v1_aliquot','independent RNaseV1 aliquot',MaterialKind.MOLECULAR,state=folded.state)
 s1=g.product('s1_aliquot','independent S1 aliquot',MaterialKind.MOLECULAR,state=folded.state)
 g.react('split','Split into matched independent V1/S1 aliquots',StepKind.SPLIT,((folded,InputRole.TEMPLATE),),(v1,s1),changes_molecule=False)
 for prefix,template,label,amount in (('v1',v1,'V1','0.01U RNaseV1'),('s1',s1,'S1','1000U S1 nuclease')):
  enzyme=g.input(prefix+'_nuclease',amount+';100µL,RT15min',MaterialKind.CATALYST)
  cut=g.product(prefix+'_cleaved',label+' cleaved RNA pool',MaterialKind.MOLECULAR,state=rna_scene(label+' nuclease-created cleavage fragment',mod5='P'))
  g.react(prefix+'_digest','Probe '+label+'-sensitive RNA positions',StepKind.DIGESTION,((template,InputRole.TEMPLATE),(enzyme,InputRole.CATALYST)),(cut,))
  buffer=g.input(prefix+'_alkaline','alkaline hydrolysis buffer;95°C3min',MaterialKind.CONDITION)
  fragstate=rna_scene(label+' cleavage5′P-retaining fragment;3′P/cyclicP heterogeneous',mod5='P',mod3='P/cyclicP; heterogeneous')
  fragstate.ligation_end("RNA", fragstate.strands["RNA"].segs[0].name, kind="single-strand",
                         polarity="5-prime", owner="substrate", text="Nuclease-generated 5′ P")
  fragstate.strand('randomOH',[role('random-fragmentation-only5′OH products')],label='independent non-cleavage-selected population',mod5='OH',mod3='P/cyclicP; heterogeneous')
  fragmented=g.product(prefix+'_fragmented',label+' alkaline-fragmented RNA populations',MaterialKind.MOLECULAR,state=fragstate)
  g.react(prefix+'_fragment','Alkaline-fragment probed RNA before adapter ligation',StepKind.FRAGMENTATION,((cut,InputRole.TEMPLATE),(buffer,InputRole.CONDITION)),(fragmented,))
  page = g.input(prefix+'_rna_page', '6% denaturing PAGE', MaterialKind.SELECTION)
  slice_rna = g.product(prefix+'_size_selected', label+' 50–200 nt excised RNA band',
                        MaterialKind.MOLECULAR, state=fragmented.state)
  off = g.product(prefix+'_offsize', 'RNA outside the selected gel window', MaterialKind.WASTE)
  g.react(prefix+'_size_select', 'Excise the 50–200 nt band', StepKind.SELECTION,
          ((fragmented, InputRole.TEMPLATE), (page, InputRole.SELECTION)), (slice_rna, off))
  g.discard(off, 'Outside the excised RNA band')
  water = g.input(prefix+'_gel_water', 'Water for passive overnight diffusion', MaterialKind.CONDITION)
  eluate = g.product(prefix+'_gel_eluate', label+' RNA recovered in aqueous eluate',
                     MaterialKind.MOLECULAR, state=slice_rna.state)
  gel = g.product(prefix+'_gel_remnant', 'Crushed gel outside the recovered eluate', MaterialKind.WASTE)
  g.react(prefix+'_gel_recovery', 'Freeze-thaw and crush the slice, then recover RNA in water',
          StepKind.EXTRACTION, ((slice_rna, InputRole.TEMPLATE), (water, InputRole.CONDITION)),
          (eluate, gel))
  g.discard(gel, 'Outside the recovered RNA eluate')
  ethanol = g.input(prefix+'_precipitation_ethanol', 'Ethanol for RNA precipitation',
                    MaterialKind.CONDITION)
  selected = g.product(prefix+'_precipitated_rna', label+' RNA recovered for first adapter ligation',
                       MaterialKind.MOLECULAR, state=eluate.state)
  supernatant = g.product(prefix+'_precipitation_waste', 'Excluded precipitation liquid',
                         MaterialKind.WASTE)
  g.react(prefix+'_precipitate_rna', 'Precipitate and recover the gel-eluted RNA',
          StepKind.CLEANUP, ((eluate, InputRole.TEMPLATE), (ethanol, InputRole.CONDITION)),
          (selected, supernatant))
  g.discard(supernatant, 'Outside the recovered RNA pellet')
  g.declare_reviewed_scope(tuple(prefix + suffix for suffix in (
      '_gel_water', '_gel_recovery', '_precipitation_ethanol', '_precipitate_rna')),
      'Published Supplementary Methods, SOLiD library construction, text lines 99–103')
  mix=g.input(prefix+'_mixa','SOLiD SmallRNAExpressionKit AdapterMixA; P1-side ligating end inferred',
              MaterialKind.ADAPTER,state=mix_a_adapter(rna_five_prime=True),inferred=True)
  ligase=g.input(prefix+'_ligase','kit ligation enzyme mix;16°Covernight',MaterialKind.CATALYST)
  first=g.product(prefix+'_five_ligated',label+'5′adapter-ligated cleavage-target RNA',MaterialKind.MOLECULAR,state=rna_scene(label+' cleavage-defined RNA',five=True,mod3='P/cyclicP; heterogeneous'))
  other=g.product(prefix+'_unligated','unligated RNA including5′OH fragmentation products',MaterialKind.MOLECULAR)
  g.react(prefix+'_ligate5','INFERRED P1 adapter end — select nuclease-created5′P by first MixA ligation',StepKind.LIGATION,((selected,InputRole.TEMPLATE),(mix,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),(first,other),geometry=AdapterLigationGeometry.known(
              "single-strand", selected.state, mix.state,
              statement="The source selects nuclease-derived RNA 5′ phosphate. The adapter-side "
                        "3′ OH and P1 bases are inferred from the kit P1 primer; the degenerate "
                        "hybridizing partner strand is not printed."))
  phosph=g.input(prefix+'_phosphatase','AntarcticPhosphatase;37°C1h,65°C7min',MaterialKind.CATALYST)
  dephos=g.product(prefix+'_dephosphorylated',label+'5′adapted RNA with3′OH',MaterialKind.MOLECULAR,state=rna_scene(label+' cleavage-defined RNA',five=True,mod3='OH'))
  dephos.state.ligation_end("RNA", dephos.state.strands["RNA"].segs[-1].name,
                           kind="single-strand", polarity="3-prime", owner="substrate",
                           text="Phosphatase-generated 3′ OH")
  other_dephos=g.product(prefix+'_other_dephos',label+' co-present RNA outside the 5′-adapted class after phosphatase treatment',MaterialKind.MOLECULAR)
  g.react(prefix+'_dephosphorylate','Remove terminal phosphate after selective5′ligation',StepKind.DEPHOSPHORYLATION,((first,InputRole.TEMPLATE),(other,InputRole.TEMPLATE),(phosph,InputRole.CATALYST)),(dephos,other_dephos))
  more=g.input(prefix+'_second_mixa','re-added source AdapterMixA plusligation system;16°C6h; internal-adapter ligating end inferred',
               MaterialKind.ADAPTER,state=mix_a_adapter(rna_five_prime=False),inferred=True)
  adapted_state = rna_scene(label + ' cleavage-defined RNA', five=True, three=True)
  adapted_state.strand('other RNA classes', [role('RNA outside the selected dual-adapter class')],
                       label='Other RNA carried in the same ligation mixture')
  dual = g.product(prefix + '_adapted', label + ' mixed RNA preparation with dual-adapter targets',
                   MaterialKind.MOLECULAR, state=adapted_state)
  g.react(prefix+'_ligate3','INFERRED internal adapter end — re-add MixA for second3′adapter ligation',StepKind.LIGATION,((dephos,InputRole.TEMPLATE),(other_dephos,InputRole.TEMPLATE),(more,InputRole.STRUCTURAL),(ligase,InputRole.CATALYST)),(dual,),geometry=AdapterLigationGeometry.known(
              "single-strand", dephos.state, more.state,
              statement="The phosphatase product supplies the RNA 3′ hydroxyl. The adapter-side "
                        "5′ phosphate and bases are inferred from the kit reverse-primer adapter part; "
                        "the degenerate hybridizing partner strand is not printed."))
  rtprimer=g.input(prefix+'_rt_primer','source kit RT primer (sequence not printed; inferred as internal-adapter complement)',MaterialKind.OLIGO,state=Construct([RT_PRIMER],name='inferred kit RT primer'),inferred=True)
  rt=g.input(prefix+'_array_script','ArrayScript reverse transcriptase',MaterialKind.CATALYST)
  ss=molecule(label+' actual ss first-strand cDNA',(RT_PRIMER,role(label+' cleavage-defined cDNA'),Segment('copied 5′ adapter (P1 complement, inferred)',revcomp(P1),inferred=True)))
  cdna=g.product(prefix+'_cdna',label+'first-strand cDNA target',MaterialKind.MOLECULAR,state=ss)
  rnas=g.product(prefix+'_rt_rna',label+' retained selected RNA templates',MaterialKind.MOLECULAR,
                 state=rna_scene(label+' cleavage-defined RNA',five=True,three=True))
  rt_other=g.product(prefix+'_rt_other',label+' co-present nucleic acids outside the tracked RT target',MaterialKind.MOLECULAR)
  g.react(prefix + '_rt', 'INFERRED RT primer — reverse-transcribe the selected adapted RNA in the ' + label + ' mixture',
          StepKind.REVERSE_TRANSCRIPTION,
          ((dual, InputRole.TEMPLATE), (rtprimer, InputRole.STRUCTURAL), (rt, InputRole.CATALYST)),
          (cdna, rnas, rt_other))
  rnase=g.input(prefix+'_rnaseh','RNaseH; original supplementary method RNAremoval',MaterialKind.CATALYST)
  target=g.product(prefix+'_pcr_input',label+'ss cDNA target after RNaseH',MaterialKind.MOLECULAR,state=ss)
  debris=g.product(prefix+'_rna_debris','Remaining nucleic acids and RNA hydrolysis products in the RNase H-treated mixture',MaterialKind.MOLECULAR)
  g.react(prefix+'_remove_rna','Hydrolyse templateRNA with RNaseH',StepKind.DIGESTION,((cdna,InputRole.TEMPLATE),(rnas,InputRole.TEMPLATE),(rt_other,InputRole.TEMPLATE),(rnase,InputRole.CATALYST)),(target,debris))
  pcr_stock_source = "Published PARS Supplementary Methods, lines 125–128"
  primer_inventory = g.input(prefix+'_library_primer_inventory', 'SOLiD library PCR kit primer inventory',
                             MaterialKind.MOLECULAR, source=pcr_stock_source)
  pcr_p1 = Construct([Segment('SOLiD P1', P1)], name='Common SOLiD P1 PCR primer')
  f = g.product(prefix+'_pcr_forward', 'Common SOLiD P1 PCR primer', MaterialKind.OLIGO,
                state=pcr_p1, source='SOLiD Small RNA Expression Kit 4399434 Rev C, Appendix A')
  p2_family = Construct([
      Segment('SOLiD reverse-primer shared outer arm', P2_OUTER),
      Segment('Six-base kit barcode (member not reported)', 'N' * 6, placeholder=True,
              feature=feature('pars.' + prefix + '.index', 'sample_index', 'unknown')),
      Segment('SOLiD reverse-primer shared 3′ suffix', P2_INNER),
  ], name='SOLiD indexed reverse-primer family')
  r = g.product(prefix+'_pcr_reverse', 'Indexed reverse primer from the same kit; barcode member not reported',
                MaterialKind.OLIGO, state=p2_family,
                source='SOLiD Small RNA Expression Kit 4399434 Rev C, Appendix A p.21')
  g.react(prefix+'_library_primer_components', 'Identify the two library PCR primer roles',
          StepKind.GENERIC, ((primer_inventory, InputRole.TEMPLATE),), (f, r),
          changes_molecule=False, source=pcr_stock_source)
  g.declare_reviewed_scope((primer_inventory.id, prefix+'_library_primer_components'),
                           pcr_stock_source)
  pol = g.input(prefix+'_polymerase', 'Source kit PCR polymerase', MaterialKind.CATALYST)
  cycles = g.input(prefix+'_library_pcr_cycles', '18–20 library PCR cycles',
                   MaterialKind.CONDITION, source=pcr_stock_source)
  g.declare_reviewed_scope((cycles.id,), pcr_stock_source)
  first_strand_insert = target.state.strands['molecule'].segs[1]
  copied_insert, = complement_segments((first_strand_insert,), suffix=' sense copy')
  final = endpoint(label, copied_insert)
  paired_library = Scene.duplex(
      final.segments, label=label+' representative amplified library duplex',
      unpaired=tuple(part.name + "'" for part in final.segments if part.is_role_token()),
  )
  paired_library.note('top', 'The common P1 and kit-reference outer P2 intervals are drawn as paired. '
                             'The insert and proximal indexed region remain symbolic.')
  lib = g.product(prefix+'_pcr_library', label+' amplified SOLiD library',
                  MaterialKind.LIBRARY, state=paired_library)
  residual = g.product(prefix+'_pcr_residual', label+' other nucleic acids following PCR',
                       MaterialKind.MOLECULAR)
  g.react(prefix+'_pcr', 'INFERRED outer P2 boundary — amplify the '+label+' first-strand preparation', StepKind.PCR,
          ((target, InputRole.TEMPLATE), (debris, InputRole.TEMPLATE), (f, InputRole.STRUCTURAL),
           (r, InputRole.STRUCTURAL), (pol, InputRole.CATALYST), (cycles, InputRole.CONDITION)),
          (lib, residual), source=pcr_stock_source,
          geometry=StrandPCRGeometry(
              target.state, (PCRStrandContact('molecule', f.id, pcr_p1, len(P1)),),
              'The common P1 primer anneals to the copied 5′ adapter at the 3′ end of the actual '
              'post-RNase H first strand (adapter bases inferred from the kit primers). The indexed '
              'reverse primer acts on the sense copy; its barcode member is not reported.',
              template_id=target.id))
  g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,'Product identity and recovery outside the tracked library class are unassigned.'))
  acquisition_source = "Kertesz et al. published Supplementary Information, SOLiD Sequencing, lines 137–143"
  bead_stock = g.input(prefix+'_solid_beads', 'SOLiD emulsion PCR sequencing beads',
                       MaterialKind.MOLECULAR, source=acquisition_source)
  primer_stock = g.input(prefix+'_solid_epcr_primer_stock',
                         'Functional primer inventory for SOLiD emulsion PCR',
                         MaterialKind.MOLECULAR, source=acquisition_source)
  epcr_reference = 'SOLiD Small RNA Expression Kit 4399434 Rev C, p. 5 and Appendix A'
  p1_primer = Construct([Segment('SOLiD P1', P1)], name='Common SOLiD P1 primer')
  bead_primer = g.product(prefix+'_solid_bead_primer',
                         'P1 emulsion PCR primer; bead tethering not described',
                         MaterialKind.OLIGO, state=p1_primer, inferred=True, source=epcr_reference)
  p2_primer = Construct((Segment('SOLiD P2', P2_OUTER, inferred=True),),
                        name='Common kit-reference SOLiD P2 primer')
  opposing_primer = g.product(prefix+'_solid_opposing_primer',
                             'Outer P2 emulsion PCR primer reference', MaterialKind.OLIGO,
                             state=p2_primer, inferred=True, source=epcr_reference)
  g.react(prefix+'_solid_epcr_components', 'Identify the emulsion PCR primer roles',
          StepKind.GENERIC, ((primer_stock, InputRole.TEMPLATE),),
          (bead_primer, opposing_primer), changes_molecule=False, source=acquisition_source)
  epcr_pol = g.input(prefix+'_solid_epcr_polymerase', 'Emulsion PCR polymerase; stock not described',
                     MaterialKind.CATALYST, source=acquisition_source)
  templated_beads = g.product(prefix+'_solid_templated', label+' sequence-bearing beads',
                              MaterialKind.MOLECULAR, state=final, inferred=True)
  g.react(prefix+'_solid_epcr', 'Amplify the '+label+' library on sequencing beads',
          StepKind.PCR, ((lib, InputRole.TEMPLATE), (bead_stock, InputRole.STRUCTURAL),
                         (bead_primer, InputRole.STRUCTURAL), (opposing_primer, InputRole.STRUCTURAL),
                         (epcr_pol, InputRole.CATALYST)), (templated_beads,), source=acquisition_source,
          geometry=StrandPCRGeometry(
              lib.state,
              (PCRStrandContact('bottom', bead_primer.id, p1_primer, len(P1)),
               PCRStrandContact('top', opposing_primer.id, p2_primer, len(P2_OUTER))),
              'The kit guide identifies the two common outer intervals as emulsion PCR primers. '
              'Both local reference contacts lie on the representative amplified library entering ePCR. '
              'The native library-PCR footprints, bead tether and exact study configuration remain open.'))
  g.declare_reviewed_scope((primer_stock.id, epcr_pol.id, prefix+'_solid_epcr_components'),
                           acquisition_source)
  slide = g.input(prefix+'_solid_slide', 'SOLiD glass sequencing slide', MaterialKind.CONDITION)
  deposited = g.product(prefix+'_library', label+' sequencing beads deposited onto glass',
                        MaterialKind.LIBRARY, state=templated_beads.state)
  g.react(prefix+'_solid_deposit', 'Deposit the '+label+' sequencing beads onto the glass slide',
          StepKind.GENERIC, ((templated_beads, InputRole.TEMPLATE), (slide, InputRole.CONDITION)),
          (deposited,), changes_molecule=False, source=acquisition_source)
  g.declare_reviewed_scope((bead_stock.id, prefix+'_solid_epcr', slide.id, prefix+'_solid_deposit',
                            lib.id), acquisition_source)
  g.sequence(deposited, SequencingPlan(
      library=final, acquired_roles=('Read 1',),
      read_uses={'Read 1': 'Truncate the generated sequence to 35 bp before unique mapping.'},
      limitation=label+' branch. '+SEQUENCING_ENDING+' '+SEQUENCING_UNAVAILABLE))
 g.declare_reviewed_scope(('input',*selection_scope,'folded_rna_controls','add_control_rna','folding','refold','split','v1_nuclease','v1_digest','v1_alkaline','v1_fragment','v1_rna_page','v1_size_select','v1_mixa','v1_ligase','v1_ligate5','v1_phosphatase','v1_dephosphorylate','v1_second_mixa','v1_ligate3','v1_rt_primer','v1_array_script','v1_rt','v1_rnaseh','v1_remove_rna','v1_pcr_forward','v1_pcr_reverse','v1_polymerase','v1_pcr','v1_library','s1_nuclease','s1_digest','s1_alkaline','s1_fragment','s1_rna_page','s1_size_select','s1_mixa','s1_ligase','s1_ligate5','s1_phosphatase','s1_dephosphorylate','s1_second_mixa','s1_ligate3','s1_rt_primer','s1_array_script','s1_rt','s1_rnaseh','s1_remove_rna','s1_pcr_forward','s1_pcr_reverse','s1_polymerase','s1_pcr','s1_library'),SOURCE)
 return g.require_publishable()
