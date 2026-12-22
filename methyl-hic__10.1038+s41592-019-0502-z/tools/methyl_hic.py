"""Li2019 bulk Methyl-HiC native protocol; study adapters remain source-bounded."""
import sys
from dataclasses import replace
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
import illumina as il
import seqprimers as sp
from restriction import DPNII,Digest
from protocol_model import role
from endprep import EndPreparedDuplex,dA_tailed_scene
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer
from protocol_graph import ProtocolGraph,MaterialKind as M,InputRole as R,StepKind as K,Terminal,Disposition,SequencingPlan
TITLE='Methyl-HiC — bulk chromatin contacts and DNA methylation'
NOTES='01_methyl-hic.html'
SOURCE='<a href="https://doi.org/10.1038/s41592-019-0502-z">Li et al., Nature Methods2019</a>, Methods Methyl-HiC and published MOESM1 bulk protocol. Single-cell Adaptase and WGBS controls are distinct routes.'
SEQUENCING_LIMIT = (
    "The TruSeq Read 1, Index 1 and Read 2 contacts are inferred from the standard indexed "
    "adapter. The 2 × 100 setting belongs to the preparation instructions. The selected bulk "
    "replicate deposits two genomic mates of variable length. Acquisition cycles and index-read "
    "chemistry remain open."
)
ENA_SPOT = "https://www.ebi.ac.uk/ena/browser/api/xml/SRR7770795"
ARCHIVE_RUNS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR7770795&rettype=full&retmode=xml"
ARCHIVE_ORIGINAL_STEMS = ("JL_D3_1", "JL_D3_3", "JL_D3_4")
HISEQ_GUIDE = (
    "https://acmerevival.com/wp-content/uploads/2021/09/"
    "08-Illumina-HiSeq-2500-DNA-Sequencing-Laboratory-System-Manual.pdf"
)
ADAPTER_REFERENCE = (
    "INFERRED — MOESM1 bulk step 19 ligates an “Illumina Adapter” and lists TruSeq PCR Primers; "
    "the article and GEO describe cytosine-methylated Illumina TruSeq adapters. Arms drawn from "
    "Illumina Adapter Sequences 1000000002694 v00 (TruSeq LT) as standard vendor chemistry."
)
PCR_STATEMENT = (
    "INFERRED — TruSeq-compatible P5 and P7 enrichment primers on the converted contact strand. "
    "The cytosine-methylated adapter arms keep their sequence through conversion, so the P7 primer "
    "anneals at the 3′ end and the P5 primer copies the daughter. Primer stocks remain open."
)
METHYL_NOTE = "INFERRED — adapter cytosines are 5-methyl-dC and survive bisulfite treatment"
I7 = feature("methyl_hic_i7", "sample_index", "unknown",
             note="MOESM1 step 18 uses a different adapter index per split; the F123 member, width and acquisition are unassigned")
INDEX_PLACEHOLDER_NT = 8
P5_OUTER = il.TRUSEQ_P5_FULL[:-len(il.TRUSEQ_READ1)]
P7_PRIMER = il.P7
SEQ_PRIMERS = (sp.TRUSEQ["R1"], sp.TRUSEQ["I1"], sp.TRUSEQ["R2"])
FORK_ONLY = ("P5 adapter end", "Read 1 fork", "Read 2 / index-primer fork",
             "i7 sample index", "P7 adapter end")


def adapter_forks():
    """Cytosine-methylated TruSeq single-index Y-adapter strands, 5′→3′ (inferred)."""
    if il.TRUSEQ_READ1[-len(il.STEM) - 1:-1] != il.STEM_COMPLEMENT:
        raise ValueError("TruSeq Read 1 arm must end in the adapter stem and 3′ dT")
    def arm(name, bases, tag, **kw):
        return Segment(name, bases, tag, inferred=True, note=METHYL_NOTE, **kw)
    universal = (arm("P5 adapter end", P5_OUTER, "p5"),
                 arm("Read 1 fork", il.TRUSEQ_READ1[:-len(il.STEM) - 1], "r1"),
                 arm("Read 1 stem", il.STEM_COMPLEMENT, "r1"),
                 Segment("adapter-derived dT", "T", "r1", inferred=True))
    indexed = (arm("indexed-arm stem", il.STEM, "r2"),
               arm("Read 2 / index-primer fork", il.CANONICAL_ARM_READ2[len(il.STEM):], "r2"),
               Segment("i7 sample index", "I" * INDEX_PLACEHOLDER_NT, "cbc", placeholder=True,
                       inferred=True, feature=I7),
               arm("P7 adapter end", il.P7_RC, "p7"))
    return universal, indexed


def adapter_scene():
    universal, indexed = adapter_forks()
    sc = Scene()
    sc.strand("universal strand", universal,
              label="INFERRED — cytosine-methylated TruSeq universal adapter strand")
    sc.anneal("indexed strand", indexed, to="universal strand",
              pair=("indexed-arm stem", "Read 1 stem"), mod5="P", unpaired=FORK_ONLY,
              label="INFERRED — cytosine-methylated TruSeq indexed adapter strand")
    sc.ligation_end("universal strand", "adapter-derived dT", kind="cohesive",
                    polarity="3-prime", owner="adapter", text="3′ dT")
    return sc


def pcr_primers():
    return (PCRPrimer("TruSeq-compatible P5 enrichment primer", il.TRUSEQ_P5_FULL,
                      anneal_nt=len(il.TRUSEQ_READ1), inferred=True),
            PCRPrimer("TruSeq-compatible P7 enrichment primer", P7_PRIMER,
                      anneal_nt=len(P7_PRIMER), inferred=True))


DIGEST = Digest(DPNII, "X" * 16, "X" * 16)
FILLED = DIGEST.fill_in(biotin_base="A")
BULK_READ_NT = 100


def contact_product():
 return Construct([role('locus A; native methylation/extent unassigned'),Segment('DpnII filled contact junction',FILLED.junction),role('locus B; native methylation/extent unassigned')],name='bulk DpnII contact reference')
def contact_scene():
 parts=list(contact_product());sc=Scene();sc.strand('top',parts,label='original genomic/copy fill strand; biotin-dA at junction positions'+str(FILLED.junction_biotin_top))
 bottom=complement_segments(parts);sc.anneal('bottom',bottom,to='top',pair=(bottom[0].name,parts[0].name),unpaired=tuple(p.name for p in bottom if p.is_role_token()),label='opposite original strand; drawn biotin-dA positions'+str(FILLED.junction_biotin_bottom));return sc

def restriction_scene():
 sc=Scene()
 for key in ('left','right'):
  body=role(key+' fragment body; native methylation retained')
  sc.strand(key,[Segment(key+'5′GATC','GATC'),body],label='DpnII cohesive end',mod5='p')
  opp=complement_segments([body]);sc.anneal(key+' opposite',opp,to=key,pair=(opp[0].name,body.name),unpaired=(opp[0].name,),label='recessed3′OH')
  sc.overhang(key,key+'5′GATC',polarity='5-prime',owner='substrate',text='DpnII5′GATC')
 return sc

def filled_ends():
    sc = Scene()
    left_flank = Segment("left genomic flank", DIGEST.left_flank, placeholder=True)
    right_flank = Segment("right genomic flank", DIGEST.right_flank, placeholder=True)
    left_fill = Segment("left recessed strand fill", FILLED.left_new_top)
    right_fill = Segment("right recessed strand fill", FILLED.right_new_bottom)
    left_tip = Segment("opposite parental GATC", revcomp(FILLED.left_new_top))
    right_tip = Segment("parental GATC", revcomp(FILLED.right_new_bottom))
    sc.strand("left top", [left_flank, left_fill], label="First blunt DpnII fragment")
    sc.anneal("left bottom", [left_tip, *complement_segments([left_flank])], to="left top",
              pair=(left_tip.name, left_fill.name))
    sc.mark("left top", left_fill.name, "Fill includes biotin-14-dA")
    sc.strand("right top", [right_tip, right_flank], label="Second blunt DpnII fragment")
    sc.anneal("right bottom", [*complement_segments([right_flank]), right_fill], to="right top",
              pair=(right_fill.name, right_tip.name))
    sc.mark("right bottom", right_fill.name, "Fill includes biotin-14-dA")
    return sc


def adapted_scene(tailed):
 """Both strands of one contact fragment after methylated Y-adapter ligation."""
 *insert, tail = tailed.strands["top"].segs
 tail = replace(tail, name="insert-derived dA", inferred=True)
 universal, indexed = adapter_forks()
 suffix = " (opposite strand)"
 sc = Scene()
 sc.strand("adapted contact", (*universal, *insert, tail, *indexed),
           label="INFERRED — ligated original contact strand")
 sc.anneal("opposite contact", tuple(replace(part, name=part.name + suffix) for part in (
               *universal, *complement_segments(insert), tail, *indexed)),
           to="adapted contact", pair=(insert[0].name + "'" + suffix, insert[0].name),
           unpaired=tuple(part.name + "'" + suffix for part in insert if part.is_role_token())
                    + tuple(name + suffix for name in FORK_ONLY),
           label="INFERRED — opposite ligated strand; distal adapter arms stay unpaired")
 for strand, first, end in (("adapted contact", insert[0].name, ""),
                            ("opposite contact", insert[-1].name + "'" + suffix, suffix)):
  sc.junction(strand, "adapter-derived dT" + end, first, "inferred dT seal")
  sc.junction(strand, "insert-derived dA" + end, "indexed-arm stem" + end, "inferred dA seal")
 sc.strand("other originals", [role("off-target and unligated products")],
           label="Independent source mixture outside the selected contact")
 return sc

CONVERTED_JUNCTION = "DpnII filled contact junction after conversion"


def converted_scene(retained):
    sc = Scene()
    parent = retained.strands["adapted contact"]
    converted_parts = [
        replace(part, name=CONVERTED_JUNCTION, top=part.top.replace("C", "U"),
                inferred=True, note="Selected unprotected junction; U denotes sulphonated deoxyuridine")
        if part.name == "DpnII filled contact junction" else part
        for part in parent.segs
    ]
    sc.strand("contact", converted_parts,
              label="INFERRED — contact-bearing strand with sulphonated deoxyuridine")
    sc.strand("lambda control", [role("independent bisulfite-treated lambda DNA with the same adapter preparation")],
              label="Separate conversion-control population")
    sc.strand("conversion residuals", [
        role("possible protected cytosines, incompletely converted or damaged originals")
    ], label="Other conversion outcomes and original material")
    return sc


def desulphonated_scene(treated):
    sc = Scene()
    contact = treated.strands["contact"]
    parts = [
        replace(part, note="Selected unprotected junction; U denotes deoxyuridine")
        if part.name == CONVERTED_JUNCTION else part
        for part in contact.segs
    ]
    sc.strand("contact", parts, mod5=contact.mod5, mod3=contact.mod3,
              label="INFERRED — contact-bearing strand with deoxyuridine")
    for key in ("lambda control", "conversion residuals"):
        strand = treated.strands[key]
        sc.strand(key, strand.segs, mod5=strand.mod5, mod3=strand.mod3,
                  label="Possible column recovery: " + strand.label)
    return sc


def daughter_scene(converted):
    parent = converted.strands["contact"]
    copied = [
        Segment("Copied DpnII contact junction", part.top.replace("U", "T"), inferred=True,
                note="Selected conversion outcome represented in DNA")
        if part.name == CONVERTED_JUNCTION else part
        for part in parent.segs
    ]
    final = library_construct(copied)
    sc = Scene.duplex(list(final), label="INFERRED — copied contact with TruSeq arms",
                      unpaired=tuple(part.name + "'" for part in final if part.is_role_token()))
    sc.strand("lambda daughter", [role("normal DNA lambda control copies with the same adapter")],
              label="Independent control daughter population")
    for strand in converted.strands.values():
        sc.strand(strand.name, strand.segs, mod5=strand.mod5, mod3=strand.mod3,
                  label="Possible original carryover: " + strand.label)
    return sc


def library_construct(copied):
    """Merge the copied adapter forks into the read-site segments of the final library."""
    names = [part.name for part in copied]
    first, last = names.index("adapter-derived dT"), names.index("insert-derived dA")
    final = Construct((
        Segment("P5 adapter end", P5_OUTER, "p5", inferred=True),
        Segment("Read 1 site", il.TRUSEQ_READ1, "r1", inferred=True),
        *copied[first + 1:last + 1],
        Segment("Index 1 / Read 2 arm", il.CANONICAL_ARM_READ2, "r2", inferred=True),
        *(part for part in copied[last + 1:] if part.feature is not None),
        Segment("P7 adapter end", il.P7_RC, "p7", inferred=True),
    ), name="Representative bulk Methyl-HiC daughter (inferred TruSeq arms)")
    if final.top().upper() != Construct(copied).top().upper():
        raise ValueError("the daughter library must copy the converted strand base for base")
    errors = sp.verify(final, SEQ_PRIMERS, required_roles=("Read 1", "Index 1 (i7)", "Read 2"))
    if errors:
        raise ValueError("invalid Methyl-HiC library: " + "; ".join(errors))
    return final


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 def inp(i,l,k=M.CONDITION,state=None):return g.input(i,l,k,state=state)
 def out(i,l,state=None,k=M.MOLECULAR):return g.product(i,l,k,state=state)
 def op(i,l,kind,x,reagents,state,geometry=None):
  y=out(i+'_out',l,state);g.react(i,l,kind,((x,R.TEMPLATE),*reagents),(y,),geometry=geometry);return y
 def wash(i,label,x,state=None):
  select=inp(i+'_selection',label,M.SELECTION);y=out(i+'_out',label+' retained fraction',state or x.state,x.kind);w=out(i+'_waste','physical removed fraction',k=M.WASTE)
  g.react(i,label,K.CLEANUP,((x,R.TEMPLATE),(select,R.SELECTION)),(y,w));g.discard(w,'Physical source recovery fraction; class-specific purity unassigned.');return y
 sample=g.input('sample','fixed/permeabilized bulk nuclei; main1%formaldehyde10min and MOESM1 nuclei isolation/SDS',M.BIOLOGICAL,state=Scene.duplex([role('chromosomal DNA; native methylation retained')],label='fixed genomic DNA',unpaired=("chromosomal DNA; native methylation retained'",)),primary=True)
 enz=inp('dpnii','DpnII100U overnight37°C',M.CATALYST);x=op('digest','Digest fixed nuclei',K.DIGESTION,sample,((enz,R.CATALYST),),restriction_scene())
 heat=inp('heat','published MOESM1 DpnII inactivation65°C20min then cool');x=op('heat_inactivate','Heat-inactivate DpnII',K.THERMAL_TREATMENT,x,((heat,R.CONDITION),),x.state)
 fill=inp('klenow_fill','Klenow plus biotin-14-dATP/dCTP/dGTP/dTTP;37°C90min',M.CATALYST)
 x=op('fill','Fill recessed 3′ ends with biotin-14-dATP in the mix',K.EXTENSION,
      x,((fill,R.CATALYST),),filled_ends())
 lig=inp('contact_ligase','T4 DNA ligase RT4h',M.CATALYST);x=op('contact_ligation','In-situ proximity ligation',K.PROXIMITY_LIGATION,x,((lig,R.CATALYST),),contact_scene())
 pk=inp('pk','ProteinaseK/SDS55°C30min;NaCl68°Covernight',M.CATALYST);x=op('reverse_crosslinks','Reverse crosslinks',K.DEPROTEINIZATION,x,((pk,R.CATALYST),),x.state)
 aliquots = tuple(out(f'precipitation_input_{n}', f'DNA aliquot {n}', x.state)
                  for n in (1, 2))
 g.react('split_for_precipitation', 'Split the post-reversal sample into two aliquots',
         K.SPLIT, ((x, R.TEMPLATE),), aliquots, changes_molecule=False)
 suspended = []
 for n, aliquot in enumerate(aliquots, 1):
  prefix = f'precipitate_{n}'
  precipitant = inp(prefix + '_reagents', 'Ethanol and sodium acetate', M.SELECTION)
  pellet = out(prefix + '_pellet', f'DNA pellet {n}', aliquot.state)
  liquid = out(prefix + '_supernatant', f'Precipitation supernatant {n}')
  g.react(prefix, f'Recover DNA pellet {n}', K.CLEANUP,
          ((aliquot, R.TEMPLATE), (precipitant, R.SELECTION)), (pellet, liquid))
  g.mark_terminal(Terminal(liquid.id, Disposition.STORED, 'Source keeps this supernatant on ice.'))
  ethanol = inp(prefix + '_ethanol', '70% ethanol')
  suspension = out(prefix + '_suspended', f'DNA pellet {n} suspended in ethanol', pellet.state)
  g.react(prefix + '_suspend', f'Suspend pellet {n} in ethanol', K.GENERIC,
          ((pellet, R.TEMPLATE), (ethanol, R.CONDITION)), (suspension,), changes_molecule=False)
  suspended.append(suspension)
  g.declare_reviewed_scope((prefix, precipitant.id, prefix + '_suspend', ethanol.id),
                           'Supplementary Note, DNA Precipitation, steps 2–6')
 pooled = out('pooled_ethanol_suspensions', 'Pooled DNA pellet suspensions', x.state)
 g.react('pool_precipitated_dna', 'Pool the two ethanol suspensions', K.POOL,
         tuple((fraction, R.TEMPLATE) for fraction in suspended), (pooled,))
 x = wash('precipitate', 'Recover the pooled pellet, wash again and dissolve in Tris', pooled)
 g.declare_reviewed_scope(('split_for_precipitation', 'pool_precipitated_dna'),
                          'Supplementary Note, DNA Precipitation, steps 2–8')
 son=inp('sonication','Covaris~400bp; bulk PE2×100 reference');x=op('sonicate','Shear contact DNA',K.FRAGMENTATION,x,((son,R.CONDITION),),x.state)
 x=wash('spri','1×SPRI cleanup',x)
 beads=inp('beads','MyOneT1 streptavidin RT15min',M.SELECTION);bound=out('captured','biotin-enriched bead fraction',x.state);background=out('background','retained optional methylation background-control supernatant',k=M.MOLECULAR)
 g.react('capture','Capture biotin DNA; retain optional background',K.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(bound,background));g.mark_terminal(Terminal(background.id,Disposition.STORED,'Source optionally ethanol-precipitates capture supernatant for separate control; downstream route outside scope.'))
 x=wash('capture_wash','Two55°C TWB washes and ligase-buffer exchange',bound)
 repair=inp('end_repair_mix','T4PNK/T4DNApolymerase/Klenow+dNTPs RT30min',M.CATALYST)
 blunt = list(contact_product())
 repaired = Scene.duplex(blunt, label="Representative blunt duplex with internal biotin linkage",
                         unpaired=tuple(part.name+"'" for part in blunt if part.is_role_token()))
 x=op('end_repair','Repair ends/remove biotin from unligated ends',K.END_REPAIR,x,((repair,R.CATALYST),),repaired)
 x=wash('repair_wash','Source TWB washes and buffer2 exchange',x)
 tail=inp('tail_mix','Klenow exo−/dATP37°C30min',M.CATALYST);tailed=dA_tailed_scene(EndPreparedDuplex(contact_product(),five_prime_phosphate=True,three_prime_overhang='A'),label='dA-tailed original contact fragments')
 x=op('da_tail','Add3′dA ends',K.TAILING,x,((tail,R.CATALYST),),tailed);x=wash('tail_wash','TWB washes and QuickLigation buffer exchange',x)
 split=inp('control_split','optional10/40 split to conventionalHiC versus bisulfiteHiC; different adapterindexes');selected=out('bisulfite_aliquot','retained bisulfite aliquot',x.state);ctrl=out('normal_hic_control','optional normalHiC aliquot',x.state)
 g.react('control_partition','Optional physical10/40 control split',K.PARTITION,((x,R.TEMPLATE),(split,R.CONDITION)),(selected,ctrl));g.mark_terminal(Terminal(ctrl.id,Disposition.STORED,'Optional normalHiC control branch outside selected bulk methylation library; not destroyed.'))
 adapter_view = adapter_scene()
 adapter_geometry = AdapterLigationGeometry.known(
     'cohesive', selected.state, adapter_view,
     statement='INFERRED — the bulk protocol ligates an indexed Illumina adapter to dA-tailed DNA '
               'before conversion. The standard TruSeq Y adapter supplies the compatible 3′ dT; '
               'its cytosines are drawn as methylated so the arms survive bisulfite treatment.')
 ligation_source = 'Li et al., published MOESM1 bulk Adapter Ligation, steps 17–24.'
 ad=g.input('adapter','Illumina adapter (inferred cytosine-methylated TruSeq single-index Y adapter)',
            M.ADAPTER,state=adapter_view,inferred=True,source=ADAPTER_REFERENCE)
 al=g.input('adapter_ligase','NEB Quick Ligase (M2200)',M.CATALYST,source=ligation_source)
 x=op('adapter_ligation','INFERRED — ligate methylated TruSeq-type adapters before conversion',K.LIGATION,
      selected,((ad,R.STRUCTURAL),(al,R.CATALYST)),adapted_scene(selected.state),adapter_geometry)
 x=wash('adapter_wash','TWB washes/Tris resuspension20µl',x)
 lambda_source = 'Li et al., published Methods, Methyl-HiC; MOESM1 bulk Bisulfite Conversion.'
 lambda_stock = g.input('lambda_stock', 'Unmethylated lambda DNA (Promega D1501)',
                        M.MOLECULAR, source=lambda_source)
 lambda_sonication = g.input('lambda_sonication', 'Control sonication; settings unassigned',
                             M.CONDITION, source=lambda_source)
 lambda_fragments = g.product('lambda_fragments', 'Independently sonicated lambda DNA',
                              M.MOLECULAR, source=lambda_source)
 g.react('sonicate_lambda', 'Shear independent lambda DNA for the conversion control',
         K.FRAGMENTATION, ((lambda_stock,R.TEMPLATE),(lambda_sonication,R.CONDITION)),
         (lambda_fragments,), source=lambda_source)
 lam = g.product('lambda', 'Same-adapter-ligated lambda DNA added at 0.5%',
                 M.MOLECULAR, source=lambda_source)
 g.react('adapt_lambda', 'Ligate the same adapter stock to the independently sheared lambda DNA',
         K.LIGATION, ((lambda_fragments,R.TEMPLATE),(ad,R.STRUCTURAL)), (lam,), source=lambda_source,
         geometry=AdapterLigationGeometry.unavailable(
             'The study identifies the shared adapter stock. The lambda-specific end prep, ligase and contacts remain open.'))
 g.declare_reviewed_scope((lambda_stock.id, lambda_sonication.id, 'sonicate_lambda', lambda_fragments.id,
                           'adapt_lambda', lam.id), lambda_source)
 bs=inp('bisulfite','EZDNA Methylation-Gold kit native conversion',M.CONDITION)
 x=op('convert','Bisulfite-treat DNA on beads with the lambda control',K.CHEMICAL_CONVERSION,x,
      ((lam,R.SPIKE_IN),(bs,R.CONDITION)),converted_scene(x.state))
 supernatant=out('conversion_supernatant',
                 'Converted supernatant transferred to the column; selected indexed DNA class shown',
                 x.state)
 bead_state = Scene()
 bead_state.strand('bead fraction', [role('Retained bead-associated material; molecular composition unassigned')])
 retained_beads=out('conversion_beads','Retained beads from the same bisulfite reaction',bead_state)
 g.react('separate_conversion','Separate post-conversion supernatant and bead fractions',
         K.SPLIT,((x,R.TEMPLATE),),(supernatant,retained_beads),changes_molecule=False)
 column=inp('conversion_recovery_conditions','D5005 column and desulphonation reagent (manufacturer procedure)', M.CONDITION)
 eluate=out('conversion_eluate','Inferred desulphonated column eluate',
            desulphonated_scene(supernatant.state))
 excluded=out('conversion_column_waste','Excluded conversion-column workup fractions',k=M.WASTE)
 g.react('recover_conversion_eluate','INFERRED — desulphonate and elute the column fraction',
         K.CHEMICAL_CONVERSION,((supernatant,R.TEMPLATE),(column,R.CONDITION)),(eluate,excluded),
         source='Bulk MOESM1 Bisulfite Conversion and main Methods D5005. Zymo Gold D5005 '
                'v2.1.5, pp. 8–9, supports only the column operation. The study revision is unspecified.')
 g.discard(excluded,'Excluded by physical column workup; exact class-specific recovery remains open.')
 bead_buffers=inp('conversion_bead_buffers','Supplement binding buffer, wash buffer and “dephos buffer”; exact stock unassigned')
 treated=out('treated_conversion_beads','Treated bead preparation for recombination',retained_beads.state)
 g.react('treat_conversion_beads','Treat the retained bead fraction with the supplement’s listed buffers',
         K.GENERIC,((retained_beads,R.TEMPLATE),(bead_buffers,R.CONDITION)),(treated,),
         changes_molecule=False)
 pooled_state=Scene()
 for fraction in (eluate, treated):
  for strand in fraction.state.strands.values():
   pooled_state.strand(strand.name, strand.segs, mod5=strand.mod5, mod3=strand.mod3,
                       label=strand.label)
 y=out('purified_converted','Recombined column eluate and treated beads',pooled_state)
 g.react('conversion_recovery','Recombine the recovered eluate and beads before PCR',
         K.POOL,((eluate,R.TEMPLATE),(treated,R.TEMPLATE)),(y,),changes_molecule=False)
 x=y
 forward_primer, reverse_primer = pcr_primers()
 f=g.input('forward','TruSeq-compatible P5 enrichment primer',M.OLIGO,
           state=Construct([Segment('P5 adapter end',P5_OUTER,'p5',inferred=True),
                            Segment('Read 1 arm',il.TRUSEQ_READ1,'r1',inferred=True)]),
           inferred=True,source=ADAPTER_REFERENCE)
 r=g.input('reverse','TruSeq-compatible P7 enrichment primer',M.OLIGO,
           state=Construct([Segment('P7 primer',P7_PRIMER,'p7',inferred=True)]),
           inferred=True,source=ADAPTER_REFERENCE)
 mix=inp('pcr_master_mix','KAPA HiFi HotStart Uracil+ ReadyMix (KK2802)',M.MOLECULAR)
 pol=g.product('pcr_polymerase','Polymerase in the supplied ReadyMix',M.CATALYST)
 mix_components=g.product('pcr_mix_components','Other components in the same ReadyMix',M.MOLECULAR)
 g.react('pcr_mix_inventory','Identify co-present ReadyMix contributions',K.GENERIC,
         ((mix,R.TEMPLATE),),(pol,mix_components),changes_molecule=False,source=SOURCE)
 g.declare_reviewed_scope((mix.id,'pcr_mix_inventory'),SOURCE)
 amp=out('amplified','normal daughterDNA and possible original/control carryover',daughter_scene(x.state),M.LIBRARY)
 g.react('library_pcr','Uracil-tolerant PCR on actual converted SS substrates',K.PCR,((x,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(pol,R.CATALYST),(mix_components,R.STRUCTURAL)),(amp,),geometry=PCRGeometry.exact(Construct(x.state.strands['contact'].segs,name='converted contact strand'),forward_primer,reverse_primer,statement=PCR_STATEMENT))
 regions = amp.state.strands["top"].segs
 daughter = Construct(regions, name="Representative size-selected daughter duplex")
 daughter_state = Scene.duplex(
     regions, label="INFERRED — copied contact with TruSeq arms",
     unpaired=tuple(part.name + "'" for part in regions if part.is_role_token()),
 )
 selection_source = 'Li et al., published MOESM1 bulk Final PCR Amplification and Purification, steps 2–3.'
 first_beads = inp('long_fragment_beads', 'AMPure beads for the first size cutoff', M.SELECTION)
 retained = out('size_selection_supernatant', 'Retained supernatant with the representative contact duplex',
                daughter_state, M.LIBRARY)
 long_fraction = out('size_selection_long_waste', 'Bead-bound material excluded at the first cutoff', k=M.WASTE)
 g.react('exclude_long_fragments', 'INFERRED — remove larger fragments and retain the supernatant',
         K.SELECTION, ((amp,R.TEMPLATE),(first_beads,R.SELECTION)), (retained,long_fraction),
         changes_molecule=False, source=selection_source)
 g.discard(long_fraction, 'Inferred first excluded size fraction. Its molecular purity is unassigned.')
 second_beads = inp('window_fragment_beads', 'Additional AMPure beads for the second size cutoff', M.SELECTION)
 library = out('size_selection_out', 'Recovered library in the reported 400–700 bp range',
               daughter_state, M.LIBRARY)
 small_fraction = out('size_selection_small_waste', 'Unbound material excluded at the second cutoff', k=M.WASTE)
 g.react('size_selection', 'INFERRED — recover the target-size library from the second bead fraction',
         K.SELECTION, ((retained,R.TEMPLATE),(second_beads,R.SELECTION)), (library,small_fraction),
         changes_molecule=False, source=selection_source)
 g.discard(small_fraction, 'Inferred second excluded size fraction. Its molecular purity is unassigned.')
 qc_source = "Li et al., published MOESM1 bulk Final PCR step 3 and Methods, Sequencing of DNA libraries."
 qc_sample = g.product("final_qc_sample", "Selected library material for the two quality checks",
                       M.QC, state=library.state, inferred=True, source=qc_source)
 retained_library = g.product("library_for_pool", "Selected library retained for pooling",
                              M.LIBRARY, state=library.state, source=qc_source)
 g.react("allocate_final_qc", "Keep the selected duplex for pooling and allocate material for quality checks",
         K.SPLIT, ((library, R.TEMPLATE),), (retained_library, qc_sample),
         changes_molecule=False, source=qc_source,
         reason="Sample allocation is inferred. The protocol does not specify aliquot volumes.")
 qc_assays = g.input("final_qc_assays", "qPCR and Agilent TapeStation DNA analyzer",
                     M.CONDITION, source=qc_source)
 qc_material = g.product("final_qc_material", "Library material used for quality checks", M.QC)
 qc_measurements = g.product("final_qc_measurements", "qPCR and TapeStation measurements",
                             M.CONDITION, source=qc_source)
 g.react("measure_final_library", "Assess the selected library by qPCR and TapeStation", K.GENERIC,
         ((qc_sample, R.TEMPLATE), (qc_assays, R.CONDITION)), (qc_material, qc_measurements),
         changes_molecule=False, source=qc_source)
 g.mark_terminal(Terminal(qc_material.id, Disposition.QC, "Used for qPCR or TapeStation measurement."))
 sequencing_source = "Li et al., Sequencing of DNA libraries; matched GSM3359960 and SRX4626250."
 balance = g.input("sequencing_balance", "At least 50% balanced libraries or PhiX",
                   M.LIBRARY, source=sequencing_source)
 pool = g.product("sequencing_pool", "Balanced sequencing pool containing the selected F123 library",
                  M.LIBRARY, state=library.state, inferred=True, source=sequencing_source)
 g.react("balance_sequencing_pool", "Mix the converted library with balanced libraries or PhiX",
         K.POOL, ((retained_library, R.TEMPLATE), (balance, R.TEMPLATE), (qc_measurements, R.CONDITION)),
         (pool,), changes_molecule=False, source=sequencing_source,
         reason="The study reports quantification before pooling. F123-specific acceptance thresholds and loading quantity are unassigned.")
 hi_seq = g.input("hi_seq", "Illumina HiSeq 2500 for the selected bulk replicate",
                  M.CONDITION, source=sequencing_source)
 cluster_state = Scene()
 cluster_state.strand("cluster template", daughter.segments,
                      label="Representative F123 cluster strand; surface attachment unassigned")
 cluster_reagents = g.input("cluster_reagents", "Cluster amplification reagents; stock unassigned",
                            M.CATALYST, source=sequencing_source)
 clustered = g.product("clustered_library", "Clustered flow cell containing F123 templates",
                       M.LIBRARY, state=cluster_state, inferred=True, source=sequencing_source)
 g.react("generate_clusters", "Generate flow-cell clusters from the balanced library pool",
         K.EXTENSION, ((pool, R.TEMPLATE), (cluster_reagents, R.CATALYST)),
         (clustered,), source=sequencing_source,
         reason="The article reports clustering. The F123 cluster mode, reagent and surface primer "
                "contacts remain open.")
 loaded = g.product("sequenced_library", "F123 template presented for paired sequencing",
                    M.LIBRARY, state=clustered.state, inferred=True, source=sequencing_source)
 g.react("sequence_pool", "Present clustered F123 templates for HiSeq 2500 sequencing",
         K.GENERIC, ((clustered, R.TEMPLATE), (hi_seq, R.CONDITION)), (loaded,),
         changes_molecule=False, source=sequencing_source)
 g.sequence(loaded, SequencingPlan(library=daughter, primers=SEQ_PRIMERS,
                                   acquired_roles=("Read 1", "Read 2"),
                                   unassigned_roles=("Index 1 (i7)",),
                                   limitation=SEQUENCING_LIMIT))
 g.declare_reviewed_scope(("final_qc_sample", "library_for_pool", "allocate_final_qc", "final_qc_assays",
                           "final_qc_material", "final_qc_measurements", "measure_final_library"), qc_source)
 g.declare_reviewed_scope(("sequencing_balance", "balance_sequencing_pool", "sequencing_pool",
                           "hi_seq", "cluster_reagents", "generate_clusters", "clustered_library", "sequence_pool",
                           "sequenced_library"), sequencing_source)
 g.declare_reviewed_scope(('sample','dpnii','digest','heat','heat_inactivate','klenow_fill','fill','contact_ligase','contact_ligation','pk','reverse_crosslinks','precipitate','precipitate_selection','sonication','sonicate','spri','spri_selection','beads','capture','capture_wash','capture_wash_selection','end_repair_mix','end_repair','repair_wash','repair_wash_selection','tail_mix','da_tail','tail_wash','tail_wash_selection','control_split','control_partition','adapter','adapter_ligase','adapter_ligation','adapter_wash','adapter_wash_selection','bisulfite','convert','separate_conversion','conversion_recovery_conditions','recover_conversion_eluate',
                          'conversion_bead_buffers','treat_conversion_beads','conversion_recovery','forward','reverse','pcr_polymerase','library_pcr','long_fragment_beads','exclude_long_fragments','window_fragment_beads','size_selection','size_selection_out'),SOURCE)
 return g.require_publishable()
