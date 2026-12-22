"""Native published two-level sciPlex-ATAC graph; independent hash/DNA classes."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from protocol_model import role
from protocol_graph import DetailView, ProtocolGraph,MaterialKind as M,InputRole as I,StepKind as K,SequencingPlan,Terminal,Disposition
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
import nextera as nx
import seqprimers as sp
TITLE='sciPlex-ATAC-seq — native two-level route'
NOTES='01_sciplex_atac_seq.html'
SOURCE='Booth et al., <a href="https://doi.org/10.1186/s12864-023-09832-1">BMCGenomics2023 Methods169–197/247–271 and published SupplementaryTable4</a>; linked author two-level protocol, printedID87966, modified4Oct2023.'
SUMMARY='Sample hashes are independent DNA oligos retained in nuclei; extended capture molecules and tagmented genomic DNA receive independent first-well components before common PCR-well indexing and separate gel recovery.'
CAVEAT = (
    "Published Methods print nine LNA residues in the capture poly(T) tract. The linked "
    "two-level procedure prints an unmodified T30VN. The published gel workup uses "
    "Nucleospin, 199 bp for hash and approximately 200–3000 bp for ATAC. The linked "
    "procedure gives Zymoclean, approximately 200 bp for hash and 300–1200 bp for ATAC. "
    "The linked NextSeq recipe lists 75 cycles per ATAC mate and 52 cycles for hash Read 2. "
    "The open readout gives the published cycles. Exact well-specific PCR primer stocks "
    "and individual index members remain unassigned."
)
HASH=feature('sample_hash','sample_index','whitelist',whitelist='Booth2023 publishedTable3 sample-hash identities',note='independent hashDNA, not a genomic insert segment')
UMI=feature('hash_umi','umi','random')
CAPTURE_WELL=feature('capture_well','cell_barcode','whitelist',group='first_well',part='capture',whitelist='source96firstwell capture oligos; exactmemberunassigned')
N5=feature('tn5_n5','cell_barcode','whitelist',group='first_well',part='n5',whitelist='sourceTable4 N5 plate8members')
N7=feature('tn5_n7','cell_barcode','whitelist',group='first_well',part='n7',whitelist='sourceTable4 N7 plate12members')
P5=feature('pcr_p5','cell_barcode','unknown',group='pcr_well',part='p5',note='Ten-base PCR-well coordinate; study stock and member unassigned')
P7=feature('pcr_p7','cell_barcode','unknown',group='pcr_well',part='p7',note='Ten-base PCR-well coordinate; study stock and member unassigned')
HASH_PREFIX=nx.ADAPTOR_S7
CAPTURE_PREFIX=nx.ADAPTOR_S5
CAPTURE_T30_WRITTEN='+'.join(['TTT']*10)
P5_I5_1_TRANSFERRED='TCGTCGGCAGCGTCTCCACGCTATAGCCTGCGATCGAGGACGGCAGATGTGTATAAGAGACAG'
P7_I7_1_TRANSFERRED='GTCTCGTGGGCTCGGCTGTCCCTGTCCCGAGTAATCACCGTCTCCGCCTCAGATGTGTATAAGAGACAG'
TN5ME_REV=nx.ME_RC
CUSTOM_R1='GCGATCGAGGACGGCAGATGTGTATAAGAGACAG'
CUSTOM_R2='CACCGTCTCCGCCTCAGATGTGTATAAGAGACAG'
CUSTOM_I1='CTGTCTCTTATACACATCTGAGGCGGAGACGGTG'
CUSTOM_I2='CTGTCTCTTATACACATCTGCCGTCCTCGATCGC'
CUSTOM_SEQ_PRIMERS = (
    sp.custom("Read 1", "Custom extended mosaic end A", CUSTOM_R1, SOURCE),
    sp.custom("Read 2", "Custom extended mosaic end B", CUSTOM_R2, SOURCE),
    sp.custom("Index 1 (i7)", "Custom Index 1", CUSTOM_I1, SOURCE),
    sp.custom("Index 2 (i5)", "Custom Index 2 local contact", CUSTOM_I2, SOURCE,
              "The oligo points outward toward T5, then P5. The source lists P5, then T5."),
)
HASH_SEQ_PRIMERS = tuple(sp.NEXTERA[key] for key in ("R1", "R2", "I1", "I2"))
PCR_SOURCE = (
    "Published Methods name indexed Nextera P5/P7 primers; linked two-level protocol "
    "ID 87966 step 7 names the two terminal S5/S7 handles. The sequencing recipes "
    "constrain ten-base PCR-well windows. This family infers fixed ends and leaves members open."
)
INDEX_FWD = Construct((
    Segment("P5", nx.P5, "p5", inferred=True),
    Segment("PCR P5 index", "N" * 10, "cbc", placeholder=True, feature=P5),
    Segment("S5 annealing arm", nx.S5, "r1", inferred=True),
), name="Inferred two-level indexed Nextera P5 primer")
INDEX_REV = Construct((
    Segment("P7", nx.P7, "p7", inferred=True),
    Segment("PCR P7 index", "N" * 10, "cbc", placeholder=True, feature=P7),
    Segment("S7 annealing arm", nx.S7, "r2", inferred=True),
), name="Inferred two-level indexed Nextera P7 primer")


def hash_parts():
    return [
        Segment("Hash S7 handle", HASH_PREFIX),
        Segment("Sample hash", "N" * 10, placeholder=True, feature=HASH),
        Segment("Hash B anchor", "B", placeholder=True),
        Segment("Hash poly(A)", "A" * 30),
    ]


def capture_parts():
    return [
        Segment("Capture S5 handle", CAPTURE_PREFIX),
        Segment("Hash UMI", "N" * 8, "umi", placeholder=True, feature=UMI),
        Segment("Capture-well index", "N" * 10, "cbc", placeholder=True, feature=CAPTURE_WELL),
        Segment("Capture T30", "T" * 30, note="Published LNA at T4, 7, 10, 13, 16, 19, 22, 25 and 28"),
        Segment("Capture VN anchor", "VN", placeholder=True),
    ]


def extended_capture_parts():
    """Represent a full copy with VN pairing over the B and terminal hash bases."""
    return [
        *capture_parts()[:-1],
        Segment("V anchor", "V", placeholder=True, inferred=True),
        Segment("Sample hash", "N" * 10, "cbc", placeholder=True, inferred=True, feature=HASH,
                note="The N anchor supplies one base and extension copies the nine remaining bases."),
        Segment("Copied S7 hash handle", revcomp(HASH_PREFIX), inferred=True),
    ]


def inferred_atac_end(seq, offset, identifier, label):
    end = len(seq) - len(nx.ME)
    return (
        Segment(f"{label} handle and spacer", seq[:offset], inferred=True),
        Segment(f"{label} Tn5 index", "N" * 8, "cbc", placeholder=True, feature=identifier),
        Segment(f"{label} connector", seq[offset + 8:end], inferred=True),
        Segment(f"{label} mosaic end", nx.ME, "me", inferred=True),
    )


N5_END = inferred_atac_end(P5_I5_1_TRANSFERRED, 21, N5, "T5")
N7_END = inferred_atac_end(P7_I7_1_TRANSFERRED, 27, N7, "T7")
GENOMIC = role("Genomic insert")
ATAC_CORE = Construct((*N5_END, GENOMIC, *complement_segments(N7_END)), name="Inferred gap-filled ATAC duplex")
HASH_CORE = Construct([replace(part, note="" if part.name == "Capture T30" else part.note)
                       for part in extended_capture_parts()], name="Inferred full hash-capture copy")


def indexed_library(template, name):
    """Check that the two reciprocal copies add the PCR tails to the incoming ends."""
    reverse = PrimerExtension(template, INDEX_REV, len(nx.S7),
                              "The indexed P7 primer adds P7 and the second-well barcode.")
    forward = PrimerExtension(reverse.product(), INDEX_FWD, len(nx.S5),
                              "The indexed P5 primer copies the opposite arm and adds P5 and its barcode.")
    library = Construct((
        *INDEX_FWD.segments[:-1], *template, *complement_segments(INDEX_REV.segments[:-1]),
    ), name=name)
    if not PrimerExtension.matches_reference(forward.product(), library):
        raise ValueError(f"{name} must preserve the reciprocal PCR sequence transfers")
    return library


ATAC_LIBRARY = indexed_library(ATAC_CORE, "Inferred two-level ATAC library")
HASH_LIBRARY = indexed_library(HASH_CORE, "Inferred two-level sample-hash library")


def add_duplex(sc, construct, strand):
    parts = construct.segments
    bottom = complement_segments(parts)
    sc.strand(strand, parts, label=construct.name)
    sc.anneal(strand + " complement", bottom, to=strand,
              pair=(bottom[-1].name, parts[0].name),
              unpaired=tuple(part.name for part in bottom if part.is_role_token()))


def oligo_state(label,parts):
 sc=Scene();sc.strand('oligo',parts,label=label);return sc

def loading_scene():
 sc=Scene()
 for key,seq,offset,f in [('N5',P5_I5_1_TRANSFERRED,21,N5),('N7',P7_I7_1_TRANSFERRED,27,N7)]:
  me_start=len(seq)-len(nx.ME)
  sc.strand(key,[Segment(key+'outer',seq[:offset]),Segment(key+'index',seq[offset:offset+8],feature=f),Segment(key+'extendedME',seq[offset+8:me_start]),Segment(key+'ME',seq[me_start:])],label='representative transferred'+key)
  sc.anneal(key+'nontransfer',[Segment(key+'MErev',TN5ME_REV)],to=key,pair=(key+'MErev',key+'ME'),label='5Pnontransfer',mod5='p')
 return sc

def state(*, hashed=False, captured=False, extended=False, tagged=False,
          filled=False, copied=False, atac_only=False, hash_only=False, carried_originals=True):
    sc = Scene()
    if copied:
        if not hash_only:
            add_duplex(sc, ATAC_LIBRARY, "ATAC product")
        if not atac_only:
            add_duplex(sc, HASH_LIBRARY, "Hash product")
        if carried_originals:
            sc.strand("Carried populations", [role("Possible original strands and non-target products")])
        return sc
    if filled:
        add_duplex(sc, ATAC_CORE, "Gap-filled ATAC")
    elif tagged:
        sc.strand("T5-tagged strand", (*N5_END, GENOMIC),
                  label="Inferred partial T5-tagged genomic strand")
        sc.strand("T7-tagged strand", (*N7_END, GENOMIC),
                  label="Inferred reciprocal T7-tagged genomic strand")
    else:
        sc.strand("Genomic DNA", [role("Native genomic DNA")])
    if hashed:
        sc.strand("Hash", hash_parts(), label="Independent original sample-hash DNA")
    if captured:
        sc.anneal("capture", extended_capture_parts() if extended else capture_parts(), to="Hash",
                  pair=("Capture T30", "Hash poly(A)"),
                  label="Representative extended capture DNA" if extended else "Capture primer")
    sc.strand("Other populations", [role("Possible nonproductive DNA and other co-carried material")])
    return sc


def oligos():
 yield 'Sample hash:5′-'+HASH_PREFIX+'[10ntsamplehash]B'+'A'*30+'-3′'
 yield 'Published capture:5′-'+CAPTURE_PREFIX+'NNNNNNNN[10ntfirstwellindex]'+CAPTURE_T30_WRITTEN+'VN-3′; + denotes followingLNA-T.'
 yield 'Inferred two-level PCR family: ' + INDEX_FWD.top() + ' / ' + INDEX_REV.top()
 for label,seq in [('N5-1 transferred',P5_I5_1_TRANSFERRED),('N7-1 transferred',P7_I7_1_TRANSFERRED),('5Pnontransfer','/5Phos/'+TN5ME_REV),('customR1',CUSTOM_R1),('customR2',CUSTOM_R2),('customI1',CUSTOM_I1),('customI2',CUSTOM_I2)]:yield label+':5′-'+seq+'-3′'

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 def inp(key,label,kind=M.CONDITION,state_=None):return g.input(key,label,kind,state=state_,source=SOURCE)
 def op(key,label,kind,x,state_,extra=(),**kw):
  y=g.product(key+'_out',label,M.MOLECULAR,state=state_);g.react(key,label,kind,((x,I.TEMPLATE),*extra),(y,),**kw);return y
 def unresolved(x,why):g.mark_terminal(Terminal(x.id,Disposition.UNRESOLVED,why))
 def recover(key,label,x):
  selection=inp(key+'_selection',label,M.SELECTION);keep=g.product(key+'_out','retained '+x.label,M.MOLECULAR,state=x.state);waste=g.product(key+'_waste','removed physical wash/flowthrough fraction',M.WASTE)
  g.react(key,label,K.CLEANUP,((x,I.TEMPLATE),(selection,I.SELECTION)),(keep,waste),changes_molecule=False);g.discard(waste,'Physical non-retained fraction; species-complete depletion not inferred.');return keep
 nuclei=g.input('nuclei','permeabilized nuclei separated bysample;selected two-level route',M.BIOLOGICAL,state=state(),primary=True)
 hash_=inp('hash_oligo','source ssDNA samplehash;source0.5pmol/1000cells',M.OLIGO,oligo_state('sourcehash',hash_parts()))
 x=op('hash','Absorb hash DNA into nuclei;ice5min',K.BINDING,nuclei,state(hashed=True),((hash_,I.STRUCTURAL),))
 fix=inp('fixative','1%finalformaldehyde15minice')
 x=op('fix','Fix hash-labelled nuclei',K.CROSS_LINKING,x,x.state,((fix,I.CONDITION),))
 peers=inp('sample_peers','independently hashed/fixed other sample populations',M.MOLECULAR,state(hashed=True))
 x=op('pool_samples','Pool independently fixed sample nuclei',K.POOL,x,x.state,((peers,I.TEMPLATE),),changes_molecule=False)
 x=recover('fix_wash','500gpellet/removefixative;resuspend/tweenwash/repellet',x)
 freeze=inp('freeze','sourcefreezingbuffer/flashfreeze−80C')
 x=op('freeze_thaw','Freeze then thaw poolednuclei',K.THERMAL_TREATMENT,x,x.state,((freeze,I.CONDITION),))
 allocation=inp('firstwell_rule','source5000nuclei/well;independent96wellallocations')
 first=g.product('firstwell_out','selectedfirst-roundwellnuclei',M.MOLECULAR,state=x.state)
 remainder=g.product('unallocated_nuclei','poolednuclei outside selectedallocation',M.MOLECULAR,state=x.state)
 g.react('firstwell','Allocate5000nuclei toselectedfirstwell',K.SAMPLING,((x,I.TEMPLATE),(allocation,I.CONDITION)),(first,remainder),changes_molecule=False)
 unresolved(remainder,'Unallocatedpoolmaterial outside selectedfirstwell lineage; physicaldispositionunassigned.')
 x=first
 capture=inp('capture_oligo','publishedLNAcapture/UMI8/firstwell10',M.OLIGO,oligo_state('captureprimer',capture_parts()))
 anneal=inp('anneal_conditions','55C5min thenice5min')
 x=op('anneal','Anneal the capture primer to sample-hash DNA',K.HYBRIDIZATION,x,state(hashed=True,captured=True),((capture,I.STRUCTURAL),(anneal,I.CONDITION)))
 pol=inp('capture_pol','NEBNextHighFidelity2X;55C10min',M.CATALYST)
 x=op('extend_hash','INFERRED — extend the capture strand through the hash ID and handle',K.EXTENSION,x,state(hashed=True,captured=True,extended=True),((pol,I.CATALYST),))
 stock=inp('loaded_tn5_stock','Selected mixed N5/N7 transposome reagent',M.MOLECULAR)
 adapters=g.product('indexed_tn5_adapters','Indexed N5/N7 loading contribution of that reagent',
                    M.ADAPTER,state=loading_scene())
 tn5=g.product('tn5','Catalytic contribution of the same reagent',M.CATALYST)
 g.react('loaded_tn5_roles','Identify adapter and catalytic contributions from the indexed transposomes',
         K.GENERIC,((stock,I.TEMPLATE),),(adapters,tn5),changes_molecule=False)
 tag_buffer=inp('tag_buffer','Tagmentation buffer and CLB. 55 °C for 15 min.',M.CONDITION)
 g.declare_reviewed_scope((stock.id,'loaded_tn5_roles',tag_buffer.id),SOURCE)
 tagged=g.product('tagged','tagmentedgenome plus independent capturedhashes',M.MOLECULAR,state=state(hashed=True,captured=True,extended=True,tagged=True));other=g.product('tag_other','other/unconverted genomicDNA',M.MOLECULAR,state=x.state)
 g.react('tagment','Add first-round indexes to genomic fragments by tagmentation',K.TAGMENTATION,((x,I.TEMPLATE),(adapters,I.STRUCTURAL),(tn5,I.CATALYST),(tag_buffer,I.CONDITION)),(tagged,other),
         reason='Partial views retain the two transferred arms and omit the short strands and recessed 3′ gaps.')
 stop=inp('stop_mix','EDTA/spermidine;37C15min')
 x=op('stop','Stop transposition in the entire first-well reaction',K.QUENCHING,
      tagged,tagged.state,((other,I.TEMPLATE),(stop,I.CONDITION)))
 peer_view = Scene()
 peer_view.strand('other indexed fragments', [role('Distinct N5 and N7 combinations; members unassigned')],
                  label='Genomic DNA from other first-round wells')
 peer_view.strand('other hash-derived molecules', [role('Independent first-well-tagged hash products')],
                  label='Separate sample-hash and capture-product populations')
 otherwells=inp('firstwell_peers','independently indexed/captured first-roundwell populations',
                M.MOLECULAR,peer_view)
 pool_view = state(hashed=True,captured=True,extended=True,tagged=True)
 pool_view.strand('additional wells', [role('Independently indexed genomic and hash molecules')],
                  label='Contributions from other first-round wells')
 x=op('pool_firstwell','Pool the first-round wells',K.POOL,x,pool_view,
      ((otherwells,I.TEMPLATE),),changes_molecule=False)
 dapi=inp('sort_dapi','DAPI dye for fluorescence-based sorting',M.MOLECULAR)
 x=op('stain_for_sort','Add DAPI to the pooled nuclei before sorting',K.BINDING,x,x.state,
      ((dapi,I.STRUCTURAL),))
 sort=inp('sort_rule','DAPI FACS; limited nuclei per second-round well')
 well_buffer=inp('second_well_buffer','Preloaded EB and SDS in the second-round plate. Reverse crosslinking at 65 °C.')
 proteinase=inp('proteinase','Proteinase K in the preloaded reverse-crosslinking buffer',M.CATALYST)
 selected=g.product('sorted','Nuclei allocated to the preloaded second-round well',M.MOLECULAR,state=x.state)
 unused=g.product('unsorted','Nuclei outside the selected second-round well',M.MOLECULAR,state=x.state)
 g.react('sort','Redistribute nuclei into second-round wells',
         K.PARTITION,((x,I.TEMPLATE),(sort,I.CONDITION),(well_buffer,I.CONDITION),
                      (proteinase,I.CATALYST)),(selected,unused),changes_molecule=False)
 unresolved(unused,'Outside the selected well; collection and disposal remain unassigned.')
 x=op('reverse_crosslinks','Reverse crosslinks in the sorted nuclei',
      K.DEPROTEINIZATION,selected,selected.state,((proteinase,I.CATALYST),(well_buffer,I.CONDITION)))
 f = g.input('pcr_p5', INDEX_FWD.name, M.OLIGO, state=INDEX_FWD,
             source=PCR_SOURCE, inferred=True)
 r = g.input('pcr_p7', INDEX_REV.name, M.OLIGO, state=INDEX_REV,
             source=PCR_SOURCE, inferred=True)
 pcrmix = inp('pcr_mix', 'NEBNext High-Fidelity 2× PCR Master Mix', M.MOLECULAR)
 initial_enzyme = g.product('pcr_initial_enzyme', 'Polymerase from the supplied PCR Master Mix', M.CATALYST)
 initial_components = g.product('pcr_initial_components', 'Other components of the same Master Mix', M.MOLECULAR)
 g.react('pcr_mix_inventory', 'Identify co-present PCR Master Mix contributions', K.GENERIC,
         ((pcrmix, I.TEMPLATE),), (initial_enzyme, initial_components),
         changes_molecule=False, source=SOURCE)
 tween = inp('pcr_tween', 'Tween-20 added to the published two-level PCR mix', M.MOLECULAR)
 initial = inp('initial_hold', '72 °C for 5 minutes before cycling')
 initial_input = x
 x = g.product('initial_extension_out', 'Post-extension preparation in the same PCR well',
               M.MOLECULAR, state=state(hashed=True, captured=True, extended=True, filled=True),
               inferred=True)
 f_in_well = g.product('p5_in_well', 'Indexed P5 primer available in the well', M.OLIGO,
                       state=f.state, inferred=True)
 r_in_well = g.product('p7_in_well', 'Indexed P7 primer available in the well',
                       M.OLIGO, state=r.state, inferred=True)
 enzyme = g.product('pcr_enzyme', 'Polymerase from the supplied PCR Master Mix', M.CATALYST)
 other_components = g.product('pcr_components', 'Other PCR mix components in the well', M.MOLECULAR)
 g.react('initial_extension', 'Fill the recessed genomic ends before index PCR', K.EXTENSION,
         ((initial_input, I.TEMPLATE), (f, I.STRUCTURAL), (r, I.STRUCTURAL),
          (initial_enzyme, I.CATALYST), (initial_components, I.STRUCTURAL),
          (tween, I.STRUCTURAL),
          (initial, I.CONDITION)), (x, f_in_well, r_in_well, enzyme, other_components),
         source=SOURCE)
 g.declare_reviewed_scope((tween.id, "pcr_mix_inventory"), SOURCE)
 product = g.product('amplified', 'Co-amplified ATAC and hash daughter classes', M.MOLECULAR,
                     state=state(copied=True, carried_originals=False), inferred=True, source=PCR_SOURCE)
 original = g.product('pcr_originals', 'Original capture, hash and genomic DNA classes',
                      M.MOLECULAR, state=x.state)
 pcr_program = inp('pcr_program', '22 amplification cycles followed by final extension')
 g.react('pcr', 'Add second-round indexes to both library classes by PCR', K.PCR,
         ((x, I.TEMPLATE), (f_in_well, I.STRUCTURAL), (r_in_well, I.STRUCTURAL),
          (enzyme, I.CATALYST), (other_components, I.STRUCTURAL), (pcr_program, I.CONDITION)),
         (product, original), source=PCR_SOURCE, geometry=StrandPCRGeometry(
             x.state,
             (PCRStrandContact('capture', r_in_well.id, INDEX_REV, len(nx.S7)),
              PCRStrandContact('Gap-filled ATAC', r_in_well.id, INDEX_REV, len(nx.S7)),
              PCRStrandContact('Gap-filled ATAC complement', f_in_well.id, INDEX_FWD, len(nx.S5))),
             'The inferred Nextera orders add P5/P7 to reciprocal ATAC copies and to the fully '
             'extended hash-capture molecule. PCR copies the hash as ordinary DNA.'))
 pooled_state = state(copied=True)
 peer_pcr = Scene()
 peer_pcr.strand('other wells', [role('Independent ATAC and hash libraries; barcode combinations unassigned')],
                 label='Products from other second-round wells')
 pcrpeers = inp('pcrwell_peers', 'Post-PCR mixtures from the other wells', M.MOLECULAR, peer_pcr)
 x = op('pool_pcr', 'Pool the indexed libraries from the PCR wells', K.POOL, product, pooled_state,
        ((original, I.TEMPLATE), (pcrpeers, I.TEMPLATE)), changes_molecule=False)
 column=inp('column_bind_selection','DNA Clean & Concentrator column and DNA binding buffer',M.SELECTION)
 bound=g.product('column_bind_out','Pooled DNA retained on the concentration column',
                 M.MOLECULAR,state=x.state)
 flowthrough=g.product('column_bind_waste','Unretained column fraction',M.WASTE)
 g.react('column_bind','Bind the pooled libraries to the concentration column',
         K.CLEANUP,((x,I.TEMPLATE),(column,I.SELECTION)),(bound,flowthrough),
         changes_molecule=False)
 g.discard(flowthrough,'Excluded from the retained column fraction.')
 eb=inp('column_selection','100 µL EB elution buffer')
 concentrated=g.product('column_out','Concentrated library pool in 100 µL EB',
                        M.MOLECULAR,state=bound.state)
 column_residue=g.product('column_waste','Used column and uneluted residual material',M.WASTE)
 g.react('column','Recover concentrated libraries from the column',
         K.CLEANUP,((bound,I.TEMPLATE),(eb,I.CONDITION)),(concentrated,column_residue),
         changes_molecule=False)
 g.discard(column_residue,'Outside the recovered eluate; species-specific retention remains open.')
 x=concentrated
 gel_condition=inp('gel_run_conditions','Published 1% agarose gel')
 x=op('gel_run','Resolve the concentrated pool by agarose gel electrophoresis',
      K.GENERIC,x,x.state,((gel_condition,I.CONDITION),),changes_molecule=False)
 gel=inp('gel_selection','Published hash 199 bp and ATAC approximately 200–3000 bp cut intervals',M.SELECTION)
 atac_slice=g.product('atac_gel_slice','Excised genomic ATAC gel interval',M.MOLECULAR,
                      state=state(tagged=True,copied=True,atac_only=True))
 hash_slice=g.product('hash_gel_slice','Excised sample-hash gel band',M.MOLECULAR,
                      state=state(hashed=True,captured=True,extended=True,copied=True,hash_only=True))
 rest=g.product('gel_rest','Gel regions outside source cut windows',M.WASTE)
 g.react('gel','Excise the two library fractions from the gel',K.SELECTION,
         ((x,I.TEMPLATE),(gel,I.SELECTION)),(atac_slice,hash_slice,rest))
 g.discard(rest,'Unselected gel regions. Co-eluting molecules within the selected slices remain unassigned.')

 def extract_slice(name, slice_, eluate):
  library_name = 'ATAC' if name == 'atac' else 'sample-hash'
  stock=inp(name+'_gel_extraction_kit','Nucleospin PCR and Gel Extraction workup for '+name,M.SELECTION)
  library=g.product(name+'_library',name+' DNA library recovered in '+eluate+' µL eluate',
                    M.LIBRARY,state=slice_.state)
  reject=g.product(name+'_gel_extraction_reject','Separated gel-extraction rejects',M.WASTE)
  g.react(name+'_gel_extraction','Recover the '+library_name+' library from its gel slice',
          K.CLEANUP,((slice_,I.TEMPLATE),(stock,I.SELECTION)),(library,reject))
  g.discard(reject,'Physical extraction reject from this slice.')
  return library

 quant_source = 'Linked two-level author protocol, protocols.io ID 87966, step 8'
 qubit = g.input('gel_eluate_qubit', 'Qubit dsDNA BR assay',
                 M.CONDITION, source=quant_source, inferred=True)

 def quantify_library(name, library):
  aliquot = g.product(name+'_qc_aliquot', name+' concentration assay sample', M.QC,
                      state=library.state, inferred=True)
  retained = g.product(name+'_sequencing_pool', name+' library retained for a separate run',
                       M.LIBRARY, state=library.state)
  g.react(name+'_qc_split', 'INFERRED — allocate a '+name+' concentration assay sample',
          K.SPLIT, ((library,I.TEMPLATE),), (retained,aliquot), source=quant_source)
  measured = g.product(name+'_qc_measured', name+' concentration measured', M.QC, inferred=True)
  g.react(name+'_quantitation', 'INFERRED — quantify the '+name+' gel eluate by Qubit',
          K.GENERIC, ((aliquot,I.TEMPLATE),(qubit,I.CONDITION)), (measured,),
          source=quant_source, changes_molecule=False)
  g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Separate analytical sample.'))
  g.declare_reviewed_scope((name+'_qc_split',name+'_quantitation',retained.id),quant_source)
  return retained

 atac=quantify_library('atac',extract_slice('atac',atac_slice,'50'))
 hashes=quantify_library('hash',extract_slice('hash',hash_slice,'25'))
 g.declare_reviewed_scope(('gel_eluate_qubit',),quant_source)
 g.sequence(atac, SequencingPlan(
     library=ATAC_LIBRARY, primers=CUSTOM_SEQ_PRIMERS, acquired_roles=sp.ROLES,
     read_lengths={'Read 1': 51, 'Read 2': 51, 'Index 1 (i7)': 18, 'Index 2 (i5)': 18},
     read_uses={'Read 1': 'include', 'Read 2': 'include', 'Index 1 (i7)': 'extract', 'Index 2 (i5)': 'extract'},
     limitation=('The illustrated custom Index 2 contact extends toward T5 and then P5. The '
                 'published recipe reports P5 before T5. The library positions are shown '
                 'with the reported recipe; the physical i5 acquisition direction remains open.'),
 ))
 g.sequence(hashes, SequencingPlan(
     library=HASH_LIBRARY, primers=HASH_SEQ_PRIMERS, acquired_roles=sp.ROLES,
     read_lengths={'Read 1': 18, 'Index 1 (i7)': 10, 'Index 2 (i5)': 10},
     read_uses={role_: 'extract' for role_ in sp.ROLES},
     limitation=('The printed capture order puts the capture-well barcode after the UMI '
                 'in Read 1 and the PCR P5 barcode at Index 2. The published read description '
                 'assigns those two barcodes in the opposite order. The illustrated 199-bp '
                 'model uses the printed oligos and standard Nextera sites.'),
 ))
 g.declare_reviewed_scope((*REVIEWED, pcr_program.id),SOURCE);return g.require_publishable()
REVIEWED=('nuclei','hash_oligo','hash','fixative','fix','sample_peers','pool_samples','fix_wash_selection','fix_wash','freeze','freeze_thaw','firstwell_rule','firstwell','capture_oligo','anneal_conditions','anneal','capture_pol','extend_hash','indexed_tn5_adapters','tn5','tagment','stop_mix','stop','firstwell_peers','pool_firstwell','sort_dapi','stain_for_sort','sort_rule','second_well_buffer','sort','proteinase','reverse_crosslinks','pcr_p5','pcr_p7','pcr_mix','initial_hold','initial_extension','pcr','pcrwell_peers','pool_pcr','column_bind_selection','column_bind','column_selection','column','gel_run_conditions','gel_run','gel_selection','gel','atac_gel_extraction_kit','atac_gel_extraction','hash_gel_extraction_kit','hash_gel_extraction','atac_library','hash_library')
