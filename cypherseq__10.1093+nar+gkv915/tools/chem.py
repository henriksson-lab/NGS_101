"""CypherSeq: barcoded circular vector, p53 reconstruction by PCR, targeted RCA and genome-wide PCR routes."""
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / 'lib')]
from chemdraw import (Scene, Segment, Construct, feature, revcomp, panel, workflow_from_protocol_graph,
                      workflow_panel)
from protocol_graph import (ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S,
                            MolecularRelation as M, Terminal, Disposition, SequencingPlan,
                            SourceDiscrepancy, SourceClaim, AnnotationSlot, DetailView)
from protocol_model import role, closed_circle, unsealed_circular_duplex, Drawing
from cohesive_assembly import CohesiveFragment, CircularCohesiveAssembly
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, StrandPCRGeometry, PrimerExtension, CircularPrimerBinding
from circular import ClosedCircle
from page import head, info
import seqprimers as sp
import illumina as il

PAGE_FILE = 'chem.html'
TITLE = 'CypherSeq: double-stranded barcoded circular vector'
NOTES = '01_chem.html'
SOURCE = ('Published PMC4756847 (Nucleic Acids Res 44:e22) Materials and Methods, Results and Figures 1 and 4; '
          'published supplement File012 Tables SI1-SI8 and File007 Figure S1-S4 legends. The Nextera v1.0 '
          'arms are the oligos printed in Table SI1/SI8; the hg19 TP53 exon 5 reference is a retrieved genome window.')

# Table SI1 (File012), verbatim.
SI1_N701 = ('GATACAGGATCCAATGATACGGCGACCACCGAGATCTACACTAGATCGCGCCTCCCTCGCGCCATCAGAGATGTGTATAAGAGACAG'
            'NNNNNNNCCCGGGNNNNNNNCTGTCTCTTATACACATCTCTGAGCGGGCTGGCAAGGCAGACCGTAAGGCGAATCTCGTATGCCGTCTTCTGCTTGGAATTCGATACA')
SI1_N702_INDEX = 'CGTACTAG'
SI2_FWD = 'GATACAGGATCCAATGATACGG'
SI2_REV = 'TGTATCGAATTCCAAGCAGAAG'
SI3_FWD = 'TCTGTCTCCTTCCTCTTCCTACA'
SI3_REV = 'AACCAGCCCTGTCGTCTCT'
SI4_P1 = 'AATGATACGGCGACCACCGA'
SI4_P2 = 'CAAGCAGAAGACGGCATACGA'
SI6_RCA = 'GTGCAGCTGTGGGTTGATT'
# hg19 chr17:7,578,333-7,578,577 (UCSC API, retrieved 2026-12-21), TP53 sense strand: the SI3 amplicon.
TP53_AMPLICON = ('TCTGTCTCCTTCCTCTTCCTACAGTACTCCCCTGCCCTCAACAAGATGTTTTGCCAACTGGCCAAGACCTGCCCTGTGCAGCTGTGGGTTGATT'
                 'CCACACCCCCGCCCGGCACCCGCGTCCGCGCCATGGCCATCTACAAGCAGTCACAGCACATGACGGAGGTTGTGAGGCGCTGCCCCCACCATGAGC'
                 'GCTGCTCAGATAGCGATGGTGAGCAGCTGGGGCTGGAGAGACGACAGGGCTGGTT')
# AfeI AGC^GCT and ScaI AGT^ACT are both blunt; they cut inside the amplicon, so the released insert lies between them.
P53_INSERT = TP53_AMPLICON[TP53_AMPLICON.find('AGTACT') + 3:TP53_AMPLICON.find('AGCGCT') + 3]

READ_PRIMERS = (
    sp.custom('Read 1', 'Nextera v1.0 Read 1 primer', 'GCCTCCCTCGCGCCATCAGAGATGTGTATAAGAGACAG', SOURCE),
    sp.custom('Read 2', 'Nextera v1.0 Read 2 primer', 'GCCTTGCCAGCCCGCTCAGAGATGTGTATAAGAGACAG', SOURCE),
    sp.custom('Index 1 (i7)', 'Nextera v1.0 Index Read primer', 'CTGTCTCTTATACACATCTCTGAGCGGGCTGGCAAGGCAGACCG', SOURCE),
)


def tag(name, ident):
    return Segment(name, 'N' * 7, placeholder=True, feature=feature(ident, 'umi', 'random',
                   note='Seven random bases on one side of the SmaI site; the pair forms the 14-base family identifier'))


def cassette_pieces(index='TAAGGCGA', index_name='N701 index'):
    """The 195-nt Table SI1 oligo as named regions (top strand, 5'->3')."""
    pieces = [Segment('Left cloning flank', 'GATACA'), Segment('BamHI site', 'GGATCC'),
              Segment('P5 arm', il.P5), Segment('N501 index', 'TAGATCGC',
                                                feature=feature('cypher_i5', 'sample_index', 'fixed')),
              Segment('Nextera Read 1 site', 'GCCTCCCTCGCGCCATCAGAGATGTGTATAAGAGACAG'),
              tag('First molecular barcode', 'cypher_tag_a'), Segment('SmaI site', 'CCCGGG'),
              tag('Second molecular barcode', 'cypher_tag_b'),
              Segment('Nextera Index Read site', 'CTGTCTCTTATACACATCTCTGAGCGGGCTGGCAAGGCAGACCG'),
              Segment(index_name, index, feature=feature('cypher_i7', 'sample_index', 'fixed')),
              Segment('P7 arm', 'ATCTCGTATGCCGTCTTCTGCTTG'), Segment('EcoRI site', 'GAATTC'),
              Segment('Right cloning flank', 'GATACA')]
    if index == 'TAAGGCGA' and ''.join(p.top for p in pieces) != SI1_N701.replace('N' * 7, 'N' * 7):
        raise ValueError('cassette regions must reproduce the printed Table SI1 oligo')
    return pieces


def cassette_core():
    """EcoRI/BamHI-cut cassette between the two cohesive ends (BamHI left overhang GATC, EcoRI right overhang AATT)."""
    p = {s.name: s for s in cassette_pieces()}
    return (Segment('BamHI-cut remainder', 'C'), p['P5 arm'], p['N501 index'], p['Nextera Read 1 site'],
            p['First molecular barcode'], p['SmaI site'], p['Second molecular barcode'],
            p['Nextera Index Read site'], p['N701 index'], p['P7 arm'], Segment('EcoRI-cut remainder', 'G'))


CASSETTE_FRAGMENT = CohesiveFragment('digested CypherSeq cassette', 'GATC', cassette_core(), 'AATT', '5-prime', '5-prime')
BACKBONE = role('pUC19 backbone with bla and ori')
VECTOR_FRAGMENT = CohesiveFragment('EcoRI/BamHI pUC19 backbone', 'AATT', (BACKBONE,), 'GATC', '5-prime', '5-prime',
                                   inferred=True)
ASSEMBLY_IDS = ('cassette_gel_kept', 'vector_gel_kept')


def circle_parts(insert=None):
    """One strand of the sequenced circle; with ``insert`` the SmaI site is opened and the insert placed between its halves."""
    p = {s.name: s for s in cassette_pieces()}
    mid = [Segment('SmaI site', 'CCCGGG')] if insert is None else [
        Segment('SmaI half CCC', 'CCC'), *insert, Segment('SmaI half GGG', 'GGG')]
    return [Segment('BamHI junction', 'GATCC'), p['P5 arm'], p['N501 index'], p['Nextera Read 1 site'],
            p['First molecular barcode'], *mid, p['Second molecular barcode'], p['Nextera Index Read site'],
            p['N701 index'], p['P7 arm'], Segment('EcoRI junction', 'GAATT'), BACKBONE]


def smai_opened(insert=None):
    """Linear vector after SmaI (CCC^GGG, blunt), starting after the cut."""
    parts = circle_parts(None)
    i = [s.name for s in parts].index('SmaI site')
    return [Segment('SmaI half GGG', 'GGG'), *parts[i + 1:], *parts[:i], Segment('SmaI half CCC', 'CCC')]


def p53_insert_segments(split_primer=True):
    i = P53_INSERT.find(SI6_RCA)
    return [Segment('TP53 exon 5 insert 5′ part', P53_INSERT[:i], inferred=True),
            Segment('RCA primer site', SI6_RCA, inferred=True),
            Segment('TP53 exon 5 insert 3′ part', P53_INSERT[i + len(SI6_RCA):], inferred=True)]


def genome_insert(name):
    return [role(name, inferred=True)]


def duplex(parts, label, **kw):
    return Scene.duplex(list(parts), label=label,
                        unpaired=tuple(s.name + "'" for s in parts if s.is_role_token()), **kw)


def library_parts(insert):
    p = {s.name: s for s in cassette_pieces()}
    return [p['P5 arm'], p['N501 index'], p['Nextera Read 1 site'], p['First molecular barcode'],
            Segment('SmaI half CCC', 'CCC'), *insert, Segment('SmaI half GGG', 'GGG'),
            p['Second molecular barcode'], p['Nextera Index Read site'], p['N701 index'], p['P7 arm']]


def library(insert):
    return Construct(library_parts(insert), name='CypherSeq amplicon')


def rotated_strand(parts, start_segment, offset, copies=2):
    """RCA product: the sense strand, repeated from a primer that lies inside ``start_segment``."""
    names = [s.name for s in parts]
    i = names.index(start_segment)
    seg = parts[i]
    head_part = Segment(seg.name + ' (after primer)', seg.top[offset:], inferred=seg.inferred)
    tail_part = Segment(seg.name + ' (before primer)', seg.top[:offset], inferred=seg.inferred)
    one = [head_part, *parts[i + 1:], *parts[:i], tail_part]
    out = []
    for n in range(copies):
        out += [Segment('repeat %d: %s' % (n + 1, s.name), s.top, placeholder=s.placeholder,
                        feature=s.feature, inferred=s.inferred) for s in one]
    return out


# ---------------------------------------------------------------------------------------------------------------------

def clean(g, key, x, label, selection, *, state=None):
    z = g.input(key + '_selection', selection, K.SELECTION)
    y = g.product(key + '_kept', label, K.MOLECULAR, state=x.state if state is None else state,
                  chemical_state=x.chemical_state)
    w = g.product(key + '_removed', 'Material removed by ' + selection.lower(), K.WASTE)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (z, R.SELECTION)), (y, w))
    g.discard(w, 'Physical separation; no perfect selectivity is claimed.')
    return y


def aliquot(g, key, x, label, qc_label):
    y = g.product(key + '_production', label, K.MOLECULAR, state=x.state, chemical_state=x.chemical_state)
    z = g.product(key + '_assay', qc_label, K.QC)
    g.react(key, qc_label, S.SPLIT, ((x, R.TEMPLATE),), (y, z), changes_molecule=False,
            reason='A separate analytical aliquot is taken; the production material is unchanged.')
    g.terminals[z.id] = Terminal(z.id, Disposition.QC, 'Analytical aliquot; it does not become the sequencing substrate.')
    return y


def enzyme_step(g, key, x, label, kind, enzyme, product_label, state, *, conditions=None, chemical_state=None,
                waste=None, geometry=None, relations=()):
    e = g.input(key + '_enzyme', enzyme, K.CATALYST)
    ports = [(x, R.TEMPLATE), (e, R.CATALYST)]
    if conditions:
        c = g.input(key + '_condition', conditions, K.CONDITION)
        ports.append((c, R.CONDITION))
    y = g.product(key + '_out', product_label, K.MOLECULAR, state=state, chemical_state=chemical_state)
    outs = [y]
    if waste:
        w = g.product(key + '_waste', waste, K.WASTE)
        outs.append(w)
    g.react(key, label, kind, ports, outs, geometry=geometry, relations=relations)
    if waste:
        g.discard(w, 'Removed by the following gel or column purification; no perfect separation is claimed.')
    return y


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    # ---- the CypherSeq cassette -------------------------------------------------------------------------------------
    pieces = cassette_pieces()
    ultramer = g.input('ultramer', 'PAGE Ultramer N701 (195 nt, Table SI1)', K.OLIGO,
                       state=_single(pieces, 'Table SI1 N701 oligo'))
    fwd = g.input('si2_fwd', 'Nextera-adapter primer, forward (Table SI2)', K.OLIGO,
                  state=_oligo('si2_fwd', SI2_FWD))
    rev = g.input('si2_rev', 'Nextera-adapter primer, reverse (Table SI2)', K.OLIGO,
                  state=_oligo('si2_rev', SI2_REV))
    pfu = g.input('pfu', 'PfuUltra High-Fidelity DNA polymerase', K.CATALYST)
    nts = g.input('pfu_nts', 'Deoxynucleotides for the two cycles', K.MOLECULAR)
    cond = g.input('pfu_cycle', 'Two cycles; 95 C for 1 min and 64 C for 10 min per cycle', K.CONDITION)
    template = Construct(pieces, name='Table SI1 N701 oligo')
    ds = g.product('cassette_ds_out', 'Double-stranded sequencing cassette', K.MOLECULAR,
                   state=duplex(pieces, 'double-stranded cassette'))
    g.react('cassette_ds', 'Two PCR cycles make the oligo double-stranded', S.PCR,
            ((ultramer, R.TEMPLATE), (fwd, R.STRUCTURAL), (rev, R.STRUCTURAL), (pfu, R.CATALYST),
             (nts, R.NUCLEOTIDES), (cond, R.CONDITION)), (ds,),
            geometry=PCRGeometry.exact(template, PCRPrimer('SI2 forward', SI2_FWD), PCRPrimer('SI2 reverse', SI2_REV),
                                       statement='Table SI2 primers match the first 22 and last 22 bases of the Table SI1 oligo.'))
    x = aliquot(g, 'smai_check', ds, 'Cassette kept for cloning', 'SmaI digest and gel check that the product is double-stranded')
    x = clean(g, 'cassette_clean', x, 'Purified double-stranded cassette', 'DNA Clean and Concentrator-5 column purification')
    flanks = g.product('cassette_flanks', 'Cloning flanks removed by the double digest', K.WASTE)
    enz = g.input('cassette_cut_enzyme', 'BamHI-HF and EcoRI-HF', K.CATALYST)
    cut = g.product('cassette_cut_out', 'Cassette with BamHI and EcoRI cohesive ends', K.MOLECULAR,
                    state=CASSETTE_FRAGMENT.scene(), chemical_state=CASSETTE_FRAGMENT)
    g.react('cassette_cut', 'BamHI and EcoRI cut both ends of the cassette', S.DIGESTION,
            ((x, R.TEMPLATE), (enz, R.CATALYST)), (cut, flanks))
    g.discard(flanks, 'Short cut-off flanks are not carried into the vector.')
    cassette = clean(g, 'cassette_gel', cut, 'Gel-purified digested cassette', 'Low-melt agarose gel band extraction (Zymoclean)')
    # ---- the vector --------------------------------------------------------------------------------------------------
    puc = g.input('puc19', 'pUC19', K.MOLECULAR, primary=False, inferred=True,
                  state=closed_circle('pUC19 (backbone not drawn)', (
                      Segment('EcoRI site', 'GAATTC'), role('pUC19 multiple-cloning segment with SmaI'),
                      Segment('BamHI site', 'GGATCC'), BACKBONE), closure_label='closed plasmid'))
    big = g.input('vector_cut_enzyme', 'EcoRI and BamHI', K.CATALYST)
    vcut = g.product('vector_cut_out', 'pUC19 backbone with EcoRI and BamHI cohesive ends', K.MOLECULAR,
                     state=VECTOR_FRAGMENT.scene(), chemical_state=VECTOR_FRAGMENT, inferred=True)
    small = g.product('vector_cut_small', 'Excised pUC19 multiple-cloning segment', K.WASTE)
    g.react('vector_cut', 'EcoRI and BamHI open pUC19 and release its multiple-cloning segment', S.DIGESTION,
            ((puc, R.TEMPLATE), (big, R.CATALYST)), (vcut, small))
    g.discard(small, 'Removed by gel purification of the backbone band.')
    vector = clean(g, 'vector_gel', vcut, 'Gel-purified pUC19 backbone', 'Low-melt agarose gel band extraction (Zymoclean)')
    assembly = CircularCohesiveAssembly(((cassette.id, CASSETTE_FRAGMENT), (vector.id, VECTOR_FRAGMENT)),
                                        'The BamHI overhang GATC and the EcoRI overhang AATT pair the cassette with the backbone in one orientation.')
    empty_parts = circle_parts(None)
    joint = g.product('empty_joint', 'Cassette annealed into the backbone by its cohesive ends', K.MOLECULAR,
                      state=Drawing(tuple(assembly.rows())), chemical_state=assembly.product('annealed cassette and backbone'))
    g.react('empty_anneal', 'The cohesive ends pair the cassette and the backbone', S.HYBRIDIZATION,
            ((cassette, R.TEMPLATE), (vector, R.STRUCTURAL)), (joint,), geometry=assembly,
            relations=(M.COHESIVE_ASSEMBLY,))
    ligase = g.input('empty_ligase', 'T4 DNA ligase (high concentration)', K.CATALYST)
    ligcond = g.input('empty_ligation_condition', 'Vector to insert 1:6; 16 C overnight', K.CONDITION)
    circ = g.product('empty_ligated', 'Closed CypherSeq vector', K.MOLECULAR,
                     state=closed_circle('CypherSeq vector', tuple(empty_parts), closure_label='ligated'),
                     chemical_state=assembly.product('ligated circle'))
    g.react('empty_ligate', 'T4 DNA ligase seals both junctions', S.NICK_SEALING,
            ((joint, R.TEMPLATE), (ligase, R.CATALYST), (ligcond, R.CONDITION)), (circ,),
            relations=(M.STRAND_ORDER,))
    x = clean(g, 'empty_ethanol', circ, 'Ethanol-precipitated vector DNA', 'Ethanol precipitation and resuspension in water')
    x = host_step(g, 'empty_transform', x, 'DH10B electroporation, carbenicillin selection and colony scraping',
                  'ElectroMAX DH10B T1 phage-resistant cells; 100 ug/ml carbenicillin plates at 37 C overnight')
    x = clean(g, 'empty_miniprep', x, 'Miniprep plasmid DNA', 'QIAquick spin miniprep')
    x = aliquot(g, 'empty_measure', x, 'Empty CypherSeq vector library',
                'Spectrophotometry and barcode-diversity sequencing (Figure S1)')
    # ---- vector for insertion --------------------------------------------------------------------------------------
    opened = enzyme_step(g, 'vector_smai', x, 'SmaI opens the vector between the two barcodes', S.DIGESTION, 'SmaI',
                         'Vector with blunt ends between the barcodes', duplex(smai_opened(), 'SmaI-opened vector'))
    dephos = enzyme_step(g, 'vector_phosphatase', opened, 'Phosphatase removes the vector 5′ phosphates', S.DEPHOSPHORYLATION,
                         'Antarctic phosphatase', 'Dephosphorylated blunt vector', duplex(smai_opened(), 'dephosphorylated vector'))
    vready = clean(g, 'vector_ready_gel', dephos, 'Blunt vector ready for insertion', 'Low-melt agarose gel band extraction (Zymo-Clean)')
    # ---- p53 reconstruction library (SKOV-3 exon 5) -----------------------------------------------------------------
    skov = g.input('skov3', 'SKOV-3 genomic DNA (DNeasy)', K.MOLECULAR, primary=True,
                   state=_single([Segment('TP53 exon 5 region (hg19 reference)', TP53_AMPLICON, inferred=True)],
                                 'SKOV-3 genomic DNA at TP53 exon 5'))
    f3 = g.input('si3_fwd', 'TP53 exon 5 forward primer (Table SI3)', K.OLIGO, state=_oligo('si3_fwd', SI3_FWD))
    r3 = g.input('si3_rev', 'TP53 exon 5 reverse primer (Table SI3)', K.OLIGO, state=_oligo('si3_rev', SI3_REV))
    gotaq = g.input('gotaq', 'GoTaq Hot Start polymerase master mix', K.CATALYST)
    gcond = g.input('gotaq_cycle', '30 cycles of 95 C 30 s, 63 C 30 s, 72 C 1 min', K.CONDITION)
    amp = g.product('tp53_amplicon', 'TP53 exon 5 PCR product', K.MOLECULAR,
                    state=duplex([Segment('TP53 exon 5 amplicon', TP53_AMPLICON, inferred=True)], 'TP53 exon 5 PCR product'),
                    inferred=True)
    g.react('tp53_pcr', 'PCR amplifies TP53 exon 5 from genomic DNA', S.PCR,
            ((skov, R.TEMPLATE), (f3, R.STRUCTURAL), (r3, R.STRUCTURAL), (gotaq, R.CATALYST), (gcond, R.CONDITION)), (amp,),
            geometry=PCRGeometry.exact(Construct([Segment('TP53 exon 5 region (hg19 reference)', TP53_AMPLICON, inferred=True)],
                                                 name='TP53 exon 5 region'),
                                       PCRPrimer('SI3 forward', SI3_FWD), PCRPrimer('SI3 reverse', SI3_REV),
                                       statement='Table SI3 primers sit at the two ends of the hg19 reference amplicon.'))
    topo_v = g.input('topo_vector', 'pCR4-TOPO vector (TOPO TA cloning kit; vendor sequence not drawn)', K.MOLECULAR)
    topo = g.product('wt_clone', 'Sequence-verified TOPO clone carrying wild-type exon 5', K.MOLECULAR,
                     state=closed_circle('pCR4-TOPO clone', (role('pCR4-TOPO vector, left of the insert', inferred=True),
                                                             Segment('TP53 exon 5 amplicon', TP53_AMPLICON, inferred=True),
                                                             role('pCR4-TOPO vector, right of the insert', inferred=True))))
    g.react('topo_clone', 'TOPO TA cloning, transformation of TOP10 cells, colony selection and capillary sequencing', S.MAGIC,
            ((amp, R.TEMPLATE), (topo_v, R.STRUCTURAL)), (topo,),
            reason='The vendor TOPO chemistry and the clone choice are described in the Methods only as a kit and a verification by capillary sequencing.')
    mut = g.input('mut_clones', 'Four sequence-verified mutant TOPO clones (MUT1 to MUT4)', K.MOLECULAR,
                  state=closed_circle('mutant TOPO clones', (role('pCR4-TOPO vector, left of the insert', inferred=True),
                                                             role('TP53 exon 5 with one substitution each', inferred=True),
                                                             role('pCR4-TOPO vector, right of the insert', inferred=True))))
    mix = g.product('clone_mix', 'Wild-type clone with the mutant clones diluted to 1 percent', K.MOLECULAR,
                    state=topo.state)
    g.react('clone_pool', 'The mutant clones are diluted into the wild-type clone', S.POOL,
            ((topo, R.TEMPLATE), (mut, R.TEMPLATE)), (mix,))
    ins = g.product('p53_insert_out', 'Exon 5 insert released from the TOPO vector', K.MOLECULAR,
                    state=duplex(p53_insert_segments(), 'TP53 exon 5 insert'), inferred=True)
    drest = g.product('p53_insert_rest', 'TOPO vector pieces', K.WASTE)
    enz2 = g.input('p53_digest_enzyme', 'AfeI and ScaI-HF (both leave blunt ends)', K.CATALYST)
    g.react('p53_digest', 'AfeI and ScaI release the exon 5 insert', S.DIGESTION,
            ((mix, R.TEMPLATE), (enz2, R.CATALYST)), (ins, drest))
    g.discard(drest, 'Separated from the insert on the gel.')
    insert = clean(g, 'p53_insert_gel', ins, 'Gel-purified exon 5 insert', 'Low-melt agarose gel band extraction (Zymoclean)')
    p53_lib = ligate_library(g, 'p53', insert, vready, p53_insert_segments(), 'exon 5 insert')
    # ---- genomic libraries ------------------------------------------------------------------------------------------
    human_lib = genomic_library(g, 'human', 'CaOV3 genomic DNA', 'CaOV3 genomic fragment', vready, 'Covaris S220, 150 bp')
    yeast_lib = genomic_library(g, 'yeast', 'S. cerevisiae S288C genomic DNA (Rather Rapid Genomic Prep)',
                                'S. cerevisiae genomic fragment', vready, 'Covaris 220, 150 bp')
    # ---- PCR finishing for the reconstruction and the yeast genome ---------------------------------------------------
    p53_loaded = pcr_finish(g, 'p53', p53_lib, p53_insert_segments(), 'Reconstruction library')
    yeast_loaded = pcr_finish(g, 'yeast', yeast_lib, genome_insert('S. cerevisiae genomic fragment'), 'Yeast genome library')
    # ---- targeted rolling circle amplification ---------------------------------------------------------------------
    rca_loaded = rca_route(g, human_lib, p53_lib)
    g.annotate(SourceDiscrepancy(
        'empty_ligate', 'A/T tailing: Taq in the Figure 1 legend, Klenow in the Methods',
        (SourceClaim('Figure 1 legend', 'The A-tailed fragments and T-tailed vectors are prepared by extended incubation with Taq polymerase and dATP or dTTP'),
         SourceClaim('Materials and Methods, TP53 exon 5 dilution library preparation', 'The SmaI-digested vector is incubated with Klenow fragment and dTTP, and the blunted fragments with Klenow fragment and dATP')),
        'The page draws the blunt SmaI route that the Methods describe in detail for the libraries; the T/A route is not drawn.',
        'Both statements are in the published article.',
        'Which polymerase made the tails is not settled. The page does not use the T/A route, so the drawn chemistry is not affected.'))
    cover_items(g)
    return g


def _single(parts, label):
    sc = Scene()
    sc.strand('strand', list(parts), label=label)
    return sc


def _oligo(name, seq):
    sc = Scene()
    sc.strand(name, [Segment(name, seq)], label=name)
    return sc


def host_step(g, key, x, label, conditions):
    host = g.input(key + '_host', 'Host cells', K.BIOLOGICAL)
    cond = g.input(key + '_condition', conditions, K.CONDITION)
    y = g.product(key + '_out', 'Plasmid DNA in the scraped colonies', K.MOLECULAR, state=x.state)
    g.react(key, label, S.MAGIC, ((x, R.TEMPLATE), (host, R.TEMPLATE), (cond, R.CONDITION)), (y,),
            reason='Bacterial replication copies each plasmid; every copy keeps its barcode pair. Cellular repair of unsealed nicks is not modelled.')
    return y


def ligate_library(g, key, insert, vector, insert_parts, what):
    """Blunt ligation of one insert into the SmaI-opened vector and recovery from bacteria."""
    vec_scene = duplex(smai_opened(), 'blunt vector')
    vec_scene.ligation_end('top', 'SmaI half GGG', kind='blunt', owner='adapter')
    ins_scene = duplex(insert_parts, what)
    ins_scene.ligation_end('top', insert_parts[0].name, kind='blunt', owner='substrate')
    geometry = AdapterLigationGeometry.known(
        'blunt', vec_scene, ins_scene,
        statement='Blunt vector ends from SmaI and blunt insert ends. The vector carries 5′ hydroxyls after phosphatase, so each junction keeps one nick.')
    ligase = g.input(key + '_ligase', 'T4 DNA ligase (high concentration)', K.CATALYST)
    cond = g.input(key + '_ligation_condition', 'Vector to insert 1:6; 16 C overnight', K.CONDITION)
    parts = circle_parts(insert_parts)
    out = g.product(key + '_ligated', 'Barcoded vector carrying the ' + what, K.MOLECULAR,
                    state=closed_circle('vector with ' + what, tuple(parts), closure_label='nicked at both junctions'),
                    inferred=True)
    g.react(key + '_ligate', 'T4 DNA ligase joins the insert to the vector between the two barcodes', S.LIGATION,
            ((insert, R.TEMPLATE), (vector, R.STRUCTURAL), (ligase, R.CATALYST), (cond, R.CONDITION)), (out,),
            geometry=geometry)
    x = clean(g, key + '_ethanol', out, 'Ethanol-precipitated ligation product', 'Ethanol precipitation and resuspension in water')
    x = host_step(g, key + '_transform', x, 'DH10B electroporation, carbenicillin selection and colony scraping',
                  'ElectroMAX DH10B T1 phage-resistant cells; carbenicillin plates at 37 C overnight')
    return clean(g, key + '_library', x, 'Library of barcoded vectors with ' + what, 'Miniprep of each plate; equal amounts pooled')


def genomic_library(g, key, label, fragment, vector, shear_condition):
    gdna = g.input(key + '_gdna', label, K.MOLECULAR, primary=True,
                   state=_single([role(label, inferred=True)], label))
    f = [role(fragment, inferred=True)]
    sheared = enzyme_step(g, key + '_shear', gdna, 'Focused ultrasound shears the DNA to short fragments', S.FRAGMENTATION,
                          'Covaris focused ultrasonicator', 'Sheared DNA', duplex(f, 'sheared fragments'),
                          conditions=shear_condition)
    sel = clean(g, key + '_size', sheared, 'Gel-isolated fragments', 'Agarose gel isolation of the fragment population')
    blunt = enzyme_step(g, key + '_blunt', sel, 'Quick Blunting repairs the fragment ends', S.END_REPAIR,
                        'Quick Blunting Kit (NEB)', 'Blunt-ended fragments', duplex(f, 'blunt fragments'))
    return ligate_library(g, key, blunt, vector, f, 'genomic fragments')


def pcr_finish(g, key, lib, insert_parts, label):
    parts = circle_parts(insert_parts)
    lib_parts = library_parts(insert_parts)
    f = g.input(key + '_library_primer_1', 'Library Primer 1 (Table SI4)', K.OLIGO, state=_oligo('library_primer_1', SI4_P1))
    r = g.input(key + '_library_primer_2', 'Library Primer 2 (Table SI4)', K.OLIGO, state=_oligo('library_primer_2', SI4_P2))
    taq = g.input(key + '_library_taq', 'GoTaq polymerase', K.CATALYST)
    cond = g.input(key + '_library_cycle', '5 cycles of 95 C 30 s, 63 C 30 s, 72 C 1 min', K.CONDITION)
    out = g.product(key + '_library_pcr', 'Linear cassette amplicons', K.MOLECULAR, state=duplex(lib_parts, label), inferred=True)
    g.react(key + '_pcr', 'Five PCR cycles copy the cassette with its insert and barcodes', S.PCR,
            ((lib, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL), (taq, R.CATALYST), (cond, R.CONDITION)), (out,),
            geometry=PCRGeometry.exact(Construct(parts, name='opened CypherSeq vector'), PCRPrimer('Library Primer 1', SI4_P1),
                                       PCRPrimer('Library Primer 2', SI4_P2),
                                       statement='Library Primer 1 matches the P5 arm and Library Primer 2 pairs with the P7 arm, on either side of the insert and both barcodes. The circle is drawn opened in the backbone.'))
    x = clean(g, key + '_pcr_gel', out, 'Gel-purified amplicons', 'Low-melt agarose gel band extraction (Zymoclean)')
    return load(g, key, x, lib_parts)


def load(g, key, x, lib_parts, *, name='MiSeq library'):
    run = 'Published PMC4756847, Illumina MiSeq sequencing Methods'
    cart = g.input(key + '_miseq_cartridge', 'MiSeq cartridge with the Nextera v1.0 Read 1, Index and Read 2 primers added (positions 12 to 14)',
                   K.CONDITION, source=run)
    loaded = g.product(key + '_loaded', 'Library diluted, denatured and loaded on the MiSeq', K.LIBRARY, state=x.state)
    g.react(key + '_load', 'The library is loaded on the MiSeq', S.GENERIC, ((x, R.TEMPLATE), (cart, R.CONDITION)), (loaded,),
            changes_molecule=False, source=run,
            reason='Quantification, dilution and denaturation do not change the molecule.')
    g.sequence(loaded, SequencingPlan(library=Construct(lib_parts, name='CypherSeq amplicon'), primers=READ_PRIMERS,
                                      acquired_roles=('Read 1', 'Index 1 (i7)', 'Read 2'),
                                      limitation='The Methods give the three Nextera v1.0 primers added to the cartridge. Run cycle counts and the index read are not reported; the analysis uses 151-nt paired reads that start with the 7-nt barcode and the 3-nt CCC linker. The displayed N701 index is the Table SI1 member; which index each library carried is stated only for the p53 libraries.'))
    return loaded


def rca_route(g, human_lib, p53_lib):
    spike_state = closed_circle('prepared circles', tuple(circle_parts(p53_insert_segments())))
    spike = g.product('spike_out', 'CaOV3 library with the p53 exon 5 library at one p53 copy per 10,000 genomic targets', K.MOLECULAR,
                      state=spike_state)
    g.react('spike', 'The p53 library is diluted into the CaOV3 library', S.POOL,
            ((human_lib, R.TEMPLATE), (p53_lib, R.TEMPLATE)), (spike,))
    primer = g.input('rca_primer', 'p53 RCA primer, 5′ biotin (Table SI6)', K.OLIGO,
                     state=_biotin_primer(), chemical_state='5′ biotin; the new strand carries one biotin at its start, not one per repeat')
    # the strand complementary to the primer is the strand opposite the sense insert
    site_parts = circle_parts(p53_insert_segments())
    sense = Construct(site_parts, name='sense circle strand')
    template_parts = [Segment(s.name + ' (template)', revcomp(s.top) if not s.placeholder else s.top, placeholder=s.placeholder,
                              inferred=s.inferred) for s in reversed(site_parts)]
    binding = CircularPrimerBinding(ClosedCircle(Construct(template_parts, name='template circle'), 'a', 'b'),
                                    Construct([Segment('p53 RCA primer', SI6_RCA)], name='p53 RCA primer'), len(SI6_RCA),
                                    primer_mod5='biotin')
    anneal = g.product('denature_out', 'Biotinylated primer annealed to the strand that is complementary to it', K.MOLECULAR,
                       state=Drawing(tuple(binding.rows())))
    cond = g.input('denature_condition', '95 C for 4 min, then stepwise cooling to 63 C in AccuTaq LA buffer', K.CONDITION)
    g.react('denature', 'The heat-denatured circles anneal the biotinylated primer', S.HYBRIDIZATION,
            ((spike, R.TEMPLATE), (primer, R.STRUCTURAL), (cond, R.CONDITION)), (anneal,))
    allot_y = g.product('rca_allocate_production', 'Denatured DNA added to the prewarmed polymerase mix', K.MOLECULAR, state=anneal.state)
    allot_z = g.product('rca_allocate_other', 'Remaining denatured DNA', K.MOLECULAR)
    g.react('rca_allocate', 'Part of the annealed DNA goes into the polymerase mix', S.SPLIT, ((anneal, R.TEMPLATE),),
            (allot_y, allot_z), changes_molecule=False,
            reason='Only an aliquot of the denatured DNA enters the rolling circle reaction.')
    g.terminals[allot_z.id] = Terminal(allot_z.id, Disposition.UNRESOLVED, 'The source does not report what became of the remaining denatured DNA.')
    off = site_parts
    i = [s.name for s in off].index('RCA primer site')
    strand_parts = rotated_strand(off, 'RCA primer site', 0, copies=2)
    concat = Scene()
    concat.strand('retained copy', strand_parts, mod5='biotin', label='New single-stranded rolling-circle product (two repeats shown)')
    concat.strand('original circles', (role('Independent original circular templates'),))
    bst = g.input('rca_bst', 'Bst 2.0 WarmStart DNA polymerase (120 U, 63 C for 96 h)', K.CATALYST)
    dn = g.input('rca_nts', 'dNTPs (2 mM each) and BSA', K.MOLECULAR)
    copied = g.product('rca_out', 'Biotin-bearing concatemer with the original circles', K.MOLECULAR, state=concat, inferred=True)
    g.react('rca', 'Strand displacement copies each circle many times around', S.EXTENSION,
            ((allot_y, R.TEMPLATE), (bst, R.CATALYST), (dn, R.NUCLEOTIDES)), (copied,))
    sel = g.input('affinity_selection', 'Dynabeads kilobaseBINDER streptavidin capture', K.SELECTION)
    kept = g.product('affinity_kept', 'Biotin-bearing RCA strands', K.MOLECULAR, state=_single(strand_parts, 'captured RCA strand'),
                     inferred=True)
    gone = g.product('affinity_removed', 'Original circles and unbound material', K.WASTE)
    g.react('affinity', 'Streptavidin beads capture the biotinylated strands', S.AFFINITY_CAPTURE,
            ((copied, R.TEMPLATE), (sel, R.SELECTION)), (kept, gone))
    g.discard(gone, 'Not retained on the beads; no perfect selectivity is claimed.')
    frag_parts = [Segment('RCA primer site (5′ end of unit)', SI6_RCA, inferred=True)] and library_parts(p53_insert_segments())
    precursor = Scene()
    precursor.strand('cassette-spanning fragment', frag_parts, label='INFERRED — 1 kb fragment spanning one cassette')
    shear = g.input('shear1kb_condition', 'Covaris S220 to 1 kb', K.CONDITION)
    frag = g.product('shear1kb_out', 'About 1 kb fragments of the concatemer', K.MOLECULAR, state=precursor, inferred=True)
    g.react('shear1kb', 'Shearing separates the concatemerised copies', S.FRAGMENTATION,
            ((kept, R.TEMPLATE), (shear, R.CONDITION)), (frag,))
    x = aliquot(g, 'ddpcr', frag, 'Sheared RCA product kept for library PCR',
                'ddPCR counts p53 exon 5 and total CypherSeq constructs')
    f = g.input('rca_library_primer_1', 'Library Primer 1 (Table SI4)', K.OLIGO, state=_oligo('library_primer_1', SI4_P1))
    r = g.input('rca_library_primer_2', 'Library Primer 2 (Table SI4)', K.OLIGO, state=_oligo('library_primer_2', SI4_P2))
    taq = g.input('rca_library_taq', 'PCR polymerase for the limited PCR', K.CATALYST)
    lib_state = duplex(library_parts(p53_insert_segments()), 'RCA library')
    out = g.product('rca_library_pcr', 'Linear cassette amplicons', K.MOLECULAR, state=lib_state, inferred=True)
    template = Construct(frag_parts, name='cassette-spanning fragment')
    g.react('rca_pcr', 'Limited PCR copies the cassette with its insert and barcodes', S.PCR,
            ((x, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL), (taq, R.CATALYST)), (out,),
            geometry=PCRGeometry.exact(template, PCRPrimer('Library Primer 1', SI4_P1), PCRPrimer('Library Primer 2', SI4_P2),
                                       statement='The sheared fragment drawn spans the whole cassette, so both Table SI4 primers find their sites.'))
    return load(g, 'rca', out, library_parts(p53_insert_segments()))


def _biotin_primer():
    sc = Scene()
    sc.strand('primer', [Segment('p53 RCA primer', SI6_RCA)], mod5='biotin', label='p53 RCA primer')
    return sc


def cover_items(g):
    g.declare_reviewed_scope(tuple(g.materials) + tuple(g.steps), SOURCE)


# ---------------------------------------------------------------------------------------------------------------------

def render_page():
    from protocol_views import SequencingReadout, assemble_page
    g = protocol_graph()
    complete = ' data-protocol-complete="true"' if g.publishable else ''
    return assemble_page(g, [
        head(TITLE), '<main class="wrap"' + complete + '><h1>' + TITLE + '</h1>',
        '<p>CypherSeq clones sample DNA into a plasmid whose sequencing cassette carries two random 7-base '
        'barcodes on either side of the cloning site. Each insert therefore gets a pair of barcodes, and '
        'copies of one insert are recognised by that pair. The library is either amplified by a few PCR '
        'cycles (the p53 reconstruction and the yeast genome) or enriched for p53 by rolling circle '
        'amplification before limited PCR (CaOV3). '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1093/nar/gkv915">Gregory et al., Nucleic Acids Research 44:e22 (2016)</a> · '
        '<a href="' + NOTES + '">Research notes and source evidence</a></p>',
        info('INFERRED — the cassette and primers are the printed Table SI1 to SI8 oligos. The p53 exon 5 bases are the '
             'hg19 reference between the printed Table SI3 primers, cut at the AfeI and ScaI sites that lie inside it; '
             'the SKOV-3 allele and the four mutant clones are not drawn. Genomic inserts and the pUC19 backbone are placeholders.'),
        AnnotationSlot.INTRO,
        '<h2>Blunt CaOV3 genomic fragments to the p53-enriched library (rolling circle amplification)</h2>',
        workflow_panel(workflow_from_protocol_graph(g, 'rca_loaded', stop_steps={'human_blunt'})),
        '<h2>SKOV-3 exon 5 clones to the p53 reconstruction library (PCR)</h2>',
        workflow_panel(workflow_from_protocol_graph(g, 'p53_loaded')),
        '<h2>Blunt yeast genomic fragments to the genome-wide library (PCR)</h2>',
        workflow_panel(workflow_from_protocol_graph(g, 'yeast_loaded', stop_steps={'yeast_blunt'})),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        '<p>Read 1 starts with the first 7-base barcode and the CCC linker, then reads the insert. Read 2 starts with the '
        'second barcode. Reads that share the barcode pair and the insert breakpoint are one family; the consensus of a family '
        'removes errors made after the barcodes were attached.</p>',
        '<h3>Targeted rolling circle route</h3>',
        SequencingReadout('rca_loaded', caption='INFERRED — p53-containing library after rolling circle amplification').render_library(g),
        '<h3>p53 reconstruction by PCR</h3>',
        SequencingReadout('p53_loaded', caption='INFERRED — p53 exon 5 insert').render_library(g),
        '<h3>Yeast genome by PCR</h3>',
        SequencingReadout('yeast_loaded', caption='INFERRED — genomic insert').render_library(g),
        '</section>',
        '<details><summary>Empty vector library and vector preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'vector_ready_gel_kept')),
        '</details>',
        '<details><summary>Primer and oligo orders</summary>',
        info('Cassette (N701): ' + SI1_N701 + ' (N702 differs in the index: ' + SI1_N702_INDEX + '). Primers: SI2 ' + SI2_FWD + ' / ' + SI2_REV
             + '; SI3 ' + SI3_FWD + ' / ' + SI3_REV + '; SI4 ' + SI4_P1 + ' / ' + SI4_P2 + '; SI6 (5′ biotin) ' + SI6_RCA + '.'),
        '</details>',
        '</main>',
    ])


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c = Check()
    g = protocol_graph()
    c('Publication gate accounts for every source item', g.publication_problems(), [])
    c('Three sequencing endpoints', sorted(g.sequencing), ['p53_loaded', 'rca_loaded', 'yeast_loaded'])
    c('Ligation of the cassette keeps both cohesive ends', CASSETTE_FRAGMENT.left + CASSETTE_FRAGMENT.right, 'GATCAATT')
    c('p53 insert lies between the ScaI and AfeI cuts', (P53_INSERT[:3], P53_INSERT[-3:]), ('ACT', 'AGC'))
    c('RCA primer site lies inside the insert', SI6_RCA in P53_INSERT, True)
    c('Insert has no SmaI site', 'CCCGGG' in P53_INSERT, False)
    src = Source(sources_root() / HERE.parent.name / 'nar_gkv915_supp_supp_gkv915_nar-01384-met-k-2015-File012.xlsx.txt',
                 'Published Tables SI1-SI8')
    if have(c, src):
        t = src.path.read_text()
        for label, seq in (('SI1 N701', SI1_N701), ('SI2 forward', SI2_FWD), ('SI2 reverse', SI2_REV), ('SI3 forward', SI3_FWD),
                           ('SI3 reverse', SI3_REV), ('SI4 primer 1', SI4_P1), ('SI4 primer 2', SI4_P2), ('SI6 primer', SI6_RCA),
                           ('SI8 Read 1 primer', READ_PRIMERS[0].seq), ('SI8 Index Read primer', READ_PRIMERS[2].seq)):
            c('Table prints ' + label, seq in t, True)
        c('Table SI1 N702 index', SI1_N702_INDEX in t, True)
    c('Finished page carries the completion marker', 'data-protocol-complete="true"' in render_page(), True)
    c.report()
