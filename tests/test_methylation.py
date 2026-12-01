"""Methylation-assisted phasing.

The locus is built the way longhap's methylation step is meant to help.  Two
clusters of heterozygous variants sit far enough apart that no read covers a
variant from both, so read-backed phasing has to stop between them.  The reads
themselves do *overlap*, though, over a stretch carrying haplotype-specific
methylation: haplotype 0 reads are methylated there and haplotype 1 reads are
not.  That shared, differentially methylated stretch is the only thing that can
tie the right-hand reads to the left-hand haplotypes.

Note this is an overlap, not a span: a read reaching from one cluster's variants
into the other's would link them directly and the methylation step would have
nothing left to do.
"""
import numpy as np
import pytest

from synthetic import ReadSpec, alternating_snvs, cpg_positions

LEFT = [600, 700, 800]
RIGHT = [2400, 2500, 2600]
POSITIONS = LEFT + RIGHT
OVERLAP = (1400, 1600)     # where the two read sets meet


def build_reads(ref_seq, methylate=True):
    """Twelve reads over each cluster, meeting in the overlap window."""
    sites = cpg_positions(ref_seq, OVERLAP[0], OVERLAP[1], 60)
    specs = []
    for i in range(24):
        hap = i % 2
        start, end = (400, 1600) if i < 12 else (1400, 2800)
        meth = None
        if methylate:
            in_read = [p for p in sites if start <= p < end]
            prob = 0.95 if hap == 0 else 0.05
            meth = {p: prob for p in in_read}
        specs.append(ReadSpec(start, end, hap, name=f'r{i}', methylation=meth))
    return specs, sites


@pytest.fixture
def methylation_locus(make_locus):
    def _make(methylate=True):
        holder = {}

        def build(seq):
            holder['seq'] = seq
            return alternating_snvs(seq, POSITIONS, '010101')

        specs_holder = {}

        class _Specs(list):
            pass

        # make_locus needs the reference before reads can be rendered, so the
        # variant callback stashes the sequence and reads are built after.
        locus = make_locus(build, length=3200, read_specs=[])
        specs, sites = build_reads(holder['seq'], methylate)
        specs_holder['sites'] = sites
        return locus, specs, sites, holder['seq']
    return _make


def test_variant_data_alone_cannot_bridge_the_gap(make_locus, run_longhap, write_bam):
    """Baseline: with no methylation the two clusters stay separate blocks."""
    holder = {}

    def build(seq):
        holder['seq'] = seq
        return alternating_snvs(seq, POSITIONS, '010101')

    locus = make_locus(build, length=3200, read_specs=[])
    specs, _ = build_reads(holder['seq'], methylate=False)
    locus.bam_path = write_bam(holder['seq'], specs, locus.variants, name='m0.bam')

    lh = run_longhap(locus, write=False)
    assert len(lh.block_ends) >= 2, (
        f'expected two blocks without methylation, got {lh.block_ends}')


def test_methylation_step_joins_the_two_clusters(
        make_locus, run_longhap, write_bam, write_methylation_bed):
    holder = {}

    def build(seq):
        holder['seq'] = seq
        return alternating_snvs(seq, POSITIONS, '010101')

    locus = make_locus(build, length=3200, read_specs=[])
    specs, sites = build_reads(holder['seq'], methylate=True)
    locus.bam_path = write_bam(holder['seq'], specs, locus.variants, name='m1.bam')
    bed = write_methylation_bed([(p, 24, 50.0) for p in sites])

    lh = run_longhap(locus, write=False, methylation_calls_f=bed)
    assert len(lh.block_ends) == 1, (
        f'methylation should have joined the two clusters, got {lh.block_ends}')


def test_methylation_discriminates_the_two_haplotypes(
        make_locus, run_longhap, write_bam, write_methylation_bed, monkeypatch):
    """The likelihoods separate cleanly; only the threshold rejects them.

    This is the evidence behind ISSUE-15: the per-read scores for the correct
    and incorrect haplotype are far apart, yet both sit below log10(0.5), so the
    assignment rule discards a decision it had already made correctly.
    """
    from longhap import LongHap
    scores = []
    original = LongHap.calculate_probability_of_reads_belonging_to_haplotype_based_on_methylation

    def spy(*args, **kwargs):
        out = original(*args, **kwargs)
        scores.append(np.asarray(out).ravel())
        return out

    monkeypatch.setattr(
        LongHap,
        'calculate_probability_of_reads_belonging_to_haplotype_based_on_methylation',
        staticmethod(spy))

    holder = {}

    def build(seq):
        holder['seq'] = seq
        return alternating_snvs(seq, POSITIONS, '010101')

    locus = make_locus(build, length=3200, read_specs=[])
    specs, sites = build_reads(holder['seq'], methylate=True)
    locus.bam_path = write_bam(holder['seq'], specs, locus.variants, name='m1b.bam')
    bed = write_methylation_bed([(p, 24, 50.0) for p in sites])
    run_longhap(locus, write=False, methylation_calls_f=bed)

    assert len(scores) >= 2, 'the methylation step never scored any read'
    p_hap1, p_hap2 = scores[0], scores[1]
    margin = np.abs(p_hap1 - p_hap2)
    assert margin.min() > 10, f'haplotypes are not separated: margins {margin}'
    assert max(p_hap1.max(), p_hap2.max()) < np.log10(0.5), (
        'summed log-likelihoods sit below the single-site threshold the code '
        f'compares them to: best score {max(p_hap1.max(), p_hap2.max())}, '
        f'threshold {np.log10(0.5)}')


def test_methylation_leaves_variant_phasing_within_a_cluster_intact(
        make_locus, run_longhap, write_bam, write_methylation_bed):
    holder = {}

    def build(seq):
        holder['seq'] = seq
        return alternating_snvs(seq, POSITIONS, '010101')

    locus = make_locus(build, length=3200, read_specs=[])
    specs, sites = build_reads(holder['seq'], methylate=True)
    locus.bam_path = write_bam(holder['seq'], specs, locus.variants, name='m2.bam')
    bed = write_methylation_bed([(p, 24, 50.0) for p in sites])

    lh = run_longhap(locus, write=False, methylation_calls_f=bed)
    hap = lh.haplotypes[0]
    truth = [v.hap[0] for v in locus.variants]
    # within each cluster the read data alone settles the phase
    for cluster in (slice(0, 3), slice(3, 6)):
        got, want = hap[cluster], truth[cluster]
        flipped = [1 - w for w in want]
        assert list(got) == list(want) or list(got) == flipped, \
            f'{list(got)} matches neither {list(want)} nor {flipped}'


def test_differentially_methylated_sites_are_reported(
        make_locus, run_longhap, write_bam, write_methylation_bed, tmp_path):
    holder = {}

    def build(seq):
        holder['seq'] = seq
        return alternating_snvs(seq, POSITIONS, '010101')

    locus = make_locus(build, length=3200, read_specs=[])
    specs, sites = build_reads(holder['seq'], methylate=True)
    locus.bam_path = write_bam(holder['seq'], specs, locus.variants, name='m3.bam')
    bed = write_methylation_bed([(p, 24, 50.0) for p in sites])
    out = str(tmp_path / 'dms.tsv')

    lh = run_longhap(locus, methylation_calls_f=bed,
                     output_differentially_methylated_sites=out)
    header = open(out).readline().split()
    assert header[:3] == ['chrom', 'start', 'end'], header


def test_reads_without_mm_tags_are_skipped_by_the_methylation_step(
        make_locus, run_longhap, write_bam, write_methylation_bed):
    """Half the reads carry no MM tag; the run must still complete."""
    holder = {}

    def build(seq):
        holder['seq'] = seq
        return alternating_snvs(seq, POSITIONS, '010101')

    locus = make_locus(build, length=3200, read_specs=[])
    specs, sites = build_reads(holder['seq'], methylate=True)
    for spec in specs[::3]:
        spec.methylation = None
    locus.bam_path = write_bam(holder['seq'], specs, locus.variants, name='m4.bam')
    bed = write_methylation_bed([(p, 24, 50.0) for p in sites])

    lh = run_longhap(locus, write=False, methylation_calls_f=bed)
    assert lh.transition_matrix.shape[2] == len(POSITIONS) - 1


def test_methylation_with_no_informative_sites_is_a_no_op(
        make_locus, run_longhap, write_bam, write_methylation_bed):
    """A BED whose sites all fail the coverage/ratio filter must change nothing."""
    holder = {}

    def build(seq):
        holder['seq'] = seq
        return alternating_snvs(seq, POSITIONS, '010101')

    locus = make_locus(build, length=3200, read_specs=[])
    specs, sites = build_reads(holder['seq'], methylate=True)
    locus.bam_path = write_bam(holder['seq'], specs, locus.variants, name='m5.bam')

    baseline = run_longhap(locus, write=False).transition_matrix.copy()
    # coverage below 10 and ratio outside (20, 80): every site is filtered out
    bed = write_methylation_bed([(p, 4, 95.0) for p in sites])
    got = run_longhap(locus, write=False, methylation_calls_f=bed).transition_matrix
    assert np.allclose(got, baseline)


# --- FORMAT/MP and FORMAT/NMP: which variants were phased via methylation -----

INT_MISSING = -2147483648


def _joined_locus(make_locus, write_bam, write_methylation_bed, methylate=True, name='m6.bam'):
    holder = {}

    def build(seq):
        holder['seq'] = seq
        return alternating_snvs(seq, POSITIONS, '010101')

    locus = make_locus(build, length=3200, read_specs=[])
    specs, sites = build_reads(holder['seq'], methylate=methylate)
    locus.bam_path = write_bam(holder['seq'], specs, locus.variants, name=name)
    bed = write_methylation_bed([(p, 24, 50.0) for p in sites])
    return locus, bed


def _read_meth_tags(path):
    """[(pos, ps, mp, nmp)] with missing values as None."""
    from cyvcf2 import VCF

    def val(v, tag):
        x = int(v.format(tag)[0][0])
        return None if x == INT_MISSING else x
    return [(v.POS, val(v, 'PS'), val(v, 'MP'), val(v, 'NMP')) for v in VCF(path)]


def test_methylation_tags_are_declared_in_the_header(
        make_locus, run_longhap, write_bam, write_methylation_bed):
    from cyvcf2 import VCF
    locus, bed = _joined_locus(make_locus, write_bam, write_methylation_bed)
    lh = run_longhap(locus, methylation_calls_f=bed)
    vcf = VCF(lh.output_vcf)
    fmt = {h['ID']: h for h in vcf.header_iter() if h['HeaderType'] == 'FORMAT'}
    for tag in ('MP', 'NMP'):
        assert tag in fmt, f'FORMAT/{tag} missing from header'
        assert fmt[tag]['Number'] == '1' and fmt[tag]['Type'] == 'Integer'


def test_methylation_junction_is_tagged_on_the_first_variant_after_it(
        make_locus, run_longhap, write_bam, write_methylation_bed):
    locus, bed = _joined_locus(make_locus, write_bam, write_methylation_bed)
    lh = run_longhap(locus, methylation_calls_f=bed)
    recs = _read_meth_tags(lh.output_vcf)
    assert len({ps for _, ps, _, _ in recs}) == 1, recs
    # exactly one methylation junction: between the last LEFT and the first RIGHT variant
    assert [pos for pos, _, mp, _ in recs if mp == 1] == [RIGHT[0]], recs
    # NMP counts methylation junctions from the block start: 0 on the left cluster, 1 on the right
    assert [nmp for _, _, _, nmp in recs] == [0] * len(LEFT) + [1] * len(RIGHT), recs


def test_no_methylation_tags_without_methylation_input(
        make_locus, run_longhap, write_bam, write_methylation_bed):
    locus, _ = _joined_locus(make_locus, write_bam, write_methylation_bed, methylate=False, name='m7.bam')
    lh = run_longhap(locus)
    recs = _read_meth_tags(lh.output_vcf)
    assert all(mp in (0, None) and nmp in (0, None) for _, _, mp, nmp in recs), recs


def test_methylation_tags_survive_cached_transition_matrices(
        make_locus, run_longhap, write_bam, write_methylation_bed, tmp_path):
    locus, bed = _joined_locus(make_locus, write_bam, write_methylation_bed, name='m8.bam')
    cache = dict(output_transition_matrix=str(tmp_path / 'tm.npz'),
                 output_read_states=str(tmp_path / 'rs.json'),
                 output_variant_read_mapping=str(tmp_path / 'vrm.json'),
                 output_unphaseable_variants=str(tmp_path / 'unph.npz'),
                 output_allele_coverage=str(tmp_path / 'cov.npz'),
                 output_transition_matrix_meth=str(tmp_path / 'tm_meth.npz'))
    lh = run_longhap(locus, methylation_calls_f=bed, **cache)
    fresh = _read_meth_tags(lh.output_vcf)
    assert (tmp_path / 'tm_meth.npz').exists()
    lh = run_longhap(locus, methylation_calls_f=bed, **cache)
    assert _read_meth_tags(lh.output_vcf) == fresh


# --- FORMAT/TP: probability of each phase step ----------------------------------

def _read_tp(path):
    """[(pos, ps, mp, tp)] with missing values as None."""
    from cyvcf2 import VCF
    out = []
    for v in VCF(path):
        ps = int(v.format('PS')[0][0])
        mp = int(v.format('MP')[0][0])
        tp = float(v.format('TP')[0][0])
        out.append((v.POS, None if ps == INT_MISSING else ps, None if mp == INT_MISSING else mp,
                    None if np.isnan(tp) else tp))
    return out


def test_transition_probability_is_declared_in_the_header(
        make_locus, run_longhap, write_bam, write_methylation_bed):
    from cyvcf2 import VCF
    locus, bed = _joined_locus(make_locus, write_bam, write_methylation_bed, name='tp1.bam')
    lh = run_longhap(locus, methylation_calls_f=bed)
    vcf = VCF(lh.output_vcf)  # header records point into the reader, so it must outlive them
    fmt = {h['ID']: h for h in vcf.header_iter() if h['HeaderType'] == 'FORMAT'}
    assert fmt['TP']['Number'] == '1' and fmt['TP']['Type'] == 'Float'


def test_transition_probability_is_missing_only_at_block_starts(
        make_locus, run_longhap, write_bam, write_methylation_bed):
    locus, bed = _joined_locus(make_locus, write_bam, write_methylation_bed, methylate=False, name='tp2.bam')
    lh = run_longhap(locus)
    recs = _read_tp(lh.output_vcf)
    # no methylation: two blocks, one per cluster
    first_of_block, seen = set(), set()
    for pos, ps, _, _ in recs:
        if ps is not None and ps not in seen:
            seen.add(ps)
            first_of_block.add(pos)
    assert len(seen) == 2, recs
    for pos, ps, _, tp in recs:
        if pos in first_of_block or ps is None:
            assert tp is None, (pos, recs)
        else:
            assert 0.5 < tp <= 1.0, (pos, recs)


def test_transition_probability_covers_the_methylation_junction(
        make_locus, run_longhap, write_bam, write_methylation_bed):
    locus, bed = _joined_locus(make_locus, write_bam, write_methylation_bed, name='tp3.bam')
    lh = run_longhap(locus, methylation_calls_f=bed)
    recs = _read_tp(lh.output_vcf)
    assert len({ps for _, ps, _, _ in recs}) == 1, recs
    assert recs[0][3] is None, recs
    junction = [tp for pos, _, mp, tp in recs if mp == 1]
    assert len(junction) == 1 and 0.5 < junction[0] <= 1.0, recs
    # every other step inside the block is read-backed and has a probability too
    assert all(tp is not None for _, _, _, tp in recs[1:]), recs


def test_transition_probability_matches_the_chosen_step(
        make_locus, run_longhap, write_bam, write_methylation_bed):
    """TP is the final transition matrix's entry for the orientation the path took."""
    locus, bed = _joined_locus(make_locus, write_bam, write_methylation_bed, name='tp4.bam')
    lh = run_longhap(locus, methylation_calls_f=bed)
    tm = lh.transition_matrix / lh.transition_matrix.sum(axis=1, keepdims=True)
    hap = lh.haplotypes[0]
    recs = _read_tp(lh.output_vcf)
    phased = [i for i in range(len(recs)) if hap[i] >= 0]
    for prev, cur in zip(phased, phased[1:]):
        expected = tm[int(hap[prev]), int(hap[cur]), prev]
        assert recs[cur][3] == pytest.approx(expected, rel=1e-5), (cur, recs)


def test_transition_probability_survives_cached_transition_matrices(
        make_locus, run_longhap, write_bam, write_methylation_bed, tmp_path):
    locus, bed = _joined_locus(make_locus, write_bam, write_methylation_bed, name='tp5.bam')
    cache = dict(output_transition_matrix=str(tmp_path / 'tm.npz'),
                 output_read_states=str(tmp_path / 'rs.json'),
                 output_variant_read_mapping=str(tmp_path / 'vrm.json'),
                 output_unphaseable_variants=str(tmp_path / 'unph.npz'),
                 output_allele_coverage=str(tmp_path / 'cov.npz'),
                 output_transition_matrix_meth=str(tmp_path / 'tm_meth.npz'))
    fresh = _read_tp(run_longhap(locus, methylation_calls_f=bed, **cache).output_vcf)
    cached = _read_tp(run_longhap(locus, methylation_calls_f=bed, **cache).output_vcf)
    assert cached == fresh
