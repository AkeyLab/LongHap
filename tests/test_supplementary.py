"""Supplementary alignments: --use_supplementary and --supplementary_distance.

minimap2 splits ultra-long reads into a primary plus one or more supplementary
alignments.  Ignoring the supplementary ones throws away the only evidence
linking the two sides of the split, which is exactly the evidence needed to phase
across a variant desert.  These tests cover taking that evidence back, and --
first and most importantly -- that nothing changes when the flag is off.

``infer_variant_transitions`` mirrors and normalises the transition matrix, so a
test that wants the raw counts calls the read scan on its own.
"""
import numpy as np
import pytest

from longhap_dev import LongHap
from synthetic import ReadSpec, alternating_snvs


def _positions(spacing, n, start=200):
    """``n`` variant positions ``spacing`` bp apart."""
    return [start + i * spacing for i in range(n)]


def _snvs(positions):
    """A builder for ``make_locus``: SNVs whose REF matches the reference handed in."""
    return lambda seq: alternating_snvs(seq, positions)


@pytest.fixture
def _dev_opts(tmp_path):
    """The keyword arguments both dev fixtures share.

    conftest's ``run_longhap`` builds the LongHap from ``longhap``; these tests
    are about ``longhap_dev``, so they construct their own.
    """
    def _opts(locus, **kwargs):
        opts = dict(vcf_f=locus.vcf_path, bam=locus.bam_path, chrom=locus.chrom,
                    reference_path=locus.ref_path,
                    output_vcf=str(tmp_path / 'phased.vcf.gz'),
                    output_blocks=str(tmp_path / 'blocks.bed'))
        opts.update(kwargs)
        return opts
    return _opts


@pytest.fixture
def run_dev(_dev_opts):
    """The full pipeline on longhap_dev, stopping before the output files."""
    def _run(locus, **kwargs):
        lh = LongHap(**_dev_opts(locus, **kwargs))
        lh.infer_variant_transitions()
        lh.infer_methylation_transitions()
        lh.phase()
        return lh
    return _run


@pytest.fixture
def scan(_dev_opts):
    """Run only the read scan, so the transition matrix holds raw counts."""
    def _scan(locus, **kwargs):
        lh = LongHap(**_dev_opts(locus, **kwargs))
        lh.create_directed_graph_of_heterozygous_variants_from_reads()
        return lh
    return _scan


def _counts(lh, slot):
    """The transition counts at one slot, with the 1e-20 initialisation removed."""
    return np.round(lh.transition_matrix[:, :, slot], 6)


# --------------------------------------------------------------------------- #
# the regression guard: the default path must not move
# --------------------------------------------------------------------------- #
def test_transition_counts_are_unchanged_when_the_flag_is_off(make_locus, scan):
    """Moving the accumulation out of the per-alignment loop must be a no-op.

    The counts are pinned as exact literals, so a refactor that changes what
    counts as a transition cannot pass by moving both sides at once.  The reads
    tile the locus alternating haplotype, so every slot sees the same evidence.
    """
    positions = _positions(150, 8)
    lh = scan(make_locus(_snvs(positions)))
    assert lh.transition_matrix.shape == (2, 2, len(positions) - 1)
    observed = [_counts(lh, i).tolist() for i in range(len(positions) - 1)]
    assert observed == [
        [[1.0, 0.0], [0.0, 1.0]],
        [[1.0, 0.0], [0.0, 2.0]],
        [[1.0, 0.0], [0.0, 1.0]],
        [[2.0, 0.0], [0.0, 1.0]],
        [[1.0, 0.0], [0.0, 1.0]],
        [[1.0, 0.0], [0.0, 2.0]],
        [[1.0, 0.0], [0.0, 1.0]],
    ]


def test_a_read_is_never_counted_twice_at_one_variant(make_locus, scan):
    positions = _positions(150, 6)
    lh = scan(make_locus(_snvs(positions)))
    for i in range(len(positions)):
        readers = lh.variant_read_mapping[str(i)]
        assert len(readers) == len(set(readers)), f'variant {i} counted a read twice'
    assert lh.allele_coverage.sum() > 0


# --------------------------------------------------------------------------- #
# a split read
# --------------------------------------------------------------------------- #
def _split_read_locus(make_locus, gap=1200, name='split', **spec_kwargs):
    """Two variant clusters separated by a desert only a split read spans.

    Reads tile each cluster so both are phaseable on their own, but none reaches
    across -- except one read present as a primary alignment on the left and a
    supplementary alignment on the right.
    """
    left = _positions(120, 4, start=300)
    right = _positions(120, 4, start=300 + gap)
    specs = []
    for cluster in (left, right):
        for k in range(6):
            specs.append(ReadSpec(cluster[0] - 100, cluster[-1] + 100, k % 2))
    specs.append(ReadSpec(left[0] - 50, left[-1] + 50, 0, name=name))
    specs.append(ReadSpec(right[0] - 50, right[-1] + 50, 0, name=name,
                          is_supplementary=True, **spec_kwargs))
    locus = make_locus(_snvs(left + right), length=300 + gap + 1000, read_specs=specs)
    return locus, len(left)


def test_the_split_is_ignored_by_default(make_locus, scan):
    """Without the flag the supplementary segment contributes nothing at all."""
    locus, n_left = _split_read_locus(make_locus)
    lh = scan(locus)
    assert _counts(lh, n_left - 1).max() == 0
    assert 'split' in lh.read_states
    # only the left cluster's variants were seen for that read
    seen = {i for i, s in lh.read_states['split'].items() if s != -1}
    assert seen and all(int(i) < n_left for i in seen)


def test_the_split_read_links_the_two_clusters_with_the_flag(make_locus, scan):
    locus, n_left = _split_read_locus(make_locus)
    lh = scan(locus, use_supplementary=True, supplementary_distance=0)
    assert _counts(lh, n_left - 1).max() == 1, 'the split read did not link its segments'
    seen = {int(i) for i, s in lh.read_states['split'].items() if s != -1}
    assert any(i >= n_left for i in seen), 'the supplementary segment was not read'


def test_supplementary_distance_bounds_the_link(make_locus, scan):
    """A segment further from its partner than the threshold must not link."""
    gap = 1200
    locus, n_left = _split_read_locus(make_locus, gap=gap)
    near = scan(locus, use_supplementary=True, supplementary_distance=gap * 4)
    far = scan(locus, use_supplementary=True, supplementary_distance=10)
    assert _counts(near, n_left - 1).max() == 1
    assert _counts(far, n_left - 1).max() == 0


def test_a_low_quality_supplementary_alignment_is_still_skipped(make_locus, scan):
    locus, n_left = _split_read_locus(make_locus, mapq=5)
    lh = scan(locus, use_supplementary=True, supplementary_distance=0)
    assert _counts(lh, n_left - 1).max() == 0


def test_the_desert_ends_up_in_one_phase_block(make_locus, run_dev):
    """The behaviour the flag exists for, end to end."""
    locus, _ = _split_read_locus(make_locus)
    without = run_dev(locus)
    with_ = run_dev(locus, use_supplementary=True, supplementary_distance=0)
    assert len(with_.block_ends) < len(without.block_ends)


# --------------------------------------------------------------------------- #
# two segments covering the same variant
# --------------------------------------------------------------------------- #
def _overlapping_segments_locus(make_locus, second_hap):
    positions = _positions(120, 6, start=300)
    specs = [ReadSpec(200, 1200, k % 2) for k in range(6)]
    specs.append(ReadSpec(250, 1100, 0, name='twice'))
    specs.append(ReadSpec(250, 1100, second_hap, name='twice', is_supplementary=True))
    return make_locus(_snvs(positions), length=2000, read_specs=specs), positions


def test_segments_that_disagree_drop_the_variant_for_that_read(make_locus, scan):
    """One read cannot claim two different alleles at one site.

    The segments are given opposite haplotypes, so every variant they share
    disagrees and must fall back to -1 rather than to whichever segment the scan
    happened to reach last.
    """
    locus, _ = _overlapping_segments_locus(make_locus, second_hap=1)
    lh = scan(locus, use_supplementary=True, supplementary_distance=0)
    states = lh.read_states['twice']
    assert states, 'the read was dropped entirely'
    assert set(states.values()) == {-1}, states


def test_agreeing_segments_are_counted_once(make_locus, scan):
    locus, positions = _overlapping_segments_locus(make_locus, second_hap=0)
    lh = scan(locus, use_supplementary=True, supplementary_distance=0)
    for i in range(len(positions)):
        readers = lh.variant_read_mapping[str(i)]
        assert readers.count('twice') <= 1, f'variant {i}: {readers}'
    # and the duplicated segment did not inflate the transition counts either
    plain = scan(locus)
    for i in range(len(positions) - 1):
        assert _counts(lh, i).sum() == _counts(plain, i).sum(), i
