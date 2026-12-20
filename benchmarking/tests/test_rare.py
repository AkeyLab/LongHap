"""Rare variants and rare SVs, scored by where they sit between their flanking SNPs.

The same test ``--evaluate_sv`` applies to non-SNPs, applied to two other classes:
variants whose ``INFO/AF`` is below a threshold, and the rare ones among the
non-SNPs.  Anchors are the nearest SNP either side whichever class is under test,
so the three sections share one reference frame.
"""
import numpy as np
import pytest

from evaluate_phasing import evaluate_rare, get_overlapping_sites, load_phasing

RARE, COMMON = 0.001, 0.5


def _snp(chrom, pos, gt, ps=1, af=COMMON):
    return (chrom, pos, 'ACGT'[pos % 4], 'TGCA'[pos % 4], gt, ps, af)


def _ins(chrom, pos, gt, ps=1, af=COMMON, length=3):
    return (chrom, pos, 'A', 'A' + 'T' * length, gt, ps, af)


def _evaluate(write_vcf, target_records, truth_records, max_af=0.01, **kwargs):
    target = load_phasing(write_vcf('t.vcf', target_records))
    truth = load_phasing(write_vcf('g.vcf', truth_records))
    pairs = get_overlapping_sites(target, truth)
    return evaluate_rare(pairs, target, truth, max_af, **kwargs)


def _truth(records):
    """The same sites, all in one truth phase set with haplotype 0 carrying REF."""
    return [(c, p, r, a, '0|1', None, af) for c, p, r, a, _, _, af in records]


# --------------------------------------------------------------------------- #
# reading INFO/AF
# --------------------------------------------------------------------------- #
def test_allele_frequency_is_read_from_info(write_vcf):
    vs = load_phasing(write_vcf('t.vcf', [
        _snp('chr1', 10, '0|1', af=0.004),
        _snp('chr1', 20, '0|1', af=0.9),
        _snp('chr1', 30, '0|1', af=None),        # not in the reference panel
    ]))
    assert vs.allele_frequency[0] == pytest.approx(0.004)
    assert vs.allele_frequency[1] == pytest.approx(0.9)
    assert np.isnan(vs.allele_frequency[2])


def test_a_multi_valued_af_takes_the_largest(write_vcf):
    """A site is rare only when every ALT of it is rare."""
    vs = load_phasing(write_vcf('t.vcf', [_snp('chr1', 10, '0|1', af=(0.001, 0.4))]))
    assert vs.allele_frequency[0] == pytest.approx(0.4)


def test_a_missing_af_never_counts_as_rare():
    """NaN must not slip through the threshold as if it were zero."""
    assert not (np.nan < 0.01)


def test_an_af_written_at_the_threshold_still_counts_as_rare(write_vcf):
    """VCF Float fields are 32 bit, so 0.01 does not round-trip.

    It comes back as 0.00999999977, which is below a float64 0.01 and therefore
    rare.  Pinned because it looks like an off-by-one in the comparison and is
    not: bcftools reads the same 32-bit value, so `view -i 'INFO/AF<0.01'` should
    keep such a record too and the two rare sets stay aligned.
    """
    on = [_snp('chr1', 10, '0|1'), _snp('chr1', 20, '0|1', af=0.01), _snp('chr1', 30, '0|1')]
    assert _evaluate(write_vcf, on, _truth(on), max_af=0.01).total == 1

    above = [_snp('chr1', 10, '0|1'), _snp('chr1', 20, '0|1', af=0.02), _snp('chr1', 30, '0|1')]
    assert _evaluate(write_vcf, above, _truth(above), max_af=0.01).total == 0


# --------------------------------------------------------------------------- #
# a rare variant between two common ones
# --------------------------------------------------------------------------- #
def _flanked(target_gt, af=RARE, middle=_snp):
    """Common SNP, target, common SNP -- all in one phase set."""
    return [_snp('chr1', 10, '0|1'),
            middle('chr1', 20, target_gt, af=af),
            _snp('chr1', 30, '0|1')]


def test_a_correctly_placed_rare_variant_scores_two_clean_connections(write_vcf):
    t = _flanked('0|1')
    res = _evaluate(write_vcf, t, _truth(t))
    assert (res.total, res.svs) == (1, 1)
    assert (res.connections, res.errors) == (2, 0)
    assert (res.correct, res.flipped, res.ambiguous) == (1, 0, 0)


def test_an_inverted_rare_variant_is_flipped_on_both_sides(write_vcf):
    t = _flanked('1|0')
    res = _evaluate(write_vcf, t, _truth(_flanked('0|1')))
    assert (res.connections, res.errors) == (2, 2)
    assert (res.correct, res.flipped) == (0, 1)
    assert res.positions == [('chr1', 10, 20), ('chr1', 20, 30)]


def test_anchors_disagreeing_with_each_other_are_ambiguous_not_errors(write_vcf):
    """A switch between the anchors cannot be charged to the variant between them.

    This is what protects the metric when an anchor is itself misphased.
    """
    t = [_snp('chr1', 10, '0|1'), _snp('chr1', 20, '0|1', af=RARE), _snp('chr1', 30, '1|0')]
    res = _evaluate(write_vcf, t, _truth(_flanked('0|1')))
    assert res.ambiguous == 1
    assert (res.correct, res.flipped) == (0, 0)
    assert res.connections == 2 and res.errors == 1


def test_a_rare_variant_at_a_block_start_is_scored_on_one_side(write_vcf):
    t = [_snp('chr1', 10, '0|1', af=RARE), _snp('chr1', 20, '0|1'), _snp('chr1', 30, '0|1')]
    res = _evaluate(write_vcf, t, _truth(t))
    assert res.one_sided == 1
    assert (res.connections, res.errors) == (1, 0)


# --------------------------------------------------------------------------- #
# what may anchor, and what may be a target
# --------------------------------------------------------------------------- #
def test_the_anchor_is_the_nearest_snp_not_the_nearest_variant(write_vcf):
    """A non-SNP between target and anchor is stepped over.

    The insertion at 15 is closer than the SNP at 10, but anchoring on SNPs is
    what keeps both reference points on variants placed from direct read support.
    """
    t = [_snp('chr1', 10, '0|1'), _ins('chr1', 15, '0|1'),
         _snp('chr1', 20, '0|1', af=RARE), _snp('chr1', 30, '0|1')]
    res = _evaluate(write_vcf, t, _truth(t))
    assert (res.connections, res.errors) == (2, 0)
    # the interval a disagreement would report spans the skipped insertion
    inverted = list(t)
    inverted[2] = _snp('chr1', 20, '1|0', af=RARE)
    res = _evaluate(write_vcf, inverted, _truth(t))
    assert res.positions == [('chr1', 10, 20), ('chr1', 20, 30)]


def test_a_variant_with_no_af_anchors_but_is_never_a_target(write_vcf):
    t = [_snp('chr1', 10, '0|1', af=None), _snp('chr1', 20, '0|1', af=RARE),
         _snp('chr1', 30, '0|1', af=None)]
    res = _evaluate(write_vcf, t, _truth(t))
    assert res.total == 1                      # only the rare one is a target
    assert (res.connections, res.errors) == (2, 0)   # the AF-less SNPs still anchored it


def test_adjacent_rare_variants_anchor_each_other_and_are_counted(write_vcf):
    """The one case the anchor rule cannot separate; reported, not excluded."""
    t = [_snp('chr1', 10, '0|1'), _snp('chr1', 20, '0|1', af=RARE),
         _snp('chr1', 30, '0|1', af=RARE), _snp('chr1', 40, '0|1')]
    res = _evaluate(write_vcf, t, _truth(t))
    assert res.svs == 2
    assert res.connections == 4
    assert res.anchor_is_target == 2           # one connection of each, towards the other


def test_no_anchor_is_counted_when_the_chain_holds_no_other_snp(write_vcf):
    t = [_ins('chr1', 10, '0|1'), _snp('chr1', 20, '0|1', af=RARE), _ins('chr1', 30, '0|1')]
    res = _evaluate(write_vcf, t, _truth(t))
    assert res.svs == 1 and res.no_anchor == 1
    assert res.connections == 0


# --------------------------------------------------------------------------- #
# the rare-SV class
# --------------------------------------------------------------------------- #
def test_rare_svs_are_the_intersection_of_rare_and_non_snp(write_vcf):
    t = [_snp('chr1', 10, '0|1'),
         _snp('chr1', 20, '0|1', af=RARE),      # rare, but a SNP
         _ins('chr1', 30, '0|1'),               # a non-SNP, but common
         _ins('chr1', 40, '0|1', af=RARE),      # both
         _snp('chr1', 50, '0|1')]
    every_rare = _evaluate(write_vcf, t, _truth(t))
    only_svs = _evaluate(write_vcf, t, _truth(t), svs_only=True)
    assert every_rare.total == 2                # the rare SNP and the rare insertion
    assert only_svs.total == 1                  # just the rare insertion


def test_rare_svs_honour_min_sv_length(write_vcf):
    t = [_snp('chr1', 10, '0|1'),
         _ins('chr1', 20, '0|1', af=RARE, length=2),
         _ins('chr1', 30, '0|1', af=RARE, length=40),
         _snp('chr1', 40, '0|1')]
    assert _evaluate(write_vcf, t, _truth(t), svs_only=True).total == 2
    assert _evaluate(write_vcf, t, _truth(t), svs_only=True, min_sv_length=10).total == 1


def test_a_rare_sv_can_never_be_anchored_by_another_non_snp(write_vcf):
    """Anchoring on SNPs removes the circularity of scoring SVs against SVs."""
    t = [_snp('chr1', 10, '0|1'), _ins('chr1', 20, '0|1', af=RARE),
         _ins('chr1', 30, '0|1', af=RARE), _snp('chr1', 40, '0|1')]
    res = _evaluate(write_vcf, t, _truth(t), svs_only=True)
    assert res.svs == 2
    assert res.anchor_is_target == 0            # both anchored on the flanking SNPs


# --------------------------------------------------------------------------- #
# the identities the counters must satisfy
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize('svs_only', [False, True])
def test_the_outcome_counters_partition_the_targets(write_vcf, svs_only):
    t = [_snp('chr1', 10, '0|1'), _snp('chr1', 20, '0|1', af=RARE),
         _ins('chr1', 30, '1|0', af=RARE), _snp('chr1', 40, '0|1'),
         _ins('chr1', 50, '0|1', af=RARE), _snp('chr1', 60, '0|1')]
    res = _evaluate(write_vcf, t, _truth(t), svs_only=svs_only)
    assert res.correct + res.flipped + res.ambiguous + res.one_sided + res.no_anchor == res.svs
    assert res.connections == 2 * (res.correct + res.flipped + res.ambiguous) + res.one_sided
    assert res.anchor_is_target <= res.connections
