# Tests of allele frequencies, allele counts and missing rates, compared with
# seqAlleleFreq(), seqAlleleCount(), seqMissing(), seqGetAF_AC_Missing() and
# seqSetFilterCond() in R

import numpy as np
import pytest
import pyseqarray as ps
from conftest import set_case_filter


CASES = ['kg_sub', 'ceu_all', 'ceu_sub', 'ds_all', 'ds_sub', 'small_all',
	'small_sub']

# a missing allele count is -1 with integers
NA_AC = -1


def _open_case(open_file, gold, case):
	f = open_file(case.split('_')[0])
	set_case_filter(f, gold, case)
	return f


@pytest.mark.parametrize('case', CASES)
@pytest.mark.parametrize('fc', ['af', 'ac'])
def test_allele_freq_count(gold, open_file, case, fc):
	f = _open_case(open_file, gold, case)
	geno = f._has_geno()
	fun = f.allele_freq if fc == 'af' else f.allele_count
	idxv = gold.get(case, 'idxv')
	alt1 = gold.get_str(case, 'alt1')
	res = {
		'ref': fun(),
		'minor': fun(minor=True),
		'idx1': fun(1),
		'idx1_minor': fun(1, minor=True),
		'idxv': fun(idxv),
		'str': fun(alt1),
	}
	for k, v in res.items():
		if fc == 'af' or not geno:
			assert v.dtype == np.float64
		else:
			assert v.dtype == np.int32
		gold.check(case, fc + '_' + k, v, na=NA_AC)
	# the default is the reference allele
	np.testing.assert_array_equal(fun(0), res['ref'])
	np.testing.assert_array_equal(fun(np.zeros(len(idxv), dtype=np.int64)),
		res['ref'])
	# all alleles
	if geno:
		v = fun(None)
		assert isinstance(v, list) and len(v) == len(idxv)
		gold.check(case, fc + '_list', v, na=NA_AC)
		assert [ len(x) for x in v ] == f.num_allele().tolist()
	else:
		with pytest.raises(ValueError):
			fun(None)


def test_allele_freq_errors(open_file):
	f = open_file('small')
	with pytest.raises(ValueError):
		f.allele_freq(-1)
	with pytest.raises(ValueError):
		f.allele_freq([0, 1])    # not the number of selected variants
	with pytest.raises(TypeError):
		f.allele_freq(np.zeros(f.summary()['num_variant']))
	# an allele which does not exist
	n = f.summary()['num_variant']
	assert np.all(np.isnan(f.allele_freq(['ZZZ'] * n)))
	assert np.all(f.allele_count([None] * n) == NA_AC)
	# an index of allele which does not exist
	assert np.all(np.isnan(f.allele_freq(200)))
	assert np.all(f.allele_count(200) == NA_AC)


@pytest.mark.parametrize('case', CASES)
def test_missing_rate(gold, open_file, case):
	f = _open_case(open_file, gold, case)
	gold.check(case, 'miss_var', f.missing_rate())
	gold.check(case, 'miss_var', f.missing_rate(per_variant=True))
	gold.check(case, 'miss_samp', f.missing_rate(per_variant=False))
	v = f.missing_rate(per_variant=None)
	assert sorted(v) == ['sample', 'variant']
	gold.check(case, 'miss_both_var', v['variant'])
	gold.check(case, 'miss_both_samp', v['sample'])


@pytest.mark.parametrize('case', CASES)
@pytest.mark.parametrize('minor', [False, True])
@pytest.mark.parametrize('alt', [False, True])
def test_af_ac_missing(gold, open_file, case, minor, alt):
	f = _open_case(open_file, gold, case)
	key = 'afm_%d%d' % (minor, alt)
	v = f.af_ac_missing(minor=minor, alt=alt, ns=True)
	assert list(v) == ['af', 'ac', 'miss', 'ns']
	assert v['af'].dtype == np.float64 and v['miss'].dtype == np.float64
	assert v['ac'].dtype == (np.int32 if f._has_geno() else np.float64)
	assert v['ns'].dtype == np.int32
	for k in v:
		gold.check(case, key + '@' + k, v[k], na=NA_AC)
	assert list(f.af_ac_missing(minor=minor, alt=alt)) == ['af', 'ac', 'miss']


def test_stats_all_variants(gold, open_file):
	# all samples and variants of the 1000 Genomes example
	f = open_file('kg')
	case = 'kg_all'
	gold.check(case, 'af_ref', f.allele_freq())
	gold.check(case, 'ac_idx1', f.allele_count(1), na=NA_AC)
	gold.check(case, 'miss_samp', f.missing_rate(per_variant=False))
	v = f.af_ac_missing(minor=True, ns=True)
	for k in v:
		gold.check(case, 'afm_10@' + k, v[k], na=NA_AC)
	f.set_filter_cond(maf=0.05, mac=2, missing_rate=0.1)
	np.testing.assert_array_equal(f.get_data('$variant_index'),
		gold.get_index(case, 'cond_1'))


@pytest.mark.parametrize('case', CASES)
def test_set_filter_cond(gold, open_file, case):
	f = _open_case(open_file, gold, case)
	n = f.summary()['num_variant_sel']
	idx = f.get_data('$variant_index')
	samp = f.get_data('$sample_index')

	f.filter_push()
	f.set_filter_cond(maf=0.05, mac=2, missing_rate=0.1)
	np.testing.assert_array_equal(f.get_data('$variant_index'),
		gold.get_index(case, 'cond_1'))
	# the filter of samples is not changed
	np.testing.assert_array_equal(f.get_data('$sample_index'), samp)
	f.filter_pop()
	assert f.summary()['num_variant_sel'] == n

	f.filter_push()
	f.set_filter_cond(maf=(0.01, 0.3), mac=(1, 40), missing_rate=float('nan'))
	np.testing.assert_array_equal(f.get_data('$variant_index'),
		gold.get_index(case, 'cond_2'))
	f.filter_pop()

	# no condition, no action
	f.set_filter_cond(maf=None, mac=None)
	np.testing.assert_array_equal(f.get_data('$variant_index'), idx)
	with pytest.raises(ValueError):
		f.set_filter_cond(maf=(0.1, 0.2, 0.3))


def test_stats_empty_selection(open_file):
	f = open_file('small')
	f.set_filter(variant_sel=[])
	assert f.allele_freq().shape == (0,)
	assert f.allele_count().shape == (0,)
	assert f.missing_rate().shape == (0,)
	v = f.af_ac_missing(ns=True)
	assert all(len(x) == 0 for x in v.values())
	assert f.allele_freq(None) == []
	f.reset_filter()
	f.set_filter(sample_sel=[])
	n = f.summary()['num_variant']
	assert np.all(np.isnan(f.allele_freq()))
	assert f.allele_freq().shape == (n,)
	assert f.missing_rate(per_variant=False).shape == (0,)
