# Tests of apply() and block_apply(), compared with seqApply() and
# seqBlockApply() in R

import numpy as np
import pytest
import pyseqarray as ps
from conftest import set_case_filter


CASES = ['kg_sub', 'ceu_all', 'ceu_sub', 'small_all', 'small_sub']


def _open_case(open_file, gold, case):
	f = open_file(case.split('_')[0])
	set_case_filter(f, gold, case)
	return f


@pytest.mark.parametrize('case', CASES)
def test_apply(gold, open_file, case):
	f = _open_case(open_file, gold, case)
	n = f.summary()['num_variant_sel']
	# the number of the first alternative alleles
	v = f.apply('genotype', lambda x: np.sum(x == 1), as_is='int32')
	assert v.dtype == np.int32
	gold.check(case, 'apply_n1', v)
	# with the index of a variant in the file (starting from 1 in R)
	v = f.apply(['genotype', '$num_allele'],
		lambda i, x: (i + 1) * 10 + x['$num_allele'][0] +
			np.sum(x['genotype'] < 0),
		as_is='float64', var_index='absolute')
	assert v.dtype == np.float64
	gold.check(case, 'apply_idx', v)
	# the relative index
	v = f.apply('position', lambda i, x: i, as_is='list',
		var_index='relative')
	assert v == list(range(n))
	v = f.apply('position', lambda i, x: i, as_is='int32',
		var_index='absolute')
	np.testing.assert_array_equal(v, f.get_data('$variant_index'))


@pytest.mark.parametrize('case', CASES)
def test_apply_data(gold, open_file, case):
	# the data of each variant should be the same as get_data()
	f = _open_case(open_file, gold, case)
	sdm = f.summary('genotype')['seldim']
	geno = f.get_data('genotype')
	v = f.apply('genotype', lambda x: x, as_is='list')
	assert len(v) == sdm[0]
	assert all(x.shape == sdm[1:] for x in v)
	# int32 is only used for a variant with many alleles
	assert [ x.dtype == np.int32 for x in v ] == \
		(f.num_allele() > 63).tolist()
	np.testing.assert_array_equal(np.array(v).reshape(geno.shape), geno)
	for nm in ('$dosage', '$dosage_alt', '$dosage_alt2', 'phase'):
		d = f.get_data(nm)
		v = f.apply(nm, lambda x: x, as_is='list')
		assert all(x.shape == (sdm[1],) for x in v), nm
		np.testing.assert_array_equal(np.array(v).reshape(d.shape), d, nm)
	for nm in ('variant.id', 'position', 'chromosome', 'allele',
			'annotation/id', 'annotation/qual', '$num_allele', '$ref', '$alt',
			'$chrom_pos', '$chrom_pos_allele', '$variant_index'):
		d = f.get_data(nm)
		v = f.apply(nm, lambda x: x[0], as_is='list')
		if d.dtype.kind == 'f':
			np.testing.assert_array_equal(np.array(v, dtype=d.dtype), d, nm)
		else:
			assert v == d.tolist(), nm


def test_apply_info_format(gold, open_file):
	f = open_file('small')
	f.set_filter(variant_sel=slice(0, 60), sample_sel=slice(2, 20))
	nsamp = 18
	# variable-length INFO
	d = f.get_data('annotation/info/AF')
	v = f.apply('annotation/info/AF', lambda x: x, as_is='list')
	assert [ len(x) for x in v ] == d.length.tolist()
	np.testing.assert_array_equal(np.concatenate(v), d.data)
	d = f.get_data('annotation/info/VT', to_list=True)
	v = f.apply('annotation/info/VT', lambda x: x, as_is='list')
	for a, b in zip(v, d):
		assert (0 if a is None else len(a)) == len(b)
		if len(b) > 0:
			assert a.tolist() == b.tolist()
	# FORMAT
	d = f.get_data('annotation/format/AD')
	v = f.apply('annotation/format/AD', lambda x: x, as_is='list')
	assert all(x.shape[1] == nsamp and x.dtype == d.data.dtype for x in v)
	assert [ x.shape[0] for x in v ] == d.length.tolist()
	np.testing.assert_array_equal(np.concatenate(v), d.data)
	d = f.get_data('annotation/format/DP')
	v = f.apply('annotation/format/DP', lambda x: x, as_is='list')
	np.testing.assert_array_equal(
		np.array([ x.reshape(-1) for x in v ]), d)


def test_apply_as_is(open_file):
	f = open_file('small')
	f.set_filter(variant_sel=slice(0, 12))
	pos = f.get_data('position')
	assert f.apply('position', lambda x: x[0]) is None
	v = f.apply('position', lambda x: int(x[0]), as_is='list')
	assert v == pos.tolist()
	v = f.apply('position', lambda x: x[0] / 2, as_is='float64')
	assert v.dtype == np.float64
	np.testing.assert_array_equal(v, pos / 2)
	v = f.apply('position', lambda x: 'p%d' % x[0], as_is='str')
	assert v.dtype == object and v.tolist() == [ 'p%d' % i for i in pos ]
	v = f.apply('position', lambda x: bool(x[0] % 2), as_is='bool')
	assert v.dtype == np.bool_
	np.testing.assert_array_equal(v, pos % 2 == 1)
	v = f.apply('$num_allele', lambda x: x[0], as_is='int8')
	assert v.dtype == np.int8
	np.testing.assert_array_equal(v, f.num_allele())
	# additional arguments
	v = f.apply('position', lambda x, a, b: x[0] * a + b, 2, 5,
		as_is='int32')
	np.testing.assert_array_equal(v, pos * 2 + 5)
	with pytest.raises(ValueError):
		f.apply('position', lambda x: 0, as_is='unknown')
	with pytest.raises(ValueError):
		f.apply('position', lambda x: 0, var_index='unknown')
	# no variant
	f.set_filter(variant_sel=[])
	assert f.apply('position', lambda x: 0, as_is='list') == []
	assert f.apply('position', lambda x: 0, as_is='int32').shape == (0,)


def test_apply_copy(open_file):
	f = open_file('small')
	f.set_filter(variant_sel=slice(0, 12))
	geno = f.get_data('genotype')
	# a copy is passed to the function by default
	v = f.apply('genotype', lambda x: x, as_is='list')
	np.testing.assert_array_equal(np.array(v), geno)
	# no copy, the function should not keep a reference
	v = f.apply('genotype', lambda x: x.copy(), as_is='list', copy=False)
	np.testing.assert_array_equal(np.array(v), geno)


def test_apply_exception(open_file):
	f = open_file('small')
	f.set_filter(variant_sel=slice(3, 40), sample_sel=slice(0, 10))
	flt = f.get_filter()
	def fun(i, x):
		if i >= 5: raise KeyError('stop here')
		return i
	with pytest.raises(KeyError, match='stop here'):
		f.apply('genotype', fun, as_is='list', var_index='relative')
	with pytest.raises(KeyError, match='stop here'):
		f.block_apply('genotype', fun, as_is='list', var_index='relative',
			bsize=4)
	with pytest.raises(Exception):
		f.apply('unknown_variable', lambda x: 0)
	with pytest.raises(Exception):
		f.block_apply('unknown_variable', lambda x: 0)
	# the filter is not changed
	v = f.get_filter()
	np.testing.assert_array_equal(v.sample_sel, flt.sample_sel)
	np.testing.assert_array_equal(v.variant_sel, flt.variant_sel)
	assert f.get_data('genotype').shape == (37, 10, 2)
	# a wrong type of the returned value
	with pytest.raises(Exception):
		f.apply('position', lambda x: 'abc', as_is='int32')


@pytest.mark.parametrize('case', CASES)
def test_block_apply(gold, open_file, case):
	f = _open_case(open_file, gold, case)
	n = f.summary()['num_variant_sel']
	# the sum of dosages for each variant
	v = f.block_apply('$dosage_alt',
		lambda x: np.where(x < 0, 0, x).sum(axis=1), as_is='concat', bsize=7)
	gold.check(case, 'bapply_sum', v)
	# the index of the first variant of a block (starting from 1 in R)
	v = f.block_apply(['position', '$num_allele'],
		lambda i, x: np.array([i + 1, len(x['position']),
			x['$num_allele'].sum()]),
		as_is='concat', var_index='relative', bsize=13)
	gold.check(case, 'bapply_idx', v)
	# a list
	v = f.block_apply('variant.id', lambda x: len(x), as_is='list', bsize=13)
	assert v == [13] * (n // 13) + ([n % 13] if n % 13 else [])
	assert f.block_apply('variant.id', lambda x: len(x), bsize=13) is None
	# the absolute index
	idx = f.get_data('$variant_index')
	v = f.block_apply('variant.id', lambda i, x: i, as_is='list',
		var_index='absolute', bsize=13)
	assert v == idx[::13].tolist()


@pytest.mark.parametrize('case', CASES)
def test_block_apply_data(gold, open_file, case):
	# the data of the blocks should be the same as get_data()
	f = _open_case(open_file, gold, case)
	for nm in ('genotype', '$dosage', 'phase', 'allele', 'annotation/qual',
			'sample.id'):
		d = f.get_data(nm)
		v = f.block_apply(nm, lambda x: x, as_is='list', bsize=11)
		if nm == 'sample.id':
			assert all(x.tolist() == d.tolist() for x in v)
			continue
		x = np.concatenate(v)
		assert x.dtype == d.dtype and x.shape == d.shape, nm
		if d.dtype.kind == 'f':
			np.testing.assert_array_equal(x, d, nm)
		else:
			assert x.tolist() == d.tolist(), nm
	# the filter is restored
	gold.check(case, 'variant.id', f.get_data('variant.id'))


def test_block_apply_options(open_file):
	f = open_file('small')
	f.set_filter(variant_sel=slice(0, 50))
	# variable-length data in a block
	d = f.get_data('annotation/info/AF')
	v = f.block_apply('annotation/info/AF', lambda x: x, as_is='list',
		bsize=20)
	assert all(isinstance(x, ps.VarData) for x in v)
	np.testing.assert_array_equal(
		np.concatenate([ x.length for x in v ]), d.length)
	np.testing.assert_array_equal(np.concatenate([ x.data for x in v ]),
		d.data)
	# a list of arrays
	v = f.block_apply('annotation/info/AF', lambda x: len(x), as_is='list',
		bsize=20, to_list=True)
	assert v == [20, 20, 10]
	# no padding
	d = f.get_data('annotation/format/DP', pad_na=False)
	v = f.block_apply('annotation/format/DP', lambda x: x, as_is='list',
		bsize=20, pad_na=False)
	assert all(isinstance(x, ps.VarData) for x in v)
	assert np.concatenate([ x.data for x in v ]).tolist() == d.data.tolist()
	# additional arguments
	v = f.block_apply('position', lambda x, a: x + a, 3, as_is='concat',
		bsize=20)
	np.testing.assert_array_equal(v, f.get_data('position') + 3)
	with pytest.raises(ValueError):
		f.block_apply('position', lambda x: 0, as_is='int32')
	# no variant
	f.set_filter(variant_sel=[])
	assert f.block_apply('position', lambda x: 0, as_is='list') == []
