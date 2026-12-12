# Tests of the filters, compared with seqSetFilter(), seqSetFilterChrom(),
# seqSetFilterPos() and seqSetFilterAnnotID() in R

import numpy as np
import pytest
import pyseqarray as ps
from conftest import NA_R


CASES = ['ceu', 'small']


def check_filter(f, gold, fk, key):
	"""compare the indices of the selected samples and variants"""
	__tracebackhide__ = True
	case = fk + '_filter'
	for nm, k in (('$sample_index', '@samp'), ('$variant_index', '@var')):
		np.testing.assert_array_equal(f.get_data(nm),
			gold.get_index(case, key + k), err_msg=key + k)


def check_index(gold, fk, key, value):
	"""compare the returned indices, -1 for NA in R"""
	__tracebackhide__ = True
	assert value.dtype == np.int32
	np.testing.assert_array_equal(value, gold.get_index(fk + '_filter', key),
		err_msg=key)


@pytest.mark.parametrize('fk', CASES)
def test_set_filter_id(gold, open_file, fk):
	f = open_file(fk)
	case = fk + '_filter'
	s = gold.get_str(case, 'id@samp_id') + ['unknown']
	v = gold.get(case, 'id@var_id').tolist() + [-5]
	assert f.set_filter(sample_id=s, variant_id=v) is None
	check_filter(f, gold, fk, 'id')
	f.reset_filter()
	ii = f.set_filter(sample_id=s, variant_id=v, ret_idx=True)
	check_filter(f, gold, fk, 'id')
	check_index(gold, fk, 'id@samp_idx', ii['sample_idx'])
	check_index(gold, fk, 'id@var_idx', ii['variant_idx'])
	# the data in the order of the input
	x = f.get_data('sample.id')[ii['sample_idx'][:-1]]
	assert x.tolist() == s[:-1]


@pytest.mark.parametrize('fk', CASES)
def test_set_filter_index(gold, open_file, fk):
	f = open_file(fk)
	case = fk + '_filter'
	s = gold.get_index(case, 'idx@samp_ii')
	v = gold.get_index(case, 'idx@var_ii')
	with pytest.warns(RuntimeWarning):    # not in ascending order
		ii = f.set_filter(sample_sel=s, variant_sel=v, ret_idx=True)
	check_filter(f, gold, fk, 'idx')
	check_index(gold, fk, 'idx@samp_idx', ii['sample_idx'])
	check_index(gold, fk, 'idx@var_idx', ii['variant_idx'])
	np.testing.assert_array_equal(
		f.get_data('$variant_index')[ii['variant_idx']], v)
	# intersect
	f.set_filter(sample_sel=[2, 0], variant_sel=[True, False, True, True,
		False], action='intersect', warn=False)
	check_filter(f, gold, fk, 'idx_intersect')
	# push and pop
	f.set_filter(variant_sel=[1, 2], action='push+intersect')
	check_filter(f, gold, fk, 'idx_push')
	f.set_filter(action='pop')
	check_filter(f, gold, fk, 'idx_pop')


@pytest.mark.parametrize('fk', CASES)
@pytest.mark.parametrize('margin', ['sample', 'variant'])
def test_set_filter_types(open_file, fk, margin):
	# bool, indices, slices and IDs should give the same selection
	f = open_file(fk)
	n = f.summary()['num_' + margin]
	name = margin + '_sel'
	index = '$%s_index' % margin
	ans = np.arange(3, 20, 4)
	flag = np.zeros(n, dtype=bool); flag[ans] = True
	id = f.get_data(margin + '.id')[ans]
	for sel in (ans, ans.tolist(), tuple(ans), slice(3, 20, 4), flag,
			flag.tolist(), ans.astype(np.uint8), ans - n):
		f.reset_filter()
		f.set_filter(**{ name: sel })
		np.testing.assert_array_equal(f.get_data(index), ans)
	for sel in (id, id.tolist()):
		f.reset_filter()
		f.set_filter(**{ margin + '_id': sel })
		np.testing.assert_array_equal(f.get_data(index), ans)

	# within the current filter
	sub = np.zeros(len(ans), dtype=bool); sub[[1, 3]] = True
	for sel in ([1, 3], sub, slice(1, None, 2), [1, -1 - (len(ans) - 4)]):
		f.reset_filter()
		f.set_filter(**{ name: ans })
		f.set_filter(**{ name: sel, 'action': 'intersect' })
		np.testing.assert_array_equal(f.get_data(index), ans[[1, 3]])
	f.reset_filter()
	f.set_filter(**{ name: ans })
	f.set_filter(**{ margin + '_id': f.get_data(margin + '.id')[2:4],
		'action': 'intersect' })
	np.testing.assert_array_equal(f.get_data(index), ans[2:4])

	# a scalar
	f.reset_filter()
	f.set_filter(**{ name: 5 })
	assert f.get_data(index).tolist() == [5]

	# errors, and the filter is not changed
	with pytest.raises(IndexError):
		f.set_filter(**{ name: [0, n] })
	with pytest.raises(IndexError):
		f.set_filter(**{ name: [-n - 1] })
	with pytest.raises(Exception):
		f.set_filter(**{ name: np.ones(n + 1, dtype=bool) })
	with pytest.raises(TypeError):
		f.set_filter(**{ name: [0.5] })
	with pytest.raises(ValueError):
		f.set_filter(**{ name: [[0, 1]] })
	assert f.get_data(index).tolist() == [5]


def test_set_filter_none(open_file):
	f = open_file('small')
	f.set_filter(sample_sel=[1, 2], variant_sel=[3])
	f.set_filter()
	v = f.summary()
	assert v['num_sample_sel'] == v['num_sample']
	assert v['num_variant_sel'] == v['num_variant']
	# only one of them
	f.set_filter(sample_sel=[1, 2], variant_sel=[3])
	f.reset_filter(variant=False)
	v = f.summary()
	assert (v['num_sample_sel'], v['num_variant_sel']) == (v['num_sample'], 1)
	with pytest.raises(ValueError):
		f.set_filter(variant_sel=[0], action='unknown')
	with pytest.raises(ValueError):
		f.set_filter(variant_sel=[0], action='push')


def test_push_pop(open_file):
	f = open_file('small')
	f.set_filter(sample_sel=slice(0, 5), variant_sel=slice(0, 9))
	f.filter_push()
	assert f.summary('genotype')['seldim'] == (9, 5, 2)
	f.set_filter(variant_sel=[7])
	f.filter_push(reset=True)
	assert f.summary('genotype')['seldim'] == f.summary('genotype')['dim']
	f.filter_pop()
	assert f.summary('genotype')['seldim'] == (1, 5, 2)
	f.filter_pop()
	assert f.summary('genotype')['seldim'] == (9, 5, 2)
	with pytest.raises(Exception):
		f.filter_pop()    # nothing in the stack
	assert f.summary('genotype')['seldim'] == (9, 5, 2)


def test_get_filter(open_file):
	f = open_file('small')
	f.set_filter(sample_sel=[1, 5], variant_sel=[3, 7, 100])
	v = f.get_filter()
	assert isinstance(v, ps.SeqFilter)
	assert v.sample_sel.dtype == np.bool_ and v.variant_sel.dtype == np.bool_
	assert np.flatnonzero(v.sample_sel).tolist() == [1, 5]
	assert np.flatnonzero(v.variant_sel).tolist() == [3, 7, 100]
	# a copy, not affected by the next filter
	f.reset_filter()
	assert v.sample_sel.sum() == 2 and v.variant_sel.sum() == 3


@pytest.mark.parametrize('fk', CASES)
def test_set_filter_chrom(gold, open_file, fk):
	f = open_file(fk)
	case = fk + '_filter'
	nvar = f.summary()['num_variant']
	chrs = list(dict.fromkeys(f.get_data('chromosome').tolist()))
	# the filter of samples should not be changed
	f.set_filter(sample_sel=gold.get_index(case, 'idx_pop@samp'))
	f.set_filter_chrom([chrs[1], chrs[0]])
	check_filter(f, gold, fk, 'chrom_1')
	f.set_filter_chrom(is_num=True)
	check_filter(f, gold, fk, 'chrom_num')
	f.set_filter_chrom(is_num=False)
	check_filter(f, gold, fk, 'chrom_nonnum')
	# regions
	bp = lambda nm: [ None if v != v or v == NA_R else int(v)
		for v in gold.get(case, nm).tolist() ]
	f.set_filter_chrom(gold.get_str(case, 'chrom_rg@chr'),
		from_bp=bp('chrom_rg@from'), to_bp=bp('chrom_rg@to'))
	check_filter(f, gold, fk, 'chrom_rg')
	# intersect
	f.set_filter(variant_sel=slice(0, nvar, 3))
	f.set_filter_chrom(chrs[0], intersect=True)
	check_filter(f, gold, fk, 'chrom_intersect')
	with pytest.raises(ValueError):
		f.set_filter_chrom(chrs[0], from_bp=[1, 2], to_bp=[3, 4])
	with pytest.raises(ValueError):
		f.set_filter_chrom(from_bp=1, to_bp=3)


@pytest.mark.parametrize('fk', CASES)
def test_set_filter_pos(gold, open_file, fk):
	f = open_file(fk)
	case = fk + '_filter'
	nvar = f.summary()['num_variant']
	chrom = gold.get_str(case, 'pos@chr')
	pos = gold.get(case, 'pos@pos')
	ref = gold.get_str(case, 'pos@ref')
	alt = gold.get_str(case, 'pos@alt')
	for multi in (True, False):
		k = 'pos_%d' % multi
		assert f.set_filter_pos(chrom, pos, multi_pos=multi) is None
		check_filter(f, gold, fk, k)
		f.reset_filter()
		v = f.set_filter_pos(chrom, pos, multi_pos=multi, ret_idx=True)
		check_filter(f, gold, fk, k)
		check_index(gold, fk, k + '@idx', v)
		f.reset_filter()
		v = f.set_filter_pos(chrom, pos, ref, alt, multi_pos=multi,
			ret_idx=True)
		check_filter(f, gold, fk, k + '_allele')
		check_index(gold, fk, k + '_allele@idx', v)
	# one chromosome
	f.reset_filter()
	chr1 = f.get_data('chromosome')[0]
	pos1 = gold.get(case, 'pos_sorted@pos')
	v = f.set_filter_pos(chr1, pos1, ret_idx=True)
	check_filter(f, gold, fk, 'pos_sorted')
	check_index(gold, fk, 'pos_sorted@idx', v)
	v = f.set_filter_pos(chr1, pos1[::-1], ret_idx=True)
	check_filter(f, gold, fk, 'pos_unsorted')
	check_index(gold, fk, 'pos_unsorted@idx', v)
	# intersect
	f.set_filter(variant_sel=slice(0, nvar, 2))
	v = f.set_filter_pos(chrom, pos, intersect=True, ret_idx=True)
	check_filter(f, gold, fk, 'pos_intersect')
	check_index(gold, fk, 'pos_intersect@idx', v)


def test_set_filter_pos_misc(open_file):
	f = open_file('small')
	with pytest.raises(ValueError):
		f.set_filter_pos(['1', '2'], [1, 2, 3])
	with pytest.raises(ValueError):
		f.set_filter_pos('1', [1, 2], ref=['A', 'C'])
	with pytest.raises(ValueError):
		f.set_filter_pos('1', [1, 2], ref=['A'], alt=['C'])
	# a missing chromosome never matches
	pos = f.get_data('position')
	chrom = f.get_data('chromosome')
	v = f.set_filter_pos([None, chrom[8]], [pos[3], pos[8]], ret_idx=True)
	assert v.tolist() == [-1, 0]
	assert f.get_data('$variant_index').tolist() == [8]
	# nothing to match
	v = f.set_filter_pos('1', [], ret_idx=True)
	assert v.shape == (0,) and f.summary()['num_variant_sel'] == 0
	# 'intersect' without any match keeps the filter stack
	f.reset_filter()
	f.set_filter(variant_sel=slice(0, 10))
	f.filter_push()
	f.set_filter_pos(['1', '2'], [-3, -3], intersect=True)
	assert f.summary()['num_variant_sel'] == 0
	f.filter_pop()
	assert f.summary()['num_variant_sel'] == 10


@pytest.mark.parametrize('fk', CASES)
def test_set_filter_annot_id(gold, open_file, fk):
	f = open_file(fk)
	id = gold.get_str(fk + '_filter', 'annot@id')
	assert f.set_filter_annot_id(id) is None
	check_filter(f, gold, fk, 'annot')
	v = f.set_filter_annot_id(id, ret_idx=True)
	check_filter(f, gold, fk, 'annot')
	check_index(gold, fk, 'annot@idx', v)
	# a str
	f.set_filter_annot_id(id[0])
	assert set(f.get_data('annotation/id').tolist()) == { id[0] }


def test_filter_verbose(open_file, capfd):
	f = open_file('small')
	f.set_filter(sample_sel=[0, 1], variant_sel=[2, 3, 4], verbose=True)
	s = capfd.readouterr().out
	assert 'selected samples: 2' in s and 'selected variants: 3' in s
	f.set_filter(sample_sel=[0, 1], variant_sel=[2, 3, 4])
	assert capfd.readouterr().out == ''
