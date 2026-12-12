# Tests of variant units, compared with seqUnitSlidingWindows(),
# seqUnitFilterCond(), seqUnitApply(), seqUnitSubset(), seqUnitMerge() and
# seqUnitSetDiff() in R

import pickle
import numpy as np
import pytest
import pyseqarray as ps
import parallel_funs as pf
from conftest import set_case_filter


CASES = ['ceu', 'small']


def get_unit(gold, fk, key, columns=('chr', 'start', 'end')):
	"""the units in the reference values"""
	case = fk + '_unit'
	n = gold.get(case, key + '@n')
	ii = gold.get(case, key + '@index') - 1
	return ps.SeqUnitList(np.split(ii, np.cumsum(n)[:-1]),
		{ nm: gold.get(case, key + '@' + nm) for nm in columns })


def check_unit(u, v):
	"""compare two lists of units"""
	__tracebackhide__ = True
	assert isinstance(u, ps.SeqUnitList)
	assert list(u.desp) == list(v.desp) and len(u) == len(v)
	for nm in v.desp:
		assert u.desp[nm].shape == (len(u), )
		assert u.desp[nm].tolist() == v.desp[nm].tolist(), nm
	assert all(x.dtype == np.int32 for x in u.index)
	assert [ x.tolist() for x in u.index ] == [ x.tolist() for x in v.index ]


def windows(f, size, shift, start):
	"""sliding windows by brute force, without duplicate and empty windows"""
	pos = f.get_data('position'); idx = f.get_data('$variant_index')
	chrom = f.get_data('chromosome')
	rv = []
	for c in dict.fromkeys(chrom.tolist()):
		p = pos[chrom == c]; ii = idx[chrom == c]
		o = np.argsort(p, kind='stable'); p = p[o]; ii = ii[o]
		last = None
		for st in range(start, p.max() + 1, shift):
			v = ii[(st <= p) & (p < st + size)].tolist()
			if v and v != last:
				rv.append((c, st, st + size - 1, v))
				last = v
	assert len(rv) > 0
	return rv


def check_windows(u, v):
	__tracebackhide__ = True
	assert u.desp['chr'].tolist() == [ x[0] for x in v ]
	assert u.desp['start'].tolist() == [ x[1] for x in v ]
	assert u.desp['end'].tolist() == [ x[2] for x in v ]
	assert [ x.tolist() for x in u.index ] == [ x[3] for x in v ]


@pytest.mark.parametrize('fk', CASES)
def test_sliding_windows(gold, open_file, fk):
	f = open_file(fk)
	set_case_filter(f, gold, fk + '_unit')
	w = int(gold.get(fk + '_unit', 'win_size')[0])
	n = f.summary()
	u = f.unit_sliding_windows(w, w // 2)
	check_unit(u, get_unit(gold, fk, 'win1'))
	assert u.desp['chr'].dtype == object
	assert u.desp['start'].dtype == np.int32 and u.desp['end'].dtype == np.int32
	u = f.unit_sliding_windows(w, w * 2, win_start=w // 5)
	check_unit(u, get_unit(gold, fk, 'win2'))
	# the filter is not changed
	assert f.summary() == n


def test_sliding_windows_dup(gold, open_file):
	# with the duplicate and empty windows
	f = open_file('small')
	set_case_filter(f, gold, 'small_unit')
	w = int(gold.get('small_unit', 'win_size')[0])
	u = f.unit_sliding_windows(w, w // 2, dup_rm=False)
	for nm in ('chr', 'start', 'end'):
		assert u.desp[nm].tolist() == \
			gold.get('small_unit', 'win3@' + nm).tolist()
	# the indices are according to the positions
	pos = np.full(f.summary()['num_variant'], -1)
	pos[f.get_data('$variant_index')] = f.get_data('position')
	for st, ed, ii in zip(u.desp['start'], u.desp['end'], u.index):
		assert np.all((st <= pos[ii]) & (pos[ii] <= ed))
	u0 = f.unit_sliding_windows(w, w // 2)
	assert u.summary()['num_variant'] == u0.summary()['num_variant'] == \
		f.summary()['num_variant_sel']
	assert len(u) > len(u0)


@pytest.mark.parametrize('arg', [(700, 700, 0), (700, 350, 5), (2000, 100, 0),
	(1, 1, 0), (500, 1700, 100), (100000, 100000, -50), (90, 7, 12000),
	(2147483647, 2147483647, 0)])
def test_sliding_windows_brute(open_file, arg):
	f = open_file('small')
	f.set_filter(variant_sel=np.arange(1, 147, 2))
	check_windows(f.unit_sliding_windows(*arg), windows(f, *arg))


def test_sliding_windows_misc(open_file, capsys):
	f = open_file('small')
	f.set_filter(variant_sel=[])
	u = f.unit_sliding_windows()
	assert len(u) == 0 and list(u.desp) == ['chr', 'start', 'end']
	assert f.unit_apply(u, 'position', len, as_is='list') == []
	f.reset_filter()
	for arg in ((0, 1), (1, 0), (-5, 1), (1, 2**31)):
		with pytest.raises(ValueError):
			f.unit_sliding_windows(*arg)
	with pytest.raises(TypeError):
		f.unit_sliding_windows(10.5, 1)
	assert capsys.readouterr().out == ''
	u = f.unit_sliding_windows(verbose=True)
	assert capsys.readouterr().out.splitlines()[-1] == \
		'# of units in total: %d' % len(u)


def test_sliding_windows_unsorted(tmp_path):
	# the positions are not in ascending order, and a chromosome is not in
	# one block
	import shutil
	import pycorearray
	from conftest import FILES
	fn = str(tmp_path / 'unsorted.gds')
	shutil.copy(FILES['small'], fn)
	g = pycorearray.gdsfile()
	g.open(fn, readonly=False)
	pos = g.index('position').read(); chrom = g.index('chromosome').read()
	i = np.arange(len(pos)); i[1:59] = i[1:59][::-1]    # within chromosome 1
	i[[70, 130]] = i[[130, 70]]
	g.root().add('position', pos[i], replace=True)
	g.root().add('chromosome', chrom[i].tolist(), replace=True)
	g.close()
	with ps.open(fn) as f:
		p = f.get_data('position')
		assert np.any(p[1:60] < p[:59]) and p[0] <= p[59]
		u = f.unit_sliding_windows(5000, 2500)
		check_windows(u, windows(f, 5000, 2500, 0))
		assert u.summary()['num_variant'] == len(pos)
		# the data are in the order of the file
		with pytest.warns(RuntimeWarning):
			v = f.unit_apply(u[:1], 'position', lambda x: x, as_is='concat')
		np.testing.assert_array_equal(v, p[np.sort(u.index[0])])


@pytest.mark.parametrize('parallel', [None, 2])
@pytest.mark.parametrize('fk', CASES)
def test_filter_cond(gold, open_file, fk, parallel):
	f = open_file(fk)
	set_case_filter(f, gold, fk + '_unit')
	f.reset_filter(sample=False)    # the filter of variants is not used
	u = get_unit(gold, fk, 'win1')
	n = f.summary()
	v = f.unit_filter_cond(u, maf=0.05, mac=2, missing_rate=0.1,
		parallel=parallel)
	check_unit(v, get_unit(gold, fk, 'cond1'))
	v = f.unit_filter_cond(u, maf=(0.01, 0.3), mac=(1, 40), min_size=3,
		parallel=parallel)
	check_unit(v, get_unit(gold, fk, 'cond2'))
	assert f.summary() == n
	check_unit(u, get_unit(gold, fk, 'win1'))


def test_filter_cond_misc(open_file, capsys):
	f = open_file('small')
	# all genotypes of the second variant are missing
	assert f.missing_rate()[1] == 1
	u = ps.SeqUnitList([[0, 1, 2], [4, 3], [1], []])
	v = f.unit_filter_cond(u, mac=0)
	assert [ x.tolist() for x in v.index ] == [[0, 2], [4, 3]]
	assert v.desp['id'].tolist() == [0, 1]
	v = f.unit_filter_cond(u, mac=0, min_size=0)
	assert [ len(x) for x in v.index ] == [2, 2, 0, 0]
	# the size of unit is checked when no variant is excluded
	v = f.unit_filter_cond(u, mac=None, min_size=3, verbose=True)
	assert v.desp['id'].tolist() == [0]
	assert capsys.readouterr().out.splitlines() == \
		['# of excluded variants: 0', '# of removed units: 3']
	# the same as set_filter_cond()
	u = f.unit_sliding_windows(5000, 5000)
	v = f.unit_filter_cond(u, maf=0.1, missing_rate=0.05)
	f.set_filter_cond(maf=0.1, missing_rate=0.05)
	assert np.concatenate(v.index).tolist() == \
		f.get_data('$variant_index').tolist()
	# errors
	with pytest.raises(TypeError):
		f.unit_filter_cond([[1, 2]])
	with pytest.raises(IndexError):
		f.unit_filter_cond(ps.SeqUnitList([[0], [147]]))
	with pytest.raises(ValueError):
		f.unit_filter_cond(u, missing_rate=(0.1, 0.2))


@pytest.mark.parametrize('parallel', [None, 2])
@pytest.mark.parametrize('fk', CASES)
def test_apply(gold, open_file, fk, parallel):
	f = open_file(fk)
	case = fk + '_unit'
	set_case_filter(f, gold, case)
	n = f.summary()
	u = get_unit(gold, fk, 'win1')[:int(gold.get(case, 'apply_n')[0])]
	arg = dict(parallel=parallel, bl_size=7)
	v = f.unit_apply(u, 'genotype', pf.get_len, as_is='concat', **arg)
	gold.check(case, 'apply_dim', v)
	assert v.tolist() == [ len(x) for x in u.index ]
	v = f.unit_apply(u, '$dosage_alt', pf.get_sum, as_is='concat', **arg)
	gold.check(case, 'apply_dosage', v)
	v = f.unit_apply(u, ['position', '$num_allele'], pf.get_multi, 100,
		as_is='concat', **arg)
	gold.check(case, 'apply_multi', v)
	v = f.unit_apply(u, 'position', pf.get_data, as_is='list', **arg)
	gold.check(case, 'apply_pos', v)
	assert f.unit_apply(u, 'position', pf.get_data, **arg) is None
	# the filter is not changed
	assert f.summary() == n


def test_apply_misc(open_file, capfd):
	f = open_file('small')
	u = ps.SeqUnitList([[0, 5, 7], [], [3], [146, 2]])
	# a list with None
	v = f.unit_apply(u[:3], 'position', lambda x: x if len(x) else None,
		as_is='list')
	assert len(v) == 3 and v[1] is None and len(v[0]) == 3
	# the arguments of get_data()
	v = f.unit_apply(u[:3], 'annotation/info/AF', lambda x: type(x),
		as_is='list')
	assert v == [ps.VarData] * 3
	v = f.unit_apply(u[:3], 'annotation/info/AF', lambda x: len(x),
		as_is='list', to_list=True)
	assert v == [3, 0, 1]
	# the indices are not in ascending order
	with pytest.warns(RuntimeWarning):
		v = f.unit_apply(u[3], '$variant_index', lambda x: x, as_is='concat')
	assert v.tolist() == [2, 146]
	# progress
	capfd.readouterr()
	f.unit_apply(u[:3], 'position', len, progress=True)
	assert '100%' in capfd.readouterr().out
	f.unit_apply(u[:3], 'position', len, parallel=2, progress=True)
	assert '100%' in capfd.readouterr().out


def test_apply_errors(open_file):
	f = open_file('small')
	f.set_filter(variant_sel=[1, 2], sample_sel=[3, 4])
	n = f.summary()
	u = ps.SeqUnitList([ [i, i + 1] for i in range(100) ])
	for parallel in (None, 2):
		with pytest.raises(KeyError, match='in a child process'):
			f.unit_apply(u, 'position', pf.raise_error, parallel=parallel,
				bl_size=1)
		with pytest.raises(Exception, match='unknown'):
			f.unit_apply(u, 'unknown', pf.get_len, parallel=parallel)
		with pytest.raises(IndexError):
			f.unit_apply(ps.SeqUnitList([[0], [5, 147]]), 'position', len,
				parallel=parallel)
	with pytest.raises((pickle.PicklingError, AttributeError)):
		f.unit_apply(u, 'position', lambda x: 1, parallel=2)
	with pytest.raises(TypeError):
		f.unit_apply([[1, 2]], 'position', len)
	with pytest.raises(ValueError):
		f.unit_apply(u, 'position', len, as_is='int32')
	with pytest.raises(ValueError):
		f.unit_apply(u, 'position', len, bl_size=0)
	assert f.summary() == n


@pytest.mark.parametrize('fk', CASES)
def test_subset_merge(gold, fk):
	u1 = get_unit(gold, fk, 'win1'); u2 = get_unit(gold, fk, 'win2')
	ans = get_unit(gold, fk, 'subset')
	check_unit(u1.subset([4, 1, 8]), ans)
	check_unit(u1[np.array([4, 1, 8])], ans)
	flag = np.zeros(len(u1), dtype=bool); flag[[1, 4]] = True
	check_unit(u1[flag], u1[[1, 4]])
	check_unit(u1[-1], u1[[len(u1) - 1]])
	check_unit(u1[2:4], u1[[2, 3]])
	u3 = u1[:int(gold.get(fk + '_unit', 'apply_n')[0])]
	check_unit(u2.merge(u1[:3], u3), get_unit(gold, fk, 'merge'))
	check_unit(u1.merge(), u1)
	with pytest.raises(IndexError):
		u1[len(u1)]
	with pytest.raises(ValueError):
		u1[[True, False]]
	with pytest.raises(ValueError):
		u1.merge(ps.SeqUnitList([[1]]))
	with pytest.raises(TypeError):
		u1.merge([1, 2])


def test_set_diff(gold):
	u1 = ps.SeqUnitList([range(10), range(7, 20), range(29, 32)],
		{'gene': ['a', 'b', 'c']})
	u2 = ps.SeqUnitList([range(29, 40), [2, 8, 14]], {'gene': ['c', 'a']})
	# for the same gene, as in R
	check_unit(u1.set_diff(u2, by='gene', drop=False),
		get_unit(gold, 'small', 'setdiff0', ['gene']))
	check_unit(u1.set_diff(u2, by='gene'),
		get_unit(gold, 'small', 'setdiff1', ['gene']))
	# for all units
	v = u1.set_diff(u2)
	rm = set(range(29, 40)) | {2, 8, 14}
	assert v.desp['gene'].tolist() == ['a', 'b']
	assert [ x.tolist() for x in v.index ] == \
		[ [ i for i in x.tolist() if i not in rm ] for x in u1.index[:2] ]
	assert [ len(x) for x in u1.set_diff(u2, drop=False).index ] == [8, 11, 0]
	# more than one unit with the same value
	u3 = ps.SeqUnitList([[0], [1]], {'gene': ['a', 'a']})
	assert u1.set_diff(u3, by='gene').index[0].tolist() == list(range(2, 10))
	check_unit(u1.set_diff(ps.SeqUnitList([])), u1)
	with pytest.raises(ValueError):
		u1.set_diff(u2, by='unknown')


def test_unit_list(open_file):
	u = ps.SeqUnitList([[3, -1, 5], np.array([], dtype=float), 7, (1, 1)])
	assert [ x.tolist() for x in u.index ] == [[3, 5], [], [7], [1, 1]]
	assert all(x.dtype == np.int32 for x in u.index)
	assert u.desp['id'].tolist() == [0, 1, 2, 3]
	assert repr(u) == '<SeqUnitList: 4 units (id)>'
	assert repr(u[0]) == '<SeqUnitList: 1 unit (id)>'
	assert [ x.desp['id'][0] for x in u ] == [0, 1, 2, 3]
	v = u.summary()
	assert (v['num_unit'], v['num_variant'], v['min'], v['max']) == (4, 4, 0, 2)
	assert v['avg'] == 1.25 and v['median'] == 1.5
	assert v['sd'] == pytest.approx(0.9574271)    # sd() in R
	assert ps.SeqUnitList([]).summary()['num_variant'] == 0
	check_unit(pickle.loads(pickle.dumps(u)), u)
	for x in ([0.5], ['a'], [True, False]):
		with pytest.raises(TypeError):
			ps.SeqUnitList([x])
	with pytest.raises(ValueError):
		ps.SeqUnitList([[[1, 2], [3, 4]]])
	with pytest.raises(ValueError):
		ps.SeqUnitList([[1], [2]], {'gene': ['a']})
	# -1 for no match
	f = open_file('small')
	pos = f.get_data('position')
	f.set_filter_pos('1', [pos[3], 1, pos[5]], ret_idx=True)
	ii = f.set_filter_pos('1', [pos[3], 1, pos[5]], ret_idx=True)
	assert len(ps.SeqUnitList([ii]).index[0]) == 2


def test_unit_list_pandas():
	pandas = pytest.importorskip('pandas')
	df = pandas.DataFrame({'gene': ['a', 'b'], 'n': [1.5, 2.5]}, index=[7, 8])
	u = ps.SeqUnitList([[1], [2]], df)
	assert u.desp['gene'].tolist() == ['a', 'b']
	assert u.desp['n'].tolist() == [1.5, 2.5]
	assert pandas.DataFrame(u.desp).shape == (2, 2)
